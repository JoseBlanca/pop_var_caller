//! **The `--sequencing-batches` file: which samples were sequenced together.**
//!
//! Two tab-separated columns, a sample name and a batch name, one sample a line. Empty lines and
//! lines whose first character other than a space or tab is `#` are skipped; there is no header. A batch is whatever set of samples
//! could have contaminated one another — one experiment, plate or submission.
//!
//! **The file is what turns contamination on.** Each sample it lists gets a contamination
//! fraction, fitted against the other samples of its batch. A sample it does not list is not
//! fitted and is called as uncontaminated; its rows in the parameters file carry no measurement,
//! which is not a measurement of zero.
//!
//! Every refusal here is about a file that cannot mean what its author intended:
//!
//! - **a sample this run does not have** — most often a typo, and dropping it in silence would
//!   leave the intended sample unfitted;
//! - **a sample listed twice**, even in the same batch — two lines for one sample are two claims,
//!   and if they agree one of them is noise worth pointing out;
//! - **a batch of one sample**, which no other sample could have contaminated;
//! - **a line without exactly two tab-separated fields**, which is most often a file separated by
//!   spaces.

use std::collections::{BTreeMap, BTreeSet};

use crate::parameter_estimation::joint::contamination::ContaminationBatches;
use crate::parameter_estimation::joint::sequencing_batches::SequencingBatches;
use crate::read::input::read_groups::ReadGroups;
use crate::types::BatchId;

/// The batches a `--sequencing-batches` file declares, checked against this run's samples.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct DeclaredSampleBatches {
    /// The batch names, in the order the file first names them; a batch's id is its place here.
    pub names: Vec<String>,
    /// Each listed sample's batch id.
    pub batch_of: BTreeMap<String, u32>,
}

impl DeclaredSampleBatches {
    /// **Read and check the file's text** against the names of this run's samples.
    ///
    /// # Errors
    ///
    /// A sentence saying what is wrong and on which line, for each refusal the module lists.
    pub(crate) fn parse(text: &str, samples: &[&str]) -> Result<Self, String> {
        let known: BTreeSet<&str> = samples.iter().copied().collect();
        let mut names: Vec<String> = Vec::new();
        let mut batch_of: BTreeMap<String, u32> = BTreeMap::new();
        let mut line_of: BTreeMap<String, usize> = BTreeMap::new();
        for (at, line) in text.lines().enumerate() {
            let number = at + 1;
            let line = line.strip_suffix('\r').unwrap_or(line);
            if line.trim().is_empty() || line.trim_start().starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').map(str::trim).collect();
            let [sample, batch] = fields[..] else {
                return Err(format!(
                    "line {number} has {} tab-separated field(s), and each line needs two: a \
                     sample name, a tab, and a batch name",
                    fields.len()
                ));
            };
            if sample.is_empty() || batch.is_empty() {
                return Err(format!(
                    "line {number} has an empty {}; each line needs a sample name, a tab, and a \
                     batch name",
                    if sample.is_empty() {
                        "sample name"
                    } else {
                        "batch name"
                    }
                ));
            }
            if !known.contains(sample) {
                return Err(format!(
                    "line {number} names sample `{sample}`, which is not in this run's psps; the \
                     names are the SM of each read group"
                ));
            }
            if let Some(first) = line_of.get(sample) {
                return Err(format!(
                    "sample `{sample}` is listed on line {first} and again on line {number}; a \
                     sample was sequenced in one batch"
                ));
            }
            let id = match names.iter().position(|name| name == batch) {
                Some(id) => id,
                None => {
                    names.push(batch.to_string());
                    names.len() - 1
                }
            };
            line_of.insert(sample.to_string(), number);
            batch_of.insert(
                sample.to_string(),
                u32::try_from(id).expect("fewer batches than lines, and fewer lines than a u32"),
            );
        }
        if batch_of.is_empty() {
            return Err("lists no sample".to_string());
        }
        for (id, name) in names.iter().enumerate() {
            let members: Vec<&str> = batch_of
                .iter()
                .filter(|(_, batch)| **batch as usize == id)
                .map(|(sample, _)| sample.as_str())
                .collect();
            if let [alone] = members[..] {
                return Err(format!(
                    "batch `{name}` holds only sample `{alone}`; a sample can only have been \
                     contaminated by another sample of its batch, so a batch needs two or more"
                ));
            }
        }
        Ok(Self { names, batch_of })
    }

    /// Which samples the contamination fit is run for, and each one's batch.
    pub(crate) fn for_the_fit(&self) -> ContaminationBatches {
        ContaminationBatches::ByName(self.batch_of.clone())
    }

    /// **The batching the parameters file records and calling reads.** A sample the file does
    /// not list goes into one more batch after the declared ones: calling needs every sample in a
    /// batch, and such a sample has no contamination fraction, so the batch it sits in is never
    /// read as anybody's contaminant.
    pub(crate) fn for_the_run(&self, read_groups: &ReadGroups) -> SequencingBatches {
        let unlisted = u32::try_from(self.names.len()).expect("fewer batches than a u32 counts");
        let of_each_sample: Vec<BatchId> = read_groups
            .read_groups_per_sample()
            .iter()
            .map(|sample| BatchId(*self.batch_of.get(&*sample.sample).unwrap_or(&unlisted)))
            .collect();
        let count = if of_each_sample.iter().any(|batch| batch.get() == unlisted) {
            self.names.len() + 1
        } else {
            self.names.len()
        };
        SequencingBatches::one_batch_a_sample(read_groups, of_each_sample, count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLES: [&str; 5] = ["a", "b", "c", "d", "e"];

    #[test]
    fn two_batches_with_comments_and_blank_lines_are_read_in_first_named_order() {
        let text = "# plate layout\nb\tplate2\na\tplate1\n\nc\tplate2\r\nd\tplate1\n";
        let declared = DeclaredSampleBatches::parse(text, &SAMPLES).expect("a good file");
        assert_eq!(declared.names, vec!["plate2", "plate1"]);
        assert_eq!(declared.batch_of["a"], 1);
        assert_eq!(declared.batch_of["b"], 0);
        assert_eq!(declared.batch_of["c"], 0);
        assert_eq!(declared.batch_of["d"], 1);
        assert!(!declared.batch_of.contains_key("e"), "e is not listed");
    }

    /// An indented comment is a comment, not a line of one field refused for its missing tab.
    #[test]
    fn an_indented_comment_line_is_skipped() {
        let text = "a\tplate1\n  # the second plate\n\t# and a tabbed note\nb\tplate1\n";
        let declared = DeclaredSampleBatches::parse(text, &SAMPLES).expect("a good file");
        assert_eq!(declared.names, vec!["plate1"]);
        assert_eq!(declared.batch_of.len(), 2);
    }

    #[test]
    fn a_file_separated_by_spaces_is_refused_with_its_line() {
        let why = DeclaredSampleBatches::parse("a\tx\nb x\n", &SAMPLES).unwrap_err();
        assert!(why.contains("line 2"), "{why}");
        assert!(why.contains("tab"), "{why}");
    }

    #[test]
    fn a_sample_the_run_does_not_have_is_refused() {
        let why = DeclaredSampleBatches::parse("a\tx\nz\tx\n", &SAMPLES).unwrap_err();
        assert!(why.contains("`z`") && why.contains("line 2"), "{why}");
    }

    #[test]
    fn a_sample_listed_twice_is_refused_even_in_the_same_batch() {
        let why = DeclaredSampleBatches::parse("a\tx\nb\tx\na\tx\n", &SAMPLES).unwrap_err();
        assert!(why.contains("line 1") && why.contains("line 3"), "{why}");
    }

    #[test]
    fn a_batch_of_one_sample_is_refused() {
        let why = DeclaredSampleBatches::parse("a\tx\nb\tx\nc\ty\n", &SAMPLES).unwrap_err();
        assert!(why.contains("`y`") && why.contains("`c`"), "{why}");
    }

    #[test]
    fn a_file_with_no_sample_is_refused() {
        assert!(DeclaredSampleBatches::parse("# nothing\n\n", &SAMPLES).is_err());
    }

    #[test]
    fn an_empty_field_is_refused() {
        assert!(DeclaredSampleBatches::parse("a\t\n", &SAMPLES).is_err());
    }

    /// **Unlisted samples share one batch after the declared ones**, and a run where every
    /// sample is listed has no such batch.
    #[test]
    fn unlisted_samples_go_in_one_batch_after_the_declared_ones() {
        let groups =
            ReadGroups::of_libraries(&[("rg0", "a"), ("rg1", "b"), ("rg2", "c"), ("rg3", "a")]);
        let some = DeclaredSampleBatches::parse("a\tx\nb\tx\n", &["a", "b", "c"]).unwrap();
        let batching = some.for_the_run(&groups);
        assert_eq!(batching.batch_count(), 2);
        assert!(!batching.is_default());
        let by_sample: Vec<u32> = batching
            .of_each_sample()
            .0
            .iter()
            .map(|b| b.get())
            .collect();
        let by_group: Vec<u32> = batching
            .of_each_read_group()
            .0
            .iter()
            .map(|b| b.get())
            .collect();
        let order: Vec<&str> = groups
            .read_groups_per_sample()
            .iter()
            .map(|sample| &*sample.sample)
            .collect();
        for (sample, batch) in order.iter().zip(&by_sample) {
            assert_eq!(*batch, if *sample == "c" { 1 } else { 0 }, "{sample}");
        }
        assert_eq!(
            by_group,
            vec![0, 0, 1, 0],
            "a's two libraries are both in its batch"
        );

        let all = DeclaredSampleBatches::parse("a\tx\nb\tx\nc\ty\na2\ty\n", &["a", "b", "c", "a2"]);
        assert!(all.is_ok());
        let every = DeclaredSampleBatches::parse("a\tx\nb\tx\nc\tx\n", &["a", "b", "c"]).unwrap();
        assert_eq!(every.for_the_run(&groups).batch_count(), 1);
    }
}
