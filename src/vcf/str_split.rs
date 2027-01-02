//! **The writer's last step: an STR record whose alleles hold a flank change is written as a
//! repeat record plus one record per changed flank base, each trimmed and phased together**
//! (`vcf_output.md` §3.4; report `str_record_form_2026-12-02.md`).
//!
//! Since fix A an STR record is called over its repeat and up to six reference bases a side (the
//! *window*), so a SNP beside a repeat is part of the STR allele. A tool comparing variants one
//! record at a time does not find it there. This step rewrites each such record, after every
//! other stage (the hidden-duplication filter's verdict, refinement, phase from reads), from the
//! finished line:
//!
//! - **a repeat record** over the repeat's changed bases: its alleles are the distinct repeat parts
//!   of the window alleles, trimmed of the bases they all share at either end (one base is kept
//!   where an allele would be empty); `STR`, `RU`, `PERIOD`, `REPSTART`, `REPEND` and the copy
//!   numbers stay on it;
//! - **one record per flank base** where some window allele differs from the reference;
//! - each record's genotype is the window genotype's alleles replaced by their parts. **A sample
//!   heterozygous in two of the records, or whose window genotype was already phased, has them
//!   phased** (`a|b`, copy 0 the window genotype's first allele; `PS` the window's, or else the
//!   position of the sample's first heterozygous record);
//! - **a record whose alleles are the window's one for one** (no two window alleles share its
//!   bases) **keeps the window's `GQ`, `GP` and `QUAL`**: they are calling's figures for those
//!   very genotypes;
//! - in every other record, `GP` is the sum of the window genotypes' posteriors that become each
//!   record genotype (the marginal), `GQ` is read from the written genotype's sum as calling
//!   reads it from a posterior, and `QUAL` is the chance no sample carries a non-reference
//!   allele of the record, capped at the window's. **The posteriors summed are calling's own,
//!   unrounded**: the line's `GP` has three decimals, so the encoder sends each sample's row
//!   with the line under an internal `FORMAT` key ([`super::unrounded_posteriors`]), which this
//!   step reads and removes. Each written figure is then calling's number rounded once. A
//!   record that would need those rows and came without them is not cut: it is written whole,
//!   trimmed;
//! - **a sample whose `PL` in a record is 0 for every genotype is `./.` there** (`vcf_output.md`
//!   §7.1), though the window calls it: its reads told the window's alleles apart only by bases the
//!   record does not hold. It carries no copy in `AC` and `AN` and is not phased, and a record left
//!   with no carrier is not written. Where refinement re-called the window its genotypes come from
//!   neighbouring sites too and are kept, as refinement keeps the ones it fills;
//! - `PL` is the best window likelihood that becomes each genotype, `AD` the window alleles'
//!   reads summed, `DP` the window's;
//! - **a record with an indel in a window flank** (an allele the run parse could not cut between
//!   the flanks, listed in the internal key `_PVC_WUNCLEAN`) **stays one record, trimmed**, as does
//!   every STR record that is not a window record (a segment with no room for a window, a record
//!   widened over its flanks).
//!
//! **The hidden-duplication filter judges the window record whole**, before this step. Where it
//! flags one, its flank changes reach this step also as records of their own, judged on their own
//! reads (`flank_changes.rs`; internal key `_PVC_FLANKREC`). Those are written one record per base,
//! and the window's own flank records at the bases they cover are not: in drop mode the window
//! record is gone and only they remain; in tag mode the window's repeat record is written tagged
//! beside them.
//!
//! **No position carries two records because of this step.** Records are handled in clusters of
//! overlapping spans; where a piece would share its position with another record, the window is
//! written trimmed instead, and failing that as it came.

use std::collections::HashMap;

use super::encode::{
    frequency_text, mapping_quality_text, posteriors_text, written_genotype_quality,
};
use super::header::HIDDEN_PARALOG_FILTER_ID;
use super::unrounded_posteriors::{UNROUNDED_POSTERIORS_KEY, read_unrounded_posteriors};
use crate::calling::quality::quality_of_a_genotype_this_probable;

/// The internal `INFO` key listing a window record's alleles that do not cut cleanly at the
/// window's flanks, as written; never reaches the file.
pub const UNCLEAN_ALLELES_KEY: &str = "_PVC_WUNCLEAN";
/// The internal `INFO` flag on a flank record the hidden-duplication filter wrote for a flagged
/// window record; never reaches the file.
pub const FLANK_RECORD_KEY: &str = "_PVC_FLANKREC";
/// The prefix every internal key carries.
const INTERNAL_PREFIX: &str = "_PVC_";

/// What the step did, for the run's log.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StrSplitTally {
    /// Window records written as a repeat record and flank records.
    pub windows_split: u64,
    /// STR records written as one record, trimmed.
    pub records_trimmed: u64,
    /// Window records that could have been split but were trimmed, or left whole, because a piece
    /// would have shared a position with another record.
    pub windows_kept_for_position: u64,
    /// Flank records of flagged windows written one record per base.
    pub flank_records_split: u64,
    /// Records written in all.
    pub records_out: u64,
    /// Positions left carrying two records (only ever as the calling wrote them).
    pub shared_positions: u64,
}

/// One output line and where it is written.
#[derive(Clone, Debug)]
struct Out {
    pos: u64,
    line: String,
}

/// **The step itself**: lines in, in file order; lines out, in file order.
pub struct StrSplit {
    /// Whether the header declares `PS`, so a phase can be written.
    may_phase: bool,
    /// Whether refinement ran, so the genotypes of a `PASS` record may be its own.
    refined: bool,
    cluster: Vec<String>,
    cluster_contig: String,
    cluster_end: u64,
    /// The position of the cluster's last line.
    cluster_last: u64,
    last_written: Option<(String, u64)>,
    tally: StrSplitTally,
}

impl StrSplit {
    /// A step for a file whose header declares `PS` (`may_phase`) or does not, and whose lines
    /// refinement re-called (`refined`) or did not.
    #[must_use]
    pub fn new(may_phase: bool, refined: bool) -> Self {
        Self {
            may_phase,
            refined,
            cluster: Vec::new(),
            cluster_contig: String::new(),
            cluster_end: 0,
            cluster_last: 0,
            last_written: None,
            tally: StrSplitTally::default(),
        }
    }

    /// What the step did so far.
    #[must_use]
    pub fn tally(&self) -> StrSplitTally {
        self.tally
    }

    /// Take one finished line; `write` receives every line the step releases, in order.
    ///
    /// # Errors
    ///
    /// Whatever `write` returns.
    pub fn push<E>(
        &mut self,
        line: &[u8],
        write: &mut dyn FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<(), E> {
        let text = String::from_utf8_lossy(line).into_owned();
        let Some((contig, pos, end)) = span(&text) else {
            // Not a record line the step can read: release what it holds, then this, untouched.
            self.flush(write)?;
            self.tally.records_out += 1;
            return write(line);
        };
        // A cluster is a run of lines in order whose spans overlap; a line that steps back is
        // written as it came, in the order it came (the writer orders by the place it is handed).
        if !self.cluster.is_empty()
            && (contig != self.cluster_contig || pos > self.cluster_end || pos < self.cluster_last)
        {
            self.flush(write)?;
        }
        if self.cluster.is_empty() {
            self.cluster_contig = contig.to_string();
            self.cluster_end = end;
        } else {
            self.cluster_end = self.cluster_end.max(end);
        }
        self.cluster_last = pos;
        self.cluster.push(text);
        Ok(())
    }

    /// Release everything held.
    ///
    /// # Errors
    ///
    /// Whatever `write` returns.
    pub fn finish<E>(&mut self, write: &mut dyn FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
        self.flush(write)
    }

    fn flush<E>(&mut self, write: &mut dyn FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
        if self.cluster.is_empty() {
            return Ok(());
        }
        let lines = std::mem::take(&mut self.cluster);
        let contig = std::mem::take(&mut self.cluster_contig);
        let outs = self.resolve(&lines, &contig);
        for out in outs {
            self.tally.records_out += 1;
            write(out.line.as_bytes())?;
            self.last_written = Some((contig.clone(), out.pos));
        }
        Ok(())
    }

    /// **The cluster's lines in their chosen form**, sorted, with no position carrying two
    /// records that the step made.
    fn resolve(&mut self, lines: &[String], contig: &str) -> Vec<Out> {
        // The flank records of flagged windows, and the positions they cover.
        let covered: Vec<u64> = lines
            .iter()
            .filter(|line| has_internal_flag(line, FLANK_RECORD_KEY))
            .filter_map(|line| span(line).map(|(_, pos, end)| (pos, end)))
            .flat_map(|(pos, end)| pos..=end)
            .collect();
        // Each line's forms, preferred first; the last is always the line as it came.
        let mut forms: Vec<Vec<Vec<Out>>> = Vec::with_capacity(lines.len());
        let mut kinds: Vec<Kind> = Vec::with_capacity(lines.len());
        for line in lines {
            let as_it_came = vec![Out {
                pos: span(line).map_or(0, |(_, pos, _)| pos),
                line: strip_internal(line),
            }];
            let fields: Vec<&str> = line.split('\t').collect();
            if has_internal_flag(line, FLANK_RECORD_KEY) {
                kinds.push(Kind::FlankRecord);
                let mut candidates = Vec::new();
                if let Some(pieces) = atomised(&fields, self.may_phase, self.refined) {
                    candidates.push(pieces);
                }
                candidates.push(as_it_came);
                forms.push(candidates);
            } else if fields.len() > 7 && info_flag(fields[7], "STR") {
                let mut candidates = Vec::new();
                let flagged = fields[6]
                    .split(';')
                    .any(|id| id == HIDDEN_PARALOG_FILTER_ID);
                let split = split_window(
                    &fields,
                    if flagged { &covered } else { &[] },
                    self.may_phase,
                    self.refined,
                );
                kinds.push(match &split {
                    Some((_, true)) => Kind::Window,
                    _ => Kind::Str,
                });
                if let Some((pieces, _)) = split {
                    candidates.push(pieces);
                }
                if let Some(trimmed) = trimmed(&fields) {
                    candidates.push(vec![trimmed]);
                }
                candidates.push(as_it_came);
                forms.push(candidates);
            } else {
                kinds.push(Kind::Other);
                forms.push(vec![as_it_came]);
            }
        }
        let mut chosen = vec![0_usize; lines.len()];
        let previous = self
            .last_written
            .as_ref()
            .filter(|(last_contig, _)| last_contig == contig)
            .map(|(_, pos)| *pos);
        loop {
            let mut placed: Vec<(u64, usize)> = Vec::new();
            for (owner, candidates) in forms.iter().enumerate() {
                for out in &candidates[chosen[owner]] {
                    placed.push((out.pos, owner));
                }
            }
            placed.sort_by_key(|&(pos, _)| pos);
            let mut degraded = false;
            let clash = |owner: usize, chosen: &mut Vec<usize>| {
                if chosen[owner] + 1 < forms[owner].len() {
                    chosen[owner] += 1;
                    true
                } else {
                    false
                }
            };
            for pair in placed.windows(2) {
                if pair[0].0 == pair[1].0 {
                    // Degrade the later owner first; it is the one a split or trim moved.
                    degraded |= clash(pair[1].1, &mut chosen) || clash(pair[0].1, &mut chosen);
                }
            }
            if let (Some(previous), Some(&(first, owner))) = (previous, placed.first())
                && first == previous
            {
                degraded |= clash(owner, &mut chosen);
            }
            if !degraded {
                break;
            }
        }
        let mut outs: Vec<(u64, usize, usize, Out)> = Vec::new();
        for (owner, candidates) in forms.into_iter().enumerate() {
            let choice = chosen[owner];
            let last = candidates.len() - 1;
            match kinds[owner] {
                Kind::Window if choice == 0 => self.tally.windows_split += 1,
                Kind::Window | Kind::Str if choice < last => self.tally.records_trimmed += 1,
                Kind::FlankRecord if choice == 0 => self.tally.flank_records_split += 1,
                _ => {}
            }
            if kinds[owner] == Kind::Window && choice > 0 {
                self.tally.windows_kept_for_position += 1;
            }
            for (piece, out) in candidates
                .into_iter()
                .nth(choice)
                .into_iter()
                .flatten()
                .enumerate()
            {
                outs.push((out.pos, owner, piece, out));
            }
        }
        outs.sort_by_key(|&(pos, owner, piece, _)| (pos, owner, piece));
        for pair in outs.windows(2) {
            if pair[0].0 == pair[1].0 {
                self.tally.shared_positions += 1;
            }
        }
        outs.into_iter().map(|(_, _, _, out)| out).collect()
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Window,
    Str,
    FlankRecord,
    Other,
}

/// `(CHROM, POS, last reference base)` of a record line.
fn span(line: &str) -> Option<(&str, u64, u64)> {
    let mut fields = line.split('\t');
    let contig = fields.next()?;
    let pos: u64 = fields.next()?.parse().ok()?;
    let _id = fields.next()?;
    let reference = fields.next()?;
    Some((contig, pos, pos + (reference.len() as u64).max(1) - 1))
}

fn info_entries(info: &str) -> impl Iterator<Item = (&str, Option<&str>)> {
    info.split(';')
        .filter(|entry| !entry.is_empty() && *entry != ".")
        .map(|entry| match entry.split_once('=') {
            Some((key, value)) => (key, Some(value)),
            None => (entry, None),
        })
}

fn info_value<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info_entries(info).find_map(|(k, v)| (k == key).then_some(v).flatten())
}

fn info_flag(info: &str, key: &str) -> bool {
    info_entries(info).any(|(k, _)| k == key)
}

fn has_internal_flag(line: &str, key: &str) -> bool {
    line.split('\t')
        .nth(7)
        .is_some_and(|info| info_flag(info, key))
}

/// **`line` with the internal flag `key` added to its `INFO`**, for the writer's last step to read
/// and remove.
#[must_use]
pub fn with_internal_flag(line: Vec<u8>, key: &str) -> Vec<u8> {
    let text = String::from_utf8_lossy(&line);
    let mut fields: Vec<String> = text.split('\t').map(str::to_string).collect();
    if let Some(info) = fields.get_mut(7) {
        if info == "." {
            *info = key.to_string();
        } else {
            info.push(';');
            info.push_str(key);
        }
    }
    fields.join("\t").into_bytes()
}

/// The line with the internal keys removed: from `INFO`, and from `FORMAT` with each sample's
/// value at them.
fn strip_internal(line: &str) -> String {
    if !line.contains(INTERNAL_PREFIX) {
        return line.to_string();
    }
    let mut fields: Vec<String> = line.split('\t').map(str::to_string).collect();
    if let Some(info) = fields.get_mut(7)
        && info.contains(INTERNAL_PREFIX)
    {
        let kept: Vec<&str> = info
            .split(';')
            .filter(|entry| !entry.starts_with(INTERNAL_PREFIX))
            .collect();
        *info = if kept.is_empty() {
            ".".to_string()
        } else {
            kept.join(";")
        };
    }
    if fields
        .get(8)
        .is_some_and(|format| format.contains(INTERNAL_PREFIX))
    {
        let internal: Vec<bool> = fields[8]
            .split(':')
            .map(|key| key.starts_with(INTERNAL_PREFIX))
            .collect();
        // A column may hold fewer values than `FORMAT` has keys; one past them is kept.
        let without = |values: &str| -> String {
            values
                .split(':')
                .enumerate()
                .filter(|&(index, _)| !internal.get(index).copied().unwrap_or(false))
                .map(|(_, value)| value)
                .collect::<Vec<_>>()
                .join(":")
        };
        for field in &mut fields[8..] {
            *field = without(field);
        }
    }
    fields.join("\t")
}

/// **Trim alleles of the bases they all share**, at the end first and then at the start, never
/// emptying one; returns how many bases came off the start.
fn trim_alleles(alleles: &mut [String]) -> usize {
    while alleles.iter().all(|allele| allele.len() > 1) && {
        let last = alleles[0].as_bytes()[alleles[0].len() - 1];
        alleles
            .iter()
            .all(|allele| allele.as_bytes()[allele.len() - 1] == last)
    } {
        for allele in alleles.iter_mut() {
            allele.pop();
        }
    }
    let mut removed = 0;
    while alleles.iter().all(|allele| allele.len() > 1) && {
        let first = alleles[0].as_bytes()[0];
        alleles.iter().all(|allele| allele.as_bytes()[0] == first)
    } {
        for allele in alleles.iter_mut() {
            allele.remove(0);
        }
        removed += 1;
    }
    removed
}

/// **The STR record as one record, trimmed**, or `None` where trimming changes nothing.
fn trimmed(fields: &[&str]) -> Option<Out> {
    if fields.len() < 8 || fields[4] == "." || fields[4].contains('*') {
        return None;
    }
    let pos: u64 = fields[1].parse().ok()?;
    let mut alleles: Vec<String> = std::iter::once(fields[3])
        .chain(fields[4].split(','))
        .map(str::to_string)
        .collect();
    let removed = trim_alleles(&mut alleles);
    if removed == 0 && alleles[0].len() == fields[3].len() {
        return None;
    }
    let mut out: Vec<String> = fields.iter().map(|field| (*field).to_string()).collect();
    out[1] = (pos + removed as u64).to_string();
    out[3] = alleles[0].clone();
    out[4] = alleles[1..].join(",");
    // A one-run window writes `REPCN`, as its repeat record does when split.
    if info_value(fields[7], "RU").is_some_and(|units| !units.contains(','))
        && let Some(format) = out.get_mut(8)
    {
        *format = format
            .split(':')
            .map(|key| if key == "REPCNB" { "REPCN" } else { key })
            .collect::<Vec<_>>()
            .join(":");
    }
    let line = strip_internal(&out.join("\t"));
    Some(Out {
        pos: pos + removed as u64,
        line,
    })
}

/// One record to cut from a source line: where it is written, and each source allele's bases
/// in it (the reference's first).
struct PieceSpec {
    pos: u64,
    parts: Vec<String>,
    is_repeat: bool,
}

/// **A window record's pieces**, or `None` where it is not a window record or cannot be cut.
/// `covered` holds the positions a flagged window's own flank records already write.
/// The flag beside them says whether a flank base is among the pieces.
fn split_window(
    fields: &[&str],
    covered: &[u64],
    may_phase: bool,
    refined: bool,
) -> Option<(Vec<Out>, bool)> {
    if fields.len() < 10 || fields[4] == "." || fields[4].contains('*') {
        return None;
    }
    let info = fields[7];
    let repeat_start: u64 = info_value(info, "REPSTART")?.parse().ok()?;
    let repeat_end: u64 = info_value(info, "REPEND")?.parse().ok()?;
    let pos: u64 = fields[1].parse().ok()?;
    let reference = fields[3];
    let alternatives: Vec<&str> = fields[4].split(',').collect();
    if let Some(unclean) = info_value(info, UNCLEAN_ALLELES_KEY) {
        let unclean: Vec<&str> = unclean.split(',').collect();
        if alternatives.iter().any(|allele| unclean.contains(allele)) {
            return None;
        }
    }
    let last = pos + reference.len() as u64 - 1;
    if repeat_start < pos || repeat_end > last || repeat_start > repeat_end {
        return None;
    }
    let left = usize::try_from(repeat_start - pos).ok()?;
    let right = usize::try_from(last - repeat_end).ok()?;
    let alleles: Vec<&str> = std::iter::once(reference).chain(alternatives).collect();
    if alleles
        .iter()
        .any(|allele| allele.len() < left + right || !allele.is_ascii())
    {
        return None;
    }
    let cut = |allele: &str| -> (String, String, String) {
        (
            allele[..left].to_string(),
            allele[left..allele.len() - right].to_string(),
            allele[allele.len() - right..].to_string(),
        )
    };
    let parts: Vec<(String, String, String)> = alleles.iter().map(|allele| cut(allele)).collect();
    let mut specs = Vec::new();
    for column in 0..left {
        let at = pos + column as u64;
        let bases: Vec<String> = parts
            .iter()
            .map(|(flank, _, _)| flank[column..=column].to_string())
            .collect();
        if bases.iter().any(|base| *base != bases[0]) && !covered.contains(&at) {
            specs.push(PieceSpec {
                pos: at,
                parts: bases,
                is_repeat: false,
            });
        }
    }
    let mut repeat: Vec<String> = parts.iter().map(|(_, middle, _)| middle.clone()).collect();
    if repeat.iter().any(|middle| *middle != repeat[0]) {
        let mut at = repeat_start;
        if repeat.iter().any(String::is_empty) {
            // An empty repeat part takes the base before the repeat, which must not vary.
            if left == 0
                || parts
                    .iter()
                    .any(|(flank, _, _)| flank[left - 1..] != parts[0].0[left - 1..])
            {
                return None;
            }
            let anchor = &parts[0].0[left - 1..];
            for middle in &mut repeat {
                middle.insert_str(0, anchor);
            }
            at -= 1;
        }
        at += trim_alleles(&mut repeat) as u64;
        specs.push(PieceSpec {
            pos: at,
            parts: repeat,
            is_repeat: true,
        });
    }
    for column in 0..right {
        let at = repeat_end + 1 + column as u64;
        let bases: Vec<String> = parts
            .iter()
            .map(|(_, _, flank)| flank[column..=column].to_string())
            .collect();
        if bases.iter().any(|base| *base != bases[0]) && !covered.contains(&at) {
            specs.push(PieceSpec {
                pos: at,
                parts: bases,
                is_repeat: false,
            });
        }
    }
    if specs.is_empty() {
        // Every change is a flank change a flagged window's own flank records already write.
        return (!covered.is_empty()).then(|| (Vec::new(), true));
    }
    let has_flank = specs.iter().any(|spec| !spec.is_repeat);
    let out = pieces(fields, &specs, may_phase, refined)?;
    (!out.is_empty()).then_some((out, has_flank))
}

/// **A flagged window's flank record, one record per changed base**, or `None` where its alleles
/// are not all the reference's length.
fn atomised(fields: &[&str], may_phase: bool, refined: bool) -> Option<Vec<Out>> {
    if fields.len() < 10 || fields[4] == "." {
        return None;
    }
    let pos: u64 = fields[1].parse().ok()?;
    let alleles: Vec<&str> = std::iter::once(fields[3])
        .chain(fields[4].split(','))
        .collect();
    let width = fields[3].len();
    if alleles
        .iter()
        .any(|allele| allele.len() != width || !allele.is_ascii())
    {
        return None;
    }
    let specs: Vec<PieceSpec> = (0..width)
        .filter_map(|column| {
            let bases: Vec<String> = alleles
                .iter()
                .map(|allele| allele[column..=column].to_string())
                .collect();
            bases
                .iter()
                .any(|base| *base != bases[0])
                .then(|| PieceSpec {
                    pos: pos + column as u64,
                    parts: bases,
                    is_repeat: false,
                })
        })
        .collect();
    let out = pieces(fields, &specs, may_phase, refined)?;
    (!out.is_empty()).then_some(out)
}

/// Every genotype of `alleles` alleles at `ploidy`, as ascending allele lists, in VCF order
/// (the last allele varies slowest).
fn genotypes_in_vcf_order(alleles: usize, ploidy: usize) -> Vec<Vec<usize>> {
    fn up_to(max: usize, ploidy: usize) -> Vec<Vec<usize>> {
        if ploidy == 0 {
            return vec![Vec::new()];
        }
        let mut out = Vec::new();
        for last in 0..=max {
            for mut head in up_to(last, ploidy - 1) {
                head.push(last);
                out.push(head);
            }
        }
        out
    }
    if alleles == 0 {
        return Vec::new();
    }
    up_to(alleles - 1, ploidy)
}

/// A sample's genotype: its alleles in the order written (`None` where any is missing), and
/// whether it is written phased.
fn read_genotype(text: &str) -> (Option<Vec<usize>>, bool) {
    let phased = text.contains('|');
    let alleles: Option<Vec<usize>> = text
        .split(['/', '|'])
        .map(|allele| allele.parse().ok())
        .collect();
    (alleles, phased)
}

/// The value at `key` in a sample column, if the key is in `FORMAT` and the column holds it.
fn column_value<'a>(keys: &[&str], column: &'a str, key: &str) -> Option<&'a str> {
    let at = keys.iter().position(|k| *k == key)?;
    column.split(':').nth(at).filter(|value| !value.is_empty())
}

fn phred(probability: f64) -> f64 {
    if probability <= 0.0 {
        f64::INFINITY
    } else {
        -10.0 * crate::float::log10(probability)
    }
}

/// **Each sample's posterior over the window's genotypes, unrounded**, as the encoder sent it
/// under the internal `FORMAT` key; an entry is `None` for a sample without rows. The whole is
/// `None` where the line does not carry them for every sample that has a `GP`, or a row is not
/// one value a window genotype: such a record cannot be cut from calling's own numbers.
///
/// **The line's `GP` is not a substitute.** Its entries have three decimals, and sums of them
/// were written as figures calling never computed: a genotype at 0.999504 as certain, `GQ` 99
/// where calling's was 33 (16 tomato accessions at 3 reads a position, SL4.0ch01:2849491, sample
/// SRS3394557, five reads, heterozygous at 21 reads); six entries each rounded up as a
/// probability of 1.001; rows that summed to 0.99 (review
/// `behaviour_across_input_range_2026-12-25.md` §3.1, §3.2, §4).
fn unrounded_window_rows(
    keys: &[&str],
    columns: &[&str],
    window_genotypes: usize,
) -> Option<Vec<Option<Vec<f64>>>> {
    columns
        .iter()
        .map(|column| {
            match column_value(keys, column, UNROUNDED_POSTERIORS_KEY).filter(|row| *row != ".") {
                Some(text) => read_unrounded_posteriors(text)
                    .filter(|row| {
                        row.len() == window_genotypes && row.iter().all(|value| value.is_finite())
                    })
                    .map(Some),
                None => column_value(keys, column, "GP")
                    .is_none_or(|rounded| rounded == ".")
                    .then_some(None),
            }
        })
        .collect()
}

/// **Each spec as a record line**, phased together; `None` where the source line cannot be
/// read, or where a record would sum posteriors and the line does not carry its samples'
/// unrounded ([`unrounded_window_rows`]).
/// **The genotypes of a record cut from a window**, and which of them each window genotype becomes.
struct PieceGenotypes {
    /// Each of the record's genotypes, its alleles ascending, to its place in VCF order.
    index: HashMap<Vec<usize>, usize>,
    /// Each window genotype's record genotype, in the window's VCF order.
    of_window: Vec<usize>,
}

impl PieceGenotypes {
    /// `map` gives each window allele's allele in the record, which has `alleles` of them.
    fn over(map: &[usize], alleles: usize, window_genotypes: &[Vec<usize>], ploidy: usize) -> Self {
        let index: HashMap<Vec<usize>, usize> = genotypes_in_vcf_order(alleles, ploidy)
            .into_iter()
            .enumerate()
            .map(|(at, genotype)| (genotype, at))
            .collect();
        let of_window = window_genotypes
            .iter()
            .map(|genotype| {
                let mut alleles: Vec<usize> = genotype.iter().map(|&allele| map[allele]).collect();
                alleles.sort_unstable();
                index[&alleles]
            })
            .collect();
        Self { index, of_window }
    }

    /// A sample's `PL` in the record: the best of the window's that become each genotype, shifted so
    /// the best of all is 0.
    fn likelihoods(&self, window: &[i64]) -> Vec<i64> {
        let mut folded = vec![i64::MAX; self.index.len()];
        for (&at, &value) in self.of_window.iter().zip(window) {
            folded[at] = folded[at].min(value);
        }
        let best = folded.iter().copied().min().unwrap_or(0);
        folded.iter().map(|value| value - best).collect()
    }
}

#[allow(
    clippy::too_many_lines,
    reason = "one pass over the line's columns, field by field, as the module's notes list them"
)]
fn pieces(
    fields: &[&str],
    specs: &[PieceSpec],
    may_phase: bool,
    refined: bool,
) -> Option<Vec<Out>> {
    let allele_count = 1 + fields[4].split(',').count();
    let keys: Vec<&str> = fields[8].split(':').collect();
    let columns = &fields[9..];
    let samples: Vec<(Option<Vec<usize>>, bool)> = columns
        .iter()
        .map(|column| read_genotype(column_value(&keys, column, "GT").unwrap_or(".")))
        .collect();
    if samples
        .iter()
        .filter_map(|(alleles, _)| alleles.as_ref())
        .flatten()
        .any(|&allele| allele >= allele_count)
    {
        return None;
    }
    let ploidy = samples
        .iter()
        .find_map(|(alleles, _)| alleles.as_ref().map(Vec::len))
        .unwrap_or(2);
    let window_genotypes = genotypes_in_vcf_order(allele_count, ploidy);
    // Read from the line by the first record that sums posteriors; most lines have none.
    let mut window_rows: Option<Option<Vec<Option<Vec<f64>>>>> = None;

    // Each piece's alleles (the reference's first) and each source allele's index in them.
    let maps: Vec<(Vec<String>, Vec<usize>)> = specs
        .iter()
        .map(|spec| {
            let mut order: Vec<String> = Vec::new();
            let map = spec
                .parts
                .iter()
                .map(|part| {
                    order
                        .iter()
                        .position(|known| known == part)
                        .unwrap_or_else(|| {
                            order.push(part.clone());
                            order.len() - 1
                        })
                })
                .collect();
            (order, map)
        })
        .collect();
    // Each window genotype as the record genotype it becomes, and each sample's `PL` there: the best
    // window likelihood that becomes each genotype.
    let folds: Vec<PieceGenotypes> = maps
        .iter()
        .map(|(order, map)| PieceGenotypes::over(map, order.len(), &window_genotypes, ploidy))
        .collect();
    let window_likelihoods: Vec<Option<Vec<i64>>> = columns
        .iter()
        .map(|column| {
            column_value(&keys, column, "PL")?
                .split(',')
                .map(|value| value.parse().ok())
                .collect::<Option<Vec<i64>>>()
                .filter(|values| values.len() == window_genotypes.len())
        })
        .collect();
    let likelihoods_in: Vec<Vec<Option<Vec<i64>>>> = folds
        .iter()
        .map(|fold| {
            window_likelihoods
                .iter()
                .map(|values| values.as_ref().map(|values| fold.likelihoods(values)))
                .collect()
        })
        .collect();
    // **The window alleles each sample is written with in each record**: none where its `PL` there
    // is 0 for every genotype (`vcf_output.md` §7.1), unless refinement called it. Refinement
    // re-calls `PASS` records only.
    let may_be_refinements = refined && fields[6] == "PASS";
    let called_in = |piece: usize, sample: usize| -> Option<&Vec<usize>> {
        let pl_is_zero = likelihoods_in[piece][sample]
            .as_ref()
            .is_some_and(|values| values.iter().all(|&value| value == 0));
        samples[sample]
            .0
            .as_ref()
            .filter(|_| may_be_refinements || !pl_is_zero)
    };
    let heterozygous = |piece: usize, sample: usize| -> bool {
        called_in(piece, sample).is_some_and(|alleles| {
            let map = &maps[piece].1;
            alleles.iter().any(|&allele| map[allele] != map[alleles[0]])
        })
    };
    // A sample's phase set over the pieces, where one is written.
    let phase_sets: Vec<Option<String>> = (0..columns.len())
        .map(|sample| {
            if !may_phase {
                return None;
            }
            let window_set = column_value(&keys, columns[sample], "PS").filter(|set| *set != ".");
            if samples[sample].1
                && let Some(set) = window_set
            {
                return Some(set.to_string());
            }
            let first: Vec<usize> = (0..specs.len())
                .filter(|&piece| heterozygous(piece, sample))
                .collect();
            (first.len() >= 2).then(|| specs[first[0]].pos.to_string())
        })
        .collect();

    let source_quality: Option<f64> = fields[5].parse().ok();
    let info = fields[7];
    let single_run = info_value(info, "RU").is_some_and(|units| !units.contains(','));

    // Reads per source allele over every sample, to weigh the mapping qualities.
    let mut reads_per_allele = vec![0_u64; allele_count];
    for column in columns {
        if let Some(depths) = column_value(&keys, column, "AD") {
            for (allele, value) in depths.split(',').enumerate().take(allele_count) {
                reads_per_allele[allele] += value.parse::<u64>().unwrap_or(0);
            }
        }
    }
    let mapping_quality: Vec<Option<f64>> = {
        let reference = info_value(info, "MQREF").and_then(|value| value.parse().ok());
        let alternatives = info_value(info, "MQALT").map_or_else(Vec::new, |values| {
            values.split(',').map(|value| value.parse().ok()).collect()
        });
        std::iter::once(reference)
            .chain((0..allele_count - 1).map(|index| alternatives.get(index).copied().flatten()))
            .collect()
    };
    let frequencies: Vec<f64> = {
        let alternatives: Vec<f64> = info_value(info, "AF").map_or_else(Vec::new, |values| {
            values
                .split(',')
                .map(|value| value.parse().unwrap_or(0.0))
                .collect()
        });
        let reference = (1.0 - alternatives.iter().sum::<f64>()).max(0.0);
        std::iter::once(reference).chain(alternatives).collect()
    };

    let mut out = Vec::new();
    for (piece, spec) in specs.iter().enumerate() {
        let (order, map) = &maps[piece];
        let count = order.len();
        if count < 2 {
            continue;
        }
        let mut carried = vec![false; count];
        let mut carried_in_the_window = vec![false; count];
        for (sample, (alleles, _)) in samples.iter().enumerate() {
            for &allele in called_in(piece, sample).into_iter().flatten() {
                carried[map[allele]] = true;
            }
            for &allele in alleles.iter().flatten() {
                carried_in_the_window[map[allele]] = true;
            }
        }
        if !carried[1..].contains(&true) {
            continue;
        }
        // **An alternative whose every carrier is a no-call here** would be written beside one that
        // is carried. The window is written whole instead, where its carriers are called.
        if (1..count).any(|allele| carried_in_the_window[allele] && !carried[allele]) {
            return None;
        }
        // **Whether two window alleles share this record's bases.** Where none do, the record's
        // genotypes are the window's one for one and its `GQ`, `GP` and `QUAL` are the window's;
        // where some do, they are summed from the unrounded rows, without which nothing is cut.
        let merges_window_alleles = count < allele_count;
        let rows = if merges_window_alleles {
            let rows = window_rows.get_or_insert_with(|| {
                unrounded_window_rows(&keys, columns, window_genotypes.len())
            });
            Some(rows.as_ref()?)
        } else {
            None
        };
        let fold = &folds[piece];

        let mut log10_no_carrier = 0.0_f64;
        let mut copies = vec![0_u64; count];
        let mut called_copies = 0_u64;
        let mut new_keys: Vec<String> = Vec::new();
        for key in &keys {
            match *key {
                "REPCN" | "REPCNB" if !spec.is_repeat => {}
                "REPCNB" if single_run => new_keys.push("REPCN".to_string()),
                "PS" => {}
                internal if internal.starts_with(INTERNAL_PREFIX) => {}
                other => new_keys.push(other.to_string()),
            }
        }
        if may_phase {
            new_keys.push("PS".to_string());
        }
        let mut new_columns = Vec::with_capacity(columns.len());
        for (sample, column) in columns.iter().enumerate() {
            let alleles = called_in(piece, sample);
            // Summed in the window's genotype order, so the same row gives the same bits.
            let posteriors: Option<Vec<f64>> =
                rows.and_then(|rows| rows[sample].as_ref()).map(|row| {
                    let mut folded = vec![0.0; fold.index.len()];
                    for (&at, value) in fold.of_window.iter().zip(row) {
                        folded[at] += value;
                    }
                    folded
                });
            let likelihoods = &likelihoods_in[piece][sample];
            if let Some(posteriors) = &posteriors {
                log10_no_carrier += crate::float::log10(posteriors[0].max(f64::MIN_POSITIVE));
            }
            let piece_alleles: Option<Vec<usize>> =
                alleles.map(|alleles| alleles.iter().map(|&allele| map[allele]).collect());
            // Called in the window, and not here.
            let withdrawn = alleles.is_none() && samples[sample].0.is_some();
            let phase = phase_sets[sample]
                .as_ref()
                .filter(|_| alleles.is_some())
                .filter(|_| heterozygous(piece, sample) || samples[sample].1);
            // The order the genotype is written in: the window's where phased, else ascending.
            let written: Option<Vec<usize>> = piece_alleles.as_ref().map(|piece_alleles| {
                let mut order: Vec<usize> = (0..piece_alleles.len()).collect();
                if phase.is_none() {
                    order.sort_by_key(|&copy| piece_alleles[copy]);
                }
                order
            });
            if let Some(piece_alleles) = &piece_alleles {
                for &allele in piece_alleles {
                    copies[allele] += 1;
                    called_copies += 1;
                }
            }
            let mut values: Vec<String> = Vec::with_capacity(new_keys.len());
            for key in &keys {
                let value = column_value(&keys, column, key).unwrap_or(".");
                match *key {
                    // As calling writes a no-call (`vcf_output.md` §7).
                    "GT" if withdrawn => values.push(vec!["."; ploidy].join("/")),
                    "GQ" if withdrawn => values.push(".".to_string()),
                    "REPCN" | "REPCNB" if withdrawn && spec.is_repeat => {
                        values.push(".".to_string());
                    }
                    "GT" => values.push(match (&piece_alleles, &written) {
                        (Some(piece_alleles), Some(order)) => order
                            .iter()
                            .map(|&copy| piece_alleles[copy].to_string())
                            .collect::<Vec<_>>()
                            .join(if phase.is_some() { "|" } else { "/" }),
                        _ => value.to_string(),
                    }),
                    // The written genotype's summed posterior, scored as calling scores a
                    // call's. A window genotype's posterior is one term of that sum, so the
                    // result is never below the window's `GQ`.
                    "GQ" => values.push(match (&piece_alleles, &posteriors) {
                        (Some(piece_alleles), Some(posteriors)) if value != "." => {
                            let mut sorted = piece_alleles.clone();
                            sorted.sort_unstable();
                            let probability = posteriors[fold.index[&sorted]];
                            written_genotype_quality(quality_of_a_genotype_this_probable(
                                probability,
                            ))
                            .to_string()
                        }
                        _ => value.to_string(),
                    }),
                    "PL" => values.push(likelihoods.as_ref().map_or_else(
                        || value.to_string(),
                        |pl| pl.iter().map(i64::to_string).collect::<Vec<_>>().join(","),
                    )),
                    "GP" => values.push(
                        posteriors
                            .as_ref()
                            .map_or_else(|| value.to_string(), |gp| posteriors_text(gp)),
                    ),
                    "AD" => values.push(if value == "." {
                        value.to_string()
                    } else {
                        let mut folded = vec![0_u64; count];
                        for (allele, reads) in value.split(',').enumerate().take(allele_count) {
                            folded[map[allele]] += reads.parse::<u64>().unwrap_or(0);
                        }
                        folded
                            .iter()
                            .map(u64::to_string)
                            .collect::<Vec<_>>()
                            .join(",")
                    }),
                    "REPCN" | "REPCNB" => {
                        if spec.is_repeat {
                            values.push(match &written {
                                Some(order) if value != "." => {
                                    let counts: Vec<&str> = value.split(',').collect();
                                    if counts.len() == order.len() {
                                        order
                                            .iter()
                                            .map(|&copy| counts[copy])
                                            .collect::<Vec<_>>()
                                            .join(",")
                                    } else {
                                        value.to_string()
                                    }
                                }
                                _ => value.to_string(),
                            });
                        }
                    }
                    "PS" => {}
                    internal if internal.starts_with(INTERNAL_PREFIX) => {}
                    _ => values.push(value.to_string()),
                }
            }
            if may_phase {
                values.push(phase.cloned().unwrap_or_else(|| ".".to_string()));
            }
            new_columns.push(values.join(":"));
        }

        // INFO, in the source's order.
        let mut new_info: Vec<String> = Vec::new();
        for (key, value) in info_entries(info) {
            if key.starts_with(INTERNAL_PREFIX) {
                continue;
            }
            match key {
                "AF" => {
                    let mut folded = vec![0.0; count];
                    for (allele, frequency) in frequencies.iter().enumerate() {
                        folded[map[allele]] += frequency;
                    }
                    let total: f64 = folded.iter().sum();
                    new_info.push(format!(
                        "AF={}",
                        folded[1..]
                            .iter()
                            .map(|value| frequency_text(if total > 0.0 {
                                value / total
                            } else {
                                0.0
                            }))
                            .collect::<Vec<_>>()
                            .join(",")
                    ));
                }
                "AC" => new_info.push(format!(
                    "AC={}",
                    copies[1..]
                        .iter()
                        .map(u64::to_string)
                        .collect::<Vec<_>>()
                        .join(",")
                )),
                "AN" => new_info.push(format!("AN={called_copies}")),
                "MQREF" | "MQALT" | "MQDIFF" => {
                    if key == "MQREF" || (key == "MQALT" && !info_flag(info, "MQREF")) {
                        new_info.extend(mapping_quality_fields(
                            map,
                            count,
                            &reads_per_allele,
                            &mapping_quality,
                        ));
                    }
                }
                "STR" | "RU" | "PERIOD" | "REPSTART" | "REPEND" if !spec.is_repeat => {}
                _ => new_info.push(match value {
                    Some(value) => format!("{key}={value}"),
                    None => key.to_string(),
                }),
            }
        }

        let quality = match source_quality {
            // `+ 0.0`: a chance of exactly one is Phred `-0.0`, which is written `0.0`.
            Some(source) if merges_window_alleles => format!(
                "{:.1}",
                phred(crate::float::powf(10.0, log10_no_carrier)).min(source) + 0.0
            ),
            _ => fields[5].to_string(),
        };
        let mut line: Vec<String> = vec![
            fields[0].to_string(),
            spec.pos.to_string(),
            fields[2].to_string(),
            order[0].clone(),
            order[1..].join(","),
            quality,
            fields[6].to_string(),
            if new_info.is_empty() {
                ".".to_string()
            } else {
                new_info.join(";")
            },
            new_keys.join(":"),
        ];
        line.extend(new_columns);
        out.push(Out {
            pos: spec.pos,
            line: line.join("\t"),
        });
    }
    Some(out)
}

/// `MQREF`, `MQALT`, `MQDIFF` of a piece: each piece allele's mean over its source alleles,
/// weighed by their reads.
fn mapping_quality_fields(
    map: &[usize],
    count: usize,
    reads_per_allele: &[u64],
    mapping_quality: &[Option<f64>],
) -> Vec<String> {
    let mut sums = vec![(0.0_f64, 0_u64); count];
    for (allele, &target) in map.iter().enumerate() {
        if let Some(mean) = mapping_quality[allele]
            && reads_per_allele[allele] > 0
        {
            sums[target].0 += mean * reads_per_allele[allele] as f64;
            sums[target].1 += reads_per_allele[allele];
        }
    }
    let means: Vec<Option<f64>> = sums
        .iter()
        .map(|&(sum, reads)| (reads > 0).then(|| sum / reads as f64))
        .collect();
    let mut out = Vec::new();
    if let Some(reference) = means[0] {
        out.push(format!("MQREF={}", mapping_quality_text(reference)));
    }
    out.push(format!(
        "MQALT={}",
        means[1..]
            .iter()
            .map(|mean| mean.map_or_else(|| ".".to_string(), mapping_quality_text))
            .collect::<Vec<_>>()
            .join(",")
    ));
    out.push(format!(
        "MQDIFF={}",
        means[1..]
            .iter()
            .map(|mean| match (mean, means[0]) {
                (Some(alternative), Some(reference)) =>
                    mapping_quality_text(alternative - reference),
                _ => ".".to_string(),
            })
            .collect::<Vec<_>>()
            .join(",")
    ));
    out
}

#[cfg(test)]
mod tests;
