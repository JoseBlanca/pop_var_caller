//! **The run's parameters as a file** — the shape a `RunParameters` takes on disk, beside what
//! each number's warrant is and which inputs it was fitted from
//! (`doc/devel/ng/spec/parameters_file.md`).
//!
//! In memory,
//! [`RunParameters`](crate::calling::run_parameters::RunParameters) assembles those numbers from
//! the parameter pre-pass and calling reads them through a borrowed view. This module writes them
//! down and reads them back in. Its centre is the file's **shape**, which is deliberately not
//! `RunParameters` itself:
//!
//! - **`RunParameters` is dense and indexed; the file is named.** The calibration and
//!   contamination axes are `Vec`s indexed by read-group id, and the inbreeding coefficients are
//!   a `Vec` in the run's sample order. A file carrying only an order would be silently wrong
//!   against a re-ordered sample list, so every row here names its sample or its read group as
//!   well as numbering it (spec §3.5).
//! - **`RunParameters` cannot say *absent*; the file must.** The five states of spec §5, and the
//!   sixth format 3 added (`doc/devel/ng/spec/str_fit_to_calling.md` §2.1), are distinctions a
//!   reader that collapses them will get wrong, and every one of them is a **missing key** here
//!   rather than a value standing in for one:
//!
//!   | what is true | how the file says it |
//!   |---|---|
//!   | no read group identified any contamination | no `[contamination]` section |
//!   | a read group was measured and found clean | a row whose `measurement` has `share_of_reads_from_another_sample = 0` and non-zero evidence counts |
//!   | a read group's error rate could not be fitted | a stated multiplier whose `warrant` is `defaulted`: 2.0 in a run that fitted nothing, otherwise the pre-pass's stated error rate over the library's own mean reported error (spec §5) |
//!   | a stratum was furnished from its period's curves | no row for it in `allele_length_variation_by_stratum` |
//!   | a slippage group put no read in a stratum | no row for that pair in `slippage_by_stratum_and_group` |
//!   | the fit could not place a stratum's between-locus share | no `between_locus_share` key, and no `between_locus_share_standard_error`, on its row of `allele_length_variation_by_stratum` |
//!
//!   The rule underneath all six: **`Option<T>` is absence and never a sentinel**, and a warrant
//!   is carried rather than inferred from the value.
//!
//! # Why it lives under `calling/`
//!
//! It sits beside [`run_parameters`](crate::calling::run_parameters) because it is that
//! type's serialised form, and every projection this module will grow runs `RunParameters ↔
//! file`. The dependency direction settles it: `calling` already imports from
//! `parameter_estimation` in thirteen files, and `parameter_estimation` imports nothing from
//! `calling`. So reading the pre-pass's results from here adds no edge to the module graph,
//! where a top-level peer would acquire one into each. The in-house precedent is the census
//! file, which lives inside the stage that produces it
//! (`parameter_estimation/joint/census_file.rs`).
//!
//! # The TOML tree, and that these names are provisional
//!
//! **The key names and the shape of the tree are the coder's proposal, by the owner's decision
//! of 2026-08-28**, and are revised once there is a file a fitted run actually produced to argue
//! with, rather than on paper. What the file must *contain* is spec §3 and which states must
//! stay distinguishable is spec §5; neither is a naming choice. The proposal, and what was
//! rejected, is written down in
//! `doc/devel/reports/implementations/ng_parameters_file_a1_2026-08-28.md`.
//!
//! The tree below is abridged, in the one-row-a-line inline-table form **the hand-written writer
//! (`to_toml`) emits**; `testdata/every_shape_as_written.toml` is every section in full, comments
//! included. `serde`'s own serializer writes `[[array of tables]]` headers instead, and
//! `testdata/every_shape.toml` is what it emits:
//!
//! ```toml
//! format_version = 10
//! ploidy = 2
//!
//! [fitted_from]                    # §3.1 — and what a mismatch refuses
//! reference_digest = "…"
//! samples = ["TS-1", "TS-2"]
//! read_groups = [ { read_group = 0, declared_id = "HWI.3", library = "lib3", sample = "TS-1" } ]
//! [fitted_from.census]
//! terms = [ { term = "the loci actually kept", digest = "…" } ]
//!
//! [base_quality_calibration]       # §3.3
//! by_read_group = [ { read_group = 0,
//!                     error_probability_multiplier = { value = 1.0324,
//!                                                      standard_error = 0.0071,
//!                                                      warrant = "fitted_here",
//!                                                      observations = { reads = 812344 } } } ]
//!
//! [contamination]                  # §3.4 — the whole section absent means uncontaminated,
//!                                  #        and a row with no `measurement` was not measured
//! by_read_group = [ { read_group = 0, library = "lib3",
//!                     measurement = { share_of_reads_from_another_sample = 0.031,
//!                                     markers_with_reads = 4211, reads_on_markers = 90233,
//!                                     fitted_from_reads_of = "this_read_groups_own_reads" } } ]
//!
//! [sequencing_batches]             # §3.4 — declared by the run, not fitted
//! batching_was_declared = false
//! by_read_group = [ { read_group = 0, batch = 0 } ]
//! by_sample = [ { sample = "TS-1", batch = 0 } ]
//!
//! [inbreeding]                     # §3.5 — one of the file's two cohort-sized axes
//! by_sample = [ { sample = "TS-1", inbreeding_coefficient = { value = 0.42, warrant = "fitted_here", observations = { covered_positions = 180600412 } } } ]
//!
//! [ordinary_site_prior]            # §3.6 — the seed itself, never the moments behind it
//! reference_concentration = 1.0
//! alternative_concentration_total = 0.0006
//! rung = "fitted_curve"
//! [ordinary_site_prior.fitted_density]   # §3.6 — informational: no run reads it
//! stated_frequency = 0.01
//! invariant_share = { value = 0.8416, separately_determined = false }
//! fixed_non_reference_share = { value = 2.960e-5, standard_error = 4.05e-6 }
//! …
//!
//! [duplicated_positions]           # §3.6 — informational, and absent where the class was off
//! stated_frequency = 0.01
//! duplicated_share = { value = 1.543e-2, separately_determined = false }
//! …
//!
//! [snp_indel_fit]                  # informational: the SNP/indel fit's numbers as it returned them
//! mismapped_share = 5.84e-2
//! by_read_group = [ { read_group = 0, ordinary_error_rate = 1.2e-3, mismapped_error_rate = 4.1e-2 } ]
//! by_sample = [ { sample = "S1", homozygote_excess = 0.97 } ]
//!
//! [repeat_tracts_left_out]         # informational: the tracts the stutter fit did not learn from
//! typical_depth = 40.6
//! by_stratum = [ … one row a class: fitted, interrupted, over_guard_threshold, too_deep, in_stutter_tail … ]
//!
//! [repeat_tracts]                  # §3.7
//! fallback_between_locus_share = { value = 0.09090909090909091, warrant = "defaulted" }
//! slippage_group_by_read_group = [ { read_group = 0, slippage_group = 0 } ]
//! slippage_by_stratum_and_group = [ … one row a (stratum × slippage group) … ]
//! allele_length_variation_by_stratum = [ … only where the stratum was fitted on its own tracts … ]
//! allele_length_variation_by_period = [ … only where the run asked for the middle rung … ]
//! substitution_rate_by_stratum = [ … ]
//! stutter_multiplier_by_read_group = [ … one row a (read group × motif length) … ]
//!
//! [stated_constants]               # §3.8 — the numbers no fit produces
//! repeat_tract_outlier_weight = { value = 0.07, warrant = "defaulted" }
//! ```
//!
//! # Three conventions the whole tree keeps
//!
//! **`read_group` is always the run's own dense index**, `0..n`, and never the `@RG ID` string —
//! that name is `declared_id`, and it appears exactly once, in the read-group table of
//! `[fitted_from]`. The dense index is what
//! [`ReadGroupParameters::calibration_of`](crate::calling::likelihood::ReadGroupParameters)
//! indexes by, so it is the join every other section is written against.
//!
//! **`reference_repeats` is the repeat count a stratum is the bin for**, everywhere, and never
//! a candidate allele's repeat count. Two types in the tree spell that field differently —
//! [`census::Stratum`](crate::parameter_estimation::joint::census::Stratum) calls it
//! `reference_repeats` and [`repeat_strata::Stratum`](crate::parameter_estimation::repeat_strata::Stratum) calls
//! it `repeats` — and they are the same quantity, so the file uses one word **and one width**
//! for it.
//!
//! **Every table keyed by an axis is `by_<axis>`, and every row in it names its axis value.** A
//! positional array whose meaning is its index would be silently wrong against a re-ordered
//! sample list, which is the failure the previous convention exists to prevent; the sequencing
//! batching is written as named rows for that reason rather than as two bare integer arrays.
//!
//! # The files, and which of them does what
//!
//! The shape is here. The text a run writes is `to_toml` and reading it back is `from_toml`; the
//! projection from a run's assembled parameters onto this shape is `from_run_parameters` and the
//! projection back is `to_run_parameters`; `validate` refuses a file that parses and means
//! nothing; and `bindings` is what the file is bound to — the two derived values of §3.1, the
//! three refusals of §6 and the fourth binding's demotion.
//!
//! **Three ways in, and they answer three different questions.** [`ParametersFile::from_toml`] asks
//! whether the text is this shape. `ParametersFile::to_run_parameters`, which only tests
//! call, asks whether it means something, and gives the parameters it means.
//! [`ParametersFile::to_run_parameters_for`] asks whether it means something **about this run**,
//! and is the one a run calls.
//!
//! # Four things the shape settled before either the writer or the reader existed
//!
//! Each is recorded because it decided how its step was built:
//!
//! - **The writer cannot be `serde`'s.** Spec §4 makes the format TOML *for the comments* — each
//!   defaulted value carries where its default came from — and no serde serializer can emit a
//!   comment. The `Serialize` derives here are for tests and for a round-trip cross-check, not
//!   for the artefact a run writes.
//! - **The reader can be.** `toml::from_str` reads an inline table into a struct whatever shape
//!   wrote it, and `the_documented_inline_form_parses` is what pins that: the derived
//!   *serializer* never produces the one-row-a-line form the hand-written writer emits, so a
//!   round trip through serde alone cannot see whether the reader accepts it. (It does, and
//!   [`ParametersFile::from_toml`] is that call plus the line a failure sits on.)
//! - **A section whose fields are all tables gets no header line of its own from `serde`.**
//!   Every field of `[repeat_tracts]` and of `[stated_constants]` is now a table or an array, so
//!   the golden file has neither header line and the largest section of the file opens unnamed.
//!   That is
//!   `serde`'s rendering and not the artefact's design: the hand-written writer emits the
//!   section headers itself. **Read `testdata/every_shape.toml` as a record of the key names, not as the
//!   file a run will produce.**
//! - **`serde` emits a struct's table-valued fields after its scalar ones**, whatever the
//!   declared order. So `format_version` and `ploidy` open the file because they are the only
//!   scalars at the top level, not because they are declared first; and in a row whose
//!   `smoothing` is a `penalised_curve`, `smoothing` is emitted *last*, after
//!   `expected_slipped_reads`, because it is a table.
//!   The hand-written writer does not follow serde's order: it chooses its own, pinned by its
//!   own golden file, `testdata/every_shape_as_written.toml`.

mod between_locus_share;
mod bindings;
mod defaults;
mod from_run_parameters;
mod from_toml;
mod to_run_parameters;
mod to_toml;
mod validate;
mod what_was_fitted;

pub use between_locus_share::{
    BetweenLocusShare, NotABetweenLocusShare, between_locus_share_error_of, between_locus_share_of,
    concentration_error_of, concentration_of,
};
pub use bindings::{CensusAgreement, ParametersForThisRun};
pub use defaults::{DEFAULT_INBREEDING_COEFFICIENT, DeclaredInbreeding};
pub use from_run_parameters::ReadsBehindEachCalibration;
pub use to_run_parameters::RunParametersFromFile;

use serde::{Deserialize, Serialize};

/// **Which version of this format this build writes.**
///
/// Carried from the start so that a reader has something to branch on. **Version 2** added each
/// number's standard error, each stratum's own-fit errors and how many samples it was fitted on,
/// and how each start of the SNP/indel fit ended (`doc/devel/ng/spec/fit_precision.md` §5.2). Every
/// key it added is optional, so a version-2 build read a version-1 file as a version-2 file with
/// those keys absent.
///
/// **Version 3** reports how widely a repeat-tract class's loci differ as the **between-locus
/// share** F = 1 / (1 + concentration) rather than as the concentration itself, under new keys,
/// and lets a row leave F out where the fit could not place it
/// (`doc/devel/ng/spec/str_fit_to_calling.md` §2.1). The two tables `length_spectrum_by_stratum`
/// and `length_spectrum_by_period` became `allele_length_variation_by_stratum` and
/// `allele_length_variation_by_period`; each row's `concentration` became `between_locus_share`,
/// with `between_locus_share_standard_error` beside it, and its `shares_by_repeat_offset` became
/// `share_of_chromosomes_by_repeat_offset`; and `fallback_length_spectrum_concentration` became
/// `fallback_between_locus_share`. **A file written in version 1 or 2 is refused**: those versions
/// were written only by the repeat-tract fit deleted on 2026-10-16 ([`ParametersFile::from_toml`]).
///
/// **Version 3 also lets a slippage number's smoothing be `penalised_curve`** — a point on a
/// penalised curve, with its `strength`, whether the curve was `eased_here`, and its `reach` —
/// added without a version bump, before any build on main wrote version 3. A build made
/// between the two changes reads and writes version 3 without it, and refuses a file that uses
/// it with an unknown-variant error.
///
/// **Version 4** adds two informational tables, which no run reads: what the prior's seed was read
/// off, `[ordinary_site_prior.fitted_density]`, and the duplicated class's numbers,
/// `[duplicated_positions]` — each number with its standard error, and the two numbers of each pair
/// the data may not separate marked `separately_determined`
/// (`doc/devel/ng/spec/parameter_prepass_joint_fit.md` §2.1.3; `parameters_file.md` §3.6). Every
/// table refuses a key it does not know, so a version-3 build refuses a version-4 file rather than
/// misreading it; this build reads a version-3 file with both tables absent.
///
/// **Version 5** gives the tract ladder's second rung — a class's own shares where the fit placed
/// no F — its own stated between-locus share, `fallback_between_locus_share_with_own_shares`, where
/// `fallback_between_locus_share` held both rungs before
/// (`doc/devel/reports/ng_str_single_sample_prior_2026-10-17.md` §8). A version-4 build refuses a
/// version-5 file; this build reads a version-4 file with the key absent and holds both rungs at
/// the one value, which is what that file meant.
///
/// **Version 6** lowers the built-in repeat-tract outlier weight from 0.20 to 0.07
/// ([`DEFAULT_OUTLIER_WEIGHT`](crate::calling::likelihood::ssr::DEFAULT_OUTLIER_WEIGHT)); no key
/// changes. A `defaulted` weight records the built-in of the build that wrote the file, so this
/// build reads an earlier file's `defaulted` 0.20, and its run takes today's built-in, as
/// `defaulted` asks. A version-5 build refuses a version-6 file, whose `defaulted` 0.07 it would
/// otherwise refuse as a changed number.
///
/// **Version 7** adds a third informational table, `[repeat_tracts_left_out]`: the tracts the
/// repeat-tract fit left out because their reads come from more copies than the reference holds,
/// by depth and by the stutter tail (`doc/devel/ng/spec/parameter_prepass_ssr.md` §4.6.1). No run
/// reads it. A version-6 build refuses a version-7 file that carries it; this build reads a
/// version-6 file with the table absent.
///
/// **Version 8** adds `[misread_after_runs]`, each read group's misread excess after runs
/// (`doc/devel/ng/spec/str_context_error_fit.md` §5). Calling reads it. This build reads a version-7
/// file with the table absent, and every read group then scores under the built-in table.
///
/// **Version 9** adds `repeat_tracts.stutter_multiplier_by_read_group`: each read group's stutter
/// relative to its slippage group's class rates, one row a read group and motif length
/// (`doc/devel/ng/spec/str_library_stutter.md` §7). Calling reads it. A version-8 build refuses a
/// version-9 file; this build reads a version-8 or older file with every multiplier one.
///
/// **Version 10** adds a fourth informational table, `[snp_indel_fit]`: the SNP/indel fit's own
/// numbers exactly as it returned them — the mismapped share, the allele-frequency density, each
/// read group's two error rates and each sample's homozygote excess — which is what a later
/// `estimate-parameters` run starts its fit from (`parameter_prepass_joint_fit.md` §3.3.3). No
/// calling run reads it. A version-9 build refuses a version-10 file that carries it; this build
/// reads a version-9 file with the table absent.
///
/// **Version 11** adds `[population_structure]`: how many genetic groups the cohort was split
/// into and each sample's share in each (`doc/devel/ng/impl_plan/cohort_groups_prior.md`).
/// Calling reads it. A version-10 build refuses a version-11 file that carries it.
///
/// **Version 12** marks a file written after base-quality recalibration (2026-12-09): each read
/// group's `error_probability_multiplier` is 1, warranted `recalibrated`, because every read was
/// charged its read group's measured table when it was walked
/// (`doc/devel/ng/spec/base_quality_recalibration.md` §3.4). No key changes; what changes is what
/// the multiplier means. **A file of version 11 or older is refused**: its multiplier, about 5 on
/// tomato, was fitted to cover errors the table now charges, and applying both would count them
/// twice.
///
/// **Version 13** adds `[autozygosity]`: each sample's fitted model of autozygosity along its
/// genome (`doc/devel/ng/spec/local_autozygosity.md` §4.3), written by `estimate-parameters`
/// since 2026-12-24 and by `call-from-psps` before. Calling reads from it only whether the
/// segments were estimated (a row a sample) or not (no row), and reads the segments themselves
/// from the file beside this one. This build
/// reads a version-12 file, which cannot carry the section; a version-12 build refuses a
/// version-13 file.
///
/// **Version 14** adds `[misplacement]`: each read group's misplacement table, its floor and its
/// foreign share without batches (`doc/devel/ng/spec/read_stray.md` §6), written by
/// `estimate-parameters`' first pass and read by calling. A file without it calls every read group
/// with its table absent, as before the section existed.
///
/// **Version 15** lets `estimate-parameters` write `[misplacement]` too: one row for each read
/// group of every sample of 15 reads a position or more, fitted from the site sample each psp's
/// census keeps (`doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §4). Each row says which
/// command wrote it (`fitted_by`, missing on a row the first pass wrote) and, on
/// `estimate_parameters` rows, the `E[1 − p]` its foreign share was divided by and the positions
/// that mean rests on. A version-14 build refuses a version-15 file. From version 15 a row the
/// first pass wrote is a shallow sample's: it never says `own_reads` and never holds a foreign
/// share (plan §5.2), and `call-from-psps` refuses a file of an earlier version for psps walked
/// under the read-stray model.
pub const FORMAT_VERSION: u32 = 15;

/// The format that added `[autozygosity]`, each sample's fitted model of autozygosity along its
/// genome. **A run that writes the section into an older file raises the file's version to this**:
/// format 13 differs from 12 only by the section, so the rest of the file is already valid at 13.
pub const FORMAT_THAT_ADDED_THE_AUTOZYGOSITY: u32 = 13;

/// The format that added `[misplacement]`, each read group's misplacement table. **A run that
/// writes the section into an older file raises the file's version to this**, as for
/// `[autozygosity]`.
pub const FORMAT_THAT_ADDED_THE_MISPLACEMENT: u32 = 14;

/// The format that added `[misplacement]` rows written by `estimate-parameters`, with their
/// `fitted_by` and `E[1 − p]` keys. A file stamped older holds first-pass rows only.
pub const FORMAT_THAT_ADDED_ESTIMATE_PARAMETERS_ROWS: u32 = 15;

/// **The `fitted_from` of a deep read group whose fitted floor is not used**, because the reads do
/// not decide it or it would make most of them another individual's
/// (`misplacement_table::FloorDoubt`). The row has no floor, no foreign share and no classes.
pub const FLOOR_NOT_CREDIBLE: &str = "floor_not_credible";

/// `fitted_by` on a `[misplacement]` row `estimate-parameters` wrote: a deep read group's table,
/// floor and foreign share, fitted from its census.
pub const FITTED_BY_ESTIMATE_PARAMETERS: &str = "estimate_parameters";

/// `fitted_by` on a `[misplacement]` row `estimate-parameters`' first pass wrote; what a row without
/// the key reads as.
pub const FITTED_BY_FIRST_PASS: &str = "first_pass";

/// **Why a parameters file could not be used.**
///
/// **It lives here rather than in the reader**, because it is the module's answer and not one
/// file's: reading the text is only the first of the three ways a file is refused. `validate`
/// refuses a file that parses and means nothing — an inbreeding coefficient outside
/// its range, an allele length variation that does not sum to one — and the bindings check refuses one
/// fitted against a different reference, a different sample list, or a read-group axis with a
/// gap in it (spec §6). Both add variants, and neither belongs to `from_toml`.
///
/// `#[non_exhaustive]` for that reason: this is the house pattern for an error enum a later
/// stage extends ([`ReferenceInfoError`](crate::reference_info::ReferenceInfoError) says so in
/// its own words).
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum ParametersFileError {
    /// The text is not a parameters file: it is not TOML, or it is TOML this shape does not
    /// accept.
    #[error("the parameters file could not be read{}", .in_the_files_words.as_deref().map(|said| format!(": {said}")).unwrap_or_default())]
    Malformed {
        /// The 1-based line the failure is on, where the failure has a position.
        ///
        /// **`None` where the error carries no byte span.** For a file read from its text nothing
        /// measured has produced one — every failure over a swept family of truncated files named
        /// a line (`however_the_file_is_truncated_the_failure_still_names_a_line`) — but the
        /// crate's span is an `Option` and some of its constructors take none, so this cannot be
        /// a bare `usize` without inventing a line for a failure that has no place.
        line: Option<usize>,
        /// What the parser said, kept as the source rather than folded into the message above.
        ///
        /// **Not interpolated into this error's own `Display`.** `thiserror` treats a field
        /// named `source` as the chain's next link, so a message that also printed it would
        /// render the parser's whole diagnostic twice under any chain-walking reporter — and
        /// this crate has one ([`format_error_chain`](crate::error_render::format_error_chain)).
        /// The house pattern for exactly this type is
        /// `SampleSummaryError::ParseToml`, which
        /// names the failure and leaves the detail to the source.
        #[source]
        source: toml::de::Error,
        /// **What the parser said, in the file's own vocabulary** — and `None` wherever it said
        /// something this module has no better word for.
        ///
        /// **Spec §4 chose an existing parser partly for its diagnostics, and for most of the
        /// edits a person makes they are good**: a mistyped key lists the keys expected, a
        /// warrant outside the four lists the four, a mistyped unit lists the three units. **One
        /// shape is not.** A value the key cannot hold is refused as `invalid type: string "two",
        /// expected u8`, or as ``invalid value: integer `-1`, expected u8`` — and `u8`, `f64` and
        /// `u64` appear nowhere in this file, its comments or its spec. Owner's ruling of
        /// 2026-08-30: re-word that one, scoped to it, and leave everything the crate does well
        /// alone.
        ///
        /// **A sentence added rather than a message replaced.** The parser's own diagnostic
        /// carries the line, the column, the offending line of the file and a caret under it, and
        /// nothing here can reproduce those; it stays as this error's `source`. What this adds is
        /// the one clause a geneticist can act on, at the head of the chain.
        ///
        /// **A second shape is re-worded too**: a slippage smoothing only the repeat-tract fit
        /// deleted on 2026-10-16 wrote, which the parser refuses as an unknown variant; the
        /// sentence names that fit and says to fit again.
        ///
        /// **It is `None` for every shape it does not recognise**, so a message this module has
        /// not met degrades to the parser's own rather than to a wrong translation. Both halves of
        /// the message it does recognise are `serde`'s rather than the `toml` crate's, so it is a
        /// `serde` upgrade that could reword them, and one that did would lose the clause instead
        /// of mistranslating it. `a_wrong_type_is_reported_in_the_files_own_words` is what would
        /// notice.
        in_the_files_words: Option<String>,
    },
    /// The file parses, spells this shape, and says something no run can mean.
    ///
    /// **A different failure from [`Self::Malformed`], and it carries no line.** That one comes
    /// from a parser holding a byte span; this one comes from walking a value that no longer
    /// remembers where it was written. What it carries instead is the key's full path in the
    /// file's own spelling, which a reader can search for. See [`ParametersFile::validate`].
    #[error("the parameters file cannot be used: {field} {problem}")]
    Meaningless {
        /// The key's path as the file spells it — `inbreeding.by_sample[sample = "TS-1"]`.
        field: String,
        /// What is wrong with it, naming the offending value.
        problem: String,
    },
    /// The file is a usable parameters file and it was fitted from something that is not this
    /// run — spec §6's first three bindings, which refuse.
    ///
    /// **Nothing is wrong with the file.** [`Self::Meaningless`] says a run cannot mean this;
    /// this says *this* run cannot use it, and another run could. Which is why it names both
    /// values rather than one: a reader has to see what the file was fitted on **and** what they
    /// are pointing it at before they can tell which of the two is the mistake.
    ///
    /// **It carries both values where the census's own refusal carried neither.** The census's
    /// staleness verdict one level down was a field name with the two values it compared already
    /// discarded. Spec §9's sentence says this refusal is "in the shape the census's own refusal
    /// already uses", and that sentence is wrong about the shape: §6 and §13's fourth test both
    /// ask for the field *and* the two values that differ, and a bare field name cannot answer
    /// *which of my three references was this fitted on*. **Owner's ruling of 2026-08-30: exceed
    /// the census.** (The verdict it was compared against, `Freshness`, went when the census
    /// sidecar was removed (`psp_census_pair.md`); what the census refuses on now is
    /// [`CensusVerdict`](crate::run::CensusVerdict).)
    #[error(
        "the parameters file was fitted from other inputs: {field} is {in_the_file} in the file \
         and {in_the_run} in this run{which_differ}"
    )]
    FittedFromOtherInputs {
        /// **The key's path as the file spells it**, the same vocabulary [`Self::Meaningless`]
        /// names — `fitted_from.samples[1]`,
        /// `fitted_from.read_groups[read_group = 2].library` — so that a reader meets one way of
        /// being pointed at a line and can find it by searching the file they hold.
        field: String,
        /// What the file says it is, rendered — quoted where it is a name, bare where it is a
        /// count.
        in_the_file: String,
        /// What this run has instead, rendered the same way.
        in_the_run: String,
        /// **Which entries of two lists differ**, as the end of the sentence, with its own
        /// opening `: `; empty where the two values are single values, which need no more.
        ///
        /// **A field of its own and not the tail of `in_the_run`**, because the sentence closes
        /// with "in this run" after that value: with the clause inside it the refusal read
        /// "…the file was fitted for 1 of its own ("HG004") this run does not have in this run"
        /// (review of 2026-12-25).
        which_differ: String,
    },
}

impl ParametersFileError {
    #[cfg(test)]
    /// **The line the failure is on, where it has one** — the one question every variant can
    /// answer, so that a caller reporting a bad file need not match on which kind of bad it is.
    ///
    /// The field is public too, for a caller that is already matching; this is the shorthand for
    /// the many that are not.
    #[must_use]
    pub fn line(&self) -> Option<usize> {
        match self {
            Self::Malformed { line, .. } => *line,
            // **A refusal that walked a parsed value has no position to give**, which is why
            // this returns an `Option` rather than a `usize`. See [`ParametersFile::validate`].
            // A binding refusal has none either, and for a further reason: the file is not the
            // thing that is wrong, so there is no line in it to send anyone to.
            Self::Meaningless { .. } | Self::FittedFromOtherInputs { .. } => None,
        }
    }

    #[cfg(test)]
    /// What the parser itself said, rendered — the line, the column, the offending line of the
    /// file and a caret under it.
    ///
    /// **A reporter that walks the source chain gets this for free** and does not need it; it is
    /// here for a caller that wants the parser's own diagnostic without walking, and for this
    /// module's tests, which check the line this type reports against the line that rendering
    /// names.
    #[must_use]
    pub fn rendered_by_the_parser(&self) -> String {
        match self {
            Self::Malformed { source, .. } => source.to_string(),
            // No parser was involved: these refusals are about what the file says and what it
            // was fitted from, not about how it is written, and their own `Display` carries the
            // whole of each.
            Self::Meaningless { .. } | Self::FittedFromOtherInputs { .. } => self.to_string(),
        }
    }
}

/// What a number entitles a score to claim, as the file spells it.
///
/// **The file's own spelling of [`Provenance`](crate::parameter_estimation::Provenance)**,
/// which already has these four states and already ranks `Supplied` below `Borrowed` — a number
/// the run was handed says nothing about *this* data, where a borrowed one is at least a
/// measurement of a neighbouring grain (spec §2). A separate enum rather than serde attributes
/// on that one, because the file's spelling is a compatibility surface and the in-memory enum's
/// variant names are not: renaming a variant should not silently re-interpret every file on
/// disk. **`every_enum_variant_spells_as_the_file_says` is what makes that guarantee real** —
/// the round-trip test cannot, because it moves both sides of a rename at once.
///
/// **This word is reserved for these five states.** Where a repeat tract's numbers record how
/// much of a period's curve was mixed into the stratum's own answer, that is *smoothing*, not a
/// warrant, and it is spelled so ([`LevelSmoothing`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Warrant {
    /// Estimated from this grain's own data.
    FittedHere,
    /// Too little data at this grain, so the mean of the sample's other read groups was taken.
    Borrowed,
    /// The run was handed this value rather than fitting it.
    Supplied,
    /// Nothing could be fitted and nothing was supplied, so a stated constant was used.
    Defaulted,
    /// Set by the base-quality recalibration: the error-rate multiplier is 1 because each read was
    /// charged its read group's measured table when it was walked
    /// (`doc/devel/ng/spec/base_quality_recalibration.md` §3.4). Written `recalibrated`.
    Recalibrated,
}

/// **A number, what entitles a score to claim it, and how much data stood behind it** — the
/// file's spelling of [`Estimate<T>`](crate::parameter_estimation::Estimate), and the one
/// shape every four-state-warranted number in the file is written in.
///
/// **One shape rather than a value and a warrant side by side**, so that a reader who has
/// understood one warranted number has understood all of them. The flat alternative —
/// `error_probability_multiplier = 1.0324` beside `warrant = "fitted_here"` — reads better in a
/// row that holds exactly one such number and worse everywhere else, because it needs a
/// different suffixed key each time; and two spellings of one idea is what this shape exists to
/// remove.
///
/// **The evidence count names its own unit, in the file** ([`EvidenceCount`]), because the unit
/// differs by quantity and a reader cannot be sent to the source to find it. That is not a
/// hypothetical: this comment said "reads for a per-read rate, windows for an inbreeding
/// coefficient" and **both halves were wrong** — the inbreeding coefficient counts covered
/// positions and the repeat-tract substitution rate counts bases compared, neither of which is a
/// read, and a window is 100,000 bases. A count whose unit lives only here is a count nobody can
/// compare.
///
/// **It is absent where no fit produced one**, never zero: the tract ladder's stated
/// concentration is a median over strata rather than an estimate with a sample size, and the
/// repeat-tract outlier weight is a stated constant.
///
/// # Five numbers in this file say where they came from some other way
///
/// The four-state ladder is not the only thing that can stand behind a number, and forcing it
/// onto a quantity with a better answer would be inventing one. **None of these five carries a
/// [`Warrant`]**, and each has its own settled word:
///
/// - **a contamination fraction** stands on its two evidence counts, because *measured and found
///   clean* and *not measured* are both a fraction near zero and only the counts tell them apart
///   (spec §5);
/// - **the ordinary-site prior's two concentrations** carry [`OrdinarySitePrior::rung`], which
///   says which rung of the ladder produced them;
/// - **a slippage number** carries its *origin* — [`LevelOrigin`] and [`SharesOrigin`], how much
///   of its period's curve went into it — because a level fitted from 8,000 slipped reads and a
///   level interpolated off a curve through four cells are the same `f64`;
/// - **an allele length variation** is placed rather than annotated: *which table it is in* says whether
///   it is a stratum's own fit, its period's pool, or neither;
/// - **a read group's slippage group** is the run's own declaration and is not estimated at all.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WarrantedValue {
    /// The number itself.
    pub value: f64,
    /// What entitles a score resting on it to claim what it claims.
    pub warrant: Warrant,
    /// How much data stood behind it, **naming the unit it counts in** — absent where no fit
    /// produced a count, never zero.
    pub observations: Option<EvidenceCount>,
    /// **How far the value would typically move if the same kind of data were drawn again**, on
    /// the value's own scale — absent where nothing determined the value or no error is computed
    /// for it (`doc/devel/ng/spec/fit_precision.md` §5.2). It comes from the curvature of the
    /// fit's log-likelihood, or for a counted rate from the binomial spread of the count, and near
    /// a bound of the value's range it is not the spread of a normal distribution.
    pub standard_error: Option<f64>,
}

/// **How much data stood behind a number, in the unit that number counts in.**
///
/// **A variant per unit rather than a bare integer**, so the unit reaches the person reading the
/// file rather than living in a doc comment they will not open: `observations = { reads = 812344 }`
/// against `observations = { covered_positions = 1806 }`. The three units differ by orders of
/// magnitude on the same cohort, so a reader comparing two numbers' evidence without knowing
/// which is which is not comparing anything.
///
/// **A new quantity with a new unit adds a variant here**, which is a deliberate act, rather than
/// silently reusing a word that means something else.
///
/// # It is read by hand, and the reason is one message
///
/// `Serialize` is derived and `Deserialize` is not (`from_toml`'s `AUnitAndItsCount`). Under the
/// derive, an `observations` table left empty is refused with *wanted exactly 1 element, found 0
/// elements* — which names neither the key nor any of the three units, and "element" is the
/// parser's word for a key of a table rather than for anything in this file.
/// **And that is the path the file's own header invites**: it tells a reader who changes a number
/// to "change its warrant to `supplied` and delete its `observations`", and a reader who empties
/// the braces instead of deleting the key lands exactly there. Owner's ruling of 2026-08-30, one
/// of two message shapes re-worded and the only one worth a hand-written reader.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceCount {
    /// Reads — what a per-read rate is fitted over, as
    /// `parameter_estimation::generic::fallback` counts them.
    Reads(u64),
    /// Reference positions the sample's reads covered — what an inbreeding coefficient is fitted
    /// over (`parameter_estimation::generic::runs`, summed across windows of 100,000 bases).
    CoveredPositions(u64),
    /// Bases inside repeat tracts that were compared against the reference — what a repeat-tract
    /// substitution rate is fitted over (`parameter_estimation::ssr`).
    BasesCompared(u64),
}

impl EvidenceCount {
    /// How much evidence, with the unit dropped — for the one caller that has to ask *is there
    /// any* rather than *how much of what*.
    ///
    /// **A count of zero is not a small measurement**, and that is what the caller uses this for:
    /// the writer leaves the key out entirely rather than writing `{ covered_positions = 0 }`,
    /// which this file's own header would have a reader take as *measured over no genome at all*.
    #[must_use]
    pub fn count(self) -> u64 {
        match self {
            Self::Reads(count) | Self::CoveredPositions(count) | Self::BasesCompared(count) => {
                count
            }
        }
    }
}

/// **Every number calling runs on, as one file.**
///
/// **Every struct in this module refuses a key it does not know**
/// (`#[serde(deny_unknown_fields)]`), and that is a decision rather than a default. The file is
/// meant to be hand-edited (spec §1.2 goal 3), and serde's ordinary behaviour is to discard an
/// unrecognised key in silence — which on an `Option` field reads a one-letter typo back as
/// *absent*, and absence is data here (spec §5). A mistyped `curv` table would say *this
/// stratum's period had no curve*, which is a fitted fact, with no diagnostic. **The cost is
/// that a file written by a later build, carrying a key this one does not know, is refused
/// rather than partially read.** For a file where a dropped key changes what a number means,
/// refusing loudly is the safer of the two; [`FORMAT_VERSION`] is where a migration policy would
/// go if one is ever needed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ParametersFile {
    /// Which version of this format the file is written in — [`FORMAT_VERSION`] for a file this
    /// build wrote.
    pub format_version: u32,
    /// How many copies of the genome the run called against. **A property of the run rather
    /// than of the fit**, written so that a supplied file cannot be paired with a run at a
    /// different ploidy without saying so (spec §3.2).
    pub ploidy: u8,
    /// What these numbers were fitted from — and what a run that does not match is refused for
    /// (spec §3.1, §6).
    pub fitted_from: InputsFittedFrom,
    /// How far to trust each library's own base qualities (spec §3.3).
    pub base_quality_calibration: BaseQualityCalibration,
    /// How much of each library's DNA came from somebody else (spec §3.4).
    ///
    /// **Absent means the run is uncontaminated** — no read group identified any fraction, so the
    /// read likelihood computes its plain formula, which is the *simple* case for that model and
    /// not the weak one. **A table of zeros is a different claim** and a reader that writes one
    /// for an uncontaminated run has said every library was measured and found clean, which
    /// nothing measured (spec §5, first row). This is the first of §5's five states and the only
    /// one expressed by a whole section going missing.
    pub contamination: Option<Contamination>,
    /// Who was sequenced beside whom — the population a contaminating read is drawn from
    /// (spec §3.4).
    pub sequencing_batches: SequencingBatches,
    /// How inbred each sample is (spec §3.5).
    pub inbreeding: Inbreeding,
    /// **Each sample's share in each of the cohort's genetic groups** — read by calling
    /// (`doc/devel/ng/impl_plan/cohort_groups_prior.md`). Absent in a file written before version
    /// 11 and wherever no group fit ran; every sample is then judged against the cohort pooled.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub population_structure: Option<PopulationStructure>,
    /// What the SNP/indel prior is seeded from (spec §3.6).
    pub ordinary_site_prior: OrdinarySitePrior,
    /// **The duplicated class's numbers, for a human** — informational: a calling run reads none
    /// of it (`parameter_prepass_joint_fit.md` §2.1.3). Absent where the run did not fit the class,
    /// and in a file written before version 4.
    pub duplicated_positions: Option<FittedDuplicatedPositions>,
    /// **The SNP/indel fit's own numbers, as it returned them** — informational: a calling run
    /// reads none of it; a later `estimate-parameters` run starts its fit from it. Absent where the
    /// file was not written by a fit, and in a file written before version 10.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub snp_indel_fit: Option<SnpIndelFitAsReturned>,
    /// **The tracts the repeat-tract fit left out, and why** — informational: a calling run reads
    /// none of it (`parameter_prepass_ssr.md` §4.6.1). Absent where the file was not written by a
    /// fit, and in a file written before version 7.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repeat_tracts_left_out: Option<RepeatTractsLeftOut>,
    /// **Each read group's misread excess after runs** (`str_context_error_fit.md` §5) — read
    /// by calling. Absent in a file written before version 8, and then every read group scores
    /// under the built-in defaults.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub misread_after_runs: Option<MisreadAfterRuns>,
    /// **Each sample's model of autozygosity along its genome** (`local_autozygosity.md` §4.3),
    /// written by `estimate-parameters`. Calling reads the coefficients from the segments file
    /// beside this one; from this section it reads only whether they were estimated: a row a
    /// sample says they were, no row that they were not, and a file without the section does not
    /// say, which `call-from-psps` refuses.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub autozygosity: Option<Autozygosity>,
    /// **Each read group's misplacement table** (`read_stray.md` §3, §5, §6) — read by both calling
    /// commands whenever the read-stray model is on, as it is by default. Written by
    /// `estimate-parameters` for the deep samples' read groups and by `estimate-parameters`' first pass,
    /// each row saying which ([`MisplacementReadGroupRow::fitted_by`]). Absent where neither wrote
    /// it; then every read group's table is absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub misplacement: Option<Misplacement>,
    /// How often a read slips a repeat, and what lengths a tract's chromosomes are spread over
    /// (spec §3.7).
    pub repeat_tracts: RepeatTracts,
    /// The numbers no fit produces, written out rather than left in the binary (spec §3.8).
    pub stated_constants: StatedConstants,
    /// What the run counted as a repeat (spec §3.9).
    ///
    /// **Absent means the file does not say**, and a reader must not read that as *the
    /// defaults* — §5's rule, and this is its sixth row. A file written by a build older than
    /// this section, or written by hand, records no routing at all. Every run this build makes
    /// writes one, except a `--generic-path-only` run, which asked no catalog anything
    /// (`command_line.md` §4.4.1).
    pub repeat_routing: Option<RepeatRouting>,
}

/// **The thresholds a run used to decide which stretches of the reference are repeat tracts**
/// (spec §3.9; `run_ssr_observations.md` §2).
///
/// A repeat catalog is built below every floor a caller routes on, so a run picks its own line
/// inside that gap and two runs over the same reference and the same catalog can analyse
/// different ground. Nothing else in this file would say so.
///
/// **A property of the run and not of the fit**, like the ploidy of §3.2 — which is why it is a
/// section of its own rather than part of `[fitted_from]`, whose every mismatch either refuses
/// the file or demotes it. A routing difference does neither: the numbers are as warranted as
/// they ever were, and only the ground they are applied to has moved.
///
/// **Six of the nine have flags on `call-from-alignments`**; the other three are written
/// anyway, because a record that omitted them would not say what the run actually asked the
/// catalog for.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RepeatRouting {
    /// The fewest motif copies a tract needs, one per period 1 to 6 — `--min-copies`.
    pub min_copies: [u32; 6],
    /// The shortest repeat unit routed as a repeat — `--min-period`.
    pub min_period: u8,
    /// The longest — `--max-period`.
    pub max_period: u8,
    /// Longer than this and a tract is a satellite, which neither caller speaks for —
    /// `--max-str-len`.
    pub max_str_len: u64,
    /// Longer than this, from its first repeat's start to the furthest end of any of them,
    /// and an STR bundle is a satellite —
    /// `--max-str-bundle-len` (`str_bundle_loci.md` §5.2).
    ///
    /// **`None` is a file written before the bundle cap existed**, which says nothing about
    /// it — absence is not the default, as for the whole section. Every run this build makes
    /// writes it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_str_bundle_len: Option<u64>,
    /// How much of a tract must match a perfect tiling of its motif, 0 to 1 — `--min-purity`.
    pub min_purity: f32,
    /// Sequence required each side of a tract. **No flag**: it is pinned at the catalog's own
    /// floor, because the rows below that were never written and so cannot be asked for.
    pub min_flank_bp: u64,
    /// The floor on a scanner's alignment score. **No flag**, and it gates nothing in a run
    /// that reads a catalog file rather than scanning: only a scanner produces the score.
    pub min_score: i32,
    /// Two tracts closer than this are one bundle rather than two loci. **No flag today.**
    pub bundle_threshold: u64,
}

/// **One group of numbers in the file — one thing a fit either did or did not do.**
///
/// The unit the file's opening line counts in, and the grain at which a reader can act: a run
/// either fitted contamination or it did not, where "4,211 of 5,102 numbers" would be a report
/// about how many read groups and strata the cohort has. `what_was_fitted.rs` says which of the
/// file's sections are groups and which are not.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum GroupOfNumbers {
    /// `[base_quality_calibration]` — how far to trust each library's own base qualities.
    BaseQualityCalibration,
    /// `[contamination]` — how much of each library's DNA came from somebody else.
    Contamination,
    /// `[inbreeding]` — how inbred each sample is.
    Inbreeding,
    /// `[ordinary_site_prior]` — what the SNP/indel prior is seeded from.
    OrdinarySitePrior,
    /// `repeat_tracts.slippage_by_stratum_and_group` — how often a read slips a repeat.
    RepeatTractSlippage,
    /// **Both fitted rungs of the tract ladder** — `allele_length_variation_by_stratum` and
    /// `allele_length_variation_by_period` — because they are one answer to *did this run fit what
    /// lengths a tract's chromosomes are spread over*.
    RepeatTractAlleleLengthVariations,
    /// `repeat_tracts.substitution_rate_by_stratum` — how often a base reads wrong inside a
    /// tract.
    RepeatTractSubstitutionRates,
}

/// **How many of this file's groups of numbers a fit produced, and how many it did not.**
///
/// Built by [`ParametersFile::what_the_run_fitted`], which derives it from the file rather than
/// reading a recorded count, so it cannot go stale against the rows below it.
///
/// **⚑ It is not *fitted from this run's own reads*, and only three of the seven groups could
/// say that.** A `warrant` is the word that answers *whose reads*, and four groups carry no such
/// word — see [`GroupOfNumbers::states_whose_reads`], which is where the limit and its
/// consequence for spec §2.1's demotion are written down.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct WhatTheRunFitted {
    fitted: Vec<GroupOfNumbers>,
    not_fitted: Vec<GroupOfNumbers>,
}

// ---------------------------------------------------------------------
// §3.1 — what the numbers were fitted from
// ---------------------------------------------------------------------

/// **The inputs the fit ran on, so that a file cannot be silently paired with the wrong ones.**
///
/// Four bindings and the first three refuse (spec §6): a parameters file fitted against a
/// different assembly gives a plausible VCF with wrong repeat strata; one listing samples the
/// run does not have has its inbreeding coefficients against the wrong plants; one with a gap in
/// the read-group ids drops the highest read group and surfaces as a panic at whichever locus
/// first carries one of that library's reads. The fourth — the census — **demotes rather than
/// refuses**, because a file fitted from a different census of the same cohort is still
/// interpretable, merely less warranted.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InputsFittedFrom {
    /// A digest of the reference the fit ran against. **Refuses on a mismatch.**
    pub reference_digest: String,
    /// The run's samples, by name, in the run's own order — the order every per-sample axis is
    /// written and read in. **Refuses on a mismatch**, naming the samples.
    pub samples: Vec<String>,
    /// The run's read groups, one row each, in dense-index order. **Refuses on a gap.**
    pub read_groups: Vec<ReadGroupRow>,
    /// Which census produced these numbers. **Demotes rather than refuses.**
    pub census: CensusIdentity,
    /// **How each start of the SNP/indel fit ended**, in the order the fit ran them
    /// (`doc/devel/ng/spec/fit_precision.md` §3.5, §5.2) — absent where no SNP/indel fit stands
    /// behind the file: the defaults run, or a file written before version 2. **Not a binding**:
    /// nothing is checked against it; it says how settled the numbers below were when written.
    pub snp_indel_fit_starts: Option<Vec<SnpIndelFitStart>>,
}

/// **One start of the SNP/indel fit, and how it ended.**
///
/// The fit runs from several starting points and keeps the best that did not stop early; a start
/// that ran out of passes is not convergence, and the file says which (spec `fit_precision.md`
/// §3.5).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnpIndelFitStart {
    /// Counted from one, in the order the fit ran its starts.
    pub start: u32,
    /// How it ended.
    pub ended: StartOutcome,
    /// Passes over the data, the final pass not counted — as the run's log prints them.
    pub passes: u32,
    /// For a start that stopped as heading where an earlier one converged, which start that was;
    /// absent otherwise.
    pub agreed_with_start: Option<u32>,
}

/// How one start of the SNP/indel fit ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StartOutcome {
    /// The step still left to the likelihood's maximum was worth less than a thousandth of a
    /// log-likelihood unit (`fit_precision.md` §2), which on every cohort measured put every number
    /// within about a tenth of its standard error of the maximum.
    Converged,
    /// It ran out of passes first. Not convergence.
    AtThePassLimit,
    /// It was heading where an earlier start had converged and stopped there; it does not compete
    /// to be the fit's answer.
    AgreedWithAnEarlierStart,
}

/// One read group of the run: its dense index, and the three names the alignment file gave it.
///
/// **Identity rather than parameters** (spec §12, question 3): nothing here is fitted, and it is
/// in the file because §6 needs something to check the dense read-group axis against. It sits in
/// `[fitted_from]` rather than beside the numbers so that nobody mistakes it for something to
/// edit.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReadGroupRow {
    /// The run's own dense index, `0..n` — what every other section joins on.
    pub read_group: u32,
    /// The `@RG ID` the alignment file declares. **The only place in the file this string
    /// appears**; everywhere else a read group is its index.
    pub declared_id: String,
    /// The `@RG LB`, or the name this project synthesized when the file declared none.
    pub library: String,
    /// The `@RG SM` — which plant these reads came from.
    pub sample: String,
}

/// **Which census these numbers were fitted from, named term by term.**
///
/// The census is a store of evidence built from a psp, and several different censuses can be
/// built from one psp — so a psp has no single census to name, and the terms it was *recorded*
/// under are what identify it
/// (`doc/devel/ng/spec/parameter_prepass_joint_records.md` §6.1).
///
/// **Digested rather than held, and kept term by term rather than as one digest.** The values
/// themselves include a per-stratum locus-count table, which would be the largest thing in the
/// file for a binding whose only use is an equality. One digest over all of them would answer
/// the equality just as well; keeping them apart costs twelve short lines and lets whatever
/// reports the demotion say *which* term differed, in the words
/// [`RecordingTerms::first_disagreement`](crate::parameter_estimation::joint::census::RecordingTerms::first_disagreement)
/// already uses.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CensusIdentity {
    /// One entry a recording term, in the order that type compares them in.
    pub terms: Vec<CensusTerm>,
}

/// One recording term of the census, and a digest of what it held.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CensusTerm {
    /// The term's name, in the words the census's own disagreement report uses.
    pub term: String,
    /// A digest of the term's value, lower-case hex.
    pub digest: String,
}

// ---------------------------------------------------------------------
// §3.3 — per read group, the base-quality calibration
// ---------------------------------------------------------------------

/// **One multiplier on each read's own reported error probability, per read group.**
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BaseQualityCalibration {
    /// One row a read group, in dense-index order.
    pub by_read_group: Vec<BaseQualityCalibrationRow>,
}

/// One read group's base-quality calibration.
///
/// **A multiplier of exactly 1.0 is a legitimate fitted answer as well as the default**, which
/// is why the warrant travels with the value rather than being inferred from it (spec §3.3, §5).
/// A read group with no usable rate gets a multiplier of one marked `defaulted` — never a fitted
/// zero, which would charge every read of that library the error floor.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BaseQualityCalibrationRow {
    /// The run's dense read-group index.
    pub read_group: u32,
    /// What each read's own reported **error probability** is multiplied by — so a value above
    /// one says the instrument was optimistic and the reads are worse than it claimed. **One**
    /// leaves the qualities exactly as reported. It is not a multiplier on the Phred score,
    /// which moves the other way.
    ///
    /// **Its evidence count is in reads, and `RunParameters` is not where to get it.**
    /// [`ReadGroupCalibration`](crate::calling::likelihood::ReadGroupCalibration) is a
    /// multiplier and a provenance and keeps no count, but spec §3.3 asks for one and the fit
    /// produced one: it is on the `Estimate<ErrorRate>` that
    /// [`RunParameters::assemble`](crate::calling::run_parameters::RunParameters::assemble)
    /// reads and does not store. **So the projection from a run (`of_run`) has to be handed that
    /// estimate**, the
    /// same motion the inbreeding coefficient needs.
    pub error_probability_multiplier: WarrantedValue,
}

// ---------------------------------------------------------------------
// §3.4 — per read group, contamination and the batching it was drawn against
// ---------------------------------------------------------------------

/// **How much of each library's DNA came from somebody else.**
///
/// **The grain is the read group, and a row names both it and its library** (spec §3.4): a
/// preparation sequenced over several lanes gives several read groups sharing one library name,
/// and two lanes of one preparation can carry genuinely different fractions, because index
/// hopping happens on a flowcell and not in a tube.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Contamination {
    /// One row a read group, in dense-index order. **Where some read group identified a
    /// fraction, every read group needs a row** — one that identified nothing gets a row with no
    /// `measurement`, which is how the file says *this library was not measured* inside a run
    /// where others were. A run where nobody identified anything has no section at all rather
    /// than a list of unmeasured rows.
    ///
    /// **Two shapes here are not states the file means to have, and both say §5's first state a
    /// second way.** An empty list says "this run is contaminated, and here are none of its read
    /// groups"; a list in which *no* row has a measurement says "contaminated, and nobody
    /// measured anything", which is the uncontaminated run written out longhand. In memory the
    /// second is collapsed on purpose —
    /// [`RunParameters::assemble`](crate::calling::run_parameters::RunParameters::assemble)
    /// turns all-absent views into an empty list and `view()` then takes the uncontaminated
    /// path — so a file spelling it as unmeasured rows and read literally would take the mixture
    /// path instead, with every fraction zero, where absence takes the plain formula.
    ///
    /// **Both are refused by `validate`**, before the table meets the run's dense read-group
    /// axis; no shape can say a `Vec` is non-empty, and none can say *not every row is absent*.
    /// (Not by the reader: that is parsing, and both of these parse.)
    pub by_read_group: Vec<ContaminationRow>,
}

/// One read group, inside a run where **some** read group identified a fraction — and what this
/// one was found to carry, if anything.
///
/// **The second of spec §5's five states lives here**, and it is the one a reader is most likely
/// to collapse: *measured and found clean* and *not measured* both come back as a fraction near
/// zero, and only the evidence tells them apart. In memory that distinction rides on the counts —
/// *either* of them being zero means unmeasured, which
/// [`ContaminationView::was_measured`](crate::calling::likelihood::ContaminationView) has to
/// be asked about; here the
/// unmeasured row simply has no measurement, so there is no fraction to misread and no evidence
/// count to compare against zero.
///
/// **It also removes a wart the in-memory type documents and cannot fix.** A read group that
/// identified nothing still has to carry a `ContaminationSource` there, and neither variant is
/// true of it — `run_parameters.rs` says so in as many words. Here it has none, because it has no
/// measurement to have one on.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ContaminationRow {
    /// The run's dense read-group index.
    pub read_group: u32,
    /// The library this read group's reads were prepared from — several read groups of one
    /// preparation share it, and it is written here because the whole point of the read-group
    /// grain is that two lanes of one library may differ.
    pub library: String,
    /// What the fit found for this read group. **Absent where it identified nothing**, which is
    /// not the same as a fraction of zero.
    pub measurement: Option<ContaminationMeasurement>,
}

/// What a contamination fit found for one read group: how much, and on what evidence.
///
/// **A fraction of zero here is a real answer** — this read group was measured and found clean —
/// because the evidence counts beside it are what say it was measured at all.
///
/// **A measurement whose counts are both zero is writable and is refused by `validate`**, not by the
/// shape. It is exactly the in-memory `UNMEASURED_READ_GROUP`
/// ([`run_parameters.rs`](crate::calling::run_parameters)), so a projection written from the
/// *view* rather than from the fit's estimate would produce one: a row saying *measured* while
/// carrying the evidence of *not measured*, with a `fitted_from_reads_of` that is true of
/// nothing. **`NonZeroU64` would make it unwritable and was not taken**, because a fit that
/// returns an estimate with no evidence behind it would then have no file to be written to at
/// all, and whether that can happen is a question about the contamination estimator rather than
/// about this shape — the round trip on a real fit (`to_run_parameters`'
/// `the_north_star_round_trip`) is where it would show.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ContaminationMeasurement {
    /// The share of this read group's reads that came from another individual.
    pub share_of_reads_from_another_sample: f64,
    /// How many of the panel's varying positions this read group put a read on.
    pub markers_with_reads: u64,
    /// How many reads it put there.
    pub reads_on_markers: u64,
    /// Whose reads the fraction was fitted from. A fraction fitted from this library's own reads
    /// and one fitted from every read of the plant are different claims — the first can say two
    /// libraries of one sample differ, the second cannot.
    pub fitted_from_reads_of: ContaminationFittedFrom,
}

/// Whose reads a contamination fraction was fitted from — the file's spelling of
/// [`ContaminationSource`](crate::parameter_estimation::joint::contamination::ContaminationSource).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ContaminationFittedFrom {
    /// This read group's own reads.
    ThisReadGroupsOwnReads,
    /// Every read of the plant, the answer then copied onto this read group.
    EveryReadOfThisSample,
}

/// **Who was sequenced beside whom, as the run was told** — the population a contaminating read
/// is drawn from.
///
/// **Written even where no contamination was fitted**, because it is a fact about the run rather
/// than about the fit (spec §3.4).
///
/// **Named rows rather than two bare integer arrays**, though the arrays would be a third the
/// size. The two axes are the same type and adjacent, so a positional pair can be exchanged
/// without any file becoming malformed — and crossing them draws a contaminating read's genotype
/// from the wrong population, with no panic and no parse error. A person moving one plant into
/// another batch also has to be able to find that plant's row.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SequencingBatches {
    /// Whether the run declared this batching, or it defaulted to one batch holding everything.
    /// **Two runs under different batchings produce fractions that are not comparable**, and
    /// this is the only thing that can tell a declared batching from an assumed one.
    pub batching_was_declared: bool,
    /// One row a read group.
    pub by_read_group: Vec<ReadGroupBatchRow>,
    /// One row a sample.
    pub by_sample: Vec<SampleBatchRow>,
}

/// Which sequencing batch one read group sits in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReadGroupBatchRow {
    /// The run's dense read-group index.
    pub read_group: u32,
    /// The batch it was sequenced in.
    pub batch: u32,
}

/// Which sequencing batch one sample sits in.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SampleBatchRow {
    /// The sample's name, as the run's read-group table spells it.
    pub sample: String,
    /// The batch it was sequenced in.
    pub batch: u32,
}

// ---------------------------------------------------------------------
// Genetic groups — each sample's share in each
// ---------------------------------------------------------------------

/// **How many genetic groups the cohort was split into, and each sample's share in each**
/// (`doc/devel/ng/impl_plan/cohort_groups_prior.md` §6).
///
/// **One group is written with no rows**: `groups = 1` says the fit ran and found the cohort to
/// be one group, and calling then judges every sample against the cohort pooled. With two or
/// more, every sample of the run has one row, keyed by name as `[inbreeding]` is.
///
/// **The other keys are informational**, written by the fit for a reader and read by nothing: why
/// there is one group, how many markers the fit used, and how far above the noise each axis stood.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PopulationStructure {
    /// How many groups: at least 1.
    pub groups: u32,
    /// Why the cohort is one group, where it is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// The markers the fit used, after keeping one per stretch of genome.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub markers: Option<u64>,
    /// **How far above the noise each axis of variation stands**: the leading eigenvalues of the
    /// samples' similarity matrix with its diagonal set to zero, largest first, each divided by the
    /// edge an axis must clear (the Wigner rule's: 1.5 times the largest eigenvalue pure noise
    /// reaches). Each above one is an axis, up to the fit's limit of six, and `K` axes give
    /// `K + 1` groups.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub eigenvalues_over_noise_edge: Vec<f64>,
    /// The membership fit's rounds, and whether it stopped because the log-likelihood stopped
    /// rising rather than at the round limit.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rounds: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub converged: Option<bool>,
    /// **How many times two groups found were merged** because they differed too little to be
    /// worth separate priors (`cohort_groups_prior.md` §9.6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub merged: Option<u32>,
    /// **Each pair of the final groups' F_ST**, pairs in order `(1, 2), (1, 3), …, (2, 3), …`;
    /// where the groups were merged into one, the last two's. Hudson's, with the part the
    /// frequencies' estimation noise adds taken off.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub fst_between_groups: Vec<f64>,
    /// **The F_ST each pair must reach to be worth separate priors**, in the same order: above
    /// it, the groups' own frequencies give their samples a closer prior than a merged one.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub break_even_fst: Vec<f64>,
    /// **Whether `[inbreeding]`'s fitted coefficients were measured against the groups'
    /// frequencies** at the group markers — written only where every sample had reads enough to
    /// be measured, rather than taken from the SNP/indel fit's homozygote
    /// excess, which the pooled frequencies inflate (`cohort_groups_prior.md` §5). A supplied
    /// coefficient is as given either way.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inbreeding_against_groups: Option<bool>,
    /// One row a sample when `groups` is 2 or more; none when it is 1.
    #[serde(default)]
    pub by_sample: Vec<MembershipRow>,
}

/// One sample's share in each group, in group order, summing to one.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MembershipRow {
    /// The sample's name, as the run's read-group table spells it.
    pub sample: String,
    /// One share a group, each a fraction in `[0, 1]`, summing to one.
    pub membership: Vec<f64>,
}

impl MembershipRow {
    /// The row's path in the file's own spelling, for a refusal that names it.
    pub(super) fn path(&self) -> String {
        format!("population_structure.by_sample[sample = {:?}]", self.sample)
    }
}

// ---------------------------------------------------------------------
// §3.5 — per sample, the inbreeding coefficient
// ---------------------------------------------------------------------

/// **How inbred each sample is** — one row a sample, and **one of the file's two cohort-sized
/// axes**.
///
/// At the top of the committed range, 3,000 samples, this is 3,000 lines and a few hundred
/// kilobytes: negligible beside the VCF it sits next to, and still openable in an editor. **The
/// other cohort-sized axis is the larger by two orders of magnitude** — the repeat-tract
/// substitution rate, keyed by (read group × stratum × ploidy), which spec §9's correction of
/// 2026-08-28 prices at up to 62 MB where this one is 0.44 MB.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Inbreeding {
    /// One row a sample, in the run's sample order. **At least one is required** — a run has at
    /// least one sample, so an empty list is a run whose sample order went missing rather than a
    /// run with none, which is what
    /// [`RunParameters::assemble`](crate::calling::run_parameters::RunParameters::assemble)
    /// asserts in release. **Refused by `validate`**, alongside the contamination table's two empty
    /// shapes and for the same reason: no shape can say a `Vec` is non-empty.
    pub by_sample: Vec<InbreedingRow>,
}

/// One sample's inbreeding coefficient.
///
/// **The name is written beside the value, not just the order**, because the order is the run's
/// and a file carrying only an order would be silently wrong against a re-ordered sample list
/// (spec §3.5).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InbreedingRow {
    /// The sample's name, as the run's read-group table spells it.
    pub sample: String,
    /// The coefficient itself, a fraction in `[0, 1)`. Its evidence count is in **covered
    /// reference positions** — `chain.covered_positions_total()`, summed across windows of
    /// 100,000 bases (`parameter_estimation/generic/runs.rs`,
    /// `parameter_estimation/generic/fallback.rs`). **Not a window count**, which the runs model
    /// keeps separately and which is smaller by up to five orders of magnitude.
    ///
    /// **The warrant exists upstream and the seam into calling drops it.** The pre-pass produces
    /// an `Estimate<InbreedingF>`; the seam is
    /// [`RunParameters::assemble`](crate::calling::run_parameters::RunParameters::assemble),
    /// which takes a bare `Vec<InbreedingF>`. So **the projection from a run (`of_run`) has to be
    /// handed the estimates rather than that vector**, or every sample's coefficient reads as supplied when
    /// it was fitted.
    pub inbreeding_coefficient: WarrantedValue,
}

impl InbreedingRow {
    /// The row's path in the file's own spelling, for a refusal that names it —
    /// `inbreeding.by_sample[sample = "TS-1"]`.
    pub(super) fn path(&self) -> String {
        format!("inbreeding.by_sample[sample = {:?}]", self.sample)
    }
}

// ---------------------------------------------------------------------
// §3.6 — the ordinary-site prior's seed
// ---------------------------------------------------------------------

/// **What the SNP/indel prior is seeded from: two concentrations and which rung of the ladder
/// they came from.**
///
/// **Written as the seed, not as the moments it came from** (spec §3.6). The seed is built once
/// per run from two integrals of the fitted frequency density, and what varies per locus is only
/// how it is spread across that locus's alleles. Writing the moments instead would mean the
/// reader re-deriving the seed, and any change to that derivation would silently re-interpret
/// every existing file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OrdinarySitePrior {
    /// The reference allele's concentration.
    pub reference_concentration: f64,
    /// The concentration shared out across whatever alternative alleles a locus carries.
    /// **Exactly zero is a real answer** — a fully invariant cohort — and is not floored on the
    /// way in or out; the flooring belongs to the per-locus expansion.
    pub alternative_concentration_total: f64,
    /// Which rung of the ladder the pair came from.
    pub rung: SeedRung,
    /// **What the seed was read off, for a human** — informational: a calling run reads none of it
    /// (spec §3.6, amended 2026-10-16). Absent where the run fitted no density — every rung but
    /// [`SeedRung::FittedCurve`] — and in a file written before version 4.
    pub fitted_density: Option<FittedDensity>,
}

/// **`[ordinary_site_prior.fitted_density]`: the frequency density the seed was read off**, its four
/// numbers, the share of positions segregating above `stated_frequency`, and the two integrals the
/// seed is built from (`parameter_prepass_joint_fit.md` §2.1.3).
///
/// **The invariant share and the first shape can trade against each other**: the data fix how many
/// positions carry an allele at a frequency they can see, not how many carry one at all. Where they
/// cannot tell the two apart, both are marked `separately_determined = false` and carry no
/// standard error, and the share above `stated_frequency` is the number to quote.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FittedDensity {
    /// The frequency a share must lie above for the reads to see it: 0.01.
    pub stated_frequency: f64,
    pub invariant_share: PairedNumber,
    pub fixed_non_reference_share: InformationalNumber,
    pub segregating_shape_a: PairedNumber,
    pub segregating_shape_b: InformationalNumber,
    pub share_segregating_above_stated_frequency: InformationalNumber,
    pub expected_heterozygosity: InformationalNumber,
    pub expected_alternative_frequency: InformationalNumber,
}

/// **`[duplicated_positions]`: the duplicated class's numbers** — the share of positions some sample
/// carries an extra copy of, the carrier Beta's two shapes, and the share of positions duplicated
/// in more than `stated_frequency` of the panel (`parameter_prepass_joint_fit.md` §2.1.3).
///
/// **The share and the carrier Beta's first shape can trade against each other**, as the density's
/// pair does; marked the same way, and the share above `stated_frequency` is then the one to quote.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FittedDuplicatedPositions {
    /// The share of the panel a duplication must be carried by for the reads to see it: 0.01.
    pub stated_frequency: f64,
    pub duplicated_share: PairedNumber,
    pub carrier_shape_a: PairedNumber,
    pub carrier_shape_b: InformationalNumber,
    pub share_with_carriers_above_stated_frequency: InformationalNumber,
}

/// **`[snp_indel_fit]`: the SNP/indel fit's own numbers, exactly as it returned them**
/// (`parameter_prepass_joint_fit.md` §3.3.3). Informational: no calling run reads it.
///
/// **Why the numbers are here a second time.** Elsewhere the file holds them only as calling reads
/// them: an ordinary-position error rate as a multiplier on the library's own qualities, a
/// homozygote excess as an inbreeding coefficient that `--inbreeding` may have replaced, the density
/// only where the prior was seeded from its curve — and the mismapped share and each read group's
/// mismapped error rate not at all. A later fit of the same cohort grown by a few samples starts
/// from these, and needs them unconverted.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnpIndelFitAsReturned {
    /// The share of kept positions the fit took to be mismapped.
    pub mismapped_share: f64,
    /// The share of positions where the population carries only the reference base.
    pub invariant_share: f64,
    /// The share where it carries only a non-reference base.
    pub fixed_non_reference_share: f64,
    /// The two shapes of the Beta over the positions that segregate.
    pub segregating_shape_a: f64,
    pub segregating_shape_b: f64,
    /// One row a read group the fit scored.
    pub by_read_group: Vec<SnpIndelFitReadGroupRow>,
    /// One row a sample the fit scored.
    pub by_sample: Vec<SnpIndelFitSampleRow>,
}

/// One read group's two error rates in `[snp_indel_fit]`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnpIndelFitReadGroupRow {
    pub read_group: u32,
    /// How often a read misreads a base at an ordinary position.
    pub ordinary_error_rate: f64,
    /// How often a read disagrees with the reference at a mismapped position.
    pub mismapped_error_rate: f64,
}

/// One sample's homozygote excess in `[snp_indel_fit]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SnpIndelFitSampleRow {
    pub sample: String,
    pub homozygote_excess: f64,
}

/// **`[repeat_tracts_left_out]`: the tracts the repeat-tract fit did not learn stutter from**, and
/// why (`parameter_prepass_ssr.md` §4.6.1). Informational: a calling run reads none of it, and
/// every left-out tract is still called.
///
/// Two rules leave a tract out besides the guard: its reads far exceed what one copy gives (the
/// depth rule), or far more of them sit off both alleles of the genotype each sample's reads favour than
/// its class's slip rate allows (the stutter-tail rule). Either marks a tract whose reads come from
/// more copies than the reference holds, which the fit could only explain as slippage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RepeatTractsLeftOut {
    /// **How many reads the typical tract would have, summed over samples, if every read reaching
    /// it crossed it**: what the depth rule compares a tract with. Absent where the rule did not run
    /// or no read crossed a tract.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub typical_depth: Option<f64>,
    /// The depth rule's settings; absent where it did not run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub depth_rule: Option<DepthRuleSettings>,
    /// The stutter-tail rule's settings; absent where it did not run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stutter_tail_rule: Option<StutterTailRuleSettings>,
    /// Per motif length the stutter-tail rule ran on, its rounds and whether it settled.
    pub stutter_tail_by_period: Vec<StutterTailPeriodRow>,
    /// One row a class: the tracts the fit read and the tracts each rule left out.
    pub by_stratum: Vec<TractsLeftOutRow>,
}

/// **`[misread_after_runs]`: how much more often each read group's reads misread a base after
/// a long run of one base when they were sequenced through it** (`str_context_error_fit.md` §5).
/// Calling reads it: every read group with rows is scored under them, one with none under the
/// built-in table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MisreadAfterRuns {
    /// One row per read group and entry of the table.
    pub entries: Vec<MisreadAfterRunRow>,
}

/// **`[misplacement]` — each read group's misplacement table** (`read_stray.md` §3.2, §5, §6).
/// The default is the section with no row.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Misplacement {
    /// One row a read group, by sample name and then the read group's index in its sample.
    pub read_groups: Vec<MisplacementReadGroupRow>,
    /// One row a class with an entry, in the read groups' order and then by class.
    #[serde(default)]
    pub classes: Vec<MisplacementClassRow>,
}

/// One read group's shape, how its table was fitted, its floor and its foreign share.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MisplacementReadGroupRow {
    /// Its index among its sample's read groups, in the psp header's order: the same whatever
    /// order the run named the psps in.
    pub read_group: u32,
    /// The sample it belongs to.
    pub sample: String,
    /// Its highest MAPQ, which defines its top class.
    pub top_mapq: u8,
    /// `B`, its fragment-length bound, in bases.
    pub fragment_bound: u32,
    /// Whether most of its reads are paired.
    pub paired: bool,
    /// `own_reads` (15 reads a position or more), `settled_sites` (shallower, in a cohort), or
    /// why the table is absent: `shallow_alone`, `no_floor`, or [`FLOOR_NOT_CREDIBLE`].
    pub fitted_from: String,
    /// The sites the fit read.
    pub sites: u64,
    /// `φ`, its rate at the top class; absent where the table is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub floor: Option<f64>,
    /// `s`, its foreign share without batches; absent where not fitted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub foreign_share: Option<f64>,
    /// What filled the read group's foreign slot: `floor`, `contamination`, or `none`.
    pub foreign_share_from: String,
    /// Which command wrote the row: [`FITTED_BY_ESTIMATE_PARAMETERS`] or [`FITTED_BY_FIRST_PASS`].
    /// Missing reads as `first_pass`, which is what every row of a format-14 file is, and a
    /// `first_pass` row is written without it.
    #[serde(
        default = "fitted_by_first_pass",
        skip_serializing_if = "is_fitted_by_first_pass"
    )]
    pub fitted_by: String,
    /// `E[1 − p]`, what the foreign share was divided by (`read_stray.md` §5.2): the cohort's mean
    /// frequency of the reference allele, the sample left out, where the sample is homozygous for
    /// the alternative. Written on `estimate_parameters` rows.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expected_reference_in_foreign: Option<f64>,
    /// The census positions `expected_reference_in_foreign` was averaged over; 0 where it is the
    /// stated 1/3. Written on `estimate_parameters` rows.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_in_foreign_positions: Option<u64>,
}

fn fitted_by_first_pass() -> String {
    FITTED_BY_FIRST_PASS.to_owned()
}

fn is_fitted_by_first_pass(by: &str) -> bool {
    by == FITTED_BY_FIRST_PASS
}

impl Misplacement {
    /// **The rows `estimate-parameters` wrote, with their classes**: the deep read groups'
    /// tables, floors and foreign shares (`read_stray_floor_in_census.md` §4.6).
    #[must_use]
    pub fn fitted_by_estimate_parameters(&self) -> Misplacement {
        self.fitted_by(FITTED_BY_ESTIMATE_PARAMETERS)
    }

    /// **The rows `estimate-parameters`' first pass wrote, with their classes.**
    #[must_use]
    pub fn fitted_by_first_pass(&self) -> Misplacement {
        self.fitted_by(FITTED_BY_FIRST_PASS)
    }

    /// **Each read group's class rows, in the section's order**, keyed by sample name and the
    /// read group's index in its sample. Built once, so that a reader of every read group's
    /// classes does not scan every class row for each read group: a cohort of a thousand samples
    /// of five lanes holds 5,000 read-group rows and about 100,000 class rows.
    #[must_use]
    pub fn classes_by_read_group(
        &self,
    ) -> std::collections::HashMap<(&str, u32), Vec<&MisplacementClassRow>> {
        let mut by_group: std::collections::HashMap<(&str, u32), Vec<&MisplacementClassRow>> =
            std::collections::HashMap::new();
        for class in &self.classes {
            by_group
                .entry((class.sample.as_str(), class.read_group))
                .or_default()
                .push(class);
        }
        by_group
    }

    /// The rows whose `fitted_by` is `by`, and the classes of their read groups.
    fn fitted_by(&self, by: &str) -> Misplacement {
        let read_groups: Vec<MisplacementReadGroupRow> = self
            .read_groups
            .iter()
            .filter(|row| row.fitted_by == by)
            .cloned()
            .collect();
        // A set, not a scan of the rows for each class ([`classes_by_read_group`] says why).
        let kept: std::collections::HashSet<(&str, u32)> = read_groups
            .iter()
            .map(|row| (row.sample.as_str(), row.read_group))
            .collect();
        let classes = self
            .classes
            .iter()
            .filter(|class| kept.contains(&(class.sample.as_str(), class.read_group)))
            .cloned()
            .collect();
        Misplacement {
            read_groups,
            classes,
        }
    }
}

impl MisplacementClassRow {
    /// **One row for each class `table` holds an entry for**, in class order, for read group
    /// `read_group` (its index in its psp header) of `sample`. Both commands that write
    /// `[misplacement]` write a table's classes through this.
    #[must_use]
    pub fn rows_of(
        sample: &str,
        read_group: u32,
        table: &crate::parameter_estimation::misplacement_table::MisplacementTable,
    ) -> Vec<MisplacementClassRow> {
        use crate::parameter_estimation::misplacement_table::{
            ClassWarrant, is_fingerprinted, mapq_part_of, placement_of,
        };
        table
            .entries
            .iter()
            .enumerate()
            .filter_map(|(k, entry)| {
                let entry = entry.as_ref()?;
                Some(MisplacementClassRow {
                    sample: sample.to_owned(),
                    read_group,
                    mapq_part: mapq_part_of(k) as u8,
                    mate: ["in_place", "elsewhere", "unpaired"][placement_of(k)].to_owned(),
                    fingerprint: is_fingerprinted(k),
                    chance: entry.chance,
                    warrant: match entry.warrant {
                        ClassWarrant::Fitted => "fitted",
                        ClassWarrant::PooledOverMates => "pooled_over_mates",
                        ClassWarrant::PooledOverFingerprinted => "pooled_over_fingerprinted",
                        ClassWarrant::PooledOverReadGroups => "pooled_over_read_groups",
                        ClassWarrant::Stated => "stated",
                    }
                    .to_owned(),
                    reads: entry.reads,
                })
            })
            .collect()
    }
}

/// One class's entry in a read group's table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MisplacementClassRow {
    /// The sample of the read group it belongs to.
    pub sample: String,
    /// The read group's index among its sample's read groups.
    pub read_group: u32,
    /// The class's MAPQ part: its band (MAPQ / 10), or 26 for the read group's top MAPQ.
    pub mapq_part: u8,
    /// `in_place`, `elsewhere` or `unpaired`.
    pub mate: String,
    /// Whether the class is of reads carrying the other copy's fingerprint (`read_stray.md` §3.5).
    /// Written only when true; a file without it reads as false.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub fingerprint: bool,
    /// `t_k`.
    pub chance: f64,
    /// `fitted`, `pooled_over_mates`, `pooled_over_fingerprinted`, `pooled_over_read_groups` or
    /// `stated`.
    pub warrant: String,
    /// The reads it was measured on.
    pub reads: f64,
}

/// **`[autozygosity]` — each sample's fitted model of autozygosity along its genome**
/// (`local_autozygosity.md` §3.4, §4.3).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Autozygosity {
    /// **The digest of the segments file `estimate-parameters` wrote beside this one**
    /// (`segments_file.md`), which calling checks before it uses the file. `None` only in a file
    /// written before 2027, which `call-from-psps` refuses.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub segments_file: Option<String>,
    /// One row a sample, in sample-name order, where each sample's inbreeding along the genome was
    /// estimated under the fitted parameters. **No row says that the segments were found before the
    /// fit**, duplicated and inbred ones together, from the psps' segment summaries.
    pub by_sample: Vec<AutozygosityRow>,
}

impl Autozygosity {
    /// **Whether the parameters describe each sample without its duplicated segments**, so that
    /// they can be used only to call it without them too. The model of the rows looks for no
    /// duplicated segment, and a cohort has one sample or more, so a file with rows had none left
    /// out.
    #[must_use]
    pub fn fitted_without_duplicated_segments(&self) -> bool {
        self.segments_file.is_some() && self.by_sample.is_empty()
    }
}

/// One sample's fitted model.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AutozygosityRow {
    /// The sample's name.
    pub sample: String,
    /// How long an autozygous segment lasts on average, in bases.
    pub autozygous_segment_bp: f64,
    /// How long a non-autozygous segment lasts on average, in bases.
    pub non_autozygous_segment_bp: f64,
    /// The share of the sample's sites in the autozygous state, each weighted by the distance it
    /// stands for.
    pub autozygous_share: f64,
    /// The probability a site shows a heterozygote whatever the state.
    pub false_heterozygote_rate: f64,
    /// The share of the sample's sites in heterozygous clusters inside autozygous genome (part of
    /// `autozygous_share`).
    pub cluster_share: f64,
    /// `cohort_frequency` or `own_genotype_frequencies`.
    pub genotype_frequencies: String,
    /// The biallelic SNP sites the model read.
    pub sites: u64,
    /// The segments handed to calling.
    pub segments: u64,
    /// **What the per-sample decision found** (spec §3.6): `segments`, `not_inbred`,
    /// `untrustworthy`, or `declared` (the `[inbreeding]` coefficient the user declared).
    pub outcome: String,
    /// The evidence that the sample is inbred anywhere: the Bayesian information criterion's
    /// difference between the model with no inbred region and the segment model. Above
    /// `model::LEAST_EVIDENCE_OF_INBREEDING_PER_SITE` a site, with cohort frequencies, the sample
    /// is inbred.
    pub evidence_of_inbreeding: f64,
    /// Reliability: the share of sites whose state is decided (probability ≤ 0.1 or ≥ 0.9).
    pub decided_share: f64,
    /// Reliability: expected moves between autozygous and non-autozygous genome per megabase.
    pub expected_switches_per_mb: f64,
    /// The segment model's log-likelihood gain over the model with no inbred region, per site.
    pub likelihood_gain_per_site: f64,
    /// Reliability: sites per megabase.
    pub sites_per_mb: f64,
}

/// Where a base sits after the run a row names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MisreadBase {
    /// The base right after the run.
    NextBase,
    /// One of the 2nd to 20th bases after it.
    FurtherOn,
}

/// One read group's excess at one entry: a range of run lengths and a distance after it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MisreadAfterRunRow {
    /// The run's dense read-group index.
    pub read_group: u32,
    /// The shortest run, in bases, the entry covers.
    pub shortest_run: u64,
    /// The longest; absent for the open top class.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub longest_run: Option<u64>,
    pub base: MisreadBase,
    /// The excess chance of reading the base as one more base of the run (next base only), with its
    /// warrant; its `observations` are the through reads where it was fitted.
    pub as_the_run: WarrantedValue,
    /// The excess chance of reading any other wrong base (any wrong base, further on).
    pub other_wrong: WarrantedValue,
    /// Reads sequenced through the run at the counted positions.
    pub through_reads: u64,
    /// Reads reaching the same positions from the other side.
    pub arriving_first_reads: u64,
}

impl MisreadAfterRunRow {
    /// The row's path in the file's own spelling, for a refusal that names it.
    pub(super) fn path(&self) -> String {
        format!(
            "misread_after_runs.entries[read_group = {}, shortest_run = {}, base = {:?}]",
            self.read_group, self.shortest_run, self.base
        )
    }
}

/// The depth rule's settings as the run used them.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DepthRuleSettings {
    /// A tract is left out above this many times what one copy gives…
    pub times_expected: f64,
    /// …or above the count one copy reaches by chance less than this often, if that is larger.
    pub chance: f64,
}

/// The stutter-tail rule's settings as the run used them.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StutterTailRuleSettings {
    /// A tract is left out when its off-length reads are at least this many times what its class's
    /// slip rate predicts…
    pub times_rate: f64,
    /// …and that many or more would occur by slippage less than this often.
    pub chance: f64,
    /// At most this many rounds of leaving tracts out and refitting.
    pub max_rounds: u64,
}

/// What the stutter-tail rule did at one motif length.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StutterTailPeriodRow {
    pub period: u8,
    /// Rounds that left a tract out.
    pub rounds: u64,
    /// Whether the last fit's test flagged none. False when the rounds ran out first.
    pub settled: bool,
}

/// One class's tracts: how many the fit read, and how many each rule left out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TractsLeftOutRow {
    pub period: u8,
    pub reference_repeats: u64,
    pub fitted: u64,
    /// **Tracts left out because the catalog does not record them as perfect** (spec
    /// `str_interrupted_tracts.md` §2), before the guard. Added in format 9; absent in an older
    /// file, which left none out.
    #[serde(default)]
    pub interrupted: u64,
    pub over_guard_threshold: u64,
    pub too_deep: u64,
    pub in_stutter_tail: u64,
}

/// **A number of an informational table**: its value, and its standard error where the fit gives
/// it one — absent means what it means elsewhere in the file.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InformationalNumber {
    pub value: f64,
    pub standard_error: Option<f64>,
}

/// **One of a pair of numbers the data may not separate**: its value, whether the data separate it
/// from the pair's other number, and its standard error — never present when it is not separately
/// determined, since its curvature error then describes where the trade and the bounds left it,
/// not the population.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PairedNumber {
    pub value: f64,
    pub standard_error: Option<f64>,
    pub separately_determined: bool,
}

/// Which rung produced the seed — the file's spelling of
/// [`SeedRegime`](crate::calling::genotype_prior::SeedRegime), **and it has four states
/// where an earlier draft of this enum had three**.
///
/// The missing one was [`Self::ZeroDiversity`], and it went missing because the upstream enum's
/// own documentation buries it: the variant sits directly under a twenty-line comment block
/// about a variant that was deleted, so it reads as part of that block's epitaph rather than as
/// a state of its own. Nothing caught it until the projection from a run wrote the match that turns one into the
/// other — which is why that match is exhaustive by construction and is now the guard against
/// this whole class of drift.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SeedRung {
    /// Both moments came off the run's own fitted population curve — the top of the ladder.
    FittedCurve,
    /// No population curve was fitted, so the pair is the neutral shape at the heterozygosity
    /// the pre-pass **did** fit.
    NeutralShape,
    /// **The run's measured heterozygosity was exactly zero** — a cohort with no variation at
    /// all, which is a real state and not a failure to fit one.
    ///
    /// The alternative concentration is floored on the way out of the seed builder, so the pair
    /// a run gets here is a legal pair that says nothing about how it was arrived at: **only
    /// this rung says the diversity was zero.** It is not [`Self::NeutralShape`], where a
    /// heterozygosity was fitted and was not zero, and it is not
    /// [`Self::StatedHeterozygosity`], where none was fitted at all.
    ZeroDiversity,
    /// No heterozygosity was fitted either, so the pair rests on a stated species-range
    /// heterozygosity taken from human data. **The rung that must never be silent.**
    StatedHeterozygosity,
}

// ---------------------------------------------------------------------
// §3.7 — repeat tracts
// ---------------------------------------------------------------------

/// **The largest section: how often a read slips a repeat, what lengths a tract's chromosomes
/// are spread over, and how often a base reads wrong inside a tract.**
///
/// Its axes are what matter (spec §3.7). The slippage numbers are keyed by **slippage group**
/// and not by read group, which is what stops the section growing with the number of libraries;
/// the allele length variations are keyed by stratum and by motif period, the two tables the tract
/// ladder's rungs that carry shares are read from.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RepeatTracts {
    /// The between-locus share the tract ladder states where a class has none of its own — the
    /// **bottom** rung's flat shape over whatever lengths the locus offers is held at it. A class's
    /// own shape where the fit could not place the class's F is held at
    /// [`Self::fallback_between_locus_share_with_own_shares`] instead, since format 5; in a file
    /// without that key it is held at this one, as it was before. Checked as a
    /// [`BetweenLocusShare`] by validation: strictly between 0 and 1, and above about 5.6×10⁻³⁰⁹,
    /// below which its concentration is infinite.
    ///
    /// **Its warrant is what tells the run's own median from the stated constant**, and without
    /// it the two are the same line: the median of the Fs a run fitted can land on exactly 0.5,
    /// which is also the F of `STATED_FLAT_CONCENTRATION`, and spec §8 counts this among the
    /// three numbers with an honest default that must be marked `defaulted` when it is one. It is
    /// the same reason the calibration multiplier carries a warrant beside a value of one. Its
    /// observation count is absent: a median over strata is not an estimate with a sample size.
    ///
    /// **The warrant is about this number, not about the locus that ends up using it**, which is
    /// why a run's own median is written `fitted_here` rather than `borrowed` even though every
    /// tract that reads it is one the run fitted nothing for. Which rung a *tract* landed on is
    /// [`AlleleLengthVariationRung`](crate::parameter_estimation::joint::stratum_fits::AlleleLengthVariationRung),
    /// carried per locus; this warrant answers the different question of whether the number in
    /// the file came out of this run's data or out of the binary.
    pub fallback_between_locus_share: WarrantedValue,
    /// **The between-locus share a class's own fitted shares are held at where the fit could not
    /// place the class's F** — the tract ladder's second rung, and every class of a one-sample
    /// fit. The run's own median where any class has an F, written `fitted_here` exactly as
    /// [`Self::fallback_between_locus_share`] is; otherwise the built-in one half, `defaulted`
    /// (`STATED_OWN_SHARES_CONCENTRATION`). The two keys hold different constants because they
    /// hold different shapes: ten chromosomes keep a flat shape from leaning homozygous, while a
    /// class's real shares need about one to match how often a genome's two copies agree
    /// (`doc/devel/reports/ng_str_single_sample_prior_2026-10-17.md` §8).
    ///
    /// **Absent in a file written before format 5**, and a reader then holds the second rung at
    /// [`Self::fallback_between_locus_share`], which is what that file was written to mean. Every
    /// file this build writes carries it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fallback_between_locus_share_with_own_shares: Option<WarrantedValue>,
    /// Which set of slippage numbers each read group's reads are drawn under. **The run's own
    /// declaration, not something inferred.**
    pub slippage_group_by_read_group: Vec<SlippageGroupRow>,
    /// One row a `(stratum × slippage group)`. **A pair with no row is a slippage group that put
    /// no read in that stratum** — never a zero slip rate (spec §5).
    pub slippage_by_stratum_and_group: Vec<SlippageRow>,
    /// One row a stratum — the tract ladder's **top** rung, or its second where the row has no
    /// between-locus share. **Only a stratum fitted on its own tracts has one**: a stratum
    /// furnished from its period's slippage curves carries no allele length variation at all, by
    /// construction, and that absence is what the pooled rung exists to answer. So absence here
    /// is data, not a hole.
    pub allele_length_variation_by_stratum: Vec<StratumAlleleLengthVariationRow>,
    /// One row a motif period — the tract ladder's **pooled** rung, present only where the run
    /// asked for it.
    pub allele_length_variation_by_period: Vec<PeriodAlleleLengthVariationRow>,
    /// How often a base reads wrong inside a tract, per `(read group × stratum × ploidy)`.
    pub substitution_rate_by_stratum: Vec<SubstitutionRateRow>,
    /// **Each read group's stutter multiplier, one row a `(read group × motif length)`**
    /// (`str_library_stutter.md` §7): its reads slip at the class rate of its slippage group times
    /// this, held below 0.95. Since format 9 a file that fitted any class has a row for every read
    /// group at every motif length it fitted a class of; absent in an older file, which a reader
    /// takes as every multiplier one.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stutter_multiplier_by_read_group: Vec<StutterMultiplierRow>,
}

/// Which slippage group one read group's reads are drawn under.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SlippageGroupRow {
    /// The run's dense read-group index.
    pub read_group: u32,
    /// The set of read groups this one slips alike with. The default is one group holding every
    /// read group.
    pub slippage_group: u32,
}

/// **One `(stratum × slippage group)`'s three slippage numbers, and where each came from.**
///
/// A level fitted from 8,000 slipped reads and one read off a curve through four cells are the
/// same `f64`, and a consumer that weighs them alike is treating an interpolation as a
/// measurement — which is why how much curve went into each number travels beside it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SlippageRow {
    /// How many bases one repeat unit of this stratum is.
    pub period: u8,
    /// How many copies of it the reference carries — the bin this stratum is.
    pub reference_repeats: u64,
    /// Which slippage group these numbers are for.
    pub slippage_group: u32,
    /// How often a read reports a tract length other than its allele's.
    pub share_of_reads_that_slip: f64,
    /// Of the reads that slip, the share showing a **shorter** tract.
    pub shorter_share: f64,
    /// How fast two-repeat slips fall off against one-repeat slips.
    pub fall_off: f64,
    /// Where [`Self::share_of_reads_that_slip`] came from, and how much of this stratum's own
    /// evidence stood behind it.
    pub share_of_reads_that_slip_origin: LevelOrigin,
    /// Where [`Self::shorter_share`] and [`Self::fall_off`] came from. **Separate from the slip
    /// share's**, because the three numbers are smoothed on their own curves and a stratum can
    /// take its slip share from a curve while keeping its own two shares.
    pub shorter_share_and_fall_off_origin: Option<SharesOrigin>,
    /// **How many samples this stratum's own fit read**, where a large cohort's stratum was fitted
    /// on a subset of its samples (`fit_precision.md` §4.4) — absent where every sample was read
    /// without a subset being drawn, or nothing was fitted here. The `expected_slipped_reads`
    /// beside it are among these samples, and the own-fit errors describe the subset's own fit,
    /// not its distance from a fit on every sample.
    pub samples_fitted_on: Option<u64>,
}

impl SlippageRow {
    /// The row's path in the file's own spelling, for a refusal that names it.
    pub(super) fn path(&self) -> String {
        format!(
            "repeat_tracts.slippage_by_stratum_and_group[period = {}, reference_repeats = {}, \
             slippage_group = {}]",
            self.period, self.reference_repeats, self.slippage_group
        )
    }
}

/// Where a stratum's slippage **level** came from — the file's spelling of
/// [`LevelProvenance`](crate::parameter_estimation::joint::ssr_fit::LevelProvenance).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LevelOrigin {
    /// This stratum's own fit, or a point on its period's penalised curve — and, for a point,
    /// whether this stratum sat inside the curve's fitted range.
    pub smoothing: LevelSmoothing,
    /// How many of this stratum's own reads **its own fitted level** said slipped, and absent
    /// where the stratum has no level of its own because it borrowed. **Absent is not zero.**
    pub expected_slipped_reads: Option<f64>,
    /// **The level's standard error, only where the level written was fitted with this
    /// stratum's reads**: its own fit (`smoothing = "this_stratum"`) or a point on a penalised
    /// curve (`smoothing = { penalised_curve = … }`) — which is every level this build reads.
    pub own_fit_standard_error: Option<f64>,
}

/// Where a stratum's direction split and fall-off came from — the file's spelling of
/// [`SharesProvenance`](crate::parameter_estimation::joint::ssr_fit::SharesProvenance).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SharesOrigin {
    /// How many of this stratum's own reads its own fitted level said slipped, and absent where
    /// nothing was fitted here. **Both shares are proportions over the reads that slipped**, so
    /// this one count sets how precisely the stratum holds either of them.
    ///
    /// **Written separately from [`LevelOrigin::expected_slipped_reads`] and not yet known to be the same
    /// number.** Upstream the two fields carry near-identical documentation but state their
    /// absence conditions differently, and nothing here can settle which. The round trip on a
    /// real fit (`to_run_parameters`' `the_north_star_round_trip`) is where to compare them
    /// across every stratum: if they never differ, one of these belongs on [`SlippageRow`]
    /// instead of two here.
    pub expected_slipped_reads: Option<f64>,
    /// Where the share of slipped reads showing a shorter tract came from.
    pub shorter_share_smoothing: ShareSmoothing,
    /// Where the fall-off came from.
    pub fall_off_smoothing: ShareSmoothing,
    /// **The shorter share's standard error, only where that share was fitted with this
    /// stratum's reads** — its own fit or a point on a penalised curve, as for the level. One key
    /// a share rather than one for the block, because the two are smoothed separately and either
    /// can come from a curve while the other is the stratum's own.
    pub shorter_share_own_fit_standard_error: Option<f64>,
    /// The fall-off's, on the same terms.
    pub fall_off_own_fit_standard_error: Option<f64>,
}

/// Where a stratum's slippage **level** came from: its own fit, or a point on its period's
/// penalised curve.
///
/// In the file that is serde's own enum spelling: `smoothing = "this_stratum"` for the state that
/// carries nothing, and a single-key table, `{ penalised_curve = { ... } }`, for the one that does.
///
/// **Two enums rather than one shared with [`ShareSmoothing`]**, so that the level and each share
/// keep vocabularies of their own.
///
/// **Two more states are no longer read.** The repeat-tract fit before the penalised one (the
/// climb, deleted 2026-10-16) also wrote `this_periods_curve`, a number read off a parametric
/// curve, and `blend`, a stratum's own number weighed against one. A file holding either is
/// refused as it is read, with a sentence saying which fit wrote it
/// ([`ParametersFile::from_toml`]).
///
/// **`deny_unknown_fields` is on the enum because its variants carry fields**, which is true of
/// no other shape here except [`ShareSmoothing`]; `serde` reads the attribute from the container
/// when it builds a struct-variant's visitor. It keeps the module's opening claim — that every
/// shape here refuses a key it does not know — true of the shape rather than true by grace of the
/// parser, whose own table deserialiser also rejects leftover keys.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum LevelSmoothing {
    /// The stratum's own fit, with no curve in it.
    ThisStratum,
    /// A point on its period's **penalised curve**: one value per repeat count, fitted with the
    /// reads of every stratum of the period at once and held close to its neighbours' values by
    /// a stiffness penalty. **Neither this stratum's own fit nor a parametric curve**: its own
    /// reads pulled it, and so did its neighbours'. Written by the penalised fit.
    PenalisedCurve {
        /// The curve's stiffness strength, finite and positive: the larger, the closer each
        /// repeat count's value is held to its neighbours'.
        strength: f64,
        /// Whether a bend was eased at this repeat count: the reads insisted on a kink here, so
        /// the stiffness penalty was relaxed for it.
        eased_here: bool,
        /// Whether this stratum's repeat count sat inside the range of strata with reads. The
        /// penalised fit reports only strata with reads, so it writes `inside_the_fitted_range`.
        reach: CurveReach,
    },
}

/// Where one of a stratum's two slippage **shares** came from. The share counterpart of
/// [`LevelSmoothing`], and it holds the same two states — including its `deny_unknown_fields`,
/// and for the same reason.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum ShareSmoothing {
    /// The stratum's own fit, with no curve in it.
    ThisStratum,
    /// A point on its period's penalised curve, as [`LevelSmoothing::PenalisedCurve`] is for the
    /// level; the two shares have curves of their own, each with its own strength.
    PenalisedCurve {
        /// The curve's stiffness strength, finite and positive.
        strength: f64,
        /// Whether a bend was eased at this repeat count.
        eased_here: bool,
        /// Whether this stratum's repeat count sat inside the range of strata with reads.
        reach: CurveReach,
    },
}

/// Whether a stratum's repeat count sat inside the curve's fitted range — the file's spelling of
/// [`CurveReach`](crate::parameter_estimation::joint::slippage_curve::CurveReach).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CurveReach {
    /// Inside the fitted range.
    InsideTheFittedRange,
    /// Below the shortest stratum the curve was fitted on.
    BelowTheFittedRange,
    /// Above the longest.
    AboveTheFittedRange,
}

/// **One stratum's fitted allele length variation** — how its chromosomes are spread over tract lengths.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StratumAlleleLengthVariationRow {
    /// How many bases one repeat unit is.
    pub period: u8,
    /// How many copies of it the reference carries.
    pub reference_repeats: u64,
    /// **How much of the stratum's variation in allele length lies between its loci** rather
    /// than within one: near 0, every locus carries the stratum's whole spread of lengths; near
    /// 1, each locus is fixed at one length. **Absent where the fit could not place it**, as at
    /// one sample; calling then holds this stratum's shares at the fallback.
    pub between_locus_share: Option<BetweenLocusShare>,
    /// How far `between_locus_share` would typically move if the stratum's tracts were drawn
    /// again, on F's own scale. Absent where F is, and where the fit gave none.
    pub between_locus_share_standard_error: Option<f64>,
    /// One share a whole-repeat offset from the **reference** tract length, running
    /// `-span ..= +span` — so the middle entry is the reference length itself, the count is odd
    /// and at least three, and the shares sum to one.
    pub share_of_chromosomes_by_repeat_offset: Vec<f64>,
}

/// **One motif period's pooled allele length variation** — the tract ladder's middle rung.
///
/// **That the index is an offset is what makes pooling legitimate at all**: two strata of one
/// period sit at different absolute repeat counts, and it is only because every tract is
/// described relative to its own reference length that their evidence can be added up.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PeriodAlleleLengthVariationRow {
    /// The motif length these tracts share.
    pub period: u8,
    /// How much of the period's variation in allele length lies between its loci, as a stratum
    /// row's. **Required, though the key is optional in the shape**: validation refuses a row
    /// without it, because calling has no rung for a pooled shape held at the fallback
    /// (`doc/devel/ng/spec/str_fit_to_calling.md` §3.4).
    pub between_locus_share: Option<BetweenLocusShare>,
    /// One share a whole-repeat offset from each tract's own reference length, on the same
    /// `-span ..= +span` convention as a stratum's own.
    pub share_of_chromosomes_by_repeat_offset: Vec<f64>,
}

/// **How often a base reads wrong inside a tract**, for one read group at one stratum.
///
/// The ploidy is part of the key rather than read off the run, because it is part of the key the
/// fit stored these under — the set of genotypes each table's entries were scored against.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SubstitutionRateRow {
    /// The run's dense read-group index.
    pub read_group: u32,
    /// How many bases one repeat unit is.
    pub period: u8,
    /// How many copies of it the reference carries.
    pub reference_repeats: u64,
    /// How many genome copies these loci sit on.
    pub ploidy: u8,
    /// The rate itself, a probability. Its evidence count is in **bases compared** inside the
    /// tracts — `table.bases_compared()` (`parameter_estimation/ssr`) — and **not in reads**: a
    /// read spanning a stratum contributes one read and as many bases as it crosses.
    pub rate: WarrantedValue,
}

impl SubstitutionRateRow {
    /// The row's path in the file's own spelling, for a refusal that names it.
    pub(super) fn path(&self) -> String {
        format!(
            "repeat_tracts.substitution_rate_by_stratum[read_group = {}, period = {}, \
             reference_repeats = {}, ploidy = {}]",
            self.read_group, self.period, self.reference_repeats, self.ploidy
        )
    }
}

/// **One read group's stutter multiplier at one motif length** (`str_library_stutter.md` §7).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StutterMultiplierRow {
    /// The run's dense read-group index.
    pub read_group: u32,
    /// How many bases one repeat unit is.
    pub period: u8,
    /// The multiplier: one is a read group of typical stutter for its slippage group. `fitted_here`
    /// with a standard error where its reads placed it, without one where it leans on the pull
    /// toward one as much as on its reads; `defaulted` at one for a read group the fit did not fit
    /// apart, such as the only read group of a run.
    pub stutter_multiplier: WarrantedValue,
    /// The read group's expected slipped reads over the motif length's classes, without the pull;
    /// absent where nothing was fitted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slipped_reads: Option<f64>,
}

// ---------------------------------------------------------------------
// §3.8 — the constants no fit produces
// ---------------------------------------------------------------------

/// **The numbers no fit produces, written out rather than left in the binary.**
///
/// **Marking them soft is the point of writing them down** (spec §3.8). A number that appears in
/// a file the user can edit is a number the project has admitted is a guess; one that only
/// appears in the source reads as a decision.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StatedConstants {
    /// The share of repeat-tract reads that came from nowhere the model can explain. Inherited
    /// from the existing caller and never measured here.
    ///
    /// **It carries a warrant because it has two reachable states and spec §8 requires them
    /// apart.** `defaulted` says the run took the stated constant from `likelihood/ssr.rs`;
    /// `supplied`
    /// says somebody wrote a number here and the run scored under it, which spec §3.8 calls the
    /// whole point of writing it down. Without the warrant a run reports an edited guess as the
    /// project's own constant, and spec §2.1's wholesale demotion of a mismatched file has
    /// nowhere to write itself for this one number. **The other two warrants are refusals** —
    /// nothing fits this number, so [`Self::repeat_tract_outlier_weight`] is the one key
    /// `validate` holds to two of the four. Its evidence count is absent: no fit produced it.
    pub repeat_tract_outlier_weight: WarrantedValue,
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::calling::likelihood::ssr::DEFAULT_OUTLIER_WEIGHT;
    use crate::parameter_estimation::joint::loci::ReferenceDigest;
    use crate::repeat_catalog::StrRepeatCriteria;

    /// A plant whose name needs escaping and is not ASCII.
    ///
    /// **Sample names come from `@RG SM` and are whatever the sequencing centre typed.** Every
    /// string in an earlier version of this fixture was bare ASCII, so nothing here would have
    /// noticed a writer that mangled a quote or a non-ASCII byte — and a run writes its file
    /// with the hand-written writer, which has to escape these itself, not with serde's.
    const AWKWARD_SAMPLE: &str = "Ailsa ‘Craig’ \"×2\"";

    /// A penalised curve's strength that needs all seventeen significant digits to recover.
    ///
    /// **One value in the fixture that a short-digit formatter cannot round-trip.** Spec §4 says
    /// whether the crate emits enough digits "has not been checked here"; `to_toml`'s
    /// `every_float_comes_back_bit_identical` settles that, and this is only the fixture's part
    /// of it — with every float a short decimal, narrowing one of them from `f64` to `f32` left
    /// the emitted file byte-identical.
    const FULL_PRECISION: f64 = 1.0 / 3.0;

    /// **Where each of the fixture's four slippage rows sits.**
    ///
    /// **Named because the order moved once**, and eight tests indexed it by number. The writer
    /// emits these rows in the stratum key's own order — period first, then reference repeat
    /// count — and the fixture listed them in another until 2026-08-30, when the round trip
    /// through memory found it. `the_named_slippage_rows_are_the_rows_they_name` is what keeps
    /// these four honest, so a future reorder fails one test rather than eight.
    pub(super) const THE_ROW_FITTED_ON_A_SUBSET: usize = 0;
    /// Period 2 at 6 repeats: every number its stratum's own, with an own-fit error beside the
    /// shorter share only.
    pub(super) const THE_ROW_WITH_ONE_OWN_FIT_ERROR: usize = 1;
    /// Period 2 at 11 repeats: it records no shares origin and no expected slipped reads at all.
    pub(super) const THE_ROW_WITH_NO_SHARES_ORIGIN: usize = 2;
    /// Period 2 at 14 repeats: all three numbers are points on penalised curves, each with the
    /// error the penalised fit gave it.
    pub(super) const THE_ROW_ON_PENALISED_CURVES: usize = 3;

    /// **The reference every fixture in this module was fitted against.**
    ///
    /// A real digest and not a short string: the file spells a reference as the 32 lower-case
    /// hex characters of its 16-byte MD5, and a fixture carrying eight bytes' worth would teach
    /// a reader of the golden file the wrong width.
    pub(super) const THE_REFERENCE_A_RUN_FITTED_AGAINST: ReferenceDigest = ReferenceDigest([
        0x01, 0x23, 0x45, 0x67, 0x89, 0xab, 0xcd, 0xef, 0x01, 0x23, 0x45, 0x67, 0x89, 0xab, 0xcd,
        0xef,
    ]);

    /// **The census a run fitted under, as `[fitted_from.census]` carries it** — the twelve
    /// values the fit refuses to pool across, each digested.
    ///
    /// **A minted identity with its digests replaced**, rather than a hand-written list. The
    /// names and their order are what a mismatch is reported in, so they come from
    /// [`CensusIdentity::of`] and cannot drift from it; a thirteenth value added to the census
    /// fails the length assertion below rather than quietly leaving this fixture a term short.
    ///
    /// **The digests are synthetic, and that is deliberate.** Three of the twelve are taken over
    /// another module's `Debug` rendering of its own defaults — the catalog build settings, this
    /// run's catalog criteria, and the census depth ladder — so pinning the minted values in a
    /// golden file would make tuning a catalog default rewrite this module's testdata for a
    /// reason no reader could see. Every digest differs from every other, so a writer emitting
    /// one term's digest beside another's name is visible.
    pub(super) fn a_census_a_run_could_have_fitted_under() -> CensusIdentity {
        const SYNTHETIC: [&str; 12] = [
            "1a", "2b", "3c", "4d", "5e", "6f", "70", "81", "92", "a3", "b4", "c5",
        ];
        let mut identity = CensusIdentity::of(&super::bindings::a_censuss_recording_terms());
        assert_eq!(
            identity.terms.len(),
            SYNTHETIC.len(),
            "the census now names {} values and this fixture has {} stand-in digests; add one \
             and regenerate both golden files",
            identity.terms.len(),
            SYNTHETIC.len()
        );
        for (term, byte) in identity.terms.iter_mut().zip(SYNTHETIC) {
            term.digest = byte.repeat(16);
        }
        identity
    }

    /// **Every comment line of a written file, joined back into the sentences a reader sees.**
    ///
    /// The writer wraps a note to the file's comment width, so any phrase longer than a few words
    /// is split across `# ` lines. A test searching the raw text for a sentence therefore finds
    /// it or not depending on where the wrap happened to fall, which is a fact about the column
    /// width rather than about what the file says.
    pub(super) fn unwrapped_comments(text: &str) -> String {
        text.lines()
            .filter_map(|line| line.trim_start().strip_prefix('#'))
            .map(str::trim)
            .collect::<Vec<_>>()
            .join(" ")
    }

    /// A file with **every section non-empty and every shape used at least once**.
    ///
    /// What a shape fixture can be wrong about is leaving a variant or a row kind unexercised, so
    /// every variant of every enum appears either here or in
    /// `every_enum_variant_spells_as_the_file_says`. Three properties are deliberate:
    ///
    /// - **the two batching axes have different lengths** — three read groups over two samples —
    ///   so exchanging them cannot produce a file that still parses;
    /// - **no row has two equal numeric fields**, so a field-for-field comparison cannot pass on
    ///   two fields that were swapped. The exception is deliberate and named: read group 0 sits
    ///   in slippage group 0, and read group 2 sits in slippage group 1, so the map is not the
    ///   identity;
    /// - **one string needs escaping and one float needs full precision** (above).
    pub(crate) fn a_file_using_every_shape() -> ParametersFile {
        ParametersFile {
            format_version: FORMAT_VERSION,
            ploidy: 2,
            fitted_from: InputsFittedFrom {
                reference_digest: crate::reference_info::format_md5_hex(
                    THE_REFERENCE_A_RUN_FITTED_AGAINST.0,
                ),
                samples: vec!["TS-1".into(), AWKWARD_SAMPLE.into()],
                read_groups: vec![
                    ReadGroupRow {
                        read_group: 0,
                        declared_id: "HWI.3".into(),
                        library: "lib3".into(),
                        sample: "TS-1".into(),
                    },
                    // The second library of the *same* plant — the grain the contamination
                    // fraction exists at, and the case a per-sample row would erase.
                    ReadGroupRow {
                        read_group: 1,
                        declared_id: "HWI.4".into(),
                        library: "lib4".into(),
                        sample: "TS-1".into(),
                    },
                    ReadGroupRow {
                        read_group: 2,
                        declared_id: "HWI.5".into(),
                        library: "lib5".into(),
                        sample: AWKWARD_SAMPLE.into(),
                    },
                ],
                census: a_census_a_run_could_have_fitted_under(),
                snp_indel_fit_starts: Some(vec![
                    // **All three endings**, so the writer, the reader and the checks meet each.
                    SnpIndelFitStart {
                        start: 1,
                        ended: StartOutcome::Converged,
                        passes: 41,
                        agreed_with_start: None,
                    },
                    SnpIndelFitStart {
                        start: 2,
                        ended: StartOutcome::AgreedWithAnEarlierStart,
                        passes: 12,
                        agreed_with_start: Some(1),
                    },
                    SnpIndelFitStart {
                        start: 3,
                        ended: StartOutcome::AtThePassLimit,
                        passes: 200,
                        agreed_with_start: None,
                    },
                ]),
            },
            base_quality_calibration: BaseQualityCalibration {
                by_read_group: vec![
                    BaseQualityCalibrationRow {
                        read_group: 0,
                        error_probability_multiplier: WarrantedValue {
                            value: 1.0324,
                            warrant: Warrant::FittedHere,
                            observations: Some(EvidenceCount::Reads(812_344)),
                            standard_error: Some(0.0071),
                        },
                    },
                    // A multiplier of exactly one that was *not* fitted — the state the warrant
                    // exists to keep apart from a fitted one.
                    //
                    // **And it carries no evidence count**, which is not an omission: a stated
                    // constant has nothing behind it, and a count beside it would say the one
                    // rests on those reads. The projection out applies that rule to every
                    // warranted number and `validate` refuses a file that breaks it. Until
                    // 2026-08-30 this row said `reads = 4` — a count the writer would never have
                    // produced — and the round trip through memory is what found it.
                    BaseQualityCalibrationRow {
                        read_group: 1,
                        error_probability_multiplier: WarrantedValue {
                            value: 1.0,
                            warrant: Warrant::Defaulted,
                            observations: None,
                            standard_error: None,
                        },
                    },
                    BaseQualityCalibrationRow {
                        read_group: 2,
                        error_probability_multiplier: WarrantedValue {
                            value: 0.87,
                            warrant: Warrant::Supplied,
                            observations: Some(EvidenceCount::Reads(640_918)),
                            standard_error: Some(0.0093),
                        },
                    },
                ],
            },
            contamination: Some(Contamination {
                by_read_group: vec![
                    ContaminationRow {
                        read_group: 0,
                        library: "lib3".into(),
                        measurement: Some(ContaminationMeasurement {
                            share_of_reads_from_another_sample: 0.031,
                            markers_with_reads: 4211,
                            reads_on_markers: 90233,
                            fitted_from_reads_of: ContaminationFittedFrom::ThisReadGroupsOwnReads,
                        }),
                    },
                    // **Not measured**, inside a run where the others were — the same plant's
                    // second lane, which put too few reads on the panel's markers. It has no
                    // fraction to be misread as clean, and no `fitted_from_reads_of`, which
                    // would be untrue of it either way.
                    ContaminationRow {
                        read_group: 1,
                        library: "lib4".into(),
                        measurement: None,
                    },
                    // **Measured and found clean**: a fraction of zero with evidence behind it —
                    // spec §5's second row, and the state the row above is not.
                    ContaminationRow {
                        read_group: 2,
                        library: "lib5".into(),
                        measurement: Some(ContaminationMeasurement {
                            share_of_reads_from_another_sample: 0.0,
                            markers_with_reads: 2903,
                            reads_on_markers: 64118,
                            fitted_from_reads_of: ContaminationFittedFrom::EveryReadOfThisSample,
                        }),
                    },
                ],
            }),
            // **A batching a run could actually have declared**, which this fixture's was not
            // until 2026-08-30: read groups 0 and 1 are the two lanes of TS-1 and it put them in
            // different batches while the per-sample row put TS-1 in one of the two.
            // `SequencingBatches::declared` refuses that — a sample's libraries all ran in one
            // batch, because the batch is the population a contaminating read is drawn from —
            // so the file said something no run could have produced and the projection back
            // could not have carried. `the_batching_puts_each_sample_in_one_batch` refuses it
            // now, and this is the state it refuses inverted.
            sequencing_batches: SequencingBatches {
                batching_was_declared: true,
                by_read_group: vec![
                    ReadGroupBatchRow {
                        read_group: 0,
                        batch: 0,
                    },
                    // The second lane of TS-1, in TS-1's batch — the one thing the two columns
                    // cannot disagree about.
                    ReadGroupBatchRow {
                        read_group: 1,
                        batch: 0,
                    },
                    ReadGroupBatchRow {
                        read_group: 2,
                        batch: 1,
                    },
                ],
                by_sample: vec![
                    SampleBatchRow {
                        sample: "TS-1".into(),
                        batch: 0,
                    },
                    SampleBatchRow {
                        sample: AWKWARD_SAMPLE.into(),
                        batch: 1,
                    },
                ],
            },
            inbreeding: Inbreeding {
                by_sample: vec![
                    InbreedingRow {
                        sample: "TS-1".into(),
                        inbreeding_coefficient: WarrantedValue {
                            value: 0.42,
                            warrant: Warrant::FittedHere,
                            observations: Some(EvidenceCount::CoveredPositions(180_600_412)),
                            standard_error: Some(0.012),
                        },
                    },
                    InbreedingRow {
                        sample: AWKWARD_SAMPLE.into(),
                        inbreeding_coefficient: WarrantedValue {
                            value: 0.17,
                            warrant: Warrant::Borrowed,
                            observations: Some(EvidenceCount::CoveredPositions(9_411_027)),
                            standard_error: None,
                        },
                    },
                ],
            },
            // Two groups, one sample mostly in each: the shape calling reads.
            population_structure: Some(PopulationStructure {
                groups: 2,
                reason: None,
                markers: Some(4_912),
                eigenvalues_over_noise_edge: vec![2.072, 1.163, 0.35],
                rounds: Some(37),
                converged: Some(true),
                merged: Some(1),
                fst_between_groups: vec![0.214],
                break_even_fst: vec![0.031],
                inbreeding_against_groups: Some(true),
                by_sample: vec![
                    MembershipRow {
                        sample: "TS-1".into(),
                        membership: vec![0.9, 0.1],
                    },
                    MembershipRow {
                        sample: AWKWARD_SAMPLE.into(),
                        membership: vec![0.25, 0.75],
                    },
                ],
            }),
            ordinary_site_prior: OrdinarySitePrior {
                reference_concentration: 1.0,
                alternative_concentration_total: 0.000_6,
                rung: SeedRung::FittedCurve,
                // The 59-sample fit of the spec's example (§2.1.3), the density's pair marked.
                fitted_density: Some(FittedDensity {
                    stated_frequency: 0.01,
                    invariant_share: PairedNumber {
                        value: 0.8416,
                        standard_error: None,
                        separately_determined: false,
                    },
                    fixed_non_reference_share: InformationalNumber {
                        value: 2.960e-5,
                        standard_error: Some(4.05e-6),
                    },
                    segregating_shape_a: PairedNumber {
                        value: 0.02,
                        standard_error: None,
                        separately_determined: false,
                    },
                    segregating_shape_b: InformationalNumber {
                        value: 4.280,
                        standard_error: Some(0.0605),
                    },
                    share_segregating_above_stated_frequency: InformationalNumber {
                        value: 8.447e-3,
                        standard_error: Some(2.04e-4),
                    },
                    expected_heterozygosity: InformationalNumber {
                        value: 1.1895e-3,
                        standard_error: Some(3.03e-5),
                    },
                    expected_alternative_frequency: InformationalNumber {
                        value: 7.661e-4,
                        standard_error: Some(2.02e-5),
                    },
                }),
            },
            // The duplicated class separately determined, so the fixture carries both spellings of
            // a pair's number: with its error and `true`, and without and `false` above.
            duplicated_positions: Some(FittedDuplicatedPositions {
                stated_frequency: 0.01,
                duplicated_share: PairedNumber {
                    value: 2.6e-2,
                    standard_error: Some(2.3e-3),
                    separately_determined: true,
                },
                carrier_shape_a: PairedNumber {
                    value: 2.22,
                    standard_error: Some(0.439),
                    separately_determined: true,
                },
                carrier_shape_b: InformationalNumber {
                    value: 3.51,
                    standard_error: Some(0.522),
                },
                share_with_carriers_above_stated_frequency: InformationalNumber {
                    value: 2.6e-2,
                    standard_error: None,
                },
            }),
            snp_indel_fit: Some(SnpIndelFitAsReturned {
                mismapped_share: 5.8412e-2,
                invariant_share: 0.8416,
                fixed_non_reference_share: 2.96e-5,
                segregating_shape_a: 2.885e-2,
                segregating_shape_b: 8.7365,
                by_read_group: vec![SnpIndelFitReadGroupRow {
                    read_group: 0,
                    ordinary_error_rate: 1.25e-3,
                    mismapped_error_rate: 4.1e-2,
                }],
                by_sample: vec![SnpIndelFitSampleRow {
                    sample: "S1".to_owned(),
                    homozygote_excess: 0.97,
                }],
            }),
            // One motif length settled and one stopped by the rounds, so both values of
            // `settled` are written.
            repeat_tracts_left_out: Some(RepeatTractsLeftOut {
                typical_depth: Some(40.625),
                depth_rule: Some(DepthRuleSettings {
                    times_expected: 2.0,
                    chance: 0.001,
                }),
                stutter_tail_rule: Some(StutterTailRuleSettings {
                    times_rate: 2.5,
                    chance: 0.002,
                    max_rounds: 10,
                }),
                stutter_tail_by_period: vec![
                    StutterTailPeriodRow {
                        period: 1,
                        rounds: 2,
                        settled: true,
                    },
                    StutterTailPeriodRow {
                        period: 5,
                        rounds: 10,
                        settled: false,
                    },
                ],
                by_stratum: vec![TractsLeftOutRow {
                    period: 5,
                    reference_repeats: 9,
                    fitted: 50,
                    interrupted: 3,
                    over_guard_threshold: 1,
                    too_deep: 7,
                    in_stutter_tail: 2,
                }],
            }),
            autozygosity: None,
            misplacement: None,
            // **Every entry for read group 1**, since a read group with rows needs all of them;
            // the first fitted with both standard errors, the rest defaulted without, so both
            // shapes of a row are in the file. The single-length entries carry their length twice
            // (`shortest_run` and `longest_run`), the one equal pair of fields here.
            misread_after_runs: Some(MisreadAfterRuns {
                entries: crate::misread_context::RunEntry::all()
                    .map(|entry| {
                        let (shortest, longest) = entry.lengths();
                        let index = entry.index() as f64;
                        let first = entry.index() == 0;
                        MisreadAfterRunRow {
                            read_group: 1,
                            shortest_run: shortest as u64,
                            longest_run: longest.map(|top| top as u64),
                            base: match entry.distance() {
                                crate::misread_context::DistanceAfterRun::NextBase => {
                                    MisreadBase::NextBase
                                }
                                crate::misread_context::DistanceAfterRun::FurtherOn => {
                                    MisreadBase::FurtherOn
                                }
                            },
                            // Further on the whole excess is `other_wrong`, and a file saying
                            // otherwise is refused.
                            as_the_run: WarrantedValue {
                                value: match entry.distance() {
                                    crate::misread_context::DistanceAfterRun::NextBase => {
                                        0.001 * (index + 1.5)
                                    }
                                    crate::misread_context::DistanceAfterRun::FurtherOn => 0.0,
                                },
                                warrant: if first {
                                    Warrant::FittedHere
                                } else {
                                    Warrant::Defaulted
                                },
                                observations: first.then_some(EvidenceCount::Reads(4_321)),
                                standard_error: first.then_some(0.000_75),
                            },
                            other_wrong: WarrantedValue {
                                value: 0.0001 * (index + 2.25),
                                warrant: if first {
                                    Warrant::FittedHere
                                } else {
                                    Warrant::Defaulted
                                },
                                observations: first.then_some(EvidenceCount::Reads(4_321)),
                                standard_error: first.then_some(0.000_125),
                            },
                            through_reads: if first { 4_321 } else { 17 },
                            arriving_first_reads: if first { 3_456 } else { 23 },
                        }
                    })
                    .collect(),
            }),
            repeat_tracts: RepeatTracts {
                // **`fitted_here`, and the value is the median it says it is.** This fixture
                // has one stratum with an allele length variation of its own, at a between-locus
                // share of 1/4.5 (concentration 3.5), and the bottom rung states the median of the run's fitted shares
                // wherever there is one to take — so a `defaulted` warrant here is a state the
                // writer cannot produce beside `allele_length_variation_by_stratum`. It said
                // `1.25, defaulted` until 2026-08-30, which is what the round trip through
                // memory found: the projection out re-derives this warrant from whether any
                // stratum was fitted, and re-derived it as `fitted_here` every time.
                //
                // **The shares are those of concentrations 3.5 and 2.75, the stratum's error on F
                // 0.03**, values a fit could produce and not ones chosen to convert cleanly: a run
                // reads each back as a concentration and writes it out again, and the shares are
                // written so that this returns the same file (`between_locus_share.rs`).
                fallback_between_locus_share: WarrantedValue {
                    value: between_locus_share_of(3.5)
                        .expect("a concentration of 3.5 has an F")
                        .get(),
                    warrant: Warrant::FittedHere,
                    observations: None,
                    standard_error: None,
                },
                // A run's own median holds both rungs, so the two keys carry one number.
                fallback_between_locus_share_with_own_shares: Some(WarrantedValue {
                    value: between_locus_share_of(3.5)
                        .expect("a concentration of 3.5 has an F")
                        .get(),
                    warrant: Warrant::FittedHere,
                    observations: None,
                    standard_error: None,
                }),
                slippage_group_by_read_group: vec![
                    SlippageGroupRow {
                        read_group: 0,
                        slippage_group: 0,
                    },
                    SlippageGroupRow {
                        read_group: 1,
                        slippage_group: 0,
                    },
                    // Not the identity map, so a row whose two fields were exchanged says
                    // something different rather than the same thing.
                    SlippageGroupRow {
                        read_group: 2,
                        slippage_group: 1,
                    },
                ],
                // **In the order the writer emits, which is the stratum key's own** — period
                // first, then reference repeat count. The projection out walks a `BTreeMap` keyed
                // by stratum, so a fixture in any other order is a file no run produces, and the
                // round trip through memory is what found this one out of order.
                slippage_by_stratum_and_group: vec![
                    SlippageRow {
                        period: 1,
                        reference_repeats: 30,
                        slippage_group: 0,
                        share_of_reads_that_slip: 0.19,
                        shorter_share: 0.77,
                        fall_off: 0.24,
                        share_of_reads_that_slip_origin: LevelOrigin {
                            smoothing: LevelSmoothing::ThisStratum,
                            expected_slipped_reads: Some(12_040.25),
                            own_fit_standard_error: Some(0.0021),
                        },
                        shorter_share_and_fall_off_origin: Some(SharesOrigin {
                            expected_slipped_reads: Some(12_040.25),
                            shorter_share_smoothing: ShareSmoothing::ThisStratum,
                            fall_off_smoothing: ShareSmoothing::ThisStratum,
                            shorter_share_own_fit_standard_error: None,
                            fall_off_own_fit_standard_error: Some(0.018),
                        }),
                        // One of the fixture's two samples: a subset, as a large cohort's is.
                        samples_fitted_on: Some(1),
                    },
                    SlippageRow {
                        period: 2,
                        reference_repeats: 6,
                        slippage_group: 0,
                        share_of_reads_that_slip: 0.0421,
                        shorter_share: 0.83,
                        fall_off: 0.31,
                        share_of_reads_that_slip_origin: LevelOrigin {
                            smoothing: LevelSmoothing::ThisStratum,
                            expected_slipped_reads: Some(8_000.5),
                            own_fit_standard_error: None,
                        },
                        shorter_share_and_fall_off_origin: Some(SharesOrigin {
                            expected_slipped_reads: Some(8_000.5),
                            shorter_share_smoothing: ShareSmoothing::ThisStratum,
                            fall_off_smoothing: ShareSmoothing::ThisStratum,
                            shorter_share_own_fit_standard_error: Some(0.011),
                            fall_off_own_fit_standard_error: None,
                        }),
                        samples_fitted_on: None,
                    },
                    SlippageRow {
                        period: 2,
                        reference_repeats: 11,
                        slippage_group: 1,
                        share_of_reads_that_slip: 0.0913,
                        shorter_share: 0.79,
                        fall_off: 0.28,
                        share_of_reads_that_slip_origin: LevelOrigin {
                            smoothing: LevelSmoothing::ThisStratum,
                            // Absent, not zero: a file may leave the count out.
                            expected_slipped_reads: None,
                            own_fit_standard_error: None,
                        },
                        shorter_share_and_fall_off_origin: None,
                        samples_fitted_on: None,
                    },
                    SlippageRow {
                        period: 2,
                        reference_repeats: 14,
                        slippage_group: 0,
                        share_of_reads_that_slip: 0.0657,
                        shorter_share: 0.71,
                        fall_off: 0.35,
                        share_of_reads_that_slip_origin: LevelOrigin {
                            smoothing: LevelSmoothing::PenalisedCurve {
                                strength: 18.5,
                                eased_here: true,
                                reach: CurveReach::InsideTheFittedRange,
                            },
                            expected_slipped_reads: Some(5_120.75),
                            // An error beside a penalised point is kept: the number was fitted
                            // with this stratum's reads.
                            own_fit_standard_error: Some(0.0034),
                        },
                        shorter_share_and_fall_off_origin: Some(SharesOrigin {
                            expected_slipped_reads: Some(5_120.75),
                            shorter_share_smoothing: ShareSmoothing::PenalisedCurve {
                                strength: 6.25,
                                eased_here: false,
                                reach: CurveReach::InsideTheFittedRange,
                            },
                            fall_off_smoothing: ShareSmoothing::PenalisedCurve {
                                strength: FULL_PRECISION,
                                eased_here: false,
                                reach: CurveReach::InsideTheFittedRange,
                            },
                            shorter_share_own_fit_standard_error: Some(0.014),
                            fall_off_own_fit_standard_error: Some(0.027),
                        }),
                        samples_fitted_on: None,
                    },
                ],
                allele_length_variation_by_stratum: vec![StratumAlleleLengthVariationRow {
                    period: 2,
                    reference_repeats: 6,
                    between_locus_share: between_locus_share_of(3.5),
                    between_locus_share_standard_error: Some(0.03),
                    share_of_chromosomes_by_repeat_offset: vec![0.1, 0.8, 0.1],
                }],
                allele_length_variation_by_period: vec![PeriodAlleleLengthVariationRow {
                    period: 2,
                    between_locus_share: between_locus_share_of(2.75),
                    share_of_chromosomes_by_repeat_offset: vec![0.15, 0.7, 0.15],
                }],
                substitution_rate_by_stratum: vec![SubstitutionRateRow {
                    read_group: 0,
                    period: 2,
                    reference_repeats: 6,
                    ploidy: 2,
                    rate: WarrantedValue {
                        value: 0.0012,
                        warrant: Warrant::Borrowed,
                        observations: Some(EvidenceCount::BasesCompared(40_122)),
                        standard_error: Some(0.000_173),
                    },
                }],
                // **Every shape a multiplier row takes**: fitted with an error, fitted leaning on
                // the pull (no error), supplied, and the defaulted one of a read group fitted alone
                // in its slippage group — every declared read group at both motif lengths.
                stutter_multiplier_by_read_group: vec![
                    StutterMultiplierRow {
                        read_group: 0,
                        period: 1,
                        stutter_multiplier: WarrantedValue {
                            value: 1.25,
                            warrant: Warrant::FittedHere,
                            observations: None,
                            standard_error: Some(0.04),
                        },
                        slipped_reads: Some(1160.5),
                    },
                    StutterMultiplierRow {
                        read_group: 0,
                        period: 2,
                        stutter_multiplier: WarrantedValue {
                            value: 0.875,
                            warrant: Warrant::FittedHere,
                            observations: None,
                            standard_error: None,
                        },
                        slipped_reads: Some(9.25),
                    },
                    StutterMultiplierRow {
                        read_group: 1,
                        period: 1,
                        stutter_multiplier: WarrantedValue {
                            value: 0.75,
                            warrant: Warrant::FittedHere,
                            observations: None,
                            standard_error: Some(0.035),
                        },
                        slipped_reads: Some(812.25),
                    },
                    StutterMultiplierRow {
                        read_group: 1,
                        period: 2,
                        stutter_multiplier: WarrantedValue {
                            value: 1.125,
                            warrant: Warrant::Supplied,
                            observations: None,
                            standard_error: Some(0.1),
                        },
                        slipped_reads: Some(160.0),
                    },
                    StutterMultiplierRow {
                        read_group: 2,
                        period: 1,
                        stutter_multiplier: WarrantedValue {
                            value: 1.0,
                            warrant: Warrant::Defaulted,
                            observations: None,
                            standard_error: None,
                        },
                        slipped_reads: None,
                    },
                    StutterMultiplierRow {
                        read_group: 2,
                        period: 2,
                        stutter_multiplier: WarrantedValue {
                            value: 1.0,
                            warrant: Warrant::Defaulted,
                            observations: None,
                            standard_error: None,
                        },
                        slipped_reads: None,
                    },
                ],
            },
            stated_constants: StatedConstants {
                repeat_tract_outlier_weight: WarrantedValue {
                    value: DEFAULT_OUTLIER_WEIGHT,
                    warrant: Warrant::Defaulted,
                    observations: None,
                    standard_error: None,
                },
            },
            // The shape, not a recommendation: what a run that routed on the catalog's own
            // storage floors would record. Every field differs from at least one neighbour, so
            // a writer that transposed two of them could not produce this file.
            repeat_routing: Some(RepeatRouting::of(&StrRepeatCriteria::default())),
        }
    }

    /// **The shape comes back the same object through `serde`.**
    ///
    /// It uses `serde`'s own serializer and **not** the file's writer, which does not exist yet.
    /// What it pins is that the tree holds no enum shape TOML cannot spell and no field that
    /// reads back as a different one.
    ///
    /// **It does not pin key names, and it cannot.** Writing and reading through the same derive
    /// moves both sides of any rename together, so renaming a field or dropping a `rename_all`
    /// leaves this green while the file on disk changes — measured, by a review that renamed
    /// `markers_with_reads` and saw every test pass.
    /// [`the_whole_shape_emits_the_documented_toml`] is what holds the key surface.
    ///
    /// **It does not pin field order either.** `toml` 1.1 emits a struct's scalar fields before
    /// its table-valued ones whatever the declared order, so no ordering of this tree can
    /// produce the "value after table" error; moving `ploidy` to the last field of
    /// [`ParametersFile`] leaves the emitted bytes identical. Whether the file *opens* with
    /// `format_version` and `ploidy` is the hand-written writer's to decide, and its golden file
    /// (`testdata/every_shape_as_written.toml`) holds it.
    #[test]
    fn every_section_of_the_shape_survives_a_serde_round_trip() {
        let written = a_file_using_every_shape();
        let text = toml::to_string(&written).expect("the shape is expressible as TOML");
        let read: ParametersFile = toml::from_str(&text).expect("and parses back");
        assert_eq!(read, written);
    }

    /// **`[misplacement]` survives the text**: written by `to_toml` and read back by `from_toml`,
    /// with a read group's absent floor and foreign share left absent.
    #[test]
    fn the_misplacement_section_survives_the_text() {
        let mut file = a_file_using_every_shape();
        file.misplacement = Some(super::tests_support::a_misplacement_section());
        let text = file.to_toml();
        assert!(text.contains("[misplacement]"));
        let read = ParametersFile::from_toml(&text).expect("the written file parses");
        assert_eq!(read.misplacement, file.misplacement);
        read.validate().expect("the section is valid");
    }

    /// **A `[misplacement]` number that is not a number is refused by name, not left unreadable**
    /// (review 2026-12-23). The section's writer spelled its floats as Rust does, so a `NaN`
    /// chance was written `NaN`, which TOML does not read: the file failed to parse, far from
    /// its cause. Spelled `nan`, it parses and `validate` names the key.
    #[test]
    fn a_misplacement_number_that_is_not_a_number_is_refused_by_name() {
        let mut file = a_file_using_every_shape();
        let mut section = super::tests_support::a_misplacement_section();
        section.classes[0].chance = f64::NAN;
        file.misplacement = Some(section);
        let text = file.to_toml();
        assert!(text.contains("chance = nan"), "the class row in: {text}");
        let read = ParametersFile::from_toml(&text).expect("the text parses");
        match read.validate() {
            Err(ParametersFileError::Meaningless { field, .. }) => {
                assert_eq!(field, "misplacement.classes[0].chance");
            }
            other => panic!("a NaN chance was not refused by name: {other:?}"),
        }
    }

    /// **Format 15's keys survive the text** (`read_stray_floor_in_census.md` §4.5): a row
    /// `estimate-parameters` wrote keeps its `fitted_by`, its `E[1 − p]` and the positions that
    /// rests on, beside first-pass rows written as they always were, without `fitted_by`.
    #[test]
    fn an_estimate_parameters_row_survives_the_text() {
        let mut file = a_file_using_every_shape();
        let mut section = super::tests_support::a_misplacement_section();
        section
            .read_groups
            .push(super::tests_support::an_estimate_parameters_row());
        file.misplacement = Some(section);
        let text = file.to_toml();
        let rows: Vec<&str> = text
            .lines()
            .filter(|line| line.contains("foreign_share_from"))
            .collect();
        assert_eq!(rows.len(), 3, "{text}");
        assert!(!rows[0].contains("fitted_by") && !rows[1].contains("fitted_by"));
        assert!(rows[2].contains("fitted_by = \"estimate_parameters\""));
        assert!(rows[2].contains("reference_in_foreign_positions = 1234"));
        let read = ParametersFile::from_toml(&text).expect("the written file parses");
        assert_eq!(read.misplacement, file.misplacement);
        read.validate().expect("the section is valid at format 15");
    }

    /// **A format-14 section reads its rows as the first pass's**: written without `fitted_by`,
    /// every row reads back `first_pass`, and the first pass's own filter keeps all of them while
    /// `estimate-parameters`'s keeps none.
    #[test]
    fn a_row_without_fitted_by_reads_as_the_first_pass() {
        let mut file = a_file_using_every_shape();
        file.format_version = 14;
        file.misplacement = Some(super::tests_support::a_misplacement_section());
        let text = file.to_toml();
        assert!(
            text.lines()
                .filter(|line| line.contains("foreign_share_from"))
                .all(|row| !row.contains("fitted_by"))
        );
        let read = ParametersFile::from_toml(&text).expect("a format-14 file parses");
        read.validate().expect("and is valid");
        let section = read.misplacement.expect("the section is there");
        assert!(
            section
                .read_groups
                .iter()
                .all(|row| row.fitted_by == FITTED_BY_FIRST_PASS)
        );
        assert_eq!(section.fitted_by_first_pass(), section);
        let none = section.fitted_by_estimate_parameters();
        assert!(none.read_groups.is_empty() && none.classes.is_empty());
    }

    /// **Each command's filter keeps its own rows and their classes**: a section holding one row
    /// of each, with a class under each, splits into two sections of one row and one class.
    #[test]
    fn the_rows_split_by_the_command_that_wrote_them() {
        let mut section = super::tests_support::a_misplacement_section();
        section
            .read_groups
            .push(super::tests_support::an_estimate_parameters_row());
        let mut theirs = section.classes[0].clone();
        theirs.read_group = 1;
        section.classes.push(theirs.clone());
        let estimated = section.fitted_by_estimate_parameters();
        assert_eq!(
            estimated.read_groups,
            vec![super::tests_support::an_estimate_parameters_row()]
        );
        assert_eq!(estimated.classes, vec![theirs]);
        let first = section.fitted_by_first_pass();
        assert_eq!(first.read_groups.len(), 2);
        assert_eq!(first.classes, vec![section.classes[0].clone()]);
    }

    /// **A fingerprinted class survives the text, and an unfingerprinted one is written without the
    /// field** (`read_stray.md` §3.5), so a table without fingerprinted classes reads as before.
    #[test]
    fn a_fingerprinted_misplacement_class_survives_the_text() {
        let mut file = a_file_using_every_shape();
        let mut section = super::tests_support::a_misplacement_section();
        let unfingerprinted_text = {
            let mut plain = a_file_using_every_shape();
            plain.misplacement = Some(section.clone());
            plain.to_toml()
        };
        assert!(!unfingerprinted_text.contains("fingerprint"));
        let mut row = section.classes[0].clone();
        row.fingerprint = true;
        row.chance = 0.25;
        section.classes.push(row);
        file.misplacement = Some(section);
        let text = file.to_toml();
        assert!(text.contains("fingerprint = true"));
        let read = ParametersFile::from_toml(&text).expect("the written file parses");
        assert_eq!(read.misplacement, file.misplacement);
    }

    /// **`[autozygosity]` survives the text**: written by `to_toml` and read back by
    /// `from_toml` to the same rows. Kept out of [`a_file_using_every_shape`], whose text is the
    /// checked-in golden file and whose run-parameters round trip has no field for it (calling
    /// reads the segments file, not this section).
    #[test]
    fn the_autozygosity_section_survives_the_text() {
        let mut file = a_file_using_every_shape();
        file.autozygosity = Some(Autozygosity {
            segments_file: Some("0123456789abcdef".to_owned()),
            by_sample: vec![AutozygosityRow {
                sample: "plant_a".to_owned(),
                autozygous_segment_bp: 812_345.0,
                non_autozygous_segment_bp: 54_321.0,
                autozygous_share: 0.875,
                false_heterozygote_rate: 0.000_125,
                cluster_share: 0.004_5,
                genotype_frequencies: "cohort_frequency".to_owned(),
                sites: 4_321,
                segments: 17,
                outcome: "segments".to_owned(),
                evidence_of_inbreeding: 1_234.5,
                decided_share: 0.9375,
                expected_switches_per_mb: 0.5,
                likelihood_gain_per_site: 0.03125,
                sites_per_mb: 812.5,
            }],
        });
        let text = file.to_toml();
        assert!(text.contains("[autozygosity]"));
        let read = ParametersFile::from_toml(&text).expect("reads back");
        assert_eq!(read, file);
        let fitted_without = |file: &ParametersFile| {
            let section = file.autozygosity.as_ref().expect("the section");
            section.fitted_without_duplicated_segments()
        };
        assert!(!fitted_without(&read));

        // A fit without each sample's duplicated segments names the file and holds no row.
        file.autozygosity = Some(Autozygosity {
            segments_file: Some("0123456789abcdef".to_owned()),
            by_sample: Vec::new(),
        });
        let text = file.to_toml();
        assert_eq!(ParametersFile::from_toml(&text).expect("reads back"), file);
        assert!(fitted_without(&file));
    }

    /// **Every key and every spelling of the emitted file, pinned against a checked-in copy.**
    ///
    /// This is the test that makes the file's names a compatibility surface rather than an
    /// intention: a renamed field, a dropped `rename_all`, a field added or removed, or a
    /// changed nesting all fail here and nowhere else.
    ///
    /// **The golden file is `serde`'s output and not the artefact a run will write** — the
    /// hand-written writer emits one-row-a-line inline tables and carries comments, and its
    /// golden file is `testdata/every_shape_as_written.toml`. What this one holds is the
    /// *names*, which are the same under either writer.

    #[test]
    fn the_whole_shape_emits_the_documented_toml() {
        let text = toml::to_string(&a_file_using_every_shape()).expect("serialises");
        assert_eq!(
            text,
            include_str!("testdata/every_shape.toml"),
            "the emitted file no longer matches testdata/every_shape.toml; if the change is \
             intended, regenerate that file from this fixture"
        );
    }

    /// **The three named rows are the rows they name**, so a reorder of the fixture fails here
    /// rather than in whichever of the tests that use them happens to run first.
    #[test]
    fn the_named_slippage_rows_are_the_rows_they_name() {
        let rows = a_file_using_every_shape()
            .repeat_tracts
            .slippage_by_stratum_and_group;
        assert_eq!(rows.len(), 4);

        let subset = &rows[THE_ROW_FITTED_ON_A_SUBSET];
        assert_eq!((subset.period, subset.reference_repeats), (1, 30));
        assert_eq!(subset.samples_fitted_on, Some(1));

        let one_error = &rows[THE_ROW_WITH_ONE_OWN_FIT_ERROR];
        assert_eq!((one_error.period, one_error.reference_repeats), (2, 6));
        let shares = one_error
            .shorter_share_and_fall_off_origin
            .as_ref()
            .expect("it records where its two shares came from");
        assert!(
            one_error
                .share_of_reads_that_slip_origin
                .own_fit_standard_error
                .is_none()
        );
        assert!(shares.shorter_share_own_fit_standard_error.is_some());
        assert!(shares.fall_off_own_fit_standard_error.is_none());

        let no_shares = &rows[THE_ROW_WITH_NO_SHARES_ORIGIN];
        assert_eq!((no_shares.period, no_shares.reference_repeats), (2, 11));
        assert!(no_shares.shorter_share_and_fall_off_origin.is_none());
        assert!(
            no_shares
                .share_of_reads_that_slip_origin
                .expected_slipped_reads
                .is_none(),
            "the row leaves its slipped-read count out"
        );

        let penalised = &rows[THE_ROW_ON_PENALISED_CURVES];
        assert_eq!((penalised.period, penalised.reference_repeats), (2, 14));
        assert!(matches!(
            penalised.share_of_reads_that_slip_origin.smoothing,
            LevelSmoothing::PenalisedCurve { .. }
        ));

        // **And they are in the order the writer emits**, which is the stratum key's: period
        // first, then reference repeat count. The projection back out walks a map keyed by that
        // pair, so any other order is a file no run produces.
        let mut keys: Vec<(u8, u64)> = rows
            .iter()
            .map(|row| (row.period, row.reference_repeats))
            .collect();
        let written = keys.clone();
        keys.sort_unstable();
        assert_eq!(keys, written);
    }

    /// The variable that lets the two tests that rewrite a golden file do so.
    const REWRITE_GOLDEN_FILES: &str = "REWRITE_GOLDEN_FILES";

    /// **Whether the run asked, by name, for the golden files to be rewritten**:
    /// `REWRITE_GOLDEN_FILES=1` in its environment. `#[ignore]` alone is not that request:
    /// `cargo test -- --include-ignored`, which runs the measurements, would rewrite both files
    /// from whatever the tree holds, and the two tests that compare against them would then
    /// pass by definition. Without the variable the rewriting tests write nothing and say so.
    ///
    /// The name does not begin with `PVC_`: those are the caller's switches, and the suite
    /// refuses to run with one set
    /// (`cli::environment_switches`, `the_tests_run_with_no_switch_set`).
    // A note for the person who ran the test by name, printed only then.
    #[allow(clippy::print_stderr)]
    pub(crate) fn asked_to_rewrite_the_golden_files() -> bool {
        let asked = std::env::var(REWRITE_GOLDEN_FILES).is_ok_and(|value| value == "1");
        if !asked {
            eprintln!("nothing rewritten: set {REWRITE_GOLDEN_FILES}=1 to rewrite the golden file");
        }
        asked
    }

    /// **Rewrite `testdata/every_shape.toml` from the fixture.**
    ///
    /// Ignored, so it never runs in an ordinary suite: it makes
    /// [`the_whole_shape_emits_the_documented_toml`] pass by definition, which is the one thing
    /// that test must not do on its own. Run it deliberately, after an intended change to the
    /// shape, and read the resulting diff:
    ///
    /// ```text
    /// REWRITE_GOLDEN_FILES=1 cargo test --lib calling::parameters_file -- --ignored regenerate
    /// ```
    ///
    /// **Without the variable it writes nothing** ([`asked_to_rewrite_the_golden_files`]).
    #[test]
    #[ignore = "rewrites the golden file; run deliberately after an intended shape change"]
    fn regenerate_the_golden_file() {
        if !asked_to_rewrite_the_golden_files() {
            return;
        }
        let text = toml::to_string(&a_file_using_every_shape()).expect("serialises");
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("src/calling/parameters_file/testdata/every_shape.toml");
        std::fs::write(&path, text).expect("the golden file is writable");
    }

    /// The file's spelling of one unit-variant enum.
    fn spelling<T: Serialize>(value: T) -> String {
        toml::Value::try_from(value)
            .expect("a unit variant is a TOML value")
            .as_str()
            .expect("a unit variant spells as a bare string")
            .to_owned()
    }

    /// **Every variant spells as the file says it does.**
    ///
    /// That spelling is the compatibility surface these enums exist to own: renaming a Rust
    /// variant must not silently re-interpret a file on disk. Neither the round trip nor the
    /// golden file above can stand in for this one — the round trip moves both sides of a rename
    /// at once, and the golden file only sees the variants the fixture happens to use, which is
    /// **seventeen of these twenty-five**. (Counted by grepping the golden file for each spelling
    /// asserted below: the eight it never writes are the seed's other three rungs, three of the
    /// share curve's four, and two of the share shape's three. The earlier **numerator** here —
    /// eleven — was a guess and the true figure was fourteen; the denominator moved from
    /// twenty-one to twenty-two because the projection from a run added a variant, not because it was miscounted, and
    /// to twenty-five when the file's version 2 added a start's three outcomes, all in the fixture.)
    #[test]
    fn every_enum_variant_spells_as_the_file_says() {
        assert_eq!(spelling(Warrant::FittedHere), "fitted_here");
        assert_eq!(spelling(Warrant::Borrowed), "borrowed");
        assert_eq!(spelling(Warrant::Supplied), "supplied");
        assert_eq!(spelling(Warrant::Defaulted), "defaulted");
        assert_eq!(spelling(Warrant::Recalibrated), "recalibrated");

        assert_eq!(
            spelling(ContaminationFittedFrom::ThisReadGroupsOwnReads),
            "this_read_groups_own_reads"
        );
        assert_eq!(
            spelling(ContaminationFittedFrom::EveryReadOfThisSample),
            "every_read_of_this_sample"
        );

        assert_eq!(spelling(SeedRung::FittedCurve), "fitted_curve");
        assert_eq!(spelling(SeedRung::NeutralShape), "neutral_shape");
        assert_eq!(spelling(SeedRung::ZeroDiversity), "zero_diversity");
        assert_eq!(
            spelling(SeedRung::StatedHeterozygosity),
            "stated_heterozygosity"
        );

        assert_eq!(
            spelling(CurveReach::InsideTheFittedRange),
            "inside_the_fitted_range"
        );
        assert_eq!(
            spelling(CurveReach::BelowTheFittedRange),
            "below_the_fitted_range"
        );
        assert_eq!(
            spelling(CurveReach::AboveTheFittedRange),
            "above_the_fitted_range"
        );

        assert_eq!(spelling(LevelSmoothing::ThisStratum), "this_stratum");
        assert_eq!(spelling(ShareSmoothing::ThisStratum), "this_stratum");
        assert_eq!(spelling(StartOutcome::Converged), "converged");
        assert_eq!(spelling(StartOutcome::AtThePassLimit), "at_the_pass_limit");
        assert_eq!(
            spelling(StartOutcome::AgreedWithAnEarlierStart),
            "agreed_with_an_earlier_start"
        );
        // `EvidenceCount`'s three variants carry a number, so they spell as a one-key table
        // rather than a bare string; `an_evidence_count_names_its_unit_and_is_absent_where_there_is_none`
        // is what pins them, and the fixture uses all three.
    }

    /// **A smoothing with nothing to carry is a bare word; a penalised point is a one-key table
    /// carrying its strength, its eased flag and its reach.**
    #[test]
    fn a_plain_smoothing_is_a_word_and_a_penalised_point_a_table() {
        let plain = toml::Value::try_from(LevelSmoothing::ThisStratum).expect("a smoothing");
        assert_eq!(plain.as_str(), Some("this_stratum"));

        let point = toml::Value::try_from(LevelSmoothing::PenalisedCurve {
            strength: 18.5,
            eased_here: true,
            reach: CurveReach::InsideTheFittedRange,
        })
        .expect("a penalised smoothing");
        let point = point
            .get("penalised_curve")
            .expect("a penalised point writes one key");
        assert_eq!(
            point.get("strength").and_then(toml::Value::as_float),
            Some(18.5)
        );
        assert_eq!(
            point.get("eased_here").and_then(toml::Value::as_bool),
            Some(true)
        );
        assert_eq!(
            point.get("reach").and_then(toml::Value::as_str),
            Some("inside_the_fitted_range")
        );
    }

    /// **An absent shares origin writes no key, and a present one writes it.**
    ///
    /// Spec §5's rule is that `Option<T>` is absence and never a sentinel, and the failure it
    /// guards against needs both halves: a test that only checks the absent case passes just as
    /// well for a field that is never written at all. Asserted against the parsed value's keys
    /// rather than against the rendered text, because a substring search for `curve` also
    /// matches every `_curve` in a variant's spelling.
    #[test]
    fn an_absent_shares_origin_writes_no_key_and_a_present_one_does() {
        let mut row = a_file_using_every_shape()
            .repeat_tracts
            .slippage_by_stratum_and_group[0]
            .clone();

        row.shorter_share_and_fall_off_origin = None;
        let value = toml::Value::try_from(&row).expect("a slippage row is a TOML value");
        assert!(
            value.get("shorter_share_and_fall_off_origin").is_none(),
            "an absent shares origin leaves no key, got: {value}"
        );
        assert!(
            value.get("share_of_reads_that_slip_origin").is_some(),
            "the level origin is not optional and is always written"
        );

        row.shorter_share_and_fall_off_origin = Some(SharesOrigin {
            expected_slipped_reads: None,
            shorter_share_smoothing: ShareSmoothing::ThisStratum,
            fall_off_smoothing: ShareSmoothing::ThisStratum,
            shorter_share_own_fit_standard_error: None,
            fall_off_own_fit_standard_error: None,
        });
        let value = toml::Value::try_from(&row).expect("a slippage row is a TOML value");
        let shares = value
            .get("shorter_share_and_fall_off_origin")
            .expect("a present shares origin writes its key");
        assert!(
            shares.get("expected_slipped_reads").is_none(),
            "and its own absent count leaves no key, got: {shares}"
        );
        assert_eq!(
            shares
                .get("shorter_share_smoothing")
                .and_then(toml::Value::as_str),
            Some("this_stratum")
        );
    }

    /// Every table anywhere in the document that carries a `warrant` key, with the path it was
    /// found at.
    fn tables_carrying_a_warrant(
        value: &toml::Value,
        path: &str,
        found: &mut Vec<(String, toml::Table)>,
    ) {
        match value {
            toml::Value::Table(table) => {
                if table.contains_key("warrant") {
                    found.push((path.to_owned(), table.clone()));
                }
                for (key, child) in table {
                    tables_carrying_a_warrant(child, &format!("{path}.{key}"), found);
                }
            }
            toml::Value::Array(items) => {
                for (index, item) in items.iter().enumerate() {
                    tables_carrying_a_warrant(item, &format!("{path}[{index}]"), found);
                }
            }
            _ => {}
        }
    }

    /// The same path with every `[n]` array index removed, so an assertion about *which fields*
    /// are warranted does not move when the fixture gains a row.
    fn without_array_indices(path: &str) -> String {
        let mut stripped = path.to_owned();
        while let Some(open) = stripped.find('[') {
            let close = stripped[open..].find(']').expect("a path index is closed") + open;
            stripped.replace_range(open..=close, "");
        }
        stripped
    }

    /// **Every warranted number in the file is written the same way, and these seven are all of
    /// them** — which is the whole of what this shape is for: a reader who has understood one has
    /// understood all of them.
    ///
    /// It searches the emitted document for *every* table carrying a `warrant` key rather than
    /// visiting the five by name, and **the two assertions catch different things**. A number
    /// written flat with its key spelled exactly `warrant` lands in a table that has no `value`,
    /// and the loop catches it. One written flat under a *suffixed* key —
    /// `stated_allele_length_variation_warrant`, the spelling this shape replaced — is invisible to the
    /// walk, and only the list of paths catches it. A sixth warranted number, or a fifth that
    /// lost its warrant, is caught by the list too.
    #[test]
    fn every_warranted_number_is_written_the_same_way() {
        let document =
            toml::Value::try_from(a_file_using_every_shape()).expect("a file is a TOML value");
        let mut found = Vec::new();
        tables_carrying_a_warrant(&document, "", &mut found);
        assert!(!found.is_empty(), "the walk found nothing at all");

        let mut fields: Vec<String> = found
            .iter()
            .map(|(path, _)| without_array_indices(path))
            .collect();
        fields.sort();
        fields.dedup();
        assert_eq!(
            fields,
            [
                ".base_quality_calibration.by_read_group.error_probability_multiplier",
                ".inbreeding.by_sample.inbreeding_coefficient",
                ".misread_after_runs.entries.as_the_run",
                ".misread_after_runs.entries.other_wrong",
                ".repeat_tracts.fallback_between_locus_share",
                ".repeat_tracts.fallback_between_locus_share_with_own_shares",
                ".repeat_tracts.stutter_multiplier_by_read_group.stutter_multiplier",
                ".repeat_tracts.substitution_rate_by_stratum.rate",
                ".stated_constants.repeat_tract_outlier_weight",
            ],
            "these nine numbers carry a warrant and nothing else does"
        );

        for (path, table) in &found {
            assert!(
                table.get("value").and_then(toml::Value::as_float).is_some(),
                "{path} carries a warrant and no float value, so it is written flat rather than \
                 as a warranted number: {table:?}"
            );
            for key in table.keys() {
                assert!(
                    ["value", "standard_error", "warrant", "observations"].contains(&key.as_str()),
                    "{path} carries the key {key}, which is not one of the four a warranted \
                     number is written with"
                );
            }
        }
    }

    /// **An evidence count names the unit it counts in, and is absent rather than zero where no
    /// fit produced one.**
    ///
    /// The unit is what makes two counts comparable, and it is not recoverable from the number:
    /// on one cohort the same sample's covered positions and its reads differ by orders of
    /// magnitude. This module's own doc comment gave the wrong unit for two of the three
    /// quantities before a review checked them against the code that produces them, which is why
    /// the unit is in the file rather than in the comment.
    #[test]
    fn an_evidence_count_names_its_unit_and_is_absent_where_there_is_none() {
        let document =
            toml::Value::try_from(a_file_using_every_shape()).expect("a file is a TOML value");
        let mut found = Vec::new();
        tables_carrying_a_warrant(&document, "", &mut found);

        let unit_of = |needle: &str| -> Option<String> {
            let (_, table) = found
                .iter()
                .find(|(path, _)| path.contains(needle))
                .unwrap_or_else(|| panic!("a {needle} row"));
            table.get("observations").map(|count| {
                count
                    .as_table()
                    .expect("an evidence count names its unit, so it is a table")
                    .keys()
                    .next()
                    .expect("and the unit is its one key")
                    .clone()
            })
        };

        assert_eq!(
            unit_of("base_quality_calibration").as_deref(),
            Some("reads")
        );
        assert_eq!(
            unit_of("inbreeding").as_deref(),
            Some("covered_positions"),
            "an inbreeding coefficient is fitted over covered positions, not over windows"
        );
        assert_eq!(
            unit_of("substitution_rate").as_deref(),
            Some("bases_compared"),
            "a repeat-tract substitution rate is fitted over bases compared, not over reads"
        );

        // Absent, not zero: neither of these came from a fit with a sample size.
        assert_eq!(unit_of("fallback_between_locus_share"), None);
        assert_eq!(unit_of("repeat_tract_outlier_weight"), None);
    }

    /// **Each of spec §5's five states is a missing key, and each is distinct from the value a
    /// reader might otherwise collapse it into.**
    ///
    /// That collapsing two of them **changes an answer**, and that they survive a round trip, is
    /// `to_run_parameters`' `the_five_states_survive_the_round_trip`, on fixtures built for it.
    /// What this holds is the shape: for every one of the five, the absent form writes no key at
    /// all, and the form it is confusable with writes a different document.
    #[test]
    fn each_of_the_five_states_is_a_missing_key_and_not_a_value() {
        let fitted = a_file_using_every_shape();
        let document =
            |file: &ParametersFile| toml::Value::try_from(file).expect("a file is a TOML value");

        // 1. No read group identified any contamination: the section is gone, not zeroed.
        let mut uncontaminated = fitted.clone();
        uncontaminated.contamination = None;
        assert!(
            document(&uncontaminated).get("contamination").is_none(),
            "an uncontaminated run writes no contamination section"
        );
        assert!(
            document(&fitted).get("contamination").is_some(),
            "and a run that measured one writes it"
        );

        // 2. Measured and found clean against not measured. Both are near-zero fractions in
        //    memory; here one has a measurement and the other has none.
        let rows = &fitted
            .contamination
            .as_ref()
            .expect("a table")
            .by_read_group;
        let clean = rows
            .iter()
            .find(|row| {
                row.measurement
                    .as_ref()
                    .is_some_and(|found| found.share_of_reads_from_another_sample == 0.0)
            })
            .expect("a read group measured and found clean");
        let unmeasured = rows
            .iter()
            .find(|row| row.measurement.is_none())
            .expect("a read group that identified nothing");
        assert!(
            toml::Value::try_from(unmeasured)
                .expect("a row")
                .get("measurement")
                .is_none(),
            "an unmeasured read group writes no measurement"
        );
        assert_ne!(
            toml::Value::try_from(clean).expect("a row"),
            toml::Value::try_from(unmeasured).expect("a row")
        );

        // 3. A multiplier of exactly one that was defaulted against one that was fitted.
        let mut defaulted = fitted.clone();
        let mut as_fitted = fitted.clone();
        for (file, warrant) in [
            (&mut defaulted, Warrant::Defaulted),
            (&mut as_fitted, Warrant::FittedHere),
        ] {
            file.base_quality_calibration.by_read_group[0].error_probability_multiplier =
                WarrantedValue {
                    value: 1.0,
                    warrant,
                    observations: None,
                    standard_error: None,
                };
        }
        assert_ne!(
            document(&defaulted),
            document(&as_fitted),
            "a defaulted multiplier of 1.0 is not a fitted one"
        );

        // 4 and 5 are gaps the fixture already has, so both are asserted against the emitted
        // document as it stands. **Emptying a table and checking it came out empty is a weaker
        // claim** — it holds for a writer that fills in a row for every stratum it knows about,
        // which is the collapse these two states forbid.
        let table_of = |section: &str| -> Vec<toml::Value> {
            document(&fitted)
                .get("repeat_tracts")
                .and_then(|tracts| tracts.get(section))
                .and_then(toml::Value::as_array)
                .unwrap_or_else(|| panic!("the {section} table"))
                .clone()
        };
        let stratum_of = |row: &toml::Value| -> (i64, i64) {
            (
                row.get("period")
                    .and_then(toml::Value::as_integer)
                    .expect("a period"),
                row.get("reference_repeats")
                    .and_then(toml::Value::as_integer)
                    .expect("a reference repeat count"),
            )
        };

        // 4. A stratum furnished from its period's curves has no allele length variation of its own. The
        //    fixture carries slippage for three strata and a spectrum for one of them.
        let spectra = table_of("allele_length_variation_by_stratum");
        let with_a_spectrum: Vec<(i64, i64)> = spectra.iter().map(stratum_of).collect();
        assert_eq!(
            with_a_spectrum,
            [(2, 6)],
            "one stratum was fitted on its own tracts and writes a spectrum"
        );
        for furnished in [(2, 11), (1, 30)] {
            assert!(
                !with_a_spectrum.contains(&furnished),
                "a stratum furnished from its period's curves has no row at all, rather than a \
                 flat one: {furnished:?}"
            );
        }

        // 5. A slippage group that put no read in a stratum has no row for that pair. Four
        //    strata crossed with two slippage groups is eight pairs; four of them were fitted.
        let slippage = table_of("slippage_by_stratum_and_group");
        let written: Vec<(i64, i64, i64)> = slippage
            .iter()
            .map(|row| {
                let (period, repeats) = stratum_of(row);
                (
                    period,
                    repeats,
                    row.get("slippage_group")
                        .and_then(toml::Value::as_integer)
                        .expect("a slippage group"),
                )
            })
            .collect();
        assert_eq!(
            written.len(),
            4,
            "a row exists only where a group put reads"
        );
        assert!(
            written.contains(&(1, 30, 0)),
            "the pair that was fitted has its row"
        );
        assert!(
            !written.contains(&(1, 30, 1)),
            "the pair with no reads has no row at all, rather than a row of zeros"
        );
    }

    /// **Two shapes the file can spell that no run should mean, recorded rather than endorsed.**
    ///
    /// Both say something spec §5 requires to be said another way, and **neither can be made
    /// unspellable by a shape**: no type can say a `Vec` is non-empty, or that not every row of
    /// one is absent, or that two counts are not both zero without refusing an estimate the fit
    /// might legitimately produce. So they are `validate`'s to refuse, on the way from the file
    /// to `RunParameters` and the run's dense read-group axis.
    ///
    /// Both fail [`ParametersFile::validate`], naming the field — and both still *parse*, which
    /// is the half this test is for. `validate` runs on a parsed value, so a reader that rejected these
    /// earlier, at the text, would make the refusal unreachable and its message never seen; the
    /// two halves have to fail in that order to fail with the message that explains them.
    #[test]
    fn the_two_things_the_shape_accepts_parse_and_are_then_refused() {
        // A contamination table in which nobody was measured — the uncontaminated run, written
        // longhand. Read literally it takes the mixture path with every fraction zero, where
        // absence takes the read likelihood's plain formula.
        let mut longhand = a_file_using_every_shape();
        for row in &mut longhand
            .contamination
            .as_mut()
            .expect("a table")
            .by_read_group
        {
            row.measurement = None;
        }
        let text = toml::to_string(&longhand).expect("serialises");
        let parsed = toml::from_str::<ParametersFile>(&text)
            .expect("it parses: the shape cannot say a table has a measured row");
        let refusal = parsed
            .validate()
            .expect_err("and validate refuses it")
            .to_string();
        assert!(refusal.contains("longhand"), "{refusal}");

        // A measurement carrying the evidence of not being measured: the in-memory
        // `UNMEASURED_READ_GROUP` shape, which a projection written from the view rather than
        // from the fit's estimate would produce.
        let mut evidenceless = a_file_using_every_shape();
        evidenceless
            .contamination
            .as_mut()
            .expect("a table")
            .by_read_group[0]
            .measurement = Some(ContaminationMeasurement {
            share_of_reads_from_another_sample: 0.0,
            markers_with_reads: 0,
            reads_on_markers: 0,
            fitted_from_reads_of: ContaminationFittedFrom::ThisReadGroupsOwnReads,
        });
        let text = toml::to_string(&evidenceless).expect("serialises");
        let parsed = toml::from_str::<ParametersFile>(&text)
            .expect("it parses: the shape cannot say two counts are not both zero");
        let refusal = parsed
            .validate()
            .expect_err("and validate refuses it")
            .to_string();
        assert!(
            refusal.contains("evidence of not being measured"),
            "{refusal}"
        );
    }

    /// **A run with nothing in any table still writes a file that parses.**
    ///
    /// The empty boundary, which no other fixture reaches: a single sample with no repeat tracts
    /// is inside the committed input range (`CLAUDE.md`), and an array of tables that serialises
    /// to nothing and then fails to parse would surface only there.
    #[test]
    fn a_file_with_every_table_empty_round_trips() {
        let mut empty = a_file_using_every_shape();
        empty.fitted_from.samples.clear();
        empty.fitted_from.read_groups.clear();
        empty.fitted_from.census.terms.clear();
        empty.base_quality_calibration.by_read_group.clear();
        // Absence, not an empty table: an uncontaminated run has no section at all.
        empty.contamination = None;
        empty.sequencing_batches.by_read_group.clear();
        empty.sequencing_batches.by_sample.clear();
        empty.inbreeding.by_sample.clear();
        empty.repeat_tracts.slippage_group_by_read_group.clear();
        empty.repeat_tracts.stutter_multiplier_by_read_group.clear();
        empty.repeat_tracts.slippage_by_stratum_and_group.clear();
        empty
            .repeat_tracts
            .allele_length_variation_by_stratum
            .clear();
        empty
            .repeat_tracts
            .allele_length_variation_by_period
            .clear();
        empty.repeat_tracts.substitution_rate_by_stratum.clear();

        let text = toml::to_string(&empty).expect("an empty file serialises");
        let read: ParametersFile = toml::from_str(&text).expect("and parses back");
        assert_eq!(read, empty);
    }

    /// **A stated between-locus share of 1/11 reads back saying whether it was fitted.**
    ///
    /// The run's own median over the strata it fitted can land on exactly 1/11, which is also the
    /// constant reached where it fitted none, and spec §8 names this among the three numbers that
    /// must be marked `defaulted` when they are. **The assertion is on what a reader recovers**,
    /// not on the two documents differing: since `warrant` is a required field of
    /// [`WarrantedValue`], two files whose warrants differ differ by construction, and a test
    /// asserting only that would pass for any shape at all.
    #[test]
    fn a_stated_share_of_one_eleventh_reads_back_saying_whether_it_was_fitted() {
        for warrant in [Warrant::FittedHere, Warrant::Defaulted] {
            let mut file = a_file_using_every_shape();
            file.repeat_tracts.fallback_between_locus_share = WarrantedValue {
                value: 1.0 / 11.0,
                warrant,
                observations: None,
                standard_error: None,
            };
            let text = toml::to_string(&file).expect("serialises");
            let read: ParametersFile = toml::from_str(&text).expect("parses");
            assert_eq!(
                read.repeat_tracts.fallback_between_locus_share.warrant, warrant,
                "a share of exactly 1/11 must not lose which of the two it was"
            );
        }
    }

    /// **A mistyped key is refused rather than absorbed.**
    ///
    /// The hazard is the optional fields: serde's ordinary behaviour discards an unrecognised
    /// key in silence, so `[…share_of_reads_that_slip_origin.smoothin]` would parse and leave `smoothing` — or, for
    /// an `Option`, an absence that is data. `deny_unknown_fields` is a type attribute with no
    /// call-site knob, so this cannot be a property the reader turns on later.
    #[test]
    fn a_mistyped_key_is_refused_rather_than_absorbed() {
        let text = toml::to_string(&a_file_using_every_shape()).expect("serialises");

        // Inserted **into** an existing table rather than under a new header: re-opening a
        // table TOML has already seen is a parse error whatever the keys are, so a test written
        // that way would pass without `deny_unknown_fields` doing anything. `replacen` and not
        // `replace`, because the fixture emits `ploidy = 2` twice — once at the top level and
        // once on a substitution-rate row — and only the first is meant to be sat beside.
        let extra = text.replacen("ploidy = 2", "ploidy = 2\nploidee = 3", 1);
        assert!(
            extra != text,
            "the fixture writes a ploidy for this test to sit beside"
        );
        let refusal = toml::from_str::<ParametersFile>(&extra)
            .expect_err("a misspelled key must not be absorbed")
            .to_string();
        assert!(
            refusal.contains("ploidee"),
            "and the refusal names the key it did not know, got: {refusal}"
        );

        let typoed = text.replace("expected_slipped_reads", "sliped_reads");
        assert!(
            typoed != text,
            "the fixture writes a slipped-read count for this test to misspell"
        );
        assert!(
            toml::from_str::<ParametersFile>(&typoed).is_err(),
            "a misspelled optional key must not read back as absence"
        );

        // **And inside a struct variant of an enum**, which is a separate `serde` code path and
        // the one shape the two assertions above do not reach: everything else in this file is a
        // struct. The refusal here comes from the `toml` crate's own leftover-key check rather
        // than from `deny_unknown_fields` — measured, it fires with the attribute and without —
        // so what this pins is the *behaviour a hand-edited file meets*, not the attribute. It
        // would catch a move to a parser that is laxer than this one.
        let inside_a_variant = text.replacen(
            "strength = 18.5",
            "strength = 18.5\nnote = \"hand-tuned\"",
            1,
        );
        assert!(
            inside_a_variant != text,
            "the fixture writes a penalised level for this test to add a key to"
        );
        let refusal = toml::from_str::<ParametersFile>(&inside_a_variant)
            .expect_err("a key inside a penalised point must not be absorbed either")
            .to_string();
        assert!(
            refusal.contains("note"),
            "and that refusal names the key it did not know, got: {refusal}"
        );
    }

    /// **The inline form the module documents parses**, which is the claim the writer and the
    /// reader meet on.
    ///
    /// The hand-written writer emits one row a line as an inline table; `serde`'s serializer
    /// emits `[[array of tables]]` headers instead, so every other test here parses the one
    /// shape that writer does *not* produce. The nesting this reaches is three deep —
    /// `share_of_reads_that_slip_origin.smoothing.penalised_curve`.
    #[test]
    fn the_documented_inline_form_parses() {
        let text = r#"
format_version = 3
ploidy = 2

[fitted_from]
reference_digest = "abc"
samples = ["TS-1"]
read_groups = [ { read_group = 0, declared_id = "HWI.3", library = "lib3", sample = "TS-1" } ]
census = { terms = [ { term = "the loci actually kept", digest = "def" } ] }

[base_quality_calibration]
by_read_group = [ { read_group = 0, error_probability_multiplier = { value = 1.0, warrant = "defaulted", observations = { reads = 4 } } } ]

# No [contamination] section at all: this run is uncontaminated, which is spec §5's first state
# and a different claim from a table of zeros.

[sequencing_batches]
batching_was_declared = false
by_read_group = [ { read_group = 0, batch = 0 } ]
by_sample = [ { sample = "TS-1", batch = 0 } ]

[inbreeding]
by_sample = [ { sample = "TS-1", inbreeding_coefficient = { value = 0.42, warrant = "fitted_here", observations = { covered_positions = 180600412 } } } ]

[ordinary_site_prior]
reference_concentration = 1.0
alternative_concentration_total = 0.0006
rung = "fitted_curve"

[repeat_tracts]
fallback_between_locus_share = { value = 0.09090909090909091, warrant = "defaulted" }
slippage_group_by_read_group = [ { read_group = 0, slippage_group = 0 } ]
slippage_by_stratum_and_group = [ { period = 2, reference_repeats = 6, slippage_group = 0, share_of_reads_that_slip = 0.04, shorter_share = 0.8, fall_off = 0.3, share_of_reads_that_slip_origin = { smoothing = { penalised_curve = { strength = 18.5, eased_here = true, reach = "inside_the_fitted_range" } }, expected_slipped_reads = 8000.5 } } ]
allele_length_variation_by_stratum = []
allele_length_variation_by_period = []
substitution_rate_by_stratum = []

[stated_constants]
repeat_tract_outlier_weight = { value = 0.20, warrant = "defaulted" }
"#;
        let file: ParametersFile = toml::from_str(text).expect("the documented inline form parses");

        let row = &file.repeat_tracts.slippage_by_stratum_and_group[0];
        assert_eq!(
            row.share_of_reads_that_slip_origin.expected_slipped_reads,
            Some(8000.5)
        );
        assert!(
            matches!(
                row.share_of_reads_that_slip_origin.smoothing,
                LevelSmoothing::PenalisedCurve {
                    strength: 18.5,
                    eased_here: true,
                    reach: CurveReach::InsideTheFittedRange,
                }
            ),
            "the three-deep inline nesting reaches the strength and the reach"
        );
        // The omitted key is absence, not a default: this row has no shares origin at all, and
        // the whole document has no contamination section.
        assert!(row.shorter_share_and_fall_off_origin.is_none());
        assert!(
            file.contamination.is_none(),
            "an omitted contamination section reads as an uncontaminated run"
        );
    }

    /// **What format version this build writes.**
    ///
    /// Pinned so that bumping it is a deliberate act with a test to change, rather than a literal
    /// somebody edits in a fixture.
    #[test]
    fn the_format_version_this_build_writes_is_fifteen() {
        assert_eq!(FORMAT_VERSION, 15);
        assert_eq!(a_file_using_every_shape().format_version, 15);
    }

    /// **A version-3 file still parses, with both informational tables absent** — the fixture
    /// with its version set back, the two tables and format 5's key taken out of its text, and the
    /// outlier weight at the 0.20 a build before format 6 recorded — **but a run refuses it at
    /// its `format_version`**, as it refuses a version-11 file: since 2026-12-09 every file
    /// before version 12 carries a multiplier fitted before base-quality recalibration, which
    /// would count the same errors twice. **A version-16 file is refused** too; and a version-3
    /// build's reader, which knows neither table, would refuse a version-4 file rather than
    /// misread it: every table refuses a key it does not know, so the written text of either
    /// table, put in a file whose shape lacks it, is refused naming the key.
    #[test]
    fn a_file_before_version_twelve_parses_and_is_refused_and_a_version_sixteen_file_is_refused() {
        let mut version_three = a_file_using_every_shape();
        version_three.format_version = 3;
        version_three.ordinary_site_prior.fitted_density = None;
        version_three.duplicated_positions = None;
        version_three.repeat_tracts_left_out = None;
        version_three.misread_after_runs = None;
        version_three.snp_indel_fit = None;
        version_three.population_structure = None;
        version_three
            .repeat_tracts
            .stutter_multiplier_by_read_group
            .clear();
        version_three
            .repeat_tracts
            .fallback_between_locus_share_with_own_shares = None;
        version_three
            .stated_constants
            .repeat_tract_outlier_weight
            .value = 0.20;
        let read = ParametersFile::from_toml(&version_three.to_toml())
            .expect("a version-3 file is a parameters file");
        assert_eq!(read, version_three);
        assert!(read.ordinary_site_prior.fitted_density.is_none());
        assert!(read.duplicated_positions.is_none());
        let refusal = read
            .validate()
            .expect_err("a version-3 file predates recalibration");
        assert!(
            matches!(
                &refusal,
                ParametersFileError::Meaningless { field, problem }
                    if field == "format_version"
                        && problem.starts_with("is 3, from before base-quality recalibration")
            ),
            "{refusal:?}"
        );

        let mut version_eleven = a_file_using_every_shape();
        version_eleven.format_version = 11;
        let read = ParametersFile::from_toml(&version_eleven.to_toml())
            .expect("a version-11 file with this build's keys parses");
        let refusal = read
            .validate()
            .expect_err("a version-11 file predates recalibration");
        assert!(
            matches!(
                &refusal,
                ParametersFileError::Meaningless { field, problem }
                    if field == "format_version"
                        && problem.starts_with("is 11, from before base-quality recalibration")
                        && problem.contains("count the same errors twice")
            ),
            "{refusal:?}"
        );

        let mut version_sixteen = a_file_using_every_shape();
        version_sixteen.format_version = 16;
        let read = ParametersFile::from_toml(&version_sixteen.to_toml())
            .expect("a version-16 file with this build's keys parses");
        assert!(matches!(
            read.validate(),
            Err(ParametersFileError::Meaningless { field, .. }) if field == "format_version"
        ));

        let written = a_file_using_every_shape().to_toml();
        for header in [
            "[ordinary_site_prior.fitted_density]\n",
            "[duplicated_positions]\n",
            "[repeat_tracts_left_out]\n",
        ] {
            assert_eq!(written.matches(header).count(), 1, "{header}");
            let with_an_unknown_key =
                written.replacen(header, &format!("{header}later_key = 1.0\n"), 1);
            let error = ParametersFile::from_toml(&with_an_unknown_key)
                .expect_err("a key this build does not know is refused");
            assert!(
                format!("{error:?}").contains("later_key"),
                "a key unknown to {header} is refused naming it: {error:?}"
            );
        }
    }

    /// **The informational tables are not groups of fitted numbers**: a file with both tables
    /// reports the same groups fitted and not fitted as the same file without them
    /// (`parameter_prepass_joint_fit.md` §2.1.3, traps).
    #[test]
    fn the_informational_tables_do_not_count_as_fitted_groups() {
        let with = a_file_using_every_shape();
        let mut without = with.clone();
        without.ordinary_site_prior.fitted_density = None;
        without.duplicated_positions = None;
        assert_eq!(with.what_the_run_fitted(), without.what_the_run_fitted());
    }
}

#[cfg(test)]
pub(crate) mod tests_support {
    use super::{Misplacement, MisplacementClassRow, MisplacementReadGroupRow};

    /// A row `estimate-parameters` wrote: read group 1 of `plant_a`, fitted from its own reads,
    /// with its `E[1 − p]` and the positions it rests on.
    pub(crate) fn an_estimate_parameters_row() -> MisplacementReadGroupRow {
        MisplacementReadGroupRow {
            read_group: 1,
            sample: "plant_a".to_owned(),
            top_mapq: 60,
            fragment_bound: 612,
            paired: true,
            fitted_from: "own_reads".to_owned(),
            sites: 98_765,
            floor: Some(0.000_2),
            foreign_share: Some(0.000_6),
            foreign_share_from: "floor".to_owned(),
            fitted_by: super::FITTED_BY_ESTIMATE_PARAMETERS.to_owned(),
            expected_reference_in_foreign: Some(1.0 / 3.0),
            reference_in_foreign_positions: Some(1_234),
        }
    }

    /// A `[misplacement]` section as the first pass writes it: one shallow cohort read group
    /// fitted from settled sites, and one absent.
    pub(crate) fn a_misplacement_section() -> Misplacement {
        Misplacement {
            read_groups: vec![
                MisplacementReadGroupRow {
                    read_group: 0,
                    sample: "plant_a".to_owned(),
                    top_mapq: 60,
                    fragment_bound: 612,
                    paired: true,
                    fitted_from: "settled_sites".to_owned(),
                    sites: 81_234,
                    floor: Some(0.000_125),
                    foreign_share: None,
                    foreign_share_from: "none".to_owned(),
                    fitted_by: crate::calling::parameters_file::FITTED_BY_FIRST_PASS.to_owned(),
                    expected_reference_in_foreign: None,
                    reference_in_foreign_positions: None,
                },
                MisplacementReadGroupRow {
                    read_group: 0,
                    sample: "plant_b".to_owned(),
                    top_mapq: 60,
                    fragment_bound: 1_500,
                    paired: false,
                    fitted_from: "shallow_alone".to_owned(),
                    sites: 0,
                    floor: None,
                    foreign_share: None,
                    foreign_share_from: "none".to_owned(),
                    fitted_by: crate::calling::parameters_file::FITTED_BY_FIRST_PASS.to_owned(),
                    expected_reference_in_foreign: None,
                    reference_in_foreign_positions: None,
                },
            ],
            classes: vec![MisplacementClassRow {
                sample: "plant_a".to_owned(),
                read_group: 0,
                mapq_part: 2,
                mate: "in_place".to_owned(),
                fingerprint: false,
                chance: 0.052_5,
                warrant: "fitted".to_owned(),
                reads: 12_345.0,
            }],
        }
    }
}
