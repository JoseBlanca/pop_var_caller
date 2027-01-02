//! # `pop_var_caller`
//!
//! A population variant caller: SNPs, indels and repeat tracts, from one sample to a cohort, from
//! aligned reads to one VCF. Its design is under `doc/devel/ng/` (`spec/` says what each part must
//! do, `arch/` how it is built).
//!
//! The modules, roughly in the order a run reaches them:
//!
//! - [`bam`], [`fasta`], [`regions`] — the inputs: alignment files, the reference and region lists.
//! - [`reference_info`], [`ref_seq`], [`raw_chrom_reader`] — the reference: its contig table and
//!   digest, and its bases.
//! - [`tandem_repeat`], [`repeat_catalog`] — every tandem repeat in the reference, found once and
//!   written beside the FASTA.
//! - [`region_typing`], [`segmentation_inputs`] — what each stretch of the reference is — a *typed
//!   region*: a repeat tract or generic sequence — and the settings that decide it.
//! - [`read`], [`alignment`] — a decoded read turned into evidence: filtered, prepared,
//!   left-aligned, and lined up against the reference across repeat tracts.
//! - [`base_quality_recalibration`] — for each read group, the misread rate measured at each stated
//!   base quality, which the walk charges in place of the rate the quality states.
//! - [`locus_generation`] — one sample's loci over those typed regions; [`psp`] — the per-sample
//!   store (one file per sample) the loci can be written to and the cohort merge, below, reads
//!   back.
//! - [`window_coverage`], [`paralog`] — each sample's depth and GC fraction by window, and the
//!   hidden-duplication filter's statistics built on them.
//! - [`segment_summary`], [`segment_detection`] — a small summary of each sample in its psp, and each
//!   sample's duplicated and inbred segments found from a cohort's summaries, by `detect-segments`
//!   and by `estimate-parameters` before its fits.
//! - [`parameter_estimation`] — the error rates, heterozygosity and inbreeding the caller runs on,
//!   measured from the cohort's own loci before anything is called.
//! - [`misread_context`] — which entry of the misread-after-a-run table a base belongs to: one rule
//!   the parameter pre-pass counts by and calling charges by.
//! - [`cohort_observation`] — what the cohort merge hands the calling steps: one assembled
//!   cohort locus, each sample's evidence over it, and the rule that decides it is built.
//! - [`calling`], [`genetics`] — candidate alleles, read likelihoods, genotype priors, the loop
//!   that fits each site's allele frequencies, and site quality.
//! - [`neighbour_evidence`], [`read_phase`] — refinement with the samples a sample shares stretches
//!   of chromosome with, and the phase written from it and from the reads themselves.
//! - [`run`] — what a run is made of: the walk over each sample's alignments, the psp files it can
//!   store, the parameter fit, the cohort merge that joins every sample's loci, and the calling
//!   that follows; [`vcf`] — the one file a run writes.
//! - [`types`] — the vocabulary the steps share.
//!
//! Small helpers the rest shares:
//!
//! - [`float`] — `ln`, `exp` and the other transcendental functions computed in Rust, so a result
//!   has the same bits on every platform;
//! - [`splitmix`] — the hash that thins reads by the same key in the psp read cap and the
//!   read-phase cap;
//! - [`memory_limit`] — the most memory the process may hold, which bounds the refinement's
//!   memory budget;
//! - [`open_files`] — the most files the process may open, checked against what a run will hold
//!   before it reads any data;
//! - [`error_render`], [`progress_text`] — how an error and a progress line are written.
//!
//! The command line is [`cli`].
//!
//! The tandem-repeat scanner is this crate's own; nothing here depends on `trf-mod`, whose output
//! survives only as a committed test catalog (the test-only `golden_catalog`).
//!
//! **This caller was written as "ng", beside an older one, and replaced it on 2026-09-13.** The
//! older caller — "production" in this tree's comments — was a two-phase engine: a pileup, a
//! `.psp` store in a format this crate's [`psp`] does not share, and a cohort caller, under what
//! were `src/pileup/`, `src/psp/`, `src/var_calling/`, `src/ssr/`, `src/vcf/` and their neighbours
//! (`src/psp/` and `src/vcf/` now hold this crate's own modules of those names). ng
//! copied production's code wherever it needed one of its behaviours, changed its own copy, and
//! checked the copies against production in tests. Before production was deleted, every answer
//! those tests compared against was frozen into fixtures — production's answers as its code stood
//! at commit `d9e7b076` (`doc/devel/implementation_plans/promote_ng_to_production.md`). So a
//! comment that says "production's", "ported from" or "copied from" means that caller, and its
//! source is whole at commit `74e424ea`, the last before the deletion. ng's modules then moved
//! from `src/ng/` up to the crate root; the design documents keep the name (`doc/devel/ng/`), and
//! a comment that says "ng" means this caller.
//!
//! ## Feature flags
//!
//! - `dhat-heap` — opt-in `dhat::Alloc` global allocator for heap
//!   profiling under benches and examples. Bench/example use only;
//!   not for production builds.
//! - `alloc-mimalloc` — the `mimalloc` global allocator, **on by
//!   default**: faster and smaller than the system allocator on this
//!   crate's workloads, measured on the cohort merge (and before
//!   that on the deleted production caller's `var-calling` path).
//!   `--no-default-features` opts out.
//!   Cannot hold the `#[global_allocator]` slot alongside `dhat-heap`,
//!   which wins it — so a heap profile is
//!   `--no-default-features --features dhat-heap`.

// **The library never prints** (`doc/devel/ng/spec/command_line.md` §7.7): it states events
// with `tracing`, and only the binary decides where they go. `clippy.toml` lets tests print.
#![warn(clippy::print_stdout, clippy::print_stderr)]
#![forbid(unsafe_code)]

#[cfg(test)]
pub(crate) mod damaged_text;
#[cfg(test)]
pub(crate) mod golden_catalog;

#[cfg(test)]
pub(crate) mod production_post_filter;

#[cfg(test)]
mod scanner_parity;

pub mod alignment;
pub mod bam;
pub mod base_quality_recalibration;
pub mod calling;
pub mod cli;
pub mod cohort_observation;
pub mod error_render;
pub mod fasta;
pub mod float;
pub mod genetic_groups;
pub mod genetics;
pub mod linear_algebra;
pub mod locus_generation;
pub mod memory_limit;
pub mod misread_context;
pub mod neighbour_evidence;
pub mod open_files;
pub mod paralog;
pub mod parameter_estimation;
pub mod progress_text;
pub mod psp;
pub mod raw_chrom_reader;
pub mod read;
pub mod read_phase;
pub mod ref_seq;
pub mod reference_info;
pub mod region_typing;
pub mod regions;
pub mod repeat_catalog;
pub mod run;
pub mod segment_detection;
pub mod segment_summary;
pub mod segmentation_inputs;
pub mod splitmix;
pub mod stutter_shares;
pub mod tandem_repeat;
pub mod types;
pub mod vcf;
pub mod window_coverage;

pub use ref_seq::{ContigTable, EvictableRefSeq, RawRefSeq, RefSeq, RefSeqError, WindowedRefSeq};
#[cfg(test)]
pub use ref_seq::{InMemoryRefSeq, ResidentRefSeq};
pub use types::{
    BaseQual, Bp, ContigId, DomainError, ErrorRate, InbreedingF, MapQual, MismatchFraction, Ploidy,
};
