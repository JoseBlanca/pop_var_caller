//! The `pvc` binary's command line: [`command_line`] owns the top-level `Parser` and the
//! subcommand enum, [`parsers`] the value parsers several subcommands share, and one module per
//! subcommand owns its `Args`, its `run_*` and its `#[non_exhaustive]` error enum.
//!
//! This was `pop_var_caller_exp`, ng's experiment binary, kept apart from the production
//! `pop_var_caller` binary so that ng's experiment knobs never grew it
//! (`doc/devel/ng/spec/typed_regions_cli.md` §2). When production was deleted, the binary took
//! its name (since renamed `pvc`) and this module moved from `src/pop_var_caller_exp/`; the
//! subcommands kept their names.

pub mod call_from_alignments;
pub mod call_from_psps;
pub mod calling_run;
pub mod command_line;
#[cfg(test)]
mod cross_platform_digests;
pub mod detect_segments;
pub mod environment_switches;
pub mod estimate_contamination;
pub mod estimate_parameters;
pub mod generate_psps;
pub mod inbreeding_segments;
pub mod inspect_psp;
#[cfg(test)]
mod mode_equivalence;
pub mod parsers;
pub(crate) mod provenance;
pub mod psp_inputs;
pub mod repeat_catalog;
pub mod resume_calling;
pub mod run_ground;
pub mod run_output;
pub mod segments_of_the_run;
#[cfg(test)]
pub(crate) mod test_fixtures;
pub mod typed_regions;

pub use call_from_alignments::{
    CallFromAlignmentsArgs, CallFromAlignmentsCliError, run_call_from_alignments,
};
pub use call_from_psps::{CallFromPspsArgs, CallFromPspsCliError, run_call_from_psps};
pub use command_line::{Cli, DevCommand, PopVarCallerCommand};
pub use detect_segments::{DetectSegmentsArgs, DetectSegmentsCliError, run_detect_segments};
pub use estimate_contamination::{
    EstimateContaminationArgs, EstimateContaminationCliError, run_estimate_contamination,
};
pub use estimate_parameters::{
    EstimateParametersArgs, EstimateParametersCliError, run_estimate_parameters,
};
pub use generate_psps::{GeneratePspsArgs, GeneratePspsCliError, run_generate_psps};
pub use inspect_psp::{InspectPspArgs, InspectPspCliError, run_inspect_psp};
pub use repeat_catalog::{RepeatCatalogArgs, RepeatCatalogCliError, run_repeat_catalog};
pub use resume_calling::{ResumeCallingArgs, ResumeCallingCliError, run_resume_calling};
pub use typed_regions::{TypedRegionsArgs, TypedRegionsCliError, run_typed_regions};
