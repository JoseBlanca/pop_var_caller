//! **A `PVC_…` variable that is not a switch of pvc stops the command**, as a person runs it: an
//! old script that sets a switch removed since would otherwise measure the default caller and
//! label it as the switch. What only the process can show is the exit status and that the terminal
//! names the variable; the rules themselves are tested in `cli::environment_switches`.

use std::process::{Command, Output};

/// Run `pvc repeat-catalog` on a reference that does not exist, with `variable` set and every other
/// `PVC_…` variable taken out.
fn pvc_with(variable: &str) -> Output {
    let here = tempfile::tempdir().expect("a directory");
    let mut command = Command::new(env!("CARGO_BIN_EXE_pvc"));
    command
        .args(["repeat-catalog", "--reference", "missing.fa"])
        .args(["--output", "catalog.parquet"])
        .current_dir(here.path());
    for (name, _) in std::env::vars() {
        if name.starts_with("PVC_") {
            command.env_remove(name);
        }
    }
    command
        .env(variable, "on")
        .output()
        .expect("the pvc binary starts")
}

#[test]
fn a_variable_that_is_no_switch_of_pvc_stops_the_command() {
    let refused = pvc_with("PVC_NO_SUCH_SWITCH");
    let printed = String::from_utf8_lossy(&refused.stderr);
    assert_eq!(refused.status.code(), Some(1), "{printed}");
    assert!(
        printed.contains("PVC_NO_SUCH_SWITCH is not a switch of this pvc"),
        "{printed}"
    );
    // Judged before anything is read: the missing reference is not what stopped it.
    assert!(!printed.contains("missing.fa"), "{printed}");
}

#[test]
fn a_variable_the_scripts_keep_for_themselves_does_not() {
    let ran = pvc_with("PVC_BIN");
    let printed = String::from_utf8_lossy(&ran.stderr);
    assert!(!printed.contains("is not a switch"), "{printed}");
    assert!(
        printed.contains("missing.fa"),
        "the command went on to its input: {printed}"
    );
}
