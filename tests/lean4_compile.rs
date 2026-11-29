//! Optional Lean 4 + Mathlib compile validation (not run in default CI).
//!
//! ```bash
//! ./scripts/validate_lean4.sh
//! # or
//! MATHR_LEAN4_VALIDATE=1 cargo test --test lean4_compile -- --ignored
//! ```

use std::path::PathBuf;
use std::process::Command;

fn manifest_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

#[test]
#[ignore = "requires Lean 4 + Mathlib — run ./scripts/validate_lean4.sh or set MATHR_LEAN4_VALIDATE=1 and --ignored"]
fn lean4_mathlib_compiles_export_corpus() {
    if std::env::var("MATHR_LEAN4_VALIDATE").is_err() {
        return;
    }
    let script = manifest_dir().join("scripts/validate_lean4.sh");
    let status = Command::new("bash")
        .arg(&script)
        .current_dir(manifest_dir())
        .status()
        .unwrap_or_else(|e| panic!("failed to run {}: {e}", script.display()));
    assert!(
        status.success(),
        "Lean 4 validation failed (see output above)"
    );
}

#[test]
fn lean4_validation_module_uses_golden_corpus() {
    use mathr::lean::{to_lean_validation_module, LEAN_GOLDEN_SOURCES};
    let lean = to_lean_validation_module(LEAN_GOLDEN_SOURCES).unwrap();
    assert!(lean.starts_with("import Mathlib"));
    assert!(lean.contains("namespace MathrValidation"));
    assert!(lean.contains(&format!("corpus_{:02}", LEAN_GOLDEN_SOURCES.len() - 1)));
}