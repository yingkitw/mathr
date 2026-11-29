//! Generate `lean-validation/MathrLeanValidation/Auto.lean` for Mathlib compile checks.
//!
//! ```bash
//! cargo run --example lean4_validation_gen
//! ```

use mathr::lean::{to_lean_validation_module, LEAN_GOLDEN_SOURCES};
use mathr::parser::Parser;
use mathr::symbolic;
use std::io::Write;
use std::path::PathBuf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut sources: Vec<String> = LEAN_GOLDEN_SOURCES.iter().map(|s| (*s).to_string()).collect();

    for src in ["x^3 + 2*x", "exp(x^2)", "1/(x^2 - 1)", "x^2 - 4"] {
        sources.push(src.to_string());
    }

    let e = Parser::parse("x^3 + 2*x")?;
    let d = symbolic::differentiate(&e, "x")?;
    let d_src = format!("{d}");
    if Parser::parse(&d_src).is_ok() {
        sources.push(d_src);
    }

    let e = Parser::parse("1/(x^2 - 1)")?;
    if let Ok(a) = mathr::apart::apart(&e, "x") {
        let a_src = format!("{a}");
        if Parser::parse(&a_src).is_ok() {
            sources.push(a_src);
        }
    }

    let refs: Vec<&str> = sources.iter().map(String::as_str).collect();
    let lean = to_lean_validation_module(&refs)?;
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let out = root.join("lean-validation/MathrLeanValidation/Auto.lean");
    std::fs::create_dir_all(out.parent().unwrap())?;
    std::fs::File::create(&out)?.write_all(lean.as_bytes())?;
    eprintln!("wrote {} ({} defs)", out.display(), refs.len());
    Ok(())
}