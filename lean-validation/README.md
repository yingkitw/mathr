# Mathlib compile validation for mathr Lean exports

This Lake project type-checks batched `to_lean_validation_module` output against **Mathlib**
(Lean 4.36).

## Quick start

From the repo root (with [elan](https://leanprover.github.io/lean4/doc/setup.html) installed):

```bash
./scripts/validate_lean4.sh
```

Or manually:

```bash
cargo run --example lean4_validation_gen
cd lean-validation
lake update          # first time only
lake exe cache get   # prebuilt Mathlib oleans (recommended)
lake build MathrLeanValidation
```

`MathrLeanValidation/Auto.lean` is generated and gitignored.