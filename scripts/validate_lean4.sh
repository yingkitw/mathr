#!/usr/bin/env bash
# Compile mathr Lean exports against Mathlib (requires elan + network on first run).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

if ! command -v lean >/dev/null || ! command -v lake >/dev/null; then
  echo "error: install Lean 4 via elan (https://leanprover.github.io/lean4/doc/setup.html)" >&2
  exit 1
fi

cargo run --quiet --example lean4_validation_gen

cd "$ROOT/lean-validation"
if [[ ! -d .lake ]]; then
  echo "==> lake update (first run; downloads Mathlib)..."
  lake update
  echo "==> fetching Mathlib cache..."
  lake exe cache get || true
fi

echo "==> lake build MathrLeanValidation"
lake build MathrLeanValidation
echo "OK: Lean 4 / Mathlib compile validation passed"