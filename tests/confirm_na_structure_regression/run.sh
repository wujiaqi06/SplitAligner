#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
TEST_DIR="$ROOT_DIR/tests/confirm_na_structure_regression"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

# Keep the historical input/expected files unchanged. The old fixture combines
# different structural masks and missing numeric D evidence; paired finalize
# now rejects that unsupported combination before producing classified files.
if perl "$ROOT_DIR/scripts/confirm_na_structure.pl" \
  --fix "$TEST_DIR/fix.matrix_with_fuse.txt" \
  --free "$TEST_DIR/free.matrix_with_fuse.txt" \
  --fix_state "$TEST_DIR/fix.primitive_state.tsv" \
  --free_state "$TEST_DIR/free.primitive_state.tsv" \
  -o "$TMP_DIR/out" >"$TMP_DIR/check.log" 2>&1; then
  echo "[FAIL] Invalid historical pair was accepted" >&2
  exit 1
fi
grep -q "Paired finalize gene 'gene1' branch B5" "$TMP_DIR/check.log"
grep -q 'Retained taxa differ' "$TMP_DIR/check.log"
[ ! -e "$TMP_DIR/out.fix.na_classified.txt" ]
[ ! -e "$TMP_DIR/out.free.na_classified.txt" ]
echo "[PASS] Historical incompatible pair rejected; original fixture and expected artifacts preserved"
