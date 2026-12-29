#!/bin/bash
set -euo pipefail
export PATH="${LEAN_TOOLCHAIN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin}:$PATH"
export LEAN_NUM_THREADS=2
test "$(cat lean-toolchain)" = leanprover/lean4:v4.36.0
lean --version | grep 'version 4.36.0,'
python3 -I -B audit.py
lake --wfail build
lake env leanchecker --fresh Comparison
lake env lean Check.lean | tee axioms.log
python3 -I -B audit.py verify
lake env leanexport Comparison -- $(cat roots) >proofs.ndjson
cat >nanoda.json <<'JSON'
{"export_file_path":"proofs.ndjson","use_stdin":false,"permitted_axioms":["propext","Quot.sound"],"unpermitted_axiom_hard_error":true,"nat_extension":true,"string_extension":true,"print_success_message":true,"pp_to_stdout":true,"print_axioms":true}
JSON
nanoda_bin nanoda.json 2>&1 | tee nano.log
grep -Eq 'Checked [1-9][0-9]* declarations with no errors' nano.log
con-ron --verified --jobs=2 proofs.ndjson 2>&1 | tee con.log
grep -Eq 'accepted [1-9][0-9]* declarations \(--verified\)' con.log
