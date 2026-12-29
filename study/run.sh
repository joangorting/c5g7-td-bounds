#!/bin/bash
# Run from this directory. Redirected study logs are created here.
set -euo pipefail
export TMPDIR="$PWD" CLANG_MODULE_CACHE_PATH="$PWD/clangcache" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
py=${PYTHON:-../../nuclear_gate_2a_c5g7_td/.venv/bin/python}
unset FINE
compile() {
    clang++ -O3 -mcpu=native -std=c++17 -dynamiclib -fblocks "$@"
}
run() {
    local output=$1
    shift
    /usr/bin/time -l "$py" "$@" > "$output.log" 2>&1
}
for b in 0 1 3 4; do run "fv0-$b" fv0.py "$b"; done
compile sweep.cpp -o sweep.dylib
for m in 1 2 3; do run "m$m" moc.py "$m"; done
for m in 1 2 3; do run "td$m" kinetics.py "$m" 1 3 4 1 22 34; done
compile -ffp-contract=off fine.cpp -o fine.dylib
FINE=1 run m4 moc.py 4
FINE=1 run td4 kinetics.py 4 1 3 4 1 22 34
compile -ffp-contract=off sweep.cpp -o sweep.dylib
run td1_double kinetics.py 1 2 3 4 1 22 34
compile -ffp-contract=off flight.cpp -o flight.dylib
run flight flight.py
run short_flight short_flight.py
compile fv.cpp -o fv.dylib
for d in 1 3; do compile -DDIV="$d" general.cpp -o "fv$d.dylib"; done
for a in 2 8; do run "coarse$a" general_fv.py "$a" 1; done
for a in 4 6 8; do
    run "fv$a" fv.py "$a"
    run "fine$a" general_fv.py "$a" 3
done
run summary summarize.py
