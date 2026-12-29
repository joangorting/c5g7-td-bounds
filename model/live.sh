#!/bin/bash
set -euo pipefail
export CASE=$1 DIAG=0
"$PYTHON" materials.py
./check factors | shasum -a 256 > factors.sha256
shasum -a 256 input.dat > materials.sha256
m=30
if [[ $1 = TD0-2 ]]; then m=28; fi
if [[ $1 = TD0-4 || $1 = TD0-5 ]]; then m=34; fi
solver=ramp.py
if [[ $1 = TD0-* ]]; then solver=propose.py; fi
/usr/bin/time -l "$PYTHON" "$solver" pipe "$m" 1.24 13 3>&1 >solve.log 2>solve.time | /usr/bin/time -l "$PYTHON" pipe.py 2>pipe.time | /usr/bin/time -l ./check >check.log 2>check.time
tail -1 check.log
