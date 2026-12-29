#!/bin/bash
set -euo pipefail
export CASE=$1
mkdir "$WORK/$CASE"
cd "$WORK/$CASE"
cp "$WORK"/bin/* .
ref="$ROOT/archive/$CASE"
bash live.sh "$CASE" || { tail check.log; head check.time solve.time; exit 1; }
"$PYTHON" -O -B audit.py
for file in materials.sha256 factors.sha256 envelope.csv pieces.sha256; do
    cmp "$file" "$ref/$file"
done
bash spot.sh
mode=hold
if [[ $CASE = TD0-* ]]; then mode=first; fi
/usr/bin/time -l "$PYTHON" -O -B arb_check.py "$mode" >arb.log 2>&1 || { cat arb.log; exit 1; }
grep 'Arb PASS' arb.log
echo "$CASE PASS O3 all pieces, ASan/UBSan first, Arb $mode"
