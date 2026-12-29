#!/bin/bash
set -euo pipefail
export ROOT="$(cd "$(dirname "$0")" && pwd -P)"
cd "$ROOT"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
unset FINE CASE SAN_BIN
cases=(TD3-4 TD0-1 TD0-2 TD2-2 TD1-1)
case "${1:-}" in
  --full-17) cases=(TD3-{4,3,2,1} TD0-{1,2,3,4,5} TD2-{1,2,3} TD1-{1,2,3,4,5});;
  "") ;;
  *) exit 2;;
esac
echo '[1/6] Inventory'
start=$(python3 -I -B audit/manifest.py)
echo "$start"
WORK=$(mktemp -d /tmp/c5g7rc1.XXXXXXXX)
export WORK TMPDIR="$WORK" CLANG_MODULE_CACHE_PATH="$WORK/cache"
trap 'rm -rf "$WORK"' EXIT
echo '[2/6] Pure Lean'
cp -R lean "$WORK/"
(cd "$WORK/lean"; bash verify.sh)
echo '[3/6] Numerical verification'
if [[ -z "${PYTHON:-}" ]];then
    if python3 -c 'import numpy,scipy,flint' 2>/dev/null; then
        PYTHON=$(command -v python3)
    else
        uv venv --offline --python 3.12.16 "$WORK/env"
        uv pip install --offline --python "$WORK/env/bin/python" -r model/requirements.txt
        PYTHON="$WORK/env/bin/python"
    fi
fi
export PYTHON
"$PYTHON" -B -c 'import sys,numpy,scipy,flint
if (sys.version_info[:3],numpy.__version__,scipy.__version__,flint.__version__)!=((3,12,16),"2.6.0","1.18.1","0.9.0"):raise SystemExit("use pinned Python environment")'
python3 -O -B audit/archive.py
mkdir "$WORK/bin"
cp model/* verifiers/* "$WORK/bin/"
(
 cd "$WORK/bin"
 bash build.sh
 bash sanitize.sh
 "$PYTHON" nodes.py | cmp - nodes.hpp
 "$PYTHON" prepare.py 7e-13 >prepare.log
 cmp start.dat "$ROOT/model/start.dat"
 for family in TD3-{1,2,3,4} TD2-{1,2,3} TD1-{1,2,3,4,5} TD0-{5,4,3,2,1};do
   CASE=$family "$PYTHON" materials.py >materials.log
   CASE=$family "$PYTHON" -O -B audit.py
   shasum -a 256 -c "$ROOT/archive/$family/materials.sha256"
   ./check factors | shasum -a 256 | cmp - "$ROOT/archive/$family/factors.sha256"
 done
 ./check root
 "$PYTHON" -O -B arb_check.py root
)
printf '%s\n' "${cases[@]}" | xargs -P 2 -n 1 bash "$ROOT/verifiers/run_case.sh"
echo '[4/6] Printed claims and negative controls'
for opt in '' '-O'; do
    python3 $opt -B audit/check_paper_bounds.py
    python3 $opt -B audit/tamper_suite.py "$WORK/TD0-1"
done
echo '[5/6] Reproducible PDF'
bash paper/verify.sh "$WORK"
echo '[6/6] Inventory continuity'
end=$(python3 -I -B audit/manifest.py)
test "$start" = "$end"
echo "$end"
echo "PASS RC1 local replay, ${#cases[@]} live streams"
