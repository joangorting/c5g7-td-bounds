set -euo pipefail
export SOURCE_DATE_EPOCH=1700000000
for d in "$1/pdf1" "$1/pdf2"; do
 mkdir "$d"
 cp paper/{main.tex,histories.pdf,ladder.pdf} "$d/"
 (cd "$d"
  tectonic -X compile --only-cached --keep-logs main.tex >compile.log 2>&1 || { cat compile.log; exit 1; }
  if grep -Ei 'warning:|overfull|underfull|LaTeX Warning|Package .*Warning' compile.log main.log;then exit 1;fi
  grep -Eq '13 pages' main.log || { tail main.log; exit 1; }
 )
 cmp "$d/main.pdf" paper/main.pdf
done
cmp "$1/pdf1/main.pdf" "$1/pdf2/main.pdf"
echo "PDF PASS 13 pages, two identical builds, no warnings"
