set -euo pipefail
mkdir san
cp input.dat start.dat san/
(cd san; cat ../spot.bin | /usr/bin/time -l "${SAN_BIN:-../sanitized}" spot >asan.log 2>asan.time)
head -2 envelope.csv | cmp - san/envelope.csv
