#!/bin/sh
# Run in the unzipped directory. Originals in results/ are read-only inputs.
set -eu
cd "$(dirname "$0")"
unset MEAN SKIP_VALID PYTHONOPTIMIZE
mkdir -p rerun
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra bb.cpp -o rerun/bb
cd rerun
python3 ../bb144.py
python3 ../pairs.py > pairs.txt
./bb basis nms 20 1000000 123456 .01 .03 .05 > basis.csv
./bb basis spa 20 200000 9832 .01 .03 .05 > basis_spa.csv
SKIP_VALID=1 ./bb mean 20 1000000 2000 673921 .03 .05 > mean.csv
SKIP_VALID=1 ./bb nms 20 1000000 3000 673921 .02 .03 .05 > high.csv
./bb dynamic nms 20 1000000 673921 .02 .03 .05 > dhigh.csv
for t in 5 10; do
    SKIP_VALID=1 ./bb mean "$t" 1000000 0 673921 .03 > "early$t.csv"
done
for i in 0 1 2 3 4 5; do ./bb fixed "$i" >"fixed$i.csv"; done
python3 ../check.py
if test "$#" -ge 1 && test "$1" = all; then
    ./bb controls nms 20 1000000 123456 .01 .03 .05 > controls.csv
    SKIP_VALID=1 ./bb nms 20 2000000 10000 673921 .01 > low.csv
    SKIP_VALID=1 ./bb mean 20 2000000 2000 673921 .01 > mean_low.csv
    ./bb dynamic nms 20 2000000 673921 .01 > dlow.csv
    ./bb dynamic spa 20 500000 473412 .01 .03 .05 > dspa.csv
    ./bb nms 20 100000 2000 20261220 .01 .02 .03 .04 .05 > nms.csv
    ./bb spa 20 50000 1000 20261220 .01 .03 .05 > spa.csv
    for p in .03 .01 .05; do ./bb time 7 100000 573130 "$p" 3000 > "t$p.csv"; done
    MEAN=1 ./bb time 7 100000 573130 .03 3000 > t.mean03.csv
    python3 ../summarize.py
fi
