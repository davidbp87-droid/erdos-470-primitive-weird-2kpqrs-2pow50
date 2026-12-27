#!/bin/sh
set -e
cd "$(dirname "$0")"
gcc -O2 -o code/census470 code/census470.c -lm
nice -n 10 ./code/census470 68719476736 /tmp/terms_2pow36_check.txt
diff data/terms_2pow36.txt /tmp/terms_2pow36_check.txt
echo "census at 2^36 reproduces the 52 known terms: OK"
python3 code/verify_terms.py data/terms_2pow50.txt
python3 code/verify_terms.py --controls
echo "ALL CHECKS PASS"
