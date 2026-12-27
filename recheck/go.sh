#!/bin/bash
# usage: go.sh PART (0 to 3). Checks every 4th line of main.txt and resumes from part PART's log.
# Stops itself after 105 minutes; start it again until it prints ALL DONE.
set -e
P=$1; g++ -O3 -march=native -fopenmp -funroll-loops run.cpp -o run
./run main.txt part$P.log $P 4 6300
n=$(grep -c ' ok ' part$P.log); t=$(awk "(NR-1)%4==$P" main.txt | wc -l)
echo "$n of $t ok"; grep FAIL part$P.log && echo "HAS FAIL LINES"; [ $n -ge $t ] && echo ALL DONE || true
