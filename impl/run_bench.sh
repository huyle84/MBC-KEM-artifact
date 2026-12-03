#!/bin/sh
# Build and benchmark the original prototype (mbckem.c) and the constant-time prototype
# (mbckem_ct.c) on the three parameter sets, 50 runs each, alternating the two builds set by set.
# Both builds use the flags under which ct_check.sh verifies mbckem_ct.c.
# Setup uses min(4, number of cores) threads; the other operations run on one core.
# usage: ./run_bench.sh [log file, default bench_final.log]
set -e
cd "$(dirname "$0")"
LOG=${1:-bench_final.log}
CFLAGS="-O3 -march=x86-64-v3 -fopenmp -Wall"
gcc $CFLAGS -o mbckem mbckem.c -lcrypto -lm
gcc $CFLAGS -o mbckem_ct mbckem_ct.c -lcrypto -lm
n=$(nproc); th=$(( n < 4 ? n : 4 ))
{
  echo "# $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //'), $n cores, $(free -g | awk '/Mem:/ {print $2}') GiB; $(gcc --version | head -1); $(openssl version)"
  echo "# CFLAGS=$CFLAGS; Setup threads: $th"
  while read name d mp p k q sg r t; do
    echo "## original"; ./mbckem    $name $d $mp $p $k $q $sg $r $t $th 50
    echo "## constant time"; ./mbckem_ct $name $d $mp $p $k $q $sg $r $t $th 50
  done < sets.txt
} > "$LOG" 2>&1
cat "$LOG"
