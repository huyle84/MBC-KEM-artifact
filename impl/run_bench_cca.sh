#!/bin/sh
# Benchmark of the CCA variant (mbckem_cca.c) on the CCA parameter sets (decapsulation failure
# bound 2^-192), next to the CPA prototype (mbckem_ct.c) on the same sets, 50 runs each,
# alternating the two builds set by set.  Same flags as run_bench.sh.
# usage: ./run_bench_cca.sh [log file, default bench_cca.log]
set -e
cd "$(dirname "$0")"
LOG=${1:-bench_cca.log}
CFLAGS="-O3 -march=x86-64-v3 -fopenmp -Wall"
gcc $CFLAGS -o mbckem_ct mbckem_ct.c -lcrypto -lm
gcc $CFLAGS -Wno-unused-function -o mbckem_cca mbckem_cca.c -lcrypto -lm
n=$(nproc); th=$(( n < 4 ? n : 4 ))
{
  echo "# $(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //'), $n cores, $(free -g | awk '/Mem:/ {print $2}') GiB; $(gcc --version | head -1); $(openssl version)"
  echo "# CFLAGS=$CFLAGS; Setup threads: $th"
  while read name d mp p k q sg r t; do
    echo "## CPA (mbckem_ct)"; ./mbckem_ct  $name $d $mp $p $k $q $sg $r $t $th 50
    echo "## CCA (mbckem_cca)"; ./mbckem_cca $name $d $mp $p $k $q $sg $r $t $th 50
  done < sets_cca.txt
} > "$LOG" 2>&1
cat "$LOG"
