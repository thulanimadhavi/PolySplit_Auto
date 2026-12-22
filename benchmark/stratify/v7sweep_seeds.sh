#!/usr/bin/env bash
set -uo pipefail
ds=$1
W=$BENCH_ROOT/final_benchmark/$ds/work_v7sweep_seeds
L=$BENCH_ROOT/final_benchmark/stratify/logs_v7hyb_sweep_${ds}.log
. $BENCH_ROOT/final_benchmark/stratify/v7sweep_common.sh
echo "### seed sweep $ds K=$K $(date '+%F %T')" > $L
for n in 1 3 5 7 9 11; do
  runs="arm_singleseed"; for s in $(seq 2 $n); do runs="$runs arm_seed$s"; done
  grade n$n $runs && echo "n=$n ALL-READ ${AR:-FAILED}  $PICK" >> $L
done
echo "### done $(date '+%F %T')" >> $L
