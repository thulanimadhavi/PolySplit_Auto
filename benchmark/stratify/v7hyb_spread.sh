#!/usr/bin/env bash
set -uo pipefail
ds=$1
W=$BENCH_ROOT/final_benchmark/$ds/work_v7hyb_spread
L=$BENCH_ROOT/final_benchmark/stratify/logs_v7hyb_spread_${ds}.log
. $BENCH_ROOT/final_benchmark/stratify/v7sweep_common.sh
echo "### full method per solution $ds K=$K $(date '+%F %T')" > $L
for r in arm_singleseed $(for i in $(seq 2 11); do echo arm_seed$i; done); do
  grade $r $r && echo "$r ALL-READ ${AR:-FAILED}" >> $L
done
echo "### done $(date '+%F %T')" >> $L
