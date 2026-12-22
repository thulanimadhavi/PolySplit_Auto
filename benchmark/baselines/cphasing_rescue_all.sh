#!/usr/bin/env bash
B=$BENCH_ROOT/final_benchmark/baselines
for ds in sainfoin banana xjd potato hypericum; do
  bash $B/cphasing_rescue.sh $ds < /dev/null
done > $B/CPHASING_RESCUE_ALL.log 2>&1
