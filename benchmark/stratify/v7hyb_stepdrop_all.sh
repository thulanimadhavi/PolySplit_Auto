#!/usr/bin/env bash
ST=$BENCH_ROOT/final_benchmark/stratify
for ds in hypericum banana sainfoin potato xjd; do bash $ST/v7hyb_stepdrop.sh $ds 3 & done
wait
echo "### ALL DONE $(date '+%F %T')" >> $ST/logs_v7hyb_stepdrop_ALL.log
