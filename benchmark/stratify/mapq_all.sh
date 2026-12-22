#!/usr/bin/env bash
ST=$BENCH_ROOT/final_benchmark/stratify
for d in hypericum banana xjd sainfoin potato; do bash $ST/mapq_run.sh $d; done
