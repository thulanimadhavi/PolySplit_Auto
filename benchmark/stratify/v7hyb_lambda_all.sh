#!/usr/bin/env bash
[ "$(hostname)" = nugget ] || exit 1
cd $BENCH_ROOT/final_benchmark/stratify
for d in banana sainfoin hypericum xjd potato; do bash v7hyb_lambda.sh $d 4 & done
wait
