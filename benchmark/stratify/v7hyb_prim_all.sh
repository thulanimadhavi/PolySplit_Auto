#!/usr/bin/env bash
[ "$(hostname)" = nugget ] || exit 1
cd $BENCH_ROOT/final_benchmark/stratify
while kill -0 -- -485544 2>/dev/null; do sleep 300; done
for d in banana sainfoin hypericum xjd potato; do bash v7hyb_prim.sh $d 4 & done
wait
