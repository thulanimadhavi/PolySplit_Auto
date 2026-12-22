#!/usr/bin/env bash
[ "$(hostname)" = nugget ] || exit 1
cd $BENCH_ROOT/final_benchmark/stratify
while kill -0 -- -485544 2>/dev/null || kill -0 -- -491164 2>/dev/null; do sleep 300; done
for d in banana sainfoin hypericum xjd potato; do bash v7hyb_logo.sh $d 4 & done
wait
${PYTHON:-python3} logo_pick.py $PWD > LOGO_RESULT.txt 2>&1
