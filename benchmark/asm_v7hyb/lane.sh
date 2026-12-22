#!/usr/bin/env bash
D=$BENCH_ROOT/final_benchmark/asm_v7hyb
lane=$1; shift
for ds in "$@"; do TH=8 BT=24 bash $D/asm_chain.sh $ds; done
echo "### LANE $lane DONE $(date '+%F %T')" >> $D/QUEUE.log
