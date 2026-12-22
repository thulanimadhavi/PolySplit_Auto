#!/bin/bash
set -u
PY=${PYTHON:-python3}
F=$BENCH_ROOT/final_benchmark
cd $BENCH_ROOT/final_benchmark/stratify
while IFS=$'\t' read -r ds P nchr paf assign ref hifi nte are; do
  [ "$ds" = ds ] && continue
  echo "=== $ds $(date '+%T') ==="
  nice -n 15 $PY utg_accuracy.py $ds/truth_table.tsv \
    $F/$ds/work_pipeline/read_seg.tsv $F/$ds/work_pipeline/seg_bin.tsv \
    $F/$ds/work_uniform/$ds.u.bp.p_utg.fa.fai "$P" > metrics/${ds}_utg.txt 2>&1
  grep -E 'graded unitig length|labelled by step' metrics/${ds}_utg.txt
done < config.tsv
echo "ALL DONE"
