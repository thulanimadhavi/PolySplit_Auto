#!/usr/bin/env bash
set -uo pipefail
ds=$1
W=$BENCH_ROOT/final_benchmark/$ds/work_v7sweep_anneal
L=$BENCH_ROOT/final_benchmark/stratify/logs_v7hyb_anneal_${ds}.log
. $BENCH_ROOT/final_benchmark/stratify/v7sweep_common.sh
echo "### annealer sweep $ds K=$K $(date '+%F %T')" >> $L
cp -n $S/arm_singleseed.tsv arm_r40_s1.tsv; cp -n $S/arm_singleseed.pkl arm_r40_s1.pkl
for s in $(seq 2 11); do cp -n $S/arm_seed$s.tsv arm_r40_s$s.tsv; cp -n $S/arm_seed$s.pkl arm_r40_s$s.pkl; done
one () {
  R=$1; SW=$2; tag=$3; runs=""
  grep -q "^restarts=$R sweeps=$SW " $L && return 0
  for s in $(seq 1 11); do
    o=arm_${tag}_s$s
    if [ ! -s "$o.tsv" ]; then
      nice -n 19 $PY $V7/bin/lf_anneal4.py --M Mloc --K $K --lam $LAM --mu 0.0 --restarts $R --sweeps $SW --frame none --seed $s --out $o > log_an_${tag}_s$s.txt 2>&1 \
        || { echo "$tag seed $s anneal FAILED" >> $L; return 1; }
    fi
    runs="$runs $o"
  done
  grade $tag $runs && echo "restarts=$R sweeps=$SW ALL-READ ${AR:-FAILED}  $PICK  $(date '+%F %T')" >> $L
}
for R in 40 5 10 20 80; do one $R 60 r$R; done
for SW in 15 30 120;    do one 40 $SW s$SW; done
echo "### done $(date '+%F %T')" >> $L
