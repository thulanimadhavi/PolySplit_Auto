#!/usr/bin/env bash
set -uo pipefail
PAR=${1:-4}
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
PY=${PYTHON:-python3}
K=4; S=$F/albvr2/work_v7full; W=$F/albvr2/work_v7hyb_lam0; L=$ST/logs_albvr2_lam0.log
mkdir -p $W; cd $W || exit 1
for f in idx.pkl prep1.pkl chromgrp.pkl C.npz Mloc_W.npy Mloc_R.npy Mloc_lam.txt; do [ -e $f ] || ln -s $S/$f $f; done
export LF_WORK=$W OMP_NUM_THREADS=2 PYTHONHASHSEED=0
echo "### albvr2 lam=0 on $(hostname) $(date '+%F %T')" >> $L
seq 1 11 | xargs -P $PAR -I{} bash -c "[ -s zero_s{}.tsv ] || nice -n 19 $PY $V7/bin/lf_anneal4.py --M Mloc --K $K --lam 0 --mu 0.0 --restarts 40 --sweeps 60 --frame none --seed {} --out zero_s{} > log_an_zero_s{}.txt 2>&1"
for s in $(seq 1 11); do [ -s zero_s$s.tsv ] || { echo "seed $s FAILED" >> $L; exit 1; }; done
full(){ [ $1 = 1 ] && echo $S/arm_singleseed.tsv || echo $S/arm_seed$1.tsv; }
P1=""; for s in $(seq 1 11); do P1="$P1 $(full $s),$W/zero_s$s.tsv"; done
P2=""; for a in $(seq 1 11); do for b in $(seq $((a+1)) 11); do P2="$P2 $(full $a),$(full $b)"; done; done
P3=""; for a in $(seq 1 11); do for b in $(seq $((a+1)) 11); do P3="$P3 $W/zero_s$a.tsv,$W/zero_s$b.tsv"; done; done
nice -n 19 $PY $ST/albvr2_agree.py $S $K $P1 > agree_full_vs_zero.tsv 2> err_agree.txt || { echo "agree FAILED" >> $L; exit 1; }
nice -n 19 $PY $ST/albvr2_agree.py $S $K $P2 > agree_full_vs_full.tsv 2>> err_agree.txt
nice -n 19 $PY $ST/albvr2_agree.py $S $K $P3 > agree_zero_vs_zero.tsv 2>> err_agree.txt
m(){ awk -F'\t' '{s+=$3; n++; if(min==""||$3<min)min=$3; if($3>max)max=$3} END{printf "n=%d mean %.2f (%.2f to %.2f)", n, s/n, min, max}' $1; }
echo "RESULT full vs lam0 same seed: $(m agree_full_vs_zero.tsv) | full vs full: $(m agree_full_vs_full.tsv) | lam0 vs lam0: $(m agree_zero_vs_zero.tsv) $(date '+%F %T')" >> $L
echo "### done $(date '+%F %T')" >> $L
