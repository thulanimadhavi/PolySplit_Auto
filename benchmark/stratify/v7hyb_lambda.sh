#!/usr/bin/env bash
set -uo pipefail
ds=$1; PAR=${2:-4}
W=$BENCH_ROOT/final_benchmark/$ds/work_v7hyb_lambda
L=$BENCH_ROOT/final_benchmark/stratify/logs_v7hyb_lambda_${ds}.log
. $BENCH_ROOT/final_benchmark/stratify/v7sweep_common.sh
export OMP_NUM_THREADS=2
echo "### lambda arms $ds K=$K lam=$LAM $(date '+%F %T')" >> $L
if [ ! -s W0_W.npy ]; then
  nice -n 19 $PY $ST/zero_w.py $S/Mloc_W.npy $W/W0_W.npy || { echo "zero W FAILED" >> $L; exit 1; }
  ln -sf $S/Mloc_R.npy W0_R.npy
fi
arm () {
  tag=$1; M=$2; lam=$3
  grep -q "^arm=$tag " $L && return 0
  seq 1 11 | xargs -P $PAR -I{} bash -c "[ -s arm_${tag}_s{}.tsv ] || nice -n 19 $PY $V7/bin/lf_anneal4.py --M $M --K $K --lam $lam --mu 0.0 --restarts 40 --sweeps 60 --frame none --seed {} --out arm_${tag}_s{} > log_an_${tag}_s{}.txt 2>&1"
  runs=""; for s in $(seq 1 11); do [ -s arm_${tag}_s$s.tsv ] || { echo "$tag seed $s anneal FAILED" >> $L; return 1; }; runs="$runs arm_${tag}_s$s"; done
  nice -n 19 $PY $V7/bin/select_seed.py --lam $lam --M $M --K $K --write sel_$tag $runs > log_sel_$tag.txt 2>&1 || { echo "$tag select FAILED" >> $L; return 1; }
  cp -f sel_$tag.tsv arm_none.tsv; cp -f sel_$tag.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_align.py arm_none arm_aligned $K > log_align_$tag.txt 2>&1 || { echo "$tag align FAILED" >> $L; return 1; }
  cp -f arm_aligned.tsv arm_none.tsv; cp -f arm_aligned.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_finalize.py $W > log_fin_$tag.txt 2>&1 || { echo "$tag finalize FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_sb_$tag.txt 2>&1 || { echo "$tag shared FAILED" >> $L; return 1; }
  nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K > metrics_$tag.txt 2>&1
  AR=$(grep -oE 'ALL-READ *: *[0-9.]+%' metrics_$tag.txt | grep -oE '[0-9.]+')
  PL=$(grep -iE 'placed|assigned' metrics_$tag.txt | head -1 | tr -s ' ')
  echo "arm=$tag lam=$lam ALL-READ ${AR:-FAILED} | $PL | $(grep -oE 'selected: \S+' log_sel_$tag.txt | tail -1) $(date '+%F %T')" >> $L
}
arm half   Mloc $(awk -v l=$LAM 'BEGIN{printf "%.6f", 0.5*l}')
arm double Mloc $(awk -v l=$LAM 'BEGIN{printf "%.6f", 2*l}')
arm zero   Mloc 0
arm ronly  W0   $LAM
echo "### done $(date '+%F %T')" >> $L
