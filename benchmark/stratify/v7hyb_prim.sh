#!/usr/bin/env bash
set -uo pipefail
ds=$1; PAR=${2:-4}
W=$BENCH_ROOT/final_benchmark/$ds/work_v7hyb_prim
L=$BENCH_ROOT/final_benchmark/stratify/logs_v7hyb_prim_${ds}.log
. $BENCH_ROOT/final_benchmark/stratify/v7sweep_common.sh
export OMP_NUM_THREADS=2
echo "### primary placements only $ds K=$K $(date '+%F %T')" >> $L
if [ ! -s Mprim_lam.txt ]; then
  mkdir -p build; ln -sf $S/idx.pkl build/idx.pkl; ln -sf $S/C.npz build/C.npz
  nice -n 19 $PY $ST/prim_prep.py $S $W/build > log_primprep.txt 2>&1 || { echo "prep FAILED" >> $L; exit 1; }
  LF_WORK=$W/build nice -n 19 $PY $V7/bin/lf_build_w_loci.py --out Mprim > log_primbuild.txt 2>&1 || { echo "build FAILED" >> $L; exit 1; }
  mv -f build/Mprim_W.npy build/Mprim_R.npy build/Mprim_lam.txt .
fi
lam=$(cat Mprim_lam.txt); tag=prim
echo "$(cat log_primprep.txt) | lam $lam (all placements $LAM)" >> $L
seq 1 11 | xargs -P $PAR -I{} bash -c "[ -s arm_${tag}_s{}.tsv ] || nice -n 19 $PY $V7/bin/lf_anneal4.py --M Mprim --K $K --lam $lam --mu 0.0 --restarts 40 --sweeps 60 --frame none --seed {} --out arm_${tag}_s{} > log_an_${tag}_s{}.txt 2>&1"
runs=""; for s in $(seq 1 11); do [ -s arm_${tag}_s$s.tsv ] || { echo "seed $s anneal FAILED" >> $L; exit 1; }; runs="$runs arm_${tag}_s$s"; done
nice -n 19 $PY $V7/bin/select_seed.py --lam $lam --M Mprim --K $K --write sel_$tag $runs > log_sel_$tag.txt 2>&1 || { echo "select FAILED" >> $L; exit 1; }
cp -f sel_$tag.tsv arm_none.tsv; cp -f sel_$tag.pkl arm_none.pkl
nice -n 19 $PY $V7/bin/lf_align.py arm_none arm_aligned $K > log_align_$tag.txt 2>&1 || { echo "align FAILED" >> $L; exit 1; }
cp -f arm_aligned.tsv arm_none.tsv; cp -f arm_aligned.pkl arm_none.pkl
nice -n 19 $PY $V7/bin/lf_finalize.py $W > log_fin_$tag.txt 2>&1 || { echo "finalize FAILED" >> $L; exit 1; }
nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_sb_$tag.txt 2>&1 || { echo "shared FAILED" >> $L; exit 1; }
nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K > metrics_$tag.txt 2>&1
echo "arm=prim lam=$lam ALL-READ $(grep -oE 'ALL-READ *: *[0-9.]+%' metrics_$tag.txt | grep -oE '[0-9.]+') | $(grep -m1 assigned metrics_$tag.txt | tr -s ' ') | $(grep -oE 'selected: \S+' log_sel_$tag.txt | tail -1) $(date '+%F %T')" >> $L
echo "### done $(date '+%F %T')" >> $L
