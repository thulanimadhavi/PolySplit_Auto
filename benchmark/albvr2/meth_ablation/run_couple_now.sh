#!/usr/bin/env bash
set -uo pipefail
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../../.." && pwd); ST=$F/stratify
PY=${PYTHON:-python3}
S=$F/albvr2/work_v7hyb; W=$F/albvr2/work_v7meth; O=$F/albvr2/meth_ablation
LINKS=$F/albvr2/work_uniform/albvr2.u.bp.p_utg.noseq.gfa
K=4; SEEDS=11; L=$O/COUPLE.log
say () { echo "[$(date '+%F %T')] $*" >> "$L"; }
say "started on lode without waiting for the sweeps"
say "start"
ONEX=$(grep -m1 '^\[4\] 1x read depth' $S/run.log | grep -oE '[0-9.]+$')
mkdir -p $W; cd $W || exit 1
for f in $S/*; do b=$(basename $f); [ -e $b ] || [ -L $b ] || ln -s $(readlink -f $f) $b; done
[ -e utg_meth_sites.tsv ] || ln -s $O/utg_meth_sites.tsv utg_meth_sites.tsv
export LF_WORK=$W PYTHONHASHSEED=0 OMP_NUM_THREADS=8
LAM=$(cat Mloc_lam.txt)

if [ ! -s Mloc_P.npy ]; then
  nice -n 19 $PY $V7/bin/meth_couple.py --out Mloc > log_couple.txt 2>&1 || { say "COUPLE FAILED"; exit 1; }
fi
[ -s Mloc_P.npy ] || { say "no coupling matrix written"; tail -2 log_couple.txt >> "$L"; exit 1; }
NU=$(cat Mloc_nu.txt); say "coupling built, nu=$NU lam=$LAM | $(tail -3 log_couple.txt | tr '\n' ' ')"

if [ ! -s ctl_P.npy ]; then
  nice -n 19 $PY $ST/meth_shuffle_ctl.py --work $W --prefix Mloc --mode r --seed 107 --out ctl > log_ctl.txt 2>&1 || { say "CONTROL FAILED"; exit 1; }
fi
for x in W R; do [ -e ctl_$x.npy ] || ln -s Mloc_$x.npy ctl_$x.npy; done
[ -e ctl_lam.txt ] || ln -s Mloc_lam.txt ctl_lam.txt

arm () {
  local tag=$1 M=$2
  for s in $(seq 1 $SEEDS); do
    [ -s ${tag}_seed$s.tsv ] && continue
    nice -n 19 $PY $V7/bin/lf_anneal4.py --M $M --K $K --lam $LAM --mu 0.0 --nu $NU --restarts 40 --sweeps 60 \
      --frame none --seed $s --out ${tag}_seed$s > log_${tag}_seed$s.txt 2>&1 || { say "$tag seed $s ANNEAL FAILED"; continue; }
    say "$tag seed $s done"
  done
  nice -n 19 $PY $V7/bin/select_seed.py --lam $LAM --M $M --nu $NU --K $K --write ${tag}_selected \
    $(for s in $(seq 1 $SEEDS); do echo -n "${tag}_seed$s "; done) > log_select_$tag.txt 2>&1 || { say "$tag SELECT FAILED"; return 1; }
  nice -n 19 $PY $V7/bin/lf_align.py ${tag}_selected ${tag}_aligned $K > log_align_$tag.txt 2>&1 || { say "$tag ALIGN FAILED"; return 1; }
  local D=$W/fin_$tag; mkdir -p $D
  for f in $W/*; do b=$(basename $f); [ -d $f ] && continue; [ -e $D/$b ] || [ -L $D/$b ] || ln -s $(readlink -f $f) $D/$b; done
  for b in arm_none.tsv arm_none.pkl seg_bin.tsv read_bin.tsv read_bin_shared.tsv read_bin_assembly.tsv shared_blocks.tsv; do rm -f $D/$b; done
  \cp -f ${tag}_aligned.tsv $D/arm_none.tsv; \cp -f ${tag}_aligned.pkl $D/arm_none.pkl
  ( cd $D && export LF_WORK=$D LF_GFA=$LINKS LF_ONEX=$ONEX LF_LOWNB=2 LF_SC_LOW=1 \
    && nice -n 19 $PY $V7/bin/lf_finalize.py $D > log_finalize.txt 2>&1 \
    && nice -n 19 $PY $V7/bin/shared_blocks.py $D $ONEX $LINKS > log_shared.txt 2>&1 ) || { say "$tag FINALIZE FAILED"; return 1; }
  say "$tag finished: $(grep -oE 'selected: \S+' log_select_$tag.txt | tail -1)"
}
arm meth Mloc &
arm ctl ctl &
wait

nice -n 19 $PY $O/compare_arms.py $W $S $K > $O/couple_report.txt 2>&1
cat $O/couple_report.txt >> "$L"
nice -n 19 $PY $V7/bin/meth_probe.py --sites $O/utg_meth_sites.tsv --cs-paf $W/rutg_bb.paf \
  --seg-bin $S/seg_bin.tsv --proxy-labels > $O/gate_v7hyb_labels.txt 2>&1
say "gate on v7hyb labels: $(grep -oE 'observed AUC.*' $O/gate_v7hyb_labels.txt | tail -1)"
say "DONE"
