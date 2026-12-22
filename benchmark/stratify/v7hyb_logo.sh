#!/usr/bin/env bash
set -uo pipefail
ds=$1; PAR=${2:-4}
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
PY=${PYTHON:-python3}
K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv); NCH=$(awk -F'\t' -v D=$ds '$1==D{print $3}' $ST/config.tsv)
S=$F/$ds/work_v7full; B=$F/$ds/work_v7hyb_logo
L=$ST/logs_v7hyb_logo_${ds}.log
ONEX=$(grep -m1 '^\[4\] 1x read depth' $S/run.log | grep -oE '[0-9.]+$')
LINKS=$F/$ds/work_uniform/$ds.u.bp.p_utg.noseq.gfa
export OMP_NUM_THREADS=2 PYTHONHASHSEED=0 LF_LOWNB=2 LF_GFA=$LINKS LF_ONEX=$ONEX LF_SC_LOW=1 LF_SC_MINLEN=20000
export LF_NCHROM=$NCH LF_GRPATTACH=1 LF_BREAK_MINLEN=10e6
mkdir -p $B; echo "### leave-one-out grid $ds K=$K C=$NCH $(date '+%F %T')" >> $L
one () {
  FR=$1; SC=$2; cfg=fr${FR}_sc${SC}; W=$B/$cfg
  grep -q "^cfg=$cfg " $L && return 0
  mkdir -p $W; cd $W || return 1
  export LF_WORK=$W LF_GRPFR=$FR LF_BREAK_SCORE=$SC
  for f in read_seg.tsv hic_utg_pairs.tsv; do ln -sfn $(readlink -f $S/$f) $f; done
  cp -f $S/pieces.tsv pieces.tsv; cp -f $S/rutg_on_backbone.orig.tsv rutg_on_backbone.orig.tsv
  cp -f rutg_on_backbone.orig.tsv rutg_on_backbone.tsv; : > breaks.tsv; : > log_break.txt
  for pass in 1 2 3 4 5; do
    nice -n 19 $PY $V7/bin/lf_chrom_groups.py > log_cg_break.txt 2>&1 || { echo "$cfg groups FAILED" >> $L; return 1; }
    nice -n 19 $PY $V7/bin/lf_break.py >> log_break.txt 2>&1 || { echo "$cfg break FAILED" >> $L; return 1; }
    tail -1 log_break.txt | grep -q '^cuts 0 ' && break
    mv -f rutg_on_backbone.broken.tsv rutg_on_backbone.tsv
  done
  rm -f rutg_on_backbone.broken.tsv
  cp pieces.tsv seg_bin.tsv
  nice -n 19 $PY $V7/bin/lf_prep.py > log_prep.txt 2>&1 || { echo "$cfg prep FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/lf_contacts.py > log_contacts.txt 2>&1 || { echo "$cfg contacts FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/lf_chrom_groups.py > log_cg.txt 2>&1 || { echo "$cfg groups FAILED" >> $L; return 1; }
  sig=$(nice -n 19 $PY $ST/logo_sig.py $W) || { echo "$cfg sig FAILED" >> $L; return 1; }
  cuts=$(wc -l < breaks.tsv)
  prev=$(grep -m1 " sig=$sig " $L || true)
  if [ -n "$prev" ]; then
    echo "cfg=$cfg cuts=$cuts sig=$sig same-as=$(echo "$prev" | grep -oE '^cfg=\S+' | cut -d= -f2) $(echo "$prev" | grep -oE 'ALL-READ [0-9.]+') $(date '+%F %T')" >> $L; return 0
  fi
  nice -n 19 $PY $V7/bin/lf_build_w_loci.py --out Mloc > log_build.txt 2>&1 || { echo "$cfg build FAILED" >> $L; return 1; }
  LAM=$(cat Mloc_lam.txt)
  seq 1 11 | xargs -P $PAR -I{} bash -c "[ -s arm_s{}.tsv ] || nice -n 19 $PY $V7/bin/lf_anneal4.py --M Mloc --K $K --lam $LAM --mu 0.0 --restarts 40 --sweeps 60 --frame none --seed {} --out arm_s{} > log_an_s{}.txt 2>&1"
  runs=""; for s in $(seq 1 11); do [ -s arm_s$s.tsv ] || { echo "$cfg seed $s FAILED" >> $L; return 1; }; runs="$runs arm_s$s"; done
  nice -n 19 $PY $V7/bin/select_seed.py --lam $LAM --K $K --write arm_selected $runs > log_select.txt 2>&1 || { echo "$cfg select FAILED" >> $L; return 1; }
  cp -f arm_selected.tsv arm_none.tsv; cp -f arm_selected.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_align.py arm_none arm_aligned $K > log_align.txt 2>&1 || { echo "$cfg align FAILED" >> $L; return 1; }
  cp -f arm_aligned.tsv arm_none.tsv; cp -f arm_aligned.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_finalize.py $W > log_fin.txt 2>&1 || { echo "$cfg finalize FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_shared.txt 2>&1 || { echo "$cfg shared FAILED" >> $L; return 1; }
  nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K > metrics.txt 2>&1
  AR=$(grep -oE 'ALL-READ *: *[0-9.]+' metrics.txt | grep -oE '[0-9.]+$')
  echo "cfg=$cfg cuts=$cuts sig=$sig lam=$LAM ALL-READ ${AR:-FAILED} $(date '+%F %T')" >> $L
  rm -f Mloc_W.npy Mloc_R.npy C.npz
}
one 0.5 2.5
for FR in 0.25 0.5 1 2; do for SC in 1.5 2.5 4; do one $FR $SC; done; done
echo "### done $(date '+%F %T')" >> $L
