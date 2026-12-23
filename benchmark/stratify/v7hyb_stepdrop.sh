#!/usr/bin/env bash
set -uo pipefail
ds=$1; PAR=${2:-3}
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
PY=${PYTHON:-python3}
K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv); NCH=$(awk -F'\t' -v D=$ds '$1==D{print $3}' $ST/config.tsv)
S=$F/$ds/work_v7full; B=$F/$ds/work_v7hyb_stepdrop
L=$ST/logs_v7hyb_stepdrop_${ds}.log
ONEX=$(grep -m1 '^\[4\] 1x read depth' $S/run.log | grep -oE '[0-9.]+$')
LINKS=$F/$ds/work_uniform/$ds.u.bp.p_utg.noseq.gfa
export OMP_NUM_THREADS=2 PYTHONHASHSEED=0 LF_GFA=$LINKS LF_ONEX=$ONEX LF_SC_MINLEN=20000
export LF_NCHROM=$NCH LF_BREAK_MINLEN=10e6 LF_BREAK_SCORE=2.5
mkdir -p $B; echo "### step removal $ds K=$K C=$NCH on $(hostname) $(date '+%F %T')" >> $L
grade () { nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv $1 $K 2>/dev/null | grep -E 'ALL-READ|^assigned' | tr -s ' ' | tr '\n' ' '; }
heavy () {
  arm=$1; BRK=$2; FR=$3; ATT=$4; LOW=$5; W=$B/$arm
  grep -q "^arm=$arm " $L && return 0
  mkdir -p $W; cd $W || return 1
  export LF_WORK=$W LF_GRPFR=$FR LF_GRPATTACH=$ATT LF_LOWNB=2
  if [ "$LOW" = 1 ]; then export LF_SC_LOW=1; else unset LF_SC_LOW; fi
  for f in read_seg.tsv hic_utg_pairs.tsv; do ln -sfn $(readlink -f $S/$f) $f; done
  if [ "$LOW" = 1 ]; then cp -f $S/pieces.tsv pieces.tsv
  else nice -n 19 $PY $V7/bin/lf_pieces.py "$LINKS" pieces.tsv $ONEX unambig > log_pieces.txt 2>&1 || { echo "$arm pieces FAILED" >> $L; return 1; }; fi
  cp -f $S/rutg_on_backbone.orig.tsv rutg_on_backbone.orig.tsv
  cp -f rutg_on_backbone.orig.tsv rutg_on_backbone.tsv; : > breaks.tsv; : > log_break.txt
  if [ "$BRK" = 1 ]; then
    for pass in 1 2 3 4 5; do
      nice -n 19 $PY $V7/bin/lf_chrom_groups.py > log_cg_break.txt 2>&1 || { echo "$arm groups FAILED" >> $L; return 1; }
      nice -n 19 $PY $V7/bin/lf_break.py >> log_break.txt 2>&1 || { echo "$arm break FAILED" >> $L; return 1; }
      tail -1 log_break.txt | grep -q '^cuts 0 ' && break
      mv -f rutg_on_backbone.broken.tsv rutg_on_backbone.tsv
    done
    rm -f rutg_on_backbone.broken.tsv
  fi
  cp pieces.tsv seg_bin.tsv
  nice -n 19 $PY $V7/bin/lf_prep.py > log_prep.txt 2>&1 || { echo "$arm prep FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/lf_contacts.py > log_contacts.txt 2>&1 || { echo "$arm contacts FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/lf_chrom_groups.py > log_cg.txt 2>&1 || { echo "$arm groups FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/lf_build_w_loci.py --out Mloc > log_build.txt 2>&1 || { echo "$arm build FAILED" >> $L; return 1; }
  LAM=$(cat Mloc_lam.txt)
  seq 1 11 | xargs -P $PAR -I{} bash -c "[ -s arm_s{}.tsv ] || nice -n 19 $PY $V7/bin/lf_anneal4.py --M Mloc --K $K --lam $LAM --mu 0.0 --restarts 40 --sweeps 60 --frame none --seed {} --out arm_s{} > log_an_s{}.txt 2>&1"
  runs=""; for s in $(seq 1 11); do [ -s arm_s$s.tsv ] || { echo "$arm seed $s FAILED" >> $L; return 1; }; runs="$runs arm_s$s"; done
  nice -n 19 $PY $V7/bin/select_seed.py --lam $LAM --K $K --write arm_selected $runs > log_select.txt 2>&1 || { echo "$arm select FAILED" >> $L; return 1; }
  cp -f arm_selected.tsv arm_none.tsv; cp -f arm_selected.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_align.py arm_none arm_aligned $K > log_align.txt 2>&1 || { echo "$arm align FAILED" >> $L; return 1; }
  cp -f arm_aligned.tsv arm_none.tsv; cp -f arm_aligned.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_finalize.py $W > log_fin.txt 2>&1 || { echo "$arm finalize FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_shared.txt 2>&1 || { echo "$arm shared FAILED" >> $L; return 1; }
  echo "arm=$arm cuts=$(wc -l < breaks.tsv) lam=$LAM | $(grade read_bin_shared.tsv)| $(date '+%F %T')" >> $L
  rm -f Mloc_W.npy Mloc_R.npy C.npz
}
cheap () {
  arm=$1; SRC=$2; NB=$3; OUT=$4; W=$B/$arm
  grep -q "^arm=$arm " $L && return 0
  mkdir -p $W; cd $W || return 1
  for f in $S/*; do b=$(basename $f); [ -e $b ] || [ -L $b ] || ln -s $f $b; done
  for b in arm_none.tsv arm_none.pkl seg_bin.tsv read_bin.tsv read_bin_shared.tsv read_bin_assembly.tsv shared_blocks.tsv; do [ -L $b ] && rm -f $b; done
  export LF_WORK=$W LF_SC_LOW=1
  if [ "$NB" = 1 ]; then export LF_LOWNB=2; else unset LF_LOWNB; fi
  cp -f $S/$SRC.tsv arm_none.tsv; cp -f $S/$SRC.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_finalize.py $W > log_fin.txt 2>&1 || { echo "$arm finalize FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_shared.txt 2>&1 || { echo "$arm shared FAILED" >> $L; return 1; }
  echo "arm=$arm | $(grade $OUT)| $(date '+%F %T')" >> $L
}
cheap full        arm_aligned  1 read_bin_shared.tsv
cheap noalign     arm_selected 1 read_bin_shared.tsv
cheap novote      arm_aligned  0 read_bin_shared.tsv
cheap nocollapsed arm_aligned  1 read_bin.tsv
heavy nobreak 0 0.5 1 1
heavy coarse  1 2   0 1
heavy nolow   1 0.5 1 0
echo "### done $(date '+%F %T')" >> $L
