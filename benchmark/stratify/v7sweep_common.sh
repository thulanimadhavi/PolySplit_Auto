H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
PY=${PYTHON:-python3}
K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv)
S=$F/$ds/work_v7full
ONEX=$(grep -m1 '^\[4\] 1x read depth' $S/run.log | grep -oE '[0-9.]+$')
LINKS=$F/$ds/work_uniform/$ds.u.bp.p_utg.noseq.gfa
LAM=$(cat $S/Mloc_lam.txt)
mkdir -p $W; cd $W || exit 1
for f in $S/*; do b=$(basename $f); [ -e $b ] || [ -L $b ] || ln -s $f $b; done
for b in arm_none.tsv arm_none.pkl arm_aligned.tsv arm_aligned.pkl seg_bin.tsv read_bin.tsv read_bin_shared.tsv read_bin_assembly.tsv shared_blocks.tsv; do
  [ -L $b ] && rm -f $b
done
[ -e seg_bin.tsv ] || cp $S/seg_bin.tsv seg_bin.tsv
export LF_WORK=$W OMP_NUM_THREADS=4 PYTHONHASHSEED=0 LF_LOWNB=2 LF_GFA=$LINKS LF_ONEX=$ONEX
grade () {
  tag=$1; shift
  nice -n 19 $PY $V7/bin/select_seed.py --lam $LAM --K $K --write sel_$tag "$@" > log_sel_$tag.txt 2>&1 || { echo "$tag select FAILED" >> $L; return 1; }
  cp -f sel_$tag.tsv arm_none.tsv; cp -f sel_$tag.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_align.py arm_none arm_aligned $K > log_align_$tag.txt 2>&1 || { echo "$tag align FAILED" >> $L; return 1; }
  cp -f arm_aligned.tsv arm_none.tsv; cp -f arm_aligned.pkl arm_none.pkl
  nice -n 19 $PY $V7/bin/lf_finalize.py $W > log_fin_$tag.txt 2>&1 || { echo "$tag finalize FAILED" >> $L; return 1; }
  nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_sb_$tag.txt 2>&1 || { echo "$tag shared FAILED" >> $L; return 1; }
  AR=$(nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K 2>/dev/null | grep -oE 'ALL-READ *: *[0-9.]+%' | grep -oE '[0-9.]+')
  PICK=$(grep -oE 'selected: \S+' log_sel_$tag.txt | tail -1)
}
