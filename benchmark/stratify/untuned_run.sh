#!/usr/bin/env bash
set -uo pipefail
[ "$(hostname)" = nugget ] || exit 1
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
export PY=${PYTHON:-python3}
export MINIMAP2=minimap2 SAMTOOLS=samtools
L=$ST/logs_untuned.log
for ds in hypericum banana sainfoin xjd potato; do
  grep -q "^RESULT $ds " $L 2>/dev/null && continue
  export K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv)
  export LF_NCHROM=$(awk -F'\t' -v D=$ds '$1==D{print $3}' $ST/config.tsv)
  U=$F/$ds/work_uniform; SRC=$F/$ds/work_pipeline
  export WORK=$F/$ds/work_untuned; mkdir -p $WORK; cd $WORK || exit 1
  export UTG_GFA=$U/$ds.u.bp.p_utg.gfa UTG_NOSEQ=$U/$ds.u.bp.p_utg.noseq.gfa BACKBONE=$U/$ds.u.bp.p_ctg.fa
  export READS=$(awk -F'\t' -v D=$ds '$1==D{print $7}' $ST/config.tsv)
  export THREADS=8 OMP_NUM_THREADS=4 LF_SEEDS=11 LF_RESTARTS=40 PYTHONHASHSEED=0
  export LF_SC_LOW=1 LF_LOWNB=2 LF_BREAK=0 LF_GRPFR=2 LF_GRPATTACH=0 LF_ALIGN=1
  for f in rutg.fa read_seg.tsv rutg_bb.paf hic_utg_pairs.tsv; do [ -e $f ] || ln -s $SRC/$f .; done
  [ -s rutg_on_backbone.tsv ] || cp $SRC/rutg_on_backbone.tsv .
  nice -n 19 bash $V7/run.sh > run.log 2>&1 || { echo "$ds run.sh FAILED: $(tail -1 run.log)" >> $L; continue; }
  M=$(nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K 2>/dev/null | grep -E 'ALL-READ|^assigned' | tr -s ' ' | tr '\n' ' ')
  echo "RESULT $ds limit=2 no breaking no attachment | $M $(grep -h 'resolution' log_cg.txt) $(date '+%F %T')" >> $L
done
echo "### untuned DONE $(date '+%F %T')" >> $L
