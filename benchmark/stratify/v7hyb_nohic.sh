#!/usr/bin/env bash
set -uo pipefail
ds=$1
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
export PY=${PYTHON:-python3}
export MINIMAP2=minimap2 SAMTOOLS=samtools
export K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv)
export LF_NCHROM=$(awk -F'\t' -v D=$ds '$1==D{print $3}' $ST/config.tsv)
U=$F/$ds/work_uniform; SRC=$F/$ds/work_pipeline
export WORK=$F/$ds/work_v7nohic; mkdir -p $WORK; cd $WORK || exit 1
export UTG_GFA=$U/$ds.u.bp.p_utg.gfa UTG_NOSEQ=$U/$ds.u.bp.p_utg.noseq.gfa BACKBONE=$U/$ds.u.bp.p_ctg.fa
export READS=$(awk -F'\t' -v D=$ds '$1==D{print $7}' $ST/config.tsv)
export THREADS=8 OMP_NUM_THREADS=4 LF_SEEDS=11 LF_RESTARTS=40
L=$ST/logs_v7hyb_abl.log
for f in rutg.fa read_seg.tsv rutg_bb.paf; do [ -e $f ] || ln -s $SRC/$f .; done
[ -s rutg_on_backbone.orig.tsv ] || [ -s rutg_on_backbone.tsv ] || cp $SRC/rutg_on_backbone.tsv .
[ -s hic_utg_pairs.tsv ] || nice -n 19 $PY $ST/randomize_hic.py $SRC/hic_utg_pairs.tsv "$UTG_NOSEQ" hic_utg_pairs.tsv 1 > log_randomize.txt 2>&1 || { echo "NOHIC $ds randomize FAILED" >> $L; exit 1; }
nice -n 19 bash $V7/run.sh > run.log 2>&1 || { echo "NOHIC $ds run.sh FAILED: $(tail -1 run.log)" >> $L; exit 1; }
nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K > metrics_shared.txt 2>&1
echo "RESULT $ds v7hyb_nohic full $(grep -oE 'ALL-READ *: *[0-9.]+' metrics_shared.txt | grep -oE '[0-9.]+$') placed $(grep -m1 '^assigned' metrics_shared.txt | grep -oE '\([0-9.]+' | tr -d '(') $(date '+%F %T')" >> $L
