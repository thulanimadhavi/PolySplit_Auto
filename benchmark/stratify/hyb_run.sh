#!/usr/bin/env bash
ds=$1
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
PY=${PYTHON:-python3}
K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv)
S=$F/$ds/work_v7full; W=$F/$ds/work_v7hyb; L=$ST/logs_v7hyb.log
ONEX=$(grep -m1 '^\[4\] 1x read depth' $S/run.log | grep -oE '[0-9.]+$'); LINKS=$F/$ds/work_uniform/$ds.u.bp.p_utg.noseq.gfa
mkdir -p $W; cd $W || exit 1
for f in $S/*; do b=$(basename $f); [ -e $b ] || [ -L $b ] || ln -s $f $b; done
for b in seg_bin.tsv read_bin.tsv read_bin_shared.tsv read_bin_assembly.tsv shared_blocks.tsv; do [ -L $b ] && rm -f $b; done
cp -f $S/seg_bin.tsv seg_bin.tsv
export LF_WORK=$W PYTHONHASHSEED=0
nice -n 10 $PY $ST/hyb_relabel.py $W $LINKS $ONEX > log_hyb.txt 2>&1 || { echo "$ds relabel FAILED" >> $L; exit 1; }
nice -n 10 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_shared.txt 2>&1 || { echo "$ds shared FAILED" >> $L; exit 1; }
mkdir -p $ST/metrics_v7hyb
nice -n 10 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K --dump dump_hyb.tsv > $ST/metrics_v7hyb/${ds}_ours.txt 2>&1
nice -n 10 $PY $ST/switch_error.py dump_hyb.tsv $ST/reflen/$ds.paf.len > $ST/metrics_v7hyb/${ds}_switch.txt 2>&1
echo "HYB $ds $(cat log_hyb.txt) | $(grep -E '^assigned|ALL-READ' $ST/metrics_v7hyb/${ds}_ours.txt | tr -s ' ' | tr '\n' ' ') | $(grep -oE '[0-9.]+ switches/Mb' $ST/metrics_v7hyb/${ds}_switch.txt) $(date '+%T')" >> $L
