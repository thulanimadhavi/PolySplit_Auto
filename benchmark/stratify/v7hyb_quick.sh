#!/usr/bin/env bash
set -uo pipefail
H=$BENCH_ROOT; F=$H/final_benchmark; ST=$F/stratify
PY=${PYTHON:-python3}
O=$ST/metrics_v7hyb; D=$ST/dump_v7hyb; L=$ST/logs_v7hyb_paper.log
mkdir -p $O $D; cd $ST
echo "### quick start $(date '+%F %T')" >> $L
for ds in sainfoin banana xjd potato hypericum; do
  K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' config.tsv)
  S=$F/$ds/work_v7hyb
  nice -n 19 $PY metrics.py $ds/truth_table.tsv $S/read_bin_shared.tsv $K > $O/${ds}_ours.txt 2>&1; nice -n 19 $PY homologs_recovered.py $ds/truth_table.tsv $S/read_bin_shared.tsv $K $(awk -F"\t" -v D=$ds '$1==D{print $3}' config.tsv) 0.10 > $O/${ds}_homologs10.txt 2>&1; nice -n 19 $PY metrics.py $ds/truth_table.tsv $S/read_bin_shared.tsv $K --dump $D/${ds}_ours.tsv > $O/${ds}_ours_dump.txt 2>&1
  nice -n 19 $PY switch_error.py $D/${ds}_ours.tsv reflen/$ds.paf.len > $O/${ds}_switch.txt 2>&1
  nice -n 19 $PY utg_accuracy.py $ds/truth_table.tsv $S/read_seg.tsv $S/seg_bin.tsv \
    $F/$ds/work_uniform/$ds.u.bp.p_utg.fa.fai $K > $O/${ds}_utg.txt 2>&1
  nice -n 19 $PY stratify_join.py $ds/hapid_windows_100000.tsv $D/${ds}_ours.tsv 100000 --ploidy $K --label $ds > $O/${ds}_stratify.txt 2>&1
  nice -n 19 $PY stratify_cross.py $ds/hapid_windows_100000.tsv $D/${ds}_ours.tsv 100000 --ploidy $K --label $ds > $O/${ds}_cross.txt 2>&1
  nice -n 19 $PY per_chrom_table.py $ds/hapid_windows_100000.tsv $D/${ds}_ours.tsv 100000 --label $ds > $O/${ds}_perchrom.txt 2>&1
  echo "QUICK $ds done $(date '+%F %T')" >> $L
done
echo "### QUICK ALL DONE $(date '+%F %T')" >> $L
