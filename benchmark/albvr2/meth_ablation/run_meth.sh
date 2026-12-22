#!/usr/bin/env bash
set -uo pipefail
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
V7=$(cd "$(dirname "$0")/../../.." && pwd)
SAM=samtools
MM=minimap2
PY=${PYTHON:-python3}
W=$H/final_benchmark/albvr2/work_v7full
O=$H/final_benchmark/albvr2/meth_ablation
BAM=$H/alfalfa_4x/alfalfa_ont_mod.bam
L=$O/RUN.log
cd "$O" || exit 1
echo "### start $(date '+%F %T')  lr:hq, 32 threads" >> "$L"
if [ ! -s utg_meth_sites.tsv ]; then
  nice -n 19 $SAM fastq -T MM,ML "$BAM" 2>/dev/null \
    | nice -n 5 $MM -ax lr:hq -t 32 -K 2g --secondary=no -y -I 12G "$W/rutg.fa" - 2> mm_meth.log \
    | nice -n 19 $PY "$V7/bin/meth_sites.py" > utg_meth_sites.tsv.tmp
  rc=("${PIPESTATUS[@]}")
  echo "### sites pipe rc: ${rc[*]}  $(date '+%F %T')" >> "$L"
  if [ -s utg_meth_sites.tsv.tmp ]; then \mv -f utg_meth_sites.tsv.tmp utg_meth_sites.tsv
  else echo "### SITES FAILED" >> "$L"; tail -3 mm_meth.log >> "$L"; exit 1; fi
fi
echo "### sites rows $(wc -l < utg_meth_sites.tsv)  $(date '+%F %T')" >> "$L"
nice -n 19 $PY "$V7/bin/meth_probe.py" --sites utg_meth_sites.tsv --cs-paf "$W/rutg_bb.paf" \
    --seg-bin "$W/seg_bin.tsv" --proxy-labels > meth_report.txt 2>&1
echo "### gate rc=$?  $(date '+%F %T')" >> "$L"
tail -6 meth_report.txt >> "$L"
echo "### DONE $(date '+%F %T')" >> "$L"
