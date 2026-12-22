#!/usr/bin/env bash
set -uo pipefail
ds=$1; W=${2:-100000}
ST=$BENCH_ROOT/final_benchmark/stratify
PY=${PYTHON:-python3}
P=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv)
NCHR=$(awk -F'\t' -v D=$ds '$1==D{print $3}' $ST/config.tsv)
ref=$(awk -F'\t' -v D=$ds '$1==D{print $6}' $ST/config.tsv)
case "$ref" in /*) ;; *) ref=$ST/$ref ;; esac
fai=$ref.fai
tmp=$ST/$ds/hapid/tmp
[ -s "$fai" ] || { echo "$ds: missing $fai"; exit 1; }
[ -s "$ST/dump/${ds}_ours.tsv" ] || { echo "$ds: missing dump"; exit 1; }

have=$(ls $tmp/*.paf 2>/dev/null | wc -l); want=$((P*NCHR))
echo "[$ds] $have/$want alignments present"
[ "$have" -gt 0 ] || { echo "$ds: no alignments yet"; exit 1; }

nice -n 19 $PY $ST/hapid_windows.py "$tmp" "$fai" "$P" "$W" "$ST/$ds/hapid_windows_${W}.tsv" || exit 1
nice -n 19 $PY $ST/stratify_join.py "$ST/$ds/hapid_windows_${W}.tsv" "$ST/dump/${ds}_ours.tsv" "$W" \
  --ploidy "$P" --label "$ds" | tee $ST/$ds/stratify_${W}.txt
