#!/bin/bash
set -u
F=$BENCH_ROOT/final_benchmark
ST=$F/stratify
PY=python3
cd $F
echo "### homologs recovered, read level, min_frac=${FRAC:-0.05}  $(date '+%F %T')"
printf "%-10s %-8s %7s %7s %9s %6s %10s %9s\n" dataset method groups voters distinct slots bijection dup_slots
for row in "sainfoin 4 7" "banana 3 11" "xjd 4 8" "potato 4 12" "hypericum 4 8"; do
  set -- $row; ds=$1; K=$2; C=$3
  p=$ds; [ "$ds" = potato ] && p=potato24
  for m in "ours:$ds/work_pipeline/read_bin_shared.tsv" \
           "haphic:baselines/$ds/haphic/assign.tsv" \
           "gphase:$(ls baselines/$ds/gphase/grade/assign_strict.tsv baselines/$ds/gphase/grade/assign.tsv 2>/dev/null | head -1)" \
           "phap:baselines/phap_${p}_first.tsv" \
           "allhic:$(ls baselines/$ds/allhic/assign.tsv baselines/$ds/allhic/run/assign.tsv 2>/dev/null | head -1)"; do
    n=${m%%:*}; f=${m#*:}
    [ -s "$f" ] || { printf "%-10s %-8s %7s\n" $ds $n MISSING; continue; }
    out=$(nice -n 19 $PY -I $ST/homologs_recovered.py $ST/$ds/truth_table.tsv "$f" $K $C ${FRAC:-0.05})
    g=$(echo "$out" | awk '$1=="groups"{print $2}')
    v=$(echo "$out" | awk '$1=="voters"{print $2}')
    d=$(echo "$out" | awk '$1=="distinct"{print $2}')
    s=$(echo "$out" | awk '$1=="slots"{print $2}')
    b=$(echo "$out" | awk '$1=="bijection"{print $2}')
    u=$(echo "$out" | awk '$1=="dup_slots"{print $2}')
    printf "%-10s %-8s %7s %7s %9s %6s %10s %9s\n" $ds $n "$g" "$v" "$d" "$s" "$b" "$u"
  done
done
echo "### done $(date '+%F %T')"
