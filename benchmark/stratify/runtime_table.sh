#!/bin/bash
set -u
fmt () { awk -v s="$1" 'BEGIN{ if(s<0){print "n/a"; exit} h=int(s/3600); m=int((s%3600)/60); printf "%dh%02dm", h, m }'; }
printf "%-10s %10s %10s %10s %12s %8s %10s\n" dataset "[1]recruit" "[2]bkbone" "[3]HiC" "SEPARATION" "[9]eval" TOTAL
for ds in potato banana sainfoin xjd hypericum; do
  L=$ds/logs/pipeline.log
  g () { grep -m1 "$1" "$L" | grep -oE '[A-Z][a-z]{2} [0-9]{1,2} [A-Z][a-z]{2} [0-9]{4} [0-9:]{8} [AP]M' | head -1; }
  t0=$(date -d "$(g '^### PolySplit-Auto v6 start')" +%s 2>/dev/null)
  t1=$(date -d "$(g '^\[1\] recruiting')" +%s 2>/dev/null)
  t2=$(date -d "$(g '^\[2\] mapping unitigs')" +%s 2>/dev/null)
  t3=$(date -d "$(g '^\[hic\] aligning')" +%s 2>/dev/null)
  t5=$(date -d "$(g '^\[5\] building pieces')" +%s 2>/dev/null)
  t9=$(date -d "$(g '^\[9\] grading')" +%s 2>/dev/null)
  td=$(date -d "$(g '^### PolySplit-Auto v6 done')" +%s 2>/dev/null)
  printf "%-10s %10s %10s %10s %12s %8s %10s\n" "$ds" \
    "$(fmt $((t2-t1)))" "$(fmt $((t3-t2)))" "$(fmt $((t5-t3)))" "$(fmt $((t9-t5)))" \
    "$(fmt $((td-t9)))" "$(fmt $((td-t0)))"
done
