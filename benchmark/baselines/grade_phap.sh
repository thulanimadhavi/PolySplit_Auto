#!/usr/bin/env bash
set -uo pipefail
ds=$1; K=$2; TRUTH=$3
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
B=$H/final_benchmark/baselines
W=$B/$ds/phap
PY=${PYTHON:-python3}
GR=$(cd "$(dirname "$0")" && pwd)/grade_readgroup.py
CL=$W/02.cluster/05.rescue/group.reassignment.cluster.txt
L=$B/GRADE_$(echo $ds | tr a-z A-Z)_PHAP.log

echo "### $ds grader start $(date '+%F %T')  K=$K" > $L
[ -s "$TRUTH" ] || { echo "MISSING truth $TRUTH" >> $L; exit 1; }
until [ -s "$CL" ]; do sleep 600; done
N=$(wc -l < $CL)
echo "groups expected: $N  $(date '+%F %T')" >> $L

until [ "$(ls $W/03.phase_reads/*.HiFi.txt 2>/dev/null | wc -l)" -ge "$N" ]; do sleep 300; done
echo "read lists: $(ls $W/03.phase_reads/*.HiFi.txt | wc -l)  $(date '+%F %T')" >> $L

python3 -I $B/phap_readpile.py $W/03.phase_reads \
  $B/phap_${ds}_strict.tsv $B/phap_${ds}_first.tsv >> $L 2>&1
for mode in strict first; do
  echo "=== $ds, $mode, K=$K ===" >> $L
  $PY $GR $TRUTH $B/phap_${ds}_$mode.tsv $K > $B/phap_${ds}_$mode.grade 2>&1
  tail -2 $B/phap_${ds}_$mode.grade >> $L
done
echo "### DONE $(date '+%F %T')" >> $L
