#!/usr/bin/env bash
set -uo pipefail
ds=$1
W=$BENCH_ROOT/final_benchmark/$ds/work_v7hyb_abl
L=$BENCH_ROOT/final_benchmark/stratify/logs_v7hyb_abl.log
. $BENCH_ROOT/final_benchmark/stratify/v7sweep_common.sh
g(){ nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv $1 $K 2>/dev/null | grep -oE 'ALL-READ *: *[0-9.]+%' | grep -oE '[0-9.]+'; }
fin(){ cp -f $S/$1.tsv arm_none.tsv; cp -f $S/$1.pkl arm_none.pkl; nice -n 19 $PY $V7/bin/lf_finalize.py $W > /dev/null 2>&1; g read_bin.tsv; }
: > spread.tsv
for s in arm_singleseed $(for i in $(seq 2 11); do echo arm_seed$i; done); do printf "%s\t%s\n" $s "$(fin $s)" >> spread.tsv; done
m=$(awk -F'\t' '$2!=""{n++; s+=$2} END{printf "n=%d mean %.2f", n, s/n}' spread.tsv)
sel=$(fin arm_selected); ali=$(fin arm_aligned)
nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_shared.txt 2>&1
echo "RESULT $ds v7hyb_abl eleven $m | selected $sel | aligned $ali | with collapsed $(g read_bin_shared.tsv) $(date '+%F %T')" >> $L
cp -f $S/arm_singleseed.tsv arm_none.tsv; cp -f $S/arm_singleseed.pkl arm_none.pkl
[ -s $F/$ds/work_v7cns/arm_cns.tsv ] || { echo "CNS $ds no consensus labelling" >> $L; exit 1; }
cp -f $F/$ds/work_v7cns/arm_cns.tsv arm_none.tsv
nice -n 19 $PY $V7/bin/lf_finalize.py $W > /dev/null 2>&1
echo "RESULT $ds v7hyb_cns step7 $(g read_bin.tsv) $(date '+%F %T')" >> $L
