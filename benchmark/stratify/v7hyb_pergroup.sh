#!/usr/bin/env bash
set -uo pipefail
ds=$1
W=$BENCH_ROOT/final_benchmark/$ds/work_v7hyb_pergroup
L=$BENCH_ROOT/final_benchmark/stratify/extra/pergroup_${ds}.log
. $BENCH_ROOT/final_benchmark/stratify/v7sweep_common.sh
runs="arm_singleseed $(for i in $(seq 2 11); do echo arm_seed$i; done)"
nice -n 19 $PY $ST/pergroup_select.py $LAM $K sel_pg $runs > log_pg.txt 2>&1 || { echo FAILED select > $L; exit 1; }
cp -f sel_pg.tsv arm_none.tsv; cp -f sel_pg.pkl arm_none.pkl
nice -n 19 $PY $V7/bin/lf_align.py arm_none arm_aligned $K > log_align_pg.txt 2>&1 || { echo FAILED align > $L; exit 1; }
cp -f arm_aligned.tsv arm_none.tsv; cp -f arm_aligned.pkl arm_none.pkl
nice -n 19 $PY $V7/bin/lf_finalize.py $W > log_fin_pg.txt 2>&1 || { echo FAILED fin > $L; exit 1; }
nice -n 19 $PY $V7/bin/shared_blocks.py $W $ONEX "$LINKS" > log_sb_pg.txt 2>&1 || { echo FAILED sb > $L; exit 1; }
nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K > metrics_pg.txt 2>&1
{ grep 'distinct' log_pg.txt; grep -E 'assigned|ALL-READ' metrics_pg.txt; } > $L
