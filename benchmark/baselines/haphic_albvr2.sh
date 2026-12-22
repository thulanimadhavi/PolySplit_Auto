#!/usr/bin/env bash
set -uo pipefail
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
B=$H/final_benchmark/baselines
T=${1:-32}
R1=$ALBVR2_DATA/Bv_Hic_D7_D8_r1.fastq.gz
R2=$ALBVR2_DATA/Bv_Hic_D7_D8_r2.fastq.gz
for p in "$R1" "$R2" $H/final_benchmark/albvr2/work_uniform/albvr2.u.bp.p_utg.fa \
         $H/phap_desiree/stack/envs/haphic/bin/bwa $H/tools/HapHiC/haphic; do
  [ -s "$p" ] || { echo "PREFLIGHT FAILED on $(hostname): cannot see $p"; exit 1; }
done
exec 9>$B/.haphic_albvr2.lock || exit 1
flock -n 9 || { echo "haphic_albvr2 is already running somewhere"; exit 1; }
echo "### start on $(hostname), $T threads, $(date '+%F %T')" | tee -a $B/HAPHIC_ALBVR2.log
nice -n 15 bash $B/run_haphic.sh albvr2 32 4 "$R1" "$R2" "$T" < /dev/null >> $B/HAPHIC_ALBVR2.log 2>&1
echo "### rc=$? $(date '+%F %T')" | tee -a $B/HAPHIC_ALBVR2.log
