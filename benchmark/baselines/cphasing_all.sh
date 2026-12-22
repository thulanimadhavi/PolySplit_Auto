#!/usr/bin/env bash
set -uo pipefail
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
B=$H/final_benchmark/baselines
export T=${1:-32}
for p in $H/tools/cphasing_src/bin/cphasing $H/tools/pixi/bin/pixi python3 \
         $POTATO_HIC/P26805_101_S268_L003_R1_001.fastq.gz.1; do
  [ -e "$p" ] || { echo "PREFLIGHT FAILED on $(hostname): cannot see $p"; exit 1; }
done
exec 9>$B/.cphasing_all.lock || exit 1
flock -n 9 || { echo "cphasing_all is already running somewhere"; exit 1; }
Q=$B/CPHASING_ALL.log
echo "### start on $(hostname), $T threads, $(date '+%F %T')" | tee -a $Q
TABLE="
hypericum $H/hypericum_4x/work/hic_R1.fq.gz $H/hypericum_4x/work/hic_R2.fq.gz
sainfoin $H/sainfoin_4x/work/hic_R1.fq.gz $H/sainfoin_4x/work/hic_R2.fq.gz
banana $H/banana_3x/raw/hic/SRR24235286_1.fastq.gz $H/banana_3x/raw/hic/SRR24235286_2.fastq.gz
xjd $H/msativa_4x_gt/xjd_hic/SRR9026578_1.fastq.gz $H/msativa_4x_gt/xjd_hic/SRR9026578_2.fastq.gz
potato $POTATO_HIC/P26805_101_S268_L003_R1_001.fastq.gz.1 $POTATO_HIC/P26805_101_S268_L003_R2_001.fastq.gz.1
"
while read -r ds r1 r2; do
  [ -z "${ds:-}" ] && continue
  if grep -q "ALL-READ" $B/$ds/cphasing/eval_cphasing.txt 2>/dev/null; then
    echo "[$ds] already graded, skip" | tee -a $Q; continue
  fi
  echo "### $ds start $(date '+%F %T')" | tee -a $Q
  bash $B/cphasing_run.sh "$ds" "$r1" "$r2" < /dev/null >> $Q 2>&1
  echo "### $ds rc=$? $(date '+%F %T')  $(tail -1 $B/$ds/cphasing/eval_cphasing.txt 2>/dev/null)" | tee -a $Q
done <<< "$TABLE"
echo "### ALL DONE $(date '+%F %T')" | tee -a $Q
