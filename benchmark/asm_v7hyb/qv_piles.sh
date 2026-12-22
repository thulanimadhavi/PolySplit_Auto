#!/usr/bin/env bash
set -uo pipefail
ds=$1; K=$2
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
D=$H/final_benchmark/asm_v7hyb
Q=$H/polysplit_auto/v6/dev/asmqc
ENV=$H/tools/asmqc_env
case $ds in
  xjd) MER=$Q/xjd/reads.meryl;;
  *) MER=$Q/qv_$ds/reads.meryl;;
esac
L=$D/QV.log
[ -s $MER/merylIndex ] || { echo "[$ds] no meryl db at $MER" >> $L; exit 1; }
for p in $(seq 1 $K); do
  fa=$D/$ds/scaffold/bin$p.fa
  O=$D/$ds/qv/bin$p; mkdir -p $O
  [ -s $O/bin$p.qv ] && continue
  [ -s $fa ] || { echo "[$ds p$p] no fasta" >> $L; continue; }
  ( cd $O && OMP_NUM_THREADS=8 PATH="$ENV/bin:$PATH" MERQURY="$ENV/share/merqury" nice -n 19 bash $ENV/bin/merqury.sh $MER $fa bin$p > merqury.log 2>&1 )
  if [ -s $O/bin$p.qv ]; then echo "[$ds p$p] QV $(awk '{print $4}' $O/bin$p.qv) completeness $(awk '{print $5}' $O/bin$p.completeness.stats 2>/dev/null)" >> $L
  else echo "[$ds p$p] NO QV" >> $L; fi
done
echo "### $ds QV DONE $(date '+%F %T')" >> $L
