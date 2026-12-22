#!/usr/bin/env bash
set -uo pipefail
ds=$1
[ "$(hostname)" = nugget ] || exit 1
H=$BENCH_ROOT; F=$H/final_benchmark; V7=$(cd "$(dirname "$0")/../.." && pwd); ST=$F/stratify
export PY=${PYTHON:-python3}
export MINIMAP2=minimap2 SAMTOOLS=samtools
export K=$(awk -F'\t' -v D=$ds '$1==D{print $2}' $ST/config.tsv)
export LF_NCHROM=$(awk -F'\t' -v D=$ds '$1==D{print $3}' $ST/config.tsv)
R1=$(awk -F'\t' -v D=$ds '$1==D{print $5}' $F/asm_v7hyb/DATASETS.tsv)
R2=$(awk -F'\t' -v D=$ds '$1==D{print $6}' $F/asm_v7hyb/DATASETS.tsv)
U=$F/$ds/work_uniform; SRC=$F/$ds/work_pipeline
A=$F/$ds/work_mapq; mkdir -p $A
L=$ST/logs_mapq_${ds}.log
for v in K LF_NCHROM R1 R2; do [ -n "${!v}" ] || { echo "$ds: $v empty" >> $L; exit 1; }; done
echo "### mapq $ds start $(date '+%F %T')" >> $L
n=0
for FQ in "$R1" "$R2"; do
  n=$((n+1)); O=$A/hic_end${n}_q.tsv
  [ -s $O ] && continue
  nice -n 19 $MINIMAP2 -ax sr -t 16 --secondary=no -I 12G $SRC/rutg.fa "$FQ" 2>> $A/mm.log \
   | awk '$1!~/^@/ && and($2,0x900)==0 && $5>=1 && $3!="*" {print $1"\t"$3"\t"$5}' > $O.tmp
  st=("${PIPESTATUS[@]}")
  [ "${st[0]}" -eq 0 ] && [ "${st[1]}" -eq 0 ] || { echo "align end $n FAILED" >> $L; rm -f $O.tmp; exit 1; }
  mv -f $O.tmp $O
  echo "end $n aligned $(date '+%F %T')" >> $L
done
for q in 20 1 10 30; do
  P=$A/hic_utg_pairs_q$q.tsv
  [ -s $P ] && continue
  cat $A/hic_end1_q.tsv $A/hic_end2_q.tsv | awk -F'\t' -v Q=$q '$3>=Q{print $1"\t"$2}' \
   | sort -S 12G --parallel=8 -k1,1 \
   | awk -F'\t' '{ if($1==pn){ if($2!=pu){ if($2<pu) print $2"\t"pu; else print pu"\t"$2 } } pn=$1; pu=$2 }' \
   | sort -S 12G --parallel=8 | uniq -c | awk '{print $2"\t"$3"\t"$1}' > $P.tmp && mv -f $P.tmp $P
  echo "q=$q pairs $(wc -l < $P) contacts $(awk -F'\t' '{s+=$3}END{print s}' $P) $(date '+%F %T')" >> $L
done
cmp -s $A/hic_utg_pairs_q20.tsv $SRC/hic_utg_pairs.tsv && echo "q=20 table identical to the run's table" >> $L || echo "q=20 table DIFFERS from the run's table" >> $L
for q in 1 10 30; do
  grep -q "^RESULT $ds q=$q " $L && continue
  export WORK=$F/$ds/work_mapq_q$q; mkdir -p $WORK; cd $WORK || exit 1
  export UTG_GFA=$U/$ds.u.bp.p_utg.gfa UTG_NOSEQ=$U/$ds.u.bp.p_utg.noseq.gfa BACKBONE=$U/$ds.u.bp.p_ctg.fa
  export READS=$(awk -F'\t' -v D=$ds '$1==D{print $7}' $ST/config.tsv)
  export THREADS=8 OMP_NUM_THREADS=4 LF_SEEDS=11 LF_RESTARTS=40 PYTHONHASHSEED=0
  export LF_SC_LOW=1 LF_LOWNB=2 LF_BREAK=1 LF_GRPFR=0.5 LF_GRPATTACH=1 LF_ALIGN=1
  for f in rutg.fa read_seg.tsv rutg_bb.paf; do [ -e $f ] || ln -s $SRC/$f .; done
  [ -e hic_utg_pairs.tsv ] || ln -s $A/hic_utg_pairs_q$q.tsv hic_utg_pairs.tsv
  [ -s rutg_on_backbone.orig.tsv ] || [ -s rutg_on_backbone.tsv ] || cp $SRC/rutg_on_backbone.tsv .
  nice -n 19 bash $V7/run.sh > run.log 2>&1 || { echo "q=$q run.sh FAILED: $(tail -1 run.log)" >> $L; continue; }
  M=$(nice -n 19 $PY $ST/metrics.py $ST/$ds/truth_table.tsv read_bin_shared.tsv $K 2>/dev/null | grep -E 'ALL-READ|^assigned' | tr -s ' ' | tr '\n' ' ')
  echo "RESULT $ds q=$q $M cuts $(wc -l < breaks.tsv) $(date '+%F %T')" >> $L
done
echo "### mapq $ds DONE $(date '+%F %T')" >> $L
