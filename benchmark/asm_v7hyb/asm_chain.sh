#!/usr/bin/env bash
set -uo pipefail
ds=$1
H=$BENCH_ROOT; F=$H/final_benchmark; A=$(cd "$(dirname "$0")/../assemble_piles" && pwd); V7=$(cd "$(dirname "$0")/../.." && pwd)
HH=$H/tools/HapHiC; MM=$H/phap_desiree/stack/envs/phap/bin/minimap2
export PATH=$H/phap_desiree/stack/envs/haphic/bin:$PATH
read -r _ K NCHR HIFI R1 R2 _ < <(awk -F'\t' -v D=$ds '$1==D' $F/asm_v7hyb/DATASETS.tsv)
RUN=$F/$ds/work_v7hyb; OUT=$F/asm_v7hyb/$ds; S=$OUT/scaffold; L=$F/asm_v7hyb/CHAIN_$ds.log
mkdir -p $OUT
echo "### $ds waiting for the v7hyb run $(date '+%F %T')" >> $L
until grep -q "^RESULT $ds v7hyb" $F/stratify/logs_v7hyb_$ds.log 2>/dev/null; do
  grep -q FAILED $F/stratify/logs_v7hyb_$ds.log 2>/dev/null && { echo "### v7hyb run FAILED, stop" >> $L; exit 1; }
  sleep 300
done
echo "### $ds start K=$K NCHR=$NCHR $(date '+%F %T')" >> $L
nice -n 19 bash $A/split_piles.sh $RUN "$HIFI" $OUT $K >> $L 2>&1 || { echo "### split FAILED" >> $L; exit 1; }
nice -n 19 bash $A/assemble_piles_k.sh $OUT $K ${TH:-12} >> $L 2>&1
for p in $(seq 1 $K); do [ -s $OUT/hifiasm_$p/bin$p.asm.bp.p_ctg.gfa ] || { echo "### hifiasm bin$p missing, stop" >> $L; exit 1; }; done
nice -n 19 bash $A/scaffold_piles_k.sh $OUT $S $K $NCHR "$R1" "$R2" ${BT:-32} >> $L 2>&1 || echo "### de novo scaffolding returned an error, continuing to seeded" >> $L
BB=$(ls $F/$ds/work_uniform/*p_ctg.fa | head -1)
for p in $(seq 1 $K); do
  REF=$S/bin$p.fa; BAM=$S/bin$p.hic.bam; D=$S/seedctl_$p
  [ -s $D/build/scaffolds.agp ] && continue
  [ -s $REF ] && [ -s $BAM ] || { echo "### bin$p no fasta or Hi-C bam" >> $L; continue; }
  mkdir -p $D/cluster $D/reassign $D/sort $D/build
  [ -s $REF.fai ] || samtools faidx $REF
  [ -s $D/on_backbone.paf ] || { nice -n 19 $MM -x asm10 -t 12 --secondary=no $BB $REF 2> $D/mm.log > $D/on_backbone.paf.tmp && mv -f $D/on_backbone.paf.tmp $D/on_backbone.paf; }
  python3 $V7/bin/transfer_groups.py --fai $REF.fai --paf $D/on_backbone.paf --chromgrp $RUN/chromgrp.pkl --nchr $NCHR --out $D/bin$p.clusters.txt >> $L 2>&1
  CL=$D/bin$p.clusters.txt
  if [ ! -s $D/cluster/full_links.pkl ]; then ( cd $D/cluster && nice -n 19 $HH/haphic cluster $REF $BAM $NCHR --skip_clustering --threads 8 > cluster.stdout 2>&1 ); fi
  [ -s $D/cluster/full_links.pkl ] || { echo "### bin$p ABORT no full_links" >> $L; continue; }
  ( cd $D/reassign && nice -n 19 $HH/haphic reassign $REF $D/cluster/full_links.pkl $CL $D/cluster/paired_links.clm --threads 8 > reassign.stdout 2>&1 ) || { echo "### bin$p ABORT reassign" >> $L; continue; }
  ( cd $D/sort && nice -n 19 $HH/haphic sort $REF $D/cluster/HT_links.pkl $D/reassign/split_clms $D/reassign/final_groups/group*.txt --processes 8 > sort.stdout 2>&1 ) || { echo "### bin$p ABORT sort" >> $L; continue; }
  ( cd $D/build && nice -n 19 $HH/haphic build $REF $REF $BAM $D/sort/*.tour > build.stdout 2>&1 )
  agp=$D/build/scaffolds.agp
  [ -s $agp ] && awk -v TOT=$(awk '{t+=$2}END{print t}' $REF.fai) -v ds=$ds -v p=$p '$5=="W"{if($1 ~ /^group/) g[$1]+=($8-$7+1)}
    END{n=0;s=0;mx=0;mn=1e18; for(k in g){n++;s+=g[k]; if(g[k]>mx)mx=g[k]; if(g[k]<mn)mn=g[k]}
      printf "[RESULT] %s bin%s seeded groups=%d anchored=%.1fMb (%.1f%%) spread=%.2fx\n", ds,p,n,s/1e6,100*s/TOT,mx/mn}' $agp >> $L
done
echo "### $ds CHAIN DONE $(date '+%F %T')" >> $L
