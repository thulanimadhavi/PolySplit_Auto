#!/usr/bin/env bash
set -euo pipefail
SRC=$1; OUT=$2; K=$3; NCHR=$4; R1=$5; R2=$6; T=${7:-24}
export PATH=$BENCH_ROOT/phap_desiree/stack/envs/haphic/bin:$PATH
H=$BENCH_ROOT/tools/HapHiC
mkdir -p "$OUT"; cd "$OUT"
for p in $(seq 1 $K); do
  [ -s bin$p.fa ] && continue
  awk -v P="p${p}_" '$1=="S"{print ">"P$2"\n"$3}' "$SRC/hifiasm_$p/bin$p.asm.bp.p_ctg.gfa" > bin$p.fa
done
if [ ! -s combined.fa ]; then
  : > combined.fa
  for p in $(seq 1 $K); do cat bin$p.fa >> combined.fa; done
fi
echo "### combined: $(grep -c '^>' combined.fa) contigs $(date)"
[ -s combined.fa.bwt ] || { echo "### bwa index start $(date)"; bwa index combined.fa 2> bwa_index.log; }
if [ ! -s HiC.bam ]; then
  echo "### bwa mem start $(date)"
  bwa mem -5SP -t $T combined.fa "$R1" "$R2" 2> bwa_mem.log \
    | samblaster 2> samblaster.log \
    | samtools view - -@ 8 -S -h -b -F 3340 -o HiC.bam.tmp
  mv HiC.bam.tmp HiC.bam
  echo "### bwa mem done $(date)"
fi
if [ ! -s HiC.filtered.bam ]; then
  echo "### filter start $(date)"
  $H/utils/filter_bam HiC.bam 1 --nm 3 --threads 14 | samtools view - -b -@ 8 -o HiC.filtered.bam.tmp
  mv HiC.filtered.bam.tmp HiC.filtered.bam
fi
MISSING=()
for p in $(seq 1 $K); do [ -s bin$p.hic.bam ] || MISSING+=($p); done
if [ ${#MISSING[@]} -gt 0 ]; then
  echo "### split (single pass) bins ${MISSING[*]} $(date)"
  samtools view -h -@ 5 HiC.filtered.bam \
  | awk -v PILES="${MISSING[*]}" '
    BEGIN{ n=split(PILES,arr," ")
      for(i=1;i<=n;i++){ pr="p" arr[i] "_"; CMD[pr]="samtools view -b -@ 2 -o bin" arr[i] ".hic.bam.tmp -" } }
    /^@SQ/{ i=index($2,"_"); if(i==0) next; pr=substr($2,4,i-3); if(pr in CMD) print | CMD[pr]; next }
    /^@/  { for(pr in CMD) print | CMD[pr]; next }
    { i=index($3,"_"); if(i==0) next; pr=substr($3,1,i); if(!(pr in CMD)) next
      if($7=="="){ print | CMD[pr]; next }
      j=index($7,"_"); if(j==0) next
      if(substr($7,1,j)==pr) print | CMD[pr] }
    END{ for(pr in CMD) close(CMD[pr]) }'
  for p in "${MISSING[@]}"; do
    mv bin$p.hic.bam.tmp bin$p.hic.bam
    echo "  bin $p usable Hi-C records: $(samtools view -c -@ 4 bin$p.hic.bam)"
  done
fi
for p in $(seq 1 $K); do
  [ -s haphic_$p/04.build/scaffolds.fa ] && { echo "bin $p already scaffolded"; continue; }
  echo "### haphic bin $p start $(date)"
  $H/haphic pipeline bin$p.fa bin$p.hic.bam $NCHR --outdir haphic_$p --threads 8 \
    > haphic_$p.log 2>&1 || echo "  bin $p haphic FAILED, see haphic_$p.log"
done
echo "### SCAFFOLD ALL DONE $(date)"
