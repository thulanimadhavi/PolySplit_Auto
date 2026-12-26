#!/usr/bin/env bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
RUN=$(cd "$1" && pwd); OUT=$2
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)

: "${K:?ploidy}"
: "${NCHR:?number of chromosomes}"
: "${HIFI:?HiFi reads}"
: "${HIC_R1:?Hi-C R1}"
: "${HIC_R2:?Hi-C R2}"
: "${BACKBONE:?primary contigs of the pre-assembly (p_ctg.fa)}"
HAPHIC=${HAPHIC:?path to the HapHiC folder}
HIFIASM=${HIFIASM:-hifiasm}
MINIMAP2=${MINIMAP2:-minimap2}
SEQKIT=${SEQKIT:-seqkit}
SAMTOOLS=${SAMTOOLS:-samtools}
BWA=${BWA:-bwa}
SAMBLASTER=${SAMBLASTER:-samblaster}
TH=${THREADS:-${TH:-16}}
HIC_PAIRS=${HIC_PAIRS:-}   # optional cap on Hi-C pairs; empty = all
PY=${PY:-python3}
MINCTG=${MINCTG:-200000}   # contigs shorter than this are not scaffolded

miss=
for t in "$HIFIASM" "$MINIMAP2" "$SEQKIT" "$SAMTOOLS" "$BWA" "$SAMBLASTER"; do
  command -v "$t" >/dev/null 2>&1 || miss="$miss $t"
done
[ -x "$HAPHIC/haphic" ] || miss="$miss $HAPHIC/haphic"
[ -z "$miss" ] || { echo "missing on PATH:$miss"; echo "set the matching variable, or activate the env that has them"; exit 1; }

CHROMGRP=$RUN/chromgrp.pkl
ASSIGN=$RUN/read_bin_assembly.tsv
[ -s "$CHROMGRP" ] || { echo "no chromgrp.pkl in $RUN"; exit 1; }
[ -s "$ASSIGN" ]  || ASSIGN=$RUN/read_bin_shared.tsv
[ -s "$ASSIGN" ]  || { echo "no read_bin_assembly.tsv / read_bin_shared.tsv in $RUN"; exit 1; }

L=$OUT/SCAFFOLD.log
cd "$OUT"
echo "### assembly and scaffolding start $(date '+%F %T')  K=$K NCHR=$NCHR reads=$(basename "$ASSIGN")" > "$L"

# 10) assemble each bin
for p in $(seq 1 "$K"); do
  [ -s bin$p.fa ] && continue
  if [ ! -s bin$p.fq.gz ]; then
    awk -F'\t' -v p=$p '$2==p {print $1}' "$ASSIGN" > bin$p.ids
    $SEQKIT grep -f bin$p.ids "$HIFI" 2> seqkit_$p.log | gzip -1 > bin$p.fq.gz
    echo "[10] bin $p reads $(wc -l < bin$p.ids) $(date '+%F %T')" >> "$L"
  fi
  mkdir -p hifiasm_$p
  if [ ! -s hifiasm_$p/bin$p.asm.bp.p_ctg.gfa ]; then
    echo "[10] hifiasm bin$p start $(date '+%F %T')" >> "$L"
    $HIFIASM -o hifiasm_$p/bin$p.asm -t $TH bin$p.fq.gz > hifiasm_$p/hifiasm.log 2>&1
    echo "[10] hifiasm bin$p rc=$? $(date '+%F %T')" >> "$L"
  fi
  awk -v p=$p '/^S/{print ">p"p"_"$2"\n"$3}' hifiasm_$p/bin$p.asm.bp.p_ctg.gfa > bin$p.fa
  $SAMTOOLS faidx bin$p.fa
  awk -v p=$p '/^>/{next}{t+=length($0)}END{printf "[10] bin %s assembly %.1f Mb\n", p, t/1e6}' bin$p.fa >> "$L"
done

# 10b) align Hi-C once to all bins, split per bin
if [ ! -s HiC.filtered.bam ]; then
  : > combined.fa
  for p in $(seq 1 "$K"); do cat bin$p.fa >> combined.fa; done
  [ -s combined.fa.bwt ] || $BWA index combined.fa 2> bwa_index.log
  echo "[10b] bwa start $(date '+%F %T')" >> "$L"
  IFS=',' read -r -a _r1 <<< "$HIC_R1"; IFS=',' read -r -a _r2 <<< "$HIC_R2"
  hic(){ if [ -n "$HIC_PAIRS" ]; then zcat -f "$@" | head -n $((HIC_PAIRS*4)); else zcat -f "$@"; fi; }
  $BWA mem -5SP -t $TH combined.fa <(hic "${_r1[@]}") <(hic "${_r2[@]}") 2> bwa_mem.log \
    | $SAMBLASTER 2> samblaster.log \
    | $SAMTOOLS view - -@ 6 -S -h -b -F 3340 -o HiC.bam.tmp
  mv -f HiC.bam.tmp HiC.bam
  $HAPHIC/utils/filter_bam HiC.bam 1 --nm 3 --threads 12 | $SAMTOOLS view - -b -@ 6 -o f.tmp
  mv -f f.tmp HiC.filtered.bam
  echo "[10b] bwa+filter done $(date '+%F %T')" >> "$L"
fi
MISSING=()
for p in $(seq 1 "$K"); do [ -s bin$p.hic.bam ] || MISSING+=($p); done
if [ ${#MISSING[@]} -gt 0 ]; then
  $SAMTOOLS view -h -@ 5 HiC.filtered.bam \
  | awk -v PILES="${MISSING[*]}" -v ST="$SAMTOOLS" '
    BEGIN{ n=split(PILES,arr," ")
      for(i=1;i<=n;i++){ pr="p" arr[i] "_"; CMD[pr]=ST " view -b -@ 2 -o bin" arr[i] ".hic.bam.tmp -" } }
    /^@SQ/{ i=index($2,"_"); if(i==0) next; pr=substr($2,4,i-3); if(pr in CMD) print | CMD[pr]; next }
    /^@/  { for(pr in CMD) print | CMD[pr]; next }
    { i=index($3,"_"); if(i==0) next; pr=substr($3,1,i); if(!(pr in CMD)) next
      if($7=="="){ print | CMD[pr]; next }
      j=index($7,"_"); if(j==0) next
      if(substr($7,1,j)==pr) print | CMD[pr] }
    END{ for(pr in CMD) close(CMD[pr]) }'
  for p in "${MISSING[@]}"; do
    mv -f bin$p.hic.bam.tmp bin$p.hic.bam
    echo "[10b] bin $p Hi-C records $($SAMTOOLS view -c -@ 4 bin$p.hic.bam)" >> "$L"
  done
fi

# 11) scaffold each bin on the chromosome groups
for p in $(seq 1 "$K"); do
  D=$OUT/scaffold_$p; mkdir -p "$D"; cd "$D"
  [ -s build/scaffolds.fa ] && { echo "[11] bin $p already scaffolded" >> "$L"; cd "$OUT"; continue; }

  [ -s $OUT/bin$p.hic.bam ] || { echo "[11] bin $p ABORT no Hi-C bam" >> "$L"; cd "$OUT"; continue; }
  if [ ! -s ref.fa.fai ]; then
    awk -v m=$MINCTG '$2>=m{print $1}' $OUT/bin$p.fa.fai > keep.txt
    $SAMTOOLS faidx $OUT/bin$p.fa -r keep.txt > ref.fa && $SAMTOOLS faidx ref.fa
  fi
  if [ ! -s hic.bam ]; then
    $SAMTOOLS view -h $OUT/bin$p.hic.bam | awk -v K=keep.txt 'BEGIN{FS=OFS="\t"; while((getline l < K)>0) k[l]=1}
      /^@SQ/{n=substr($2,4); if(n in k) print; next} /^@/{print; next} ($3 in k) && ($7=="=" || ($7 in k))' \
      | $SAMTOOLS view -b -o hic.bam.tmp - && mv -f hic.bam.tmp hic.bam
  fi

  if [ ! -s links/HT_links.pkl ]; then
    mkdir -p links && cd links
    $HAPHIC/haphic cluster ../ref.fa ../hic.bam $NCHR --skip_clustering --threads 8 > cluster.log 2>&1
    echo "[11] bin $p cluster rc=$? $(date '+%F %T')" >> "$L"
    cd "$D"
  fi
  [ -s links/HT_links.pkl ] || { echo "[11] bin $p ABORT no HT_links" >> "$L"; cd "$OUT"; continue; }

  if [ ! -s on_backbone.paf ]; then
    $MINIMAP2 -x asm10 -t $TH --secondary=no "$BACKBONE" ref.fa 2> mm.log > on_backbone.paf.tmp
    mv -f on_backbone.paf.tmp on_backbone.paf
  fi
  echo "[11] bin $p group transfer" >> "$L"
  $PY "$HERE/bin/transfer_groups.py" --fai ref.fa.fai --paf on_backbone.paf \
      --chromgrp "$CHROMGRP" --nchr $NCHR --out groups.clusters.txt >> "$L" 2>&1
  n=$(grep -c "^group" groups.clusters.txt 2>/dev/null || echo 0)
  [ "$n" -eq "$NCHR" ] || { echo "[11] bin $p ABORT transfer gave $n groups" >> "$L"; cd "$OUT"; continue; }

  mkdir -p reassign && cd reassign
  $HAPHIC/haphic reassign ../ref.fa ../links/full_links.pkl ../groups.clusters.txt \
      ../links/paired_links.clm --threads 8 > reassign.log 2>&1
  rc=$?; echo "[11] bin $p reassign rc=$rc" >> "$L"; cd "$D"
  [ $rc -eq 0 ] || { cd "$OUT"; continue; }

  mkdir -p sort && cd sort
  $HAPHIC/haphic sort ../ref.fa ../links/HT_links.pkl ../reassign/split_clms \
      ../reassign/final_groups/group*.txt --processes 8 > sort.log 2>&1
  rc=$?; echo "[11] bin $p sort rc=$rc" >> "$L"; cd "$D"
  [ $rc -eq 0 ] || { cd "$OUT"; continue; }

  mkdir -p build && cd build
  $HAPHIC/haphic build ../ref.fa ../ref.fa ../hic.bam ../sort/*.tour > build.log 2>&1
  echo "[11] bin $p build rc=$? $(date '+%F %T')" >> "$L"; cd "$D"

  if [ -s build/scaffolds.agp ]; then
    awk -v p=$p '$5=="W"{t+=$8-$7+1; if($1~/^group/)g[$1]+=$8-$7+1}
      END{n=0;mx=0;mn=1e18; for(k in g){n++;a+=g[k]; if(g[k]>mx)mx=g[k]; if(g[k]<mn)mn=g[k]}
        printf "[11] bin %s RESULT groups=%d anchored=%.1f Mb (%.1f%%) span %.1f-%.1f Mb spread %.2fx\n",
          p, n, a/1e6, 100*a/t, mn/1e6, mx/1e6, mx/mn}' build/scaffolds.agp >> "$L"
    mkdir -p map && cd map
    G=$(seq 1 $NCHR | awk '{printf "%sgroup%d", (NR>1?",":""), $1}')
    $HAPHIC/haphic plot --threads 8 --specified_scaffolds "$G" --normalization KR \
      --bin_size 1000 --output_format png --prefix bin${p}_ \
      ../build/scaffolds.agp ../hic.bam > plot.log 2>&1
    echo "[11] bin $p map rc=$? $(date '+%F %T')" >> "$L"; cd "$D"
  fi
  cd "$OUT"
done
echo "### assembly and scaffolding done $(date '+%F %T')" >> "$L"
grep -E "RESULT|ABORT" "$L"
