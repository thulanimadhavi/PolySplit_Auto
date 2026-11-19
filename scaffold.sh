#!/usr/bin/env bash
# PolySplit-Auto stage 2: assemble each read pile, then scaffold it on the
# chromosome groups the pipeline already found (chromgrp.pkl from step 5).
# usage: scaffold.sh RUN_DIR OUT_DIR
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
RUN=$(cd "$1" && pwd); OUT=$2
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)

: "${K:?number of piles}"
: "${NCHR:?number of chromosomes}"
: "${HIFI:?HiFi reads}"
: "${HIC_R1:?Hi-C R1}"
: "${HIC_R2:?Hi-C R2}"
: "${BACKBONE:?collapsed assembly (p_ctg) the chromosome groups are defined on}"
HAPHIC=${HAPHIC:-/binfo-nas4/projects/hapAsm/tools/HapHiC}
HIFIASM=${HIFIASM:-/binfo-nas4/projects/hapAsm/tools/hifiasm-0.19.8/hifiasm}
MINIMAP2=${MINIMAP2:-minimap2}
SEQKIT=${SEQKIT:-seqkit}
SAMTOOLS=${SAMTOOLS:-samtools}
BWA=${BWA:-bwa}
SAMBLASTER=${SAMBLASTER:-samblaster}
TH=${TH:-16}
HIC_PAIRS=${HIC_PAIRS:-200000000}
PY=${PY:-python3}

miss=
for t in "$HIFIASM" "$MINIMAP2" "$SEQKIT" "$SAMTOOLS" "$BWA" "$SAMBLASTER"; do
  command -v "$t" >/dev/null 2>&1 || miss="$miss $t"
done
[ -x "$HAPHIC/haphic" ] || miss="$miss $HAPHIC/haphic"
[ -z "$miss" ] || { echo "missing on PATH:$miss"; echo "set the matching variable, or activate the env that has them"; exit 1; }

CHROMGRP=$RUN/chromgrp.pkl
ASSIGN=$RUN/read_pile_assembly.tsv
[ -s "$CHROMGRP" ] || { echo "no chromgrp.pkl in $RUN"; exit 1; }
[ -s "$ASSIGN" ]  || ASSIGN=$RUN/read_pile_shared.tsv
[ -s "$ASSIGN" ]  || { echo "no read_pile_assembly.tsv / read_pile_shared.tsv in $RUN"; exit 1; }

L=$OUT/SCAFFOLD.log
cd "$OUT"
echo "### stage 2 start $(date '+%F %T')  K=$K NCHR=$NCHR reads=$(basename "$ASSIGN")" > "$L"

# 10) assemble each pile ------------------------------------------------------------------
for p in $(seq 1 "$K"); do
  [ -s pile$p.fa ] && continue
  if [ ! -s pile$p.fq.gz ]; then
    awk -F'\t' -v p=$p '$2==p {print $1}' "$ASSIGN" > pile$p.ids
    $SEQKIT grep -f pile$p.ids "$HIFI" 2> seqkit_$p.log | gzip -1 > pile$p.fq.gz
    echo "[10] pile$p reads $(wc -l < pile$p.ids) $(date '+%F %T')" >> "$L"
  fi
  mkdir -p hifiasm_$p
  if [ ! -s hifiasm_$p/pile$p.asm.bp.p_ctg.gfa ]; then
    echo "[10] hifiasm pile$p start $(date '+%F %T')" >> "$L"
    $HIFIASM -o hifiasm_$p/pile$p.asm -t $TH pile$p.fq.gz > hifiasm_$p/hifiasm.log 2>&1
    echo "[10] hifiasm pile$p rc=$? $(date '+%F %T')" >> "$L"
  fi
  awk -v p=$p '/^S/{print ">p"p"_"$2"\n"$3}' hifiasm_$p/pile$p.asm.bp.p_ctg.gfa > pile$p.fa
  $SAMTOOLS faidx pile$p.fa
  awk -v p=$p '/^>/{next}{t+=length($0)}END{printf "[10] pile%s assembly %.1f Mb\n", p, t/1e6}' pile$p.fa >> "$L"
done

# 11) scaffold each pile on the pipeline's chromosome groups -------------------------------
for p in $(seq 1 "$K"); do
  D=$OUT/scaffold_$p; mkdir -p "$D"; cd "$D"
  [ -s build/scaffolds.fa ] && { echo "[11] pile$p already scaffolded" >> "$L"; cd "$OUT"; continue; }

  # all Hi-C against this one haplotype: the other haplotypes' reads land on homologous
  # positions, so they still inform ORDER even though they carry no haplotype identity
  if [ ! -s HiC.filtered.bam ]; then
    [ -s ref.fa ] || { cp $OUT/pile$p.fa ref.fa; $SAMTOOLS faidx ref.fa; }
    [ -s ref.fa.bwt ] || $BWA index ref.fa 2> bwa_index.log
    echo "[11] pile$p bwa start $(date '+%F %T')" >> "$L"
    IFS=',' read -r -a _r1 <<< "$HIC_R1"; IFS=',' read -r -a _r2 <<< "$HIC_R2"
    $BWA mem -5SP -t $TH ref.fa \
      <(zcat -f "${_r1[@]}" | head -n $((HIC_PAIRS*4))) \
      <(zcat -f "${_r2[@]}" | head -n $((HIC_PAIRS*4))) 2> bwa_mem.log \
      | $SAMBLASTER 2> samblaster.log \
      | $SAMTOOLS view - -@ 6 -S -h -b -F 3340 -o HiC.bam.tmp
    mv -f HiC.bam.tmp HiC.bam
    $HAPHIC/utils/filter_bam HiC.bam 1 --nm 3 --threads 12 | $SAMTOOLS view - -b -@ 6 -o f.tmp
    mv -f f.tmp HiC.filtered.bam
    echo "[11] pile$p bwa+filter done $(date '+%F %T')" >> "$L"
  fi

  # Hi-C link files only; HapHiC's own clustering is skipped, we supply the groups
  if [ ! -s links/HT_links.pkl ]; then
    mkdir -p links && cd links
    $HAPHIC/haphic cluster ../ref.fa ../HiC.filtered.bam $NCHR --skip_clustering --threads 8 > cluster.log 2>&1
    echo "[11] pile$p cluster rc=$? $(date '+%F %T')" >> "$L"
    cd "$D"
  fi
  [ -s links/HT_links.pkl ] || { echo "[11] pile$p ABORT no HT_links" >> "$L"; cd "$OUT"; continue; }

  # carry the chromosome groups from the backbone onto this pile's contigs
  if [ ! -s on_backbone.paf ]; then
    $MINIMAP2 -x asm10 -t $TH --secondary=no "$BACKBONE" ref.fa 2> mm.log > on_backbone.paf.tmp
    mv -f on_backbone.paf.tmp on_backbone.paf
  fi
  echo "[11] pile$p group transfer" >> "$L"
  $PY "$HERE/bin/transfer_groups.py" --fai ref.fa.fai --paf on_backbone.paf \
      --chromgrp "$CHROMGRP" --nchr $NCHR --out groups.clusters.txt >> "$L" 2>&1
  n=$(grep -c "^group" groups.clusters.txt 2>/dev/null || echo 0)
  [ "$n" -eq "$NCHR" ] || { echo "[11] pile$p ABORT transfer gave $n groups" >> "$L"; cd "$OUT"; continue; }

  mkdir -p reassign && cd reassign
  $HAPHIC/haphic reassign ../ref.fa ../links/full_links.pkl ../groups.clusters.txt \
      ../links/paired_links.clm --threads 8 > reassign.log 2>&1
  rc=$?; echo "[11] pile$p reassign rc=$rc" >> "$L"; cd "$D"
  [ $rc -eq 0 ] || { cd "$OUT"; continue; }

  mkdir -p sort && cd sort
  $HAPHIC/haphic sort ../ref.fa ../links/HT_links.pkl ../reassign/split_clms \
      ../reassign/final_groups/group*.txt --processes 8 > sort.log 2>&1
  rc=$?; echo "[11] pile$p sort rc=$rc" >> "$L"; cd "$D"
  [ $rc -eq 0 ] || { cd "$OUT"; continue; }

  mkdir -p build && cd build
  $HAPHIC/haphic build ../ref.fa ../ref.fa ../HiC.filtered.bam ../sort/*.tour > build.log 2>&1
  echo "[11] pile$p build rc=$? $(date '+%F %T')" >> "$L"; cd "$D"

  if [ -s build/scaffolds.agp ]; then
    awk -v p=$p '$5=="W"{t+=$8-$7+1; if($1~/^group/)g[$1]+=$8-$7+1}
      END{n=0;mx=0;mn=1e18; for(k in g){n++;a+=g[k]; if(g[k]>mx)mx=g[k]; if(g[k]<mn)mn=g[k]}
        printf "[11] pile%s RESULT groups=%d anchored=%.1f Mb (%.1f%%) span %.1f-%.1f Mb spread %.2fx\n",
          p, n, a/1e6, 100*a/t, mn/1e6, mx/1e6, mx/mn}' build/scaffolds.agp >> "$L"
    mkdir -p map && cd map
    G=$(seq 1 $NCHR | awk '{printf "%sgroup%d", (NR>1?",":""), $1}')
    $HAPHIC/haphic plot --threads 8 --specified_scaffolds "$G" --normalization KR \
      --bin_size 1000 --output_format png --prefix pile${p}_ \
      ../build/scaffolds.agp ../HiC.filtered.bam > plot.log 2>&1
    echo "[11] pile$p map rc=$? $(date '+%F %T')" >> "$L"; cd "$D"
  fi
  cd "$OUT"
done
echo "### stage 2 done $(date '+%F %T')" >> "$L"
grep -E "RESULT|ABORT" "$L"
