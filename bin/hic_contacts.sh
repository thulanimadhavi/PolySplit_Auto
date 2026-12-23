#!/usr/bin/env bash
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"; source "$HERE/config.sh"
cd "$WORK"
if [ -n "${HIC_BAM:-}" ] && [ -s "$HIC_BAM" ]; then
  echo "[hic] aligning Hi-C (BAM input) to the unitig graph $(date)"
  $SAMTOOLS view -@ 6 -F 0x900 "$HIC_BAM" 2>/dev/null \
   | awk '{print "@"$1"\n"$10"\n+\n"$11}' \
   | $MINIMAP2 -ax sr -t $THREADS --secondary=no -I 12G rutg.fa - 2> mm_hic_rutg.log \
   | awk -v q="$MAPQ" '$1!~/^@/ && and($2,0x900)==0 && $5>=q && $3!="*" {print $1"\t"$3}' \
   > hic_read_utg.tsv
  st=("${PIPESTATUS[@]}")
  for x in "${st[@]}"; do [ "$x" -eq 0 ] || { echo "[hic] ERROR: BAM alignment failed (exit ${st[*]})" >&2; rm -f hic_read_utg.tsv; exit 1; }; done
elif [ -n "${HIC_R1:-}" ] && [ -s "$HIC_R1" ]; then
  echo "[hic] aligning Hi-C (FASTQ input) to the unitig graph $(date)"
  n=0
  for FQ in "$HIC_R1" "$HIC_R2"; do
    n=$((n+1)); [ -s "$FQ" ] || continue
    OUTE=hic_end${n}_utg.tsv
    if [ -s "$OUTE" ]; then echo "[hic] end $n already aligned, reusing $OUTE"; continue; fi
    echo "[hic] end $n: $FQ $(date)"
    $MINIMAP2 -ax sr -t $THREADS --secondary=no -I 12G rutg.fa "$FQ" 2>> mm_hic_rutg.log \
     | awk -v q="$MAPQ" '$1!~/^@/ && and($2,0x900)==0 && $5>=q && $3!="*" {print $1"\t"$3}' \
     > "$OUTE.tmp"
    st=("${PIPESTATUS[@]}")
    [ "${st[0]}" -eq 0 ] && [ "${st[1]}" -eq 0 ] || { echo "[hic] ERROR: aligning $FQ failed (exit ${st[*]}); end $n will be retried, finished ends are kept" >&2; rm -f "$OUTE.tmp"; exit 1; }
    mv "$OUTE.tmp" "$OUTE"
  done
  cat hic_end*_utg.tsv > hic_read_utg.tsv
else
  echo "[hic] no HIC_BAM and no HIC_R1, skipping"; exit 0
fi
echo "[hic] alignments kept: $(wc -l < hic_read_utg.tsv)"
[ -s hic_read_utg.tsv ] || { echo "[hic] ERROR: no Hi-C alignments survived" >&2; exit 1; }
sort -S 12G --parallel=8 -k1,1 hic_read_utg.tsv \
 | awk -F'\t' '{ if($1==pn){ if($2!=pu){ if($2<pu) print $2"\t"pu; else print pu"\t"$2 } } pn=$1; pu=$2 }' \
 | sort -S 12G --parallel=8 | uniq -c \
 | awk '{print $2"\t"$3"\t"$1}' > hic_utg_pairs.tsv
awk -F'\t' '{s+=$3} END{print "[hic] unitig pairs: "NR"  copy-attributed contacts: "s}' hic_utg_pairs.tsv
