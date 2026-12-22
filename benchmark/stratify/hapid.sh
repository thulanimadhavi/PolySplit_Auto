#!/bin/bash
set -euo pipefail
MM=$BENCH_ROOT/tools/asmqc_env/bin/minimap2
ST=$BENCH_ROOT/tools/asmqc_env/bin/samtools
ds=$1; P=$2; ref=$3; out=$4; T=${5:-6}
mkdir -p "$out/hapid/tmp"
[ -e "$ref.fai" ] || $ST faidx "$ref"
mapfile -t CHRS < <(cut -f1 "$ref.fai" | sed -E 's/_[0-9]+$//' | sort -u -V)
echo "[$ds] ${#CHRS[@]} chromosomes x ploidy $P = $(( ${#CHRS[@]} * P )) alignments"
for c in "${CHRS[@]}"; do
  for h in $(seq 1 "$P"); do
    tag="${c}_${h}"
    paf="$out/hapid/tmp/$tag.paf"
    [ -s "$paf" ] && { echo "  [$tag] cached"; continue; }
    $ST faidx "$ref" "$tag" > "$out/hapid/tmp/$tag.ref.fa"
    : > "$out/hapid/tmp/$tag.qry.fa"
    for g in $(seq 1 "$P"); do
      [ "$g" = "$h" ] || $ST faidx "$ref" "${c}_${g}" >> "$out/hapid/tmp/$tag.qry.fa"
    done
    nice -n 15 $MM -cx asm20 --secondary=no -t "$T" \
        "$out/hapid/tmp/$tag.ref.fa" "$out/hapid/tmp/$tag.qry.fa" 2> "$out/hapid/tmp/$tag.mmlog" \
      | awk -F'\t' 'BEGIN{OFS="\t"}{d=""; for(i=13;i<=NF;i++) if($i ~ /^de:f:/) d=$i;
            if(d!="") print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,d}' > "$paf.tmp"
    mv -f "$paf.tmp" "$paf"
    rm -f "$out/hapid/tmp/$tag.ref.fa" "$out/hapid/tmp/$tag.qry.fa"
    echo "  [$tag] $(wc -l < "$paf") blocks"
  done
done
echo "[$ds] alignments done"
