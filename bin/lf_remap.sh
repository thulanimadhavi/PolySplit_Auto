#!/usr/bin/env bash
# Stage R: assign the reads the Hi-C stages declined, by mapping every read against the K pile
# assemblies at once so the haplotypes compete. One EM step on top of the Hi-C assignment.
#   usage: lf_remap.sh WORKDIR PILE_DIR READS PRESET [THREADS] [EVERY]
# PILE_DIR holds pile1.fa .. pileK.fa. PRESET is map-hifi, or map-pb for CLR subreads.
set -uo pipefail
MM=${MINIMAP2:-minimap2}
W=${1:?workdir}; PD=${2:?pile dir}; R=${3:?reads}; X=${4:-map-hifi}; T=${5:-16}; EVERY=${6:-1}
mkdir -p "$W"; cd "$W"
if [ ! -s combined.fa ]; then
  : > combined.fa
  i=0
  for f in "$PD"/pile*.fa; do
    i=$((i+1))
    sed "s/^>/>p${i}_/" "$f" >> combined.fa
  done
  echo "[R] combined $i piles into combined.fa"
fi
# -I 8G keeps the reference in ONE index part. With a multi-part index minimap2 scores MAPQ
# within each part, so a read matching two piles in different parts looks unique in both and
# the whole point of letting the haplotypes compete is lost.
if [ ! -s mapq.tsv.gz ]; then
  echo "[R] mapping $(date '+%F %T')  preset $X  t $T  every ${EVERY}th read"
  zcat -f "$R" | awk -v e="$EVERY" 'e<=1 || int((NR-1)/4)%e==0' \
    | "$MM" -x "$X" -I 8G -t "$T" --secondary=no combined.fa - 2> mm_remap.log \
    | awk -F'\t' 'NF>=12{split($6,a,"_"); print $1"\t"$12"\t"a[1]}' \
    | gzip -1 > mapq.tsv.gz
  echo "[R] mapped $(date '+%F %T')  rc ${PIPESTATUS[*]}"
fi
