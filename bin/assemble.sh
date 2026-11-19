#!/usr/bin/env bash
# Optional: split the reads into one list per homolog pile, then assemble each separately.
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"; source "$HERE/config.sh"; cd "$WORK"
[ -s seg_pile.tsv ] || { echo "no seg_pile.tsv in $WORK; run run.sh first"; exit 1; }
$PY "$HERE/bin/split_reads.py" --seg-pile seg_pile.tsv --read-seg read_seg.tsv
echo
echo "next, per pile K (extraction is dataset-specific, so it is left to you):"
echo "  seqkit grep -f pile_K.reads \$READS > pile_K.fq"
echo "  hifiasm -o pile_K -t $THREADS -l0 pile_K.fq"
