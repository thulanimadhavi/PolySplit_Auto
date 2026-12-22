#!/usr/bin/env bash
set -uo pipefail
ds=$1; K=$2; TRUTH=$3; T=${4:-16}
F=$BENCH_ROOT/final_benchmark
MM=minimap2
PY=${PYTHON:-python3}
GR=$(cd "$(dirname "$0")" && pwd)/grade_readgroup.py
D=$F/baselines/$ds/haphic; cd "$D" || exit 1
AGP=haphic_out/04.build/scaffolds.agp
[ -s "$AGP" ] || { echo "[$ds] no AGP yet"; exit 2; }
READS=$(awk -F'\t' -v d=$ds 'NR>1 && $1==d{print $7}' $F/INPUTS.tsv)
log(){ echo "[$ds grade $(date '+%F %T')] $*" | tee -a run.log; }
if [ ! -s reads_on_backbone.paf ]; then
  log "mapping HiFi reads to the backbone"
  $MM -x map-hifi -t $T --secondary=no backbone.fa $READS 2> mm_reads.log \
    | cut -f1,6,12 > reads_on_backbone.paf.tmp || exit 1
  mv reads_on_backbone.paf.tmp reads_on_backbone.paf
fi
log "building read -> group"
awk -F'\t' '$5=="W"{n[$1]++} END{for(g in n) if(n[g]>1) print g}' "$AGP" | sort -u > real_groups.txt
awk -F'\t' 'NR==FNR{keep[$1]; next} $5=="W" && ($1 in keep){print $6"\t"$1}' real_groups.txt "$AGP" | sort -u > ctg2group.tsv
log "HapHiC groups with >1 contig: $(wc -l < real_groups.txt); single-contig scaffolds are treated as UNPLACED"
awk -F'\t' 'NR==FNR{g[$1]=$2; next} ($2 in g){print $1"\t"g[$2]}' ctg2group.tsv reads_on_backbone.paf \
  | sort -u -k1,1 > assign.tsv
log "reads assigned to a group: $(wc -l < assign.tsv)   groups: $(cut -f2 assign.tsv | sort -u | wc -l)"
$PY "$GR" "$TRUTH" assign.tsv "$K" > eval_haphic.txt 2>&1
log "graded"
tail -3 eval_haphic.txt
