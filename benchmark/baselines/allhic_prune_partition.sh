#!/usr/bin/env bash
set -uo pipefail
ds=$1
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
AH=$H/tools/ALLHiC_src/bin/allhic
PY=${PYTHON:-python3}
GR=$(cd "$(dirname "$0")" && pwd)/grade_readgroup.py

case $ds in
  sainfoin)  PK=28; P=4; TRUTH=$H/sainfoin_4x/work/reads_vs_truth4hap.paf ;;
  hypericum) PK=32; P=4; TRUTH=$H/hypericum_4x/work/reads_vs_truth4hap_fixed.paf ;;
  xjd)       PK=32; P=4; TRUTH=$H/msativa_4x_gt/truth/reads_hifi_vs_xjd_4hap.paf ;;
  banana)    PK=33; P=3; TRUTH=$H/banana_3x/work/reads_vs_truth3hap.paf ;;
  potato)    PK=48; P=4; TRUTH=$H/Assembly/Assembly/Potato/phasing/reads_hifi_vs_dev1_4hap.paf ;;
  *) echo "unknown dataset $ds"; exit 1 ;;
esac

D=$F/baselines/$ds/allhic/run
PARTIG=$F/baselines/$ds/gphase/gphase_output/cluster_hap/merge.partig.csv
PAF=$F/baselines/$ds/haphic/reads_on_backbone.paf
cd "$D" 2>/dev/null || { echo "[$ds] no run dir"; exit 2; }
L=$D/run.log
log(){ echo "[$ds allhic $(date '+%F %T')] $*" >> "$L"; }

[ -s HiC.filtered.pairs.txt ] || { echo "[$ds] extract not finished"; exit 3; }
[ -s "$PARTIG" ] || { echo "[$ds] no partig csv"; exit 4; }
[ -s "$PAF" ]    || { echo "[$ds] no reads_on_backbone.paf"; exit 5; }
[ -s "$TRUTH" ]  || { echo "[$ds] no truth paf"; exit 6; }

log "start: partition k=$PK, grader ploidy=$P"

if [ ! -s alleles.table ]; then
  awk -F, 'NR>1 && $1!="" && $2!=""{printf "ctg\t%d\t%s\t%s\n", NR, $1, $2}' "$PARTIG" > alleles.table.tmp \
    && mv -f alleles.table.tmp alleles.table
fi
log "alleles.table: $(wc -l < alleles.table) allelic pairs from partig"

if [ ! -s HiC.filtered.pairs.prune.txt ]; then
  nice -n 15 $AH prune alleles.table HiC.filtered.pairs.txt > log_prune 2>&1
fi
[ -s HiC.filtered.pairs.prune.txt ] || { log "prune produced no output; see log_prune"; exit 7; }
grep -hoE "Allelic pairs imported.*|Cross-allelic pairs pruned.*" log_prune | while read -r l; do log "prune: $l"; done
log "pairs before $(( $(wc -l < HiC.filtered.pairs.txt) - 1 )) after $(( $(wc -l < HiC.filtered.pairs.prune.txt) - 1 ))"

if [ ! -s HiC.filtered.counts_RE.${PK}g1.txt ]; then
  nice -n 15 $AH partition HiC.filtered.counts_RE.txt HiC.filtered.pairs.prune.txt $PK > log_partition 2>&1
fi
ng=$(ls HiC.filtered.counts_RE.${PK}g*.txt 2>/dev/null | wc -l)
log "partition wrote $ng group files (asked $PK)"
[ "$ng" -gt 0 ] || { log "partition produced nothing; see log_partition"; exit 8; }

for f in HiC.filtered.counts_RE.${PK}g*.txt; do
  g=$(basename "$f" .txt); g=${g##*.}
  awk -v g="$g" '!/^#/ && NF>=2{print $1"\t"g}' "$f"
done | sort -u > ctg2group.tsv
log "contigs placed: $(wc -l < ctg2group.tsv) of $(( $(wc -l < HiC.filtered.counts_RE.txt) - 1 ))"

awk -F'\t' 'NR==FNR{g[$1]=$2; next} ($2 in g){print $1"\t"g[$2]}' ctg2group.tsv "$PAF" \
  | sort -u -k1,1 > assign.tsv
log "reads assigned: $(wc -l < assign.tsv)  distinct groups: $(cut -f2 assign.tsv | sort -u | wc -l)"

$PY "$GR" "$TRUTH" assign.tsv $P > eval_allhic.txt 2>&1
log "graded"
tail -4 eval_allhic.txt | while read -r l; do log "  $l"; done
tail -6 eval_allhic.txt
