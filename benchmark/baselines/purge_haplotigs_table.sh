#!/usr/bin/env bash
set -uo pipefail
ds=$1; T=${2:-12}
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
export PATH=$H/envs/purge_haplotigs/bin:$PATH

HET=$(awk -F'\t' -v d=$ds 'NR>1 && $1==d{print $4}' $F/INPUTS.tsv)
[ -n "$HET" ] || { echo "[$ds] no peak_het in INPUTS.tsv"; exit 1; }
LO=$(awk  -v h=$HET 'BEGIN{printf "%d", 0.4*h}')
MID=$(awk -v h=$HET 'BEGIN{printf "%d", 1.5*h}')
HI=$(awk  -v h=$HET 'BEGIN{printf "%d", 3.0*h}')
DEP=$(awk -v h=$HET 'BEGIN{d=8*h; if(d<200) d=200; printf "%d", d}')

BAM=$F/baselines/$ds/phap/HiFi.clean.bam
SRCFA=$F/baselines/$ds/haphic/backbone.fa
D=$F/baselines/$ds/allhic/purge
mkdir -p "$D"; cd "$D" || exit 1
L=$D/purge.log
log(){ echo "[$ds ph $(date '+%F %T')] $*" | tee -a "$L" >&2; }

[ -s "$BAM" ] || { log "no HiFi bam at $BAM"; exit 2; }
[ -s "$SRCFA" ] || { log "no backbone at $SRCFA"; exit 3; }
[ -e backbone.fa ] || ln -s "$(readlink -f $SRCFA)" backbone.fa
[ -s backbone.fa.fai ] || nice -n 15 samtools faidx backbone.fa
[ -e HiFi.clean.bam ] || { ln -s "$(readlink -f $BAM)" HiFi.clean.bam; ln -s "$(readlink -f $BAM).bai" HiFi.clean.bam.bai 2>/dev/null; }

log "peak_het=$HET -> -l $LO -m $MID -h $HI -d $DEP, threads $T"

GC=$(ls -1 HiFi.clean.bam*.gencov 2>/dev/null | head -1)
if [ -z "$GC" ]; then
  log "step 1/3 hist"
  nice -n 15 purge_haplotigs hist -b HiFi.clean.bam -g backbone.fa -t $T -d $DEP > log_hist 2>&1
  GC=$(ls -1 HiFi.clean.bam*.gencov 2>/dev/null | head -1)
fi
[ -n "$GC" ] && [ -s "$GC" ] || { log "hist produced no gencov; see log_hist"; exit 4; }
log "gencov: $GC"

if [ ! -s coverage_stats.csv ]; then
  log "step 2/3 cov"
  nice -n 15 purge_haplotigs cov -i $GC -l $LO -m $MID -h $HI -o coverage_stats.csv > log_cov 2>&1
fi
[ -s coverage_stats.csv ] || { log "cov failed; see log_cov"; exit 5; }
log "cov: $(awk -F, 'NR>1{c[$2]++} END{for(k in c) printf "%s=%d ", k, c[k]}' coverage_stats.csv)"

if [ ! -s curated.reassignments.tsv ]; then
  log "step 3/3 purge (minimap2 all-vs-all, the slow step)"
  nice -n 15 purge_haplotigs purge -g backbone.fa -c coverage_stats.csv -t $T -o curated > log_purge 2>&1
fi
[ -s curated.reassignments.tsv ] || { log "purge failed; see log_purge"; exit 6; }

awk -F'\t' 'NR>1 && $NF=="HAPLOTIG" && $2!="" {g[$2]=g[$2]" "$1}
  END{for(p in g){n=split(g[p],a," ");
    printf "%s,PRIMARY -> %s,HAPLOTIG\n", p, a[1];
    for(i=2;i<=n;i++) printf "                    -> %s,HAPLOTIG\n", a[i]}}' \
  curated.reassignments.tsv > alleles.ph.table
log "alleles.ph.table: $(grep -c 'PRIMARY' alleles.ph.table) primaries, $(grep -c 'HAPLOTIG' alleles.ph.table) haplotig lines"
log "done"
