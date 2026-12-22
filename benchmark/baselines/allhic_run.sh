#!/usr/bin/env bash
set -uo pipefail
ds=$1
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
A=$H/tools/ALLHiC_src/bin
PH=$H/envs/purge_haplotigs/bin
export PATH=$A:$PH:$PATH
PY=${PYTHON:-python3}
GR=$(cd "$(dirname "$0")" && pwd)/grade_readgroup.py
T=${T:-12}

case $ds in
  sainfoin)  NK=28; K=4; TRUTH=$H/sainfoin_4x/work/reads_vs_truth4hap.paf;              HIFIBAM=$F/baselines/sainfoin/phap/HiFi.clean.bam ;;
  hypericum) NK=32; K=4; TRUTH=$H/hypericum_4x/work/reads_vs_truth4hap_fixed.paf;       HIFIBAM=$F/baselines/hypericum/phap/HiFi.clean.bam ;;
  xjd)       NK=32; K=4; TRUTH=$H/msativa_4x_gt/truth/reads_hifi_vs_xjd_4hap.paf;       HIFIBAM=$F/baselines/xjd/phap/HiFi.clean.bam ;;
  banana)    NK=33; K=3; TRUTH=$H/banana_3x/work/reads_vs_truth3hap.paf;                HIFIBAM=$F/baselines/banana/phap/HiFi.clean.bam ;;
  potato)    NK=48; K=4; TRUTH=$H/Assembly/Assembly/Potato/phasing/reads_hifi_vs_dev1_4hap.paf; HIFIBAM=$H/phap_desiree/run/aln.sort.clean.bam ;;
  *) echo "unknown dataset $ds"; exit 1 ;;
esac
HET=$(awk -F'\t' -v d=$ds 'NR>1 && $1==d{print $4}' $F/INPUTS.tsv)
[ -n "$HET" ] || { echo "no peak_het for $ds"; exit 1; }
LO=$(awk -v h=$HET 'BEGIN{printf "%d",0.4*h}')
MID=$(awk -v h=$HET 'BEGIN{printf "%d",1.5*h}')
HI=$(awk -v h=$HET 'BEGIN{printf "%d",3.0*h}')

HAPHIC=$F/baselines/$ds/haphic
D=$F/baselines/$ds/allhic/run; mkdir -p $D; cd $D || exit 1
L=$D/ALLHIC.log
say(){ echo "[$ds $(date '+%F %T')] $*" | tee -a $L; }
say "start  NK=$NK K=$K peak_het=$HET cutoffs l=$LO m=$MID h=$HI"

[ -e backbone.fa ]      || ln -sf $HAPHIC/backbone.fa backbone.fa
[ -s backbone.fa.fai ]  || samtools faidx backbone.fa
[ -e HiC.filtered.bam ] || ln -sf $HAPHIC/HiC.filtered.bam HiC.filtered.bam
for f in backbone.fa HiC.filtered.bam "$TRUTH" "$HAPHIC/reads_on_backbone.paf" "$HIFIBAM"; do
  [ -s "$f" ] || { say "MISSING $f"; exit 1; }
done
[ -s $HIFIBAM.bai ] || { say "indexing HiFi bam"; samtools index -@ 4 $HIFIBAM || exit 1; }
P=HiC.filtered

say "STEP 1: allhic extract"
if [ ! -s $P.pairs.txt ]; then
  allhic extract $P.bam backbone.fa --RE GATC > log_extract 2>&1 || { say "extract FAILED"; exit 1; }
fi
[ -s $P.pairs.txt ] || { say "ABORT: pairs.txt empty"; exit 1; }
say "pairs: $(wc -l < $P.pairs.txt)   counts: $(wc -l < $P.counts_GATC.txt)"

say "STEP 2: purge_haplotigs readhist"
B=$(basename $HIFIBAM)
[ -e $B ] || { ln -sf $HIFIBAM $B; ln -sf $HIFIBAM.bai $B.bai; }
if [ ! -s $B.gencov ]; then
  purge_haplotigs readhist -b $B -g backbone.fa -t $T > log_readhist 2>&1 \
    || { say "readhist FAILED"; tail -5 log_readhist; exit 1; }
fi
[ -s $B.gencov ] || { say "ABORT: no gencov"; exit 1; }
say "gencov: $(wc -l < $B.gencov) lines; measured depth mode = $(awk '$1!~/^#/{c[$2]+=$3}END{m=0;for(d in c)if(c[d]>mx){mx=c[d];m=d}print m}' $B.gencov 2>/dev/null)"

say "STEP 3: purge_haplotigs contigcov"
if [ ! -s coverage_stats.csv ]; then
  purge_haplotigs contigcov -i $B.gencov -o coverage_stats.csv -l $LO -m $MID -h $HI > log_contigcov 2>&1 \
    || { say "contigcov FAILED"; tail -5 log_contigcov; exit 1; }
fi
say "coverage_stats: $(tail -n +2 coverage_stats.csv | wc -l) contigs, $(awk -F, 'NR>1 && $NF ~ /s/{n++}END{print n+0}' coverage_stats.csv) flagged suspect"

say "STEP 4: purge_haplotigs purge (gives the reassignment log)"
if [ ! -s curated.reassignments.tsv ]; then
  purge_haplotigs purge -g backbone.fa -c coverage_stats.csv -t $T -o curated -a 60 > log_purge 2>&1 \
    || { say "purge FAILED"; tail -10 log_purge; exit 1; }
fi
[ -s curated.reassignments.tsv ] || { say "ABORT: no reassignments.tsv"; exit 1; }
say "reassignments: $(tail -n +2 curated.reassignments.tsv | wc -l) rows"

say "STEP 5: reassignments -> alleles.table (purge_haplotigs format allhic parses)"
awk -F'\t' 'NR>1 && $NF=="HAPLOTIG" && $2!="" {g[$2]=g[$2]" "$1}
  END{for(p in g){n=split(g[p],a," ");
    printf "%s,PRIMARY -> %s,HAPLOTIG\n",p,a[1];
    for(i=2;i<=n;i++) printf "                    -> %s,HAPLOTIG\n",a[i]}}' \
  curated.reassignments.tsv > alleles.table
NP=$(grep -c ',PRIMARY' alleles.table 2>/dev/null); NH=$(grep -c ',HAPLOTIG' alleles.table 2>/dev/null)
say "alleles.table: $NP primaries, $NH haplotig assignments, $(wc -l < alleles.table) lines"
[ "$NP" -gt 0 ] || { say "ABORT: alleles.table has no allelic pairs - purge_haplotigs found none"; exit 1; }

say "STEP 6: allhic prune"
rm -f $P.pairs.prune.txt
allhic prune alleles.table $P.pairs.txt > log_prune 2>&1 || { say "prune FAILED"; tail -5 log_prune; exit 1; }
[ -s $P.pairs.prune.txt ] || { say "ABORT: no pruned pairs"; exit 1; }
sed 's/\x1b\[[0-9;]*m//g' log_prune | grep -E 'pruneAllelic|CrossAllelic' | tee -a $L
say "pruned pairs: $(wc -l < $P.pairs.prune.txt)"

say "STEP 7: allhic partition into $NK groups"
rm -f $P.pairs.prune.clusters.txt prunning.clusters.txt
allhic partition $P.counts_GATC.txt $P.pairs.prune.txt $NK --minREs 25 > log_partition 2>&1
CL=$(ls -1 *clusters.txt 2>/dev/null | head -1)
[ -s "$CL" ] || { say "ABORT: no clusters"; tail -5 log_partition; exit 1; }
NG=$(awk 'NR>1' $CL | wc -l)
say "clusters file: $CL   groups emitted: $NG of $NK   largest holds $(awk 'NR>1{if($2>m)m=$2}END{print m}' $CL) of $(wc -l < backbone.fa.fai) contigs"

say "STEP 8: grade"
awk 'NR>1{for(i=3;i<=NF;i++) print $i"\t"$1}' $CL | sort -u > ctg2grp.tsv
awk -F'\t' 'NR==FNR{g[$1]=$2; next} ($2 in g){print $1"\t"g[$2]}' \
  ctg2grp.tsv $HAPHIC/reads_on_backbone.paf | sort -u -k1,1 > assign.tsv
say "contigs placed: $(wc -l < ctg2grp.tsv)   reads assigned: $(wc -l < assign.tsv)"
$PY $GR $TRUTH assign.tsv $K > eval_allhic.txt 2>&1
say "### GRADED"
tail -4 eval_allhic.txt | tee -a $L
