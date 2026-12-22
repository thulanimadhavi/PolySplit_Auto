#!/usr/bin/env bash
set -uo pipefail
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
set +u; source $H/phap_desiree/stack/PATHS.env; set -u
ds=$1; CHR_NUM=$2; TOP_N=$3
THREADS=${THREADS:-12}
PROCESS=${PROCESS:-4}

case $ds in
  xjd)    HIFI=$H/msativa_4x_gt/SRR11285798_subreads.fastq.gz
          HIC1=$H/msativa_4x_gt/xjd_hic/SRR9026578_1.fastq.gz
          HIC2=$H/msativa_4x_gt/xjd_hic/SRR9026578_2.fastq.gz
          ONT_PARTS="$H/msativa_4x_gt/xjd_ont/SRR9026575_1.fastq.gz $H/msativa_4x_gt/xjd_ont/SRR9026576_1.fastq.gz" ;;
  banana) HIFI=$H/banana_3x/raw/hifi/SRR24235289_hifi.fastq.gz
          HIC1=$H/banana_3x/raw/hic/SRR24235286_1.fastq.gz
          HIC2=$H/banana_3x/raw/hic/SRR24235286_2.fastq.gz
          ONT_PARTS="$H/banana_3x/raw/ont/SRR24235288_ont.fastq.gz" ;;
  sainfoin) HIFI=$H/sainfoin_4x/raw/hifi/SRR35106268_hifi.fastq.gz
          HIC1=$H/sainfoin_4x/work/hic_R1.fq.gz
          HIC2=$H/sainfoin_4x/work/hic_R2.fq.gz
          ONT_PARTS="$H/sainfoin_4x/work/ont_duplex.fq.gz" ;;
  hypericum) HIFI=$H/hypericum_4x/work/hifi.fq.gz
          HIC1=$H/hypericum_4x/work/hic_R1.fq.gz
          HIC2=$H/hypericum_4x/work/hic_R2.fq.gz
          ONT_PARTS="" ;;
  potato) HIFI=$H/phap_desiree/run/desiree.hifi.fastq.gz
          HIC1=$POTATO_HIC/P26805_101_S268_L003_R1_001.fastq.gz.1
          HIC2=$POTATO_HIC/P26805_101_S268_L003_R2_001.fastq.gz.1
          ONT_PARTS="" ;;
  *) echo "unknown dataset $ds"; exit 1 ;;
esac

WD=$F/baselines/$ds/phap; mkdir -p $WD; cd $WD
L=$WD/PHAP.log
PREFIX=$ds.asm
PUTG=$WD/$PREFIX.bp.p_utg.gfa.fa
PCTG=$WD/$PREFIX.bp.p_ctg.gfa.fa
ONT=$WD/$ds.ont.fq.gz
HAPHIC=$F/baselines/$ds/haphic

say(){ echo "[$ds $(date '+%F %T')] $*" | tee -a $L; }
say "start  chr_num=$CHR_NUM top_n=$TOP_N threads=$THREADS"

say "STEP 1 (skipped): reusing the benchmark p_utg"
U=$F/$ds/work_uniform/$ds.u.bp.p_utg.fa
G=$F/$ds/work_uniform/$ds.u.bp.p_utg.gfa
C=$F/$ds/work_uniform/$ds.u.bp.p_ctg.fa
for f in "$U" "$G" "$C" "$HIFI" "$HIC1" "$HIC2"; do
  [ -s "$f" ] || { say "MISSING input $f"; exit 1; }
done
[ -e "$PUTG" ] || ln -sf "$U" "$PUTG"
[ -s "$PCTG" ] || cp "$C" "$PCTG"
[ -e "$WD/$PREFIX.bp.p_utg.gfa" ] || ln -sf "$G" "$WD/$PREFIX.bp.p_utg.gfa"
if [ -e "$HAPHIC/backbone.fa" ]; then
  [ "$(readlink -f $HAPHIC/backbone.fa)" = "$(readlink -f $U)" ] \
    || { say "BACKBONE MISMATCH: haphic used $(readlink -f $HAPHIC/backbone.fa)"; exit 1; }
  say "backbone matches the HapHiC run exactly"
fi
say "p_utg $(grep -c '^>' $PUTG) unitigs, p_ctg $(grep -c '^>' $PCTG) contigs"

say "STEP 0: ONT reads"
if [ ! -s "$ONT" ]; then
  n=$(echo $ONT_PARTS | wc -w)
  if   [ "$n" = 0 ]; then : | gzip > "$ONT.tmp" && mv -f "$ONT.tmp" "$ONT"
  elif [ "$n" = 1 ]; then ln -sf $ONT_PARTS "$ONT"
  else cat $ONT_PARTS > $ONT.tmp && mv -f $ONT.tmp $ONT; fi
fi
say "ONT ready: $(stat -Lc%s $ONT | awk '{printf "%.1f GB", $1/1073741824}')"

say "STEP 2: dosage analysis"
if [ ! -s contig_depth.txt ]; then
  "$PHAP_DIR/shell/px_shell_dosage.sh" -g "$PUTG" -i "$HIFI" -t "$THREADS" >> $L 2>&1 \
    || { say "dosage shell FAILED"; exit 1; }
  python "$PHAP_DIR/shell/dosage.analysis.contig.type.identified.py" \
    --input_file aln.sort.clean.pandepth.win.stat.txt --pandepth >> $L 2>&1 \
    || { say "dosage analysis FAILED"; exit 1; }
fi
say "contig_depth.txt: $(wc -l < contig_depth.txt) lines"

say "STEP 3: mT2T reference"
[ -s mT2T.fa ] || phap mt2t --p_ctg "$PCTG" --threads 2 --process "$PROCESS" \
  --match_ratio_query 0.2 --match_ratio_target 0.05 --r2_threshold 0.2 >> $L 2>&1 \
  || { say "mt2t FAILED"; exit 1; }
say "mT2T.fa $(grep -c '^>' mT2T.fa) seqs"

say "STEP 4: Hi-C links"
[ -s HiC.filtered.bam ] || "$PHAP_DIR/shell/haphic_shell_data-prepare.sh" "$PUTG" "$HIC1" "$HIC2" >> $L 2>&1 \
  || { say "hic prepare FAILED"; exit 1; }
[ -s full_links.pkl ] || python "$PHAP_DIR/shell/parse.hic.bam.py" \
  --bam HiC.filtered.bam --fasta "$PUTG" --flank 500000 --threads "$THREADS" >> $L 2>&1 \
  || { say "parse hic FAILED"; exit 1; }
say "links built"

say "STEP 5: cluster"
if [ ! -s 02.cluster/05.rescue/group.reassignment.cluster.txt ]; then
  phap cluster --p_utg "$PUTG" --threads "$THREADS" --mT2T "$WD/mT2T.fa" \
    --contig_type "$WD/contig_depth.txt" --top_n "$TOP_N" --chr_num "$CHR_NUM" \
    --full_links "$WD/full_links.pkl" --clm "$WD/paired_links.clm" \
    > log_cluster_out 2> log_cluster_err
  say "cluster rc=$?"
fi
[ -s 02.cluster/05.rescue/group.reassignment.cluster.txt ] \
  && say "groups: $(wc -l < 02.cluster/05.rescue/group.reassignment.cluster.txt)" \
  || { say "ABORT: no cluster output, see log_cluster_err"; exit 1; }

say "STEP 6: map reads, then phase_reads"
[ -s HiFi.clean.bam ] || { minimap2 -ax map-hifi -t "$THREADS" "$PUTG" "$HIFI" \
  | samtools sort -@4 -o HiFi.clean.bam - && samtools index HiFi.clean.bam; }
[ -s "$PUTG.bwt" ] || bwa index "$PUTG" >> $L 2>&1
[ -s HiC.sort.bam ] || { bwa mem -5SP -t "$THREADS" "$PUTG" "$HIC1" "$HIC2" 2>> $L \
  | samtools sort -@4 -o HiC.sort.bam - && samtools index HiC.sort.bam; }
[ -s ont.putg.sort.bam ] || { minimap2 -ax map-ont -t "$THREADS" "$PUTG" "$ONT" 2>> $L \
  | samtools sort -@4 -o ont.putg.sort.bam - && samtools index ont.putg.sort.bam; }
say "bams ready"
phap phase_reads --bam_hifi "$WD/HiFi.clean.bam" --bam_hic "$WD/HiC.sort.bam" \
  --bam_ont "$WD/ont.putg.sort.bam" --contig_type "$WD/contig_depth.txt" \
  --hifi "$HIFI" --ont "$ONT" --hic1 "$HIC1" --hic2 "$HIC2" \
  --threads "$THREADS" --process "$PROCESS" --seed 100 \
  > log_phase_out 2> log_phase_err
say "phase_reads rc=$?"
say "### PHAP DONE: $(ls 03.phase_reads/*.HiFi.txt 2>/dev/null | wc -l) group read lists"
