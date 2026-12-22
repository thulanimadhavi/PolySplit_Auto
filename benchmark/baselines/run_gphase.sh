#!/usr/bin/env bash
set -uo pipefail
ds=$1; NCHR=$2; NHAP=$3; R1=$4; R2=$5; T=${6:-20}
F=$BENCH_ROOT/final_benchmark
G=$BENCH_ROOT/tools/GPhase
E=$BENCH_ROOT/tools/gphase_env
export PATH=$E/bin:$PATH
D=$F/baselines/$ds/gphase; mkdir -p "$D"; cd "$D" || exit 1
FA=$F/$ds/work_uniform/$ds.u.bp.p_utg.fa
GFA=$F/$ds/work_uniform/$ds.u.bp.p_utg.gfa
READS=$(awk -F'\t' -v d=$ds 'NR>1 && $1==d{print $7}' $F/INPUTS.tsv)
log(){ echo "[$ds gphase $(date '+%F %T')] $*" | tee -a "$D/run.log"; }
log "start  n_chr=$NCHR n_hap=$NHAP  fa=$(basename $FA)"
if [ ! -s map.chromap.bam ]; then
  log "chromap index"
  [ -s index ] || chromap -i -r "$FA" -o index > chromap_index.log 2>&1 || exit 1
  log "chromap map"
  chromap --preset hic -x index -r "$FA" -q 0 -1 "$R1" -2 "$R2" \
      --remove-pcr-duplicates -t $T --SAM -o map.chromap.sam > chromap_map.log 2>&1 || exit 1
  samtools view -@ 6 -bh map.chromap.sam -o map.chromap.bam.tmp || exit 1
  mv map.chromap.bam.tmp map.chromap.bam; rm -f map.chromap.sam
fi
if [ ! -s popcnv/06.genes.round.cn ]; then
  log "popcnv"
  $E/bin/python3 $G/gphase popcnv -f "$FA" -p popcnv -t $T -r $READS > popcnv.log 2>&1 \
    || { log "POPCNV FAILED"; tail -5 popcnv.log; exit 1; }
fi
log "gphase pipeline"
$E/bin/python3 $G/gphase pipeline -f "$FA" -g "$GFA" -c popcnv/06.genes.round.cn \
    -m map.chromap.bam --n_chr $NCHR --n_hap $NHAP -p gp$ds --thread $T \
    > gphase_pipeline.out 2>&1 || { log "PIPELINE FAILED"; tail -8 gphase_pipeline.out; exit 1; }
log "done"
