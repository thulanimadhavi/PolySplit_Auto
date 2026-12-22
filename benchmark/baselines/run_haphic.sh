#!/usr/bin/env bash
set -uo pipefail
ds=$1; NCHR=$2; K=$3; R1=$4; R2=$5; T=${6:-20}
F=$BENCH_ROOT/final_benchmark
H=$BENCH_ROOT/tools/HapHiC
export PATH=$BENCH_ROOT/phap_desiree/stack/envs/haphic/bin:$PATH
D=$F/baselines/$ds/haphic; mkdir -p "$D"; cd "$D" || exit 1
ASM=$F/$ds/work_uniform/$ds.u.bp.p_utg.fa
log(){ echo "[$ds haphic $(date '+%F %T')] $*" | tee -a "$D/run.log"; }
[ -s backbone.fa ] || ln -sf "$ASM" backbone.fa
log "backbone $(grep -c '^>' backbone.fa) contigs, asking for $NCHR groups"
if [ ! -s backbone.fa.bwt ]; then log "bwa index"; bwa index backbone.fa 2> bwa_index.log || exit 1; fi
if [ ! -s HiC.bam ]; then
  log "bwa mem"
  bwa mem -5SP -t $T backbone.fa "$R1" "$R2" 2> bwa_mem.log \
    | samblaster 2> samblaster.log \
    | samtools view - -@ 6 -S -h -b -F 3340 -o HiC.bam.tmp || exit 1
  mv HiC.bam.tmp HiC.bam
fi
if [ ! -s HiC.filtered.bam ]; then
  log "filter_bam"
  $H/utils/filter_bam HiC.bam 1 --nm 3 --threads 10 \
    | samtools view - -b -@ 6 -o HiC.filtered.bam.tmp || exit 1
  mv HiC.filtered.bam.tmp HiC.filtered.bam
fi
if [ ! -s haphic_out/04.build/scaffolds.agp ]; then
  log "haphic pipeline"
  $H/haphic pipeline backbone.fa HiC.filtered.bam $NCHR --outdir haphic_out --threads 8 \
    > haphic.log 2>&1 || { log "HAPHIC FAILED"; tail -5 haphic.log; exit 1; }
fi
log "done, scaffolds.agp present"
