#!/usr/bin/env bash
set -uo pipefail
F=$BENCH_ROOT/final_benchmark
MM=minimap2
T=${T:-12}
JOBS=${JOBS:-2}
L=$F/baselines/ALLHIC_SELFALN.log
say(){ echo "[selfaln $(date '+%F %T')] $*" | tee -a $L; }

one(){
  ds=$1
  D=$F/baselines/$ds/allhic; mkdir -p $D; cd $D || return 1
  [ -e backbone.fa ] || ln -sf $F/baselines/$ds/haphic/backbone.fa backbone.fa
  [ -s backbone.fa.fai ] || samtools faidx backbone.fa 2>/dev/null
  if [ -s self.paf ]; then say "$ds: self.paf exists, skip"; return 0; fi
  say "$ds: self-alignment start ($(grep -c '^>' backbone.fa) unitigs, $T threads)"
  /usr/bin/time -v $MM -DP -k19 -w19 -m200 -t $T backbone.fa backbone.fa \
    > self.paf.tmp 2> mm_self.log \
    && mv -f self.paf.tmp self.paf \
    || { say "$ds: SELF-ALIGNMENT FAILED"; rm -f self.paf.tmp; return 1; }
  say "$ds: self.paf done, $(stat -c%s self.paf | awk '{printf "%.1f GB",$1/1e9}'), peak $(grep -i 'Maximum resident' mm_self.log | awk '{printf "%.0f GB",$NF/1048576}')"
}

say "queue: smallest backbone first, $JOBS concurrent, nice 19"
for ds in hypericum banana potato xjd; do
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 60; done
  one $ds &
  sleep 5
done
wait
say "### ALL SELF-ALIGNMENTS DONE"
for ds in sainfoin hypericum banana potato xjd; do
  printf "  %-10s %s\n" $ds "$(stat -Lc%s $F/baselines/$ds/allhic/self.paf 2>/dev/null | awk '{printf "%.1f GB",$1/1e9}' || echo MISSING)" | tee -a $L
done
