#!/usr/bin/env bash
set -uo pipefail
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
A=$H/tools/ALLHiC_src/bin
export PATH=$A:$PATH
L=$F/baselines/ALLHIC_EXTRACT.log
say(){ echo "[extract $(date '+%F %T')] $*" | tee -a $L; }
say "start: allhic extract on all 5, reusing the haphic Hi-C bams"

for ds in sainfoin hypericum xjd banana potato; do
  HAPHIC=$F/baselines/$ds/haphic
  D=$F/baselines/$ds/allhic/run; mkdir -p $D; cd $D || continue
  [ -e backbone.fa ]      || ln -sf $HAPHIC/backbone.fa backbone.fa
  [ -s backbone.fa.fai ]  || $H/tools/asmqc_env/bin/samtools faidx backbone.fa 2>/dev/null
  [ -e HiC.filtered.bam ] || ln -sf $HAPHIC/HiC.filtered.bam HiC.filtered.bam
  if [ ! -s HiC.filtered.bam ]; then say "$ds: no haphic bam, skipping"; continue; fi
  if [ "$(readlink -f $HAPHIC/backbone.fa)" != "$(readlink -f backbone.fa)" ]; then
    say "$ds: backbone mismatch, skipping"; continue
  fi
  if [ -s HiC.filtered.pairs.txt ]; then
    say "$ds: pairs.txt already present ($(wc -l < HiC.filtered.pairs.txt) pairs)"; continue
  fi
  say "$ds: extracting ($(grep -c '^>' backbone.fa) unitigs, $(stat -Lc%s HiC.filtered.bam | awk '{printf "%.1f GB",$1/1e9}') bam)"
  nice -n 19 allhic extract HiC.filtered.bam backbone.fa --RE GATC > log_extract 2>&1 \
    || { say "$ds: extract FAILED"; tail -3 log_extract | tee -a $L; continue; }
  if [ -s HiC.filtered.pairs.txt ]; then
    ln -sf HiC.filtered.counts_GATC.txt HiC.filtered.counts_RE.txt
    say "$ds: OK  pairs=$(wc -l < HiC.filtered.pairs.txt)  counts=$(wc -l < HiC.filtered.counts_GATC.txt)  clm=$(stat -c%s HiC.filtered.clm | awk '{printf "%.0f MB",$1/1e6}')"
  else
    say "$ds: pairs.txt EMPTY after extract"
  fi
done
say "### EXTRACT ALL DONE"
