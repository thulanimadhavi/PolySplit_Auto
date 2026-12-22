#!/usr/bin/env bash
set -uo pipefail
cd $BENCH_ROOT/final_benchmark/baselines
L=ALLHIC_DRIVE.log
log(){ echo "[drive $(date '+%F %T')] $*" >> $L; }
log "start"
for i in $(seq 1 240); do
  allgraded=1
  for d in sainfoin hypericum xjd banana potato; do
    R=$d/allhic/run
    if [ -s $R/eval_allhic.txt ]; then continue; fi
    allgraded=0
    if [ -s $R/HiC.filtered.pairs.txt ]; then
      [ -e $R/HiC.filtered.counts_RE.txt ] || ln -sf HiC.filtered.counts_GATC.txt $R/HiC.filtered.counts_RE.txt
      log "$d: pairs ready, running prune/partition/grade"
      ./allhic_prune_partition.sh $d >> $L 2>&1
      if [ -s $R/eval_allhic.txt ]; then
        log "$d GRADED: $(grep -oE 'ALL-READ[^%]*%' $R/eval_allhic.txt | head -1)"
      else
        log "$d FAILED (see $R/run.log)"
        echo "failed" > $R/eval_allhic.txt
      fi
    fi
  done
  [ "$allgraded" = 1 ] && { log "all five graded"; break; }
  sleep 60
done
log "done"
