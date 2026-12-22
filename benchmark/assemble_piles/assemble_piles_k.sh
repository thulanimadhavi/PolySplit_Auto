#!/usr/bin/env bash
set -uo pipefail
OUT=$1; K=${2:-4}; TH=${3:-16}
HIFIASM=${HIFIASM:-$BENCH_ROOT/tools/hifiasm-0.19.8/hifiasm}
cd "$OUT"
for p in $(seq 1 "$K"); do
  [ -s hifiasm_$p/bin$p.asm.bp.p_ctg.gfa ] && { echo "bin $p already assembled"; continue; }
  [ -s bin$p.fq.gz ] || { echo "bin $p: no reads, skipping"; continue; }
  mkdir -p hifiasm_$p
  ( echo "### hifiasm bin $p start $(date)"
    $HIFIASM -o hifiasm_$p/bin$p.asm -t $TH bin$p.fq.gz > hifiasm_$p/hifiasm.log 2>&1
    echo "### hifiasm bin $p done $(date) rc=$?" ) &
done
wait
for p in $(seq 1 "$K"); do
  f=hifiasm_$p/bin$p.asm.bp.p_ctg.gfa
  [ -s "$f" ] && awk -v p=$p '/^S/{n++; L+=length($3); if(length($3)>m) m=length($3)}
    END{printf "bin %s: %d contigs, %.0f Mb, longest %.1f Mb\n", p, n, L/1e6, m/1e6}' "$f"
done
echo "### ALL DONE $(date)"
