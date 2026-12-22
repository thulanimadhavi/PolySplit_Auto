#!/bin/bash
set -u
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
B=$BENCH_ROOT/final_benchmark/baselines
F=$BENCH_ROOT/final_benchmark
SC=${TMPDIR:-/tmp}

e () { [ -n "${1:-}" ] || return 0; date -d "$1" +%s 2>/dev/null; }
fmt () { awk -v s="${1:-}" 'BEGIN{ if(s=="-"||s==""||s+0!=s||s+0<0){print "n/a"; exit} h=int(s/3600); m=int((s%3600)/60); printf "%dh%02dm", h, m }'; }
sub () { [ -n "${1:-}" ] && [ -n "${2:-}" ] && echo $(( $1 - $2 )) || echo -; }

ours () {
  ds=$1; L=$F/$ds/logs/pipeline.log
  g () { grep -m1 "$1" "$L" | grep -oE '[A-Z][a-z]{2} [0-9]{1,2} [A-Z][a-z]{2} [0-9]{4} [0-9:]{8} [AP]M' | head -1; }
  t0=$(e "$(g '^### PolySplit-Auto v6 start')"); t5=$(e "$(g '^\[5\] building pieces')"); t9=$(e "$(g '^\[9\] grading')")
  echo -e "$ds\tours\t$(sub "$t9" "$t5")\t$(sub "$t9" "$t0")\tnothing reused"
}
haphic () {
  ds=$1; L=$B/$ds/haphic/run.log
  g () { grep -m1 -F "$1" "$L" | sed -E 's/^\[[^ ]+ [^ ]+ ([0-9-]+ [0-9:]+)\].*/\1/'; }
  t0=$(e "$(g 'bwa index')"); tp=$(e "$(g 'haphic pipeline')")
  td=$(e "$(g 'done, scaffolds.agp present')"); tr=$(e "$(g 'building read -> group')")
  echo -e "$ds\thaphic\t$(sub "$td" "$tp")\t$(sub "$tr" "$t0")\tnothing reused"
}
gphase () {
  ds=$1; L=$B/$ds/gphase/run.log
  g () { grep -m1 -F "$1" "$L" | sed -E 's/^\[[^ ]+ [^ ]+ ([0-9-]+ [0-9:]+)\].*/\1/'; }
  t0=$(e "$(g 'chromap index')"); tp=$(e "$(g 'gphase pipeline')")
  td=$(e "$(tail -1 "$L" | sed -E 's/^\[[^ ]+ [^ ]+ ([0-9-]+ [0-9:]+)\].*/\1/')")
  echo -e "$ds\tgphase\t$(sub "$td" "$tp")\t$(sub "$td" "$t0")\tnothing reused"
}
stamp () { grep -m1 -F "$2" "$B/$1/haphic/run.log" | sed -E 's/^\[[^ ]+ [^ ]+ ([0-9-]+ [0-9:]+)\].*/\1/'; }
hicaln  () { echo $(( $(e "$(stamp "$1" 'haphic pipeline')") - $(e "$(stamp "$1" 'bwa index')") )); }
readaln () { echo $(( $(e "$(stamp "$1" 'building read -> group')") - $(e "$(stamp "$1" 'mapping HiFi reads to the backbone')") )); }

phap () {
  ds=$1; L=$B/$ds/phap/PHAP.log; tag=$ds; partial=
  if [ "$ds" = potato ]; then
    L=$H/phap_desiree/run_base24/POTATO_BASE24.log; tag=potato24; partial=1
  fi
  [ -s "$L" ] || { echo -e "$ds\tphap\t-\t-\tnot run"; return; }
  S=$(grep -nE "^\[$tag [0-9-]{10} [0-9:]{8}\] start " "$L" | tail -1 | cut -d: -f1)
  M=$SC/phap_$ds.last; tail -n +"${S:-1}" "$L" > "$M"
  g () { grep -m1 -F "$1" "$M" | sed -E 's/^\[[^ ]+ ([0-9-]+ [0-9:]+)\].*/\1/'; }
  t0=$(e "$(g '] start ')"); td=$(e "$(g '### PHAP DONE')")
  c0=$(e "$(g 'STEP 5: cluster')"); c1=$(e "$(g 'cluster rc=0')")
  b1=$(e "$(g 'bams ready')"); p1=$(e "$(g 'phase_reads rc=0')")
  [ -n "${b1:-}" ] || b1=$(e "$(g 'STEP 6')")
  w0=$(e "$(g 'STEP 0: ONT')"); w1=$(e "$(g 'ONT ready')")
  wait=0; [ -n "${w0:-}" ] && [ -n "${w1:-}" ] && wait=$((w1-w0))
  core=-; [ -n "${c0:-}" ] && [ -n "${p1:-}" ] && core=$(( (c1-c0) + (p1-b1) ))
  hic=$(hicaln "$ds")
  tot=-;  [ -n "${t0:-}" ] && [ -n "${td:-}" ] && tot=$(( td-t0-wait+hic ))
  note="+$(fmt $hic) reused Hi-C alignment; ${wait}s ONT wait excluded"
  if [ -n "$partial" ]; then tot=-; note="core only: the log is a resume from STEP 5"; fi
  echo -e "$ds\tphap\t$core\t$tot\t$note"
}
allhic () {
  ds=$1
  for R in $B/$ds/allhic/run $B/$ds/allhic; do [ -f "$R/HiC.filtered.pairs.txt" ] && break; done
  x0=$(e "$(grep -m1 -F "$ds: extracting" $B/ALLHIC_EXTRACT.log | sed -E 's/^\[extract ([0-9-]+ [0-9:]+)\].*/\1/')")
  x1=$(e "$(grep -m1 -F "$ds: OK"         $B/ALLHIC_EXTRACT.log | sed -E 's/^\[extract ([0-9-]+ [0-9:]+)\].*/\1/')")
  p0=$(stat -c %Y "$R/HiC.filtered.pairs.txt" 2>/dev/null)
  p1=$(stat -c %Y $R/HiC.filtered.counts_RE.*g*.txt 2>/dev/null | sort -n | tail -1)
  core=$(sub "$p1" "$p0"); ex=$(sub "$x1" "$x0")
  hic=$(hicaln "$ds"); rd=$(readaln "$ds")
  tot=-; [ "$core" != "-" ] && [ "$ex" != "-" ] && tot=$((core+ex+hic+rd))
  echo -e "$ds\tallhic\t$core\t$tot\t+$(fmt $hic) Hi-C +$(fmt $rd) read alignment, both reused"
}

printf "%-10s %-8s %10s %10s   %s\n" dataset method core total notes
for ds in sainfoin banana xjd potato hypericum; do
  { ours $ds; haphic $ds; gphase $ds; phap $ds; allhic $ds; } \
  | while IFS=$'\t' read -r d m c t n; do
      printf "%-10s %-8s %10s %10s   %s\n" "$d" "$m" "$(fmt "$c")" "$(fmt "$t")" "$n"
    done
  echo
done
