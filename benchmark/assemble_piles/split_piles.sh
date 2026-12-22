#!/usr/bin/env bash
set -euo pipefail
RUN=$1; FQ=$2; OUT=$3; K=${4:-4}
mkdir -p "$OUT"; cd "$OUT"
if [ -f .split_done ]; then echo "### split already done in $OUT"; exit 0; fi
rm -f bin*.fq.gz
echo "### splitting into $K bins $(date)"
zcat -f $FQ | awk -v map="$RUN/read_bin_assembly.tsv" -v K="$K" '
  BEGIN{ while((getline line < map) > 0){ split(line, f, "\t"); p[f[1]] = f[2] }
         for(k=1;k<=K;k++) out[k] = "pigz -1 -p 3 > bin" k ".fq.gz" }
  { h=$0; getline s; getline plus; getline q
    split(h, a, " "); name=substr(a[1],2); k=p[name]
    if(k != "" && k+0 >= 1 && k+0 <= K) { print h"\n"s"\n"plus"\n"q | out[k]; n[k]++ } else { skipped++ } }
  END{ for(k=1;k<=K;k++) printf "bin %d: %d reads\n", k, n[k] > "/dev/stderr"
       printf "no bin: %d reads\n", skipped > "/dev/stderr" }' 2> split.log
touch .split_done
echo "### split done $(date)"; cat split.log
