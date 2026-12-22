#!/bin/bash
set -euo pipefail
P=$1; paf=$2; out=$3
nice -n 15 awk -F'\t' -v P="$P" -v OUT="$out" '
{
  r=$1; t=$6
  if (!match(t, /_[1-9][0-9]*$/)) next
  h = substr(t, RSTART+1) + 0
  if (h > P) next
  c = substr(t, 1, RSTART-1)
  mq = $12 + 0
  if (!(r in B) || mq > B[r]) { B[r]=mq; C[r]=c; Hp[r]=h; M[r]=int(($8+$9)/2) }
}
END {
  for (r in B) {
    if (B[r] >= 1)  print r"\t"C[r]"\t"Hp[r]"\t"M[r] > (OUT "/truth_table_mq1.tsv")
    if (B[r] >= 60) print r"\t"C[r]"\t"Hp[r]"\t"M[r] > (OUT "/truth_table_mq60.tsv")
  }
}' "$paf"
