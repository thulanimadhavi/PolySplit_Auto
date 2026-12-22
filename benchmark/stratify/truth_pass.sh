#!/bin/bash
set -euo pipefail
ds=$1; P=$2; paf=$3; out=$4
mkdir -p "$out"
nice -n 15 awk -F'\t' -v P="$P" -v OUT="$out" '
{
  r=$1; any[r]=1
  t=$6
  if (!match(t, /_[1-9][0-9]*$/)) next
  h = substr(t, RSTART+1) + 0
  if (h > P) next
  c = substr(t, 1, RSTART-1)
  chr[r]=1
  mq = $12 + 0
  if (!(r in B) || mq > B[r]) { B[r]=mq; C[r]=c; Hp[r]=h; M[r]=int(($8+$9)/2) }
}
END {
  tf = OUT "/truth_table.tsv"
  n20 = 0
  for (r in B) if (B[r] >= 20) { print r"\t"C[r]"\t"Hp[r]"\t"M[r] > tf; n20++ }
  na = 0; for (r in any) na++
  nc = 0; for (r in chr) nc++
  print "reads_with_any_alignment\t" na   > (OUT "/cov_paf.txt")
  print "reads_hit_chrhap_hap_le_P\t" nc  >> (OUT "/cov_paf.txt")
  print "reads_truth_mapq20\t" n20        >> (OUT "/cov_paf.txt")
}' "$paf"
echo "[$ds] done: $(wc -l < $out/truth_table.tsv) truth reads"
cat "$out/cov_paf.txt"
