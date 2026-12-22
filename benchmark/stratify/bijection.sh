#!/bin/bash
set -u
A=$(cd "$(dirname "$0")/../assemble_piles" && pwd)
S=$A/scaffold_accuracy
SP=${TMPDIR:-/tmp}
out=${1:-BIJECTION.txt}
{
echo "Global bijection, final seeded assemblies"
echo
printf "%-10s %6s %5s %8s %7s %10s %11s %9s %9s\n" dataset ploidy nchr groups slots distinct bijection dup_slots unmapped
while read -r ds P NCHR; do
  dir=""
  for cand in $A/$ds $A/${ds}_sel; do
    [ -s "$cand/scaffold/seedctl_1/build/scaffolds.agp" ] && dir=$cand && break
  done
  [ -n "$dir" ] || { echo "  [$ds] no seeded AGP found" >&2; continue; }
  miss=0
  for p in $(seq 1 $P); do
    [ -s "$S/$(basename $dir)_p${p}.ctg2chr" ] || miss=$((miss+1))
  done
  if [ "$miss" -gt 0 ]; then
    printf "%-10s %6s %5s %8s %7s %10s %11s %9s %9s\n" "$ds" "$P" "$NCHR" "-" "$((NCHR*P))" "-" "-" "-" "-"
    echo "  [$ds] REFUSED: $miss of $P bin truth maps missing, a partial row would look valid" >&2
    continue
  fi
  : > $SP/bij_$ds.tsv; : > $SP/unmapped_$ds.tsv
  for p in $(seq 1 $P); do
    agp=$dir/scaffold/seedctl_$p/build/scaffolds.agp
    m=$S/$(basename $dir)_p${p}.ctg2chr
    [ -s "$agp" ] && [ -s "$m" ] || { echo "  [$ds bin$p] missing agp or ctg2chr" >&2; continue; }
    awk -v P=$p -v M="$m" 'BEGIN{FS=OFS="\t"; while((getline l < M)>0){split(l,a,"\t"); C[a[1]]=a[2]}}
      $5=="W" && $1 ~ /^group/ { c=$6; if(!(c in C)) next; G[$1 SUBSEP C[c]] += ($8-$7+1); T[$1] += ($8-$7+1) }
      END{ for(k in G){split(k,a,SUBSEP); if(G[k]>b[a[1]]){b[a[1]]=G[k]; w[a[1]]=a[2]}}
           for(g in T) printf "%s\t%s\t%s\t%d\t%.1f\n", P, g, w[g], T[g], 100*b[g]/T[g] }' "$agp" >> $SP/bij_$ds.tsv
    awk -v M="$m" 'BEGIN{FS="\t"; while((getline l < M)>0){split(l,a,"\t"); C[a[1]]=1}}
      $5=="W" && $1 ~ /^group/ { bp=$8-$7+1; tb+=bp; if(!($6 in C)) ub+=bp }
      END{ printf "%d\t%d\n", ub+0, tb+0 }' "$agp" >> $SP/unmapped_$ds.tsv
  done
  f=$SP/bij_$ds.tsv; ng=$(wc -l < $f); slots=$((NCHR*P))
  nd=$(cut -f3 $f | sort -u | wc -l); ndup=$(cut -f3 $f | sort | uniq -d | wc -l)
  um=$(awk -F'\t' '{u+=$1; t+=$2} END{ if(t) printf "%.1f%%", 100*u/t; else printf "?" }' $SP/unmapped_$ds.tsv)
  printf "%-10s %6s %5s %8s %7s %10s %10s%% %9s %9s\n" "$ds" "$P" "$NCHR" "$ng" "$slots" "$nd" \
    "$(awk -v a=$nd -v b=$slots 'BEGIN{printf "%.1f", 100*a/b}')" "$ndup" "$um"
  cp $f ${ds}_bijection_detail.tsv
done <<'DS'
sainfoin 4 7
banana 3 11
hypericum 4 8
xjd 4 8
potato 4 12
DS
echo
echo "distinct  = truth chromosome-haplotypes claimed by at least one scaffold group"
echo "slots     = nchr x ploidy, what a perfect separation would claim exactly once"
echo "dup_slots = truth haplotypes claimed by two or more groups; each duplicate means another"
echo "            haplotype went unclaimed"
echo "groups    = scaffold groups actually produced; quote it with the bijection, since a dataset"
echo "            that emits fewer groups than slots cannot reach 100% by construction"
echo
echo "unmapped  = share of scaffolded bp whose contig is absent from the contig->truth map and was"
echo "            therefore skipped. Anything above 0.0% invalidates the row: that is exactly how"
echo "            the first potato pass produced a bogus 29 of 48."
echo
echo "Per-group detail: <dataset>_bijection_detail.tsv (bin, group, majority_truth_hap, bp, purity%)"
} | tee $out
