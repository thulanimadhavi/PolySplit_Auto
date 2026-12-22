#!/usr/bin/env bash
set -uo pipefail
F=$BENCH_ROOT/final_benchmark
OUT=$F/READ_STATS.tsv
L=$F/READSTATS.log
[ -s "$OUT" ] || printf "dataset\ttype\treads\tbases\tmean_bp\tN50_bp\tmax_bp\n" > "$OUT"
echo "### start $(date '+%F %T')" >> "$L"
stat_files(){ # ds type files...
  ds=$1; ty=$2; shift 2
  grep -qP "^$ds\t$ty\t" "$OUT" 2>/dev/null && { echo "[$ds $ty] already" >> "$L"; return; }
  echo "### $ds $ty start $(date '+%F %T')" >> "$L"
  for f in "$@"; do [ -s "$f" ] || { echo "[$ds $ty] missing $f" >> "$L"; return; }; done
  zcat -f "$@" 2>/dev/null | gawk -v D="$ds" -v T="$ty" '
    NR%4==2{ n++; L[n]=length($0); s+=length($0) }
    END{ if(n==0){ print "NO READS" > "/dev/stderr"; exit 1 }
      asort(L); half=s/2; c=0;
      for(i=n;i>=1;i--){ c+=L[i]; if(c>=half){ n50=L[i]; break } }
      printf "%s\t%s\t%d\t%d\t%.0f\t%d\t%d\n", D,T,n,s,s/n,n50,L[n] }' >> "$OUT"
  echo "### $ds $ty done $(date '+%F %T')  $(tail -1 "$OUT")" >> "$L"
}
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
while IFS=$'\t' read -r ds ploidy ph pe hc pm hifi ont r1 r2; do
  [ "$ds" = "dataset" ] && continue
  [ "$ds" = "albvr2" ] && continue
  [ -n "$hifi" ] && [ "$hifi" != "-" ] && stat_files "$ds" HiFi $hifi
done < "$F/INPUTS.tsv"
stat_files xjd    ONT $H/msativa_4x_gt/xjd_ont/SRR9026575_1.fastq.gz $H/msativa_4x_gt/xjd_ont/SRR9026576_1.fastq.gz
stat_files banana ONT $H/banana_3x/raw/ont/SRR24235288_ont.fastq.gz
echo "### ALL DONE $(date '+%F %T')" >> "$L"
