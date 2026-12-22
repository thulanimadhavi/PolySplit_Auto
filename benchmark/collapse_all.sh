#!/usr/bin/env bash
set -uo pipefail
F=$BENCH_ROOT/final_benchmark
HIFIASM=$BENCH_ROOT/tools/hifiasm-0.19.8/hifiasm
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
T=${T:-30}

TABLE="
banana    3 69 $H/banana_3x/raw/hifi/SRR24235289_hifi.fastq.gz
potato    4 24 $H/phap_desiree/run/desiree.hifi.fastq.gz
sainfoin  4 52 $H/sainfoin_4x/raw/hifi/SRR35106268_hifi.fastq.gz
xjd       4 22 $H/msativa_4x_gt/SRR11285798_subreads.fastq.gz
hypericum 4 30 $H/hypericum_4x/work/hifi.fq.gz
albvr2    4 39 $ALBVR2_DATA/AlBVR2_revio_hifi_reads.fq
"

run_one(){
  ds=$1; ploidy=$2; peakhet=$3; reads=$4
  hom=$(( ploidy * peakhet ))
  pm=$(awk -v h=$hom 'BEGIN{printf "%d", int(0.8*h+0.5)}')
  if [ ! -s "$reads" ]; then echo "[$ds] SKIP: reads not reachable: $reads"; return 2; fi
  d=$F/$ds/work_uniform; mkdir -p "$d" "$F/$ds/logs"
  cd "$d" || return 1
  if [ -s "$ds.u.bp.p_ctg.gfa" ]; then echo "[$ds] already done"; return 0; fi
  echo "[$ds] start $(date '+%F %T')  n-hap $ploidy  hom-cov $hom  purge-max $pm  t $T"
  nice -n 5 "$HIFIASM" -o "$ds.u" -t "$T" \
      --n-hap "$ploidy" --hom-cov "$hom" -l 3 --purge-max "$pm" -s 0.40 \
      "$reads" 2> "$F/$ds/logs/collapse_uniform.log"
  rc=$?
  [ $rc -ne 0 ] && { echo "[$ds] FAILED rc=$rc"; return 1; }
  for g in "$ds.u.bp.p_ctg" "$ds.u.bp.p_utg"; do
    [ -s "$g.gfa" ] || continue
    [ -s "$g.fa" ]       || awk '$1=="S"{print ">"$2"\n"$3}' "$g.gfa" > "$g.fa"
    [ -s "$g.noseq.gfa" ] || awk 'BEGIN{FS=OFS="\t"} $1=="S"{$3="*";print;next}{print}' "$g.gfa" > "$g.noseq.gfa"
  done
  awk '/^>/{c++;next}{n+=length($0)}END{printf "[%s] backbone %.2f Gb / %d contigs\n","'$ds'",n/1e9,c}' "$ds.u.bp.p_ctg.fa"
  echo "[$ds] done $(date '+%F %T')"
}

case "${1:-all}" in
  one) shift; echo "$TABLE" | awk -v d="$1" '$1==d{print}' | while read a b c e; do run_one "$a" "$b" "$c" "$e"; done ;;
  *)   echo "$TABLE" | grep -v '^$' | while read a b c e; do run_one "$a" "$b" "$c" "$e"; done ;;
esac
