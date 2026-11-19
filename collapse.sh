#!/usr/bin/env bash
# PolySplit-Auto stage 0: one hifiasm run that produces both pipeline inputs,
# the unitig graph (p_utg) and the collapsed backbone (p_ctg).
# usage: PLOIDY=4 PEAK_HET=39 ./collapse.sh <out_prefix> <hifi reads...>
set -uo pipefail
: "${PLOIDY:?ploidy, e.g. 4}"
: "${PEAK_HET:?coverage of ONE haplotype, as estimated by a defaults hifiasm pass}"
HIFIASM=${HIFIASM:-hifiasm}
T=${THREADS:-32}
out=$1; shift
[ $# -ge 1 ] || { echo "no reads given"; exit 1; }

hom=$(( PLOIDY * PEAK_HET ))
pm=$(awk -v h=$hom 'BEGIN{printf "%d", int(0.8*h+0.5)}')
echo "### collapse $out  n-hap $PLOIDY  hom-cov $hom  purge-max $pm  $(date '+%F %T')"

# HiFi only: the collapse must not phase, Hi-C and ONT enter later
$HIFIASM -o "$out.u" -t "$T" \
  --n-hap "$PLOIDY" --hom-cov "$hom" -l 3 --purge-max "$pm" -s 0.40 \
  "$@" 2> "$out.collapse.log"
rc=$?
[ $rc -ne 0 ] && { echo "hifiasm failed rc=$rc, see $out.collapse.log"; exit 1; }

for g in "$out.u.bp.p_ctg" "$out.u.bp.p_utg"; do
  [ -s "$g.gfa" ] || continue
  [ -s "$g.fa" ]        || awk '$1=="S"{print ">"$2"\n"$3}' "$g.gfa" > "$g.fa"
  [ -s "$g.noseq.gfa" ] || awk 'BEGIN{FS=OFS="\t"} $1=="S"{$3="*";print;next}{print}' "$g.gfa" > "$g.noseq.gfa"
done
awk '/^>/{c++;next}{n+=length($0)}END{printf "backbone %.2f Gb in %d contigs\n", n/1e9, c}' "$out.u.bp.p_ctg.fa"
echo "### done $(date '+%F %T')"
echo "  UTG_GFA=$out.u.bp.p_utg.gfa"
echo "  BACKBONE=$out.u.bp.p_ctg.fa"
