#!/usr/bin/env bash
set -uo pipefail
ds=$1
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
B=$F/baselines
SRC=$H/tools/cphasing_src
export PIXI_HOME=$H/tools/pixi
export PIXI_CACHE_DIR=$H/tools/pixi_cache
export RATTLER_CACHE_DIR=$H/tools/pixi_cache
export PATH=$H/tools/pixi/bin:$PATH
PY=${PYTHON:-python3}
GR=$(cd "$(dirname "$0")" && pwd)/grade_readgroup.py
T=${T:-8}
case $ds in
  sainfoin)  K=4; TRUTH=$H/sainfoin_4x/work/reads_vs_truth4hap.paf ;;
  hypericum) K=4; TRUTH=$H/hypericum_4x/work/reads_vs_truth4hap_fixed.paf ;;
  xjd)       K=4; TRUTH=$H/msativa_4x_gt/truth/reads_hifi_vs_xjd_4hap.paf ;;
  banana)    K=3; TRUTH=$H/banana_3x/work/reads_vs_truth3hap.paf ;;
  potato)    K=4; TRUTH=$H/Assembly/Assembly/Potato/phasing/reads_hifi_vs_dev1_4hap.paf ;;
  *) echo "unknown dataset $ds"; exit 1 ;;
esac
O=$B/$ds/cphasing/cphasing_output
PAF=$B/$ds/haphic/reads_on_backbone.paf
GFA=$F/$ds/work_uniform/$ds.u.bp.p_utg.noseq.gfa
D=$B/$ds/cphasing_rescue; mkdir -p $D; cd $D || exit 1
L=$D/RESCUE.log
say(){ echo "[$ds $(date '+%F %T')] $*" | tee -a $L; }
for f in $O/input.pairs.pqs $O/backbone.contigsizes $O/3.hyperpartition/output.clusters.txt $O/3.hyperpartition/backbone.allele.table $PAF $GFA $TRUTH; do
  [ -e "$f" ] || { say "MISSING $f"; exit 1; }
done
export LD_LIBRARY_PATH="$SRC/.pixi/envs/default/lib:${LD_LIBRARY_PATH:-}"
export PYTHONPATH="$SRC:${PYTHONPATH:-}"
unset PERL5LIB
pixi shell-hook --manifest-path $SRC/pixi.toml --no-install -e default > $D/.cphasing_env 2>>$L || { say "shell-hook FAILED"; exit 1; }
. $D/.cphasing_env
export PATH=$SRC/bin:$PATH
say "start K=$K $(cphasing --version 2>&1 | head -1)"
\cp -pf $O/3.hyperpartition/output.clusters.txt output.clusters.txt
nice -n 15 cphasing collapse from-gfa $GFA > log_fromgfa 2>&1
say "from-gfa rc=$?  collapsed unitigs: $(wc -l < contigs.collapsed.contig.list)"
nice -n 15 cphasing collapse rescue $O/input.pairs.pqs $O/backbone.contigsizes output.clusters.txt contigs.collapsed.contig.list \
  -n $K -at $O/3.hyperpartition/backbone.allele.table -mw 2.0 -q 1 -mcw 20.0 -mc 25 -as 0.85 -t $T --pairs > log_rescue 2>&1
say "rescue rc=$?  $(grep -A1 'Rescued' log_rescue | tr -s ' ' | tr '\n' ' ' | cut -c1-200)"
[ -s collapsed.rescue.clusters.txt ] || { say "ABORT: no rescued clusters"; exit 1; }
awk 'NR==FNR{if(!/^#/){for(i=3;i<=NF;i++) s[$1" "$i]=1}; next}
     /^#/{next} {printf "%s", $0; for(i=3;i<=NF;i++) h[$1" "$i]=1; print ""}' collapsed.rescue.clusters.txt output.clusters.txt > union.tmp
awk 'NR==FNR{if(!/^#/){for(i=3;i<=NF;i++) o[$1" "$i]=1}; next}
     !/^#/{for(i=3;i<=NF;i++) if(!(($1" "$i) in o)) print $1"\t"$i}' output.clusters.txt collapsed.rescue.clusters.txt > added.tsv
awk -F'\t' 'NR==FNR{a[$1]=a[$1]" "$2; next} {print $0 a[$1]}' added.tsv FS=' ' union.tmp > union.clusters.txt
\rm -f union.tmp
say "placements added by rescue: $(wc -l < added.tsv)"
for v in collapsed.rescue union; do
  python3 $B/cphasing_rescue_split.py $v.clusters.txt $PAF assign_$v.tsv
  $PY $GR $TRUTH assign_$v.tsv $K > eval_$v.txt 2>&1
  say "$v: unitigs $(awk '!/^#/{for(i=3;i<=NF;i++) print $i}' $v.clusters.txt | sort -u | wc -l)  reads $(wc -l < assign_$v.tsv)  $(tail -1 eval_$v.txt)"
done
say "original: $(tail -1 $B/$ds/cphasing/eval_cphasing.txt)"
say "### done"
