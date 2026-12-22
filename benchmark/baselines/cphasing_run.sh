#!/usr/bin/env bash
set -uo pipefail
ds=$1
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
SRC=$H/tools/cphasing_src
export PIXI_HOME=$H/tools/pixi
export PIXI_CACHE_DIR=$H/tools/pixi_cache
export RATTLER_CACHE_DIR=$H/tools/pixi_cache
export PATH=$H/tools/pixi/bin:$PATH
PY=${PYTHON:-python3}
GR=$(cd "$(dirname "$0")" && pwd)/grade_readgroup.py
T=${T:-16}

case $ds in
  sainfoin)  N=7:4;  K=4; TRUTH=$H/sainfoin_4x/work/reads_vs_truth4hap.paf ;;
  hypericum) N=8:4;  K=4; TRUTH=$H/hypericum_4x/work/reads_vs_truth4hap_fixed.paf ;;
  xjd)       N=8:4;  K=4; TRUTH=$H/msativa_4x_gt/truth/reads_hifi_vs_xjd_4hap.paf ;;
  banana)    N=11:3; K=3; TRUTH=$H/banana_3x/work/reads_vs_truth3hap.paf ;;
  potato)    N=12:4; K=4; TRUTH=$H/Assembly/Assembly/Potato/phasing/reads_hifi_vs_dev1_4hap.paf ;;
  *) echo "unknown dataset $ds"; exit 1 ;;
esac
R1=${2:-$(awk -F"\t" -v d=$ds 'NR>1 && $1==d{print $9}' $F/INPUTS.tsv)}
R2=${3:-$(awk -F"\t" -v d=$ds 'NR>1 && $1==d{print $10}' $F/INPUTS.tsv)}
HAPHIC=$F/baselines/$ds/haphic
D=$F/baselines/$ds/cphasing; mkdir -p $D; cd $D || exit 1
L=$D/CPHASING.log
say(){ echo "[$ds $(date '+%F %T')] $*" | tee -a $L; }
say "start  -n $N  K=$K  threads=$T"

[ -e backbone.fa ] || ln -sf $HAPHIC/backbone.fa backbone.fa
for f in backbone.fa "$TRUTH" "$HAPHIC/reads_on_backbone.paf"; do
  [ -s "$f" ] || { say "MISSING $f"; exit 1; }
done
HICARGS=()
IFS=',' read -ra A1 <<< "$R1"; IFS=',' read -ra A2 <<< "$R2"
[ "${#A1[@]}" -eq "${#A2[@]}" ] || { say "R1/R2 count mismatch"; exit 1; }
for i in "${!A1[@]}"; do
  [ -s "${A1[$i]}" ] || { say "MISSING ${A1[$i]}"; exit 1; }
  [ -s "${A2[$i]}" ] || { say "MISSING ${A2[$i]}"; exit 1; }
  HICARGS+=(-hic1 "${A1[$i]}" -hic2 "${A2[$i]}")
done
say "Hi-C runs: ${#A1[@]}  ($(du -Lch "${A1[@]}" "${A2[@]}" 2>/dev/null | tail -1 | cut -f1) total)"

say "activating the pixi env"
export LD_LIBRARY_PATH="$SRC/.pixi/envs/default/lib:${LD_LIBRARY_PATH:-}"
export PYTHONPATH="$SRC:${PYTHONPATH:-}"
unset PERL5LIB
pixi shell-hook --manifest-path $SRC/pixi.toml --no-install -e default > $D/.cphasing_env 2>>$L \
  || { say "shell-hook FAILED"; exit 1; }
. $D/.cphasing_env
export PATH=$SRC/bin:$PATH
command -v cphasing >/dev/null || { say "ABORT: cphasing not on PATH after activation"; exit 1; }
say "cphasing: $(cphasing --version 2>&1 | head -1)"

say "running pipeline (step 0 mapper does its own chromap alignment)"
if ! ls cphasing_output/3.hyperpartition/*.clusters.txt >/dev/null 2>&1; then
  nice -n 15 cphasing pipeline -f backbone.fa "${HICARGS[@]}" -t $T -n $N \
    > log_pipeline_out 2> log_pipeline_err
  say "pipeline rc=$?"
fi

CL=$(ls -1 cphasing_output/3.hyperpartition/*.clusters.txt 2>/dev/null | tail -1)
[ -s "$CL" ] || { say "ABORT: no clusters file; tail of stderr:"; tail -15 log_pipeline_err | tee -a $L; exit 1; }
NG=$(grep -vc '^#' $CL)
say "clusters: $CL   groups emitted: $NG   largest holds $(awk '!/^#/{if($2>m)m=$2}END{print m}' $CL) contigs"

say "grading"
awk '!/^#/{for(i=3;i<=NF;i++) print $i"\t"$1}' $CL | sort -u > ctg2grp.tsv
awk -F'\t' 'NR==FNR{g[$1]=$2; next} ($2 in g){print $1"\t"g[$2]}' \
  ctg2grp.tsv $HAPHIC/reads_on_backbone.paf | sort -u -k1,1 > assign.tsv
say "contigs placed: $(wc -l < ctg2grp.tsv)   reads assigned: $(wc -l < assign.tsv)"
$PY $GR $TRUTH assign.tsv $K > eval_cphasing.txt 2>&1
say "### GRADED"
tail -4 eval_cphasing.txt | tee -a $L
