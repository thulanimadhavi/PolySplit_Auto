#!/usr/bin/env bash
set -uo pipefail
H=${BENCH_ROOT:?folder that holds the data folders and final_benchmark}
F=$H/final_benchmark
SRC=$H/tools/cphasing_src
export PIXI_HOME=$H/tools/pixi PIXI_CACHE_DIR=$H/tools/pixi_cache RATTLER_CACHE_DIR=$H/tools/pixi_cache
export PATH=$H/tools/pixi/bin:$PATH
T=${1:-16}
R1=$ALBVR2_DATA/Bv_Hic_D7_D8_r1.fastq.gz
R2=$ALBVR2_DATA/Bv_Hic_D7_D8_r2.fastq.gz
D=$F/baselines/albvr2/cphasing; mkdir -p $D; cd $D || exit 1
L=$D/CPHASING.log
say(){ echo "[albvr2 $(date '+%F %T')] $*" >> $L; }
say "start on $(hostname)  -n 8:4  threads=$T"
[ -e backbone.fa ] || ln -sf $F/baselines/albvr2/haphic/backbone.fa backbone.fa
for f in backbone.fa "$R1" "$R2"; do [ -s "$f" ] || { say "MISSING $f"; exit 1; }; done
export LD_LIBRARY_PATH="$SRC/.pixi/envs/default/lib:${LD_LIBRARY_PATH:-}"
export PYTHONPATH="$SRC:${PYTHONPATH:-}"
unset PERL5LIB
pixi shell-hook --manifest-path $SRC/pixi.toml --no-install -e default > $D/.cphasing_env 2>>$L || { say "shell-hook FAILED"; exit 1; }
. $D/.cphasing_env
export PATH=$SRC/bin:$PATH
command -v cphasing >/dev/null || { say "ABORT: cphasing not on PATH"; exit 1; }
say "cphasing: $(cphasing --version 2>&1 | head -1)"
nice -n 15 cphasing pipeline -f backbone.fa -hic1 "$R1" -hic2 "$R2" -t $T -n 8:4 > log_pipeline_out 2> log_pipeline_err
say "pipeline rc=$?"
CL=$(ls -1 cphasing_output/3.hyperpartition/*.clusters.txt 2>/dev/null | tail -1)
[ -s "$CL" ] || { say "NO CLUSTERS FILE"; tail -15 log_pipeline_err >> $L; exit 1; }
say "clusters: $CL  groups: $(grep -vc '^#' $CL)"
say "### DONE"
