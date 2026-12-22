#!/usr/bin/env bash
ST=$BENCH_ROOT/final_benchmark/stratify; cd $ST
bash v7hyb_quick.sh
for ds in sainfoin banana hypericum xjd potato; do bash v7hyb_abl.sh $ds; done
for ds in sainfoin banana hypericum xjd potato; do bash v7sweep_seeds.sh $ds; done
echo "### SEED SWEEP ALL DONE $(date '+%F %T')" >> logs_v7hyb_paper.log
for ds in sainfoin banana hypericum xjd potato; do bash v7hyb_nohic.sh $ds & done
( for ds in banana sainfoin hypericum; do bash v7sweep_anneal.sh $ds; done ) &
bash v7sweep_anneal.sh xjd &
bash v7sweep_anneal.sh potato &
wait
echo "### V7HYB ALL DONE $(date '+%F %T')" >> logs_v7hyb_paper.log
