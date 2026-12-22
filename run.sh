#!/usr/bin/env bash
set -uo pipefail

export PYTHONHASHSEED=0

export LF_SC_LOW=${LF_SC_LOW:-1}
export LF_LOWNB=${LF_LOWNB:-2}
export LF_SC_MINLEN=${LF_SC_MINLEN:-20000}

export LF_BREAK=${LF_BREAK:-1}
export LF_BREAK_SCORE=${LF_BREAK_SCORE:-2.5}
export LF_BREAK_MINLEN=${LF_BREAK_MINLEN:-10e6}
export LF_GRPFR=${LF_GRPFR:-0.5}
export LF_GRPATTACH=${LF_GRPATTACH:-1}
export LF_ALIGN=${LF_ALIGN:-1}
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/config.sh"
mkdir -p "$WORK"; cd "$WORK"
check_stage() {   # check_stage <label> <file> <pipestatus...>
  local label=$1 file=$2; shift 2
  local i=0 st
  for st in "$@"; do
    if [ "$st" -ne 0 ]; then
      echo "[$label] ERROR: pipeline member $i exited $st. Removing $file so a re-run retries it." >&2
      rm -f "$file"; exit 1
    fi
    i=$((i+1))
  done
  local n; n=$(grep -vc '^unitig' "$file" 2>/dev/null); [ -z "$n" ] && n=0
  if [ "$n" -lt 1 ]; then
    echo "[$label] ERROR: $file has no data lines. Removing it so a re-run retries it." >&2
    rm -f "$file"; exit 1
  fi
}
echo "### PolySplit-Auto v7 start $(date) ###  WORK=$WORK  K=$K"
# 0) unitig sequences and links
[ -s rutg.fa ] || { echo "[0] extracting unitig fasta"; awk '/^S/{print ">"$2"\n"$3}' "$RUTG_GFA" > rutg.fa; }
if [ -n "$RUTG_NOSEQ" ] && [ -s "$RUTG_NOSEQ" ]; then LINKS="$RUTG_NOSEQ"
else
  [ -s rutg.links.gfa ] || awk 'BEGIN{FS=OFS="\t"} /^S/{$3="*"; print} /^L/{print}' "$RUTG_GFA" > rutg.links.gfa
  LINKS=rutg.links.gfa
fi
echo "[0] segments: $(grep -c '^>' rutg.fa)   links file: $LINKS"

# 1) recruit reads to unitigs
if [ ! -s read_seg.tsv ]; then
  echo "[1] recruiting reads -> unitigs $(date)"
  $MINIMAP2 -x map-hifi -t $THREADS --secondary=no rutg.fa $READS 2>recruit.log \
    | awk -F'\t' '{if($10+0>b[$1]){b[$1]=$10; s[$1]=$6}} END{for(r in s) print r"\t"s[r]}' > read_seg.tsv
  check_stage 1 read_seg.tsv "${PIPESTATUS[@]}"
fi
echo "[1] reads recruited: $(wc -l < read_seg.tsv)"

# 2) place unitigs on the primary contigs
if [ ! -s rutg_bb.paf ]; then
  echo "[2] placing unitigs on the primary contigs $(date)"
  $MINIMAP2 -x asm10 -t $THREADS --secondary=yes -N $SEC_N -p $SEC_P --cs -I 12G "$BACKBONE" rutg.fa 2>mm_bb.log > rutg_bb.paf
  check_stage 2 rutg_bb.paf "${PIPESTATUS[@]}"
fi
[ -s rutg_on_backbone.tsv ] || awk -F'\t' '{print $1"\t"$6"\t"$8"\t"$9"\t"$10}' rutg_bb.paf > rutg_on_backbone.tsv

# 3) Hi-C contacts between unitigs
if [ ! -s hic_utg_pairs.tsv ]; then
  { [ -n "$HIC_BAM" ] && [ -s "$HIC_BAM" ]; } || { [ -n "$HIC_R1" ] && [ -s "$HIC_R1" ]; } \
    || { echo "[3] ERROR: Hi-C data are required; set HIC_BAM or HIC_R1/HIC_R2" >&2; exit 1; }
  bash "$HERE/bin/hic_contacts.sh" || { echo "[3] ERROR: Hi-C contact extraction failed" >&2; rm -f hic_utg_pairs.tsv; exit 1; }
  check_stage 3 hic_utg_pairs.tsv 0
fi

# 4) haploid read depth
if [ -z "$ONEX" ]; then ONEX=$($PY "$HERE/bin/depth_fit.py" "$LINKS" $K 2> depth_fit.log) || { cat depth_fit.log; exit 1; }; fi
echo "[4] 1x read depth = $ONEX"; grep -h 'ML ladder' depth_fit.log 2>/dev/null

# 5) paths
echo "[5] building paths $(date)"
$PY "$HERE/bin/lf_pieces.py" "$LINKS" pieces.tsv $ONEX unambig ${LF_EXTRA:-} || exit 1

# 6) chromosome groups, weights and annealing
echo "[6] haplotype labelling $(date)"
export LF_WORK="$WORK"; export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
[ -s rutg_on_backbone.orig.tsv ] && cp -f rutg_on_backbone.orig.tsv rutg_on_backbone.tsv
if [ "$LF_BREAK" = 1 ]; then
  [ -s rutg_on_backbone.orig.tsv ] || cp rutg_on_backbone.tsv rutg_on_backbone.orig.tsv
  : > breaks.tsv; : > log_break.txt
  for pass in 1 2 3 4 5; do
    LF_NCHROM="${LF_NCHROM:-}" $PY "$HERE/bin/lf_chrom_groups.py" > log_cg_break.txt 2>&1 || { echo "[6] chromosome groups FAILED"; exit 1; }
    $PY "$HERE/bin/lf_break.py" >> log_break.txt 2>&1 || { echo "[6] contig breaking FAILED"; tail -3 log_break.txt; exit 1; }
    tail -1 log_break.txt | grep -q '^cuts 0 ' && break
    mv -f rutg_on_backbone.broken.tsv rutg_on_backbone.tsv
  done
  rm -f rutg_on_backbone.broken.tsv
  echo "[6] contig breaking: $(wc -l < breaks.tsv) cuts (breaks.tsv)"
fi
cp pieces.tsv seg_bin.tsv   # lf_prep.py reads seg_bin.tsv; stage 7 overwrites it with named pieces
$PY "$HERE/bin/lf_prep.py" > log_prep.txt 2>&1 || { echo "[6] prep FAILED"; tail -3 log_prep.txt; exit 1; }
$PY "$HERE/bin/lf_contacts.py" > log_contacts.txt 2>&1 || { echo "[6] contacts FAILED"; tail -3 log_contacts.txt; exit 1; }
LF_NCHROM="${LF_NCHROM:-}" $PY "$HERE/bin/lf_chrom_groups.py" > log_cg.txt 2>&1 || { echo "[6] chromosome groups FAILED"; exit 1; }
grep -h '^WARNING' log_cg.txt || true
$PY "$HERE/bin/lf_build_w_loci.py" --out Mloc > log_build.txt 2>&1 || { echo "[6] coupling FAILED"; tail -3 log_build.txt; exit 1; }
LAM=$(cat Mloc_lam.txt); echo "[6] $(grep -c '^  grp' log_cg.txt) groups listed; cannot-link weight lambda $LAM"
$PY "$HERE/bin/lf_anneal4.py" --M Mloc --K $K --lam $LAM --mu 0.0 --restarts $LF_RESTARTS --sweeps 60 --frame none --seed $LF_SEED --out arm_none > log_anneal.txt 2>&1 \
  || { echo "[6] anneal FAILED"; tail -3 log_anneal.txt; exit 1; }

# 6b) eleven solutions, one selected
if [ "${LF_SEEDS:-1}" -gt 1 ]; then
  echo "[6b] $([ "${LF_SELECT:-1}" = 1 ] && echo selection || echo consensus) over $LF_SEEDS seeds $(date)"
  CNS_IN="arm_none.tsv"
  for s in $(seq 2 "$LF_SEEDS"); do
    if [ ! -s "arm_seed$s.tsv" ]; then
      $PY "$HERE/bin/lf_anneal4.py" --M Mloc --K $K --lam $LAM --mu 0.0 --restarts $LF_RESTARTS --sweeps 60 \
        --frame none --seed $s --out arm_seed$s > log_anneal_seed$s.txt 2>&1 \
        || { echo "[6b] seed $s FAILED"; tail -3 log_anneal_seed$s.txt; exit 1; }
    fi
    CNS_IN="$CNS_IN arm_seed$s.tsv"
  done
  cp arm_none.tsv arm_singleseed.tsv
  cp arm_none.pkl arm_singleseed.pkl 2>/dev/null || true
  if [ "${LF_SELECT:-1}" = 1 ]; then
    $PY "$HERE/bin/select_seed.py" --lam $LAM --K $K --write arm_selected \
      arm_singleseed $(for s in $(seq 2 "$LF_SEEDS"); do echo -n "arm_seed$s "; done) > log_select.txt 2>&1 \
      || { echo "[6b] seed selection FAILED"; tail -3 log_select.txt; exit 1; }
    cp arm_selected.tsv arm_none.tsv
    cp arm_selected.pkl arm_none.pkl 2>/dev/null || true
    echo "[6b] selected labelling in arm_none.tsv ($(grep -oE 'selected: \S+' log_select.txt | tail -1), single-seed kept as arm_singleseed.tsv)"
    grep -c REJECTED log_select.txt | xargs -I{} echo "[6b] solutions rejected for a missing label: {}"
  else
    $PY "$HERE/bin/consensus.py" CNS $CNS_IN > log_consensus.txt 2>&1 \
      || { echo "[6b] consensus FAILED"; tail -3 log_consensus.txt; exit 1; }
    $PY "$HERE/bin/lf_anneal4.py" --M CNS --K $K --lam 0 --mu 0.0 --restarts $LF_RESTARTS --sweeps 60 \
      --frame none --seed 1 --out arm_cns >> log_consensus.txt 2>&1 \
      || { echo "[6b] consensus partition FAILED"; tail -3 log_consensus.txt; exit 1; }
    cp arm_cns.tsv arm_none.tsv
    echo "[6b] consensus labelling in arm_none.tsv (single-seed kept as arm_singleseed.tsv)"
  fi
fi
grep -h '^grp' log_anneal.txt | awk '{for(i=1;i<=NF;i++) if($i ~ /^E=/){s+=substr($i,3); n++}} END{printf "[6] %d groups annealed, mean best energy %.5f\n", n, s/n}'

if [ "$LF_ALIGN" = 1 ]; then
  $PY "$HERE/bin/lf_align.py" arm_none arm_aligned $K > log_align.txt 2>&1 || { echo "[6c] label alignment FAILED"; tail -3 log_align.txt; exit 1; }
  cp arm_aligned.tsv arm_none.tsv; cp arm_aligned.pkl arm_none.pkl
  echo "[6c] label alignment: $(tail -1 log_align.txt)"
fi

# 7) labels to unitigs and reads
export LF_GFA="$LINKS" LF_ONEX=$ONEX
$PY "$HERE/bin/lf_finalize.py" "$WORK" || exit 1
echo "[7] reads assigned: $(wc -l < read_bin.tsv) / $(wc -l < read_seg.tsv) recruited"

# 7b) collapsed unitigs
$PY "$HERE/bin/shared_blocks.py" "$WORK" $ONEX "$LINKS" | tee log_shared.txt || { echo "[7b] collapsed-unitig placement FAILED"; exit 1; }

# 8) 5mC report, optional
if [ -n "$ONT_MOD_BAM" ] && [ -s "$ONT_MOD_BAM" ]; then
  if [ ! -s utg_meth_sites.tsv ]; then
    echo "[8] per-read 5mC -> per-site table $(date)"
    $SAMTOOLS fastq -T MM,ML "$ONT_MOD_BAM" 2>/dev/null \
      | $MINIMAP2 -ax map-ont -t $THREADS --secondary=no -y -I 12G rutg.fa - 2>mm_ont.log \
      | $PY "$HERE/bin/meth_sites.py" > utg_meth_sites.tsv
    check_stage 8 utg_meth_sites.tsv "${PIPESTATUS[@]}"
  fi
  $PY "$HERE/bin/meth_probe.py" --sites utg_meth_sites.tsv --cs-paf rutg_bb.paf --seg-bin seg_bin.tsv \
      ${TRUTH_UTG:+--truth-utg $TRUTH_UTG} ${TRUTH_UTG:---proxy-labels} | tee meth_report.txt
fi

# 9) grading against a truth assembly, optional
if [ -n "${TRUTH_PAF:-}" ] && [ -s "$TRUTH_PAF" ]; then
  echo "[9] grading vs truth $(date)"
  $PY "$HERE/bin/eval.py" --read-seg read_seg.tsv --seg-bin seg_bin.tsv --truth "$TRUTH_PAF" --k $K | tee eval.txt
  if [ -s read_bin_shared.tsv ]; then
    echo "[9] with collapsed unitigs placed (one bin per read)"
    $PY "$HERE/bin/eval.py" --read-bin read_bin_shared.tsv --truth "$TRUTH_PAF" --k $K > eval_shared.txt
    grep -E 'assigned to|four-way|ALL-READ' eval_shared.txt
  fi
  _ar(){ grep -oE 'ALL-READ[^:]*: *[0-9.]+%' "$1" 2>/dev/null | grep -oE '[0-9.]+' | tail -1; }
  _as(){ grep -oE 'assigned to a bin *: *[0-9,]+ *\([0-9.]+%' "$1" 2>/dev/null | grep -oE '[0-9.]+%' | tr -d '%'; }
  _kw(){ grep -oE '[0-9]-way accuracy when assigned: *[0-9.]+' "$1" 2>/dev/null | grep -oE '[0-9.]+$'; }
  echo "[9] SUMMARY  step7 only: ALL-READ $(_ar eval.txt)% (assigned $(_as eval.txt)% x ${K}-way $(_kw eval.txt)%)"
  [ -s eval_shared.txt ] && echo "[9] SUMMARY  full pipeline (with collapsed unitigs): ALL-READ $(_ar eval_shared.txt)% (assigned $(_as eval_shared.txt)% x ${K}-way $(_kw eval_shared.txt)%)  <-- quote this one"
fi
echo "### PolySplit-Auto v7 done $(date) ###  outputs: read_bin.tsv read_bin_shared.tsv shared_blocks.tsv seg_bin.tsv eval.txt"
