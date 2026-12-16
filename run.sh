#!/usr/bin/env bash
# PolySplit-Auto v7 - reference-free AND labeller-free separation of autopolyploid long reads into K
# homolog piles. hifiasm is used only for its unitig graph (p_utg recommended) and collapsed backbone; its
# haplotype contigs are never read. Piles are built from depth + graph structure and named from Hi-C.
#
# No hand-set model settings: loci come from where placements overlap, the repulsion weight from the balance
# rule, 1x depth from the fitted depth ladder. Search effort (40 restarts) is checked by energy convergence.
set -uo pipefail

# without this, stage 6 labels move about 2.4% between runs on byte-identical input, through
# string hash order inside de-chimerize; with it the stage is byte-reproducible
export PYTHONHASHSEED=0

# LF_SC_LOW=1 admits the low-depth (cn=0) unitigs as paths as well, with LF_SC_MINLEN as a length
# floor. Measured on 11 annealing seeds per arm, 2026-12-11: sainfoin +1.80, potato +1.64,
# hypericum +1.33, xjd +0.39, banana -0.74, mean +0.88. The four gains are significant (p <= 0.003),
# banana's loss is not (p = 0.149), and on potato and xjd the two seed distributions do not overlap.
# The floor is for cost, not accuracy: without it xjd builds 63,773 paths and the dense W/R pair
# goes from 1 to 30 GB.
#
# ON by default since 2026-12-13.
export LF_SC_LOW=${LF_SC_LOW:-1}
# LF_LOWNB=2 (default since 2026-12-14): after naming, a low-depth unitig linked in the unitig graph
# to labelled unitigs takes their majority label; the others keep the annealed label. The annealed
# labels of low-depth unitigs sit at chance, and this lowers switch error at the same placement.
export LF_LOWNB=${LF_LOWNB:-2}
export LF_SC_MINLEN=${LF_SC_MINLEN:-20000}

# LF_BREAK=1 breaks chimeric primary contigs before chromosome grouping. hifiasm sometimes joins
# two chromosomes in one primary contig; the whole contig then goes to one chromosome group and the
# foreign part is labelled in the wrong chromosome. A contig is cut where one side contacts another
# chromosome group LF_BREAK_SCORE times more strongly than any other; parts are named
# <contig>#<start> and grouping is repeated until no cut is found. Cuts go to breaks.tsv.
# Measured 2026-12-11, mean of 11 solutions: sainfoin 94.29 -> 98.11, banana 90.53 -> 90.95,
# xjd 78.32 -> 78.70, potato 71.35 -> 71.34, hypericum 65.23 -> 65.66.
# ON by default since 2026-12-13. LF_BREAK=0 groups whole primary contigs.
export LF_BREAK=${LF_BREAK:-1}
export LF_BREAK_SCORE=${LF_BREAK_SCORE:-2.5}
export LF_BREAK_MINLEN=${LF_BREAK_MINLEN:-10e6}
# LF_GRPFR=0.5 LF_GRPATTACH=1 groups chromosomes from finer Louvain communities and attaches the
# contigs left outside the big groups to the group they contact most. These are the defaults since
# 2026-12-13; LF_GRPFR=2 LF_GRPATTACH=0 restores the earlier grouping.
export LF_GRPFR=${LF_GRPFR:-0.5}
export LF_GRPATTACH=${LF_GRPATTACH:-1}
# LF_ALIGN=1 makes pile labels consistent between chromosome groups after labelling, from the Hi-C
# contacts between groups. Without it the labels of two groups line up by chance, which matters
# where part of a chromosome sits in another chromosome's group. ON by default; LF_ALIGN=0 skips it.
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
# 0) unitig-graph fasta + links-only gfa ---------------------------------------
[ -s rutg.fa ] || { echo "[0] extracting unitig fasta"; awk '/^S/{print ">"$2"\n"$3}' "$RUTG_GFA" > rutg.fa; }
if [ -n "$RUTG_NOSEQ" ] && [ -s "$RUTG_NOSEQ" ]; then LINKS="$RUTG_NOSEQ"
else
  # keep L links and S headers, but BLANK the sequence: the S lines are needed only for
  # their LN:i: and rd:i: tags. Without the blanking this file is as big as the whole graph.
  [ -s rutg.links.gfa ] || awk 'BEGIN{FS=OFS="\t"} /^S/{$3="*"; print} /^L/{print}' "$RUTG_GFA" > rutg.links.gfa
  LINKS=rutg.links.gfa
fi
echo "[0] segments: $(grep -c '^>' rutg.fa)   links file: $LINKS"

# 1) recruit reads -> best unitig --------------------------------
if [ ! -s read_seg.tsv ]; then
  echo "[1] recruiting reads -> unitigs $(date)"
  $MINIMAP2 -x map-hifi -t $THREADS --secondary=no rutg.fa $READS 2>recruit.log \
    | awk -F'\t' '{if($10+0>b[$1]){b[$1]=$10; s[$1]=$6}} END{for(r in s) print r"\t"s[r]}' > read_seg.tsv
  check_stage 1 read_seg.tsv "${PIPESTATUS[@]}"
fi
echo "[1] reads recruited: $(wc -l < read_seg.tsv)"

# 2) where each unitig sits on the collapsed backbone (loci and chromosome groups) ------
if [ ! -s rutg_bb.paf ]; then
  echo "[2] mapping unitigs onto the collapsed backbone $(date)"
  $MINIMAP2 -x asm10 -t $THREADS --secondary=yes -N $SEC_N -p $SEC_P --cs -I 12G "$BACKBONE" rutg.fa 2>mm_bb.log > rutg_bb.paf
  check_stage 2 rutg_bb.paf "${PIPESTATUS[@]}"
fi
[ -s rutg_on_backbone.tsv ] || awk -F'\t' '{print $1"\t"$6"\t"$8"\t"$9"\t"$10}' rutg_bb.paf > rutg_on_backbone.tsv

# 3) Hi-C contacts attributed to specific copies (unitig graph) ---------------------------
if [ ! -s hic_utg_pairs.tsv ]; then
  { [ -n "$HIC_BAM" ] && [ -s "$HIC_BAM" ]; } || { [ -n "$HIC_R1" ] && [ -s "$HIC_R1" ]; } \
    || { echo "[3] ERROR: v6 names piles from Hi-C; set HIC_BAM or HIC_R1/HIC_R2" >&2; exit 1; }
  bash "$HERE/bin/hic_contacts.sh" || { echo "[3] ERROR: Hi-C contact extraction failed" >&2; rm -f hic_utg_pairs.tsv; exit 1; }
  check_stage 3 hic_utg_pairs.tsv 0
fi

# 4) 1x read depth ------------------------------------------------------------------------
if [ -z "$ONEX" ]; then ONEX=$($PY "$HERE/bin/depth_fit.py" "$LINKS" $K 2> depth_fit.log) || { cat depth_fit.log; exit 1; }; fi
echo "[4] 1x read depth = $ONEX"; grep -h 'ML ladder' depth_fit.log 2>/dev/null

# 5) pieces: single-copy unitigs joined only across unambiguous links ------------------
echo "[5] building pieces $(date)"
$PY "$HERE/bin/lf_pieces.py" "$LINKS" pieces.tsv $ONEX unambig ${LF_EXTRA:-} || exit 1

# 6) Hi-C naming: locus-matched pull + same-locus push, simulated annealing ---------------
#    loci = backbone stretches where the set of covering pieces is constant (no bins, no caps);
#    repulsion weight = balance rule (total push = total pull), written by the builder.
echo "[6] Hi-C naming $(date)"
export LF_WORK="$WORK"; export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
# restore the unbroken placements first, so a re-run with a different LF_BREAK starts clean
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
cp pieces.tsv seg_pile.tsv   # lf_prep.py reads seg_pile.tsv; stage 7 overwrites it with named pieces
$PY "$HERE/bin/lf_prep.py" > log_prep.txt 2>&1 || { echo "[6] prep FAILED"; tail -3 log_prep.txt; exit 1; }
$PY "$HERE/bin/lf_contacts.py" > log_contacts.txt 2>&1 || { echo "[6] contacts FAILED"; tail -3 log_contacts.txt; exit 1; }
LF_NCHROM="${LF_NCHROM:-}" $PY "$HERE/bin/lf_chrom_groups.py" > log_cg.txt 2>&1 || { echo "[6] chromosome groups FAILED"; exit 1; }
grep -h '^WARNING' log_cg.txt || true
$PY "$HERE/bin/lf_build_w_loci.py" --out Mloc > log_build.txt 2>&1 || { echo "[6] coupling FAILED"; tail -3 log_build.txt; exit 1; }
LAM=$(cat Mloc_lam.txt); echo "[6] $(grep -c '^  grp' log_cg.txt) groups listed; repulsion weight (balance rule) $LAM"
$PY "$HERE/bin/lf_anneal4.py" --M Mloc --K $K --lam $LAM --mu 0.0 --restarts $LF_RESTARTS --sweeps 60 --frame none --seed $LF_SEED --out arm_none > log_anneal.txt 2>&1 \
  || { echo "[6] anneal FAILED"; tail -3 log_anneal.txt; exit 1; }

# 6b) consensus over LF_SEEDS seeds. The annealer is stochastic and the spread is large where the
#     piece count is low (sainfoin 2,863 pieces: 11 seeds span 7.85 accuracy points, and the
#     production seed was the worst of them; potato 8,836 pieces spans 1.11, XJD 10,155 spans 0.87).
#     Selecting by energy does not fix it: across sainfoin's 11 seeds energy correlates -0.604 with
#     accuracy, enough to reject the one catastrophic seed but flat across the good ones.
#     So run several seeds, count how often each pair of pieces shares a label (the co-association
#     matrix), and partition that with the same annealer. The result is deterministic given the seed
#     set, which is what makes a rerun reproducible. Standard consensus clustering.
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
  # copy the PKL too: arm_none.tsv gets overwritten below while arm_none.pkl keeps the seed-1
  # labelling, so anything that grades the tsv and scores the pkl silently mixes two runs.
  cp arm_none.tsv arm_singleseed.tsv
  cp arm_none.pkl arm_singleseed.pkl 2>/dev/null || true
  if [ "${LF_SELECT:-1}" = 1 ]; then
    # SELECT one seed instead of consensus-partitioning them. The consensus re-anneal runs on CNS
    # with lam=0, and consensus.py builds CNS_R identically zero, so it has NO same-locus repulsion
    # and nothing stops a label collapsing. Measured 2026-11-06: arm_cns leaves a chromosome group
    # short of K labels on banana (1 group), hypericum (2) and potato (4), which caps those groups at
    # (K-1)/K. Banana chr2 sat at 70% against 92% for a seed that keeps all three.
    # select_seed.py rejects any candidate with a collapsed group (truth-free, mechanistic: a group
    # with fewer than K labels has left a homolog nowhere to go) and breaks ties on summed W-lam*R.
    # ALL-READ, 5 datasets: consensus 78.62 mean -> selected 80.50 (oracle 81.42), and the gain is
    # free of the metric artifact that inflates anything which merely assigns more reads.
    # LF_SELECT=0 restores the consensus path.
    $PY "$HERE/bin/select_seed.py" --lam $LAM --K $K --write arm_selected \
      arm_singleseed $(for s in $(seq 2 "$LF_SEEDS"); do echo -n "arm_seed$s "; done) > log_select.txt 2>&1 \
      || { echo "[6b] seed selection FAILED"; tail -3 log_select.txt; exit 1; }
    # BOTH files: lf_finalize.py takes `solved` from arm_none.pkl and the labels from arm_none.tsv,
    # so copying only the tsv pairs one run's labels with another run's solved mask.
    cp arm_selected.tsv arm_none.tsv
    cp arm_selected.pkl arm_none.pkl 2>/dev/null || true
    echo "[6b] selected labelling in arm_none.tsv ($(grep -oE 'selected: \S+' log_select.txt | tail -1), single-seed kept as arm_singleseed.tsv)"
    grep -c REJECTED log_select.txt | xargs -I{} echo "[6b] candidates rejected for a collapsed label: {}"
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

# 7) keep named pieces, emit read -> pile ---------------------------------------------
export LF_GFA="$LINKS" LF_ONEX=$ONEX
$PY "$HERE/bin/lf_finalize.py" "$WORK" || exit 1
echo "[7] reads assigned: $(wc -l < read_pile.tsv) / $(wc -l < read_seg.tsv) recruited"

# 7b) shared blocks: multi-copy unitigs naming cannot label. Their copies are identical on real data, so the
#     reads cannot be split; each block is placed by its own Hi-C contacts. Two outputs: read_pile_shared.tsv
#     (one pile per read, for scoring) and shared_blocks.tsv + read_pile_assembly.tsv (every pile that shares
#     the block, reads dealt evenly, for per-pile assembly). read_pile.tsv itself is left strict.
$PY "$HERE/bin/shared_blocks.py" "$WORK" $ONEX "$LINKS" | tee log_shared.txt || { echo "[7b] shared blocks FAILED"; exit 1; }

# 8) methylation REPORT (optional; moves nothing) -------------------------------------------
if [ -n "$ONT_MOD_BAM" ] && [ -s "$ONT_MOD_BAM" ]; then
  if [ ! -s utg_meth_sites.tsv ]; then
    echo "[8] per-read 5mC -> per-site table $(date)"
    $SAMTOOLS fastq -T MM,ML "$ONT_MOD_BAM" 2>/dev/null \
      | $MINIMAP2 -ax map-ont -t $THREADS --secondary=no -y -I 12G rutg.fa - 2>mm_ont.log \
      | $PY "$HERE/bin/meth_sites.py" > utg_meth_sites.tsv
    check_stage 8 utg_meth_sites.tsv "${PIPESTATUS[@]}"
  fi
  $PY "$HERE/bin/meth_probe.py" --sites utg_meth_sites.tsv --cs-paf rutg_bb.paf --seg-pile seg_pile.tsv \
      ${TRUTH_UTG:+--truth-utg $TRUTH_UTG} ${TRUTH_UTG:---proxy-labels} | tee meth_report.txt
fi

# 9) eval vs truth (optional) ------------------------------------------------------------
if [ -n "${TRUTH_PAF:-}" ] && [ -s "$TRUTH_PAF" ]; then
  echo "[9] grading vs truth $(date)"
  $PY "$HERE/bin/eval.py" --read-seg read_seg.tsv --seg-pile seg_pile.tsv --truth "$TRUTH_PAF" --k $K | tee eval.txt
  if [ -s read_pile_shared.tsv ]; then
    echo "[9] with shared blocks placed (one pile per read)"
    $PY "$HERE/bin/eval.py" --read-pile read_pile_shared.tsv --truth "$TRUTH_PAF" --k $K > eval_shared.txt
    grep -E 'assigned to|four-way|ALL-READ' eval_shared.txt
  fi
  # Full-pipeline headline. eval.txt stops at step 7, so it omits step 7b/9's shared-block
  # placement, which IS part of the method; eval_shared.txt is the complete figure and is what
  # should be quoted. Report assigned% and the K-way accuracy beside it, never the product alone:
  # ALL-READ scores an unassigned read 0 but a randomly assigned one 1/K, so anything that merely
  # assigns more reads gains for free. Measured 2026-11-06 across 5 datasets, the step 9 part is
  # about half real signal, half that artifact.
  _ar(){ grep -oE 'ALL-READ[^:]*: *[0-9.]+%' "$1" 2>/dev/null | grep -oE '[0-9.]+' | tail -1; }
  _as(){ grep -oE 'assigned to a pile *: *[0-9,]+ *\([0-9.]+%' "$1" 2>/dev/null | grep -oE '[0-9.]+%' | tr -d '%'; }
  _kw(){ grep -oE '[0-9]-way accuracy when assigned: *[0-9.]+' "$1" 2>/dev/null | grep -oE '[0-9.]+$'; }
  echo "[9] SUMMARY  step7 only: ALL-READ $(_ar eval.txt)% (assigned $(_as eval.txt)% x ${K}-way $(_kw eval.txt)%)"
  [ -s eval_shared.txt ] && echo "[9] SUMMARY  full pipeline (with shared blocks): ALL-READ $(_ar eval_shared.txt)% (assigned $(_as eval_shared.txt)% x ${K}-way $(_kw eval_shared.txt)%)  <-- quote this one"
fi
echo "### PolySplit-Auto v7 done $(date) ###  outputs: read_pile.tsv read_pile_shared.tsv shared_blocks.tsv seg_pile.tsv eval.txt"
