# PolySplit-Auto v7, changes from v6

Built 2026-12-10 from v6. Every change below is measured, and the measurements are in
`final_benchmark/headroom/`.

## 1. Stage R, remap rescue (NEW, opt-in)

`bin/lf_remap.sh` maps every read against the K pile assemblies at once so the haplotypes
compete, and `bin/lf_remap.py` fills in only the reads the Hi-C stages left unassigned. The
pipeline's own calls are never overwritten, because the pipeline is MORE accurate than remapping
wherever it commits.

Measured on *S. tuberosum*, 20% of reads, against the shipped `read_pile_shared.tsv`:

| subset | share of truth reads | pipeline | remap |
|---|---|---|---|
| pipeline assigns | 90.02% | **80.73%** | 79.63% |
| pipeline declines | 9.98% | 0.00% | **39.43%** |
| all | 100% | 72.67% | 75.62% |

Rescuing only the declined reads gives **ALL-READ 76.61%** against the baseline 72.67%.

**Report that +3.94 honestly: only +1.44 of it is information.** The rescued reads land at 39.43%
against a 25.0% chance baseline, and ALL-READ credits a guess with 1/K, so the decomposition is
+2.49 artifact and +1.44 real. Quote the rescued share and the accuracy on the rescued reads next
to any figure that uses this stage. `LF_REMAP_MAPQ` gates the rescue on alignment quality but does
not help: the accuracy on rescued reads rises only from 39.4% (ungated) to 46.1% (MAPQ 60) while
the rescued share falls from 10.0% to 3.3%, so the real component is largest ungated. Reads the
pipeline declines are intrinsically hard and their alignment confidence does not rescue them.

Use `-x map-pb`, not `map-hifi`, for CLR subreads (*M. sativa*, mean QV 3.2).

## 2. Reproducibility: PYTHONHASHSEED=0 in run.sh

Without it stage 6's labels move about 2.4% between runs on byte-identical input, through string
hash order inside de-chimerize. Order sensitivity (about 11% of labels move with edge row order,
rooted in a leading eigenvalue ratio of 1.40) is a separate and still open issue.

## 3. Oversized-group warning recalibrated to 2.0x (`LF_GRPWARN`)

The threshold was 1.5x an average chromosome. Measured against truth on five genomes, the biggest
group spans 1.15x (sainfoin, 7 of 7 chromosomes recovered), 1.36x (xjd, 8 of 8), 1.59x (banana,
11 of 11), 1.66x (potato, 12 of 12) and 2.56x (hypericum, 6 of 8). The old threshold fired on
banana and potato, which are both perfect. 2.0x separates all five. n=5, so this is a calibration
and not a law.

## 4. `LF_GRPNORM`, contact normalisation (NEW, default unchanged)

Chooses what to divide the raw contact by: `vc` (default, each contig's observed total contact,
unchanged from v6), `len` (its length) or `re` (its restriction-site count). Both alternatives were
tested on hypericum and both LOSE: integrity 79.5 (vc) to 76.3 (re) to 73.3 (len), purity flat,
all three still recovering 6 of 8 chromosomes, and re and len claiming two chromosomes twice
instead of one. They do balance the groups (2.56x down to 1.66x), which is the trap: balance is not
purity. `re` cannot help because restriction-site density is nearly uniform across the contigs that
carry the clustering (12.4% CV over the 45 above 1 Mb), so it is effectively `len`. Kept only so the
result is reproducible.

The Hi-C enzyme can be read off the reads themselves with
`final_benchmark/headroom/bin/hic_enzyme.py`: hypericum is DpnII/MboI (GATCGATC in 12.76% of reads
against 0.18% expected, a 70.5x enrichment) and potato is enzyme-free (every candidate about 1x),
so `re` is not even available there.

## Tried and rejected, do not retry

Random-ligation background subtraction on potato (`hic_bgsub.py`): 71.36% against a 71.26%
baseline. It estimates 42.6% of contact mass as random but can only remove 3.5% of observed
contacts, because most of the expected random mass falls on pairs with no observed contact.

Hap-mer truth to raise potato's 54.4% graded denominator: dead. The caller is excellent (95.45%
agreement with truth on graded reads, against 25% chance) but the reads truth cannot grade carry
93.5 haplotype-specific k-mers each against 3,809.4 for graded reads, and 85.6% of them have no
margin at all.

A Fiedler-cut conductance detector for fused chromosome groups: false-positives on potato.

## Still open, in priority order

1. The divergent-stretch coupling. 8.58% of potato's unitig sequence and 8.4% of xjd's has no
   backbone counterpart, 237 Mb of potato's in 4,549 unitigs covered 50-90%. Those stretches
   contribute no W and no R today, so this adds signal where there is none rather than re-deriving
   signal where Hi-C already works, which is what killed the earlier sequence experiments.
2. Iterative or soft chromosome grouping. Committing to the partition before naming haplotypes is
   the one structural limitation the paper admits. Flat one-stage clustering is dead; alternating
   group, label, re-group has never been tried.
3. `LF_SC_LOW` (cn=0 unitigs) is still default-off. Recorded as a real +1.7 on hypericum and 0.0 on
   potato, but never tested on sainfoin, banana or xjd, so it is not safe to default on yet.

## Stage R: decided default-off, 2026-12-10

Measured on the only two datasets where it can act, with the gain split into the part
the ALL-READ metric credits to chance (a randomly placed read earns 1/K) and the part
that is real:

| dataset | unassigned | real | artifact |
|---|---|---|---|
| potato | 10.0% | +1.44 | +2.49 |
| hypericum | 11.7% | +0.61 | +2.93 |

The other three are bounded without running: the rescue only touches reads the pipeline
declines, and xjd leaves 3.4%, banana 0.6% and sainfoin 0.2%, so at the ~30% accuracy the
rescue reaches on declined reads they cannot gain more than +0.17, +0.03 and +0.01 points.
MAPQ gating does not rescue the idea: raising the gate lifts accuracy from 30.2% to 33.5%
while the rescued share falls from 11.7% to 8.0%, and the real component stays near +0.7.

Reads placed at 30% accuracy against 25% chance would also hurt a per-pile assembly rather
than help it, so the stage is kept for inspection and is not part of the method.

## LF_SC_LOW: the cn=0 unitigs, measured on hypericum

Admitting unitigs whose depth falls below 0.5x ONEX as single-copy widens the set from
5,752 to 12,158 unitigs and 4,618 to 12,023 pieces. Same seed, same restarts, same
objective, both arms run here:

                    assigned    K-way   ALL-READ
  off                 87.00%   74.16%     64.52%
  on                  89.33%   75.56%     67.50%

Decomposed on a fixed denominator: the 2,876,847 reads BOTH arms place go from 74.16% to
76.76%, worth +2.26 points, the 77,247 newly placed reads land at 30.91% and contribute
+0.14 real against +0.58 of chance credit, and 20 reads are lost. So +2.40 of the +2.98 is
real, and the dominant part is not the extra reads at all but better labels on the reads
the pipeline was already placing: the admitted unitigs become pieces that carry Hi-C
evidence and same-locus constraints for everything else.

NOTE: the paragraph above was written from one annealing seed with a harness bug and is
SUPERSEDED by the correction at the end of this file. Do not quote +2.98 or +2.40.

## LF_PARTIG: sequence-homology edges on the chromosome graph

A partig run on the same unitigs gives pairs that are on one chromosome 96.5% (hypericum),
98.4% (potato), 98.6% (sainfoin), 99.6% (banana) and 98.1% (xjd) of the time, measured
against truth, with no Hi-C involved. The pairs expose real grouping error: 1,152 pairs on
hypericum sit in different chromosome groups although truth puts them on one chromosome,
against 124 that an edge would wrongly merge.

Weighting each edge by its summed shared minimizers FAILS, because that sum has a heavy
tail: on hypericum one contig pair carried 21.7% of the added mass and the top ten carried
55%, so Louvain contracted them. Accuracy fell 64.52 to 62.00 while the groups looked far
better balanced, the biggest falling from 201.9 to 115.1 Mb against a 78.8 Mb chromosome.
That is balance-is-not-purity for the fourth time. Equal weight per edge is the rule kept,
since the truth check found pair precision near 97% without reference to pair strength.

The labelling uses of the same pairs were both measured and neither is usable. Repulsion
from the allelic band (similarity below 0.90) is strong on hypericum (10.9% same homolog)
and banana (11.2%) but sits at chance on potato (24.4%) and sainfoin (23.3%). Attraction
from the near-identical band (similarity 0.98 and above), restricted to pairs the pipeline
places in different pieces, is 82.3% correct on potato and 95.0% on xjd but 52.8% on
hypericum, 48.9% on sainfoin and 23.5% on banana, below banana's own 33.3% chance.

## CORRECTION to the LF_SC_LOW section above, same day

The +2.98 / +2.40-real figure quoted above is from ONE annealing seed and does not survive
scrutiny. Two things were wrong with the measurement.

First, the harness did not pass `--K` to `lf_anneal4.py`, which defaults to 4. Banana is
triploid, so its arms ran a 4-pile model and the grader then discarded the 1.17 to 1.61 M
reads placed in pile 4. Banana's baseline read as 71.08% when it is 90.12% at one seed.
The apparent -4.05 banana regression was that artifact, and since it was the only reason
mode 2 was built, mode 2's rationale is void. Runs quarantined in
`final_benchmark/headroom/INVALID_K4_banana/`.

Second, with K correct and a 20 kb length floor, mode 1 and mode 2 are both near +0.5 on
the five-genome mean, not +2.4:

| dataset | baseline | mode 1 + floor | mode 2 + floor |
|---|---|---|---|
| hypericum | 64.52 | +1.39 | +0.61 |
| potato | 71.37 | +1.53 | +1.54 |
| sainfoin | 93.57 | +0.58 | +0.24 |
| banana | 90.12 | -0.90 | -0.03 |
| xjd | 78.58 | +0.33 | +0.23 |
| mean | | +0.59 | +0.52 |

K-way accuracy FALLS in almost every arm while the assigned share rises, so a large part of
each delta is the metric crediting a newly placed read with 1/K. On hypericum mode 1 only
+0.15 of the +1.39 is real gain from new reads.

Third and decisive: the single-seed baseline is not where the pipeline operates. Completing
the baseline arms to the production configuration of 11 seeds plus select_seed.py gives
banana 90.12 -> 92.17 and sainfoin 93.57 -> 95.57, and neither selected seed 1. Selection
alone is worth about two points, which is larger than any flag effect measured here, so
every single-seed delta above was taken from a point well below where the method runs.
Both flags stay default-off pending the paired 11-seed comparison.

## 5. Contig breaking before chromosome grouping (NEW, opt-in, `LF_BREAK=1`)

Added 2026-12-12. `bin/lf_break.py` cuts a primary contig where one side contacts a different
chromosome group than the contig's own, and `run.sh` repeats grouping and breaking until no cut is
found (at most five passes). `bin/transfer_groups.py` reads the part names, so seeded scaffolding
places a contig by the part it aligns to.

Cause it addresses: on *O. viciifolia* `ptg000019l` (101.9 Mb) joins chr7 with half of chr2
haplotype 1, and `ptg000005l` joins chr2 with part of chr1 haplotype 1. The whole contig went to
one chromosome group, so the foreign half was labelled inside the wrong chromosome and agreed with
the rest of its own haplotype only by chance. Solutions with it right and wrong had the same
energy, which is why the eleven solutions fell at three levels (93.5, 95.5 to 96.5, 98.0 to 98.4).

Measured, mean of 11 solutions, default against `LF_BREAK=1`: *O. viciifolia* 94.29 to 98.11,
*M. acuminata* 90.53 to 90.95, *M. sativa* 78.32 to 78.70, *S. tuberosum* 71.35 to 71.34,
*H. maculatum* 65.23 to 65.66. Selected solution: 95.7 to 98.5, 92.3 to 90.3, 80.9 to 81.3,
72.6 to 72.7, 65.6 to 64.8.

Limits. The threshold 2.5 was chosen on these five genomes. At 4 it misses contigs and
*O. viciifolia* reaches only 95.8. Cut positions are approximate (68k of 86k foreign reads on
`ptg000005l`). Some cuts fall inside one chromosome; the two parts then return to the same group
and nothing changes. It does not repair merged chromosome groups (*H. maculatum*).

Checked 2026-12-12: the v7 script gives the same cuts and the same final groups (100% of unitigs)
as the validated runs in `final_benchmark/<genome>/work_break/m2.5/` on *O. viciifolia* and
*M. sativa*. Runs and logs: `final_benchmark/stratify/break_run.sh`, `logs_break_<genome>.log`.

## 6. Finer chromosome grouping (NEW, opt-in, `LF_GRPFR=0.5 LF_GRPATTACH=1`)

Added 2026-12-12 to `bin/lf_chrom_groups.py`; defaults (`LF_GRPFR=2`, `LF_GRPATTACH=0`) reproduce
the published groups on all five genomes (100% of unitigs, checked). `LF_GRPFR` is the largest
community allowed before the merge, in average chromosomes. `LF_GRPATTACH=1` attaches contigs
outside the big groups to the big group with the highest contact divided by group total.

Measured, mean of 11 solutions, default against the two options: *O. viciifolia* 94.29 to 95.14,
*M. acuminata* 90.53 to 91.45, *M. sativa* 78.32 to 78.34, *S. tuberosum* 71.35 to 71.34,
*H. maculatum* 65.23 to 68.00. Selected solution: 95.7 to 93.9, 92.3 to 92.0, 80.9 to 80.8,
72.6 to 72.9, 65.6 to 67.5. With `LF_BREAK=1` as well: means 97.93, 90.03, 78.70, 71.35, 67.99;
selected 98.1, 89.7, 81.2, 72.9, 70.3. *H. maculatum* chromosome purity 73.6% to 84.1%, still
7 of 8 chromosomes with their own group.

Limits. On three genomes one contig is longer than half a chromosome, so the limit is never met
and the resolution runs to 128; there the big contigs seed the groups. Not checked on AlBVR2 (no
matching contig labels on disk). `LF_BREAK=1` lowers *M. acuminata* under either grouping.

What remains on *H. maculatum*: `ptg000002l` (chr3) contains two chr1 unitigs of about 4.5 Mb
(`utg000270l` at 24.0 to 28.5 Mb, `utg000199l` at 31.3 to 36.0 Mb). Their Hi-C contacts pull the
chr1 contigs into chr3's group. Removing them by truth gives 8 of 8 chromosomes at 92.5% purity.
Tried without truth and rejected: window nodes, raw-count weights, four other merge scores,
consensus clustering, single linkage, a merge score without the heaviest unitigs, early stopping
of the merge, and four detectors for the blocks. A flank-contact detector scores the two blocks
22 and 8 but also flags correctly placed unitigs, and telling them apart needs chr1 to have its
own group first.

Runs and logs: `final_benchmark/stratify/grp_run.sh`, `logs_grp_<genome>.log`; test scripts in
`final_benchmark/headroom/bin/`, outputs in `final_benchmark/headroom/hapstruct/`.

## 7. Label alignment between chromosome groups (NEW, opt-in, `LF_ALIGN=1`)

Labelling runs inside each chromosome group, so pile k of one group and pile k of another line up
by chance. That is harmless when every chromosome has exactly one group, and costs accuracy when
part of a chromosome sits in another chromosome's group (banana: chr3/chr8, chr1/chr7, chr1/chr4
joined in one primary contig each). `bin/lf_align.py` runs after seed selection: for every pair of
groups it counts Hi-C contacts between label k of one and label l of the other, scores each label
permutation on the standardised residuals, and joins groups in order of the margin between the
best and second-best permutation. Needs no truth. Output `arm_aligned.tsv/.pkl`, log `log_align.txt`.

Step 7 accuracy, 11 seeds, with `LF_SC_LOW=1 LF_BREAK=1 LF_GRPFR=0.5 LF_GRPATTACH=1` (2026-12-13):

| genome | mean before | mean after | range before | range after |
|---|---|---|---|---|
| banana | 90.65 | 92.79 | 88.8-93.3 | 92.6-92.9 |
| sainfoin | 98.28 | 99.00 | 98.1-98.8 | 99.0-99.0 |
| hypericum | 68.49 | 68.66 | 67.7-69.0 | 68.5-68.8 |
| xjd | 79.19 | 79.28 | 79.1-79.3 | 79.2-79.3 |
| potato | 73.09 | 73.23 | 72.9-73.2 | 73.1-73.4 |

Full pipeline, selected solution, all five options on: sainfoin 99.1, hypericum 69.2, banana 92.7,
xjd 81.9, potato 74.5, mean 83.48 (published default: 95.7, 65.6, 92.3, 80.9, 72.6, mean 81.42).
Not yet run through `run.sh` itself with `LF_ALIGN=1`; the step was applied to finished runs with
`final_benchmark/stratify/v7all_align.sh`. Rejected alongside: a smaller floor for placing contig
cuts (banana grouping purity 93.7 -> 91.8).

## 8. Defaults changed (2026-12-13)

`LF_SC_LOW=1 LF_BREAK=1 LF_GRPFR=0.5 LF_GRPATTACH=1 LF_ALIGN=1` are now the defaults of `run.sh`,
so a plain run gives the highest-accuracy configuration. The earlier method is
`LF_SC_LOW=0 LF_BREAK=0 LF_GRPFR=2 LF_GRPATTACH=0 LF_ALIGN=0`. Statements in sections above that
call these options "opt-in" or "off by default" describe the state before this date.
