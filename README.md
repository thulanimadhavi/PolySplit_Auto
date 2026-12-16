# PolySplit-Auto

Reference-free separation of autopolyploid HiFi reads into haplotype piles, and
assembly of each pile into chromosome-scale scaffolds.

The method runs in three stages.

## Stage 0: collapsed backbone and unitig graph

```
PLOIDY=4 PEAK_HET=39 ./collapse.sh <out_prefix> <hifi reads...>
```

One hifiasm run produces both inputs the pipeline needs: the unitig graph it
separates (`<prefix>.u.bp.p_utg.gfa`) and the collapsed backbone that gives loci
and chromosome groups their coordinate system (`<prefix>.u.bp.p_ctg.fa`).

Two settings are derived from the data rather than tuned per dataset:

```
--hom-cov   = ploidy x peak_het
--purge-max = round(0.8 x hom-cov)
```

`peak_het` is the coverage of a single haplotype, taken from hifiasm's own estimate
in a defaults pass, so no reference or ground truth is used. Run hifiasm once with
defaults, read its coverage estimate from the log, then run `collapse.sh`.

This stage is HiFi only. The collapse must not phase, so Hi-C and ONT are kept out
of it; they enter at stages 1 and 2.

## Stage 1: separate reads into haplotypes

```
K=4 BACKBONE=/path/to/p_ctg.fa ./run.sh <work_dir>
```

Steps 0-9. The pipeline builds a unitig graph, recruits reads to segments, joins
unmerged unitigs into paths, finds loci where paths overlap, groups the collapsed
backbone into chromosomes with Louvain community detection, scores Hi-C contacts
between paths, and labels paths with a Potts model solved by simulated annealing.
One labelling is selected per chromosome group by globally summed energy. Merged
(shared) unitigs are then placed by Hi-C within their own chromosome group.

Main outputs in the work directory:

| file | contents |
|---|---|
| `read_pile.tsv` | read to pile, before shared blocks |
| `read_pile_shared.tsv` | read to pile, one pile per read (quote this one) |
| `read_pile_assembly.tsv` | shared-block reads dealt between piles, for assembly |
| `chromgrp.pkl` | the Louvain chromosome groups, reused by stage 2 |
| `eval_shared.txt` | accuracy against truth, when a truth PAF is given |

## Stage 2: assemble and scaffold each haplotype

```
K=4 NCHR=8 HIFI=... HIC_R1=... HIC_R2=... BACKBONE=... ./scaffold.sh <work_dir> <out_dir>
```

Step 10 assembles each pile with hifiasm. Step 11 scaffolds it.

Scaffolding does not ask Hi-C which contigs share a chromosome, because stage 1
already determined that. Each pile's contigs are aligned to the collapsed backbone
and inherit the chromosome group of their best-matching backbone region, and those
groups are handed to HapHiC in place of its clustering step. HapHiC then only
orders and orients contigs within each group, and builds the pseudomolecules.

This matters because all Hi-C reads are aligned to each single haplotype. Reads
from the other haplotypes land at homologous positions, so they still inform the
order of contigs along a chromosome, but they carry no haplotype identity, which
is what defeats clustering. Supplying the groups keeps the ordering signal and
discards the clustering those reads would have corrupted.

On a tetraploid alfalfa dataset this raised the anchored fraction from a mean of
71.2% to 99.4% across four haplotypes, with chromosome groups within 1.2-1.7x of
each other in size instead of 3-13x.

## Requirements

hifiasm, HapHiC, bwa, samblaster, samtools, minimap2, seqkit, python3 with numpy
and scipy.

`scaffold.sh` checks for all of these before it starts and names any that are
missing, rather than failing part way through. Each tool can be pointed at
directly with the matching variable (`SAMTOOLS=`, `BWA=`, `MINIMAP2=`,
`SEQKIT=`, `SAMBLASTER=`, `HIFIASM=`, `HAPHIC=`) if it is not on `PATH`.

## Layout

```
collapse.sh    stage 0 driver, the backbone and unitig graph
run.sh         stage 1 driver, steps 0-9
scaffold.sh    stage 2 driver, steps 10-11
config.sh      defaults and required variables
bin/           the per-step programs
```

## Reproducing the paper, and one validated option that is off by default

The defaults reproduce the method as published. Two notes on that.

`LF_SC_LOW=1` admits unitigs below half the single-haplotype depth as paths as well,
with `LF_SC_MINLEN` (default 20000) as a length floor. Measured on all five benchmark
genomes with eleven annealing seeds per arm, as read accuracy:

| genome | default | LF_SC_LOW=1 | change | p |
|---|---|---|---|---|
| O. viciifolia | 94.28 | 96.08 | +1.80 | 0.002 |
| S. tuberosum | 71.33 | 72.98 | +1.64 | <0.001 |
| H. maculatum | 65.05 | 66.38 | +1.33 | 0.003 |
| M. sativa | 78.36 | 78.75 | +0.39 | <0.001 |
| M. acuminata | 90.56 | 89.81 | -0.74 | 0.149 |
| mean | | | +0.88 | |

Each figure is the mean over the eleven seeds, so it is not one draw: the four gains are
significant and the single loss is not, and on S. tuberosum and M. sativa the two
eleven-seed distributions do not overlap. It is off by default because the published
Methods define a path as a merge of unitigs at copy number one and report 1,942 to 14,774
paths per genome, while this option gives 9,745 to 22,915. Turn it on for new data; leave
it off to run the method as described in the paper.

The length floor exists for cost rather than accuracy. Without it M. sativa builds 63,773
paths and the dense coupling and repulsion matrices grow from 1 GB to 30 GB.

`LF_BREAK=1` breaks chimeric primary contigs before chromosome grouping. hifiasm sometimes
joins two chromosomes in one primary contig. The whole contig then goes to one chromosome
group, and the foreign part is labelled inside the wrong chromosome. With this option a
primary contig is cut where one side contacts a different chromosome group at least
`LF_BREAK_SCORE` (default 2.5) times more strongly than any other group, and grouping is
repeated until no cut is found. Only sides of at least `LF_BREAK_MINLEN` (default 10e6)
aligned bases are considered. The cuts are listed in `breaks.tsv` in the work folder, and the
parts are named `<contig>#<start>`. Measured on all five benchmark genomes, as read
accuracy:

| genome | default, selected | LF_BREAK=1, selected | default, mean of 11 | LF_BREAK=1, mean of 11 |
|---|---|---|---|---|
| O. viciifolia | 95.7 | 98.5 | 94.29 | 98.11 |
| M. acuminata | 92.3 | 90.3 | 90.53 | 90.95 |
| M. sativa | 80.9 | 81.3 | 78.32 | 78.70 |
| S. tuberosum | 72.6 | 72.7 | 71.35 | 71.34 |
| H. maculatum | 65.6 | 64.8 | 65.23 | 65.66 |
| mean | 81.42 | 81.52 | 79.94 | 80.95 |

The means of the eleven solutions are the comparison to trust; they are computed before
collapsed-unitig placement and so sit below the selected values. The gain is on
O. viciifolia, where two primary contigs join chr7 with chr2 and chr2 with chr1, and the
option does no harm on the other four. The selected values on M. acuminata and
H. maculatum are lower although their means are higher, because the selection chooses
among solutions of nearly equal energy. The score threshold was chosen on these five
genomes and has not been tested on another. It is off by default because the published
Methods group whole primary contigs.

`PYTHONHASHSEED=0` is set in `run.sh` and was not set for the published runs. Without it
stage 6 labels move about 2.4% between runs on byte-identical input, through string hash
ordering inside de-chimerize. Results here are therefore stable from run to run, and will
sit within that 2.4% of the published values rather than matching them exactly.

`LF_GRPFR=0.5 LF_GRPATTACH=1` changes how primary contigs are grouped into chromosomes. By
default the Louvain resolution is raised until no community is larger than two average
chromosomes, and the large communities are then merged down to the chromosome number.
`LF_GRPFR=0.5` lowers that size limit to half an average chromosome, so the merge starts from
smaller and purer communities. `LF_GRPATTACH=1` then attaches every primary contig that is
outside the large groups to the large group it contacts most, with the contact divided by
the group's total contact. Use the two together. Measured on all five benchmark genomes, as
read accuracy:

| genome | default, selected | finer grouping, selected | default, mean of 11 | finer grouping, mean of 11 |
|---|---|---|---|---|
| O. viciifolia | 95.7 | 93.9 | 94.29 | 95.14 |
| M. acuminata | 92.3 | 92.0 | 90.53 | 91.45 |
| M. sativa | 80.9 | 80.8 | 78.32 | 78.34 |
| S. tuberosum | 72.6 | 72.9 | 71.35 | 71.34 |
| H. maculatum | 65.6 | 67.5 | 65.23 | 68.00 |
| mean | 81.42 | 81.42 | 79.94 | 80.85 |

The gain is on H. maculatum, where chromosome purity of the groups rises from 73.6% to 84.1%
and all eleven solutions (66.8 to 69.8) are above the default's selected value. One
chromosome there (chr1) still has no group of its own. With `LF_BREAK=1` as well, the
selected values are 98.1, 89.7, 81.2, 72.9 and 70.3 and the means of eleven are 97.93, 90.03,
78.70, 71.35 and 67.99. On O. viciifolia, M. acuminata and S. tuberosum a single primary
contig is longer than half a chromosome, so the size limit cannot be met and the resolution
stops at its highest value (128).

`LF_ALIGN=1` makes pile labels consistent between chromosome groups after labelling, using the
Hi-C contacts between groups. It removes the seed-to-seed spread on banana (88.8-93.3 becomes
92.6-92.9) and does not lower the mean on any of the five genomes. Off by default.

Since 2026-12-13 all five options above are ON by default. To reproduce the earlier method set
`LF_SC_LOW=0 LF_BREAK=0 LF_GRPFR=2 LF_GRPATTACH=0 LF_ALIGN=0`.
