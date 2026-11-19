# PolySplit-Auto

Reference-free separation of autopolyploid HiFi reads into haplotype piles, and
assembly of each pile into chromosome-scale scaffolds.

The method runs in two stages.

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

## Layout

```
run.sh         stage 1 driver, steps 0-9
scaffold.sh    stage 2 driver, steps 10-11
config.sh      defaults and required variables
bin/           the per-step programs
```
