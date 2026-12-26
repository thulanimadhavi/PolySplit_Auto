# Supplementary material for PolySplit-Auto: reference-free separation of autopolyploid long reads into genome-wide haplotypes using Hi-C

Thulani Hewavithana, Isobel A. P. Parkin, Lingling Jin

> Draft: 5 passages marked _[pending]_ wait on runs that are not finished.

## Contents

- [Supplementary Section S1. Supplementary Methods](#sec-1)
  - [S1.1 Pre-assembly](#sub-s1-1)
  - [S1.2 Copy number, paths and read recruitment](#sub-s1-2)
  - [S1.3 Placements on the primary contigs, and Hi-C contacts](#sub-s1-3)
  - [S1.4 Chromosome grouping](#sub-s1-4)
  - [S1.5 Contig breaking](#sub-s1-5)
  - [S1.6 Energy minimisation](#sub-s1-6)
  - [S1.7 Label alignment](#sub-s1-7)
  - [S1.8 Collapsed unitigs and unplaced reads](#sub-s1-8)
  - [S1.9 Per-bin assembly and scaffolding](#sub-s1-9)
  - [S1.10 Constants and tool versions](#sub-s1-10)
  - [S1.11 Evaluation measures](#sub-s1-11)
  - [S1.12 How the published methods treat collapsed sequence](#sub-s1-12)
  - [S1.13 A test of 5-methylcytosine as a third kind of evidence](#sub-s1-13)
- [Supplementary Section S2. Further results](#sec-2)
- [Supplementary Section S3. Accuracy and haplotype similarity in detail](#sec-3)
- [Table S1. Truth-label coverage: the four-way partition of every sequenced long read.](#table-s1)
- [Table S2. Annealer search effort: restarts and temperature steps against read accuracy.](#table-s2)
- [Table S3. Configuration of the five published baselines.](#table-s3)
- [Table S4. Number of annealing solutions: the full grid, the solution the selector picks, and each solution alone.](#table-s4)
- [Table S5. Reads placed, placed-read accuracy, per-haplotype precision, recall and F1, and read accuracy with unplaced reads scored at chance, for every method.](#table-s5)
- [Table S6. Runtime per method, and PolySplit-Auto per step.](#table-s6)
- [Table S7. The weight $`\lambda`$ and the two terms of the energy, and each step removed alone from the full method.](#table-s7)
- [Table S8. Unitig accuracy and switch error, per chromosome and per haplotype.](#table-s8)
- [Table S9. Recovered chromosome-haplotypes, per output cluster and per scaffold group.](#table-s9)
- [Table S10. Assembly statistics per haplotype bin, seeded against de novo scaffolding, and HapHiC clusters combined into haplotype sets.](#table-s10)
- [Table S11. Read accuracy stratified by haplotype identity and by alignability, for each genome and chromosome, and the alignment between haplotypes.](#table-s11)
- [Table S12. The reference-free application: AlBVR2 input and pipeline output.](#table-s12)
- [Table S13. AlBVR2 assembly statistics per haplotype bin, and seeded against de novo scaffolding.](#table-s13)
- [Table S14. 5-methylcytosine (5mC) as a third kind of evidence, tested on *O. viciifolia*, *H. maculatum* and AlBVR2.](#table-s14)

This file holds the Supplementary Methods (Supplementary Section S1), further results (Supplementary Section S2), a fuller account of how accuracy depends on haplotype similarity (Supplementary Section S3), Supplementary Tables S1 to S14 and Supplementary Figures S1 to S3, which are cited by number in the main text. Throughout, the ploidy is $`K`$, the chromosome number is $`C`$, a haplotype bin is one of the $`K`$ genome-wide sets of reads PolySplit-Auto emits, and read accuracy is the share of all truth-labelled reads placed in the bin matched to their truth haplotype. Where all five benchmark genomes appear in a table they are in the same order: *Onobrychis viciifolia*, sainfoin, $`K=4`$ and $`C=7`$; *Musa acuminata*, dessert banana, $`K=3`$ and $`C=11`$; *Medicago sativa* `Xinjiangdaye', alfalfa, $K=4$ and $C=8$; *Solanum tuberosum* `Désirée', potato, $`K=4`$ and $`C=12`$; and *Hypericum maculatum*, $`K=4`$ and $`C=8`$. Supplementary Tables S12 and S13 and Supplementary Figures S2 and S3 are about AlBVR2, a second *M. sativa* individual with no haplotype-resolved assembly. Supplementary Table S14 is about *O. viciifolia* in panels a to c, *H. maculatum* in panel d and AlBVR2 in panel e. The scripts that produced the tables and figures are in the benchmark folder of the repository, https://github.com/thulanimadhavi/PolySplit_Auto.

<a id="sec-1"></a>

## Supplementary Section S1. Supplementary Methods

The main text summarises each step of PolySplit-Auto. This section gives the commands, presets and full procedure behind each summary, in the order of the main text. Equations 1 and 2 are those of the main text.

<a id="sub-s1-1"></a>

### S1.1 Pre-assembly

The reads are assembled with hifiasm 0.19.8 (Cheng et al., 2021) in two runs. A first run at default settings estimates the read depth of one haplotype. The second run is set to merge the haplotypes: it is given the ploidy (`--n-hap` $`K`$), a homozygous coverage of $`K`$ times that depth (`--hom-cov`), a purge threshold of four fifths of the homozygous coverage (`--purge-max`), purge level 3 (`-l 3`) and a similarity threshold of 0.40 (`-s 0.40`). The unitig graph used is hifiasm's processed unitig graph (`p_utg`), from which small bubbles, short alternative routes between the same two points of the graph, have been removed. The read depth that hifiasm records for each unitig is used in the depth fit below. The same settings were used on all five genomes.

The sequencing input and the two depth estimates of each genome are below; the other inputs are in Table 1 of the main text. For *O. viciifolia* both Hi-C runs deposited with the truth assembly were used here, and for *M. sativa* one of the two.

|  | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* |
|:--|--:|--:|--:|--:|--:|
| Yield (Gb) | 123.4 | 102.1 | 70.4 | 79.4 | 45.8 |
| Read N50 (kb) | 17.2 | 16.1 | 12.6 | 19.1 | 14.9 |
| Hi-C alignments retained (millions) | 326.9 | 525.8 | 251.7 | 872.1 | 291.9 |
| Haploid read depth, hifiasm | 52 | 69 | 22 | 24 | 30 |
| Haploid read depth $`d`$, fitted | 47 | 65 | 19 | 22 | 29 |
| Primary contigs (count) | 2,158 | 574 | 2,083 | 1,741 | 1,352 |

N50 is the length-weighted median read length. Hi-C alignments retained counts read ends, not pairs. The hifiasm depth is its heterozygous coverage estimate from the first run, which configures the second run, and the fitted depth $`d`$ is that of the copy-number classification (Supplementary Section S1.2). The phased haplotype assemblies of *H. maculatum* used as truth are GCA_986264625.1, GCA_986264605.1, GCA_986264615.1 and GCA_986264645.1.

*How the published truth assemblies were phased.* The truth assemblies were built and phased by their authors, not in this work. All five were phased with Hi-C data of the sequenced individual, and none with parental, gamete or genetic-map data: the contigs were assembled with Hi-C-integrated hifiasm or Verkko (Rautiainen et al., 2023), or with Canu (Koren et al., 2017), and assigned to chromosome copies by a Hi-C scaffolder, which was HapHiC, 3D-DNA (Dudchenko et al., 2017), ALLHiC or YaHS (Zhou et al., 2023), with manual curation (Table 1 of the main text). The truth is therefore not independent of the kind of evidence the graded methods use, and two truth assemblies were built with a method that is a baseline here: that of *O. viciifolia* was scaffolded with HapHiC and that of *M. sativa* was phased with ALLHiC. The *H. maculatum* record notes that in each set of four chromosomes three appear to recombine and one is a univalent, a chromosome that does not pair with the others at meiosis.

<a id="sub-s1-2"></a>

### S1.2 Copy number, paths and read recruitment

*Depth fit.* The length-weighted distribution of unitig read depths, taken from the depth tags of the unitig graph, is modelled as a mixture of $`K`$ negative binomial components of means $`d, 2d, \dots, Kd`$ and an exponential component of mean $`d/2`$ for low-depth unitigs, with weights fitted by expectation-maximisation. The value of $`d`$ and the variance-to-mean ratio, chosen from 1.5, 2, 3, 5 and 8, are those of highest likelihood. The only values of $`d`$ tried are local maxima of the distribution after a three-point moving average. A candidate $`d`$ with variance-to-mean ratio $`v`$ is kept only if it remains a peak at the spread expected for a component of mean $`d`$: when the unsmoothed distribution is smoothed with a Gaussian of standard deviation $`\sqrt{vd}`$, its maximum between $`d - \sqrt{vd}`$ and $`d + \sqrt{vd}`$ must lie strictly inside that range.

*Path traversal.* Low-depth unitigs count as neighbours when unitigs are joined into paths, and collapsed unitigs do not, so a collapsed neighbour on the same side does not prevent the joining. A path holds 1.06 to 1.17 unitigs on average across the five genomes.

*Read recruitment.* Each read is aligned to the unitigs with minimap2 (Li, 2018) (`map-hifi` preset, no secondary alignments) and recruited to the unitig of its alignment with the most matching bases.

<a id="sub-s1-3"></a>

### S1.3 Placements on the primary contigs, and Hi-C contacts

All unitigs are aligned to the primary contigs with minimap2 (`asm10` preset), keeping up to 20 secondary alignments that score at least a tenth of the best (`-N 20 -p 0.1`), so that a unitig is placed wherever it matches. Each path inherits the placements of its unitigs and covers every stretch spanned by any of them, with no minimum overlap. Lenient secondary alignments can also place a path at a repeat or a paralogous locus. Secondary alignments are 63.1 to 70.9% of the placements, and rebuilding the intervals from primary alignments alone removes 32.1, 15.8, 66.6, 54.6 and 41.2% of the total cannot-link weight on *O. viciifolia*, *M. acuminata*, *M. sativa*, *S. tuberosum* and *H. maculatum*. Labelling the paths with the intervals built from primary alignments alone gives a read accuracy of 99.0, 92.9, 81.7, 73.7 and 69.0% on the same five genomes, against 99.2, 92.8, 82.0, 74.6 and 69.2% with all placements, so the secondary placements change read accuracy by 0.9 points on *S. tuberosum* and by 0.3 points or less on the others.

The share of primary contig length covered by each number of paths, with all placements counted, is given below. A stretch covered by one path adds no cannot-link weight, and on a stretch covered by more than $`K`$ paths the constraints cannot all be met.

| Genome | Paths covering the stretch (% of primary contig length) 0 | Paths covering the stretch (% of primary contig length) 1 | Paths covering the stretch (% of primary contig length) 2 | Paths covering the stretch (% of primary contig length) 3 | Paths covering the stretch (% of primary contig length) 4 | Paths covering the stretch (% of primary contig length) more than $`K`$ | Mean |
|:--|--:|--:|--:|--:|--:|--:|--:|
| *O. viciifolia* | 0.5 | 58.8 | 16.6 | 6.6 | 7.0 | 10.5 | 4.44 |
| *M. acuminata* | 0.6 | 31.4 | 29.3 | 26.5 |  | 12.2 | 4.29 |
| *M. sativa* | 2.0 | 24.9 | 19.7 | 16.9 | 17.9 | 18.7 | 4.21 |
| *S. tuberosum* | 5.7 | 26.7 | 21.6 | 9.8 | 10.2 | 26.0 | 5.61 |
| *H. maculatum* | 0.3 | 33.7 | 16.7 | 21.5 | 11.2 | 16.6 | 4.38 |

Mean is the mean number of paths over the covered length. *M. acuminata* is triploid, so its four-path stretches are counted under more than $`K`$.

Measured along the paths, 13.3, 7.4, 6.0, 5.0 and 7.7% of the aligned path length on *O. viciifolia*, *M. acuminata*, *M. sativa*, *S. tuberosum* and *H. maculatum* lies on stretches covered by that path alone, and 68.4, 60.2, 54.8, 73.5 and 59.6% on stretches covered by more than $`K`$ paths. The second share is much larger than the share of primary contig length, because a few stretches are covered by hundreds of paths, up to 418.

Hi-C read pairs are aligned to the unitigs with minimap2 in its short-read mode (`sr`). The two ends are aligned separately, so that no insert-size model is imposed, and are paired again by read name. On all five genomes the Hi-C data were given as paired FASTQ files. Only primary alignments at mapping quality 20 or more are kept, and duplicate pairs are not removed. The contact between two unitigs is the number of read pairs with one end on each, summed over unitigs for paths and for primary contigs. For primary contigs each unitig counts once, on the primary contig where its placement has the most matching bases, and a primary contig's total contact is the sum of all contacts of its unitigs.

<a id="sub-s1-4"></a>

### S1.4 Chromosome grouping

The contact between two primary contigs is divided by the geometric mean of their total contacts, the square-root vanilla coverage normalisation of Hi-C contact maps (Rao et al., 2014), which corrects for differences in total contact between contigs, and the resulting graph is partitioned by the Louvain (Blondel et al., 2008) implementation of NetworkX (Hagberg et al., 2008) with random seed 0. The grouping has three steps. First, the resolution (Reichardt and Bornholdt, 2006) is raised through fifteen values, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96 and 128, until no community is longer than the community size limit of half the average chromosome length, or the last value is reached. The limit is met at resolution 16 on *O. viciifolia* and *H. maculatum* and at 8 on *M. sativa*. On *M. acuminata* and *S. tuberosum*, 9 and 7 primary contigs are each longer than the limit, so the last value is reached. The last value is not a tuned constant: ending the grid at 64 or at 256 instead of 128 gives the same final chromosome groups on every genome, except for 0.04% of the primary-contig length on *S. tuberosum* when the grid ends at 64. The average chromosome length is the total extent of the primary contigs, each measured to its furthest unitig placement, divided by $`C`$. Second, communities holding at least 1% of that total are merged pairwise until $`C`$ remain. Each merge joins the pair with the highest enrichment, the number of read pairs between the two communities divided by the number expected from their totals. The expected number is the product of the two communities' total read pairs divided by the total in the graph. Third, each contig outside the $`C`$ chromosome groups joins the group with which its contact, divided by that group's total contact, is highest. A contig with no contact to any of the $`C`$ groups stays a group of its own.

Graded by the truth chromosome of the reads on each group's unitigs, the $`C`$ groups hold 98.3, 93.7, 97.7, 93.2 and 85.7% of their reads from a single chromosome on *O. viciifolia*, *M. acuminata*, *M. sativa*, *S. tuberosum* and *H. maculatum*. Every chromosome is the majority of a group of its own on the first four genomes. On *H. maculatum* 7 of 8 are: chromosome 2 is the majority of two groups, and chromosome 1 is the majority of none, split between the groups of chromosomes 3 and 2.

<a id="sub-s1-5"></a>

### S1.5 Contig breaking

The unitigs whose best placement is on a primary contig are ordered along it, and every boundary between consecutive unitigs that leaves at least 10 Mb of matching bases on each side is a candidate. A candidate splits the contig into two sides, $`X`$ and $`Y`$. Let $`p_X(g)`$ be the share of $`X`$'s contact with other contigs that goes to chromosome group $`g`$, after each group's contact is divided by that group's total contact, and let $`e_X(g) = \max\bigl(p_X(g) - \mathrm{median}_{h}\,p_X(h),\,0\bigr)`$ be its excess. Let $`g^{\ast}`$ and $`g'`$ be the groups with the largest and second largest excess for $`X`$. If $`g^{\ast}`$ is not the contig's own group, $`X`$ is foreign and its score is

```math
\min\left(\frac{e_X(g^{\ast})+\epsilon}{e_X(g')+\epsilon},\; \frac{e_X(g^{\ast})+\epsilon}{e_Y(g^{\ast})+\epsilon}\right), \tag{S1}
```

where $`\epsilon = 0.02`$. A high score means that $`X`$ favours one foreign group over every other group and that $`Y`$ does not favour it too. A contig is cut when its highest score, over all candidates and both sides, reaches the breaking threshold of 2.5. The cut goes at the candidate that maximises a two-sample statistic comparing the two sides' preference for $`g^{\ast}`$ over the contig's own group, $`g_0`$, where $`g^{\ast}`$ is the foreign group of the highest-scoring candidate. For each unitig that has contact with other contigs, let $`f = (e(g^{\ast})+\epsilon)/(e(g^{\ast})+e(g_0)+2\epsilon)`$, where $`e`$ is the excess of that unitig alone. The statistic is the mean of $`f`$ on the foreign side minus its mean on the other side, each weighted by matching bases, multiplied by $`\sqrt{w_X w_Y/(w_X+w_Y)}`$, where $`w_X`$ and $`w_Y`$ are the matching bases of such unitigs on the two sides. Both parts are then tested again, the foreign part with $`g^{\ast}`$ as its own group, and a cut whose two sides end in the same group is dropped. Grouping and breaking alternate until no contig is cut, for at most five rounds.

<a id="sub-s1-6"></a>

### S1.6 Energy minimisation

Before the search, $`W`$ and $`R`$ are both divided by $`\sum_{ij}|W_{ij}|`$ over the whole genome, which leaves the minimiser and $`\lambda`$ unchanged and puts every genome on the same energy scale. The paths of a chromosome group form a graph with an edge wherever $`W_{ij} - \lambda R_{ij}`$ is non-zero, and each connected component of this graph is minimised on its own; a path with no edge stays unlabelled. On every genome, summed over the chromosome groups whose largest component has at least 150 paths, the largest components hold 99.7% or more of the reads on paths that have an edge:

| Genome | Groups | Reads on paths (%) largest component | Reads on paths (%) other components | Reads on paths (%) paths with no edge | Reads on paths (%) other groups |
|:--|--:|--:|--:|--:|--:|
| *O. viciifolia* | 7 | 96.40 | 0.23 | 3.03 | 0.34 |
| *M. acuminata* | 11 | 98.80 | 0.01 | 1.03 | 0.16 |
| *M. sativa* | 8 | 99.25 | 0.05 | 0.50 | 0.20 |
| *S. tuberosum* | 12 | 95.18 | 0.20 | 4.47 | 0.15 |
| *H. maculatum* | 7 | 88.79 | 0.02 | 3.21 | 7.97 |

Groups is the number of chromosome groups whose largest component has at least 150 paths. Largest component sums the largest component of each of these groups, and other components sums their remaining components of two or more paths. Other groups are the paths of every remaining chromosome group; on *H. maculatum* only seven chromosome groups have a component of 150 paths. A chromosome group has 1 to 7 components of two or more paths.

*Balance within chromosome groups.* The weight $`\lambda`$ makes $`\sum|W|`$ and $`\lambda\sum R`$ equal over all pairs of paths, but the energy holds only the pairs within a chromosome group, and there the two are not equal. Their ratio, $`\lambda\sum R/\sum|W|`$ over the pairs of one group, is above 1 where the cannot-link evidence outweighs the Hi-C evidence:

| Genome | Within chromosome groups (%) $`\sum\vert W\vert `$ | Within chromosome groups (%) $`\sum R`$ | $`\lambda\sum R/\sum\vert W\vert `$ all groups | $`\lambda\sum R/\sum\vert W\vert `$ lowest group | $`\lambda\sum R/\sum\vert W\vert `$ highest group |
|:--|--:|--:|--:|--:|--:|
| *O. viciifolia* | 65.2 | 77.8 | 1.19 | 0.99 | 1.63 |
| *M. acuminata* | 60.7 | 88.9 | 1.46 | 0.88 | 3.01 |
| *M. sativa* | 68.8 | 45.7 | 0.66 | 0.60 | 0.82 |
| *S. tuberosum* | 57.5 | 67.5 | 1.18 | 0.74 | 7.79 |
| *H. maculatum* | 57.3 | 75.4 | 1.32 | 0.56 | 2.42 |

Within chromosome groups is the share of each genome-wide sum that lies between two paths of the same chromosome group. All groups is the ratio over every such pair, and lowest and highest are over the $`C`$ chromosome groups. The highest group of *S. tuberosum* holds 6.6% of the reads on paths and 0.3% of $`\sum|W|`$; its next highest group is at 1.89.

Within the chromosome groups the cannot-link evidence therefore outweighs the Hi-C evidence on four genomes, and the Hi-C evidence outweighs it on *M. sativa*.

The minimisation is simulated annealing (Kirkpatrick et al., 1983) with Metropolis acceptance (Metropolis et al., 1953), from random labels. Each of 60 steps proposes one random relabelling of every path, in random order. The energy spread of a path is the difference between its highest and lowest energy over the $`K`$ labels. The temperature falls geometrically from half the mean energy spread of the component's paths to a thousandth of that value. Each of 40 random restarts, or three for components of at most four paths, is followed by two local searches, alternated until neither improves. Iterated conditional modes (Besag, 1986) moves each path to its best label in turn. A block move in the style of Kernighan and Lin (1970) takes runs of 2, 4, 8 and more paths adjacent along a primary contig, overlapping by half, and whole contigs, and applies the best of the $`K!`$ relabellings to each run if it lowers the energy. The restart with the lowest energy is kept. Supplementary Table S2 varies the number of restarts and of temperature steps.

*Solution selection.* One run over all chromosome groups gives one labelling of the genome, a `solution`. The search is stochastic, so it is repeated with eleven random seeds and one solution is kept whole. Chromosome groups share no energy terms, so the best labelling of each group could instead be chosen separately; this changes read accuracy by at most 0.3 points (Supplementary Section S2), and whole solutions are kept because they are simpler. A solution is rejected when a chromosome group holding at least 0.2% of the reads on paths has reads in fewer than $`K`$ labels, which caps the accuracy on that chromosome at about $`(K-1)/K`$. Of the rest, the solution with the lowest total energy is selected; if all are rejected, the one with the fewest such groups is kept, ties broken by energy.

*Consensus.* The consensus of the ablation combines the eleven solutions in place of selecting one: for each pair of paths, the fraction of the eleven solutions that give them the same label, minus $`1/K`$, is used in place of $`W`$ with $`R = 0`$ and partitioned by the same annealer.

<a id="sub-s1-7"></a>

### S1.7 Label alignment

For every pair of chromosome groups joined by at least 200 Hi-C contacts, the contacts between label $`a`$ of one group and label $`b`$ of the other are counted into a $`K \times K`$ table. Each cell is converted to the standardised residual $`(O - \hat{O})/\sqrt{\hat{O} + 1}`$, where $`O`$ is the observed count and $`\hat{O}`$ the count expected from the row and column totals, and each of the $`K!`$ ways of matching the labels of the two groups is scored by the sum of its matched cells. Each group starts as a set of its own, and the pairs are taken in decreasing order of the margin between their best and second-best matching. When a pair links two different sets, the labels of all groups in one set are permuted by the best matching and the two sets are joined; a pair within one set is skipped. The connected components within one group (Supplementary Section S1.6) are labelled separately and are not aligned to each other.

<a id="sub-s1-8"></a>

### S1.8 Collapsed unitigs and unplaced reads

A collapsed unitig's chromosome group is that of the primary contig where its placement has the most matching bases. Its Hi-C contacts with the labelled unitigs of that group are summed for each bin and divided by the length of the unitigs it contacts in that bin. The unitig goes to the highest-scoring bins, as many as its copy number but no more than the bins it contacts. Contacts with other chromosome groups are ignored, because they do not indicate which copies of this chromosome the unitig belongs to. In the read partition that is assembled, the reads of a collapsed unitig are distributed among its bins by a hash of the read name. A read stays unplaced when it aligns to no unitig or when its unitig has no label: a discarded low-depth unitig, a path that aligns to no primary contig or has no edge, or a collapsed unitig with no contact to labelled sequence.

<a id="sub-s1-9"></a>

### S1.9 Per-bin assembly and scaffolding

The reads of each bin are assembled with hifiasm 0.19.8 at default settings. Contigs shorter than 200 kb are removed, because they carry a large share of the assembly's error $`k`$-mers (Supplementary Section S2), and the remaining contigs, the bin contigs, are scaffolded with HapHiC (Zeng et al., 2024). The Hi-C pairs are aligned once to the contigs of all $`K`$ bins together with BWA-MEM (Li, 2013) (`-5SP`), so that the copies of a locus in different bins compete for each read; duplicates are marked with SAMBLASTER (Faust and Hall, 2014) and removed together with unmapped, secondary and supplementary records, and alignments are filtered with HapHiC (mapping quality 1, `--nm 3`). Each bin then receives the pairs whose two ends both lie on its own bin contigs. Each bin contig is aligned to the primary contigs of the pre-assembly with minimap2 (`asm10`) and takes the stage-B chromosome group with which it shares the most matching bases; HapHiC receives these groups as its starting partition, which its reassignment step can refine. This is called seeded scaffolding. In the de novo comparison (Supplementary Tables S10b and S13b), HapHiC clusters the contigs itself from the same Hi-C alignment, at its default settings on the five benchmark genomes and, on AlBVR2, with all contigs entering its clustering (`--Nx 100`) and at the value it selects from a wider range of its inflation parameter, 3.0 to 20.0 in steps of 0.5; this parameter sets how finely it clusters. At its default settings, and with `--Nx 100` at the default inflation range of 1.1 to 3.0, HapHiC returns no clustering of eight groups on any AlBVR2 bin.

<a id="sub-s1-10"></a>

### S1.10 Constants and tool versions

Every constant takes the same value on all five benchmark genomes and on AlBVR2.

| Step | Constant | Value | How it was set |
|:--|:--|:--|:--|
| Pre-assembly | Purge level; similarity threshold | `-l 3`; `-s 0.40` | one recipe for every genome |
| Pre-assembly | Purge threshold | four fifths of the homozygous coverage | the same ratio on every genome |
| Copy number | Variance-to-mean ratios tried | 1.5, 2, 3, 5, 8 | a search grid: the likelihood fit selects the value for each genome |
| Copy number | Mean of the low-depth component | $`d/2`$ | fixed in the mixture model, not fitted |
| Copy number | Low-depth threshold | $`0.5d`$ | the midpoint between zero copies and one |
| Copy number | Shortest low-depth unitig kept | 20 kb | set for memory and not for accuracy; without it *M. sativa* has 63,773 paths and $`W`$ and $`R`$ grow from 1 to 30 GB |
| Placement | Secondary alignments | up to 20, score at least 0.1 of the best | deliberately permissive, since the placements enter as weights and are not thresholded; set on *S. tuberosum* and *M. sativa*, before the other three genomes were run |
| Hi-C contacts | Lowest mapping quality kept | 20 | chosen on *S. tuberosum* and *M. sativa* before the other three genomes were run, and not chosen again on the benchmark; mean read accuracy over the five genomes is 84.2, 83.7, 83.6 and 83.3% at 1, 10, 20 and 30 |
| Grouping | Louvain resolutions | 15 values from 1 to 128 | a search grid, not a tuned value: ending it at 64 or 256 changes at most 0.04% of the primary-contig length (Supplementary Section S1.4) |
| Grouping | Community size limit | half the average chromosome length | chosen on the benchmark genomes |
| Grouping | Smallest community merged | 1% of the total length | set when the grouping step was written; not varied on the benchmark genomes |
| Breaking | Matching bases on each side of a cut | at least 10 Mb | set with the breaking step, which was developed on the benchmark genomes |
| Breaking | $`\epsilon`$ in Equation S1 | 0.02 | a small constant that keeps the ratio finite |
| Breaking | Breaking threshold | 2.5 | chosen on the benchmark genomes |
| Breaking | Rounds of grouping and breaking | at most 5 | an upper bound: the loop stops at the first round that makes no cut |
| Labelling | Weight $`\lambda`$ of $`R`$ | $`\sum\vert W\vert /\sum R`$, per genome | derived from the data, not tuned |
| Annealing | Temperature steps | 60 | fixed with the annealer (sensitivity in Supplementary Table S2) |
| Annealing | Restarts | 40, or 3 for at most 4 paths | the best energy stops improving by 40 on *S. tuberosum* and *M. sativa*, and 160 gives the same energy; not tuned on accuracy (sensitivity in Supplementary Table S2) |
| Annealing | Temperature range | half the mean spread to 1/1000 of it | fixed with the annealer |

| Step | Constant | Value | How it was set |
|:--|:--|:--|:--|
| Selection | Solutions | 11 | not tuned: one solution is as accurate as eleven (Supplementary Table S4) |
| Selection | Smallest chromosome group checked | 0.2% of the reads on paths | set with the check, to ignore fragments |
| Label alignment | Contacts between two chromosome groups | at least 200 | set with the step, which was developed on the benchmark genomes |
| Assembly | Shortest contig kept | 200 kb | shorter contigs hold a large share of the error $`k`$-mers (Section S2); no other value was tried |
| Scaffolding | HapHiC alignment filter | mapping quality 1, `--nm 3` | the filter given in the HapHiC documentation |

| Tool | Version | Used for |
|:--|:--|:--|
| hifiasm | 0.19.8 (r603) | pre-assembly and assembly of each bin |
| minimap2 | 2.31 (r1302) | read recruitment, placements, Hi-C alignment, chromosome groups of bin contigs, truth labels, window identity |
| NetworkX | 3.2.1 | Louvain grouping |
| NumPy, SciPy | 1.26.4, 1.13.1 | depth fit, annealing (Harris et al., 2020; Virtanen et al., 2020) |
| samtools | 1.24 | BAM input and filtering (Danecek et al., 2021) |
| seqkit | 2.13.0 | extraction of the reads of each bin |
| BWA-MEM | 0.7.19 (r1273) | Hi-C alignment for scaffolding |
| SAMBLASTER | 0.1.26 | duplicate marking for scaffolding |
| HapHiC | 1.0.7 | scaffolding and baseline |
| chromap | 0.2.7; 0.3.2 (r518) | Hi-C alignment inside GPhase; inside C-Phasing, which ships its own copy (Zhang et al., 2021) |
| C-Phasing | 0.3.2.r312 (commit 2b49cb4) | baseline |
| GPhase | commit a922103 (19 October 2026) | baseline |
| ALLHiC | commit 4710d96 (20 October 2024) | baseline |
| PHap | 1.1.0 | baseline |
| partig | the copy shipped with GPhase, commit a922103 | allele table for ALLHiC (Li, 2022) |
| compleasm | 0.2.10 (miniprot 0.18) | completeness on the BUSCO set embryophyta_odb12; miniprot (Li, 2023) is its aligner |
| Merqury | 1.4.1 | consensus quality value |

<a id="sub-s1-11"></a>

### S1.11 Evaluation measures

*Unitig level.* The graded unitig length is the length of the labelled unitigs that carry truth-labelled reads. Unitig accuracy is the share of this length whose label matches the majority truth haplotype of those reads. Switch error treats each truth haplotype of each chromosome as one phase block and counts every change of bin between consecutive placed reads in truth order, per megabase and per pair of consecutive reads, because genomes sampled at different read densities are not comparable per megabase alone.

*Haplotype identity.* Each truth-labelled read falls in the 100 kb window of its truth haplotype that contains its alignment midpoint. A window's `best-covering` other haplotype is the haplotype of the same chromosome, apart from its own, that covers most of it. A window's `identity` is its alignment identity to that haplotype, $`1 - \mathtt{de}`$, where `de` is the per-base divergence that minimap2 reports. Its `alignability` is the share of the window that the alignments of the other haplotypes of that chromosome cover, averaged over those haplotypes.

*Assembly level.* Completeness is the share of the BUSCO genes of embryophyta_\allowbreak odb12 (Manni et al., 2021) found complete by compleasm (Huang and Li, 2023), and consensus quality is the Merqury quality value (Rhie et al., 2020). A `scaffold group` is the set of contigs that HapHiC orders into one scaffold. The assembled length of a bin is the total length of its contigs of at least 200 kb (Supplementary Section S1.9). The anchored fraction is the share of assembled length anchored into scaffold groups, and it is quoted with their number. Each bin was also scaffolded de novo, with HapHiC clustering the contigs itself (Supplementary Section S1.9). For comparison, the scaffolds of the HapHiC baseline were combined into $`K`$ haplotype sets (Supplementary Table S10c). HapHiC emits $`CK`$ clusters and does not say which clusters on different chromosomes belong to the same haplotype, so each cluster was labelled with the truth haplotype of the majority of its reads and the clusters of each chromosome were matched to the $`K`$ haplotypes; set $`j`$ is the scaffolds of the clusters matched to haplotype $`j`$. This uses the truth assembly, which PolySplit-Auto is never given.

*Precision, recall and F1.* Precision, recall and F1 are computed for each truth haplotype after the same per-chromosome Hungarian matching as read accuracy, and macro-averaged over haplotypes (Supplementary Table S5). The matching keeps the best $`K`$ clusters of each chromosome. Reads in the other clusters, like unplaced reads, lower recall but not precision, so precision, and with it F1, is not comparable between methods that emit different numbers of clusters. Recall is close to read accuracy.

<a id="sub-s1-12"></a>

### S1.12 How the published methods treat collapsed sequence

The published methods differ in how they treat sequence the assembler collapsed. ALLHiC keeps only the strongest Hi-C link between a collapsed contig and the contigs of single haplotypes, so that the contig joins one cluster, and its authors report that it tolerates about 20% of collapsed sequence (Zhang et al., 2019). HapHiC sets aside contigs that look collapsed, by Hi-C link density, or by read depth when it is given the assembly graph, before clustering, and afterwards reassigns those with enough Hi-C links, each to a single cluster (Zeng et al., 2024). C-Phasing has an optional step that detects collapsed contigs by read depth and duplicates them into several clusters (Zhang et al., 2025). PHap classifies unitig sequence by read depth as present in one to four copies, assigns a collapsed unitig to that many clusters and divides its reads among them at random (Xiao et al., 2026). GPhase identifies collapsed unitigs by copy number, supplied by the user or estimated from the long reads with popCNV (Zhang, 2020), clusters the other unitigs first, and then assigns each collapsed unitig by its contacts with those clusters and its homology to them (Du et al., 2026).

<a id="sub-s1-13"></a>

### S1.13 A test of 5-methylcytosine as a third kind of evidence

High-fidelity reads can carry calls of 5-methylcytosine, a chemical modification of cytosine, so on *O. viciifolia* a term $`\nu P_{ij}`$, called the coupling, was added to $`W_{ij} - \lambda R_{ij}`$ in Equation 2 of the main text. It is positive when two paths that cover the same interval have more similar methylation levels there than such a pair typically does, and $`\nu`$ is set by the rule that fixes $`\lambda`$, scaled by the share of cannot-link pairs that $`P`$ reaches. Eleven solutions were generated with the term, eleven without, and eleven for each of three shuffled-partner controls, which redistribute the same coupling values over randomly chosen pairs of paths. A second and cheaper test was run on *H. maculatum*, asking only whether the evidence is present, without changing any label. For every pair of paths covering a shared interval, methylation levels were compared at the sites the two have in common, and the resulting separation of same-label from different-label pairs was measured as the area under the receiver operating characteristic curve, against a permutation null. Both thresholds it needs, the read depth required to call a site and the number of shared sites required to score a pair, were set at the median of their own distribution. This test uses no truth labels, so it measures whether the signal exists rather than whether using it would help. A third test was run on AlBVR2, whose 5-methylcytosine calls come from nanopore reads of the same individual. The truth-free test was applied first, and the term was then added to the energy as on *O. viciifolia*: eleven solutions were generated with the term, eleven without, and eleven for one shuffled-partner control, which redistributes the same coupling values over randomly chosen cannot-link pairs. AlBVR2 has no truth assembly, so each solution was compared with the solution without the term at the same random number stream, the sequence of random numbers set by one seed, over paths of the same chromosome group. The truth-free test finds the signal (area under this curve 0.669 against a permutation null of 0.500 $`\pm`$ 0.007), but the term places 85.9% of reads in the same bin as the solution without it and the shuffled control places 86.0%, which is also the agreement between two solutions without the term at different random number streams. The term is not part of the method: the released code leaves $`\nu`$ at zero and no other result in this paper used it. _[pending] The results are in Supplementary Table S14. [Table S14 is to be replaced by the rerun with the current steps: its no-coupling arm averages 94.8% on O. viciifolia, against 98.3% for the mean of eleven solutions in Table 3 of the main text.]_

<a id="sec-2"></a>

## Supplementary Section S2. Further results

This section gives in full the results that the main text summarises in a sentence.

*Unitig accuracy and switch error.* Unitig accuracy over graded length runs from 73.6% on *H. maculatum* to 97.3% on *O. viciifolia*, with 81.0 to 94.2% of the unitig graph labelled, and placed-read accuracy is 1.9 to 3.7 points above it on every genome. Both rest on the same truth-labelled reads, so this agreement is not an independent check (Supplementary Table S8). Switch error is lowest on *O. viciifolia* and *M. acuminata*, 5.5 and 14.3 switches per megabase, and highest on *H. maculatum*, 81.5. Per megabase it understates *S. tuberosum*, whose truth-labelled reads are sampled at 784 per megabase against 1,645 for *M. sativa*; per pair of consecutive reads its rate, 7.2%, is the highest of the five. The majority vote over graph neighbours lowers switch error on every genome, from 6.1, 17.9, 46.7, 55.5 and 85.3 to 5.5, 14.3, 45.2, 54.3 and 81.5 switches per megabase on the five genomes, and changes read accuracy by 0.1 points or less (Supplementary Table S8d). The read partition that is assembled, in which the reads of a collapsed unitig are distributed among its bins, has a read accuracy of 99.1, 92.8, 81.3, 74.8 and 69.1% on the five genomes in the order of Table 1 of the main text, against 99.2, 92.8, 82.0, 74.6 and 69.2% for the graded partition. Of all long reads, with or without a truth label, the graded partition places 96.1, 98.4, 91.0, 94.6 and 90.9%.

*The truth filter and selection per chromosome group.* A read receives a truth label when its best alignment to the truth assembly has mapping quality 20 or more. With the filter at 1, which admits reads that the truth places with less certainty, the read accuracy of PolySplit-Auto is 97.0, 91.1, 79.7, 68.4 and 66.9% on the five genomes in the order of Table 1; with the filter at 60 it is 99.3, 93.1, 83.2, 75.1 and 69.2%, against 99.2, 92.8, 82.0, 74.6 and 69.2% at 20. PolySplit-Auto has the highest read accuracy on every genome at both filter settings (table below). Selecting the lowest-energy labelling of each chromosome group separately, in place of one whole solution, gives 99.2, 93.0, 81.9, 74.9 and 69.2%.

| Filter | Method | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* | Mean |
|--:|:--|--:|--:|--:|--:|--:|--:|
| 1 | PolySplit-Auto | 97.0 | 91.1 | 79.7 | 68.4 | 66.9 | 80.6 |
|  | C-Phasing | 95.7 | 63.7 | 78.0 | 60.3 | 65.0 | 72.5 |
|  | HapHiC | 96.0 | 77.4 | 77.2 | 57.0 | 51.6 | 71.8 |
|  | GPhase | 75.9 | 77.0 | 68.0 | 60.1 | 48.3 | 65.9 |
|  | PHap | 51.7 | 53.9 | 57.9 | 47.9 | 47.4 | 51.8 |
|  | ALLHiC | 29.7 | 34.0 | 24.2 | 13.7 | 25.3 | 25.4 |
| 60 | PolySplit-Auto | 99.3 | 93.1 | 83.2 | 75.1 | 69.2 | 84.0 |
|  | C-Phasing | 98.8 | 66.0 | 82.0 | 69.2 | 69.0 | 77.0 |
|  | HapHiC | 99.2 | 80.7 | 81.2 | 66.4 | 54.0 | 76.3 |
|  | GPhase | 77.5 | 80.1 | 71.4 | 68.2 | 51.3 | 69.7 |
|  | PHap | 54.4 | 55.9 | 61.4 | 54.8 | 51.7 | 55.6 |
|  | ALLHiC | 30.5 | 35.8 | 25.2 | 15.9 | 29.4 | 27.4 |

Read accuracy (%) with a truth label given to reads whose best alignment to the truth assembly has mapping quality of at least 1 or at least 60, in place of 20. The read assignments are those of Table 2 of the main text; only the truth labels change. PHap is shown in the grading used in the main text.

*GPhase with one cluster for every unitig.* GPhase places some unitigs in more than one cluster, and in Table 2 of the main text these are left unassigned. With each such unitig given the first cluster that GPhase lists for it, GPhase places 99.5, 85.8, 92.5, 88.7 and 86.9% of the truth-labelled reads on the five genomes in the order of Table 1, against 99.3, 85.6, 87.6, 84.4 and 85.5%, and its read accuracy is 78.2, 79.5, 73.1, 68.2 and 51.8%, against 78.2, 79.4, 70.3, 67.5 and 51.3%. PolySplit-Auto stays above it on every genome. GPhase's recovered chromosome-haplotypes under this rule are 27, 30, 31, 43 and 29 at the 10% threshold, the same as in Table 2 of the main text, and 27, 30, 31, 44 and 30 at the 5% threshold, where it then ties with PolySplit-Auto on *S. tuberosum* (44 each) in place of leading 46 to 44 (Supplementary Table S9a).

*Recovered chromosome-haplotypes under other rules.* The counts of every method at the 5% and 10% thresholds, and the number of chromosome-haplotypes claimed by two or more clusters, are in Supplementary Table S9a. At the 5% threshold GPhase recovers more chromosome-haplotypes than PolySplit-Auto on *S. tuberosum* and the same number on *H. maculatum*, while PolySplit-Auto recovers the same number at both thresholds on every genome. Neither threshold asks how pure a cluster is, and a genome-wide bin holds about $`1/K`$ of every chromosome, so a bin reaches the threshold on nearly every chromosome whatever it contains. Supplementary Table S9d therefore repeats the count under a majority rule, in which a cluster claims a chromosome-haplotype only when that haplotype also holds more than half of the cluster's reads on that chromosome. PolySplit-Auto then recovers 161 of the 173 chromosome-haplotypes, against 154 for C-Phasing, 152 for HapHiC, 149 for GPhase, 131 for PHap and 7 for ALLHiC; it recovers as many as or more than every other method on four genomes, and on *S. tuberosum* GPhase recovers 42 against 39. The control with no Hi-C information measures what the rules give to bins that carry no contact signal: it recovers 130 of the 173 chromosome-haplotypes under the 10% rule and 60 under the majority rule, against 167 and 161 for the full method.

*C-Phasing with its rescue of collapsed contigs.* C-Phasing has an optional step that detects collapsed contigs by read depth and places copies of them in further clusters. It was applied to the clusters of the C-Phasing runs of Table 2 of the main text, with the collapsed unitigs detected from the read depth recorded in the unitig graph, and a read on a unitig placed in several clusters was assigned to one of them at random. The step detected 203, 232, 1,524, 3,766 and 579 collapsed unitigs on the five genomes in the order of Table 1 and added 3, 100, 127, 1,820 and 86 copies. The read accuracy of C-Phasing with the step is 98.6, 65.6, 80.2, 68.0 and 68.4%, against 98.6, 65.6, 80.7, 68.5 and 68.6% without it.

*The assemblies.* Assembling and scaffolding each bin recovers all 28, 33 and 32 chromosome-haplotypes of *O. viciifolia*, *M. acuminata* and *M. sativa*, 43 of 48 on *S. tuberosum* and 27 of 32 on *H. maculatum*, with every scaffolded base graded against the truth assembly (Supplementary Table S9). The share of a scaffold group's length on the chromosome-haplotype it claims is at least 90.3% on *O. viciifolia*, 57.7% on *M. acuminata* and 67.6% on *M. sativa*, and is below 50% for 12 of the 48 groups of *S. tuberosum* and 1 of the 28 of *H. maculatum*. *H. maculatum* cannot reach a complete set, because its four bins yield 8, 6, 7 and 7 scaffold groups where 8 are expected, 28 groups for 32 chromosome-haplotypes. Of the length in contigs of at least 200 kb, 98.8 to 100.0% is anchored into scaffolds, BUSCO completeness ranges from 85.4% on the weakest *S. tuberosum* bin to 97.5% on the strongest *O. viciifolia* bin, and the consensus quality value ranges from 62.4 to 70.0 (Supplementary Table S10). The quality value is computed from the error $`k`$-mers, the $`k`$-mers of an assembly that are absent from the reads. Contigs shorter than 200 kb are removed because the error $`k`$-mers are concentrated in them: on the five benchmark genomes they are 2.5 to 17.9% of the length assembled for a bin and carry 29.5 to 74.6% of its error $`k`$-mers, 8 to 52 times as many per megabase as the longer contigs. HapHiC emits chromosome-haplotype clusters and no genome-wide bins, so to compare assemblies its clusters were combined into $`K`$ haplotype sets using the truth assembly, which PolySplit-Auto is never given. The mean BUSCO completeness of those sets is 63.1 to 92.8% across the five genomes, against 87.6 to 96.7% for the PolySplit-Auto bins: it is 3.9 to 24.5 points lower on four genomes and on par on *M. sativa*, 88.6% against 89.2%; their consensus quality is 62.5 to 70.8 (Supplementary Table S10c).

*Control with no Hi-C information.* The total number of contacts in the real Hi-C contact table was counted. That many contacts were then drawn, the two ends of each chosen independently among all unitigs with probability proportional to unitig length. Draws whose two ends fell on the same unitig were discarded, which removed 0.02 to 0.38% of them on the five genomes, and the remaining draws were counted per unitig pair to give the randomised contact table. One random seed was used. The method was then run unchanged from the chromosome grouping onward (Table 3 of the main text).

*Each step removed alone.* Removing one step from the full method changes read accuracy by $`-3.8`$ to $`+0.8`$ points (Supplementary Table S7b). The largest losses are 3.8 points on *M. acuminata* without label alignment, 2.7 on *M. sativa* without collapsed-unitig binning and 2.2 on *H. maculatum* without the finer grouping. Some removals raise read accuracy: by 0.8 points on *M. acuminata* without the low-depth unitigs and by 0.4 on *S. tuberosum* without the finer grouping. On *O. viciifolia* contig breaking can be removed at no cost, because label alignment then matches the labels of the part of the misjoined primary contig that lies in the wrong chromosome group to those of its own chromosome; with both removed read accuracy is 97.2%. With contig breaking and the finer grouping both removed, read accuracy is 99.2, 94.1, 81.9, 74.7 and 68.5% on the five genomes.

*The annealer's search effort.* Varying the number of restarts from 5 to 80 and the number of temperature steps from 15 to 120 moves read accuracy by at most 0.4 points on every genome: 99.1 to 99.2% on *O. viciifolia*, 92.8 to 93.1% on *M. acuminata*, 81.8 to 82.1% on *M. sativa*, 74.6 to 75.0% on *S. tuberosum* and 69.0 to 69.3% on *H. maculatum* (Supplementary Table S2).

*The two tuned constants chosen leave-one-genome-out.* The community size limit and the breaking threshold were chosen on the five benchmark genomes, so each genome was also graded with the two constants chosen without it. The full method was run at twelve settings, the community size limit at 0.25, 0.5, 1 and 2 times the average chromosome length and the breaking threshold at 1.5, 2.5 and 4, and for each genome the setting with the highest mean read accuracy on the other four was applied to it. That setting is a community size limit of 0.5 and a breaking threshold of 4 when any genome other than *M. sativa* is held out. When *M. sativa* is held out, the limits of 0.25 and 0.5 tie at a breaking threshold of 4, with a mean of 84.3% on the other four genomes, and the limit of 0.25 was applied. Read accuracy on the held-out genome is 99.2% on *O. viciifolia*, 94.0% on *M. acuminata*, 81.9% on *M. sativa*, 74.8% on *S. tuberosum* and 69.2% on *H. maculatum*, against 99.2, 92.8, 82.0, 74.6 and 69.2% at the setting used in this paper, a limit of 0.5 and a breaking threshold of 2.5. Over the twelve settings read accuracy spans 95.4 to 99.2% on *O. viciifolia*, 91.9 to 94.0% on *M. acuminata*, 81.7 to 82.0% on *M. sativa*, 74.6 to 74.9% on *S. tuberosum* and 66.3 to 69.3% on *H. maculatum*. On *H. maculatum*, read accuracy is below the 68.6% of C-Phasing at five of the six settings with a limit of 1 or 2, and above it at all six settings with a limit of 0.25 or 0.5.

*AlBVR2.* The pipeline returns four haplotype bins, each of which assembles into eight scaffold groups, and the four assemblies span 705.8 to 725.2 Mb in contigs of at least 200 kb; the shorter contigs, 12.2 to 12.6% of the length assembled for a bin, are removed. Seeded scaffolding, which starts from the method's chromosome groups (Supplementary Section S1.9), anchors all of each bin's remaining length into scaffold groups, against 78.2 to 85.7% when the same contigs and the same contact data are scaffolded without them. BUSCO completeness is 93.5 to 94.5% and the consensus quality value 64.4 to 65.4 across the four bins (Supplementary Table S13). Two baselines were given the same unitigs and the same contact data. C-Phasing, asked for eight chromosome groups of four haplotypes, returns 32 scaffolds of 49 to 115 Mb that together hold 2.81 Gb (Supplementary Figure S3), against 2.87 Gb for the four PolySplit-Auto assemblies. It numbers the four scaffolds of each chromosome group separately, so the scaffolds are not linked into genome-wide haplotypes. HapHiC, asked for 32 clusters, returns no chromosome-scale clusters. Its Markov clustering has an inflation parameter that controls how finely the unitigs are divided, and it places all 2.56 Gb of the unitigs it clusters in one cluster at every inflation from 1.1 to 5.0. Inflation 7.5 is the first setting tested that gives at least 32 clusters, and one of its 34 clusters holds 2.34 Gb, or 91% of the clustered length. At inflation 10 one cluster still holds 1.97 Gb. No inflation passes its cluster-length check, so no scaffolds are written. The same holds when all unitigs enter its clustering (`--Nx 100`), at inflation ranges of 1.1 to 3.0 and of 3.0 to 20.0.

*AlBVR2 without the cannot-link term.* AlBVR2 has no truth assembly, so the effect of the cannot-link term was measured as agreement between labellings. Eleven annealing solutions were computed with $`\lambda = 0`$ on the must-link weights and chromosome groups of the method, and compared with its eleven annealing solutions, before selection and the later steps. Two solutions were compared by the share of reads on labelled paths that they put in the same bin, after matching the bins of the two solutions within each chromosome group by the Hungarian algorithm. On average, a solution with $`\lambda = 0`$ and the solution with $`\lambda`$ from the same random seed agree on 59.6% of these reads (57.0 to 62.4% over the eleven seeds). Two solutions of the method agree on 89.3% (88.8 to 90.0% over the 55 pairs), and two solutions with $`\lambda = 0`$ on 95.6% (91.1 to 99.1%). The cannot-link term therefore changes the labelling of AlBVR2 by more than the variation between solutions; without a truth assembly this does not show which labelling is more accurate. _[pending] [Table S14e gives 86.0% for two AlBVR2 solutions from the earlier run; it is replaced with the rest of Table S14.]_

<a id="sec-3"></a>

## Supplementary Section S3. Accuracy and haplotype similarity in detail

The main text summarises how read accuracy depends on how similar the haplotypes are. This section gives the comparison in full. Identity and alignability are defined in Supplementary Section S1.11, and the stratified numbers are from Supplementary Table S11 or Supplementary Figure S1.

Read accuracy should be lowest where the haplotypes are hardest to tell apart, and the clearest test is within a single chromosome, whose own accuracy is then held fixed. On chromosome 5 of *H. maculatum*, which the method resolves at 80.5% accuracy, read accuracy falls from 89.8% in windows at 96 to 97% identity to the best-covering other haplotype to 66.8% in windows above 99.5%. Chromosome 2, which the method does not resolve, at 53.0%, shows the reverse: 26.1 to 50.2% in the windows below 98% identity, which hold most of its reads, against 98.1 to 99.4% above it. The relationship is therefore also reported per chromosome (Supplementary Table S11b).

Identity is measured only where the haplotypes align, so the trend could instead reflect which windows carry an identity at all; cross-tabulating the two separates them. In *M. acuminata* windows with an alignability of at least 95%, over 1.88 million truth-labelled reads, accuracy falls monotonically with identity, from 97.2% below 95% identity to 59.2% above 99.5%. Measured inside an alignability band and against each chromosome's own accuracy, reads in near-identical windows, those at 99.5% identity or more, fall below their chromosome's accuracy on four genomes in every alignability band with enough reads to be reported, except *M. acuminata* at 75 to 95%, by up to 6.2 points on *O. viciifolia*, 16.2 on *M. acuminata*, 23.5 on *S. tuberosum* and 31.5 on *M. sativa*. This is a different measure from the accuracy by identity stratum of the main text, on which *O. viciifolia* stays at 88.9% or more. On *M. acuminata* and *S. tuberosum* the shortfall is largest in the band of highest alignability, the opposite of what a residual alignability effect would produce. *H. maculatum* is the exception: there near-identical windows are more accurate than their chromosome (Supplementary Table S11f), accuracy does not fall with identity, and it is lowest, 55.2%, in the band of 25 to 50% alignability, against 69.8 to 77.9% in the other alignability bands.

The low coverage of haplotype 1 of chromosome 1 in Supplementary Table S11d, 44.5%, is not typical of the genome. Measured for every chromosome copy, the share of its length covered by another copy of the same chromosome has a median of 94.3% on *H. maculatum*, against 70.7% on *O. viciifolia*, 85.1% on *M. acuminata*, 76.6% on *M. sativa* and 93.6% on *S. tuberosum*. The low values belong to one haplotype of each chromosome: haplotype 1 is covered over 44.5 to 77.5% on the eight chromosomes, and 22 of the other 24 haplotypes over 92.4 to 97.5%; the two exceptions are 72.1 and 75.0%. This is the pattern the record of the truth assembly describes, three chromosomes that recombine and one univalent in each set of four.

The errors follow this pattern. With the bins matched to the truth haplotypes within each chromosome, the divergent haplotype has 3.2% of its reads in the bin of another haplotype and 16.7% unplaced, and the three similar haplotypes each have 23.1 to 27.8% of their reads in the bins of the other two; these exchanges make up 78% of the mislabelled reads (table below). Haplotype 3 holds 41.6% of all errors, in part because on chromosome 2, which the chromosome grouping does not resolve, its accuracy is 1.4%.

Of the 16.7% of haplotype 1 reads that are unplaced, 14.3 points are on paths that align to a primary contig but receive no label, because that contig joins none of the chromosome groups. These are 1,026 unitigs of 42.3 Mb in total and a median length of 40 kb, and they are repeat-like: each aligns to a median of 21 primary contigs, the limit on reported placements, against 2 for labelled unitigs of the same length, and recruits reads at a median depth of 56 against 16. Of those between 20 and 120 kb, 97% have no Hi-C contact with a chromosome group, against 60% of labelled unitigs. Of the 1,026, 808 have no link in the unitig graph, and labelling the others from their graph neighbours, repeated until no further unitig is reached, labels 90 of them and places reads that are 31.8% correct, so these reads are left unplaced. Only 11.5% of the unplaced reads of haplotype 1 lie in windows that the other haplotypes cover over less than a quarter of their length, so the sequence is not specific to that haplotype.

| Truth haplotype | Reads (thousands) | Correct (%) | In the bin of another haplotype (%) | Unplaced (%) |
|:--|--:|--:|--:|--:|
| 1 (divergent) | 1,082 | 80.1 | 3.2 | 16.7 |
| 2 | 733 | 74.6 | 24.5 | 1.0 |
| 3 | 836 | 49.3 | 36.0 | 14.6 |
| 4 | 655 | 70.5 | 28.8 | 0.7 |

In the bin of another haplotype counts the bins matched to any of the other three haplotypes, the divergent one included, so for haplotypes 2 to 4 it exceeds the 23.1 to 27.8% that lie in the bins of the other two similar haplotypes.

<a id="table-s1"></a>

### Supplementary Table S1. Truth-label coverage: the four-way partition of every sequenced long read.

| Quantity | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* |
|:--|--:|--:|--:|--:|--:|
| Long reads sequenced | 7,124,735 | 6,265,683 | 5,542,606 | 4,124,274 | 4,067,540 |
| Aligning to a chromosome-haplotype | 6,617,542 | 5,953,637 | 4,958,997 | 4,124,021 | 4,040,993 |
| Truth-labelled, at MAPQ 20 or more | 5,999,407 | 5,568,992 | 4,503,949 | 2,242,004 | 3,306,775 |
| No alignment (%) | 0.3 | 0.0 | 0.2 | 0.0 | 0.7 |
| Off-chromosome (%) | 6.9 | 5.0 | 10.4 | 0.0 | 0.0 |
| Low MAPQ (%) | 8.7 | 6.1 | 8.2 | 45.6 | 18.1 |
| Truth-labelled (%) | 84.2 | 88.9 | 81.3 | 54.4 | 81.3 |

The first three rows are counts of reads and the last four are percentages of all long reads. Aligning to a chromosome-haplotype counts reads whose best alignment to the truth assembly is on a chromosome-haplotype sequence at any mapping quality, and truth-labelled counts those of them at mapping quality at least 20, which is the denominator of every accuracy figure in this paper. No alignment, reads with no alignment to the truth assembly; off-chromosome, reads aligning only to unplaced scaffolds, organelles or a haplotype index above the ploidy; low MAPQ, reads on a chromosome-haplotype at mapping quality below 20. The last four rows partition every long read and sum to 100 to within rounding. The truth assemblies of *S. tuberosum* and *H. maculatum* contain only the 48 and 32 chromosome-haplotype sequences, so their off-chromosome row is zero by construction.

<a id="table-s2"></a>

### Supplementary Table S2. Annealer search effort: restarts and temperature steps against read accuracy.

| Restarts | Temperature steps | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* |
|--:|--:|--:|--:|--:|--:|--:|
| 5 | 60 | 99.2 | 93.0 | 81.8 | 74.7 | 69.0 |
| 10 | 60 | 99.2 | 93.0 | 81.9 | 74.8 | 69.2 |
| 20 | 60 | 99.2 | 93.0 | 82.1 | 74.9 | 69.2 |
| 40$`^{\ast}`$ | 60 | 99.2 | 92.8 | 82.0 | 74.6 | 69.2 |
| 80 | 60 | 99.1 | 93.0 | 82.0 | 74.9 | 69.2 |
| 40 | 15 | 99.2 | 93.0 | 81.9 | 74.6 | 69.1 |
| 40 | 30 | 99.2 | 93.1 | 81.9 | 75.0 | 69.3 |
| 40 | 120 | 99.2 | 93.0 | 81.9 | 74.7 | 69.2 |

Read accuracy (%) over all truth-labelled reads. Restarts is the number of random restarts the annealer makes on each connected component, temperature steps the number of temperatures in the geometric schedule (Supplementary Section S1.6). Every setting runs the full eleven-solution search and the same truth-free selection, so each cell is a complete run of the method. The row marked $`\ast`$ is the setting used for every other result in this paper.

<a id="table-s3"></a>

### Supplementary Table S3. Configuration of the five published baselines.

**(a) What each baseline was given and how it was run**

| Method | Setting | Value |
|:--|:--|:--|
| C-Phasing | Assembly input | the unitig sequences of the same unitig graph |
| C-Phasing | Hi-C alignment | its own mapper step, chromap --preset hic -q 0 |
| C-Phasing | Arguments | -n C:K, which requests C chromosome groups of K haplotypes each |
| C-Phasing | Other settings | published defaults of cphasing pipeline, version 0.3.2.r312 |
| C-Phasing | Read assignment | each read takes the cluster of the unitig it aligns to best; the clusters are those of its hyperpartition step |
| C-Phasing | Configuration beyond this | none; C and K are the only arguments the tool requires |
| C-Phasing | AlBVR2 | given the Hi-C read pairs of the alignment made for HapHiC, with duplicates removed; the scaffolds are those of its scaffolding step |
| HapHiC | Assembly input | the unitig sequences of the hifiasm unitig graph of the pre-assembly, the same file PolySplit-Auto uses |
| HapHiC | Hi-C alignment | bwa mem -5SP, samblaster, HapHiC filter_bam --nm 3 |
| HapHiC | Clusters requested | $`CK`$: 28, 33, 32, 48, 32 in genome order |
| HapHiC | Other settings | published defaults of haphic pipeline; on AlBVR2 also run with the upper limit of the inflation range raised from 3.0 to 10, in steps of 0.5, and `--Nx` at its default of 80, and with `--Nx 100` at inflation ranges of 1.1 to 3.0 and of 3.0 to 20.0 |
| HapHiC | Read assignment | long reads aligned to the unitigs with minimap2 (map-hifi, no secondary alignments); each read takes the cluster of the unitig it aligns to best; a unitig left as a scaffold of its own counts as unplaced |
| HapHiC | Configuration beyond this | none; the cluster count is the only argument the tool requires |
| GPhase | Assembly input | the same unitig graph and its GFA |
| GPhase | Hi-C alignment | chromap --preset hic -q 0 --remove-pcr-duplicates |
| GPhase | Copy number | its own popCNV step on the same long reads (Zhang, 2020) |
| GPhase | Arguments | --n_chr C and --n_hap K |
| GPhase | Other settings | published defaults of gphase pipeline |
| GPhase | Read assignment | the same read alignment as for HapHiC; each read takes the haplotype cluster of its unitig, and a unitig placed in more than one cluster is left unassigned |
| GPhase | Configuration beyond this | none; C and K are the only arguments the tool requires |
| PHap | Assembly input | the same unitig graph and primary contigs; its own assembly step was skipped so that it receives the identical assembly |
| PHap | Hi-C alignment | the alignment made for HapHiC on the same unitigs, reused |
| PHap | Arguments | --chr_num C, --top_n K, single-haplotype read depth per genome (panel b) |
| PHap | Other settings | the commands of its published pipeline document, which set mt2t --match_ratio_query to 0.2 where the built-in default is 0.1 |
| PHap | ONT input | required by its interface: the Oxford Nanopore (ONT) reads of the genome on four genomes (the duplex reads only on *O. viciifolia*) and an empty file on *H. maculatum*, which has none; PHap partitions the high-fidelity reads without them, so they do not change the graded partition |
| PHap | Output modes | two read lists per cluster, graded both ways (panel b) |
| PHap | Configuration beyond this | the depth parameter was set per genome; no other setting was varied |
| ALLHiC | Assembly input | the same unitig graph and the same filtered Hi-C alignment as HapHiC |
| ALLHiC | Allele table | the allele pairs written by the GPhase run on the same unitigs, which GPhase derives from the partig pairs, at $`k`$-mer size 17, minimizer window size 17, maximum $`k`$-mer occurrence 60 and minimum $`k`$-mer similarity 0.7, by filtering them and expanding them over the unitig graph: 77,212, 120,262, 668,470, 1,962,536 and 85,135 pairs in genome order |
| ALLHiC | Why an external allele table | allhic alleles produces no output in any of the four builds tested |
| ALLHiC | Partition size | $`CK`$ |
| ALLHiC | Read assignment | the same read alignment as for HapHiC; each read takes the cluster of the unitig it aligns to best |
| ALLHiC | Configuration beyond this | the link thresholds and the allele-table source were varied on *O. viciifolia*; the published defaults score highest and are the setting tabulated (panel d) |

**(b) PHap: the depth parameter and the two output modes**

| Genome | Single-haplotype depth given | Clusters emitted | Multi-assigned reads (%) | Read accuracy strict | Read accuracy first |
|:--|--:|--:|--:|--:|--:|
| *O. viciifolia* | 52 | 28 | 9.0 | 51.4 | 53.4 |
| *M. acuminata* | 68 | 44 | 20.2 | 49.3 | 55.3 |
| *M. sativa* | 22 | 32 | 26.2 | 51.5 | 59.8 |
| *S. tuberosum* | 24 | 48 | 35.1 | 49.0 | 53.8 |
| *H. maculatum* | 30 | 32 | 41.0 | 38.2 | 49.8 |
| *S. tuberosum*, depth 28 | 28 | 48 |  | 47.3 | 51.5 |
| Mean over the five genomes |  |  |  | 47.9 | 54.4 |

**(c) ALLHiC: the clusters it emits against the partition size requested**

| Genome | Partition size requested | Clusters emitted | Reads placed | Placed-read accuracy | Read accuracy |
|:--|--:|--:|--:|--:|--:|
| *O. viciifolia* | 28 | 6 | 75.9 | 40.5 | 30.7 |
| *M. acuminata* | 33 | 1 | 98.9 | 35.3 | 34.9 |
| *M. sativa* | 32 | 42 | 63.4 | 39.4 | 25.0 |
| *S. tuberosum* | 48 | 70 | 25.0 | 63.1 | 15.7 |
| *H. maculatum* | 32 | 3 | 87.0 | 31.3 | 27.2 |

**(d) ALLHiC parameter sweep on O. viciifolia**

| Setting | Clusters emitted | Purity | Read accuracy |
|:--|--:|--:|--:|
| published defaults: `--minLinks` 3, `--maxLinkDensity` 2, `--minREs` 10 and 25 | 6 | 40.6 | 30.7 |
| `--minLinks` 1 | 48 | 71.8 | 17.7 |
| `--maxLinkDensity` 50 | 12 | 26.2 | 26.1 |
| no allele table, unpruned | 8 |  | 25.6 |

C, chromosome number; K, ploidy; genome order is *O. viciifolia*, *M. acuminata*, *M. sativa*, *S. tuberosum*, *H. maculatum*. A cluster in this table is an output cluster of the baseline, the unit it emits. Depths are read depths, cluster counts and partition sizes are counts, and every other number is a percentage. Reads placed is the share of truth-labelled reads given any cluster, placed-read accuracy the share of those placed reads matched to their truth haplotype, read accuracy their product. Purity is the share of reads on each cluster's majority haplotype, without the per-chromosome matching. In panel b, single-haplotype depth is the mode of the 10 kb window depth histogram of the long reads aligned to the primary contigs, which is the parameter PHap's dosage analysis step takes and which its released code fixes at 28. It is estimated separately from the hifiasm depth of Supplementary Section S1.1 and differs from it by one on *M. acuminata*. Strict keeps only reads assigned to exactly one cluster, and first keeps the first assignment of a read claimed by several. Multi-assigned is the share of PHap's assigned reads claimed by more than one cluster, recorded at the measured depth only. The *S. tuberosum* row at depth 28 is that genome run at the released value; the other *S. tuberosum* row, at the measured value, is the one tabulated in the main text. In panel d the three non-default settings are those tested and purity is not recorded for the unpruned run.

<a id="table-s4"></a>

### Supplementary Table S4. Number of annealing solutions: the full grid, the solution the selector picks, and each solution alone.

**(a) Read accuracy against the number of annealing solutions**

| Solutions | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* | Mean |
|--:|--:|--:|--:|--:|--:|--:|
| 1 | 99.2 | 93.0 | 82.1 | 74.7 | 69.2 | 83.64 |
| 3 | 99.2 | 93.0 | 81.7 | 74.7 | 69.2 | 83.56 |
| 5 | 99.2 | 92.8 | 81.7 | 74.6 | 69.2 | 83.50 |
| 7 | 99.2 | 92.8 | 82.0 | 74.6 | 69.2 | 83.56 |
| 9 | 99.2 | 92.8 | 82.0 | 74.6 | 69.2 | 83.56 |
| 11$`^{\ast}`$ | 99.2 | 92.8 | 82.0 | 74.6 | 69.2 | 83.56 |

**(b) The best setting for each genome against the setting used**

| Genome | Best number of solutions | Read accuracy there | Read accuracy at eleven | Difference |
|:--|--:|--:|--:|--:|
| *O. viciifolia* | 1 | 99.2 | 99.2 | +0.0 |
| *M. acuminata* | 1 | 93.0 | 92.8 | −0.2 |
| *M. sativa* | 1 | 82.1 | 82.0 | −0.1 |
| *S. tuberosum* | 1 | 74.7 | 74.6 | −0.1 |
| *H. maculatum* | 1 | 69.2 | 69.2 | +0.0 |

**(c) Which solution the selector picks at each setting**

| Genome | Solution selected as candidates are added |
|:--|:--|
| *O. viciifolia* | $`n\ge1`$: the first solution, $`n\ge3`$: solution 3, $`n\ge9`$: solution 8 |
| *M. acuminata* | $`n\ge1`$: the first solution, $`n\ge3`$: solution 3, $`n\ge5`$: solution 4 |
| *M. sativa* | $`n\ge1`$: the first solution, $`n\ge3`$: solution 3, $`n\ge7`$: solution 7 |
| *S. tuberosum* | $`n\ge1`$: the first solution, $`n\ge3`$: solution 2, $`n\ge5`$: solution 5 |
| *H. maculatum* | the first solution at every setting |

**(d) Read accuracy of each of the eleven solutions, taken through the full method**

| Solution | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* |
|--:|--:|--:|--:|--:|--:|
| 1 | 99.2 | 93.0 | 82.1 | 74.7 | 69.2 |
| 2 | 99.2 | 93.0 | 82.0 | 74.7 | 69.1 |
| 3 | 99.2 | 93.0 | 81.7 | 74.8 | 69.1 |
| 4 | 99.2 | 92.8 | 81.9 | 74.9 | 69.3 |
| 5 | 99.2 | 93.1 | 81.9 | 74.6 | 69.2 |
| 6 | 99.2 | 93.0 | 82.0 | 74.7 | 69.2 |
| 7 | 99.2 | 93.0 | 82.0 | 74.7 | 69.1 |
| 8 | 99.2 | 93.0 | 82.0 | 74.8 | 69.1 |
| 9 | 99.2 | 93.0 | 81.9 | 74.8 | 69.0 |
| 10 | 99.2 | 93.0 | 81.9 | 74.9 | 69.3 |
| 11 | 99.2 | 93.0 | 82.0 | 74.9 | 69.2 |
| Range | 0.0 | 0.3 | 0.4 | 0.3 | 0.3 |

Read accuracy (%) over all truth-labelled reads. The selector is the solution selection of Supplementary Section S1.6, and Solutions is the number $`n`$ of annealing solutions it is given. These are the first $`n`$ of the eleven annealing solutions of the run reported in the main text, and every other input is identical, so each cell is a complete run of the method from selection onward. The row marked $`\ast`$ is the setting used for every other result in this paper. Difference in panel b is read accuracy at eleven minus read accuracy at that genome's best setting; where several settings share the best accuracy the smallest is listed. In panel c the eleven solutions are numbered in the order they were generated. In panel d each solution alone is given to the selector and then to label alignment, the majority vote and collapsed-unitig binning; Range is the highest minus the lowest of the eleven.

<a id="table-s5"></a>

### Supplementary Table S5. Reads placed, placed-read accuracy, per-haplotype precision, recall and F1, and read accuracy with unplaced reads scored at chance, for every method.

**(a) Read accuracy decomposed, and the macro-averaged values**

| Method | Clusters | Reads placed | Placed-read accuracy | Read accuracy | Precision | Recall | macro-F1 |
|:--|--:|--:|--:|--:|--:|--:|--:|
| **O. viciifolia** |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 100.0 | 99.2 | 99.2 | 99.2 | 99.2 | 99.2 |
| C-Phasing | 28 | 99.5 | 99.1 | 98.6 | 99.8 | 98.6 | 99.2 |
| HapHiC | 28 | 99.2 | 99.8 | 99.0 | 99.8 | 99.0 | 99.4 |
| GPhase | 28 | 99.3 | 78.8 | 78.2 | 96.3 | 78.2 | 86.3 |
| PHap | 28 | 99.6 | 53.7 | 53.4 | 67.9 | 53.4 | 59.1 |
| ALLHiC | 6 | 75.9 | 40.5 | 30.7 | 54.9 | 30.3 | 28.6 |
| **M. acuminata** |  |  |  |  |  |  |  |
| PolySplit-Auto | 3 | 100.0 | 92.8 | 92.8 | 92.9 | 92.8 | 92.8 |
| C-Phasing | 28 | 98.7 | 66.5 | 65.6 | 83.4 | 65.6 | 73.2 |
| HapHiC | 33 | 91.9 | 87.0 | 80.0 | 98.6 | 79.9 | 88.2 |
| GPhase | 33 | 85.6 | 92.7 | 79.4 | 97.8 | 79.4 | 87.6 |
| PHap | 44 | 99.2 | 55.8 | 55.3 | 72.9 | 55.4 | 62.7 |
| ALLHiC | 1 | 98.9 | 35.3 | 34.9 | 35.2 | 34.9 | 34.7 |
| **M. sativa** |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 98.0 | 83.7 | 82.0 | 83.6 | 82.0 | 82.8 |
| C-Phasing | 32 | 91.7 | 88.0 | 80.7 | 88.2 | 80.7 | 84.3 |
| HapHiC | 32 | 90.9 | 87.9 | 79.9 | 88.1 | 79.9 | 83.8 |
| GPhase | 32 | 87.6 | 80.2 | 70.3 | 80.5 | 70.3 | 75.0 |
| PHap | 32 | 92.8 | 64.5 | 59.8 | 68.5 | 59.9 | 63.8 |
| ALLHiC | 42 | 63.4 | 39.4 | 25.0 | 48.4 | 25.0 | 32.1 |
| **S. tuberosum** |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 96.6 | 77.3 | 74.6 | 77.1 | 75.0 | 75.9 |
| C-Phasing | 48 | 88.9 | 77.1 | 68.5 | 83.0 | 68.8 | 75.2 |
| HapHiC | 48 | 86.9 | 75.6 | 65.7 | 81.4 | 66.1 | 72.9 |
| GPhase | 48 | 84.4 | 79.9 | 67.5 | 88.2 | 68.0 | 76.8 |
| PHap | 48 | 88.7 | 60.7 | 53.8 | 69.5 | 53.8 | 60.6 |
| ALLHiC | 70 | 25.0 | 63.1 | 15.7 | 72.3 | 15.1 | 24.8 |
| **H. maculatum** |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 90.5 | 76.5 | 69.2 | 75.0 | 68.6 | 71.4 |
| C-Phasing | 31 | 86.4 | 79.4 | 68.6 | 80.1 | 68.4 | 73.3 |
| HapHiC | 32 | 73.7 | 74.2 | 54.7 | 80.1 | 55.6 | 65.3 |
| GPhase | 20 | 85.5 | 60.0 | 51.3 | 64.6 | 51.8 | 57.1 |
| PHap | 32 | 88.0 | 56.6 | 49.8 | 61.9 | 48.3 | 54.0 |
| ALLHiC | 3 | 87.0 | 31.3 | 27.2 | 24.0 | 23.0 | 17.2 |

**(b) Read accuracy with the unplaced reads of each method scored at chance**

| Method | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* | Mean |
|:--|--:|--:|--:|--:|--:|--:|
| PolySplit-Auto | 99.2 | 92.8 | 82.5 | 75.4 | 71.6 | 84.3 |
| C-Phasing | 98.7 | 66.0 | 82.8 | 71.3 | 72.0 | 78.2 |
| HapHiC | 99.2 | 82.7 | 82.2 | 69.0 | 61.3 | 78.9 |
| GPhase | 78.4 | 84.2 | 73.4 | 71.4 | 54.9 | 72.5 |
| PHap | 53.5 | 55.6 | 61.6 | 56.6 | 52.8 | 56.0 |
| ALLHiC | 36.7 | 35.3 | 34.1 | 34.5 | 30.4 | 34.2 |

Each value is the read accuracy of panel a plus $`1/K`$ of the share of truth-labelled reads the method left unplaced, the accuracy those reads would have if placed at random. It removes the advantage that read accuracy gives a method that places more reads.

**(c) Precision, recall and F1 of each haplotype**

| Method | Precision 1 | Precision 2 | Precision 3 | Precision 4 | Recall 1 | Recall 2 | Recall 3 | Recall 4 | F1 1 | F1 2 | F1 3 | F1 4 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| **O. viciifolia** |  |  |  |  |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 99.0 | 99.3 | 98.9 | 99.5 | 99.4 | 99.0 | 99.0 | 99.2 | 99.2 | 99.1 | 99.0 | 99.4 |
| C-Phasing | 99.8 | 99.9 | 99.6 | 99.9 | 98.9 | 98.6 | 98.3 | 98.7 | 99.3 | 99.2 | 98.9 | 99.3 |
| HapHiC | 99.7 | 99.9 | 99.7 | 99.9 | 99.3 | 98.8 | 98.9 | 98.9 | 99.5 | 99.4 | 99.3 | 99.4 |
| GPhase | 99.9 | 98.7 | 88.1 | 98.7 | 80.6 | 82.1 | 76.0 | 74.2 | 89.2 | 89.6 | 81.6 | 84.7 |
| PHap | 54.5 | 79.4 | 75.6 | 62.3 | 56.0 | 52.6 | 46.7 | 58.2 | 55.2 | 63.3 | 57.7 | 60.2 |
| ALLHiC | 47.3 | 34.2 | 99.7 | 38.5 | 37.2 | 14.9 | 1.5 | 67.5 | 41.6 | 20.7 | 2.9 | 49.0 |
| **M. acuminata** |  |  |  |  |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 89.5 | 95.6 | 93.6 |  | 92.3 | 92.6 | 93.5 |  | 90.9 | 94.1 | 93.5 |  |
| C-Phasing | 72.0 | 88.5 | 89.7 |  | 67.4 | 61.6 | 67.9 |  | 69.6 | 72.6 | 77.3 |  |
| HapHiC | 96.2 | 99.9 | 99.8 |  | 81.6 | 74.2 | 83.9 |  | 88.3 | 85.2 | 91.2 |  |
| GPhase | 98.0 | 99.0 | 96.6 |  | 82.8 | 74.4 | 81.0 |  | 89.8 | 84.9 | 88.1 |  |
| PHap | 67.5 | 75.8 | 75.2 |  | 51.5 | 65.5 | 49.1 |  | 58.5 | 70.3 | 59.4 |  |
| ALLHiC | 34.9 | 34.7 | 36.0 |  | 29.6 | 29.5 | 45.5 |  | 32.1 | 31.9 | 40.2 |  |
| **M. sativa** |  |  |  |  |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 83.0 | 85.3 | 83.0 | 83.3 | 83.3 | 83.2 | 79.1 | 82.3 | 83.2 | 84.2 | 81.0 | 82.8 |
| C-Phasing | 88.5 | 88.8 | 86.7 | 88.9 | 79.8 | 82.6 | 79.0 | 81.3 | 83.9 | 85.6 | 82.7 | 84.9 |
| HapHiC | 85.5 | 90.0 | 87.2 | 89.8 | 81.6 | 79.4 | 78.1 | 80.5 | 83.5 | 84.4 | 82.4 | 84.9 |
| GPhase | 83.8 | 80.6 | 78.4 | 79.2 | 76.0 | 69.5 | 65.3 | 70.5 | 79.7 | 74.6 | 71.3 | 74.6 |
| PHap | 76.2 | 66.0 | 65.1 | 66.6 | 60.4 | 59.6 | 55.8 | 63.8 | 67.4 | 62.7 | 60.1 | 65.2 |
| ALLHiC | 63.2 | 54.8 | 36.0 | 39.6 | 22.2 | 23.2 | 30.7 | 23.8 | 32.9 | 32.6 | 33.1 | 29.7 |
| **S. tuberosum** |  |  |  |  |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 78.9 | 76.4 | 71.5 | 81.5 | 74.9 | 80.8 | 73.7 | 70.6 | 76.9 | 78.5 | 72.6 | 75.7 |
| C-Phasing | 83.1 | 83.1 | 80.8 | 85.0 | 68.8 | 74.4 | 66.8 | 65.4 | 75.3 | 78.5 | 73.1 | 73.9 |
| HapHiC | 80.4 | 81.7 | 79.6 | 84.1 | 68.8 | 69.7 | 65.6 | 60.4 | 74.2 | 75.2 | 71.9 | 70.3 |
| GPhase | 87.7 | 91.9 | 85.1 | 88.2 | 66.7 | 73.2 | 70.4 | 61.8 | 75.8 | 81.5 | 77.1 | 72.7 |
| PHap | 67.1 | 68.3 | 68.1 | 74.4 | 45.4 | 55.6 | 58.1 | 56.2 | 54.2 | 61.3 | 62.7 | 64.1 |
| ALLHiC | 70.2 | 63.8 | 68.4 | 86.9 | 17.6 | 9.8 | 10.9 | 22.0 | 28.2 | 17.0 | 18.7 | 35.2 |
| **H. maculatum** |  |  |  |  |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 87.7 | 76.3 | 69.0 | 67.0 | 80.1 | 74.6 | 49.3 | 70.5 | 83.7 | 75.5 | 57.5 | 68.7 |
| C-Phasing | 99.6 | 78.2 | 76.1 | 66.4 | 75.4 | 73.5 | 53.3 | 71.5 | 85.8 | 75.8 | 62.7 | 68.9 |
| HapHiC | 86.7 | 82.9 | 81.9 | 69.0 | 46.2 | 64.7 | 56.4 | 55.3 | 60.3 | 72.6 | 66.8 | 61.4 |
| GPhase | 75.9 | 69.8 | 52.2 | 60.5 | 48.0 | 54.2 | 50.0 | 55.1 | 58.8 | 61.0 | 51.1 | 57.7 |
| PHap | 89.9 | 49.2 | 59.4 | 49.0 | 64.3 | 45.8 | 39.2 | 43.7 | 75.0 | 47.4 | 47.3 | 46.2 |
| ALLHiC | 31.8 | 7.9 | 27.5 | 28.9 | 69.7 | 0.0 | 0.0 | 22.4 | 43.7 | 0.0 | 0.0 | 25.2 |

All values are percentages except Clusters, which is the number of output clusters the method emitted. Reads placed is the share of truth-labelled reads given any cluster; placed-read accuracy is the share of those placed reads whose cluster was matched to their truth haplotype by the per-chromosome Hungarian matching; read accuracy is their product. Precision, recall and F1 are macro-averaged over haplotypes in panel a and given per truth haplotype, numbered 1 to $`K`$, in panel c. Unplaced reads occupy their own column of the confusion matrix, so they enter recall and not precision, and precision is read together with the Clusters column. The haplotype 4 columns are empty for *M. acuminata*, which is triploid. PHap is shown in its first-assignment mode.

<a id="table-s6"></a>

### Supplementary Table S6. Runtime per method, and PolySplit-Auto per step.

**(a) Per method, the separation step and end to end**

| Method | Separation step | End to end | Alignments reused |
|:--|--:|--:|:--|
| **O. viciifolia** |  |  |  |
| PolySplit-Auto | 0:15 | 12:27 | none |
| C-Phasing | 0:03 | 10:19 | read alignment, 6:18 |
| HapHiC | 0:04 | 21:47 | none |
| GPhase | 1:00 | 22:39 | none |
| PHap | 26:03 | 93:34 | Hi-C alignment, 15:24 |
| ALLHiC | 0:01 | 22:04 | Hi-C alignment 15:24, long-read alignment 6:18 |
| **M. acuminata** |  |  |  |
| PolySplit-Auto | 0:07 | 6:29 | none |
| C-Phasing | 0:07 | 7:05 | read alignment, 1:47 |
| HapHiC | 0:08 | 11:39 | none |
| GPhase | 1:19 | 11:59 | none |
| PHap | 24:33 | 80:27 | Hi-C alignment, 9:43 |
| ALLHiC | 0:00 | 12:04 | Hi-C alignment 9:43, long-read alignment 1:47 |
| **M. sativa** |  |  |  |
| PolySplit-Auto | 1:32 | 6:36 | none |
| C-Phasing | 0:06 | 4:28 | read alignment, 1:43 |
| HapHiC | 0:10 | 14:49 | none |
| GPhase | 1:33 | 7:47 | none |
| PHap | 14:15 | 141:00 | Hi-C alignment, 12:55 |
| ALLHiC | 0:01 | 15:27 | Hi-C alignment 12:55, long-read alignment 1:43 |
| **S. tuberosum** |  |  |  |
| PolySplit-Auto | 1:19 | 13:54 | none |
| C-Phasing | 0:05 | 6:55 | read alignment, 2:21 |
| HapHiC | 0:23 | 23:02 | none |
| GPhase | 2:17 | 21:55 | none |
| PHap | 19:49 | n/a | not recorded |
| ALLHiC | 0:01 | 23:38 | Hi-C alignment 20:18, long-read alignment 2:21 |
| **H. maculatum** |  |  |  |
| PolySplit-Auto | 0:31 | 4:28 | none |
| C-Phasing | 0:06 | 3:35 | read alignment, 1:47 |
| HapHiC | 0:09 | 6:32 | none |
| GPhase | 1:23 | 10:12 | none |
| PHap | 12:58 | 29:44 | Hi-C alignment, 4:35 |
| ALLHiC | 0:01 | 6:43 | Hi-C alignment 4:35, long-read alignment 1:47 |

**(b) PolySplit-Auto per step, from the timestamps in its log**

| Genome | Alignment reads | Alignment unitigs | Alignment Hi-C | Separation | Grading | Total | Reads and Hi-C (%) |
|:--|--:|--:|--:|--:|--:|--:|--:|
| *O. viciifolia* | 5:00 | 0:38 | 6:32 | 0:15 | 0:01 | 12:29 | 92.4 |
| *M. acuminata* | 1:31 | 0:13 | 4:35 | 0:07 | 0:01 | 6:30 | 93.8 |
| *M. sativa* | 1:29 | 0:27 | 3:07 | 1:32 | 0:02 | 6:38 | 69.3 |
| *S. tuberosum* | 2:03 | 0:20 | 10:06 | 1:19 | 0:03 | 13:58 | 87.0 |
| *H. maculatum* | 1:34 | 0:08 | 2:14 | 0:31 | 0:01 | 4:30 | 84.4 |

Hours:minutes. The pre-assembly, which every method shares, is not included in any time. Separation step is the step that differs between tools: for PolySplit-Auto everything after the pre-assembly and the alignments, that is path traversal, the intervals, chromosome grouping, the must-link and cannot-link weights, the eleven annealing solutions and their combination, the binning of collapsed unitigs and the propagation of labels to reads; the prepare and hyperpartition steps for C-Phasing, after its own Hi-C alignment; haphic pipeline for HapHiC; the GPhase pipeline after its chromap and popCNV steps; cluster and phase_reads for PHap; and prune and partition for ALLHiC. End to end is wall clock to a read partition and includes every alignment the method needs. An alignment that was reused and not recomputed is counted at the time it originally took, and the Alignments reused column names it and gives that time. All runs were made on one 64-core machine shared with other jobs, at 28 threads for PolySplit-Auto, 32 for C-Phasing, 8 for HapHiC's pipeline step and 10 to 12 for PHap, so the times are affected by the other jobs and are not normalised by thread number. PHap's logs contain restarted attempts, of which only the final successful one is timed, and idle time waiting for a download of nanopore reads is excluded. PHap's end-to-end total on *S. tuberosum* is n/a, not determined, because its upstream stages carry no stage log. ALLHiC's prune and partition are not timestamped in its logs and come from output file times. PolySplit-Auto was timed with the eleven annealing solutions combined by consensus (Supplementary Section S1.6) in place of selection. _[pending] [The timed run did not include contig breaking, the finer grouping, the low-depth unitigs, label alignment or the majority vote; retime the final method and update panels a and b and the run-time sentence of the main text.]_ _[pending] Selection, collapsed-unitig binning and propagation to reads together take 42 to 91 seconds per genome, so the times of the method differ from these by under two minutes._ The columns of panel b are the three alignments, that is the long reads to the unitig graph, the unitigs to the primary contigs and the Hi-C library to the unitig graph; the separation itself, which is the Separation step column of panel a; and our grading of the result against the truth assembly. Total is the wall clock of the whole run, grading included, which the end-to-end column of panel a excludes; each step is truncated to the minute, so the steps need not sum to the total. Reads and Hi-C is the sum of the long-read and Hi-C alignment columns as a percentage of the total.

<a id="table-s7"></a>

### Supplementary Table S7. The weight $`\lambda`$ and the two terms of the energy, and each step removed alone from the full method.

**(a) Read accuracy with $`\lambda`$ halved, doubled and set to zero, and with the must-link weights removed**

| Setting | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* | Mean |
|:--|--:|--:|--:|--:|--:|--:|
| $`\lambda`$, the full method | 99.2 | 92.8 | 82.0 | 74.6 | 69.2 | 83.6 |
| $`0.5\,\lambda`$ | 99.2 | 93.0 | 82.1 | 74.5 | 69.3 | 83.6 |
| $`2\,\lambda`$ | 98.9 | 92.8 | 81.7 | 75.0 | 69.1 | 83.5 |
| $`\lambda = 0`$, no cannot-link term | 99.3 | 89.8 | 82.1 | 70.8 | 69.3 | 82.3 |
| $`W = 0`$, cannot-link term alone | 42.7 | 63.1 | 31.1 | 40.9 | 41.8 | 43.9 |
| $`\lambda`$ of the genome | 0.441 | 0.313 | 0.436 | 0.404 | 0.461 |  |

Read accuracy (%) over all truth-labelled reads. Each setting is eleven annealing solutions on the chromosome groups of the method, followed by selection and every later step of the method; only $`\lambda`$ and $`W`$ differ. $`\lambda`$ of the genome is $`\sum|W|/\sum R`$.

**(b) Read accuracy with one step removed from the full method**

| Step removed | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* | Mean |
|:--|--:|--:|--:|--:|--:|--:|
| None, the full method | 99.2 | 92.8 | 82.0 | 74.6 | 69.2 | 83.6 |
| Contig breaking | 99.2 | 92.0 | 82.0 | 74.9 | 69.2 | 83.5 |
| Finer grouping | 99.2 | 93.0 | 82.1 | 75.0 | 67.0 | 83.3 |
| Low-depth unitigs | 98.7 | 93.6 | 81.4 | 73.1 | 68.2 | 83.0 |
| Selection | 99.2 | 93.0 | 81.9 | 74.8 | 69.2 | 83.6 |
| Label alignment | 98.3 | 89.0 | 82.0 | 74.9 | 68.6 | 82.6 |
| Majority vote | 99.1 | 92.7 | 81.9 | 74.5 | 69.2 | 83.5 |
| Collapsed-unitig binning | 99.0 | 92.7 | 79.3 | 73.2 | 68.7 | 82.6 |
| Contig breaking and label alignment | 97.2 |  |  |  |  |  |
| Contig breaking and finer grouping | 99.2 | 94.1 | 81.9 | 74.7 | 68.5 | 83.7 |

Read accuracy (%) over all truth-labelled reads. Each row removes one step and keeps every other step of the method. With contig breaking, the finer grouping or the low-depth unitigs removed, the chromosome groups, the weights and the eleven annealing solutions are computed again; the finer grouping is replaced by a community size limit of two average chromosome lengths without attaching the other contigs, and removing the low-depth unitigs also removes their majority vote. The Selection row is the mean of the eleven solutions of Supplementary Table S4d. The Majority vote row keeps the low-depth unitigs with the labels of their paths. Without collapsed-unitig binning the reads on collapsed unitigs are unplaced. The last two rows remove two steps each; the first of them was run on *O. viciifolia* only.

<a id="table-s8"></a>

### Supplementary Table S8. Unitig accuracy and switch error, per chromosome and per haplotype.

**(a) Unitig accuracy and the length it is measured over**

| Genome | Unitig graph (Mb) | Labelled (%) | Graded (Mb) | Accuracy (%) over graded length | Accuracy (%) over labelled length | Accuracy (%) over all graph length |
|:--|--:|--:|--:|--:|--:|--:|
| *O. viciifolia* | 2,536.2 | 94.0 | 2,160.0 | 97.25 | 88.07 | 82.82 |
| *M. acuminata* | 1,716.7 | 94.2 | 1,458.4 | 89.15 | 80.38 | 75.74 |
| *M. sativa* | 3,768.7 | 81.3 | 2,814.5 | 81.51 | 74.91 | 60.87 |
| *S. tuberosum* | 3,415.4 | 81.0 | 1,846.1 | 75.15 | 50.17 | 40.62 |
| *H. maculatum* | 1,562.7 | 94.0 | 1,289.4 | 73.56 | 64.56 | 60.69 |

**(b) Unitig accuracy per chromosome**

**O. viciifolia**

| Chromosome | Unitigs | Graded (Mb) | Accuracy (%) |
|--:|--:|--:|--:|
| 1 | 178 | 320.9 | 99.3 |
| 2 | 501 | 384.6 | 97.4 |
| 3 | 250 | 297.8 | 98.2 |
| 4 | 312 | 267.5 | 97.4 |
| 5 | 417 | 254.0 | 93.6 |
| 6 | 414 | 300.4 | 96.5 |
| 7 | 370 | 334.8 | 97.7 |

**M. acuminata**

| Chromosome | Unitigs | Graded (Mb) | Accuracy (%) |
|--:|--:|--:|--:|
| 1 | 164 | 125.4 | 97.6 |
| 2 | 550 | 112.0 | 86.0 |
| 3 | 163 | 129.4 | 94.0 |
| 4 | 207 | 146.0 | 97.1 |
| 5 | 284 | 135.8 | 89.5 |
| 6 | 193 | 142.0 | 97.7 |
| 7 | 230 | 138.4 | 81.1 |
| 8 | 209 | 168.7 | 94.3 |
| 9 | 506 | 153.9 | 80.9 |
| 10 | 314 | 107.3 | 79.2 |
| 11 | 583 | 99.5 | 77.6 |

**M. sativa**

| Chromosome | Unitigs | Graded (Mb) | Accuracy (%) |
|--:|--:|--:|--:|
| 1 | 2,407 | 353.0 | 85.7 |
| 2 | 2,505 | 312.8 | 81.8 |
| 3 | 2,643 | 402.8 | 80.5 |
| 4 | 2,821 | 375.9 | 74.9 |
| 5 | 1,854 | 330.7 | 86.3 |
| 6 | 1,513 | 318.1 | 88.9 |
| 7 | 2,552 | 383.0 | 80.7 |
| 8 | 2,551 | 338.2 | 74.7 |

**S. tuberosum**

| Chromosome | Unitigs | Graded (Mb) | Accuracy (%) |
|--:|--:|--:|--:|
| 1 | 846 | 261.5 | 72.4 |
| 2 | 1,216 | 142.7 | 60.5 |
| 3 | 775 | 128.2 | 54.2 |
| 4 | 334 | 88.5 | 74.7 |
| 5 | 217 | 83.0 | 84.6 |
| 6 | 1,163 | 201.8 | 81.0 |
| 7 | 505 | 138.1 | 77.9 |
| 8 | 388 | 133.3 | 85.3 |
| 9 | 1,607 | 259.8 | 70.3 |
| 10 | 300 | 66.3 | 72.3 |
| 11 | 423 | 127.5 | 78.5 |
| 12 | 621 | 215.5 | 88.3 |

**H. maculatum**

| Chromosome | Unitigs | Graded (Mb) | Accuracy (%) |
|--:|--:|--:|--:|
| 1 | 544 | 149.7 | 67.2 |
| 2 | 493 | 165.5 | 67.6 |
| 3 | 1,161 | 231.3 | 68.2 |
| 4 | 467 | 161.3 | 86.0 |
| 5 | 615 | 144.4 | 78.6 |
| 6 | 502 | 148.0 | 80.8 |
| 7 | 812 | 141.3 | 67.8 |
| 8 | 598 | 147.9 | 74.8 |

**(c) Switch error per chromosome and haplotype**

**O. viciifolia**

| Chromosome | Haplotype | Placed reads | Length (Mb) | Switches | Per consecutive reads (%) | Per Mb |
|--:|--:|--:|--:|--:|--:|--:|
| 1 | 1 | 234,251 | 80.8 | 146 | 0.06 | 1.81 |
| 1 | 2 | 236,895 | 81.5 | 171 | 0.07 | 2.10 |
| 1 | 3 | 228,584 | 79.1 | 186 | 0.08 | 2.35 |
| 1 | 4 | 223,621 | 77.4 | 195 | 0.09 | 2.52 |
| 2 | 1 | 269,201 | 95.6 | 637 | 0.24 | 6.66 |
| 2 | 2 | 245,277 | 89.2 | 506 | 0.21 | 5.67 |
| 2 | 3 | 261,249 | 93.2 | 898 | 0.34 | 9.64 |
| 2 | 4 | 304,845 | 107.7 | 599 | 0.20 | 5.56 |
| 3 | 1 | 208,604 | 75.6 | 225 | 0.11 | 2.98 |
| 3 | 2 | 201,837 | 73.1 | 296 | 0.15 | 4.05 |
| 3 | 3 | 207,979 | 73.2 | 144 | 0.07 | 1.97 |
| 3 | 4 | 204,493 | 74.5 | 365 | 0.18 | 4.90 |
| 4 | 1 | 182,296 | 65.6 | 299 | 0.16 | 4.56 |
| 4 | 2 | 189,143 | 69.5 | 815 | 0.43 | 11.73 |
| 4 | 3 | 176,017 | 64.1 | 209 | 0.12 | 3.26 |
| 4 | 4 | 195,276 | 70.4 | 217 | 0.11 | 3.08 |
| 5 | 1 | 170,289 | 62.0 | 309 | 0.18 | 4.98 |
| 5 | 2 | 181,146 | 72.1 | 371 | 0.20 | 5.14 |
| 5 | 3 | 170,185 | 62.0 | 1,082 | 0.64 | 17.46 |
| 5 | 4 | 168,450 | 58.5 | 286 | 0.17 | 4.88 |
| 6 | 1 | 206,229 | 77.8 | 556 | 0.27 | 7.14 |
| 6 | 2 | 195,736 | 77.4 | 499 | 0.25 | 6.45 |
| 6 | 3 | 195,877 | 78.1 | 541 | 0.28 | 6.92 |
| 6 | 4 | 203,237 | 75.0 | 783 | 0.39 | 10.44 |
| 7 | 1 | 235,910 | 81.5 | 467 | 0.20 | 5.73 |
| 7 | 2 | 232,840 | 81.9 | 305 | 0.13 | 3.73 |
| 7 | 3 | 229,910 | 81.6 | 343 | 0.15 | 4.20 |
| 7 | 4 | 238,126 | 84.2 | 417 | 0.18 | 4.95 |
| All |  | 5,997,503 | 2,162.6 | 11,867 | 0.198 | 5.49 |

**M. acuminata**

| Chromosome | Haplotype | Placed reads | Length (Mb) | Switches | Per consecutive reads (%) | Per Mb |
|--:|--:|--:|--:|--:|--:|--:|
| 1 | 1 | 162,627 | 40.7 | 394 | 0.24 | 9.69 |
| 1 | 2 | 158,763 | 39.8 | 250 | 0.16 | 6.28 |
| 1 | 3 | 180,075 | 45.1 | 234 | 0.13 | 5.18 |
| 2 | 1 | 121,674 | 33.5 | 674 | 0.55 | 20.11 |
| 2 | 2 | 128,704 | 35.1 | 871 | 0.68 | 24.83 |
| 2 | 3 | 149,408 | 36.3 | 268 | 0.18 | 7.39 |
| 3 | 1 | 175,438 | 46.4 | 278 | 0.16 | 5.99 |
| 3 | 2 | 161,056 | 44.8 | 306 | 0.19 | 6.83 |
| 3 | 3 | 164,021 | 40.3 | 221 | 0.13 | 5.48 |
| 4 | 1 | 184,733 | 44.9 | 298 | 0.16 | 6.64 |
| 4 | 2 | 198,877 | 47.9 | 348 | 0.17 | 7.27 |
| 4 | 3 | 204,246 | 49.7 | 387 | 0.19 | 7.79 |
| 5 | 1 | 172,933 | 48.5 | 2,089 | 1.21 | 43.11 |
| 5 | 2 | 174,024 | 48.3 | 358 | 0.21 | 7.41 |
| 5 | 3 | 170,450 | 45.2 | 265 | 0.16 | 5.86 |
| 6 | 1 | 195,857 | 46.8 | 312 | 0.16 | 6.67 |
| 6 | 2 | 192,630 | 46.0 | 203 | 0.11 | 4.41 |
| 6 | 3 | 174,647 | 42.0 | 358 | 0.20 | 8.52 |
| 7 | 1 | 178,452 | 44.1 | 387 | 0.22 | 8.77 |
| 7 | 2 | 157,805 | 38.3 | 529 | 0.34 | 13.81 |
| 7 | 3 | 172,666 | 42.5 | 309 | 0.18 | 7.27 |
| 8 | 1 | 216,130 | 53.0 | 403 | 0.19 | 7.60 |
| 8 | 2 | 223,486 | 54.6 | 292 | 0.13 | 5.35 |
| 8 | 3 | 212,386 | 52.6 | 288 | 0.14 | 5.47 |
| 9 | 1 | 188,717 | 49.8 | 812 | 0.43 | 16.32 |
| 9 | 2 | 191,209 | 50.3 | 1,115 | 0.58 | 22.17 |
| 9 | 3 | 194,673 | 49.1 | 237 | 0.12 | 4.83 |
| 10 | 1 | 139,142 | 35.7 | 2,574 | 1.85 | 72.03 |
| 10 | 2 | 147,332 | 38.2 | 239 | 0.16 | 6.25 |
| 10 | 3 | 127,830 | 33.8 | 132 | 0.10 | 3.91 |
| 11 | 1 | 109,082 | 33.8 | 3,367 | 3.09 | 99.68 |
| 11 | 2 | 107,661 | 33.8 | 1,189 | 1.10 | 35.19 |
| 11 | 3 | 130,483 | 32.9 | 386 | 0.30 | 11.74 |
| All |  | 5,567,217 | 1,423.7 | 20,373 | 0.366 | 14.31 |

**M. sativa**

| Chromosome | Haplotype | Placed reads | Length (Mb) | Switches | Per consecutive reads (%) | Per Mb |
|--:|--:|--:|--:|--:|--:|--:|
| 1 | 1 | 134,772 | 82.5 | 3,531 | 2.62 | 42.82 |
| 1 | 2 | 139,200 | 86.9 | 3,748 | 2.69 | 43.13 |
| 1 | 3 | 131,793 | 79.9 | 3,336 | 2.53 | 41.76 |
| 1 | 4 | 139,026 | 88.8 | 4,615 | 3.32 | 51.96 |
| 2 | 1 | 122,782 | 76.5 | 4,128 | 3.36 | 53.99 |
| 2 | 2 | 118,110 | 74.2 | 3,296 | 2.79 | 44.41 |
| 2 | 3 | 120,689 | 76.4 | 4,996 | 4.14 | 65.41 |
| 2 | 4 | 123,153 | 76.8 | 4,363 | 3.54 | 56.85 |
| 3 | 1 | 150,997 | 93.1 | 4,842 | 3.21 | 51.98 |
| 3 | 2 | 152,426 | 93.4 | 3,051 | 2.00 | 32.67 |
| 3 | 3 | 159,282 | 96.2 | 5,239 | 3.29 | 54.48 |
| 3 | 4 | 159,737 | 100.4 | 4,381 | 2.74 | 43.63 |
| 4 | 1 | 144,122 | 90.2 | 3,916 | 2.72 | 43.39 |
| 4 | 2 | 142,862 | 93.9 | 6,393 | 4.47 | 68.05 |
| 4 | 3 | 142,167 | 90.2 | 5,402 | 3.80 | 59.87 |
| 4 | 4 | 142,723 | 90.9 | 3,298 | 2.31 | 36.28 |
| 5 | 1 | 129,207 | 81.2 | 2,957 | 2.29 | 36.41 |
| 5 | 2 | 130,516 | 84.2 | 3,212 | 2.46 | 38.16 |
| 5 | 3 | 123,679 | 80.7 | 2,546 | 2.06 | 31.54 |
| 5 | 4 | 125,377 | 78.6 | 2,670 | 2.13 | 33.96 |
| 6 | 1 | 132,084 | 80.3 | 2,573 | 1.95 | 32.04 |
| 6 | 2 | 162,687 | 89.6 | 2,825 | 1.74 | 31.54 |
| 6 | 3 | 168,956 | 84.6 | 2,953 | 1.75 | 34.89 |
| 6 | 4 | 108,092 | 64.5 | 1,733 | 1.60 | 26.85 |
| 7 | 1 | 142,049 | 88.4 | 2,695 | 1.90 | 30.48 |
| 7 | 2 | 151,931 | 93.5 | 4,598 | 3.03 | 49.16 |
| 7 | 3 | 141,928 | 91.6 | 5,074 | 3.58 | 55.41 |
| 7 | 4 | 148,517 | 94.7 | 3,939 | 2.65 | 41.61 |
| 8 | 1 | 135,376 | 87.2 | 3,706 | 2.74 | 42.48 |
| 8 | 2 | 132,300 | 84.3 | 3,715 | 2.81 | 44.08 |
| 8 | 3 | 134,041 | 82.4 | 5,768 | 4.30 | 69.97 |
| 8 | 4 | 122,639 | 81.8 | 4,203 | 3.43 | 51.38 |
| All |  | 4,413,220 | 2,738.0 | 123,702 | 2.803 | 45.18 |

**S. tuberosum**

| Chromosome | Haplotype | Placed reads | Length (Mb) | Switches | Per consecutive reads (%) | Per Mb |
|--:|--:|--:|--:|--:|--:|--:|
| 1 | 1 | 56,708 | 83.4 | 2,130 | 3.76 | 25.53 |
| 1 | 2 | 54,017 | 81.8 | 1,211 | 2.24 | 14.80 |
| 1 | 3 | 75,268 | 77.3 | 2,198 | 2.92 | 28.43 |
| 1 | 4 | 132,965 | 94.6 | 16,501 | 12.41 | 174.49 |
| 2 | 1 | 70,623 | 47.6 | 12,185 | 17.25 | 256.14 |
| 2 | 2 | 49,535 | 51.4 | 8,618 | 17.40 | 167.64 |
| 2 | 3 | 29,989 | 35.7 | 1,909 | 6.37 | 53.54 |
| 2 | 4 | 40,690 | 45.8 | 2,830 | 6.96 | 61.79 |
| 3 | 1 | 31,756 | 56.9 | 3,106 | 9.78 | 54.60 |
| 3 | 2 | 38,048 | 61.6 | 5,950 | 15.64 | 96.58 |
| 3 | 3 | 31,340 | 59.1 | 2,193 | 7.00 | 37.10 |
| 3 | 4 | 25,486 | 50.6 | 1,272 | 4.99 | 25.14 |
| 4 | 1 | 28,021 | 68.5 | 1,081 | 3.86 | 15.78 |
| 4 | 2 | 14,620 | 72.0 | 899 | 6.15 | 12.49 |
| 4 | 3 | 36,127 | 70.5 | 1,731 | 4.79 | 24.57 |
| 4 | 4 | 14,082 | 67.1 | 811 | 5.76 | 12.08 |
| 5 | 1 | 13,986 | 56.9 | 826 | 5.91 | 14.52 |
| 5 | 2 | 11,638 | 55.6 | 626 | 5.38 | 11.26 |
| 5 | 3 | 9,934 | 52.3 | 301 | 3.03 | 5.76 |
| 5 | 4 | 63,615 | 53.2 | 2,448 | 3.85 | 45.99 |
| 6 | 1 | 81,875 | 58.0 | 3,071 | 3.75 | 52.92 |
| 6 | 2 | 62,676 | 61.8 | 1,184 | 1.89 | 19.17 |
| 6 | 3 | 61,411 | 56.3 | 14,056 | 22.89 | 249.56 |
| 6 | 4 | 49,237 | 57.1 | 2,392 | 4.86 | 41.87 |
| 7 | 1 | 15,720 | 56.3 | 1,134 | 7.21 | 20.15 |
| 7 | 2 | 55,413 | 55.7 | 917 | 1.65 | 16.46 |
| 7 | 3 | 34,412 | 60.1 | 1,545 | 4.49 | 25.69 |
| 7 | 4 | 64,613 | 58.7 | 2,147 | 3.32 | 36.55 |
| 8 | 1 | 13,800 | 55.3 | 993 | 7.20 | 17.96 |
| 8 | 2 | 1,542 | 48.1 | 238 | 15.44 | 4.95 |
| 8 | 3 | 73,462 | 56.2 | 4,411 | 6.00 | 78.43 |
| 8 | 4 | 87,633 | 58.7 | 9,143 | 10.43 | 155.88 |
| 9 | 1 | 89,699 | 69.6 | 5,760 | 6.42 | 82.74 |
| 9 | 2 | 91,365 | 68.4 | 5,614 | 6.14 | 82.06 |
| 9 | 3 | 26,913 | 61.4 | 2,302 | 8.55 | 37.52 |
| 9 | 4 | 38,241 | 64.8 | 7,036 | 18.40 | 108.53 |
| 10 | 1 | 21,946 | 61.8 | 475 | 2.16 | 7.69 |
| 10 | 2 | 17,939 | 61.4 | 614 | 3.42 | 10.00 |
| 10 | 3 | 20,192 | 60.8 | 932 | 4.62 | 15.32 |
| 10 | 4 | 13,903 | 59.1 | 447 | 3.22 | 7.56 |
| 11 | 1 | 59,542 | 47.0 | 4,284 | 7.20 | 91.10 |
| 11 | 2 | 31,394 | 49.5 | 1,240 | 3.95 | 25.05 |
| 11 | 3 | 25,417 | 47.1 | 3,166 | 12.46 | 67.18 |
| 11 | 4 | 38,745 | 43.3 | 595 | 1.54 | 13.74 |
| 12 | 1 | 66,621 | 60.6 | 908 | 1.36 | 14.99 |
| 12 | 2 | 61,375 | 62.6 | 1,321 | 2.15 | 21.09 |
| 12 | 3 | 58,383 | 61.7 | 1,066 | 1.83 | 17.28 |
| 12 | 4 | 73,170 | 56.3 | 9,323 | 12.74 | 165.70 |
| All |  | 2,165,087 | 2,859.6 | 155,140 | 7.166 | 54.25 |

**H. maculatum**

| Chromosome | Haplotype | Placed reads | Length (Mb) | Switches | Per consecutive reads (%) | Per Mb |
|--:|--:|--:|--:|--:|--:|--:|
| 1 | 1 | 151,105 | 53.0 | 3,453 | 2.29 | 65.14 |
| 1 | 2 | 75,989 | 36.4 | 1,361 | 1.79 | 37.40 |
| 1 | 3 | 54,971 | 35.4 | 542 | 0.99 | 15.32 |
| 1 | 4 | 57,892 | 37.3 | 2,244 | 3.88 | 60.21 |
| 2 | 1 | 113,693 | 44.5 | 5,245 | 4.61 | 117.79 |
| 2 | 2 | 85,537 | 34.1 | 4,559 | 5.33 | 133.75 |
| 2 | 3 | 104,421 | 34.9 | 7,097 | 6.80 | 203.47 |
| 2 | 4 | 86,060 | 35.4 | 3,093 | 3.59 | 87.46 |
| 3 | 1 | 121,355 | 43.8 | 1,361 | 1.12 | 31.04 |
| 3 | 2 | 138,916 | 59.3 | 8,958 | 6.45 | 151.05 |
| 3 | 3 | 113,444 | 52.6 | 3,594 | 3.17 | 68.36 |
| 3 | 4 | 154,212 | 64.9 | 7,860 | 5.10 | 121.02 |
| 4 | 1 | 109,419 | 39.4 | 2,825 | 2.58 | 71.73 |
| 4 | 2 | 100,335 | 41.2 | 1,726 | 1.72 | 41.90 |
| 4 | 3 | 93,475 | 40.7 | 4,680 | 5.01 | 115.00 |
| 4 | 4 | 84,904 | 39.0 | 584 | 0.69 | 14.98 |
| 5 | 1 | 109,699 | 39.0 | 2,163 | 1.97 | 55.50 |
| 5 | 2 | 64,135 | 39.5 | 1,526 | 2.38 | 38.59 |
| 5 | 3 | 86,120 | 38.7 | 899 | 1.04 | 23.23 |
| 5 | 4 | 67,064 | 36.7 | 1,781 | 2.66 | 48.51 |
| 6 | 1 | 93,372 | 37.5 | 2,882 | 3.09 | 76.95 |
| 6 | 2 | 88,274 | 34.9 | 2,083 | 2.36 | 59.73 |
| 6 | 3 | 90,681 | 36.5 | 2,296 | 2.53 | 62.86 |
| 6 | 4 | 73,653 | 33.2 | 538 | 0.73 | 16.20 |
| 7 | 1 | 106,436 | 38.7 | 1,072 | 1.01 | 27.68 |
| 7 | 2 | 82,885 | 36.8 | 6,837 | 8.25 | 185.71 |
| 7 | 3 | 89,459 | 38.1 | 12,198 | 13.64 | 320.51 |
| 7 | 4 | 46,271 | 24.1 | 800 | 1.73 | 33.21 |
| 8 | 1 | 96,780 | 37.5 | 1,852 | 1.91 | 49.42 |
| 8 | 2 | 89,985 | 39.7 | 4,440 | 4.93 | 111.84 |
| 8 | 3 | 81,765 | 39.0 | 3,215 | 3.93 | 82.52 |
| 8 | 4 | 80,391 | 35.5 | 352 | 0.44 | 9.92 |
| All |  | 2,992,698 | 1,277.1 | 104,116 | 3.479 | 81.52 |

**(d) Switch error and read accuracy without and with the majority vote over graph neighbours**

| Genome | Switches without | Switches with | Per consecutive reads (%) without | Per consecutive reads (%) with | Per Mb without | Per Mb with | Read accuracy (%) without | Read accuracy (%) with |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| *O. viciifolia* | 13,129 | 11,867 | 0.219 | 0.198 | 6.07 | 5.49 | 99.1 | 99.2 |
| *M. acuminata* | 25,451 | 20,373 | 0.457 | 0.366 | 17.88 | 14.31 | 92.7 | 92.8 |
| *M. sativa* | 127,817 | 123,702 | 2.896 | 2.803 | 46.68 | 45.18 | 81.9 | 82.0 |
| *S. tuberosum* | 158,575 | 155,140 | 7.324 | 7.166 | 55.45 | 54.25 | 74.5 | 74.6 |
| *H. maculatum* | 108,977 | 104,116 | 3.641 | 3.479 | 85.33 | 81.52 | 69.2 | 69.2 |

In panel a, labelled is the share of unitig graph length that received a haplotype label and graded is the labelled length whose unitigs carry at least one truth-labelled read; the three accuracy columns divide the correctly labelled length by the graded length, by the labelled length and by all unitig graph length. A unitig's truth haplotype is that of the majority of the truth-labelled reads recruited to it. In panel b, Unitigs is the number of graded unitigs of the chromosome. In panel c, Length is the length of the truth haplotype, each truth haplotype of each chromosome is one phase block, its reads are ordered by truth coordinate, and a switch is a change of bin between consecutive reads. Reads the method left unplaced carry no call and are skipped rather than counted as switches, so Placed reads counts only the truth-labelled reads carrying a call and the All row is the sum of the rows above it; per consecutive reads divides the switches by the number of pairs of consecutive reads inside the phase blocks, which is that count minus the number of blocks. Chromosomes are numbered in the order of the truth assembly. Switch counts per Mb depend on the density at which truth-labelled reads sample the haplotype, which the Placed reads and Length columns give. In panel d both columns of a pair grade the same placed reads, and the columns headed `with' are the method; in the columns headed `without', every low-depth unitig keeps the label of its path.

<a id="table-s9"></a>

### Supplementary Table S9. Recovered chromosome-haplotypes, per output cluster and per scaffold group.

**(a) Recovered chromosome-haplotypes in the read assignment, at both thresholds**

| Method | Clusters with truth-labelled reads | Threshold 5% Claims | Threshold 5% Recovered | Threshold 5% Twice | Threshold 10% Claims | Threshold 10% Recovered | Threshold 10% Twice | $`CK`$ |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| **O. viciifolia** |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 28 | 28 | 0 | 28 | 28 | 0 | 28 |
| C-Phasing | 28 | 28 | 28 | 0 | 28 | 28 | 0 | 28 |
| HapHiC | 28 | 28 | 28 | 0 | 28 | 28 | 0 | 28 |
| GPhase | 28 | 41 | 27 | 13 | 27 | 27 | 0 | 28 |
| PHap | 28 | 38 | 25 | 11 | 29 | 24 | 5 | 28 |
| ALLHiC | 2 | 7 | 7 | 0 | 7 | 7 | 0 | 28 |
| **M. acuminata** |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 3 | 33 | 33 | 0 | 33 | 33 | 0 | 33 |
| C-Phasing | 28 | 47 | 32 | 13 | 41 | 32 | 9 | 33 |
| HapHiC | 33 | 40 | 32 | 8 | 36 | 32 | 4 | 33 |
| GPhase | 33 | 34 | 30 | 3 | 31 | 30 | 1 | 33 |
| PHap | 44 | 48 | 32 | 15 | 43 | 32 | 11 | 33 |
| ALLHiC | 1 | 11 | 11 | 0 | 11 | 11 | 0 | 33 |
| **M. sativa** |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 32 | 32 | 0 | 32 | 32 | 0 | 32 |
| C-Phasing | 32 | 32 | 32 | 0 | 32 | 32 | 0 | 32 |
| HapHiC | 32 | 32 | 32 | 0 | 32 | 32 | 0 | 32 |
| GPhase | 32 | 32 | 31 | 1 | 32 | 31 | 1 | 32 |
| PHap | 32 | 34 | 31 | 3 | 32 | 31 | 1 | 32 |
| ALLHiC | 41 | 16 | 14 | 2 | 8 | 8 | 0 | 32 |
| **S. tuberosum** |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 48 | 44 | 3 | 48 | 44 | 3 | 48 |
| C-Phasing | 48 | 45 | 39 | 5 | 41 | 38 | 3 | 48 |
| HapHiC | 48 | 48 | 41 | 6 | 41 | 37 | 4 | 48 |
| GPhase | 48 | 52 | 46 | 5 | 47 | 43 | 4 | 48 |
| PHap | 48 | 54 | 39 | 11 | 46 | 38 | 7 | 48 |
| ALLHiC | 69 | 16 | 14 | 2 | 7 | 7 | 0 | 48 |
| **H. maculatum** |  |  |  |  |  |  |  |  |
| PolySplit-Auto | 4 | 31 | 30 | 1 | 31 | 30 | 1 | 32 |
| C-Phasing | 31 | 31 | 30 | 1 | 31 | 30 | 1 | 32 |
| HapHiC | 32 | 32 | 27 | 5 | 26 | 25 | 1 | 32 |
| GPhase | 20 | 33 | 30 | 3 | 29 | 29 | 0 | 32 |
| PHap | 32 | 35 | 29 | 6 | 26 | 23 | 3 | 32 |
| ALLHiC | 2 | 8 | 8 | 0 | 8 | 8 | 0 | 32 |

**(b) The final assemblies, one row per scaffold group**

**O. viciifolia**

| Bin | Group | Chromosome | Haplotype | Scaffolded (Mb) | Dominant share (%) | Claimed twice |
|--:|--:|--:|--:|--:|--:|:--|
| 1 | 1 | 2 | 3 | 91.9 | 99.0 |  |
| 1 | 2 | 7 | 1 | 81.5 | 99.7 |  |
| 1 | 3 | 1 | 4 | 77.1 | 100.0 |  |
| 1 | 4 | 3 | 2 | 71.8 | 100.0 |  |
| 1 | 5 | 5 | 2 | 67.3 | 95.1 |  |
| 1 | 6 | 4 | 1 | 65.2 | 96.8 |  |
| 1 | 7 | 6 | 1 | 62.9 | 97.0 |  |
| 2 | 1 | 2 | 4 | 105.9 | 98.5 |  |
| 2 | 2 | 7 | 4 | 84.4 | 97.7 |  |
| 2 | 3 | 1 | 3 | 79.0 | 99.7 |  |
| 2 | 4 | 6 | 4 | 75.7 | 96.0 |  |
| 2 | 5 | 3 | 3 | 73.6 | 98.5 |  |
| 2 | 6 | 4 | 3 | 61.5 | 97.4 |  |
| 2 | 7 | 5 | 4 | 60.4 | 92.2 |  |
| 3 | 1 | 2 | 1 | 93.6 | 99.1 |  |
| 3 | 2 | 7 | 3 | 81.0 | 100.0 |  |
| 3 | 3 | 1 | 1 | 80.6 | 99.7 |  |
| 3 | 4 | 6 | 3 | 74.6 | 98.4 |  |
| 3 | 5 | 3 | 1 | 73.7 | 99.5 |  |
| 3 | 6 | 4 | 2 | 68.5 | 98.5 |  |
| 3 | 7 | 5 | 3 | 63.9 | 90.3 |  |
| 4 | 1 | 2 | 2 | 84.7 | 99.5 |  |
| 4 | 2 | 7 | 2 | 84.0 | 97.5 |  |
| 4 | 3 | 1 | 2 | 81.0 | 100.0 |  |
| 4 | 4 | 3 | 4 | 72.6 | 100.0 |  |
| 4 | 5 | 6 | 2 | 72.0 | 97.8 |  |
| 4 | 6 | 4 | 4 | 68.0 | 98.7 |  |
| 4 | 7 | 5 | 1 | 64.4 | 91.9 |  |

**M. acuminata**

| Bin | Group | Chromosome | Haplotype | Scaffolded (Mb) | Dominant share (%) | Claimed twice |
|--:|--:|--:|--:|--:|--:|:--|
| 1 | 1 | 8 | 1 | 70.1 | 75.6 |  |
| 1 | 2 | 9 | 1 | 49.6 | 100.0 |  |
| 1 | 3 | 4 | 3 | 49.2 | 100.0 |  |
| 1 | 4 | 5 | 3 | 46.5 | 87.8 |  |
| 1 | 5 | 6 | 3 | 42.9 | 100.0 |  |
| 1 | 6 | 7 | 3 | 42.3 | 98.9 |  |
| 1 | 7 | 1 | 1 | 40.0 | 100.0 |  |
| 1 | 8 | 10 | 1 | 39.2 | 63.7 |  |
| 1 | 9 | 2 | 3 | 37.2 | 99.1 |  |
| 1 | 10 | 11 | 2 | 32.3 | 82.6 |  |
| 1 | 11 | 3 | 1 | 28.7 | 97.6 |  |
| 2 | 1 | 3 | 3 | 52.9 | 58.2 |  |
| 2 | 2 | 9 | 2 | 48.8 | 96.9 |  |
| 2 | 3 | 10 | 2 | 46.6 | 75.7 |  |
| 2 | 4 | 6 | 2 | 46.3 | 100.0 |  |
| 2 | 5 | 5 | 1 | 44.2 | 91.6 |  |
| 2 | 6 | 1 | 2 | 44.1 | 99.1 |  |
| 2 | 7 | 4 | 2 | 43.9 | 99.4 |  |
| 2 | 8 | 8 | 2 | 42.1 | 57.7 |  |
| 2 | 9 | 2 | 1 | 32.8 | 84.0 |  |
| 2 | 10 | 11 | 3 | 29.3 | 87.6 |  |
| 2 | 11 | 7 | 2 | 23.5 | 100.0 |  |
| 3 | 1 | 1 | 3 | 62.3 | 99.3 |  |
| 3 | 2 | 8 | 3 | 56.6 | 92.3 |  |
| 3 | 3 | 9 | 3 | 47.8 | 88.3 |  |
| 3 | 4 | 4 | 1 | 47.7 | 100.0 |  |
| 3 | 5 | 6 | 1 | 46.8 | 100.0 |  |
| 3 | 6 | 5 | 2 | 46.5 | 88.7 |  |
| 3 | 7 | 3 | 2 | 45.2 | 84.8 |  |
| 3 | 8 | 10 | 3 | 43.1 | 74.4 |  |
| 3 | 9 | 2 | 2 | 33.8 | 87.8 |  |
| 3 | 10 | 11 | 1 | 32.2 | 81.1 |  |
| 3 | 11 | 7 | 1 | 10.1 | 100.0 |  |

**M. sativa**

| Bin | Group | Chromosome | Haplotype | Scaffolded (Mb) | Dominant share (%) | Claimed twice |
|--:|--:|--:|--:|--:|--:|:--|
| 1 | 1 | 6 | 1 | 89.4 | 89.3 |  |
| 1 | 2 | 3 | 3 | 86.9 | 82.9 |  |
| 1 | 3 | 7 | 2 | 86.4 | 84.5 |  |
| 1 | 4 | 4 | 4 | 82.5 | 81.8 |  |
| 1 | 5 | 5 | 1 | 75.4 | 86.1 |  |
| 1 | 6 | 1 | 1 | 72.3 | 94.8 |  |
| 1 | 7 | 8 | 3 | 67.8 | 79.9 |  |
| 1 | 8 | 2 | 4 | 67.7 | 84.4 |  |
| 2 | 1 | 3 | 1 | 87.2 | 86.0 |  |
| 2 | 2 | 4 | 1 | 85.1 | 74.6 |  |
| 2 | 3 | 6 | 3 | 83.7 | 94.0 |  |
| 2 | 4 | 7 | 3 | 82.2 | 91.8 |  |
| 2 | 5 | 8 | 1 | 79.8 | 83.9 |  |
| 2 | 6 | 1 | 3 | 79.5 | 87.2 |  |
| 2 | 7 | 5 | 3 | 74.8 | 93.2 |  |
| 2 | 8 | 2 | 3 | 66.7 | 96.8 |  |
| 3 | 1 | 3 | 4 | 95.1 | 92.1 |  |
| 3 | 2 | 4 | 3 | 91.1 | 67.6 |  |
| 3 | 3 | 7 | 1 | 87.7 | 94.9 |  |
| 3 | 4 | 6 | 2 | 83.5 | 94.7 |  |
| 3 | 5 | 1 | 2 | 81.3 | 93.9 |  |
| 3 | 6 | 8 | 2 | 77.8 | 82.9 |  |
| 3 | 7 | 5 | 2 | 77.3 | 97.3 |  |
| 3 | 8 | 2 | 2 | 66.5 | 98.6 |  |
| 4 | 1 | 3 | 2 | 90.7 | 88.7 |  |
| 4 | 2 | 7 | 4 | 88.4 | 81.1 |  |
| 4 | 3 | 6 | 4 | 81.2 | 78.3 |  |
| 4 | 4 | 4 | 2 | 78.3 | 81.0 |  |
| 4 | 5 | 1 | 4 | 77.6 | 94.1 |  |
| 4 | 6 | 5 | 4 | 75.3 | 93.6 |  |
| 4 | 7 | 8 | 4 | 70.9 | 77.3 |  |
| 4 | 8 | 2 | 1 | 69.6 | 88.5 |  |

**S. tuberosum**

| Bin | Group | Chromosome | Haplotype | Scaffolded (Mb) | Dominant share (%) | Claimed twice |
|--:|--:|--:|--:|--:|--:|:--|
| 1 | 1 | 1 | 3 | 87.7 | 49.6 |  |
| 1 | 2 | 9 | 2 | 73.9 | 96.7 |  |
| 1 | 3 | 6 | 1 | 57.2 | 88.8 |  |
| 1 | 4 | 8 | 4 | 56.5 | 96.9 |  |
| 1 | 5 | 7 | 2 | 55.3 | 81.0 |  |
| 1 | 6 | 5 | 4 | 52.4 | 93.2 |  |
| 1 | 7 | 12 | 4 | 52.3 | 86.1 |  |
| 1 | 8 | 3 | 2 | 51.6 | 42.2 | yes |
| 1 | 9 | 2 | 2 | 46.4 | 65.7 |  |
| 1 | 10 | 4 | 2 | 42.4 | 48.0 | yes |
| 1 | 11 | 11 | 1 | 41.6 | 89.2 |  |
| 1 | 12 | 10 | 4 | 30.7 | 39.6 |  |
| 2 | 1 | 1 | 1 | 79.7 | 65.8 |  |
| 2 | 2 | 12 | 3 | 58.3 | 91.4 |  |
| 2 | 3 | 8 | 2 | 57.2 | 48.8 | yes |
| 2 | 4 | 7 | 3 | 52.2 | 66.1 | yes |
| 2 | 5 | 9 | 4 | 48.2 | 64.4 |  |
| 2 | 6 | 4 | 3 | 47.8 | 74.4 |  |
| 2 | 7 | 5 | 2 | 47.0 | 38.7 |  |
| 2 | 8 | 3 | 3 | 46.5 | 48.5 |  |
| 2 | 9 | 6 | 4 | 46.4 | 83.8 |  |
| 2 | 10 | 11 | 3 | 41.9 | 68.6 |  |
| 2 | 11 | 2 | 1 | 41.8 | 77.1 | yes |
| 2 | 12 | 10 | 2 | 34.1 | 56.9 |  |
| 3 | 1 | 1 | 2 | 77.2 | 49.5 |  |
| 3 | 2 | 9 | 1 | 70.5 | 93.8 |  |
| 3 | 3 | 12 | 2 | 60.2 | 90.8 |  |
| 3 | 4 | 8 | 2 | 56.2 | 38.2 | yes |
| 3 | 5 | 7 | 3 | 51.0 | 46.6 | yes |
| 3 | 6 | 5 | 1 | 46.6 | 58.1 |  |
| 3 | 7 | 6 | 3 | 46.4 | 68.2 |  |
| 3 | 8 | 11 | 2 | 45.6 | 84.1 |  |
| 3 | 9 | 3 | 1 | 44.2 | 68.5 |  |
| 3 | 10 | 2 | 1 | 43.7 | 51.8 | yes |
| 3 | 11 | 4 | 2 | 43.3 | 46.0 | yes |
| 3 | 12 | 10 | 1 | 32.8 | 71.3 |  |
| 4 | 1 | 1 | 4 | 91.5 | 94.4 |  |
| 4 | 2 | 4 | 1 | 67.0 | 61.2 |  |
| 4 | 3 | 12 | 1 | 62.9 | 86.4 |  |
| 4 | 4 | 8 | 3 | 59.2 | 92.0 |  |
| 4 | 5 | 6 | 2 | 58.8 | 91.2 |  |
| 4 | 6 | 7 | 4 | 54.1 | 79.3 |  |
| 4 | 7 | 9 | 3 | 51.7 | 64.0 |  |
| 4 | 8 | 11 | 4 | 49.3 | 60.7 |  |
| 4 | 9 | 5 | 3 | 47.2 | 37.8 |  |
| 4 | 10 | 2 | 4 | 41.8 | 67.0 |  |
| 4 | 11 | 3 | 2 | 39.2 | 66.3 | yes |
| 4 | 12 | 10 | 3 | 31.1 | 83.7 |  |

**H. maculatum**

| Bin | Group | Chromosome | Haplotype | Scaffolded (Mb) | Dominant share (%) | Claimed twice |
|--:|--:|--:|--:|--:|--:|:--|
| 1 | 1 | 3 | 3 | 70.1 | 38.3 |  |
| 1 | 2 | 2 | 3 | 56.6 | 60.5 |  |
| 1 | 3 | 2 | 1 | 47.4 | 93.8 |  |
| 1 | 4 | 7 | 1 | 41.6 | 93.4 |  |
| 1 | 5 | 4 | 1 | 38.9 | 98.3 |  |
| 1 | 6 | 6 | 3 | 35.2 | 69.2 |  |
| 1 | 7 | 8 | 4 | 34.1 | 57.8 |  |
| 1 | 8 | 5 | 4 | 34.0 | 68.2 |  |
| 2 | 1 | 1 | 1 | 98.7 | 53.4 |  |
| 2 | 2 | 5 | 1 | 41.8 | 93.3 |  |
| 2 | 3 | 4 | 2 | 40.4 | 97.7 |  |
| 2 | 4 | 8 | 1 | 36.3 | 97.0 |  |
| 2 | 5 | 6 | 4 | 34.7 | 82.9 |  |
| 2 | 6 | 7 | 2 | 32.0 | 60.5 | yes |
| 3 | 1 | 3 | 2 | 64.4 | 68.6 |  |
| 3 | 2 | 2 | 4 | 46.6 | 68.6 |  |
| 3 | 3 | 4 | 3 | 38.4 | 91.1 |  |
| 3 | 4 | 6 | 1 | 37.0 | 98.8 |  |
| 3 | 5 | 8 | 2 | 36.7 | 68.5 |  |
| 3 | 6 | 5 | 3 | 33.8 | 73.9 |  |
| 3 | 7 | 7 | 3 | 27.4 | 85.6 |  |
| 4 | 1 | 3 | 4 | 68.9 | 60.4 |  |
| 4 | 2 | 2 | 2 | 46.8 | 67.3 |  |
| 4 | 3 | 4 | 4 | 37.7 | 77.0 |  |
| 4 | 4 | 7 | 2 | 34.7 | 50.9 | yes |
| 4 | 5 | 6 | 2 | 34.5 | 89.3 |  |
| 4 | 6 | 8 | 3 | 34.4 | 86.0 |  |
| 4 | 7 | 5 | 2 | 30.1 | 93.7 |  |

**(c) Totals for the final assemblies**

| Genome | Scaffold groups | $`CK`$ | Recovered | Share | Claimed twice | Scaffolded bp unmapped |
|:--|--:|--:|--:|--:|--:|--:|
| *O. viciifolia* | 28 | 28 | 28 | 100.0% | 0 | 0.0% |
| *M. acuminata* | 33 | 33 | 33 | 100.0% | 0 | 0.0% |
| *M. sativa* | 32 | 32 | 32 | 100.0% | 0 | 0.0% |
| *S. tuberosum* | 48 | 48 | 43 | 89.6% | 5 | 0.0% |
| *H. maculatum* | 28 | 32 | 27 | 84.4% | 1 | 0.0% |

**(d) Recovered chromosome-haplotypes in the read assignment under the majority rule, and for the control with no Hi-C information**

| Method | *O. viciifolia* | *M. acuminata* | *M. sativa* | *S. tuberosum* | *H. maculatum* | Total |
|:--|--:|--:|--:|--:|--:|--:|
| **Majority rule, threshold 10%** |  |  |  |  |  |  |
| PolySplit-Auto | 28 | 33 | 32 | 39 | 29 | 161 |
| C-Phasing | 28 | 30 | 32 | 36 | 28 | 154 |
| HapHiC | 28 | 32 | 32 | 36 | 24 | 152 |
| GPhase | 27 | 30 | 29 | 42 | 21 | 149 |
| PHap | 19 | 32 | 28 | 35 | 17 | 131 |
| ALLHiC | 0 | 0 | 0 | 7 | 0 | 7 |
| **Control with no Hi-C information** |  |  |  |  |  |  |
| Threshold 10% | 23 | 29 | 24 | 31 | 23 | 130 |
| Majority rule, threshold 10% | 9 | 26 | 0 | 12 | 13 | 60 |
| $`CK`$ | 28 | 33 | 32 | 48 | 32 | 173 |

$`CK`$ is the number of distinct chromosome-haplotypes, each of which a perfect separation would claim exactly once. Clusters with truth-labelled reads counts the output clusters holding at least one truth-labelled read, which for ALLHiC can be fewer than the number of clusters it emits, given in Supplementary Table S5. An output cluster claims a chromosome-haplotype when that haplotype holds the largest share of the cluster's reads on that chromosome, among clusters holding at least the stated share of the chromosome; Claims is the number of (cluster, chromosome) pairs clearing that share, Recovered the number of distinct chromosome-haplotypes claimed, and Twice (Claimed twice in panels b and c) the number claimed by two or more clusters or, in panels b and c, scaffold groups. Share, in panel c, is Recovered as a percentage of $`CK`$. The main text reports the Recovered column at the 10% threshold. In panels b and c the unit is a scaffold group of a final assembly, built from contigs of at least 200 kb, which claims the chromosome-haplotype to which the largest share of its length aligns: Bin is the haplotype bin, Group the scaffold group within it, Scaffolded the group's scaffolded length, and Dominant share the percentage of that length on the claimed chromosome-haplotype. Scaffolded bp unmapped is the share of scaffolded length whose contig is absent from the contig-to-truth map and was therefore not graded. *H. maculatum* produces 28 scaffold groups for 32 chromosome-haplotypes. In panel d, under the majority rule a cluster claims a chromosome-haplotype only when that haplotype also holds more than half of the cluster's reads on that chromosome, and the control is the run of Table 3 of the main text on a randomised Hi-C contact table.

<a id="table-s10"></a>

### Supplementary Table S10. Assembly statistics per haplotype bin, seeded against de novo scaffolding, and HapHiC clusters combined into haplotype sets.

**(a) Per haplotype bin**

| Bin | Groups | Total (Mb) | N50 (Mb) contig | N50 (Mb) scaffold | Scaffolds | Anchored (%) | BUSCO (%) single | BUSCO (%) duplicated | BUSCO (%) complete | QV |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| **O. viciifolia** |  |  |  |  |  |  |  |  |  |  |
| 1 | 7 | 517.7 | 16.31 | 71.83 | 7 | 100.0 | 93.53 | 4.00 | 97.5 | 67.38 |
| 2 | 7 | 540.5 | 19.86 | 75.66 | 7 | 100.0 | 91.76 | 3.85 | 95.6 | 67.55 |
| 3 | 7 | 535.9 | 22.38 | 74.65 | 7 | 100.0 | 93.24 | 3.90 | 97.1 | 66.87 |
| 4 | 7 | 526.8 | 12.56 | 72.57 | 7 | 100.0 | 92.69 | 4.00 | 96.7 | 66.77 |
| **M. acuminata** |  |  |  |  |  |  |  |  |  |  |
| 1 | 11 | 478.0 | 20.77 | 42.87 | 11 | 100.0 | 87.41 | 8.54 | 95.9 | 67.03 |
| 2 | 11 | 454.5 | 15.31 | 44.24 | 11 | 100.0 | 83.37 | 9.03 | 92.4 | 67.76 |
| 3 | 11 | 472.2 | 29.39 | 46.79 | 11 | 100.0 | 84.65 | 8.59 | 93.2 | 67.47 |
| **M. sativa** |  |  |  |  |  |  |  |  |  |  |
| 1 | 8 | 628.5 | 1.96 | 82.51 | 8 | 100.0 | 84.01 | 4.10 | 88.1 | 62.64 |
| 2 | 8 | 639.0 | 1.84 | 82.19 | 8 | 100.0 | 85.83 | 4.24 | 90.1 | 62.35 |
| 3 | 8 | 660.2 | 2.18 | 83.47 | 8 | 100.0 | 86.08 | 4.15 | 90.2 | 62.39 |
| 4 | 8 | 631.9 | 1.81 | 78.27 | 8 | 100.0 | 84.75 | 3.50 | 88.2 | 62.50 |
| **S. tuberosum** |  |  |  |  |  |  |  |  |  |  |
| 1 | 12 | 648.0 | 6.51 | 55.31 | 12 | 100.0 | 82.77 | 2.62 | 85.4 | 66.05 |
| 2 | 12 | 601.3 | 1.96 | 47.81 | 12 | 100.0 | 86.48 | 3.31 | 89.8 | 65.48 |
| 3 | 12 | 617.8 | 2.09 | 51.03 | 12 | 100.0 | 85.39 | 2.47 | 87.9 | 65.68 |
| 4 | 12 | 653.8 | 4.41 | 58.76 | 12 | 100.0 | 84.25 | 3.06 | 87.3 | 66.59 |
| **H. maculatum** |  |  |  |  |  |  |  |  |  |  |
| 1 | 8 | 358.0 | 6.90 | 41.64 | 8 | 100.0 | 75.52 | 19.20 | 94.7 | 67.94 |
| 2 | 6 | 287.5 | 13.72 | 40.42 | 17 | 98.8 | 78.68 | 7.65 | 86.3 | 67.78 |
| 3 | 7 | 284.5 | 3.31 | 38.37 | 8 | 99.9 | 80.65 | 7.45 | 88.1 | 69.21 |
| 4 | 7 | 289.0 | 2.66 | 37.67 | 11 | 99.3 | 83.37 | 7.95 | 91.3 | 70.03 |

**(b) Scaffolding seeded with the chromosome groups against scaffolding de novo**

| Bin | Scaffold groups, de novo | Anchored (%), de novo | Scaffold groups, seeded | Anchored (%), seeded |
|--:|--:|--:|--:|--:|
| **O. viciifolia** |  |  |  |  |
| 1 | 7 | 98.5 | 7 | 100.0 |
| 2 | 7 | 97.7 | 7 | 100.0 |
| 3 | 7 | 98.4 | 7 | 100.0 |
| 4 | 7 | 97.8 | 7 | 100.0 |
| **M. acuminata** |  |  |  |  |
| 1 | 11 | 90.0 | 11 | 100.0 |
| 2 | 11 | 87.1 | 11 | 100.0 |
| 3 | 11 | 90.0 | 11 | 100.0 |
| **M. sativa** |  |  |  |  |
| 1 | 8 | 97.9 | 8 | 100.0 |
| 2 | 8 | 97.0 | 8 | 100.0 |
| 3 | 8 | 98.1 | 8 | 100.0 |
| 4 | 8 | 97.1 | 8 | 100.0 |
| **S. tuberosum** |  |  |  |  |
| 1 | 12 | 80.2 | 12 | 100.0 |
| 2 | 11 | 72.6 | 12 | 100.0 |
| 3 | 12 | 65.7 | 12 | 100.0 |
| 4 | 12 | 77.6 | 12 | 100.0 |
| **H. maculatum** |  |  |  |  |
| 1 | 8 | 91.2 | 8 | 100.0 |
| 2 | 8 | 71.7 | 6 | 98.8 |
| 3 | 8 | 83.1 | 7 | 99.9 |
| 4 | 8 | 96.0 | 7 | 99.3 |

**(c) HapHiC clusters combined into $`K`$ haplotype sets with the truth assembly**

| Set | Clusters | Chromosomes | Total (Mb) | Scaffold N50 (Mb) | BUSCO (%) single | BUSCO (%) duplicated | BUSCO (%) complete | QV |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| **O. viciifolia** |  |  |  |  |  |  |  |  |
| 1 | 7 | 7 | 524.4 | 74.45 | 90.38 | 4.64 | 95.0 | 67.94 |
| 2 | 7 | 7 | 516.8 | 72.19 | 86.43 | 4.44 | 90.9 | 67.48 |
| 3 | 7 | 7 | 513.7 | 72.67 | 88.80 | 4.15 | 93.0 | 68.38 |
| 4 | 7 | 7 | 532.4 | 72.48 | 87.66 | 4.54 | 92.2 | 67.71 |
| **M. acuminata** |  |  |  |  |  |  |  |  |
| 1 | 12 | 10 | 414.9 | 42.48 | 68.56 | 5.43 | 74.0 | 70.24 |
| 2 | 10 | 9 | 401.8 | 45.08 | 61.25 | 10.81 | 72.1 | 70.84 |
| 3 | 11 | 10 | 468.4 | 46.78 | 69.69 | 16.73 | 86.4 | 70.06 |
| **M. sativa** |  |  |  |  |  |  |  |  |
| 1 | 8 | 8 | 661.5 | 85.96 | 86.67 | 4.29 | 91.0 | 62.53 |
| 2 | 8 | 8 | 647.6 | 81.80 | 83.37 | 4.74 | 88.1 | 62.71 |
| 3 | 8 | 8 | 640.3 | 81.02 | 84.11 | 5.53 | 89.6 | 62.83 |
| 4 | 8 | 8 | 626.4 | 77.02 | 81.54 | 4.24 | 85.8 | 62.64 |
| **S. tuberosum** |  |  |  |  |  |  |  |  |
| 1 | 12 | 10 | 556.0 | 67.46 | 59.03 | 8.64 | 67.7 | 68.28 |
| 2 | 12 | 11 | 458.1 | 49.37 | 50.54 | 8.19 | 58.7 | 68.56 |
| 3 | 10 | 10 | 402.8 | 55.82 | 53.31 | 5.92 | 59.2 | 66.98 |
| 4 | 14 | 12 | 580.3 | 54.67 | 55.43 | 11.40 | 66.8 | 66.10 |
| **H. maculatum** |  |  |  |  |  |  |  |  |
| 1 | 6 | 6 | 290.4 | 52.81 | 45.80 | 22.16 | 68.0 | 65.81 |
| 2 | 9 | 8 | 262.6 | 33.68 | 72.95 | 6.81 | 79.8 | 69.31 |
| 3 | 8 | 8 | 225.5 | 30.64 | 68.11 | 6.17 | 74.3 | 68.39 |
| 4 | 9 | 7 | 239.3 | 31.55 | 69.99 | 7.50 | 77.5 | 69.38 |

Bin is the haplotype bin, in the order the method emits them. Groups is the number of scaffold groups the bin yielded, and the anchored fraction is read together with it. Total is the length of the contigs of at least 200 kb, which are the contigs in every column, and N50 is the length-weighted median length of these contigs or of the scaffolds. Scaffolds is the number of sequences in the scaffolded assembly, which are the scaffold groups and the contigs left unanchored. Anchored is the share of Total placed into a scaffold group. BUSCO single, duplicated and complete are percentages of embryophyta_odb12 on the final scaffolds, with complete the sum of the first two. QV is the Merqury quality value of these contigs. In panel b both arms receive the identical bin contigs and the identical Hi-C alignment, and differ only in whether HapHiC is given the chromosome groups of stage B as its starting partition; the de novo arm is HapHiC at its default settings, asked for $`C`$ groups. Panel c is given for comparison with panel a; its haplotype sets are built as described in Supplementary Section S1.11. Clusters is the number of HapHiC clusters in the set and Chromosomes the number of distinct chromosomes they cover; a set with more clusters than chromosomes holds two clusters of one chromosome. The sets contain only the sequence HapHiC placed into clusters, and 449, 432, 1,194, 1,419 and 545 Mb of its input, in the genome order of the table, are in no cluster. BUSCO and QV are computed with the same tools as in panel a, on the scaffolds HapHiC built from the pre-assembly unitigs; the sets were not assembled again from reads and no length filter was applied to them.

<a id="table-s11"></a>

### Supplementary Table S11. Read accuracy stratified by haplotype identity and by alignability, for each genome and chromosome, and the alignment between haplotypes.

**(a) Read accuracy by identity to the best-covering other haplotype**

| Identity stratum (%) | Reads | Share of reads (%) | Accuracy (%) | Within chromosome difference | Within chromosome accuracy |
|:--|--:|--:|--:|--:|--:|
| **O. viciifolia*, 5,999,407 truth-labelled reads, chance 25.0%** |  |  |  |  |  |
| $`<`$95 | 976,649 | 16.3 | 99.5 | +0.4 | 99.5 |
| 95.0–96.0 | 677,490 | 11.3 | 99.3 | +0.1 | 99.3 |
| 96.0–97.0 | 1,250,587 | 20.8 | 99.4 | +0.3 | 99.4 |
| 97.0–98.0 | 1,630,300 | 27.2 | 99.2 | +0.0 | 99.2 |
| 98.0–99.0 | 944,888 | 15.7 | 99.2 | +0.0 | 99.2 |
| 99.0–99.5 | 227,269 | 3.8 | 98.4 | −0.8 | 98.3 |
| 99.5–100.0 | 181,339 | 3.0 | 95.4 | −3.7 | 95.5 |
| No alignment | 110,885 | 1.8 | 99.1 |  |  |
| All truth-labelled reads | 5,999,407 | 100.0 | 99.2 |  | 99.2 |
| **M. acuminata*, 5,568,992 truth-labelled reads, chance 33.3%** |  |  |  |  |  |
| $`<`$95 | 553,938 | 9.9 | 96.7 | +3.4 | 96.2 |
| 95.0–96.0 | 444,541 | 8.0 | 97.4 | +3.9 | 96.7 |
| 96.0–97.0 | 808,214 | 14.5 | 96.8 | +3.5 | 96.3 |
| 97.0–98.0 | 1,971,365 | 35.4 | 92.0 | −1.8 | 91.0 |
| 98.0–99.0 | 1,194,749 | 21.5 | 91.6 | −1.2 | 91.6 |
| 99.0–99.5 | 239,622 | 4.3 | 92.4 | +4.5 | 97.3 |
| 99.5–100.0 | 292,372 | 5.2 | 76.2 | −8.9 | 83.9 |
| No alignment | 64,191 | 1.2 | 99.4 |  |  |
| All truth-labelled reads | 5,568,992 | 100.0 | 92.8 |  | 92.8 |
| **M. sativa*, 4,503,949 truth-labelled reads, chance 25.0%** |  |  |  |  |  |
| $`<`$95 | 334,835 | 7.4 | 84.4 | +1.5 | 83.5 |
| 95.0–96.0 | 244,510 | 5.4 | 88.5 | +5.8 | 87.8 |
| 96.0–97.0 | 491,904 | 10.9 | 88.5 | +6.1 | 88.0 |
| 97.0–98.0 | 1,043,196 | 23.2 | 88.4 | +6.1 | 88.1 |
| 98.0–99.0 | 1,535,443 | 34.1 | 82.8 | +1.2 | 83.2 |
| 99.0–99.5 | 669,344 | 14.9 | 68.3 | −13.2 | 68.8 |
| 99.5–100.0 | 173,337 | 3.8 | 57.3 | −23.7 | 58.2 |
| No alignment | 11,380 | 0.3 | 63.1 |  |  |
| All truth-labelled reads | 4,503,949 | 100.0 | 82.0 |  | 82.0 |
| **S. tuberosum*, 2,242,004 truth-labelled reads, chance 25.0%** |  |  |  |  |  |
| $`<`$95 | 444,017 | 19.8 | 72.5 | −2.0 | 72.6 |
| 95.0–96.0 | 257,540 | 11.5 | 77.5 | +2.9 | 77.5 |
| 96.0–97.0 | 460,093 | 20.5 | 70.1 | −3.1 | 71.5 |
| 97.0–98.0 | 440,439 | 19.6 | 79.7 | +4.8 | 79.4 |
| 98.0–99.0 | 406,829 | 18.1 | 80.2 | +4.6 | 79.2 |
| 99.0–99.5 | 111,481 | 5.0 | 82.0 | +6.7 | 81.3 |
| 99.5–100.0 | 74,266 | 3.3 | 54.1 | −20.5 | 54.1 |
| No alignment | 47,339 | 2.1 | 40.8 |  |  |
| All truth-labelled reads | 2,242,004 | 100.0 | 74.6 |  | 74.6 |
| **H. maculatum*, 3,306,775 truth-labelled reads, chance 25.0%** |  |  |  |  |  |
| $`<`$95 | 755,387 | 22.8 | 62.6 | −2.7 | 66.5 |
| 95.0–96.0 | 469,680 | 14.2 | 80.6 | +11.1 | 80.3 |
| 96.0–97.0 | 245,223 | 7.4 | 69.8 | −0.6 | 68.6 |
| 97.0–98.0 | 189,094 | 5.7 | 59.5 | −9.8 | 59.4 |
| 98.0–99.0 | 572,521 | 17.3 | 64.2 | −7.5 | 61.8 |
| 99.0–99.5 | 598,095 | 18.1 | 69.3 | −2.1 | 67.1 |
| 99.5–100.0 | 434,876 | 13.2 | 76.7 | +7.3 | 76.5 |
| No alignment | 41,899 | 1.3 | 90.7 |  |  |
| All truth-labelled reads | 3,306,775 | 100.0 | 69.2 |  | 69.2 |

**(b) The same identity strata within each chromosome**

**O. viciifolia**

| Chromosome | Quantity | All windows | Identity (%) to the best-covering other haplotype $`<`$95 | Identity (%) to the best-covering other haplotype 95–96 | Identity (%) to the best-covering other haplotype 96–97 | Identity (%) to the best-covering other haplotype 97–98 | Identity (%) to the best-covering other haplotype 98–99 | Identity (%) to the best-covering other haplotype 99–99.5 | Identity (%) to the best-covering other haplotype 99.5–100 | No alignment | Mean alignability (%) |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | accuracy (%) | 99.8 | 99.8 | 99.8 | 100.0 | 99.9 | 99.8 | 99.8 | 98.8 | 99.8 | 52.5 |
|  | reads (1000s) | 923 | 100 | 85 | 187 | 295 | 184 | 41 | 21 | 10 |  |
| 2 | accuracy (%) | 98.8 | 99.1 | 99.1 | 99.4 | 98.5 | 98.8 | 97.0 | 93.2 | 99.4 | 53.9 |
|  | reads (1000s) | 1,081 | 137 | 115 | 239 | 338 | 179 | 32 | 17 | 24 |  |
| 3 | accuracy (%) | 99.5 | 99.6 | 99.8 | 99.9 | 99.6 | 99.8 | 95.4 | 94.7 | 98.1 | 48.7 |
|  | reads (1000s) | 823 | 198 | 111 | 186 | 186 | 95 | 19 | 10 | 18 |  |
| 4 | accuracy (%) | 99.3 | 99.5 | 99.3 | 99.5 | 99.6 | 99.0 | 98.5 | 97.6 | 99.1 | 50.6 |
|  | reads (1000s) | 743 | 126 | 95 | 137 | 211 | 121 | 24 | 10 | 18 |  |
| 5 | accuracy (%) | 98.1 | 99.6 | 97.3 | 98.1 | 97.9 | 99.7 | 97.0 | 89.8 | 100.0 | 54.1 |
|  | reads (1000s) | 691 | 122 | 89 | 141 | 185 | 95 | 16 | 27 | 16 |  |
| 6 | accuracy (%) | 99.0 | 99.3 | 99.6 | 99.5 | 99.4 | 97.8 | 99.0 | 97.8 | 98.7 | 50.6 |
|  | reads (1000s) | 801 | 175 | 84 | 152 | 145 | 104 | 55 | 67 | 19 |  |
| 7 | accuracy (%) | 99.4 | 99.8 | 99.9 | 99.4 | 99.6 | 99.4 | 99.2 | 93.4 | 99.9 | 51.4 |
|  | reads (1000s) | 937 | 120 | 99 | 207 | 271 | 166 | 40 | 28 | 6 |  |

**M. acuminata**

| Chromosome | Quantity | All windows | Identity (%) to the best-covering other haplotype $`<`$95 | Identity (%) to the best-covering other haplotype 95–96 | Identity (%) to the best-covering other haplotype 96–97 | Identity (%) to the best-covering other haplotype 97–98 | Identity (%) to the best-covering other haplotype 98–99 | Identity (%) to the best-covering other haplotype 99–99.5 | Identity (%) to the best-covering other haplotype 99.5–100 | No alignment | Mean alignability (%) |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | accuracy (%) | 99.7 | 99.7 | 99.8 | 99.8 | 99.6 | 99.8 | 100.0 | - | 99.9 | 68.6 |
|  | reads (1000s) | 502 | 66 | 49 | 80 | 203 | 84 | 1 | - | 18 |  |
| 2 | accuracy (%) | 91.6 | 99.9 | 99.9 | 99.3 | 92.4 | 95.1 | 58.1 | 22.0 | 100.0 | 73.3 |
|  | reads (1000s) | 400 | 57 | 45 | 75 | 135 | 63 | 1 | 24 | 0 |  |
| 3 | accuracy (%) | 95.7 | 99.9 | 99.9 | 99.9 | 98.7 | 99.7 | 60.5 | 35.1 | 99.8 | 75.8 |
|  | reads (1000s) | 501 | 56 | 43 | 67 | 196 | 101 | 14 | 20 | 3 |  |
| 4 | accuracy (%) | 99.4 | 99.9 | 99.5 | 99.8 | 99.3 | 99.1 | 99.9 | 89.0 | 99.5 | 78.5 |
|  | reads (1000s) | 588 | 38 | 38 | 92 | 248 | 154 | 4 | 0 | 13 |  |
| 5 | accuracy (%) | 90.5 | 99.9 | 99.9 | 97.2 | 82.8 | 90.8 | 97.0 | 38.2 | 94.4 | 74.5 |
|  | reads (1000s) | 518 | 43 | 37 | 67 | 111 | 177 | 62 | 16 | 5 |  |
| 6 | accuracy (%) | 99.8 | 99.9 | 99.6 | 100.0 | 99.8 | 99.6 | 99.9 | 97.8 | 100.0 | 81.4 |
|  | reads (1000s) | 563 | 31 | 35 | 93 | 270 | 130 | 1 | 0 | 3 |  |
| 7 | accuracy (%) | 88.0 | 74.8 | 69.6 | 75.8 | 86.8 | 94.9 | 99.1 | 85.1 | 100.0 | 77.6 |
|  | reads (1000s) | 509 | 41 | 23 | 47 | 186 | 117 | 84 | 6 | 4 |  |
| 8 | accuracy (%) | 99.8 | 99.9 | 99.7 | 99.9 | 99.7 | 99.9 | 100.0 | - | 99.9 | 72.0 |
|  | reads (1000s) | 652 | 103 | 79 | 100 | 240 | 116 | 1 | - | 13 |  |
| 9 | accuracy (%) | 82.9 | 99.8 | 99.9 | 91.5 | 61.2 | 74.2 | 88.1 | 94.9 | 99.9 | 78.3 |
|  | reads (1000s) | 575 | 43 | 34 | 62 | 124 | 129 | 38 | 142 | 2 |  |
| 10 | accuracy (%) | 82.8 | 99.1 | 100.0 | 95.3 | 83.0 | 59.9 | 67.7 | 50.0 | 100.0 | 72.8 |
|  | reads (1000s) | 415 | 51 | 44 | 76 | 141 | 73 | 6 | 24 | 0 |  |
| 11 | accuracy (%) | 83.3 | 71.8 | 79.7 | 93.7 | 79.2 | 80.5 | 89.2 | 87.7 | 99.9 | 77.5 |
|  | reads (1000s) | 347 | 25 | 17 | 50 | 116 | 51 | 27 | 59 | 1 |  |

**M. sativa**

| Chromosome | Quantity | All windows | Identity (%) to the best-covering other haplotype $`<`$95 | Identity (%) to the best-covering other haplotype 95–96 | Identity (%) to the best-covering other haplotype 96–97 | Identity (%) to the best-covering other haplotype 97–98 | Identity (%) to the best-covering other haplotype 98–99 | Identity (%) to the best-covering other haplotype 99–99.5 | Identity (%) to the best-covering other haplotype 99.5–100 | No alignment | Mean alignability (%) |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | accuracy (%) | 85.6 | 87.3 | 89.3 | 85.9 | 90.2 | 87.6 | 77.7 | 71.8 | 68.3 | 60.2 |
|  | reads (1000s) | 555 | 23 | 20 | 46 | 125 | 215 | 105 | 20 | 1 |  |
| 2 | accuracy (%) | 81.6 | 73.4 | 88.2 | 86.0 | 86.0 | 82.2 | 75.4 | 69.2 | 50.9 | 58.5 |
|  | reads (1000s) | 497 | 25 | 19 | 41 | 115 | 198 | 81 | 16 | 1 |  |
| 3 | accuracy (%) | 81.6 | 88.1 | 92.0 | 89.1 | 90.0 | 82.5 | 64.9 | 62.6 | 78.3 | 56.1 |
|  | reads (1000s) | 634 | 52 | 31 | 72 | 133 | 201 | 109 | 34 | 2 |  |
| 4 | accuracy (%) | 75.6 | 79.7 | 87.8 | 88.9 | 85.6 | 75.5 | 59.4 | 45.4 | 36.3 | 56.8 |
|  | reads (1000s) | 588 | 36 | 26 | 55 | 129 | 216 | 93 | 30 | 2 |  |
| 5 | accuracy (%) | 87.4 | 84.8 | 88.6 | 92.2 | 92.0 | 89.1 | 80.6 | 55.5 | 70.1 | 57.4 |
|  | reads (1000s) | 516 | 24 | 18 | 52 | 127 | 198 | 77 | 18 | 2 |  |
| 6 | accuracy (%) | 89.4 | 87.9 | 91.7 | 89.2 | 89.3 | 91.1 | 86.6 | 75.5 | 89.3 | 43.4 |
|  | reads (1000s) | 579 | 89 | 62 | 96 | 157 | 131 | 35 | 8 | 2 |  |
| 7 | accuracy (%) | 81.1 | 87.0 | 87.1 | 91.9 | 88.5 | 81.1 | 61.9 | 56.0 | 61.9 | 52.6 |
|  | reads (1000s) | 597 | 53 | 39 | 72 | 141 | 176 | 88 | 28 | 1 |  |
| 8 | accuracy (%) | 73.7 | 76.2 | 79.8 | 82.3 | 84.7 | 76.6 | 51.0 | 37.5 | 36.7 | 55.0 |
|  | reads (1000s) | 538 | 33 | 29 | 57 | 116 | 201 | 81 | 20 | 1 |  |

**S. tuberosum**

| Chromosome | Quantity | All windows | Identity (%) to the best-covering other haplotype $`<`$95 | Identity (%) to the best-covering other haplotype 95–96 | Identity (%) to the best-covering other haplotype 96–97 | Identity (%) to the best-covering other haplotype 97–98 | Identity (%) to the best-covering other haplotype 98–99 | Identity (%) to the best-covering other haplotype 99–99.5 | Identity (%) to the best-covering other haplotype 99.5–100 | No alignment | Mean alignability (%) |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | accuracy (%) | 70.4 | 81.6 | 66.8 | 51.5 | 70.8 | 76.4 | 76.5 | 58.0 | 94.4 | 61.5 |
|  | reads (1000s) | 330 | 85 | 40 | 64 | 59 | 56 | 15 | 9 | 3 |  |
| 2 | accuracy (%) | 58.2 | 77.8 | 82.1 | 45.6 | 58.8 | 36.9 | 33.9 | 27.2 | 94.7 | 56.5 |
|  | reads (1000s) | 197 | 51 | 22 | 66 | 26 | 22 | 4 | 4 | 0 |  |
| 3 | accuracy (%) | 61.5 | 56.4 | 59.3 | 65.0 | 63.8 | 68.8 | 65.6 | 38.5 | 30.5 | 68.4 |
|  | reads (1000s) | 128 | 4 | 9 | 30 | 36 | 27 | 8 | 7 | 7 |  |
| 4 | accuracy (%) | 76.7 | 82.9 | 74.5 | 81.9 | 83.2 | 73.1 | 77.1 | 40.4 | 78.1 | 69.5 |
|  | reads (1000s) | 93 | 9 | 11 | 20 | 26 | 14 | 5 | 7 | 1 |  |
| 5 | accuracy (%) | 86.4 | 86.4 | 88.9 | 88.1 | 85.9 | 87.9 | 78.3 | 53.5 | 86.3 | 66.5 |
|  | reads (1000s) | 102 | 36 | 19 | 23 | 12 | 7 | 1 | 2 | 2 |  |
| 6 | accuracy (%) | 79.3 | 68.9 | 89.8 | 73.5 | 89.6 | 93.5 | 94.1 | 70.3 | 26.5 | 66.8 |
|  | reads (1000s) | 257 | 15 | 17 | 66 | 45 | 48 | 36 | 7 | 24 |  |
| 7 | accuracy (%) | 76.9 | 82.2 | 77.3 | 69.7 | 77.8 | 87.5 | 71.3 | 52.4 | 41.9 | 74.6 |
|  | reads (1000s) | 171 | 6 | 12 | 34 | 51 | 45 | 14 | 5 | 3 |  |
| 8 | accuracy (%) | 75.6 | 75.2 | 74.2 | 77.2 | 74.5 | 80.2 | 90.6 | 42.4 | 74.3 | 56.7 |
|  | reads (1000s) | 178 | 52 | 31 | 38 | 30 | 17 | 6 | 4 | 1 |  |
| 9 | accuracy (%) | 82.2 | 73.6 | 84.6 | 89.0 | 85.8 | 79.8 | 85.0 | 76.3 | 57.6 | 71.4 |
|  | reads (1000s) | 250 | 19 | 19 | 36 | 61 | 88 | 9 | 15 | 3 |  |
| 10 | accuracy (%) | 73.8 | 77.7 | 85.2 | 84.1 | 81.6 | 60.7 | 80.6 | 41.4 | 12.5 | 73.8 |
|  | reads (1000s) | 76 | 4 | 11 | 20 | 15 | 14 | 3 | 8 | 1 |  |
| 11 | accuracy (%) | 75.0 | 77.5 | 66.3 | 77.5 | 79.9 | 84.8 | 82.4 | 55.0 | 30.0 | 59.7 |
|  | reads (1000s) | 167 | 50 | 43 | 29 | 22 | 15 | 4 | 2 | 2 |  |
| 12 | accuracy (%) | 78.8 | 54.6 | 95.8 | 90.6 | 94.9 | 94.6 | 98.2 | 58.9 | 85.1 | 61.5 |
|  | reads (1000s) | 292 | 112 | 25 | 33 | 58 | 55 | 6 | 2 | 2 |  |

**H. maculatum**

| Chromosome | Quantity | All windows | Identity (%) to the best-covering other haplotype $`<`$95 | Identity (%) to the best-covering other haplotype 95–96 | Identity (%) to the best-covering other haplotype 96–97 | Identity (%) to the best-covering other haplotype 97–98 | Identity (%) to the best-covering other haplotype 98–99 | Identity (%) to the best-covering other haplotype 99–99.5 | Identity (%) to the best-covering other haplotype 99.5–100 | No alignment | Mean alignability (%) |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | accuracy (%) | 60.6 | 55.1 | 89.3 | 87.1 | 24.4 | 49.8 | 54.8 | 53.8 | 99.5 | 59.7 |
|  | reads (1000s) | 398 | 98 | 48 | 30 | 37 | 53 | 53 | 55 | 24 |  |
| 2 | accuracy (%) | 53.0 | 32.1 | 49.1 | 26.1 | 50.2 | 98.1 | 98.8 | 99.4 | 76.0 | 60.1 |
|  | reads (1000s) | 510 | 257 | 69 | 24 | 17 | 26 | 40 | 67 | 9 |  |
| 3 | accuracy (%) | 70.4 | 91.5 | 93.2 | 84.9 | 60.0 | 60.2 | 60.4 | 71.4 | 36.5 | 66.4 |
|  | reads (1000s) | 535 | 69 | 62 | 24 | 33 | 148 | 134 | 63 | 2 |  |
| 4 | accuracy (%) | 74.8 | 70.5 | 96.7 | 44.5 | 82.1 | 66.0 | 82.2 | 88.0 | 98.2 | 63.6 |
|  | reads (1000s) | 453 | 118 | 68 | 60 | 20 | 65 | 59 | 61 | 1 |  |
| 5 | accuracy (%) | 80.5 | 86.5 | 89.7 | 89.8 | 81.6 | 74.2 | 74.2 | 66.8 | 100.0 | 69.3 |
|  | reads (1000s) | 339 | 70 | 60 | 27 | 17 | 60 | 75 | 29 | 0 |  |
| 6 | accuracy (%) | 83.3 | 97.2 | 93.6 | 87.6 | 86.4 | 76.6 | 68.7 | 90.4 | 96.7 | 71.9 |
|  | reads (1000s) | 347 | 40 | 42 | 22 | 18 | 78 | 77 | 67 | 3 |  |
| 7 | accuracy (%) | 65.8 | 90.1 | 76.9 | 83.6 | 59.2 | 47.4 | 53.6 | 59.6 | 96.1 | 63.3 |
|  | reads (1000s) | 344 | 50 | 63 | 29 | 18 | 68 | 67 | 46 | 2 |  |
| 8 | accuracy (%) | 71.5 | 85.1 | 62.8 | 82.2 | 63.2 | 63.2 | 77.3 | 66.3 | 99.9 | 71.2 |
|  | reads (1000s) | 381 | 53 | 57 | 28 | 29 | 74 | 94 | 46 | 1 |  |

**(c) Read accuracy by alignability of the window**

| Alignability stratum (%) | Reads | Share of reads (%) | Accuracy (%) |
|:--|--:|--:|--:|
| **O. viciifolia** |  |  |  |
| 0–25 | 1,101,892 | 18.4 | 99.1 |
| 25–50 | 1,547,729 | 25.8 | 99.1 |
| 50–75 | 2,069,651 | 34.5 | 99.1 |
| 75–95 | 1,204,874 | 20.1 | 99.5 |
| 95–100 | 75,261 | 1.3 | 98.4 |
| **M. acuminata** |  |  |  |
| 0–25 | 402,665 | 7.2 | 97.4 |
| 25–50 | 585,359 | 10.5 | 94.5 |
| 50–75 | 1,074,994 | 19.3 | 96.3 |
| 75–95 | 1,625,666 | 29.2 | 94.4 |
| 95–100 | 1,880,308 | 33.8 | 87.9 |
| **M. sativa** |  |  |  |
| 0–25 | 637,034 | 14.1 | 73.2 |
| 25–50 | 1,185,339 | 26.3 | 79.0 |
| 50–75 | 1,577,762 | 35.0 | 85.7 |
| 75–95 | 983,144 | 21.8 | 85.8 |
| 95–100 | 120,670 | 2.7 | 76.9 |
| **S. tuberosum** |  |  |  |
| 0–25 | 294,030 | 13.1 | 58.1 |
| 25–50 | 347,116 | 15.5 | 69.7 |
| 50–75 | 594,928 | 26.5 | 72.8 |
| 75–95 | 654,973 | 29.2 | 81.1 |
| 95–100 | 350,957 | 15.7 | 84.2 |
| **H. maculatum** |  |  |  |
| 0–25 | 233,686 | 7.1 | 77.9 |
| 25–50 | 564,416 | 17.1 | 55.2 |
| 50–75 | 1,095,477 | 33.1 | 69.9 |
| 75–95 | 1,254,253 | 37.9 | 73.2 |
| 95–100 | 158,943 | 4.8 | 69.8 |

**(d) Haplotype-to-haplotype alignment on chromosome 1**

| Genome | Haplotype 1 length (Mb) | Covered by (%) any haplotype | Covered by (%) haplotype 2 | Alignment blocks against haplotype 2 count | Alignment blocks against haplotype 2 N50 (kb) | Alignment blocks against haplotype 2 largest (kb) | Alignment blocks against haplotype 2 mean (kb) | Identity (%) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| *O. viciifolia* | 80.8 | 70.8 | 49.3 | 5,746 | 18.5 | 189.2 | 7.8 | 96.85 |
| *M. acuminata* | 40.7 | 84.0 | 60.0 | 1,346 | 60.5 | 224.4 | 19.2 | 96.73 |
| *M. sativa* | 82.5 | 81.0 | 59.0 | 5,585 | 24.6 | 224.0 | 9.3 | 98.04 |
| *S. tuberosum* | 83.4 | 94.7 | 84.4 | 1,850 | 623.7 | 17,753.0 | 38.4 | 98.64 |
| *H. maculatum* | 53.0 | 44.5 | 39.4 | 2,681 | 18.5 | 110.2 | 8.2 | 95.57 |

On *H. maculatum*, haplotype 1 is the divergent copy of each chromosome; haplotypes 2 to 4 of chromosome 1 are covered by another haplotype over 96.0 to 97.5% of their length.

**(e) Read accuracy by identity within each alignability band**

**O. viciifolia**

| Alignability (%) | Quantity | $`<`$95 | 95–96 | 96–97 | 97–98 | 98–99 | 99–99.5 | 99.5–100 | Band |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 0–25 | accuracy (%) | 99.3 | 99.5 | 99.0 | 98.4 | 99.2 | 99.9 | 93.9 | 99.1 |
|  | reads (1000s) | 441 | 162 | 171 | 136 | 66 | 10 | 5 | 991 |
| 25–50 | accuracy (%) | 99.7 | 99.0 | 99.4 | 99.1 | 98.6 | 98.2 | 95.9 | 99.1 |
|  | reads (1000s) | 302 | 252 | 363 | 352 | 184 | 48 | 45 | 1,548 |
| 50–75 | accuracy (%) | 99.7 | 99.6 | 99.5 | 99.1 | 99.3 | 97.5 | 92.5 | 99.1 |
|  | reads (1000s) | 167 | 215 | 535 | 678 | 332 | 82 | 61 | 2,070 |
| 75–95 | accuracy (%) | 99.0 | 99.8 | 99.6 | 99.7 | 99.5 | 99.1 | 97.6 | 99.5 |
|  | reads (1000s) | 47 | 43 | 172 | 452 | 350 | 79 | 62 | 1,205 |
| 95–100 | accuracy (%) | 100.0 | 88.9 | 99.4 | 99.7 | 97.1 | 100.0 | 98.4 | 98.4 |
|  | reads (1000s) | 19 | 5 | 10 | 11 | 14 | 8 | 8 | 75 |

**M. acuminata**

| Alignability (%) | Quantity | $`<`$95 | 95–96 | 96–97 | 97–98 | 98–99 | 99–99.5 | 99.5–100 | Band |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 0–25 | accuracy (%) | 97.3 | 95.6 | 98.4 | 96.5 | 95.0 | 74.7 | 94.2 | 97.0 |
|  | reads (1000s) | 215 | 54 | 36 | 23 | 9 | 1 | 1 | 338 |
| 25–50 | accuracy (%) | 96.4 | 98.3 | 96.7 | 89.2 | 91.5 | 91.2 | 49.4 | 94.5 |
|  | reads (1000s) | 160 | 103 | 126 | 121 | 62 | 11 | 2 | 585 |
| 50–75 | accuracy (%) | 96.1 | 98.1 | 98.6 | 97.3 | 97.1 | 96.4 | 84.6 | 96.3 |
|  | reads (1000s) | 114 | 142 | 213 | 240 | 195 | 74 | 97 | 1,075 |
| 75–95 | accuracy (%) | 95.7 | 97.2 | 96.3 | 92.5 | 95.9 | 96.5 | 90.4 | 94.4 |
|  | reads (1000s) | 49 | 118 | 322 | 669 | 309 | 78 | 81 | 1,626 |
| 95–100 | accuracy (%) | 97.2 | 95.4 | 94.2 | 90.7 | 87.7 | 84.6 | 59.2 | 87.9 |
|  | reads (1000s) | 16 | 27 | 111 | 918 | 620 | 76 | 112 | 1,880 |

**M. sativa**

| Alignability (%) | Quantity | $`<`$95 | 95–96 | 96–97 | 97–98 | 98–99 | 99–99.5 | 99.5–100 | Band |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 0–25 | accuracy (%) | 80.7 | 81.3 | 77.8 | 74.5 | 62.6 | 47.7 | 39.4 | 73.4 |
|  | reads (1000s) | 208 | 77 | 91 | 99 | 92 | 37 | 21 | 626 |
| 25–50 | accuracy (%) | 91.9 | 89.4 | 87.0 | 83.1 | 75.1 | 61.1 | 52.0 | 79.0 |
|  | reads (1000s) | 89 | 98 | 184 | 304 | 336 | 130 | 45 | 1,185 |
| 50–75 | accuracy (%) | 88.8 | 94.7 | 94.0 | 92.2 | 85.8 | 68.8 | 60.3 | 85.7 |
|  | reads (1000s) | 29 | 53 | 170 | 445 | 615 | 217 | 50 | 1,578 |
| 75–95 | accuracy (%) | 84.4 | 96.5 | 94.9 | 95.3 | 88.8 | 74.3 | 68.0 | 85.8 |
|  | reads (1000s) | 7 | 14 | 45 | 182 | 447 | 242 | 46 | 983 |
| 95–100 | accuracy (%) | 63.1 | 98.3 | 97.4 | 91.1 | 82.7 | 71.0 | 54.2 | 76.9 |
|  | reads (1000s) | 2 | 2 | 2 | 13 | 45 | 44 | 12 | 121 |

**S. tuberosum**

| Alignability (%) | Quantity | $`<`$95 | 95–96 | 96–97 | 97–98 | 98–99 | 99–99.5 | 99.5–100 | Band |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 0–25 | accuracy (%) | 65.1 | 49.9 | 56.1 | 75.0 | 81.4 | 63.8 | 23.7 | 61.5 |
|  | reads (1000s) | 157 | 38 | 33 | 8 | 5 | 1 | 4 | 247 |
| 25–50 | accuracy (%) | 72.6 | 71.7 | 56.6 | 71.8 | 79.5 | 86.7 | 58.1 | 69.7 |
|  | reads (1000s) | 103 | 53 | 77 | 47 | 42 | 13 | 12 | 347 |
| 50–75 | accuracy (%) | 67.8 | 80.2 | 65.3 | 78.4 | 78.0 | 77.0 | 61.2 | 72.8 |
|  | reads (1000s) | 105 | 79 | 155 | 118 | 100 | 23 | 15 | 595 |
| 75–95 | accuracy (%) | 92.8 | 90.3 | 80.0 | 80.4 | 79.7 | 78.5 | 57.6 | 81.1 |
|  | reads (1000s) | 45 | 66 | 152 | 183 | 152 | 35 | 22 | 655 |
| 95–100 | accuracy (%) | 94.2 | 91.7 | 88.1 | 85.0 | 83.2 | 87.0 | 49.5 | 84.2 |
|  | reads (1000s) | 34 | 22 | 43 | 84 | 108 | 39 | 21 | 351 |

**H. maculatum**

| Alignability (%) | Quantity | $`<`$95 | 95–96 | 96–97 | 97–98 | 98–99 | 99–99.5 | 99.5–100 | Band |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 0–25 | accuracy (%) | 84.5 | 51.9 | 79.3 | 71.8 | 69.2 | 62.8 | 27.8 | 75.1 |
|  | reads (1000s) | 123 | 35 | 12 | 9 | 4 | 2 | 7 | 192 |
| 25–50 | accuracy (%) | 49.2 | 85.3 | 39.5 | 32.2 | 60.7 | 59.3 | 77.8 | 55.2 |
|  | reads (1000s) | 242 | 69 | 66 | 46 | 61 | 37 | 42 | 564 |
| 50–75 | accuracy (%) | 59.0 | 87.3 | 79.2 | 70.7 | 64.4 | 63.3 | 77.2 | 69.9 |
|  | reads (1000s) | 269 | 178 | 84 | 59 | 168 | 180 | 157 | 1,095 |
| 75–95 | accuracy (%) | 74.8 | 77.0 | 82.9 | 66.7 | 65.7 | 73.7 | 78.1 | 73.2 |
|  | reads (1000s) | 99 | 172 | 70 | 67 | 300 | 337 | 209 | 1,254 |
| 95–100 | accuracy (%) | 77.2 | 86.0 | 85.3 | 58.4 | 56.6 | 69.0 | 70.3 | 69.8 |
|  | reads (1000s) | 23 | 15 | 13 | 8 | 38 | 42 | 20 | 159 |

**(f) The near-identical stratum measured inside its own alignability band**

| Genome | Alignability band (%), difference in points 0–25 | Alignability band (%), difference in points 25–50 | Alignability band (%), difference in points 50–75 | Alignability band (%), difference in points 75–95 | Alignability band (%), difference in points 95–100 |
|:--|--:|--:|--:|--:|--:|
| *O. viciifolia* | thin | −3.2 | −6.2 | −1.8 | thin |
| *M. acuminata* | thin | thin | −10.1 | +1.8 | −16.2 |
| *M. sativa* | −31.5 | −26.4 | −24.3 | −16.2 | thin |
| *S. tuberosum* | thin | thin | thin | −21.5 | −23.5 |
| *H. maculatum* | thin | +23.2 | +8.3 | +4.8 | thin |

Each truth-labelled read falls in the 100 kb window of its own truth haplotype that contains its alignment midpoint. A window's identity is the identity to its best-covering other haplotype, the one of the same chromosome that covers most of that window, measured as $`1-\mathtt{de}`$ from the minimap2 alignment, and a window has no alignment when no other haplotype of the same chromosome aligns to it at all. Accuracy is the share of a stratum's reads placed in the bin matched to their truth haplotype. In panel a the within-chromosome difference is the read-weighted mean, over chromosomes, of the stratum's accuracy minus that chromosome's own accuracy, and the within-chromosome accuracy is that difference added to the genome's accuracy over all truth-labelled reads. Alignability is the share of a window that the alignments of the other haplotypes of the same chromosome cover, averaged over those haplotypes; the strata of panel c are a window's own value and panel b gives the read-weighted mean, over that chromosome's truth-labelled reads, of the alignability of the window each read falls in. In panel d haplotype 1 of chromosome 1 is the target and the other haplotypes of that chromosome are the queries of one minimap2 run per chromosome and haplotype; blocks, block lengths and mean identity are over the alignment blocks whose query is haplotype 2, and N50 is the length-weighted median block length. Chance accuracy is 25.0% at $`K=4`$ and 33.3% at $`K=3`$. Panels e and f cross the two strata, so a cell holds only the reads that are both in that identity stratum and in that alignability band. The Band column of panel e is that band over the windows carrying an identity, so it excludes the windows with no alignment that panel a counts in its own row and panel c counts in its 0–25 stratum. Panel f takes the near-identical stratum, 99.5 to 100% identity, and gives the read-weighted mean, over chromosomes, of the cell's accuracy minus that chromosome's accuracy in the same band, so chromosome-level failures and alignability are both held fixed; a cell is reported as thin when fewer than 20,000 reads contribute, a stricter limit than the 5,000 reads of Figure 2 of the main text because each cell of panel f is divided again by chromosome. Panel e gives the number of reads behind every cell.

<a id="table-s12"></a>

### Supplementary Table S12. The reference-free application: AlBVR2 input and pipeline output.

**(a) Sequencing and assembly input**

| Quantity | AlBVR2 |
|:--|:--|
| Species and individual | *Medicago sativa*, AlBVR2 |
| Ploidy $`K`$ | 4 |
| Chromosomes $`C`$ | 8 |
| Truth assembly | none |
| High-fidelity reads | 10,437,216 |
| Yield (Gb) | 134.8 |
| Read N50 (kb) | 15.1 |
| Hi-C alignments retained | 534,249,865 |
| Haploid read depth $`d`$ | 36 |
| Primary contigs (Mb) | 1,325.8 |
| Primary contigs (count) | 4,640 |
| Unitig graph (Mb) | 3,914.3 |
| Unitigs | 40,029 |
| Collapsed unitig length (%) | 3.7 |

**(b) What the run produced**

| Quantity | AlBVR2 |
|:--|:--|
| Uncollapsed and low-depth unitigs in paths | 35,097 |
| Paths | 31,161 |
| Chromosome groups | 8 |
| Weight $`\lambda`$ of $`R`$ | 0.211689 |
| Paths labelled | 28,783 |
| Reads recruited to a unitig | 10,402,117 |
| Long reads given a bin | 10,219,325 |
| Collapsed unitigs | 1,170 |
| Collapsed unitigs binned | 885 |
| Reads added by binning them | 722,621 |

AlBVR2 is a second *Medicago sativa* individual, distinct from the `Xinjiangdaye' line of the five-genome benchmark. No haplotype-resolved assembly of this individual exists, so no read accuracy is reported for it. $`K`$, ploidy; $`C`$, chromosome number; N50, length-weighted median read length. Haploid read depth $`d`$ is the depth of one haplotype estimated from the unitig depth distribution. Collapsed unitig length is the share of unitig graph length at copy number two or more. Hi-C alignments retained counts read ends at mapping quality 20 or more. Collapsed unitigs binned are those given at least one bin, and the reads added by binning them are the reads on those unitigs. A path is a chain of uncollapsed and low-depth unitigs joined across unambiguous links. $`\lambda`$ is the weight of the cannot-link evidence.

<a id="table-s13"></a>

### Supplementary Table S13. AlBVR2 assembly statistics per haplotype bin, and seeded against de novo scaffolding.

**(a) Per haplotype bin**

| Bin | Groups | Total (Mb) | N50 (Mb) contig | N50 (Mb) scaffold | Scaffolds | Anchored (%) | BUSCO (%) single | BUSCO (%) duplicated | BUSCO (%) complete | QV |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | 8 | 705.8 | 2.76 | 92.68 | 8 | 100.0 | 90.33 | 3.85 | 94.2 | 64.53 |
| 2 | 8 | 725.2 | 3.07 | 92.20 | 8 | 100.0 | 89.68 | 3.80 | 93.5 | 64.39 |
| 3 | 8 | 710.6 | 3.28 | 90.85 | 8 | 100.0 | 90.33 | 4.20 | 94.5 | 65.44 |
| 4 | 8 | 724.4 | 3.13 | 94.61 | 8 | 100.0 | 88.94 | 4.79 | 93.7 | 64.74 |

**(b) Scaffolding seeded with the chromosome groups against scaffolding de novo**

| Bin | Scaffold groups, de novo | Anchored (%), de novo | Scaffold groups, seeded | Anchored (%), seeded |
|--:|--:|--:|--:|--:|
| 1 | 8 | 81.0 | 8 | 100.0 |
| 2 | 8 | 85.7 | 8 | 100.0 |
| 3 | 8 | 81.1 | 8 | 100.0 |
| 4 | 8 | 78.2 | 8 | 100.0 |

Bin is the haplotype bin, in the order the method emits them. Groups is the number of scaffold groups the bin yielded, and the anchored fraction is read together with it. Total is the length of the contigs of at least 200 kb, which are the contigs in every column, and N50 is the length-weighted median length of these contigs or of the scaffolds. Scaffolds is the number of sequences in the scaffolded assembly, which are the scaffold groups and the contigs left unanchored. Anchored is the share of Total placed into a scaffold group. BUSCO single, duplicated and complete are percentages of embryophyta_odb12 on the final scaffolds, with complete the sum of the first two. QV is the Merqury quality value of these contigs. In panel b both arms receive the identical bin contigs and the identical Hi-C alignment and both are asked for eight groups, and they differ only in whether HapHiC is given the chromosome groups of stage B as its starting partition. The de novo columns show the clustering HapHiC itself selects when all contigs enter its clustering (`--Nx 100`) and its inflation range is set to 3.0 to 20.0 in steps of 0.5.

<a id="table-s14"></a>

### Supplementary Table S14. 5-methylcytosine (5mC) as a third kind of evidence, tested on *O. viciifolia*, *H. maculatum* and AlBVR2.

**(a) Read accuracy (%) over the annealing solutions of each arm**

| Arm | Runs | Mean | SD | Lowest | Highest | Selected |
|:--|--:|--:|--:|--:|--:|--:|
| No coupling | 11 | 94.80 | 2.40 | 90.4 | 98.3 | 93.2 |
| 5mC coupling | 11 | 94.61 | 1.29 | 93.2 | 95.8 | 93.2 |
| Shuffled partners 1 | 11 | 94.35 | 1.33 | 93.2 | 95.8 | 95.7 |
| Shuffled partners 2 | 11 | 94.34 | 1.31 | 93.2 | 95.8 | 93.2 |
| Shuffled partners 3 | 11 | 94.27 | 1.68 | 93.2 | 98.2 | 93.2 |
| Shuffled partners, pooled | 33 | 94.32 | 1.40 | 93.2 | 98.2 |  |

**(b) Every run, read accuracy (%), by random number stream**

| Arm | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| No coupling | 90.4 | 95.8 | 95.7 | 95.8 | 98.3 | 93.2 | 95.7 | 98.3 | 93.2 | 93.2 | 93.2 |
| 5mC coupling | 95.8 | 93.5 | 95.7 | 95.8 | 95.7 | 93.2 | 95.7 | 93.2 | 93.2 | 95.7 | 93.2 |
| Shuffled partners 1 | 93.2 | 95.7 | 93.2 | 93.2 | 93.2 | 95.7 | 93.2 | 95.7 | 95.8 | 93.2 | 95.8 |
| Shuffled partners 2 | 93.2 | 95.7 | 93.2 | 93.2 | 93.2 | 95.7 | 93.2 | 95.8 | 95.7 | 95.6 | 93.2 |
| Shuffled partners 3 | 93.2 | 98.2 | 93.2 | 93.2 | 95.7 | 93.2 | 93.2 | 95.0 | 93.2 | 95.7 | 93.2 |
| 5mC coupling minus no coupling | +5.4 | −2.3 | 0.0 | 0.0 | −2.6 | 0.0 | 0.0 | −5.1 | 0.0 | +2.5 | 0.0 |

**(c) Path pairs that the coupling covers and reads whose haplotype it changes**

| Quantity | Value |
|:--|:--|
| Paths | 2,863 |
| Coupled path pairs | 692 |
| Cannot-link path pairs | 54,498 |
| Coupled pairs as a share of cannot-link pairs (%) | 1.27 |
| Coupling weight $`\nu`$ | 0.01269771 |
| Shuffled runs at or above the coupled arm's mean | 14 of 33 |
| Shuffled arms whose selected solution the coupled arm beats | 0 of 3 |
| Reads changing haplotype when the coupling is turned on (%) | 4.44 (0.40 to 8.35) |
| Reads changing haplotype when the random number stream is changed (%) | 4.64 (0.13 to 8.32) |

**(d) The test for a methylation signal on H. maculatum, without truth labels**

| Quantity | Value |
|:--|:--|
| Unitigs with an exact position on the primary contigs | 5,698 |
| Methylation site observations | 18,501,503 |
| Sites at a shared interval | 1,942,652 |
| Read depth required to call a site | 15 |
| Shared sites required to score a pair | 209 |
| Path pairs scored | 2,213 |
| of them, pairs given the same label | 145 |
| of them, pairs given different labels | 2,068 |
| Area under the receiver operating characteristic curve | 0.486 |
| Permutation null | 0.500 $`\pm`$ 0.023 |
| $`p`$ | 0.755 |
| Reads moved | none, the term was not applied |

**(e) AlBVR2, 5mC from nanopore reads, without truth labels**

| Quantity | Value | Value |
|:--|--:|--:|
| Path pairs scored | 11,460 |  |
| Area under the receiver operating characteristic curve | 0.669 |  |
| Permutation null | 0.500 $`\pm`$ 0.007 |  |
| Coupled path pairs | 5,338 |  |
| Coupling weight $`\nu`$ | 0.00144866 |  |
| Agreement between two solutions (%) | Reads in the same bin | Contact-weighted pairs |
| No coupling and 5mC coupling, same stream | 85.9 | 91.0 |
| No coupling and shuffled partners, same stream | 86.0 | 91.0 |
| 5mC coupling and shuffled partners, same stream | 85.9 | 90.9 |
| No coupling, two different streams | 86.0 | 90.9 |
| Streams where 5mC coupling is the closer arm to no coupling | 3 of 11 | 6 of 11 |

Read accuracy is the share of all truth-labelled reads placed in the bin matched to their truth haplotype. Each arm is eleven annealing solutions of the same chromosome groups, differing only in the random number stream; the coupled arm adds the term $`\nu P`$ to the energy, and each shuffled arm redistributes the same 692 coupling values over randomly chosen pairs of paths, keeping their number, their magnitudes and $`\nu`$. Selected is the read accuracy of the one solution that the solution selection of Supplementary Section S1.6 returns for that arm. A random number stream is the sequence of random numbers set by one seed. Each column of panel b is one random number stream, so the runs in it differ only in the coupling, and the last row is the coupled arm minus the no-coupling arm at the same stream. In panel c a read changes haplotype when the haplotype its bin was matched to by the per-chromosome matching differs between two runs, so relabelling the bins does not count as a change; the coupling figure is the mean over the eleven random number streams run in both arms and the random number stream figure is the mean over the fifty-five pairs of no-coupling solutions, with the ranges in brackets. The released code leaves $`\nu`$ at zero and no other result in this paper used the coupling. Panel d is the truth-free test of Supplementary Section S1.13 on a second genome, and panel e applies that test and then the coupling of panels a to c to AlBVR2, which has no truth assembly, with 5mC called on nanopore reads. Two solutions are compared within each chromosome group, where the bin numbers of one are matched to those of the other: reads in the same bin is the share of reads on paths given matching bins, and contact-weighted pairs is the share of Hi-C contact between pairs of paths that both solutions place together or both place apart. Same-stream rows are means over the eleven random number streams and the last agreement row is the mean over the fifty-five pairs of no-coupling solutions. _[pending] [To be replaced by the rerun with the current steps; see Supplementary Section S1.13.]_

![FigS1_identity_hypericum](supplementary/figures/FigS1_identity_hypericum.png)

**Supplementary Figure S1. Read accuracy against haplotype identity on two chromosomes of *H. maculatum*.**

Read accuracy (%) of the truth-labelled reads in each identity stratum, where a read's identity is that of the 100 kb window of its truth haplotype containing its alignment midpoint, measured against the best-covering other haplotype of the same chromosome. Chromosome 5 is resolved, at 80.5% accuracy over the whole chromosome, and chromosome 2 is not, at 53.0%. The dotted line marks random assignment at $`K=4`$. The values are those of Supplementary Table S11b, which also gives the number of reads in each stratum.

![FigS2_albvr2_contact_maps](supplementary/figures/FigS2_albvr2_contact_maps.png)

**Supplementary Figure S2. Hi-C contact maps of the four AlBVR2 haplotype bins.**

Each panel is one AlBVR2 haplotype bin, scaffolded with the chromosome groups, which is the seeded arm of Supplementary Table S13. The x axis is position along the eight scaffold groups in Mb and the y axis names the groups; grey lines mark the boundaries between groups, and colour is the Knight-Ruiz (KR) normalised (Knight and Ruiz, 2013) contact count in 1 Mb windows, on the scale of that panel's own colour bar.

![FigS3_albvr2_cphasing_contact_map](supplementary/figures/FigS3_albvr2_cphasing_contact_map.png)

**Supplementary Figure S3. Hi-C contact map of the 32 scaffolds that C-Phasing returns on AlBVR2.**

C-Phasing was given the AlBVR2 unitigs and asked for eight chromosome groups of four haplotypes (Supplementary Table S3). The x axis is position along the 32 scaffolds in Mb and the y axis names them as C-Phasing does, by chromosome group and haplotype; grey lines mark the boundaries between scaffolds, and colour is the KR normalised contact count in 1 Mb windows, as in Supplementary Figure S2. The scaffolds hold 2.81 Gb, and their haplotype numbers are not matched between chromosome groups. HapHiC writes no scaffolds on AlBVR2 (Supplementary Section S2), so it has no contact map.

## References

- Cheng, Haoyu, Concepcion, Gregory T., Feng, Xiaowen, et al. (2021). Haplotype-resolved de novo assembly using phased assembly graphs with hifiasm. *Nature Methods* 18:170-175. https://doi.org/10.1038/s41592-020-01056-5
- Rautiainen, Mikko, Nurk, Sergey, Walenz, Brian P., et al. (2023). Telomere-to-telomere assembly of diploid chromosomes with Verkko. *Nature Biotechnology* 41:1474-1482. https://doi.org/10.1038/s41587-023-01662-6
- Koren, Sergey, Walenz, Brian P., Berlin, Konstantin, et al. (2017). Canu: scalable and accurate long-read assembly via adaptive $`k`$-mer weighting and repeat separation. *Genome Research* 27:722-736. https://doi.org/10.1101/gr.215087.116
- Dudchenko, Olga, Batra, Sanjit S., Omer, Arina D., et al. (2017). De novo assembly of the Aedes aegypti genome using Hi-C yields chromosome-length scaffolds. *Science* 356:92-95. https://doi.org/10.1126/science.aal3327
- Zhou, Chenxi, McCarthy, Shane A., Durbin, Richard (2023). YaHS: yet another Hi-C scaffolding tool. *Bioinformatics* 39:btac808. https://doi.org/10.1093/bioinformatics/btac808
- Li, Heng (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34:3094-3100. https://doi.org/10.1093/bioinformatics/bty191
- Rao, Suhas S. P., Huntley, Miriam H., Durand, Neva C., et al. (2014). A 3D map of the human genome at kilobase resolution reveals principles of chromatin looping. *Cell* 159:1665-1680. https://doi.org/10.1016/j.cell.2014.11.021
- Blondel, Vincent D., Guillaume, Jean-Loup, Lambiotte, Renaud, et al. (2008). Fast unfolding of communities in large networks. *Journal of Statistical Mechanics: Theory and Experiment* 2008:P10008. https://doi.org/10.1088/1742-5468/2008/10/P10008
- Hagberg, Aric A., Schult, Daniel A., Swart, Pieter J. (2008). Exploring network structure, dynamics, and function using NetworkX. *Proceedings of the 7th Python in Science Conference (SciPy 2008)* 11-15.
- Reichardt, Jörg, Bornholdt, Stefan (2006). Statistical mechanics of community detection. *Physical Review E* 74:016110. https://doi.org/10.1103/PhysRevE.74.016110
- Kirkpatrick, S., Gelatt, C. D., Vecchi, M. P. (1983). Optimization by simulated annealing. *Science* 220:671-680. https://doi.org/10.1126/science.220.4598.671
- Metropolis, Nicholas, Rosenbluth, Arianna W., Rosenbluth, Marshall N., et al. (1953). Equation of state calculations by fast computing machines. *The Journal of Chemical Physics* 21:1087-1092. https://doi.org/10.1063/1.1699114
- Besag, Julian (1986). On the statistical analysis of dirty pictures. *Journal of the Royal Statistical Society Series B* 48:259-279. https://doi.org/10.1111/j.2517-6161.1986.tb01412.x
- Kernighan, B. W., Lin, S. (1970). An efficient heuristic procedure for partitioning graphs. *The Bell System Technical Journal* 49:291-307. https://doi.org/10.1002/j.1538-7305.1970.tb01770.x
- Zeng, Xiaofei, Yi, Zili, Zhang, Xingtan, et al. (2024). Chromosome-level scaffolding of haplotype-resolved assemblies using Hi-C data without reference genomes. *Nature Plants* 10:1184-1200. https://doi.org/10.1038/s41477-024-01755-3
- Li, Heng (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv preprint arXiv:1303.3997*.
- Faust, Gregory G., Hall, Ira M. (2014). SAMBLASTER: fast duplicate marking and structural variant read extraction. *Bioinformatics* 30:2503-2505. https://doi.org/10.1093/bioinformatics/btu314
- Harris, Charles R., Millman, K. Jarrod, van der Walt, Stéfan J., et al. (2020). Array programming with NumPy. *Nature* 585:357-362. https://doi.org/10.1038/s41586-020-2649-2
- Virtanen, Pauli, Gommers, Ralf, Oliphant, Travis E., et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17:261-272. https://doi.org/10.1038/s41592-019-0686-2
- Danecek, Petr, Bonfield, James K., Liddle, Jennifer, et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008. https://doi.org/10.1093/gigascience/giab008
- Zhang, Haowen, Song, Li, Wang, Xiaotao, et al. (2021). Fast alignment and preprocessing of chromatin profiles with Chromap. *Nature Communications* 12:6566. https://doi.org/10.1038/s41467-021-26865-w
- Li, Heng (2022). partig: estimating similarity between all pairs of contigs. .
- Li, Heng (2023). Protein-to-genome alignment with miniprot. *Bioinformatics* 39:btad014. https://doi.org/10.1093/bioinformatics/btad014
- Manni, Mos\`e, Berkeley, Matthew R., Seppey, Mathieu, et al. (2021). BUSCO update: novel and streamlined workflows along with broader and deeper phylogenetic coverage for scoring of eukaryotic, prokaryotic, and viral genomes. *Molecular Biology and Evolution* 38:4647-4654. https://doi.org/10.1093/molbev/msab199
- Huang, Neng, Li, Heng (2023). compleasm: a faster and more accurate reimplementation of BUSCO. *Bioinformatics* 39:btad595. https://doi.org/10.1093/bioinformatics/btad595
- Rhie, Arang, Walenz, Brian P., Koren, Sergey, et al. (2020). Merqury: reference-free quality, completeness, and phasing assessment for genome assemblies. *Genome Biology* 21:245. https://doi.org/10.1186/s13059-020-02134-9
- Zhang, Xingtan, Zhang, Shengcheng, Zhao, Qian, et al. (2019). Assembly of allele-aware, chromosomal-scale autopolyploid genomes based on Hi-C data. *Nature Plants* 5:833-845. https://doi.org/10.1038/s41477-019-0487-8
- Zhang, Xingtan, Wang, Yibin, Zhao, Ping, et al. (2025). Enhanced Pore-C with C-Phasing enables chromosomal-scale, haplotype-resolved assembly of ultra-complex genomes. .
- Xiao, Pei-Xuan, Tan, Lei, Dong, Jianke, et al. (2026). Haplotype-resolved and near telomere-to-telomere assembly of the autotetraploid potato genome. *Genome Biology* 27:70. https://doi.org/10.1186/s13059-026-03980-9
- Zhang, Shengcheng (2020). popCNV: a tool for calculating copy number of genes. .
- Du, Wenjie, Li, Yanchun, Zeng, Xiaofei, et al. (2026). Assembly-graph-assisted haplotype-resolved scaffolding of polyploid genomes. *Nature Plants* 12:1960-1975. https://doi.org/10.1038/s41477-026-02422-5
- Knight, Philip A., Ruiz, Daniel (2013). A fast algorithm for matrix balancing. *IMA Journal of Numerical Analysis* 33:1029-1047. https://doi.org/10.1093/imanum/drs019
