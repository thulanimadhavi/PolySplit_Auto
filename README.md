# PolySplit-Auto

PolySplit-Auto separates the long reads of an autopolyploid into K haplotype bins, one bin
per haplotype of the genome, and assembles each bin into chromosome-scale scaffolds. It
needs only the long reads, Hi-C data from the same individual, the ploidy K and the
chromosome number C. It uses no reference genome, no parental data and no truth labels.

This repository holds the version used in the paper.

## Method in brief

The pipeline has four stages. The names below are the ones used in the paper.

| Stage | What it does | Programs |
|---|---|---|
| A. From reads to paths | Pre-assembly: hifiasm, run once at default settings to estimate the read depth of one haplotype and once set to merge the haplotypes, gives the unitig graph and the primary contigs. Then fits the haploid read depth, classifies unitigs by copy number, joins uncollapsed and low-depth unitigs into paths, recruits each read to a unitig | `collapse.sh`, `depth_fit.py`, `lf_pieces.py` |
| B. Intervals and chromosome groups | Places unitigs on the primary contigs, cuts each primary contig into intervals, counts Hi-C contacts, groups primary contigs into C chromosome groups by Louvain modularity maximisation, breaks misjoined contigs | `hic_contacts.sh`, `lf_prep.py`, `lf_contacts.py`, `lf_chrom_groups.py`, `lf_break.py` |
| C. Haplotype labelling | Builds must-link weights from Hi-C contact and cannot-link weights from shared intervals, minimises a K-state Potts energy by simulated annealing, selects one of eleven solutions, aligns labels between chromosome groups, applies a majority vote over graph neighbours to low-depth unitigs | `lf_build_w_loci.py`, `lf_anneal4.py`, `select_seed.py`, `lf_align.py`, `lf_finalize.py` |
| D. Read labelling and haplotype-separated assembly | Places collapsed unitigs by Hi-C contact, passes bins to reads, assembles each bin with hifiasm and scaffolds it with HapHiC on the chromosome groups of stage B | `shared_blocks.py`, `scaffold.sh`, `transfer_groups.py` |

## Requirements

| Tool | Version used in the paper |
|---|---|
| hifiasm | 0.19.8 |
| minimap2 | 2.31 |
| samtools | 1.24 |
| BWA-MEM | 0.7.19 |
| SAMBLASTER | 0.1.26 |
| HapHiC | 1.0.7 |
| seqkit | 2.13.0 |
| Python 3 with NumPy, SciPy, NetworkX | NumPy 1.26.4, SciPy 1.13.1, NetworkX 3.2.1 |

BWA-MEM, SAMBLASTER, HapHiC and seqkit are needed only for the assembly step
(`scaffold.sh`). Each tool is taken from `PATH`, or from the matching variable
(`HIFIASM=`, `MINIMAP2=`, `SAMTOOLS=`, `BWA=`, `SAMBLASTER=`, `SEQKIT=`, `PY=`).
`HAPHIC=` is the HapHiC folder.

## Input

| Input | Variable |
|---|---|
| Long reads (HiFi), FASTQ | `READS` |
| Hi-C read pairs from the same individual, FASTQ or BAM | `HIC_R1` and `HIC_R2`, or `HIC_BAM` |
| Ploidy K | `K` |
| Chromosome number C | `LF_NCHROM` |

## Running

**1. Pre-assembly.** Run hifiasm once at default settings and read the depth of one
haplotype (`peak_het`) from its log. Then:

```
PLOIDY=4 PEAK_HET=39 THREADS=32 ./collapse.sh asm/sample reads.fastq.gz
```

This runs hifiasm with `--n-hap K --hom-cov K*peak_het --purge-max 0.8*hom-cov -l 3 -s 0.40`
and writes the unitig graph `asm/sample.u.bp.p_utg.gfa` and the primary contigs
`asm/sample.u.bp.p_ctg.fa`.

**2. Read separation** (stages A to C and the read labelling of stage D).

```
K=4 LF_NCHROM=8 THREADS=32 \
WORK=run/sample \
UTG_GFA=asm/sample.u.bp.p_utg.gfa \
BACKBONE=asm/sample.u.bp.p_ctg.fa \
READS=reads.fastq.gz \
HIC_R1=hic_R1.fastq.gz HIC_R2=hic_R2.fastq.gz \
./run.sh
```

A run that stops can be started again with the same command; finished steps are reused.

**3. Assembly and scaffolding of each bin.**

```
K=4 NCHR=8 HIFI=reads.fastq.gz \
HIC_R1=hic_R1.fastq.gz HIC_R2=hic_R2.fastq.gz \
BACKBONE=asm/sample.u.bp.p_ctg.fa \
./scaffold.sh run/sample asm_bins/sample
```

## Output

Files in the work folder of step 2.

| File | Contents |
|---|---|
| `read_bin_shared.tsv` | read, bin. Every placed read has one bin. This is the partition that is graded |
| `read_bin_assembly.tsv` | read, bin. Reads of a collapsed unitig are dealt among its bins. This is the partition that is assembled |
| `seg_bin.tsv` | unitig, path, bin |
| `shared_blocks.tsv` | collapsed unitigs and the bins they were placed in |
| `breaks.tsv` | primary contigs that were cut, and where |
| `chromgrp.pkl` | the chromosome groups, reused by `scaffold.sh` |
| `log_select.txt` | energy of each of the eleven solutions and the one selected |

Files in the output folder of step 3, for bin `i`:

| File | Contents |
|---|---|
| `bin<i>.fa` | contigs of the bin |
| `scaffold_<i>/build/scaffolds.fa`, `scaffolds.agp` | scaffolds of the bin |
| `scaffold_<i>/map/` | Hi-C contact map of the scaffolds |
| `SCAFFOLD.log` | scaffold groups and anchored length per bin |

## Settings

Every constant has the same value on all genomes. The defaults are the values used in
the paper.

| Variable | Default | Meaning |
|---|---|---|
| `LF_SEEDS` | 11 | number of annealing solutions; one is selected |
| `LF_RESTARTS` | 40 | random restarts of the annealer per connected component |
| `MAPQ` | 20 | lowest mapping quality of a Hi-C alignment |
| `LF_SC_MINLEN` | 20000 | shortest low-depth unitig kept (bp) |
| `LF_GRPFR` | 0.5 | community size limit, as a share of the average chromosome length |
| `LF_GRPATTACH` | 1 | attach each remaining contig to the chromosome group it contacts most |
| `LF_BREAK` | 1 | break misjoined primary contigs |
| `LF_BREAK_SCORE` | 2.5 | breaking threshold |
| `LF_BREAK_MINLEN` | 10e6 | matching bases needed on each side of a cut |
| `LF_ALIGN` | 1 | align labels between chromosome groups |
| `LF_LOWNB` | 2 | majority vote over graph neighbours for low-depth unitigs |

`PYTHONHASHSEED=0` is set inside `run.sh`, so two runs on the same input give the same
labels.

## Grading against a truth assembly

When a haplotype-resolved assembly exists, align the reads to it and give the PAF as
`TRUTH_PAF`. Its sequences must be named `<chromosome>_<haplotype>`, for example `chr1_3`.
`run.sh` then writes `eval_shared.txt`: the share of reads placed, the placed-read accuracy
(the accuracy among them) and the read accuracy over all truth-labelled reads (printed as `ALL-READ`). `bin/confusion_matrix.py`
gives precision, recall and F1 per haplotype.

## Results in the paper

Read accuracy on the five benchmark genomes, with the share of truth-labelled reads placed.

| Genome | K | C | Reads placed (%) | Read accuracy (%) |
|---|---|---|---|---|
| *Onobrychis viciifolia* | 4 | 7 | 100.0 | 99.2 |
| *Musa acuminata* | 3 | 11 | 100.0 | 92.8 |
| *Medicago sativa* | 4 | 8 | 98.0 | 82.0 |
| *Solanum tuberosum* | 4 | 12 | 96.6 | 74.6 |
| *Hypericum maculatum* | 4 | 8 | 90.5 | 69.2 |

## Supplementary material

The supplementary methods, tables and figures cited in the paper are in
[`SUPPLEMENTARY.md`](SUPPLEMENTARY.md).

## Layout

```
collapse.sh        pre-assembly
run.sh             read separation
scaffold.sh        assembly and scaffolding of each bin
config.sh          inputs and defaults
bin/               the programs called by the three drivers
SUPPLEMENTARY.md   supplementary methods, tables and figures of the paper
supplementary/     figures of the supplementary material
benchmark/         scripts that produced the tables and figures of the paper
```
