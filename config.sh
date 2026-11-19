#!/usr/bin/env bash
# PolySplit-Auto v6 configuration. Copy and edit per dataset.
K=${K:-4}
THREADS=${THREADS:-32}
WORK=${WORK:?set WORK}

# --- required inputs -------------------------------------------------------
# hifiasm unitig graph WITH sequence. p_utg is recommended (tested: XJD 79.4 vs 76.5 on r_utg, potato 69.4 vs
# 68.3): hifiasm pops tiny bubbles in p_utg, so unitigs are longer and fewer reads fall on shared stretches.
UTG_GFA=${UTG_GFA:-${RUTG_GFA:-}}
UTG_NOSEQ=${UTG_NOSEQ:-${RUTG_NOSEQ:-}}   # optional: links-only .noseq.gfa (faster)
RUTG_GFA=${UTG_GFA:?set UTG_GFA to a hifiasm unitig graph (.p_utg.gfa recommended, or .r_utg.gfa)}
RUTG_NOSEQ=$UTG_NOSEQ
READS=${READS:?long reads for separation (fastq[.gz], space-separated ok)}
BACKBONE=${BACKBONE:?collapsed assembly (p_ctg): the coordinate system for loci and chromosome groups}
HIC_BAM=${HIC_BAM:-}                # Hi-C reads in a BAM (any reference, or unaligned)
HIC_R1=${HIC_R1:-}                  # ...or paired Hi-C FASTQ. One of the two is REQUIRED:
HIC_R2=${HIC_R2:-}                  #    piles are named from Hi-C, not from hifiasm haplotypes.
ONEX=${ONEX:-}                      # 1x read depth; empty = fit from the rd:i: ladder (recommended)

# --- chromosome grouping ---------------------------------------------------
LF_NCHROM=${LF_NCHROM:-}            # number of chromosomes, optional. Empty = Louvain decides by modularity.
                                    # Set it when the Hi-C is weakly chromosome-specific: at resolution 1
                                    # Louvain can silently put almost the whole backbone in ONE group (AlBVR2:
                                    # 97%), and naming genome-wide instead of per chromosome costs 8 points on
                                    # clean data and 11-13 with noisy Hi-C. With it set, AlBVR2 gives 8 groups
                                    # at 98.3% purity and even pile sizes, at no cost in reads assigned;
                                    # potato and XJD are unchanged. HapHiC and ALLHiC also take this number.

# --- naming search ---------------------------------------------------------
LF_RESTARTS=${LF_RESTARTS:-40}      # search effort, not a model parameter: the best energy stops
                                    # improving by 40 on potato and XJD (160 gives the same energy).
LF_SEED=${LF_SEED:-1}
# how many annealing seeds to run and combine by consensus (1 = the old single-seed behaviour).
# The annealer is stochastic; the spread grows as the piece count falls. 11 is what the seed sweeps used.
LF_SEEDS=${LF_SEEDS:-11}

# --- optional ----------------------------------------------------------------
ONT_MOD_BAM=${ONT_MOD_BAM:-}        # unaligned modBAM with MM/ML: methylation REPORT only (moves nothing)
TRUTH_PAF=${TRUTH_PAF:-}            # grading only
TRUTH_UTG=${TRUTH_UTG:-}

# --- conventions -------------------------------------------------------------
MAPQ=${MAPQ:-20}
SEC_N=${SEC_N:-20}
SEC_P=${SEC_P:-0.1}
MINIMAP2=${MINIMAP2:-minimap2}
SAMTOOLS=${SAMTOOLS:-samtools}
PY=${PY:-python3}
