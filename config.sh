#!/usr/bin/env bash
K=${K:?set K, the ploidy}
THREADS=${THREADS:-32}
WORK=${WORK:?set WORK}

UTG_GFA=${UTG_GFA:-${RUTG_GFA:-}}
UTG_NOSEQ=${UTG_NOSEQ:-${RUTG_NOSEQ:-}}
RUTG_GFA=${UTG_GFA:?set UTG_GFA to a hifiasm unitig graph (.p_utg.gfa recommended, or .r_utg.gfa)}
RUTG_NOSEQ=$UTG_NOSEQ
READS=${READS:?long reads, fastq[.gz]}
BACKBONE=${BACKBONE:?primary contigs of the pre-assembly (p_ctg.fa)}
HIC_BAM=${HIC_BAM:-}
HIC_R1=${HIC_R1:-}
HIC_R2=${HIC_R2:-}
ONEX=${ONEX:-}

LF_NCHROM=${LF_NCHROM:?set LF_NCHROM, the chromosome number}

LF_RESTARTS=${LF_RESTARTS:-40}
LF_SEED=${LF_SEED:-1}
LF_SEEDS=${LF_SEEDS:-11}

ONT_MOD_BAM=${ONT_MOD_BAM:-}
TRUTH_PAF=${TRUTH_PAF:-}
TRUTH_UTG=${TRUTH_UTG:-}

MAPQ=${MAPQ:-20}
SEC_N=${SEC_N:-20}
SEC_P=${SEC_P:-0.1}
MINIMAP2=${MINIMAP2:-minimap2}
SAMTOOLS=${SAMTOOLS:-samtools}
PY=${PY:-python3}
