# Benchmark scripts

These are the scripts that produced the tables and figures of the paper. They record the
runs as they were made: each one expects the folder layout of our benchmark, so they are a
record of the procedure and need their paths set before they run elsewhere.

## Paths

| Variable | Meaning |
|---|---|
| `BENCH_ROOT` | folder that holds one data folder per genome and the `final_benchmark` work folder |
| `POTATO_HIC` | folder of the *S. tuberosum* Hi-C FASTQ files |
| `ALBVR2_DATA` | folder of the AlBVR2 reads and Hi-C library |
| `PYTHON` | Python 3 with NumPy, SciPy and NetworkX (default `python3`) |

`config/INPUTS.tsv` lists the reads and Hi-C files of each genome with the depth settings
of the pre-assembly, and `config/config.tsv` lists the truth alignments. The folders
`stratify/`, `baselines/`, `asm_v7hyb/` and `albvr2/` keep the names they have under
`final_benchmark`, because the scripts call each other by those names.

## Which script produced what

| Item in the paper | Scripts |
|---|---|
| Pre-assembly of every genome | `collapse_all.sh`, `run_readstats.sh` |
| PolySplit-Auto runs, Table 2 | `stratify/v7hyb_all.sh`, `stratify/hyb_run.sh`, `stratify/v7hyb_quick.sh`, `stratify/hyb_relabel.py` |
| Truth labels, Table S1 | `stratify/truth_pass.sh`, `stratify/truth_mq.sh` |
| Read accuracy, precision, recall and F1, Tables 2 and S5 | `stratify/metrics.py`, `baselines/grade_readgroup.py` |
| Baselines, Tables 2 and S3 | `baselines/cphasing_run.sh`, `baselines/run_haphic.sh`, `baselines/grade_haphic.sh`, `baselines/run_gphase.sh`, `baselines/phap_run.sh`, `baselines/grade_phap.sh`, `baselines/allhic_run.sh`, `baselines/allhic_prune_partition.sh` |
| Ablation and the Hi-C control | `stratify/v7hyb_abl.sh`, `stratify/v7hyb_nohic.sh`, `stratify/randomize_hic.py` |
| Annealer search effort, Table S2 | `stratify/v7sweep_anneal.sh`, `stratify/v7sweep_common.sh` |
| Run time, Table S6 | `stratify/method_runtime.sh`, `stratify/runtime_table.sh` |
| Number of solutions, Table S4 | `stratify/v7sweep_seeds.sh`, `stratify/sweep_table.py`, `stratify/v7hyb_spread.sh`, `stratify/v7hyb_pergroup.sh`, `stratify/pergroup_select.py` |
| Unitig accuracy and switch error, Table S8 | `stratify/run_utg_acc.sh`, `stratify/utg_accuracy.py`, `stratify/switch_error.py` |
| Recovered chromosome-haplotypes, Table S9 | `stratify/homologs_all.sh`, `stratify/homologs_recovered.py`, `stratify/bijection.sh` |
| Assemblies, Tables S10 and S13 | `asm_v7hyb/asm_chain.sh`, `asm_v7hyb/lane.sh`, `asm_v7hyb/qv_piles.sh`, `assemble_piles/` |
| Accuracy against haplotype identity, Table S11, Figure 2, Figure S1 | `stratify/hapid.sh`, `stratify/hapid_windows.py`, `stratify/stratify_run.sh`, `stratify/stratify_join.py`, `stratify/stratify_cross.py`, `stratify/per_chrom_table.py`, `figures/` |
| 5-methylcytosine test, Table S14 | `stratify/meth_shuffle_ctl.py`, `albvr2/meth_ablation/` |
| Weights of the energy, Table S7 | `stratify/v7hyb_lambda.sh`, `stratify/v7hyb_lambda_all.sh`, `stratify/zero_w.py` |
| Each step removed alone, Table S7b | `stratify/v7hyb_stepdrop.sh`, `stratify/v7hyb_stepdrop_all.sh` |
| AlBVR2 without the cannot-link term, Section S2 | `stratify/albvr2_lam0.sh`, `stratify/albvr2_agree.py` |
| Intervals and primary placements, Section S1.3 | `stratify/intervals_components.py`, `stratify/group_purity_rshare.py`, `stratify/v7hyb_prim.sh`, `stratify/prim_prep.py` |
| Balance within chromosome groups, Section S1.6 | `stratify/balance_groups.py` |
| Constants, Section S1.10 | `stratify/mapq_run.sh`, `stratify/untuned_run.sh`, `stratify/v7hyb_logo.sh`, `stratify/logo_pick.py`, `stratify/logo_sig.py` |
| Unplaced reads and errors per haplotype, Section S2 | `stratify/unplaced_where.py`, `stratify/unplaced_why.py`, `stratify/unlabelled_why.py`, `stratify/hap_errors.py` |
| C-Phasing with collapsed rescue | `baselines/cphasing_rescue.sh`, `baselines/cphasing_rescue_split.py` |
| Baselines on AlBVR2 | `baselines/haphic_albvr2.sh`, `baselines/cphasing_albvr2.sh` |
