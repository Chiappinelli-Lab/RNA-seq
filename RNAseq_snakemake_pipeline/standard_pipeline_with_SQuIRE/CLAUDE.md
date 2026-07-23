# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Snakemake pipeline for RNA-seq analysis of **repetitive element expression** (transposable elements). Processes paired-end RNA-seq data through QC, alignment, and TE quantification at both subfamily and locus levels. Runs on the GW Pegasus SLURM cluster (RHEL 8), Chiappinelli Lab account.

## Running the Pipeline

```bash
# Set project dir and submit the controller job to SLURM
export PROJECT_DIR=/path/to/your/project
sbatch run_pipeline.sbatch

# Monitor
squeue -u $USER
tail -f logs/snakemake/snakemake_controller_<jobid>.out
```

The sbatch script activates the `snakemake.RNAseq.standard.with.SQuiRE` conda environment and runs Snakemake with the SLURM executor plugin. Individual rules are dispatched as separate SLURM jobs via `slurm_profile/config.yaml`.

### Dry run (validate without executing)

```bash
conda activate snakemake.RNAseq.standard.with.SQuiRE
snakemake --snakefile RNAseq.standard.with.SQuiRE.Snakefile --profile slurm_profile --use-conda --conda-prefix ~/snakemake_environments/RNAseq.standard.with.SQuiRE -n
```

### First-time setup

```bash
# 1. Create the controller environment (once)
ml miniconda3
conda env create -f config/envs/snakemake.yaml

# 2. Create shared conda prefix directory (once)
mkdir -p ~/snakemake_environments/RNAseq.standard.with.SQuiRE
```

Rule environments are built automatically by Snakemake on first run and cached in `~/snakemake_environments/RNAseq.standard.with.SQuiRE/`.

## Architecture

**Workflow engine:** Snakemake 8 with `snakemake-executor-plugin-slurm`. Per-rule resources (mem, runtime, CPUs) are defined in the Snakefile's `resources:` blocks — there is no separate cluster config file.

**Pipeline flow:** FastQC → TrimGalore → STAR alignment → (MultiQC + CollectRnaSeqMetrics) → (TEtranscripts + Telescope + TElocal + SQuIRE) → combine_counts / combine_squire_counts

SQuIRE runs as its own branch (squire_build_star_index → squire_clean → squire_map → squire_count → squire_combine) inside the Apptainer container specified by `SQuIRE_container`, rather than a Snakemake-managed conda env.

**Local rules** (run on the controller node, not dispatched to SLURM): `alignment_summary`, `create_count_file_list`, `combine_counts`, `squire_combine`, `all`.

**Key files:**
- `RNAseq.standard.with.SQuiRE.Snakefile` — all rules, config validation, sample ID discovery
- `config/RNAseq.standard.with.SQuiRE.Snakemake.config.yaml` — paths to genome indices, annotations, strandedness settings
- `slurm_profile/config.yaml` — SLURM executor defaults (account, partition, retries, latency-wait)
- `run_pipeline.sbatch` — controller job submission script; set `PROJECT_DIR` here
- `scripts/combine_counts.py` — merges per-sample count tables from TEtranscripts, Telescope, and TElocal into final DESeq2-ready TSVs
- `scripts/combine_squire_counts.py` — merges per-sample SQuIRE locus/subfamily/gene count files into final DESeq2-ready TSVs

**Sample discovery:** The Snakefile uses `glob_wildcards` on `raw_files/{sample}_{read}.<ext>` to auto-detect sample IDs. Sample names must not contain hyphens.

## Configuration Notes

- `working_dir` in the config YAML must be an absolute path ending with `/`
- Strandedness must be set consistently across four fields (`TEtrx_strandedness`, `Tel_strandedness`, `Picard_strandedness`, `SQuIRE_strandedness`) using each tool's own enum values
- All reference paths (STAR index, GTFs, annotation files) are validated at Snakefile parse time via assertions
- The `run_id` config key is auto-set to the SLURM job ID by `run_pipeline.sbatch` and used to namespace log directories per run
- STAR is configured with `--outFilterMultimapNmax 100` and `--winAnchorMultimapNmax 200` to retain multimapped reads for TE quantification

## Final Outputs

All in `output/results/`:
- `tetranscripts_counts.tsv` — gene + TE subfamily counts (DESeq2-ready)
- `telescope_counts.tsv` — gene + locus-level TE counts from Telescope + TEtranscripts genes (DESeq2-ready)
- `telocal_counts.tsv` — locus-level TE counts (DESeq2-ready)
- `telocal_counts_annotated.tsv` — TElocal counts with RepeatMasker annotations, coordinates, and dsRNA annotations
- `squire_locus_counts.tsv` — locus-level TE counts (SQuIRE)
- `squire_subfamily_counts.tsv` — subfamily-level TE counts (SQuIRE)
- `squire_gene_counts.tsv` — gene-level counts (SQuIRE)
- `alignment_summary.csv` — merged STAR + Picard QC metrics
