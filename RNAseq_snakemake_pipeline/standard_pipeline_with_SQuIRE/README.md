# RNA-seq Snakemake Pipeline — Standard Pipeline with SQuIRE

## Snakemake Workflow DAG
![Snakemake DAG](../docs/standard_rnaseq_dag.png)

This is a Snakemake pipeline for RNA-seq analysis of repetitive element expression. It processes paired-end RNA-seq data through a standard workflow and generates combined count tables from TEtranscripts (subfamily-level), Telescope (locus-level), TElocal (locus-level), and SQuIRE (locus/subfamily/gene-level). Seven count tables are produced alongside alignment QC metrics. The pipeline is designed to run on the GW Pegasus SLURM cluster.

---

## Pipeline Steps

1. Initial QC — FastQC
2. Adapter/read trimming & 2nd-pass QC — TrimGalore
3. Read alignment — STAR
4. QC report generation — MultiQC
5. Alignment QC — CollectRnaSeqMetrics (Picard)
6. Gene + TE subfamily read calling — TEtranscripts
7. Locus-specific TE read calling — Telescope
8. Locus-specific TE read calling — TElocal
9. Locus/subfamily/gene-level TE read calling — SQuIRE (Build STAR index, Clean, Map, Count)
10. Combine count files — combine_counts / combine_squire_counts

---

## Directory Structure

```
project_dir/
├── RNAseq.standard.with.SQuiRE.Snakefile
├── run_pipeline.sbatch          # Submit this to run the pipeline
├── raw_files/
│   ├── batch1/                  # FASTQs for batch 1 (see naming requirements below)
│   ├── batch2/                  # FASTQs for batch 2
│   └── ...                      # Add additional batch subdirectories as needed
├── config/
│   ├── RNAseq.standard.with.SQuiRE.Snakemake.config.yaml   # Pipeline configuration ← edit this
│   └── envs/
│       ├── snakemake.yaml       # Controller environment (create manually once)
│       ├── fastqc.yaml
│       ├── trimGalore.yaml
│       ├── star.yaml
│       ├── picard.yaml
│       ├── multiqc.yaml
│       ├── tetranscripts.yaml
│       ├── telescope.yaml
│       ├── telocal.yaml
│       └── combine_counts.yaml
├── slurm_profile/
│   └── config.yaml                                        # Snakemake SLURM profile ← edit this
└── scripts/
    ├── combine_counts.py
    └── combine_squire_counts.py
```

All output and log directories are created automatically at runtime.

---

## Output Structure

All files are written inside `working_dir` (set in the config):

```
working_dir/
├── output/
│   ├── FastQC/{batch}/          # Raw read FastQC reports, organised by batch
│   ├── trimgalore/{batch}/      # Trimmed reads + TrimGalore QC reports
│   ├── star/{batch}/{sample}/   # BAM files and STAR alignment logs
│   ├── CollectRnaSeqMetrics/{batch}/   # Picard RNA-seq metrics
│   ├── multiqc/                 # MultiQC report (all batches combined)
│   ├── TEtranscripts/{batch}/   # Per-sample TEtranscripts count tables
│   ├── telescope/{batch}/       # Per-sample Telescope count tables
│   ├── TElocal/{batch}/         # Per-sample TElocal count tables
│   ├── squire/
│   │   ├── fetch/                # SQuIRE-compatible STAR index + refGene GTF
│   │   ├── clean/                 # Cleaned RepeatMasker annotation (squire Clean)
│   │   ├── map/{batch}/{sample}/  # Per-sample SQuIRE-aligned BAMs (squire Map)
│   │   └── count/{batch}/{sample}/ # Per-sample SQuIRE count files (squire Count)
│   ├── lists/                   # Internal file lists for combine_counts
│   └── results/                 # ← Final outputs (see below)
└── logs/
    ├── FastQC/{run_id}/{batch}/  # Rule-level logs, organised by batch
    ├── trimgalore/{run_id}/{batch}/
    ├── star/{run_id}/{batch}/
    ├── CollectRnaSeqMetrics/{run_id}/{batch}/
    ├── multiqc/{run_id}/
    ├── TEtranscripts/{run_id}/{batch}/
    ├── telescope/{run_id}/{batch}/
    ├── TElocal/{run_id}/{batch}/
    ├── squire/{run_id}/{batch}/
    └── slurm/                   # SLURM stdout/stderr for each job
        ├── FastQC/
        ├── STAR/
        └── ...
```

### Final outputs (`output/results/`)

| File | Description |
|---|---|
| `tetranscripts_counts.tsv` | Gene + TE subfamily raw counts (TEtranscripts); DESeq2-ready |
| `telescope_counts.tsv` | Gene + locus-level TE raw counts (Telescope + TEtranscripts genes); DESeq2-ready |
| `telocal_counts.tsv` | Locus-level TE raw counts (TElocal); DESeq2-ready |
| `telocal_counts_annotated.tsv` | TElocal counts with RepeatMasker annotations and genomic coordinates |
| `squire_locus_counts.tsv` | Locus-level TE raw counts (SQuIRE); DESeq2-ready |
| `squire_subfamily_counts.tsv` | Subfamily-level TE raw counts (SQuIRE); DESeq2-ready |
| `squire_gene_counts.tsv` | Gene-level raw counts (SQuIRE); DESeq2-ready |
| `alignment_summary.csv` | STAR + Picard alignment QC metrics for all samples |

---

## Setup

### 1. Create the Snakemake controller environment

This only needs to be done once. The controller environment runs Snakemake itself — all pipeline tools run in their own separate environments (see below).

```bash
ml miniconda3
conda env create -f config/envs/snakemake.yaml
```

This creates an environment named `snakemake.RNAseq.standard.with.SQuiRE` — keeping it separate from snakemake environments used by other pipelines.

### 2. Create a conda prefix directory for rule environments

Snakemake automatically builds a conda environment for each rule on the first run. Storing them in a shared directory avoids rebuilding them every time you start a new project:

```bash
mkdir -p ~/snakemake_environments/RNAseq.standard.with.SQuiRE
```

On subsequent runs Snakemake will detect and reuse these cached environments.

### 3. SQuIRE container

Unlike the other tools, SQuIRE does not run in a Snakemake-managed conda environment — it runs inside the Apptainer container pointed to by `SQuIRE_container` in the pipeline config. Make sure `apptainer` (or `singularity`) is loaded/available on the compute nodes (`run_pipeline.sbatch` loads `apptainer/1.3.0` via `module load`) and that the SIF image path in the config is valid.

---

## Conda Environments

There are two categories of conda environments:

**Controller environment** (`snakemake.RNAseq.standard.with.SQuiRE`) — created manually once (snakemake 8.20.5 + snakemake-executor-plugin-slurm, Python 3.11). Pipeline-specific naming prevents version conflicts with other pipelines. Activated by `run_pipeline.sbatch` to launch Snakemake. Does not run any pipeline tools directly.

**Rule environments** — built automatically by Snakemake on first run and cached in `~/snakemake_environments/RNAseq.standard.with.SQuiRE/`. Each rule runs in an isolated environment:

| Rule(s) | Environment | Key tools |
|---|---|---|
| `FastQC` | `fastqc.yaml` | FastQC 0.12.1 |
| `TrimGalore` | `trimGalore.yaml` | Trim Galore 0.6.10 |
| `STAR` | `star.yaml` | STAR 2.7.0e, samtools 1.21 |
| `CollectRnaSeqMetrics` | `picard.yaml` | Picard 3.2.0 |
| `MultiQC` | `multiqc.yaml` | MultiQC 1.25 |
| `TEtranscripts` | `tetranscripts.yaml` | TEtranscripts 2.2.4 (bioconda, Python 3) |
| `Telescope` | `telescope.yaml` | Telescope 1.0.4 (bioconda) |
| `TElocal` | `telocal.yaml` | TElocal (pip from GitHub, Python 3.10) |
| `combine_counts` / `combine_squire_counts` | `combine_counts.yaml` | Python 3.11, pandas 2.2.2 |

**SQuIRE rules** (`squire_build_star_index`, `squire_clean`, `squire_map`, `squire_count`) do not use a conda environment — they run inside the Apptainer container specified by `SQuIRE_container` in the pipeline config.

---

## Configuration

### Pipeline config (`config/RNAseq.standard.with.SQuiRE.Snakemake.config.yaml`)

| Field | Description |
|---|---|
| `working_dir` | Absolute path to project directory (must end with `/`) |
| `raw_file_extension` | File extension without leading `.` (e.g. `fastq.gz`) |
| `TEtrx_strandedness` | `no`, `forward`, or `reverse` |
| `Tel_strandedness` | `None`, `FR`, or `RF` |
| `Picard_strandedness` | `NONE`, `FIRST_READ_TRANSCRIPTION_STRAND`, or `SECOND_READ_TRANSCRIPTION_STRAND` |
| `STAR_genomeDir` | Path to STAR genome index |
| `STAR_GTF` | Path to gene annotation GTF |
| `REF_FLAT` | Path to refFlat file for Picard |
| `rRNA_interval_list` | Path to rRNA interval list for Picard |
| `TEtrx_TE` | Path to TEtranscripts TE annotation GTF |
| `Telescope_GTF` | Path to Telescope annotation GTF |
| `TEloc_TE` | Path to TElocal `.locInd` annotation |
| `TEloc_annotation` | Path to TElocal locus `.locInd` file for annotated output |
| `TEloc_dsRNA_annotation` | Path to TElocal dsRNA annotation CSV |
| `SQuIRE_container` | Path to the Apptainer SIF image for SQuIRE |
| `SQuIRE_genome_fasta` | Genome FASTA used to build the SQuIRE-compatible STAR index |
| `SQuIRE_rmsk` | RepeatMasker `.fa.out` file for `squire Clean` (no header) |
| `SQuIRE_read_length` | Untrimmed read length; used for `--sjdbOverhang` and `-r` in `squire Map`/`squire Count` |
| `SQuIRE_strandedness` | `0` (unstranded), `1` (first-strand/dUTP/TruSeq — matches `TEtrx_strandedness: reverse`), or `2` (second-strand) |

### SLURM profile (`slurm_profile/config.yaml`)

The account (`chiappinellilab`) and partition (`cpu`) are already set. Add your email to the `slurm_extra` field under `default-resources`:
```yaml
default-resources:
  slurm_extra: "'--mail-type=ALL --mail-user=you@gwu.edu'"
```

Per-rule resources (memory, runtime, CPUs) are defined directly in the Snakefile via `resources:` blocks — no separate cluster config file is needed.

### Submission script (`run_pipeline.sbatch`)

Set `PROJECT_DIR` to the absolute path of your project directory. You can either edit the file directly or pass it at submission time:

```bash
export PROJECT_DIR=/path/to/your/project
sbatch run_pipeline.sbatch
```

---

## Running the Pipeline

```bash
# 1. Set your project directory and submit
export PROJECT_DIR=/path/to/your/project
sbatch run_pipeline.sbatch
```

The sbatch script submits a long-running controller job that manages the pipeline. Individual rules are dispatched as separate SLURM jobs by the profile. You can safely close your terminal — the pipeline runs entirely within SLURM.

Monitor progress:
```bash
# Check the controller job
squeue -u $USER

# Watch the controller log
tail -f $PROJECT_DIR/logs/snakemake/snakemake_controller_<jobid>.out
```

> **Note:** The first run will take extra time as Snakemake builds all rule conda environments. With `--conda-prefix ~/snakemake_environments/RNAseq.standard.with.SQuiRE`, these are reused on all subsequent runs.

---

## Raw Data Requirements

- Raw files must be **gzipped FASTQ** files named: `<sample>_R1.<ext>` and `<sample>_R2.<ext>`
  - `<sample>` — any name; **no hyphens** (underscores and dots are fine)
  - `<ext>` — set via `raw_file_extension` in the config (e.g., `fastq.gz`, `fq.gz`)
- Raw files must be placed in **batch subdirectories** under `raw_files/` inside the working directory:
  ```
  raw_files/
  ├── batch1/
  │   ├── sample1_R1.fastq.gz
  │   ├── sample1_R2.fastq.gz
  │   └── ...
  ├── batch2/
  │   ├── sample2_R1.fastq.gz
  │   └── ...
  └── ...
  ```
- Batch subdirectory names can be anything (e.g. `batch1`, `batch2`, `run_2025_01`); the name is carried through all output paths and used as a prefix in the final count table column headers (e.g. `batch1_sampleA`)
- All batches present under `raw_files/` are processed together in a single pipeline run; samples from different batches appear as separate columns in the combined count tables
