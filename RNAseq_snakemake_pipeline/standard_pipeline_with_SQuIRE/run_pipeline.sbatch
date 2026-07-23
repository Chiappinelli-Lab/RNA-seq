#!/usr/bin/env bash
# ============================================================
# run_pipeline.sbatch
# Chiappinelli Lab — RNA-seq Standard Pipeline Controller Job
# ============================================================
# Submits the Snakemake controller as a long-running SLURM job.
# Individual pipeline rules are dispatched as separate SLURM
# jobs via the snakemake-executor-plugin-slurm in slurm_profile/.
#
# USAGE:
#   1. Fill in PROJECT_DIR below (or export it before submitting)
#   2. Fill in your email in slurm_profile/config.yaml under slurm_extra
#   3. Fill in config/RNAseq.standard.with.SQuiRE.Snakemake.config.yaml
#   4. Submit: sbatch run_pipeline.sbatch
# ============================================================

#SBATCH --job-name=rnaseq_snakemake
#SBATCH --account=chiappinellilab
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/snakemake/snakemake_controller_%j.out
#SBATCH --error=logs/snakemake/snakemake_controller_%j.err

set -euo pipefail

# ── Project directory ────────────────────────────────────────────────────────
# Set PROJECT_DIR to the absolute path of your pipeline directory.
# You can either edit this line directly or export the variable before
# submitting: export PROJECT_DIR=/path/to/your/project && sbatch run_pipeline.sbatch
PROJECT_DIR=""

if [[ -z "$PROJECT_DIR" ]]; then
    echo "ERROR: PROJECT_DIR is not set."
    echo "Either edit run_pipeline.sbatch directly or run:"
    echo "  export PROJECT_DIR=/path/to/project && sbatch run_pipeline.sbatch"
    exit 1
fi

cd "$PROJECT_DIR"
mkdir -p logs/snakemake           # must exist before SLURM writes the controller log
mkdir -p ~/snakemake_environments/RNAseq.standard.with.SQuiRE

# ── Activate conda ───────────────────────────────────────────────────────────
# Searches for a miniforge3 or miniconda3 installation in common locations.
# Add additional paths to CONDA_SEARCH_PATHS if yours is elsewhere.
CONDA_SEARCH_PATHS=(
    "$HOME/miniforge3"
    "$HOME/miniconda3"
    "$HOME/anaconda3"
    "/gpfs/automountdir/gpfs/homes/SMHS/home/${USER}/miniforge3"
    "/gpfs/automountdir/gpfs/homes/SMHS/home/${USER}/miniconda3"
)

CONDA_BASE=""
for p in "${CONDA_SEARCH_PATHS[@]}"; do
    if [[ -f "${p}/etc/profile.d/conda.sh" ]]; then
        CONDA_BASE="$p"
        break
    fi
done

if [[ -z "$CONDA_BASE" ]]; then
    echo "ERROR: Could not find a conda installation in any of the following locations:"
    for p in "${CONDA_SEARCH_PATHS[@]}"; do echo "  $p"; done
    echo "Add your conda path to CONDA_SEARCH_PATHS in run_pipeline.sbatch."
    exit 1
fi

echo "Using conda at: $CONDA_BASE"
source "${CONDA_BASE}/etc/profile.d/conda.sh"

# ── Build snakemake environment if it doesn't exist ──────────────────────────
SNAKE_ENV="snakemake.RNAseq.standard.with.SQuiRE"
SNAKE_ENV_YAML="${PROJECT_DIR}/config/envs/snakemake.yaml"

if conda env list | grep -q "^${SNAKE_ENV}"; then
    echo "Conda environment '${SNAKE_ENV}' found, skipping build."
else
    echo "Conda environment '${SNAKE_ENV}' not found — building from ${SNAKE_ENV_YAML}..."
    if [[ ! -f "$SNAKE_ENV_YAML" ]]; then
        echo "ERROR: snakemake.yaml not found at ${SNAKE_ENV_YAML}"
        exit 1
    fi
    conda env create -f "$SNAKE_ENV_YAML"
    echo "Conda environment '${SNAKE_ENV}' built successfully."
fi

conda activate snakemake.RNAseq.standard.with.SQuiRE

# ── Load Apptainer (required for SQuIRE container rules) ─────────────────────
module load apptainer/1.3.0

# ── Run Snakemake ─────────────────────────────────────────────────────────────
# All SLURM, conda, and job settings are defined in slurm_profile/config.yaml
# and in resources: blocks within each rule in the Snakefile.
snakemake \
    --snakefile RNAseq.standard.with.SQuiRE.Snakefile \
    --profile slurm_profile \
    --use-conda \
    --conda-prefix ~/snakemake_environments/RNAseq.standard.with.SQuiRE \
    --config run_id=${SLURM_JOB_ID}
