# RNA-seq snakemake pipeline

This folder contains subfolders for different versions of RNA-seq snakemake pipelines. Each subfolder should a README.md file with instructions for use.

We currently have three versions of the pipeline:

- **standard_pipeline** — RNA-seq analysis of repetitive element expression using TEtranscripts (subfamily-level) and Telescope/TElocal (locus-level). Produces count tables containing gene + subfamily raw counts and gene + locus-specific raw counts, respectively, for all samples.
- **standard_pipeline_with_SQuIRE** — the standard (paired-end) pipeline plus SQuIRE for locus/subfamily/gene-level TE quantification. Uses Snakemake 8 with the SLURM executor plugin (per-rule resources defined directly in the Snakefile, no separate cluster config file) and runs SQuIRE inside an Apptainer container.
- **singleEnd_pipeline** — the same TEtranscripts/Telescope/TElocal/SQuIRE workflow as standard_pipeline_with_SQuIRE, adapted for single-end (R1-only) data.
