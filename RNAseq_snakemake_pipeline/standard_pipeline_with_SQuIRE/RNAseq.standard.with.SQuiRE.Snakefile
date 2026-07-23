"""
This is a snakemake pipeline for RNA-seq analysis of repetitive element expression. This is the standard pipeline, with SQuIRE added for locus/subfamily/gene-level TE quantification.

The pipeline steps are as follows:

1. Initial QC - FastQC
2. Adapter/read trimming and 2nd pass QC on trimmed data - TrimGalore
3. Read alignment - STAR
4. QC report generation - MultiQC
5. Alignment QC - CollectRnaSeqMetrics from Picard
6. Gene and TE subfamily read calling - TEtranscripts
7. Locus-specific TE read calling - Telescope
8. Locus-specific TE read calling - TElocal
9. Locus/subfamily/gene-level TE read calling - SQuIRE (Build STAR index, Clean, Map, Count)
10. Combine count files from TEtranscripts, Telescope, TElocal, and SQuIRE - combine_counts / combine_squire_counts

REQUIREMENTS:
Raw data:
- This pipeline assumes paired end reads
- Raw files must be in the format <sample name>_<read>.<fastq file extension>
    <sample name> - can be anything you want
    <read> - R1 for read 1 and R2 for read 2
    <fastq file extension> - set in the config file. Must be gzipped fastq files (e.g., fastq.gz)

Folder structure:
- Raw data should be located in batch subdirectories: raw_files/batch1/, raw_files/batch2/, etc.
- This file and run_pipeline.sbatch must be in the working directory
- config/RNAseq.standard.with.SQuiRE.Snakemake.config.yaml must be in the config/ folder
- slurm_profile/ must be in the working directory (contains cluster config and SLURM profile)
- Output files go to {working_dir}/output/{rule}/
- Log files go to {working_dir}/logs/{rule}/
- SLURM job logs go to {working_dir}/logs/slurm/{rule}/
- Environment yaml files must be in the config/envs/ folder. The environment yaml files are:
    - fastqc.yaml
    - trimGalore.yaml
    - picard.yaml
    - tetranscripts.yaml
    - telescope.yaml
    - telocal.yaml
    - combine_counts.yaml
    - star.yaml
    - multiqc.yaml
- All subfolders will be created automatically

TO RUN THE PIPELINE:
1. start a new tmux session with the command tmux new-session -s <session name>
2. Run the following command:
sbatch run_pipeline.sbatch

NOTE: Snakemake 8 with the SLURM executor plugin is used. Per-rule resources
are defined in the Snakefile itself (resources: blocks). The cluster config
yaml is no longer needed.
3. Snakemake will create count tables and an alignment summary file located in the results/ folder:
    - telescope_counts.tsv # this file is ready for input into DESeq2
    - tetranscripts_counts.tsv # this file is ready for input into DESeq2
    - telocal_counts.tsv # this file is ready for input into DESeq2
    - telocal_counts_annotated.tsv # this file contains the RepeatMasker annotations and chromosome positions
    - squire_locus_counts.tsv # locus-level SQuIRE TE counts
    - squire_subfamily_counts.tsv # subfamily-level SQuIRE TE counts
    - squire_gene_counts.tsv # gene-level SQuIRE counts
    - alignment_summary.csv # this file contains a selection of alignment summary statistics from STAR and Picard's CollectRnaSeqMetrics
"""

import os
from os import path

# Load config files
configfile: "config/RNAseq.standard.with.SQuiRE.Snakemake.config.yaml"

# Specify the local rules
localrules: alignment_summary, create_count_file_list, combine_counts, squire_combine, all

#### Validate the config file ###############################################
# Check that the config file exists
assert 'working_dir' in config, "Missing field in configfile -- 'working_dir'"
assert 'raw_file_extension' in config, "Missing field in configfile -- 'raw_file_extension'"
assert 'TEtrx_strandedness' in config, "Missing field in configfile -- 'TEtrx_strandedness'"
assert 'Tel_strandedness' in config, "Missing field in configfile -- 'Tel_strandedness'"
assert 'Picard_strandedness' in config, "Missing field in configfile -- 'Picard_strandedness'"
assert 'STAR_genomeDir' in config, "Missing field in configfile -- 'STAR_genomeDir'"
assert 'STAR_GTF' in config, "Missing field in configfile -- 'STAR_GTF'"
assert 'REF_FLAT' in config, "Missing field in configfile -- 'REF_FLAT'"
assert 'rRNA_interval_list' in config, "Missing field in configfile -- 'rRNA_interval_list'"
assert 'TEtrx_TE' in config, "Missing field in configfile -- 'TEtrx_TE'"
assert 'Telescope_GTF' in config, "Missing field in configfile -- 'Telescope_GTF'"
assert 'TEloc_TE' in config, "Missing field in configfile -- 'TEloc_TE'"
assert 'TEloc_annotation' in config, "Missing field in configfile -- 'TEloc_annotation'"
assert 'TEloc_dsRNA_annotation' in config, "Missing field in configfile -- 'TEloc_dsRNA_annotation'"
assert 'SQuIRE_container' in config, "Missing field in configfile -- 'SQuIRE_container'"
assert 'SQuIRE_genome_fasta' in config, "Missing field in configfile -- 'SQuIRE_genome_fasta'"
assert 'SQuIRE_rmsk' in config, "Missing field in configfile -- 'SQuIRE_rmsk'"
assert 'SQuIRE_read_length' in config, "Missing field in configfile -- 'SQuIRE_read_length'"
assert 'SQuIRE_strandedness' in config, "Missing field in configfile -- 'SQuIRE_strandedness'"

# Check that each field is filled in and properly formatted
# Working dir
assert len(config['working_dir']) > 0, "config file: Please provide a working directory (working_dir)."
assert path.exists(config['working_dir']), "config file: working_dir " + config['working_dir'] + " does not exist."
assert config['working_dir'].endswith('/'), "config file: working_dir must end in '/'!"
# Raw file extension
assert len(config['raw_file_extension']) > 0, "config file: Please provide a raw file extension (raw_file_extension)."
assert config['raw_file_extension'].startswith('.') == False, "config file: raw_file_extension should not start with '.'"
if config['raw_file_extension'].endswith('gz') == False: #just warn if it doesnt end in .gz -- files might still be gzipped
    print("WARNING: config file: raw_file_extension does not end in 'gz'. Raw files must be gzipped!")
# Read length
# TEtranscripts strandedness
assert config['TEtrx_strandedness'] in ['no', 'forward', 'reverse'], "config file: TEtranscripts strandedness must be 'no', 'forward', or 'reverse'."
# Telescope strandedness
assert config['Tel_strandedness'] in ['None', 'FR', 'RF'], "config file: Telescope strandedness must be 'None', 'FR', or 'RF'."
# Picard strandedness
assert config['Picard_strandedness'] in ['NONE', 'FIRST_READ_TRANSCRIPTION_STRAND', 'SECOND_READ_TRANSCRIPTION_STRAND'], "config file: Picard strandedness must be 'NONE', 'FIRST_READ_TRANSCRIPTION_STRAND', or 'SECOND_READ_TRANSCRIPTION_STRAND'."
# STAR genomeDir
assert len(config['STAR_genomeDir']) > 0, "config file: Please provide a STAR genomeDir (STAR_genomeDir)."
assert path.exists(config['STAR_genomeDir']), "config file: STAR_genomeDir " + config['STAR_genomeDir'] + " does not exist."
# STAR GTF
assert len(config['STAR_GTF']) > 0, "config file: Please provide a STAR GTF file (STAR_GTF)."
assert path.exists(config['STAR_GTF']), "config file: STAR_GTF " + config['STAR_GTF'] + " does not exist."
# REF_FLAT
assert len(config['REF_FLAT']) > 0, "config file: Please provide a REF_FLAT file (REF_FLAT)."
assert path.exists(config['REF_FLAT']), "config file: REF_FLAT " + config['REF_FLAT'] + " does not exist."
# rRNA_intervals
assert len(config['rRNA_interval_list']) > 0, "config file: Please provide a rRNA interval list file (rRNA_interval_list)."
assert path.exists(config['rRNA_interval_list']), "config file: rRNA_interval_list " + config['rRNA_interval_list'] + " does not exist."
# TEtranscripts TE
assert len(config['TEtrx_TE']) > 0, "config file: Please provide a TEtranscripts TE file (TEtrx_TE)."
assert path.exists(config['TEtrx_TE']), "config file: TEtrx_TE " + config['TEtrx_TE'] + " does not exist."
# Telescope GTF
assert len(config['Telescope_GTF']) > 0, "config file: Please provide a Telescope GTF file (Telescope_GTF)."
assert path.exists(config['Telescope_GTF']), "config file: Telescope_GTF " + config['Telescope_GTF'] + " does not exist."
# TElocal TE
assert len(config['TEloc_TE']) > 0, "config file: Please provide a TElocal TE file (TEloc_TE)."
assert path.exists(config['TEloc_TE']), "config file: TEloc_TE " + config['TEloc_TE'] + " does not exist."
# TElocal annotation files
assert len(config['TEloc_annotation']) > 0, "config file: Please provide a TElocal annotation file (TEloc_annotation)."
assert path.exists(config['TEloc_annotation']), "config file: TEloc_annotation " + config['TEloc_annotation'] + " does not exist."
assert len(config['TEloc_dsRNA_annotation']) > 0, "config file: Please provide a TElocal dsRNA annotation file (TEloc_dsRNA_annotation)."
assert path.exists(config['TEloc_dsRNA_annotation']), "config file: TEloc_dsRNA_annotation " + config['TEloc_dsRNA_annotation'] + " does not exist."
# SQuIRE
assert len(config['SQuIRE_container']) > 0, "config file: Please provide SQuIRE_container."
assert path.exists(config['SQuIRE_container']), "config file: SQuIRE_container " + config['SQuIRE_container'] + " does not exist."
assert len(config['SQuIRE_genome_fasta']) > 0, "config file: Please provide SQuIRE_genome_fasta."
assert path.exists(config['SQuIRE_genome_fasta']), "config file: SQuIRE_genome_fasta " + config['SQuIRE_genome_fasta'] + " does not exist."
assert len(config['SQuIRE_rmsk']) > 0, "config file: Please provide SQuIRE_rmsk."
assert path.exists(config['SQuIRE_rmsk']), "config file: SQuIRE_rmsk " + config['SQuIRE_rmsk'] + " does not exist."
assert isinstance(config['SQuIRE_read_length'], int) and config['SQuIRE_read_length'] > 0, "config file: SQuIRE_read_length must be a positive integer."
assert config['SQuIRE_strandedness'] in [0, 1, 2], "config file: SQuIRE_strandedness must be 0, 1, or 2."

# Store some of the config values as variables
working_dir = config['working_dir']
raw_file_ext = config['raw_file_extension']
run_id = config.get('run_id', 'manual')  # set by run_pipeline.sbatch via --config run_id=$SLURM_JOB_ID


############################################################################################################

print("Successfully validated the configuration files! Starting the pipeline...")

#### Get batch/sample IDs ####################################################
# Discover batches and samples from raw_files/{batch}/{sample}_R1.<ext>
batches, sample_ids = glob_wildcards(working_dir + "raw_files/{batch}/{sample}_R1." + raw_file_ext)
batch_sample_pairs = sorted(set(zip(batches, sample_ids)))
print("Batch/Sample pairs: " + str(batch_sample_pairs))

# Validate
assert len(batch_sample_pairs) > 0, "No sample IDs found in any batch subdirectory of raw_files/."

#### Rules ###################################################################
rule all:
    input:
        [expand(working_dir + "output/FastQC/{batch}/{sample}_{read}_fastqc.html",
                batch=b, sample=s, read=["R1", "R2"]) for b, s in batch_sample_pairs],
        [expand(working_dir + "output/FastQC/{batch}/{sample}_{read}_fastqc.zip",
                batch=b, sample=s, read=["R1", "R2"]) for b, s in batch_sample_pairs],
        [working_dir + f"output/trimgalore/{b}/{s}_R1_val_1.fq.gz" for b, s in batch_sample_pairs],
        [working_dir + f"output/trimgalore/{b}/{s}_R2_val_2.fq.gz" for b, s in batch_sample_pairs],
        [working_dir + f"output/trimgalore/{b}/{s}_R1_val_1_fastqc.zip" for b, s in batch_sample_pairs],
        [working_dir + f"output/trimgalore/{b}/{s}_R2_val_2_fastqc.zip" for b, s in batch_sample_pairs],
        [working_dir + f"output/trimgalore/{b}/{s}_R1_val_1_fastqc.html" for b, s in batch_sample_pairs],
        [working_dir + f"output/trimgalore/{b}/{s}_R2_val_2_fastqc.html" for b, s in batch_sample_pairs],
        [expand(working_dir + "output/trimgalore/{batch}/{sample}_{read}.fastq.gz_trimming_report.txt",
                batch=b, sample=s, read=["R1", "R2"]) for b, s in batch_sample_pairs],
        [working_dir + f"output/star/{b}/{s}/{s}_Aligned.out.bam" for b, s in batch_sample_pairs],
        [working_dir + f"output/star/{b}/{s}/sorted_{s}_Aligned.out.bam" for b, s in batch_sample_pairs],
        [working_dir + f"output/star/{b}/{s}/{s}_Log.final.out" for b, s in batch_sample_pairs],
        [working_dir + f"output/star/{b}/{s}/{s}_Log.out" for b, s in batch_sample_pairs],
        [working_dir + f"output/star/{b}/{s}/{s}_Log.progress.out" for b, s in batch_sample_pairs],
        [working_dir + f"output/star/{b}/{s}/{s}_SJ.out.tab" for b, s in batch_sample_pairs],
        [working_dir + f"output/CollectRnaSeqMetrics/{b}/{s}_rnaseq_metrics.txt" for b, s in batch_sample_pairs],
        [working_dir + f"output/TEtranscripts/{b}/{s}-tetranscripts.cntTable" for b, s in batch_sample_pairs],
        [working_dir + f"output/telescope/{b}/{s}-TE_counts.tsv" for b, s in batch_sample_pairs],
        [working_dir + f"output/TElocal/{b}/{s}-telocal.cntTable" for b, s in batch_sample_pairs],
        working_dir + "output/multiqc/multiqc_report.html",
        working_dir + "output/lists/combined_count_files.txt",
        working_dir + "output/results/alignment_summary.csv",
        working_dir + "output/results/counts/telescope_counts.tsv",
        working_dir + "output/results/counts/tetranscripts_counts.tsv",
        working_dir + "output/results/counts/telocal_counts.tsv",
        working_dir + "output/results/counts/telocal_counts_annotated.tsv",
        working_dir + "output/squire/fetch/hg38_STAR/Genome",
        working_dir + "output/squire/clean/hg38_all.bed",
        [working_dir + f"output/squire/count/{b}/{s}/{s}_TEcounts.txt" for b, s in batch_sample_pairs],
        [working_dir + f"output/squire/count/{b}/{s}/{s}_subFcounts.txt" for b, s in batch_sample_pairs],
        [working_dir + f"output/squire/count/{b}/{s}/{s}_refGenecounts.txt" for b, s in batch_sample_pairs],
        working_dir + "output/results/counts/squire_locus_counts.tsv",
        working_dir + "output/results/counts/squire_subfamily_counts.tsv",
        working_dir + "output/results/counts/squire_gene_counts.tsv"

    shell:
        "echo '--- Snakemake Pipeline Completed Successfully! ---'"

rule FastQC:
    message: "Running FastQC for {wildcards.batch}/{wildcards.sample}_{wildcards.read}"

    input:
        working_dir + 'raw_files/{batch}/{sample}_{read}.' + raw_file_ext

    output:
        working_dir + 'output/FastQC/{batch}/{sample}_{read}_fastqc.html',
        working_dir + 'output/FastQC/{batch}/{sample}_{read}_fastqc.zip'

    log: working_dir + f'logs/FastQC/{run_id}/{{batch}}/FastQC.{{sample}}_{{read}}.log'

    params:
        output_dir = working_dir + 'output/FastQC/{batch}'
    
    resources:
        mem_mb = 4096,
        runtime = 30

    conda:
        config['envs']['fastqc']
    
    shell:
        """
        # Create the output directory
        mkdir -p {params.output_dir}
        
        # Run FastQC
        fastqc \
            --outdir {params.output_dir} \
            {input} \
            &> {log}
        """

rule TrimGalore:
    message: "Running TrimGalore for {wildcards.batch}/{wildcards.sample}"

    input:
        r1 = working_dir + 'raw_files/{batch}/{sample}_R1.' + raw_file_ext,
        r2 = working_dir + 'raw_files/{batch}/{sample}_R2.' + raw_file_ext

    output:
        working_dir + 'output/trimgalore/{batch}/{sample}_R1_val_1.fq.gz',
        working_dir + 'output/trimgalore/{batch}/{sample}_R2_val_2.fq.gz',
        working_dir + 'output/trimgalore/{batch}/{sample}_R1_val_1_fastqc.zip',
        working_dir + 'output/trimgalore/{batch}/{sample}_R2_val_2_fastqc.zip',
        working_dir + 'output/trimgalore/{batch}/{sample}_R1_val_1_fastqc.html',
        working_dir + 'output/trimgalore/{batch}/{sample}_R2_val_2_fastqc.html',
        working_dir + 'output/trimgalore/{batch}/{sample}_R1.fastq.gz_trimming_report.txt',
        working_dir + 'output/trimgalore/{batch}/{sample}_R2.fastq.gz_trimming_report.txt'

    log:
        working_dir + f'logs/trimgalore/{run_id}/{{batch}}/{{sample}}.log'

    params:
        output_dir = working_dir + 'output/trimgalore/{batch}',
    
    resources:
        mem_mb = 8192,
        runtime = 600

    conda:
        config['envs']['trimgalore']
    
    shell:
        """
        # Create the output directory
        mkdir -p {params.output_dir}

        # Run TrimGalore
        trim_galore \
            --paired \
            --gzip \
            --fastqc \
            --output_dir {params.output_dir} \
            {input.r1} {input.r2} \
            &> {log}
        """

rule STAR:
    message: "Running STAR for {wildcards.batch}/{wildcards.sample}"

    input:
        read1 = working_dir + 'output/trimgalore/{batch}/{sample}_R1_val_1.fq.gz',
        read2 = working_dir + 'output/trimgalore/{batch}/{sample}_R2_val_2.fq.gz'

    output:
        bam = working_dir + 'output/star/{batch}/{sample}/{sample}_Aligned.out.bam',
        sorted_bam = working_dir + 'output/star/{batch}/{sample}/sorted_{sample}_Aligned.out.bam',
        final_log = working_dir + 'output/star/{batch}/{sample}/{sample}_Log.final.out',
        log_out = working_dir + 'output/star/{batch}/{sample}/{sample}_Log.out',
        progress = working_dir + 'output/star/{batch}/{sample}/{sample}_Log.progress.out',
        sj = working_dir + 'output/star/{batch}/{sample}/{sample}_SJ.out.tab',

    log:
        working_dir + f'logs/star/{run_id}/{{batch}}/{{sample}}.log'

    params:
        outdir = working_dir + 'output/star/{batch}/{sample}/',
        prefix = working_dir + 'output/star/{batch}/{sample}/{sample}_',
        genome_dir = config['STAR_genomeDir'],
        gtf = config['STAR_GTF'],
        multimap_nmax = 100,
        winanchor_multimap = 200
        
    resources:
        mem_mb = 65536,
        runtime = 240,
        cpus_per_task = 16

    conda:
        config['envs']['star']

    shell:
        """
        # Create the output directory
        mkdir -p {params.outdir}
        
        # Run STAR
        STAR \
            --runThreadN {resources.cpus_per_task} \
            --genomeDir {params.genome_dir} \
            --sjdbGTFfile {params.gtf} \
            --readFilesIn {input.read1} {input.read2} \
            --readFilesCommand zcat \
            --outSAMtype BAM Unsorted \
            --outSAMstrandField intronMotif \
            --winAnchorMultimapNmax {params.winanchor_multimap} \
            --outFilterMultimapNmax {params.multimap_nmax} \
            --outFileNamePrefix {params.prefix} \
            &> {log}
        
        # Sort the BAM file using samtools. This is necessary for Picard's CollectRnaSeqMetrics.
        samtools sort -o {output.sorted_bam} {output.bam}
        """

rule CollectRnaSeqMetrics:
    message: "Running CollectRnaSeqMetrics for {wildcards.batch}/{wildcards.sample}"

    input:
        bam = working_dir + 'output/star/{batch}/{sample}/sorted_{sample}_Aligned.out.bam',

    output:
        working_dir + 'output/CollectRnaSeqMetrics/{batch}/{sample}_rnaseq_metrics.txt',

    log:
        working_dir + f'logs/CollectRnaSeqMetrics/{run_id}/{{batch}}/{{sample}}_rnaseq_metrics.log'

    params:
        outdir = working_dir + 'output/CollectRnaSeqMetrics/{batch}',
        ref_flat = config['REF_FLAT'],
        rRNA_intervals = config['rRNA_interval_list'],
        strandedness = config['Picard_strandedness']
    
    resources:
        mem_mb = 16384,
        runtime = 240

    conda:
        config['envs']['picard']
    
    shell:
        """
        # Create the output directory
        mkdir -p {params.outdir}

        # Run CollectRnaseqMetrics
        picard CollectRnaSeqMetrics \
            --INPUT {input.bam} \
            --OUTPUT {output} \
            --REF_FLAT {params.ref_flat} \
            --RIBOSOMAL_INTERVALS {params.rRNA_intervals} \
            --STRAND_SPECIFICITY {params.strandedness} \
            &> {log}
        """

rule MultiQC:
    message: "Running MultiQC"

    input:
        # Gather the FastQC reports from raw reads
        fastqc_html = [expand(working_dir + "output/FastQC/{batch}/{sample}_{read}_fastqc.html",
                              batch=b, sample=s, read=["R1", "R2"]) for b, s in batch_sample_pairs],
        fastqc_zip = [expand(working_dir + "output/FastQC/{batch}/{sample}_{read}_fastqc.zip",
                             batch=b, sample=s, read=["R1", "R2"]) for b, s in batch_sample_pairs],
        trimmed_read1_html = [working_dir + f"output/trimgalore/{b}/{s}_R1_val_1_fastqc.html" for b, s in batch_sample_pairs],
        trimmed_read1_zip = [working_dir + f"output/trimgalore/{b}/{s}_R1_val_1_fastqc.zip" for b, s in batch_sample_pairs],
        trimmed_read2_html = [working_dir + f"output/trimgalore/{b}/{s}_R2_val_2_fastqc.html" for b, s in batch_sample_pairs],
        trimmed_read2_zip = [working_dir + f"output/trimgalore/{b}/{s}_R2_val_2_fastqc.zip" for b, s in batch_sample_pairs],
        star = [working_dir + f"output/star/{b}/{s}/{s}_Log.final.out" for b, s in batch_sample_pairs],
        picard = [working_dir + f"output/CollectRnaSeqMetrics/{b}/{s}_rnaseq_metrics.txt" for b, s in batch_sample_pairs]
    
    output:
        working_dir + "output/multiqc/multiqc_report.html",
        working_dir + "output/multiqc/multiqc_data/multiqc_star.txt",
        working_dir + "output/multiqc/multiqc_data/multiqc_picard_RnaSeqMetrics.txt"
    
    params:
        outdir = working_dir + "output/multiqc"
    
    log:
        working_dir + f"logs/multiqc/{run_id}/multiqc.log"
    
    resources:
        mem_mb = 8192,
        runtime = 60,
        slurm_jobname = "'MultiQC'"

    conda:
        config['envs']['multiqc']

    shell:
        """
        # Create output directory
        mkdir -p {params.outdir}
        
        multiqc \
            --force \
            --outdir {params.outdir} \
            {input} \
            &> {log}
        """

rule alignment_summary:
    message: "Creating alignment summary"

    input:
        star_multiqc = working_dir + "output/multiqc/multiqc_data/multiqc_star.txt",
        picard_multiqc = working_dir + "output/multiqc/multiqc_data/multiqc_picard_RnaSeqMetrics.txt"

    output:
        summary = working_dir + "output/results/alignment_summary.csv"

    run:
        import pandas as pd
        
        # Read STAR alignment stats
        star_df = pd.read_csv(input.star_multiqc, sep="\t")
        star_cols = [
            "Sample",
            "avg_input_read_length",
            "avg_mapped_read_length",
            "total_reads",
            "uniquely_mapped",
            "uniquely_mapped_percent",
            "multimapped",
            "multimapped_percent",
            "multimapped_toomany",
            "multimapped_toomany_percent",
            "unmapped_mismatches_percent",
            "unmapped_tooshort_percent",
            "unmapped_other_percent",
            "mismatch_rate",
            "num_splices",
            "num_annotated_splices"
        ]
        star_df = star_df[star_cols]

        # Our data is paired-end, so we need to multiply the read counts by 2. This is because STAR counts a paired-end read as one read.
        star_df["total_reads"] = star_df["total_reads"] * 2
        star_df["uniquely_mapped"] = star_df["uniquely_mapped"] * 2
        star_df["multimapped"] = star_df["multimapped"] * 2
        star_df["multimapped_toomany"] = star_df["multimapped_toomany"] * 2

        # Read Picard RNA metrics
        picard_df = pd.read_csv(input.picard_multiqc, sep="\t")
        picard_cols = [
            "Sample",
            "PF_BASES",
            "PF_ALIGNED_BASES",
            "PF_NOT_ALIGNED_BASES",
            "PCT_RIBOSOMAL_BASES",
            "PCT_CODING_BASES",
            "PCT_UTR_BASES",
            "PCT_INTRONIC_BASES",
            "PCT_INTERGENIC_BASES",
            "PCT_MRNA_BASES",
            "PCT_USABLE_BASES",
            "PCT_CORRECT_STRAND_READS",
            "MEDIAN_CV_COVERAGE",
            "MEDIAN_5PRIME_BIAS",
            "MEDIAN_3PRIME_BIAS",
            "MEDIAN_5PRIME_TO_3PRIME_BIAS"
        ]
        picard_df = picard_df[picard_cols]

        # Remove "sorted_" prefix from sample names
        picard_df["Sample"] = picard_df["Sample"].str.replace("^sorted_", "", regex=True)

        # Merge both tables
        summary_df = star_df.merge(picard_df, on="Sample", how="outer")

        # Save the output
        summary_df.to_csv(output.summary, index=False)

rule TEtranscripts:
    message: "Running TEtranscripts for {wildcards.batch}/{wildcards.sample}"

    input:
        working_dir + 'output/star/{batch}/{sample}/{sample}_Aligned.out.bam',

    output:
        working_dir + 'output/TEtranscripts/{batch}/{sample}-tetranscripts.cntTable',

    log: working_dir + f'logs/TEtranscripts/{run_id}/{{batch}}/TEtranscripts.{{sample}}.log'

    params:
        output_dir = working_dir + 'output/TEtranscripts/{batch}',
        strandedness = config['TEtrx_strandedness'],
        gtf = config['STAR_GTF'],
        te = config['TEtrx_TE']
    
    resources:
        mem_mb = 32768,
        runtime = 600

    conda:
        config['envs']['tetranscripts']

    shell:
        """
        # Create the output directory
        mkdir -p {params.output_dir}

        # Run TEtranscripts
        TEcount --format BAM --mode multi --stranded {params.strandedness} \
        -b {input} \
        --GTF {params.gtf} \
        --TE {params.te} \
        --project {params.output_dir}/{wildcards.sample}-tetranscripts \
        &> {log}
        """

rule Telescope:
    message: "Running Telescope for {wildcards.batch}/{wildcards.sample}"

    input:
        working_dir + 'output/star/{batch}/{sample}/{sample}_Aligned.out.bam',

    output:
        working_dir + 'output/telescope/{batch}/{sample}-TE_counts.tsv',
        working_dir + 'output/telescope/{batch}/{sample}-checkpoint.npz',
        working_dir + 'output/telescope/{batch}/{sample}-run_stats.tsv'

    log: working_dir + f'logs/telescope/{run_id}/{{batch}}/telescope.{{sample}}.log'

    params:
        output_dir = working_dir + 'output/telescope/{batch}',
        strandedness = config['Tel_strandedness'],
        gtf = config['Telescope_GTF']
    
    resources:
        mem_mb = 32768,
        runtime = 420

    conda:
        config['envs']['telescope']
    
    shell:
        """
        # Create the output directory
        mkdir -p {params.output_dir}

        # Run Telescope
        telescope assign {input} {params.gtf} \
        --stranded_mode {params.strandedness} \
        --outdir {params.output_dir} \
        --exp_tag {params.output_dir}/{wildcards.sample} \
        &> {log}
        """

rule TElocal:
    message: "Running TElocal for {wildcards.batch}/{wildcards.sample}"

    input:
        working_dir + 'output/star/{batch}/{sample}/{sample}_Aligned.out.bam',

    output:
        working_dir + 'output/TElocal/{batch}/{sample}-telocal.cntTable',

    log: working_dir + f'logs/TElocal/{run_id}/{{batch}}/TElocal.{{sample}}.log'

    params:
        output_dir = working_dir + 'output/TElocal/{batch}',
        strandedness = config['TEtrx_strandedness'],
        gtf = config['STAR_GTF'],
        te = config['TEloc_TE']
    
    resources:
        mem_mb = 32768,
        runtime = 420

    conda:
        config['envs']['telocal']

    shell:
        """
        # Create the output directory
        mkdir -p {params.output_dir}

        # Run TElocal
        TElocal --mode multi --stranded {params.strandedness} \
        -b {input} \
        --GTF {params.gtf} \
        --TE {params.te} \
        --project {params.output_dir}/{wildcards.sample}-telocal \
        &> {log}
        """

rule create_count_file_list:
    message: "Creating a list of count files for combining"

    input:
        telescope_files = [working_dir + f"output/telescope/{b}/{s}-TE_counts.tsv" for b, s in batch_sample_pairs],
        tetranscripts_files = [working_dir + f"output/TEtranscripts/{b}/{s}-tetranscripts.cntTable" for b, s in batch_sample_pairs],
        telocal_files = [working_dir + f"output/TElocal/{b}/{s}-telocal.cntTable" for b, s in batch_sample_pairs]
    
    output:
        combined_list = working_dir + "output/lists/combined_count_files.txt"
    
    params:
        output_dir = working_dir + "output/lists"
    
    run:
        # Create the output directory
        os.makedirs(params.output_dir, exist_ok=True)

        # Write both telescope and tetranscripts file paths to a single file
        with open(output.combined_list, 'w') as f:
            # Write telescope file paths
            for file in input.telescope_files:
                f.write(f"{path.abspath(file)}\n")
            
            # Write tetranscripts file paths
            for file in input.tetranscripts_files:
                f.write(f"{path.abspath(file)}\n")
            
            # Write telocal file paths
            for file in input.telocal_files:
                f.write(f"{path.abspath(file)}\n")

rule combine_counts:
    message: "Combining count files"

    input:
        combined_list = working_dir + "output/lists/combined_count_files.txt"

    output:
        telescope_counts = working_dir + "output/results/counts/telescope_counts.tsv",
        tetranscripts_counts = working_dir + "output/results/counts/tetranscripts_counts.tsv",
        telocal_counts = working_dir + "output/results/counts/telocal_counts.tsv",
        telocal_counts_annt = working_dir + "output/results/counts/telocal_counts_annotated.tsv"

    params:
        output_dir = working_dir + "output/results/counts",
        telocal_annotation = config['TEloc_annotation'],
        telocal_dsrna_annotation = config['TEloc_dsRNA_annotation']

    conda:
        config['envs']['combine_counts']

    shell:
        """
        # Make the output directory
        mkdir -p {params.output_dir}

        # Run for telescope counts
        python scripts/combine_counts.py {input.combined_list} {params.output_dir} -mode telescope

        # Run for tetranscripts counts
        python scripts/combine_counts.py {input.combined_list} {params.output_dir} -mode tetranscripts

        # Run for telocal counts
        python scripts/combine_counts.py {input.combined_list} {params.output_dir} -mode telocal \\
            --telocal_annotation {params.telocal_annotation} \\
            --dsrna_annotation {params.telocal_dsrna_annotation}
        """

#### SQuIRE Rules ###############################################################

rule squire_build_star_index:
    message: "Building SQuIRE-compatible STAR index"

    input:
        fasta = config['SQuIRE_genome_fasta'],
        gtf = config['STAR_GTF']

    output:
        genome = working_dir + "output/squire/fetch/hg38_STAR/Genome",
        gtf_link = working_dir + "output/squire/fetch/hg38_refGene.gtf"

    log:
        working_dir + f"logs/squire/{run_id}/squire_build_star_index.log"

    params:
        genome_dir = working_dir + "output/squire/fetch/hg38_STAR",
        sjdb_overhang = config['SQuIRE_read_length'] - 1

    resources:
        mem_mb = 65536,
        runtime = 120,
        cpus_per_task = 16

    container:
        config['SQuIRE_container']

    shell:
        """
        mkdir -p {params.genome_dir}
        STAR \
            --runMode genomeGenerate \
            --genomeDir {params.genome_dir} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang {params.sjdb_overhang} \
            --runThreadN {resources.cpus_per_task} \
            &> {log}
        ln -sf {input.gtf} {output.gtf_link}
        """

rule squire_clean:
    message: "Running squire Clean to prepare RepeatMasker annotation"

    input:
        rmsk = config['SQuIRE_rmsk']

    output:
        working_dir + "output/squire/clean/hg38_all.bed"

    log:
        working_dir + f"logs/squire/{run_id}/squire_clean.log"

    params:
        outdir = working_dir + "output/squire/clean"

    resources:
        mem_mb = 16384,
        runtime = 60,
        cpus_per_task = 4

    container:
        config['SQuIRE_container']

    shell:
        """
        mkdir -p {params.outdir}
        squire Clean \
            -r {input.rmsk} \
            -b hg38 \
            -o {params.outdir} \
            -p {resources.cpus_per_task} \
            &> {log}
        """

rule squire_map:
    message: "Running squire Map for {wildcards.batch}/{wildcards.sample}"

    input:
        r1 = working_dir + "output/trimgalore/{batch}/{sample}_R1_val_1.fq.gz",
        r2 = working_dir + "output/trimgalore/{batch}/{sample}_R2_val_2.fq.gz",
        star_index = working_dir + "output/squire/fetch/hg38_STAR/Genome",
        gtf_link = working_dir + "output/squire/fetch/hg38_refGene.gtf",
        clean_bed = working_dir + "output/squire/clean/hg38_all.bed"

    output:
        working_dir + "output/squire/map/{batch}/{sample}/{sample}.bam"

    log:
        working_dir + f"logs/squire/{run_id}/{{batch}}/squire_map.{{sample}}.log"

    params:
        outdir = working_dir + "output/squire/map/{batch}/{sample}",
        fetch_dir = working_dir + "output/squire/fetch",
        read_length = config['SQuIRE_read_length']

    resources:
        mem_mb = 65536,
        runtime = 240,
        cpus_per_task = 16

    container:
        config['SQuIRE_container']

    shell:
        """
        mkdir -p {params.outdir}
        squire Map \
            -1 {input.r1} \
            -2 {input.r2} \
            -r {params.read_length} \
            -n {wildcards.sample} \
            -o {params.outdir} \
            -f {params.fetch_dir} \
            -b hg38 \
            -p {resources.cpus_per_task} \
            &> {log}
        """

rule squire_count:
    message: "Running squire Count for {wildcards.batch}/{wildcards.sample}"

    input:
        bam = working_dir + "output/squire/map/{batch}/{sample}/{sample}.bam",
        clean_bed = working_dir + "output/squire/clean/hg38_all.bed",
        gtf_link = working_dir + "output/squire/fetch/hg38_refGene.gtf"

    output:
        te_counts = working_dir + "output/squire/count/{batch}/{sample}/{sample}_TEcounts.txt",
        family_counts = working_dir + "output/squire/count/{batch}/{sample}/{sample}_subFcounts.txt",
        gene_counts = working_dir + "output/squire/count/{batch}/{sample}/{sample}_refGenecounts.txt"

    log:
        working_dir + f"logs/squire/{run_id}/{{batch}}/squire_count.{{sample}}.log"

    params:
        outdir = working_dir + "output/squire/count/{batch}/{sample}",
        map_dir = working_dir + "output/squire/map/{batch}/{sample}",
        clean_dir = working_dir + "output/squire/clean",
        fetch_dir = working_dir + "output/squire/fetch",
        read_length = config['SQuIRE_read_length'],
        strandedness = config['SQuIRE_strandedness']

    resources:
        mem_mb = 32768,
        runtime = 1440,
        cpus_per_task = 8

    container:
        config['SQuIRE_container']

    shell:
        """
        mkdir -p {params.outdir}
        squire Count \
            -m {params.map_dir} \
            -c {params.clean_dir} \
            -f {params.fetch_dir} \
            -n {wildcards.sample} \
            -r {params.read_length} \
            -s {params.strandedness} \
            -b hg38 \
            -o {params.outdir} \
            -p {resources.cpus_per_task} \
            &> {log}
        """

rule squire_combine:
    message: "Combining SQuIRE count files"

    input:
        locus_files = [working_dir + f"output/squire/count/{b}/{s}/{s}_TEcounts.txt" for b, s in batch_sample_pairs],
        subfamily_files = [working_dir + f"output/squire/count/{b}/{s}/{s}_subFcounts.txt" for b, s in batch_sample_pairs],
        gene_files = [working_dir + f"output/squire/count/{b}/{s}/{s}_refGenecounts.txt" for b, s in batch_sample_pairs]

    output:
        locus_counts = working_dir + "output/results/counts/squire_locus_counts.tsv",
        subfamily_counts = working_dir + "output/results/counts/squire_subfamily_counts.tsv",
        gene_counts = working_dir + "output/results/counts/squire_gene_counts.tsv"

    params:
        output_dir = working_dir + "output/results/counts"

    conda:
        config['envs']['combine_counts']

    shell:
        """
        mkdir -p {params.output_dir}
        python scripts/combine_squire_counts.py \
            --output_dir {params.output_dir} \
            --locus_files {input.locus_files} \
            --subfamily_files {input.subfamily_files} \
            --gene_files {input.gene_files}
        """