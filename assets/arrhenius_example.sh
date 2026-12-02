#!/bin/bash

#SBATCH -A <SLURM_ACCOUNT>
#SBATCH -t 01-00:00:00
#SBATCH -c 4
#SBATCH -p cpu
#SBATCH -j nf-astral
#SBATCH --out=nf-astral.out
#SBATCH --error=nf-astral.err

module load buildtool-easybuild/.5.4.2-hpc9f23f9158 Nextflow/25.10.6

# vcf file with SNP calls
VCF=<path/to/vcf_file.vcf.gz>

# file that lists samples and their associated mappability masks
SAMPLE_SHEET=<path/to/sample_sheet.csv>

# Path to the reference genome (fasta format)
REFERENCE=<path/to/reference_genome.fasta>

# number of random windows to generate
N_WINDOWS=1000

# window length
WINDOW_LENGTH=10000

# minimum length of filtered alignments
MIN_LENGTH=7000

# max missing genotypes per site
MAX_MISSING_SITE=0.3

# max missing genotypes per sample, remove samples with more missingness
MAX_MISSING_SAMPLE=0.3

# output path
OUTPUT=nf_astral_output

# scrathc dir path, on arrhenius this is
SCRATCH_DIR=/scratch/local

# run
nextflow run axeljen/nf-astral \
    -profile arrhenius \
    -resume \
    --window_number $N_WINDOWS \
    --window_size $WINDOW_LENGTH \
    --max_site_missing $MAX_MISSING_SITE \
    --max_sample_missing $MAX_MISSING_SAMPLE \
    --min_length $MIN_LENGTH \
    --vcf $VCF \
    --reference $REFERENCE \
    --samplesheet $SAMPLE_SHEET \
    --outdir $OUTPUT \
    --slurm_account $SLURM_JOB_ACCOUNT \
    --scratch_dir $SCRATCH_DIR

