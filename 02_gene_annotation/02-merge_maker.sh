#!/bin/bash
# Merge the MAKER output with gff3_merge (with and without sequences) and fasta_merge.
#SBATCH --job-name=Merge_MAKER_outputs
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --mail-user=YOUR_EMAIL
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

COURSEDIR=/data/courses/genome_annotation_resources/2026
WORKDIR="$SLURM_SUBMIT_DIR"
OUTDIR="$WORKDIR/output/MAKER/assembly.maker.output"
MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"

unset SINGULARITY_BIND APPTAINER_BIND SINGULARITY_TMPDIR
cd "$OUTDIR"

# Merge full GFF3 (includes embedded FASTA sequences at the end)
apptainer exec --cleanenv --bind /data --pwd "$OUTDIR" "$MAKER_SIF" \
    gff3_merge -s -d assembly_master_datastore_index.log > assembly.all.maker.gff

# Merge GFF3 without FASTA sequences (lighter for downstream QC and filtering)
apptainer exec --cleanenv --bind /data --pwd "$OUTDIR" "$MAKER_SIF" \
    gff3_merge -n -s -d assembly_master_datastore_index.log > assembly.all.maker.noseq.gff

# Merge protein and transcript FASTA sequences
apptainer exec --cleanenv --bind /data --pwd "$OUTDIR" "$MAKER_SIF" \
    fasta_merge -d assembly_master_datastore_index.log
