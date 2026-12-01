#!/bin/bash
# Prepare BED and peptide files (Nemrut_1, TAIR10, Altai_5, Are_6, Etna_2) and run GENESPACE (07-genespace.R) in the container.
#SBATCH --job-name=GENESPACE
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --mail-user=YOUR_EMAIL
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

WORKDIR="/data/users/gmaringarcia/assembly_annotation_course/gene_annotation"
COURSEDIR="/data/courses/genome_annotation_resources/2026"
FINALDIR="$WORKDIR/output/MAKER/final"
GENESPACE_SIF="$COURSEDIR/containers/genespace_latest.sif"
GENESPACE_DIR="$WORKDIR/output/comparisons/GENESPACE"
ACCESSION="Nemrut_1"

unset SINGULARITY_BIND APPTAINER_BIND SINGULARITY_TMPDIR
mkdir -p "$GENESPACE_DIR/bed" "$GENESPACE_DIR/peptide" "$GENESPACE_DIR/tmp"

# 1. Prepare Nemrut_1 BED (0-based gene coordinates) and representative longest peptides
grep -P "\tgene\t" "$FINALDIR/filtered.genes.renamed.gff3" | \
    awk 'BEGIN{OFS="\t"} {split($9,a,";"); split(a[1],b,"="); print $1, $4-1, $5, b[2]}' \
    > "$GENESPACE_DIR/bed/${ACCESSION}.bed"

sed '/^>/s/ .*//' "$FINALDIR/assembly.all.maker.proteins.fasta.renamed.longest.fasta" | \
    sed '/^>/s/-R[A-Z]*$//' \
    > "$GENESPACE_DIR/peptide/${ACCESSION}.fa"

# 2. Stage TAIR10 reference and 3 Lian et al. accessions
cp "$COURSEDIR/data/TAIR10.bed" "$GENESPACE_DIR/bed/TAIR10.bed"
cp "$COURSEDIR/data/TAIR10.fa" "$GENESPACE_DIR/peptide/TAIR10.fa"

for acc in Altai_5 Are_6 Etna_2; do
    cp "$COURSEDIR/data/Lian_et_al/GENESPACE/bed/${acc}.bed" "$GENESPACE_DIR/bed/${acc}.bed"
    cp "$COURSEDIR/data/Lian_et_al/GENESPACE/peptide/${acc}.fa" "$GENESPACE_DIR/peptide/${acc}.fa"
done

# 3. Run GENESPACE inside container
apptainer exec --cleanenv \
    --bind /data --bind "$WORKDIR" \
    --bind "$GENESPACE_DIR/tmp":/tmp --bind "$GENESPACE_DIR/tmp":/temp \
    --env TMPDIR=/tmp --env OMP_NUM_THREADS=1 --pwd "$GENESPACE_DIR" \
    "$GENESPACE_SIF" bash -c '
        MCSCANX_BIN=$(command -v MCScanX || find /usr /opt -name MCScanX 2>/dev/null | head -n 1)
        if [ -z "$MCSCANX_BIN" ]; then
            echo "ERROR: MCScanX binary not found inside container" >&2
            exit 1
        fi
        MCSCANX_DIR=$(dirname "$MCSCANX_BIN")
        echo "Using MCScanX at: $MCSCANX_DIR"
        Rscript "'"$WORKDIR"'/scripts/07-genespace.R" "$MCSCANX_DIR"
    '
