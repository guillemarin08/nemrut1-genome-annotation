#!/bin/bash
# Wrapper that finds the input files and runs 05-plot_structural_qc.R in the R container.
#SBATCH --job-name=Plot_Structural_QC
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --mail-user=YOUR_EMAIL
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

WORKDIR="/data/users/gmaringarcia/assembly_annotation_course/gene_annotation"
COURSEDIR="/data/courses/genome_annotation_resources/2026"
ANALYSIS_SIF="$COURSEDIR/containers/Annotation_analysis_R4.4.sif"
FINALDIR="$WORKDIR/output/MAKER/final"

AED_FILE=$(find "$FINALDIR" -name "*AED*.txt" | head -n 1)
GENE_GFF="$FINALDIR/filtered.genes.renamed.gff3"
TE_GFF=$(find /data/users/gmaringarcia/assembly_annotation_course -name "*.EDTA.TEanno.gff3" | head -n 1)
BUSCO_PROT=$(find "$FINALDIR/busco_proteins" -name "short_summary.*.txt" | head -n 1)
BUSCO_TRAN=$(find "$FINALDIR/busco_transcripts" -name "short_summary.*.txt" | head -n 1)

OUT_DIR="$FINALDIR/plots"
TMPDIR="$FINALDIR/plots_tmp"

for req in "$AED_FILE" "$GENE_GFF" "$TE_GFF" "$BUSCO_PROT" "$BUSCO_TRAN"; do
    if [ -z "$req" ] || [ ! -f "$req" ]; then
        echo "ERROR: Required input file not found: $req" >&2
        exit 1
    fi
done

echo "Using AED file : $AED_FILE"
echo "Using TE GFF3  : $TE_GFF"

unset SINGULARITY_BIND APPTAINER_BIND SINGULARITY_TMPDIR
mkdir -p "$OUT_DIR" "$TMPDIR"

apptainer exec --cleanenv \
    --bind /data --bind "$WORKDIR" \
    --bind "$TMPDIR":/tmp --bind "$TMPDIR":/temp \
    --env TMPDIR=/tmp --pwd "$WORKDIR" \
    "$ANALYSIS_SIF" Rscript "$WORKDIR/scripts/05-plot_structural_qc.R" \
    "$AED_FILE" "$GENE_GFF" "$TE_GFF" "$BUSCO_PROT" "$BUSCO_TRAN" "$OUT_DIR"
