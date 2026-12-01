#!/bin/bash
# Rename IDs (prefix NEM1), run InterProScan 5.70 (Pfam, GO), compute the AED distribution and keep models with AED < 1 and/or a Pfam domain.
# Output: filtered.genes.renamed.gff3 and filtered protein/transcript FASTA.
#SBATCH --job-name=InterProScan_Filter
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --mail-user=YOUR_EMAIL
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

WORKDIR="/data/users/gmaringarcia/assembly_annotation_course/gene_annotation"
COURSEDIR="/data/courses/genome_annotation_resources/2026"
OUTDIR="$WORKDIR/output/MAKER"
FINALDIR="$OUTDIR/final"

MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"
INTERPROSCAN_SIF="$COURSEDIR/containers/InterProScan_5.70.sif"
ANALYSIS_SIF="$COURSEDIR/containers/Annotation_analysis_R4.4.sif"

prefix="NEM1"
protein="assembly.all.maker.proteins.fasta"
transcript="assembly.all.maker.transcripts.fasta"
gff="assembly.all.maker.noseq.gff"

unset SINGULARITY_BIND APPTAINER_BIND SINGULARITY_TMPDIR
mkdir -p "$FINALDIR/tmp" "$OUTDIR/tmp"

# Ensure fresh copies before ID renaming
cp "$OUTDIR/$gff" "$FINALDIR/${gff}.renamed.gff"
cp "$OUTDIR/$protein" "$FINALDIR/${protein}.renamed.fasta"
cp "$OUTDIR/$transcript" "$FINALDIR/${transcript}.renamed.fasta"

cd "$FINALDIR"

# 1. Generate ID map and rename GFF3 + FASTA headers
apptainer exec --cleanenv --env TMPDIR=/tmp --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$MAKER_SIF" \
    maker_map_ids --prefix "$prefix" --justify 7 "${gff}.renamed.gff" > id.map

apptainer exec --cleanenv --env TMPDIR=/tmp --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$MAKER_SIF" \
    map_gff_ids id.map "${gff}.renamed.gff"

apptainer exec --cleanenv --env TMPDIR=/tmp --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$MAKER_SIF" \
    map_fasta_ids id.map "${protein}.renamed.fasta"

apptainer exec --cleanenv --env TMPDIR=/tmp --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$MAKER_SIF" \
    map_fasta_ids id.map "${transcript}.renamed.fasta"

# 2. Run InterProScan with Pfam and GO terms
apptainer exec --cleanenv --pwd "$FINALDIR" \
    --bind "$COURSEDIR/data/interproscan-5.70-102.0/data":/opt/interproscan/data \
    --bind "$COURSEDIR" --bind "$WORKDIR" \
    --bind "$FINALDIR/tmp":/temp \
    "$INTERPROSCAN_SIF" \
    /opt/interproscan/interproscan.sh \
    -appl pfam --disable-precalc -f TSV \
    --goterms --iprlookup --seqtype p \
    -i "${protein}.renamed.fasta" -o output.iprscan

# 3. Update GFF3 with InterProScan annotations
apptainer exec --cleanenv --env TMPDIR=/tmp --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$MAKER_SIF" \
    ipr_update_gff "${gff}.renamed.gff" output.iprscan > "${gff}.renamed.iprscan.gff"

# 4. Generate cumulative AED distribution
apptainer exec --cleanenv --env TMPDIR=/tmp --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$MAKER_SIF" \
    perl /usr/local/bin/AED_cdf_generator.pl -b 0.025 "${gff}.renamed.gff" > assembly.all.maker.renamed.gff.AED.txt

# 5. Quality filter (retains transcripts with AED < 1 and/or Pfam domain)
apptainer exec --cleanenv --env TMPDIR=/tmp --bind "$OUTDIR/tmp":/tmp \
    --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$MAKER_SIF" \
    perl /usr/local/bin/quality_filter.pl -s "${gff}.renamed.iprscan.gff" > "${gff}_iprscan_quality_filtered.gff"

# 6. Keep only gene and subfeature rows in clean GFF3
grep -P "\t(gene|mRNA|exon|CDS|five_prime_UTR|three_prime_UTR)\t" \
    "${gff}_iprscan_quality_filtered.gff" > filtered.genes.renamed.gff3
sed -i '1i##gff-version 3' filtered.genes.renamed.gff3

# 7. Extract retained mRNA IDs and filter transcript/protein FASTA files
grep -P "\tmRNA\t" filtered.genes.renamed.gff3 | awk '{print $9}' | cut -d';' -f1 | sed 's/ID=//g' > list.txt

apptainer exec --cleanenv --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$ANALYSIS_SIF" \
    seqkit grep -f list.txt "${transcript}.renamed.fasta" -o "${transcript}.renamed.filtered.fasta"

apptainer exec --cleanenv --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$ANALYSIS_SIF" \
    seqkit grep -f list.txt "${protein}.renamed.fasta" -o "${protein}.renamed.filtered.fasta"
