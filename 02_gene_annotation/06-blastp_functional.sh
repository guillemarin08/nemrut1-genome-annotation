#!/bin/bash
# BLASTp of the proteins against UniProt Viridiplantae (reviewed) and TAIR10 (E-value <= 1e-5, best hit per gene) and functional Note in the GFF3.
#SBATCH --job-name=BLASTp_Functional
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --mail-user=YOUR_EMAIL
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

WORKDIR="/data/users/gmaringarcia/assembly_annotation_course/gene_annotation"
COURSEDIR="/data/courses/genome_annotation_resources/2026"
FINALDIR="$WORKDIR/output/MAKER/final"
PROTEINS="$FINALDIR/assembly.all.maker.proteins.fasta.renamed.filtered.fasta"
GENES="$FINALDIR/filtered.genes.renamed.gff3"
UNIPROT="$COURSEDIR/data/uniprot_viridiplantae_reviewed.fa"
TAIR10="$COURSEDIR/data/TAIR10_pep_20110103_representative_gene_model"
OUTDIR="$WORKDIR/output/comparisons"
MAKER_SIF="$COURSEDIR/containers/MAKER_3.01.03.sif"

unset SINGULARITY_BIND APPTAINER_BIND SINGULARITY_TMPDIR
mkdir -p "$OUTDIR/tmp"
cd "$OUTDIR"

module load BLAST+/2.15.0-gompi-2021a

blastp -query "$PROTEINS" -db "$UNIPROT" -num_threads 10 -outfmt 6 \
    -evalue 1e-5 -max_target_seqs 10 -out "$OUTDIR/blastp_uniprot.tsv" &
uniprot_job=$!

blastp -query "$PROTEINS" -db "$TAIR10" -num_threads 10 -outfmt 6 \
    -evalue 1e-5 -max_target_seqs 10 -out "$OUTDIR/blastp_TAIR10.tsv" &
tair_job=$!

wait "$uniprot_job"
wait "$tair_job"

for reference in uniprot TAIR10; do
    sort -k1,1 -k12,12gr -k11,11g "$OUTDIR/blastp_${reference}.tsv" | \
        awk -F '\t' '!seen[$1]++' > "$OUTDIR/blastp_${reference}.besthits.tsv"
done

apptainer exec --cleanenv --env TMPDIR=/tmp \
    --bind /data --bind "$WORKDIR" --bind "$OUTDIR/tmp":/tmp \
    --pwd "$OUTDIR" "$MAKER_SIF" \
    maker_functional_fasta "$UNIPROT" "$OUTDIR/blastp_uniprot.besthits.tsv" "$PROTEINS" \
    > "$OUTDIR/maker_proteins.filtered.Uniprot.fasta"

# Replace buggy maker_functional_gff (Perl strict-refs error on empty hits)
python3 - "$UNIPROT" "$OUTDIR/blastp_uniprot.besthits.tsv" "$GENES" "$OUTDIR/filtered.genes.Uniprot.gff3" << 'PY'
import sys
import urllib.parse

uniprot_fa, besthits_tsv, in_gff, out_gff = sys.argv[1:5]

# 1. Parse UniProt descriptions (map both full header ID and UniProt accession)
desc_map = {}
with open(uniprot_fa) as fh:
    for line in fh:
        if line.startswith(">"):
            header = line[1:].strip()
            parts = header.split(None, 1)
            raw_id = parts[0]
            desc = parts[1].split(" OS=")[0] if len(parts) > 1 else ""
            desc_map[raw_id] = desc
            if "|" in raw_id:
                pipe_parts = raw_id.split("|")
                if len(pipe_parts) >= 2:
                    desc_map[pipe_parts[1]] = desc

# 2. Map mRNA and parent gene IDs to their best UniProt hit
mrna_note = {}
gene_best = {}
with open(besthits_tsv) as fh:
    for line in fh:
        cols = line.rstrip("\n").split("\t")
        qid, sid = cols[0], cols[1]
        evalue, bitscore = float(cols[10]), float(cols[11])
        desc = desc_map.get(sid, "")
        if desc:
            mrna_note[qid] = f"Similar to {desc}"
            gid = qid.split("-R")[0]
            prev = gene_best.get(gid)
            if prev is None or (bitscore, -evalue) > (prev[0], -prev[1]):
                gene_best[gid] = (bitscore, evalue, f"Similar to {desc}")

gene_note = {gid: val[2] for gid, val in gene_best.items()}

# 3. Annotate gene and mRNA features in GFF3
with open(in_gff) as fin, open(out_gff, "w") as fout:
    for line in fin:
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            fout.write(line + "\n")
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] not in ("gene", "mRNA"):
            fout.write(line + "\n")
            continue
        attrb = cols[8]
        fid = ""
        for field in attrb.split(";"):
            if field.startswith("ID="):
                fid = field[3:]
                break
        if cols[2] == "gene":
            note = gene_note.get(fid, "Protein of unknown function")
        else:
            note = mrna_note.get(fid, "Protein of unknown function")
        escaped_note = urllib.parse.quote(note, safe=" -_.!~*'():/@+$")
        cols[8] = attrb.rstrip(";") + f";Note={escaped_note};"
        fout.write("\t".join(cols) + "\n")
PY
