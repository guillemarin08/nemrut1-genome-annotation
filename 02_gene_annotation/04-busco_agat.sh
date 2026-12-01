#!/bin/bash
# Keep the longest isoform per gene, run BUSCO 5.4.2 (brassicales_odb10; proteins and transcriptome) and AGAT statistics.
#SBATCH --job-name=BUSCO_AGAT_QC
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --mail-user=YOUR_EMAIL
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

WORKDIR="/data/users/gmaringarcia/assembly_annotation_course/gene_annotation"
COURSEDIR="/data/courses/genome_annotation_resources/2026"
FINALDIR="$WORKDIR/output/MAKER/final"
AGAT_SIF="$COURSEDIR/containers/AGAT_v1.4.1.sif"

protein="assembly.all.maker.proteins.fasta"
transcript="assembly.all.maker.transcripts.fasta"

unset SINGULARITY_BIND APPTAINER_BIND SINGULARITY_TMPDIR
cd "$FINALDIR"

# Extract longest isoform per gene
python3 - << 'PY'
def write_longest(in_fa, out_fa):
    best = {}
    header, seq_chunks = None, []
    with open(in_fa) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(seq_chunks)
                    gene_id = header[1:].split()[0].split("-R")[0]
                    if gene_id not in best or len(seq) > len(best[gene_id][1]):
                        best[gene_id] = (header, seq)
                header, seq_chunks = line, []
            else:
                seq_chunks.append(line)
        if header is not None:
            seq = "".join(seq_chunks)
            gene_id = header[1:].split()[0].split("-R")[0]
            if gene_id not in best or len(seq) > len(best[gene_id][1]):
                best[gene_id] = (header, seq)
    with open(out_fa, "w") as out:
        for h, s in best.values():
            out.write(f"{h}\n")
            for i in range(0, len(s), 80):
                out.write(s[i:i+80] + "\n")

write_longest("assembly.all.maker.proteins.fasta.renamed.filtered.fasta",
              "assembly.all.maker.proteins.fasta.renamed.longest.fasta")
write_longest("assembly.all.maker.transcripts.fasta.renamed.filtered.fasta",
              "assembly.all.maker.transcripts.fasta.renamed.longest.fasta")
PY

# Run BUSCO on longest proteins and longest transcripts
module load BUSCO/5.4.2-foss-2021a
export PYTHONNOUSERSITE=1

busco -i "${protein}.renamed.longest.fasta" -l brassicales_odb10 -o busco_proteins -m proteins -c 4
busco -i "${transcript}.renamed.longest.fasta" -l brassicales_odb10 -o busco_transcripts -m transcriptome -c 4

# Generate annotation statistics with AGAT
apptainer exec --cleanenv --bind "$COURSEDIR" --bind "$WORKDIR" --pwd "$FINALDIR" "$AGAT_SIF" \
    agat_sp_statistics.pl --gff filtered.genes.renamed.gff3 --output annotation.stat
