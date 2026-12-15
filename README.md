# Nemrut-1 genome annotation (*Arabidopsis thaliana*)

Scripts for the annotation of accession **Nemrut-1** (*A. thaliana*, Turkey; Lian et al. 2024), written for the course *Organization and annotation of eukaryote genomes* (UE-SBL.30004, AS-2026).

Author: Guillermo Marín García

This is **part 2 of 2** of the Nemrut-1 genome project. Part 1, the *de novo* assembly from PacBio HiFi reads (Flye, hifiasm, LJA) and the Trinity transcriptome used here as inputs, is in [assembly_annotation](https://github.com/guillemarin08/assembly_annotation).

The scripts were run on the IBU cluster (SLURM, Apptainer containers). Paths are those of the cluster and must be edited to run them elsewhere. Input and result files are not included.

## Pipeline

| Folder | Script | What it does |
|---|---|---|
| 01_TE_annotation | 01-run_EDTA.sh | De novo TE annotation with EDTA 2.3.0 (sensitive mode, TAIR10 CDS). EDTA also writes the TE divergence plot |
| 01_TE_annotation | 02-run_TEsorter_full_length_LTRs.sh | Clade classification of intact LTR retrotransposons (TEsorter 1.3.0, REXdb-plant) |
| 01_TE_annotation | 03-full_length_LTRs_identity_copy.R | Identity between the two LTRs of each element, by clade and pooled |
| 01_TE_annotation | 04-annotation_circlize.R, 05-parseRM.pl, 06-plot_div.R | Gypsy/Copia circos, RepeatMasker parser (parseRM.pl, by A. Kapusta) and divergence landscape in Mbp |
| 02_gene_annotation | maker_*.ctl, 01-run_maker.sh | Gene prediction with MAKER 3.01.03 (Sha transcripts, TAIR10 and UniProt proteins, Augustus arabidopsis model) |
| 02_gene_annotation | 02-merge_maker.sh | Merge MAKER output |
| 02_gene_annotation | 03-interproscan_filter.sh | ID renaming, InterProScan 5.70 (Pfam), AED, quality filter (AED < 1 and/or Pfam) |
| 02_gene_annotation | 04-busco_agat.sh | BUSCO 5.4.2 (brassicales_odb10) and AGAT 1.4.1 statistics |
| 02_gene_annotation | 06-blastp_functional.sh | BLASTp against UniProt and TAIR10 (E-value <= 1e-5) and functional notes |
| 04_figures | 05-plot_structural_qc.sh/.R | AED cumulative distribution, gene vs TE circos plot (circlize), BUSCO bar plot |
| 03_synteny | 07-run_genespace.sh, 07-genespace.R | GENESPACE (DIAMOND2, OrthoFinder, MCScanX): synteny and pangenome. The dotplot and riparian plots are written by GENESPACE |
| 03_synteny | 08-process_pangenome.sh/.R | Pangenome classes (core, soft-core, dispensable, private), per-accession table and FLC check |

## How to run

The scripts are provided as they were run on the IBU cluster (SLURM, Apptainer). Paths such as `WORKDIR` and `GENOME` are those of the author and must be adapted. The Flye assembly and the Trinity transcripts are inputs and are not included. Course resources are read from `/data/courses/genome_annotation_resources/2026`.

Layout on the cluster (project root `assembly_annotation_course/`):

```
assemblies/flye/assembly.fasta            input assembly
assemblies/Trinity/Trinity.tmp.fasta      input transcripts
TE_annotation/    scripts/  logs/  output/
gene_annotation/  scripts/  logs/  output/  maker_*.ctl
```

In this repository the scripts are grouped by topic. To run them, copy them into the `scripts/` folder of `TE_annotation/` or `gene_annotation/` (the wrapper scripts call `$WORKDIR/scripts/*.R`). Create `logs/` first and submit from the project folder, e.g. `cd gene_annotation; sbatch scripts/01-run_maker.sh`.

Order of execution:

1. TE annotation: `01-run_EDTA.sh`, `02-run_TEsorter_full_length_LTRs.sh`, then `03-full_length_LTRs_identity_copy.R` inside `output/LTR_full_length/`.
2. Gene annotation: copy `maker_*.ctl` to `gene_annotation/` and edit `maker_opts.ctl` (genome, est, rmlib), then `01-run_maker.sh` and `02-merge_maker.sh`.
3. Manual step: copy the merged files (`assembly.all.maker.noseq.gff`, `assembly.all.maker.proteins.fasta`, `assembly.all.maker.transcripts.fasta`) from `output/MAKER/assembly.maker.output/` to `output/MAKER/`.
4. Then `03-interproscan_filter.sh`, `04-busco_agat.sh`, `05-plot_structural_qc.sh` (needs the EDTA TE GFF3), `06-blastp_functional.sh`, `07-run_genespace.sh` and `08-process_pangenome.sh`.
