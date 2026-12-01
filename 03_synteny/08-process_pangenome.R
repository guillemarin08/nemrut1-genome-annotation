# Classify pangenome entries as core, soft-core, dispensable or private, in total and per accession, and print the FLC (AT5G10140) syntenic orthogroup.
wd <- "/data/users/gmaringarcia/assembly_annotation_course/gene_annotation/output/comparisons/GENESPACE"
pg <- readRDS(file.path(wd, "pangenome_matrix.rds"))

genomes <- c("TAIR10", "Nemrut_1", "Altai_5", "Are_6", "Etna_2")

# Helper to check orthogroup presence regardless of list vs. character column format
has_gene <- function(col) {
  if (is.list(col)) {
    sapply(col, function(x) {
      x <- x[!is.na(x) & x != ""]
      length(x) > 0
    })
  } else {
    !is.na(col) & col != ""
  }
}

presence <- sapply(genomes, function(g) has_gene(pg[[g]]))
n_present <- rowSums(presence)

# 1. Global pangenome categories
cat_names <- c("Core (5/5)", "Soft-core (4/5)", "Dispensable (2-3/5)", "Private (1/5)")
cat_counts <- c(
  sum(n_present == 5),
  sum(n_present == 4),
  sum(n_present %in% c(2, 3)),
  sum(n_present == 1)
)
cat_pct <- round(100 * cat_counts / nrow(pg), 2)

summary_df <- data.frame(
  Category = cat_names,
  Orthogroups = cat_counts,
  Percentage = cat_pct
)

cat("=== Pangenome Orthogroup Categories (n = 5 accessions) ===\n")
cat("Total pangenome entries:", nrow(pg), "\n")
print(summary_df, row.names = FALSE)

# 2. Per-accession breakdown
acc_df <- data.frame(
  Accession = genomes,
  Total_Orthogroups = colSums(presence),
  Core = sapply(genomes, function(g) sum(n_present == 5 & presence[, g])),
  Soft_Core = sapply(genomes, function(g) sum(n_present == 4 & presence[, g])),
  Dispensable = sapply(genomes, function(g) sum(n_present %in% c(2, 3) & presence[, g])),
  Private = sapply(genomes, function(g) sum(n_present == 1 & presence[, g]))
)
acc_df$Private_Pct <- round(100 * acc_df$Private / acc_df$Total_Orthogroups, 2)

cat("\n=== Orthogroup Breakdown per Accession ===\n")
print(acc_df, row.names = FALSE)

write.table(summary_df, file.path(wd, "pangenome_categories_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(acc_df, file.path(wd, "pangenome_per_accession.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Generate summary plots for the report
pdf(file.path(wd, "pangenome_composition.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(6, 5, 4, 2))

bp <- barplot(
  summary_df$Orthogroups,
  names.arg = c("Core\n(5/5)", "Soft-core\n(4/5)", "Dispensable\n(2-3/5)", "Private\n(1/5)"),
  col = c("#1b4f72", "#2e86c1", "#85c1e9", "#f39c12"),
  ylim = c(0, max(summary_df$Orthogroups) * 1.18),
  ylab = "Number of Orthogroups",
  main = "Pangenome Composition (5 Accessions)"
)
text(bp, summary_df$Orthogroups,
     labels = paste0(summary_df$Orthogroups, "\n(", summary_df$Percentage, "%)"),
     pos = 3, cex = 0.8)

mat <- t(as.matrix(acc_df[, c("Core", "Soft_Core", "Dispensable", "Private")]))
colnames(mat) <- acc_df$Accession
barplot(
  mat,
  col = c("#1b4f72", "#2e86c1", "#85c1e9", "#f39c12"),
  ylab = "Number of Orthogroups",
  main = "Orthogroup Distribution by Accession",
  las = 2,
  legend.text = c("Core", "Soft-core", "Dispensable", "Private"),
  args.legend = list(x = "topright", bty = "n", cex = 0.8)
)
dev.off()

# 4. Inspect FLC (AT5G10140) syntenic conservation across all 5 genomes
cat("\n=== FLC (AT5G10140) Syntenic Orthogroup ===\n")
has_flc <- if (is.list(pg$TAIR10)) {
  sapply(pg$TAIR10, function(x) any(grepl("AT5G10140", x)))
} else {
  grepl("AT5G10140", pg$TAIR10)
}
flc_rows <- pg[has_flc, ]
print(flc_rows[, c("chr", "start", "end", "pgID", genomes)])
