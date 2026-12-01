# AED cumulative distribution, circos of genes vs EDTA TEs with Pearson correlation and BUSCO bar plot.
library(circlize)

args <- commandArgs(trailingOnly = TRUE)
aed_file     <- args[1]
gene_gff     <- args[2]
te_gff       <- args[3]
busco_prot   <- args[4]
busco_tran   <- args[5]
out_dir      <- args[6]

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# PLOT 1: Cumulative Distribution Function (CDF) of AED
# ==============================================================================
aed_raw <- read.table(aed_file, header = FALSE, stringsAsFactors = FALSE)
if (suppressWarnings(is.na(as.numeric(aed_raw[1, 1])))) {
  aed_raw <- aed_raw[-1, ]
}
aed_df <- data.frame(
  AED = as.numeric(aed_raw[, 1]),
  CDF = as.numeric(aed_raw[, 2])
)
aed_df <- aed_df[order(aed_df$AED), ]

pct_025 <- approx(aed_df$AED, aed_df$CDF, xout = 0.25)$y * 100
pct_050 <- approx(aed_df$AED, aed_df$CDF, xout = 0.50)$y * 100

cat("=== AED Distribution Summary ===\n")
cat(sprintf("Transcripts with AED <= 0.25: %.2f%%\n", pct_025))
cat(sprintf("Transcripts with AED <= 0.50: %.2f%%\n\n", pct_050))

plot_aed <- function() {
  par(mar = c(5, 5, 4, 2))
  plot(
    aed_df$AED, aed_df$CDF,
    type = "l", lwd = 3, col = "#1b4f72",
    xlim = c(0, 1), ylim = c(0, 1),
    xlab = "Annotation Edit Distance (AED)",
    ylab = "Cumulative Fraction of Transcripts",
    main = "Cumulative AED Distribution - Arabidopsis thaliana (Nemrut-1)",
    cex.lab = 1.15, cex.axis = 1.05, las = 1
  )
  grid(col = "gray85", lty = "dotted")
  lines(aed_df$AED, aed_df$CDF, lwd = 3, col = "#1b4f72")

  abline(v = 0.25, col = "#1e8449", lty = 2, lwd = 1.8)
  abline(v = 0.50, col = "#d35400", lty = 2, lwd = 1.8)
  points(c(0.25, 0.50), c(pct_025 / 100, pct_050 / 100),
         pch = 19, col = c("#1e8449", "#d35400"), cex = 1.3)

  legend(
    "bottomright",
    legend = c(
      "Cumulative AED curve",
      sprintf("AED <= 0.25 (%.1f%% of transcripts)", pct_025),
      sprintf("AED <= 0.50 (%.1f%% of transcripts)", pct_050)
    ),
    col = c("#1b4f72", "#1e8449", "#d35400"),
    lty = c(1, 2, 2), lwd = c(3, 1.8, 1.8),
    bty = "o", bg = "white", cex = 0.95
  )
}

pdf(file.path(out_dir, "AED_cumulative_distribution.pdf"), width = 7.5, height = 5.5)
plot_aed()
dev.off()

png(file.path(out_dir, "AED_cumulative_distribution.png"), width = 2250, height = 1650, res = 300)
plot_aed()
dev.off()

# ==============================================================================
# PLOT 2: Circular Density Plot (Genes vs. EDTA Transposable Elements)
# ==============================================================================
header_lines <- grep("^##sequence-region", readLines(te_gff, n = 2000), value = TRUE)
if (length(header_lines) > 0) {
  parts <- strsplit(header_lines, "\\s+")
  genome_df <- data.frame(
    chr   = sapply(parts, `[`, 2),
    start = as.numeric(sapply(parts, `[`, 3)),
    end   = as.numeric(sapply(parts, `[`, 4)),
    stringsAsFactors = FALSE
  )
} else {
  g_tmp <- read.table(gene_gff, sep = "\t", comment.char = "#", quote = "", stringsAsFactors = FALSE)
  t_tmp <- read.table(te_gff, sep = "\t", comment.char = "#", quote = "", stringsAsFactors = FALSE)
  all_coords <- rbind(g_tmp[, c(1, 5)], t_tmp[, c(1, 5)])
  max_end <- aggregate(V5 ~ V1, data = all_coords, max)
  genome_df <- data.frame(chr = max_end$V1, start = 1, end = max_end$V5, stringsAsFactors = FALSE)
}

# Keep main chromosome-scale contigs (>= 1 Mb)
genome_df <- genome_df[genome_df$end >= 1e6, ]
genome_df <- genome_df[order(-genome_df$end), ]
main_chrs <- genome_df$chr

cat("=== Circular Plot Contigs (>= 1 Mb) ===\n")
print(genome_df, row.names = FALSE)

genes_raw <- read.table(gene_gff, sep = "\t", comment.char = "#", quote = "", stringsAsFactors = FALSE)
genes_bed <- genes_raw[genes_raw$V3 == "gene" & genes_raw$V1 %in% main_chrs, c(1, 4, 5)]
colnames(genes_bed) <- c("chr", "start", "end")

te_raw <- read.table(te_gff, sep = "\t", comment.char = "#", quote = "", stringsAsFactors = FALSE)
te_raw <- te_raw[te_raw$V1 %in% main_chrs, ]

te_all_bed <- te_raw[, c(1, 4, 5)]
colnames(te_all_bed) <- c("chr", "start", "end")

is_ltr <- grepl("LTR|Gypsy|Copia", te_raw$V3, ignore.case = TRUE) |
          grepl("Classification=LTR", te_raw$V9, ignore.case = TRUE)
te_ltr_bed <- te_raw[is_ltr, c(1, 4, 5)]
colnames(te_ltr_bed) <- c("chr", "start", "end")

is_dna <- grepl("DNA|TIR|Helitron|MITE|Mutator|hAT|CACTA|Mariner|Harbinger", te_raw$V3, ignore.case = TRUE) |
          grepl("Classification=DNA|Classification=MITE", te_raw$V9, ignore.case = TRUE)
te_dna_bed <- te_raw[is_dna, c(1, 4, 5)]
colnames(te_dna_bed) <- c("chr", "start", "end")

win_size <- 1e5
g_dens <- genomicDensity(genes_bed, window.size = win_size)
t_dens <- genomicDensity(te_all_bed, window.size = win_size)
merged_dens <- merge(g_dens, t_dens, by = c("chr", "start", "end"))
cor_res <- cor.test(merged_dens$value.x, merged_dens$value.y, method = "pearson")

cat(sprintf("\nPearson correlation (Gene vs. Total TE density, 100 kb windows): r = %.3f (p = %.2e)\n\n",
            cor_res$estimate, cor_res$p.value))

plot_circos <- function() {
  circos.clear()
  circos.par(
    start.degree = 90,
    gap.degree = 3,
    track.margin = c(0.01, 0.01),
    cell.padding = c(0.01, 0, 0.01, 0)
  )

  circos.genomicInitialize(
    genome_df,
    plotType = c("axis", "labels"),
    axis.labels.cex = 0.65,
    labels.cex = 0.95
  )

  circos.genomicDensity(genes_bed, window.size = win_size, col = "#1f618d", track.height = 0.14)
  circos.genomicDensity(te_all_bed, window.size = win_size, col = "#c0392b", track.height = 0.14)
  circos.genomicDensity(te_ltr_bed, window.size = win_size, col = "#d35400", track.height = 0.12)
  circos.genomicDensity(te_dna_bed, window.size = win_size, col = "#7d3c98", track.height = 0.12)

  title(
    main = "Gene vs. Transposable Element Density (Nemrut-1, 100 kb windows)",
    cex.main = 1.15
  )

  legend(
    "center",
    legend = c(
      "Genes (MAKER filtered)",
      "Total TEs (EDTA)",
      "Class I: LTR Retrotransposons",
      "Class II: DNA TEs & Helitrons"
    ),
    fill = c("#1f618d", "#c0392b", "#d35400", "#7d3c98"),
    border = NA,
    bty = "n",
    cex = 0.85
  )
  circos.clear()
}

pdf(file.path(out_dir, "circlize_genes_vs_TEs.pdf"), width = 8.5, height = 8.5)
plot_circos()
dev.off()

png(file.path(out_dir, "circlize_genes_vs_TEs.png"), width = 2550, height = 2550, res = 300)
plot_circos()
dev.off()

# ==============================================================================
# PLOT 3: BUSCO Completeness Comparison (Proteins vs. Transcripts)
# ==============================================================================
parse_busco <- function(path) {
  lines <- readLines(path)
  c_line <- grep("C:.*\\[S:.*,D:.*\\],F:.*,M:.*,n:", lines, value = TRUE)[1]
  nums <- as.numeric(unlist(regmatches(c_line, gregexpr("[0-9]+\\.?[0-9]*", c_line))))
  # nums: [1]=C%, [2]=S%, [3]=D%, [4]=F%, [5]=M%, [6]=n
  c(Single = nums[2], Duplicated = nums[3], Fragmented = nums[4], Missing = nums[5])
}

b_mat <- cbind(
  "Proteins\n(longest isoform)"    = parse_busco(busco_prot),
  "Transcripts\n(longest isoform)" = parse_busco(busco_tran)
)

plot_busco <- function() {
  par(mar = c(5, 5, 4, 2))
  bp <- barplot(
    b_mat,
    horiz = TRUE,
    xlim = c(0, 100),
    col = c("#2e86c1", "#85c1e9", "#f4d03f", "#e74c3c"),
    xlab = "Percentage of BUSCOs (brassicales_odb10, n = 4,596)",
    main = "Annotation Completeness Assessment (BUSCO v5.4.2)",
    las = 1,
    cex.names = 1.0,
    cex.lab = 1.1
  )
  legend(
    "bottom",
    inset = c(0, -0.28),
    xpd = TRUE,
    horiz = TRUE,
    legend = c(
      sprintf("Single-copy (S: %.1f%% / %.1f%%)", b_mat["Single", 1], b_mat["Single", 2]),
      sprintf("Duplicated (D: %.1f%% / %.1f%%)", b_mat["Duplicated", 1], b_mat["Duplicated", 2]),
      sprintf("Fragmented (F: %.1f%% / %.1f%%)", b_mat["Fragmented", 1], b_mat["Fragmented", 2]),
      sprintf("Missing (M: %.1f%% / %.1f%%)", b_mat["Missing", 1], b_mat["Missing", 2])
    ),
    fill = c("#2e86c1", "#85c1e9", "#f4d03f", "#e74c3c"),
    bty = "n",
    cex = 0.78
  )
}

pdf(file.path(out_dir, "BUSCO_completeness.pdf"), width = 8.5, height = 4.5)
plot_busco()
dev.off()

png(file.path(out_dir, "BUSCO_completeness.png"), width = 2550, height = 1350, res = 300)
plot_busco()
dev.off()
