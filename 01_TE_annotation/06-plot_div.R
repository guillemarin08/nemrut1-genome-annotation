# TE divergence landscape in Mbp from the RepeatMasker landscape table (Helitrons removed).
library(reshape2)
# library(hrbrthemes)
library(tidyverse)
library(data.table)

# get data from parameter
data <- "output/EDTA/assembly.fasta.mod.EDTA.anno/assembly.fasta.mod.EDTA.RM.nonzero.out.landscape.Div.Rname.tab"

rep_table <- fread(data, header = FALSE, sep = "\t")

colnames(rep_table) <- c("Rname", "Rclass", "Rfam", 1:50)
rep_table <- rep_table %>% filter(Rfam != "unknown")
rep_table$fam <- paste(rep_table$Rclass, rep_table$Rfam, sep = "/")

rep_table.m <- melt(rep_table)

# Arrange the data so that they are in the following order:
rep_table.m$fam <- factor(rep_table.m$fam, levels = c(
  "LTR/Copia", "LTR/Gypsy", "DNA/DTA", "DNA/DTC", "DNA/DTH", "DNA/DTM", "DNA/DTT", "DNA/Helitron",
  "MITE/DTA", "MITE/DTC", "MITE/DTH", "MITE/DTM"
))

rep_table.m$distance <- as.numeric(rep_table.m$variable) / 100

# Calculate using the substitution rate and the formula provided in the tutorial
rep_table.m$age <- (rep_table.m$distance) / (2 * 8.22e-9)

# remove helitrons as EDTA is not able to annotate them properly
rep_table.m <- rep_table.m %>% filter(fam != "DNA/Helitron")

ggplot(rep_table.m, aes(fill = fam, x = distance, weight = value / 1000000)) +
  geom_bar() +
  cowplot::theme_cowplot() +
  scale_fill_brewer(palette = "Paired") +
  xlab("Distance") +
  ylab("Sequence (Mbp)") +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, size = 9, hjust = 1), plot.title = element_text(hjust = 0.5))

ggsave(filename = "output/EDTA/assembly.fasta.mod.EDTA.anno/plots/output.pdf", width = 10, height = 5, useDingbats = F)

# Why is it important to have this plot in Mbp instead of counts?
# Hint:
# Consider a scenario where there is a lot of small fragments of TEs due to nested insertions and deletions.
# How would that affect the plot if you used counts instead of Mbp?