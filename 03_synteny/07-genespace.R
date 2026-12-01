# GENESPACE synteny and pangenome with TAIR10 as reference genome. Output: pangenome_matrix.rds.
library(GENESPACE)
library(data.table)

# Prevent OpenMP/data.table thread contention inside mclapply forks
setDTthreads(1)

args <- commandArgs(trailingOnly = TRUE)
wd <- "/data/users/gmaringarcia/assembly_annotation_course/gene_annotation/output/comparisons/GENESPACE"
path2mcscanx <- args[1]

gpar <- init_genespace(
  wd = wd,
  path2mcscanx = path2mcscanx,
  nCores = 20,
  verbose = TRUE
)

out <- run_genespace(gpar, overwrite = FALSE)

pangenome <- query_pangenes(
  out,
  bed = NULL,
  refGenome = "TAIR10",
  transform = TRUE,
  showArrayMem = TRUE,
  showNSOrtho = TRUE,
  maxMem2Show = Inf
)

saveRDS(pangenome, file = file.path(wd, "pangenome_matrix.rds"))
