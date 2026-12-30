# =============================================================================
# 03_enzyme_extraction.R
# GO:0003824 (catalytic activity) enzyme extraction
# =============================================================================

GSEA_DIR <- "D:/Microbiome_GBA_Project/results_revised/github/results/GSEA"
OUT_DIR  <- "D:/Microbiome_GBA_Project/results_revised/github/results/enzyme"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

shared_genes <- read.csv(file.path(GSEA_DIR, "Table2_33genes_AD_DM_final.csv"))$gene
cat("Shared leading-edge genes:", length(shared_genes), "\n")

# Use GOALL (includes ancestor terms such as GO:0003824 for specific enzymes)
go_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = shared_genes,
  keytype = "SYMBOL",
  columns = c("GOALL", "ONTOLOGYALL")
)
go_cat <- go_map[go_map$GOALL == "GO:0003824" & !is.na(go_map$GOALL), ]
cat("Genes with GO:0003824 (GOALL) annotation:", length(unique(go_cat$SYMBOL)), "\n")
print(unique(go_cat$SYMBOL))

write.csv(go_cat[, c("SYMBOL", "GOALL", "ONTOLOGYALL")],
          file.path(OUT_DIR, "GO_0003824_annotation.csv"), row.names = FALSE)

# Phase-2 candidates
phase2_candidates <- c("GSK3B", "HMOX1", "CDK5", "MAP2K3")

# Enzyme summary table
all_genes <- unique(c(shared_genes, phase2_candidates))
enz_summary <- data.frame(
  gene         = all_genes,
  in_33_shared = all_genes %in% shared_genes,
  phase2       = all_genes %in% phase2_candidates,
  GO_catalytic = all_genes %in% go_cat$SYMBOL
)
write.csv(enz_summary, file.path(OUT_DIR, "Table_S4_enzyme_extraction.csv"), row.names = FALSE)

cat("\nDONE: 03_enzyme_extraction.R\n")
