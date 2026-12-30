# =============================================================================
# 01a_limma_deg_from_RDS.R
# Reproduces exact DEG tables used in the manuscript
# =============================================================================

RDS_DIR <- "D:/Microbiome_GBA_Project/results"
OUT_DIR <- "D:/Microbiome_GBA_Project/results_revised/github/results/DEG"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- GSE122063 (AD; probe-level) ---
deg_ad <- read.csv(file.path(RDS_DIR, "DEG/GSE122063_AD_vs_Control_DEG.csv"))
dep_ad <- deg_ad[abs(deg_ad$logFC) > 0.5 & deg_ad$adj.P.Val < 0.05, ]
cat("GSE122063 probe-level DEPs:", nrow(dep_ad), "\n")

ad_rds <- readRDS(file.path(RDS_DIR, "GSEA/GSE122063_GSEA.rds"))
ad_map <- ad_rds$top_annot[, c("probe", "symbol")]
dep_ad_syms <- ad_map$symbol[match(dep_ad$X, ad_map$probe)]
cat("GSE122063 unique gene symbols:", length(unique(dep_ad_syms[!is.na(dep_ad_syms)])), "\n")

write.csv(deg_ad, file.path(OUT_DIR, "GSE122063_DEP_all.csv"), row.names = FALSE)
write.csv(dep_ad, file.path(OUT_DIR, "GSE122063_DEP_significant.csv"), row.names = FALSE)
write.csv(ad_rds$top_sym, file.path(OUT_DIR, "GSE122063_gene_level_all.csv"), row.names = FALSE)

# --- GSE161355 (T2DM; gene-level) ---
dm_rds <- readRDS(file.path(RDS_DIR, "GSEA/GSE161355_GSEA.rds"))
strict_dm <- dm_rds$top_sym[abs(dm_rds$top_sym$logFC) > 0.5 & dm_rds$top_sym$adj.P.Val < 0.05, ]
nominal_dm <- dm_rds$top_sym[dm_rds$top_sym$P.Value < 0.05 & abs(dm_rds$top_sym$logFC) > 0.5, ]
top_up   <- dm_rds$top_sym[order(-dm_rds$top_sym$t), ][1:500, ]
top_down <- dm_rds$top_sym[order( dm_rds$top_sym$t), ][1:500, ]
explor_dm <- unique(rbind(nominal_dm, top_up, top_down))
cat("GSE161355 strict DEGs (gene-level):", nrow(strict_dm), "\n")
cat("GSE161355 exploratory (gene-level):", nrow(explor_dm), "\n")

write.csv(dm_rds$top_sym, file.path(OUT_DIR, "GSE161355_gene_level_all.csv"), row.names = FALSE)
write.csv(explor_dm,      file.path(OUT_DIR, "GSE161355_ranked_exploratory_1322.csv"), row.names = FALSE)

# --- GSE5281 (validation; probe-level) ---
val <- readRDS(file.path(RDS_DIR, "validation_GSE5281/GSE5281_validation_log2.rds"))
dep_val <- val$deg[abs(val$deg$logFC) > 0.5 & val$deg$adj.P.Val < 0.05, ]
cat("GSE5281 probe-level DEPs:", nrow(dep_val), "\n")

val_map <- val$top_sym[, c("probe", "symbol")]
dep_val_probes <- rownames(val$deg)[abs(val$deg$logFC) > 0.5 & val$deg$adj.P.Val < 0.05]
dep_val_syms <- val_map$symbol[match(dep_val_probes, val_map$probe)]
cat("GSE5281 unique gene symbols:", length(unique(dep_val_syms[!is.na(dep_val_syms)])), "\n")

write.csv(val$deg, file.path(OUT_DIR, "GSE5281_DEP_all.csv"), row.names = FALSE)
write.csv(dep_val, file.path(OUT_DIR, "GSE5281_DEP_significant.csv"), row.names = FALSE)
write.csv(val$top_sym, file.path(OUT_DIR, "GSE5281_gene_level_all.csv"), row.names = FALSE)

cat("\nDONE: 01a_limma_deg_from_RDS.R\n")
