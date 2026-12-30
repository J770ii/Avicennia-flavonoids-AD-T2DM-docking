# =============================================================================
# 02_gsea_hallmark.R
# Hallmark GSEA with predefined inflammatory/redox/metabolic pathway set
# =============================================================================

RDS_DIR <- "D:/Microbiome_GBA_Project/results"
OUT_DIR <- "D:/Microbiome_GBA_Project/results_revised/github/results/GSEA"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Predefined biological scope (7 pathways related to inflammation, redox,
#     and metabolism; used in the original analysis) ---
FOCUS_PATHWAYS <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION"
)

ad <- readRDS(file.path(RDS_DIR, "GSEA/GSE122063_GSEA.rds"))
dm <- readRDS(file.path(RDS_DIR, "GSEA/GSE161355_GSEA.rds"))
res_ad <- ad$res
res_dm <- dm$res

# --- Focus subset ---
res_ad_focus <- res_ad[res_ad$pathway %in% FOCUS_PATHWAYS, ]
res_dm_focus <- res_dm[res_dm$pathway %in% FOCUS_PATHWAYS, ]

cat("GSE122063 (all 50):", nrow(res_ad), "| (focus 7):", nrow(res_ad_focus), "\n")
cat("GSE161355 (all 50):", nrow(res_dm), "| (focus 7):", nrow(res_dm_focus), "\n")

# --- Shared pathways within focus set ---
ad_sig <- res_ad_focus[res_ad_focus$padj < 0.05, ]
dm_sig <- res_dm_focus[res_dm_focus$padj < 0.05, ]

shared <- merge(
  as.data.frame(ad_sig)[, c("pathway", "NES", "padj", "size")],
  as.data.frame(dm_sig)[, c("pathway", "NES", "padj", "size")],
  by = "pathway", suffixes = c("_AD", "_DM")
)
shared <- shared[sign(shared$NES_AD) == sign(shared$NES_DM), ]
shared <- shared[order(shared$NES_AD, decreasing = TRUE), ]
cat("\nShared pathways within focus set:", nrow(shared), "\n")
print(shared[, c("pathway", "NES_AD", "padj_AD", "NES_DM", "padj_DM")])
write.csv(shared, file.path(OUT_DIR, "Table1_shared_pathways_final.csv"), row.names = FALSE)

# --- Leading-edge genes per shared pathway ---
le_per_pathway <- list()
for (pw in shared$pathway) {
  le_ad <- unlist(res_ad[res_ad$pathway == pw, ]$leadingEdge)
  le_dm <- unlist(res_dm[res_dm$pathway == pw, ]$leadingEdge)
  inter <- intersect(le_ad, le_dm)
  le_per_pathway[[pw]] <- inter
  cat(sprintf("  %s: |LE_AD|=%d, |LE_DM|=%d, |intersect|=%d\n",
              pw, length(le_ad), length(le_dm), length(inter)))
}

shared_genes <- sort(unique(unlist(le_per_pathway)))
cat("\nShared leading-edge genes (combined):", length(shared_genes), "\n")
write.csv(data.frame(gene = shared_genes),
          file.path(OUT_DIR, "Table2_33genes_AD_DM_final.csv"), row.names = FALSE)

# --- Full Hallmark results (all 50 pathways, for transparency) ---
write.csv(as.data.frame(res_ad)[, c("pathway", "pval", "padj", "ES", "NES", "size")],
          file.path(OUT_DIR, "full_hallmark_AD.csv"), row.names = FALSE)
write.csv(as.data.frame(res_dm)[, c("pathway", "pval", "padj", "ES", "NES", "size")],
          file.path(OUT_DIR, "full_hallmark_T2DM.csv"), row.names = FALSE)

# --- Sensitivity: all-50 shared pathways (for Supplementary transparency) ---
ad_all <- res_ad[res_ad$padj < 0.05, ]
dm_all <- res_dm[res_dm$padj < 0.05, ]
shared_all <- merge(
  as.data.frame(ad_all)[, c("pathway", "NES", "padj")],
  as.data.frame(dm_all)[, c("pathway", "NES", "padj")],
  by = "pathway", suffixes = c("_AD", "_DM")
)
shared_all <- shared_all[sign(shared_all$NES_AD) == sign(shared_all$NES_DM), ]
shared_all$in_focus_set <- shared_all$pathway %in% FOCUS_PATHWAYS
cat("\nAll-50 shared pathways (for transparency):", nrow(shared_all), "\n")
print(shared_all[, c("pathway", "in_focus_set", "NES_AD", "padj_AD", "NES_DM", "padj_DM")])
write.csv(shared_all, file.path(OUT_DIR, "Suppl_Table_S7_all_shared_pathways.csv"), row.names = FALSE)

cat("\nDONE: 02_gsea_hallmark.R\n")
