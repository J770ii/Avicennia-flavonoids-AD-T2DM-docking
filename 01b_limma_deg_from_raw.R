# =============================================================================
# 01b_limma_deg_from_raw.R
# Full differential expression pipeline from raw GEO series matrices
# =============================================================================
# NOTE: this script demonstrates the full methodology starting from raw GEO
# data. The exact sample subsets used in the manuscript were determined by
# the original analysis pipeline; running from raw may yield slightly
# different sample counts (e.g., 50 instead of 46 for GSE122063). The exact
# tables used in the paper are reproduced by 01a_limma_deg_from_RDS.R.
# =============================================================================

DATA_DIR <- "D:/Microbiome_GBA_Project/data/GEO"
OUT_DIR  <- "D:/Microbiome_GBA_Project/results_revised/github/results/DEG_raw"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
})

# =============================================================================
# GSE122063 (AD; GPL16699)
# =============================================================================
gse_ad <- getGEO(filename = file.path(DATA_DIR, "GSE122063_series_matrix.txt.gz"),
                 getGPL = FALSE)
expr_ad  <- exprs(gse_ad)
pheno_ad <- pData(gse_ad)

keep_dx     <- pheno_ad$`patient diagnosis:ch1` %in% c("Alzheimer's disease", "Control")
keep_region <- pheno_ad$`brain region:ch1` %in% c("frontal cortex", "temporal cortex")
keep_ad     <- keep_dx & keep_region
pheno_ad    <- pheno_ad[keep_ad, ]
expr_ad     <- expr_ad[, keep_ad]

# Average technical replicates: transpose -> avereps -> transpose back
pheno_ad$.block <- paste(pheno_ad$`subject id:ch1`, pheno_ad$`brain region:ch1`, sep = "_")
expr_ad_t <- t(expr_ad)
expr_ad_t <- avereps(expr_ad_t, ID = pheno_ad$.block)
expr_ad   <- t(expr_ad_t)
pheno_ad  <- pheno_ad[match(colnames(expr_ad), pheno_ad$.block), ]

diagnosis_ad <- factor(pheno_ad$`patient diagnosis:ch1`,
                       levels = c("Control", "Alzheimer's disease"))
region_ad    <- factor(pheno_ad$`brain region:ch1`)
sex_ad       <- factor(pheno_ad$`Sex:ch1`)
design_ad    <- model.matrix(~ diagnosis_ad + region_ad + sex_ad)

corfit_ad <- duplicateCorrelation(expr_ad, design_ad, block = pheno_ad$`subject id:ch1`)
fit_ad <- lmFit(expr_ad, design_ad, block = pheno_ad$`subject id:ch1`,
                correlation = corfit_ad$consensus.correlation)
fit_ad <- eBayes(fit_ad)
coef_ad <- grep("diagnosis_adAlzheimer", colnames(design_ad), value = TRUE)
tt_ad <- topTable(fit_ad, coef = coef_ad, number = Inf, sort.by = "none")
tt_ad$adj.P.Val <- p.adjust(tt_ad$P.Value, method = "BH")
cat("GSE122063 DEPs (raw):", sum(abs(tt_ad$logFC) > 0.5 & tt_ad$adj.P.Val < 0.05), "\n")
write.csv(tt_ad, file.path(OUT_DIR, "GSE122063_DEP_all_raw.csv"), row.names = FALSE)

# =============================================================================
# GSE161355 (T2DM; GPL570)
# =============================================================================
gse_dm <- getGEO(filename = file.path(DATA_DIR, "GSE161355_series_matrix.txt.gz"),
                 getGPL = FALSE)
expr_dm  <- exprs(gse_dm)
pheno_dm <- pData(gse_dm)

src <- pheno_dm$source_name_ch1
group_dm <- factor(sub(" .*", "", src), levels = c("Control", "Diabetic"))
cell_dm  <- factor(sub("^[^ ]+ ", "", src))
levels(cell_dm) <- sub("s$", "", levels(cell_dm))

design_dm <- model.matrix(~ group_dm + cell_dm)
fit_dm <- eBayes(lmFit(expr_dm, design_dm))
coef_dm <- grep("group_dmDiabetic", colnames(design_dm), value = TRUE)
tt_dm <- topTable(fit_dm, coef = coef_dm, number = Inf, sort.by = "none")
tt_dm$adj.P.Val <- p.adjust(tt_dm$P.Value, method = "BH")
cat("GSE161355 strict DEPs (raw):",
    sum(abs(tt_dm$logFC) > 0.5 & tt_dm$adj.P.Val < 0.05), "\n")
write.csv(tt_dm, file.path(OUT_DIR, "GSE161355_DEP_all_raw.csv"), row.names = FALSE)

# =============================================================================
# GSE5281 (validation; GPL570)
# =============================================================================
gse_val <- getGEO(filename = file.path(DATA_DIR, "GSE5281_series_matrix.txt.gz"),
                  getGPL = FALSE)
expr_val  <- exprs(gse_val)
pheno_val <- pData(gse_val)
if (max(expr_val, na.rm = TRUE) > 50) expr_val <- log2(expr_val + 1)

dx <- pheno_val$`Disease State:ch1`
rg <- pheno_val$`Organ Region:ch1`
keep_val <- dx %in% c("Alzheimer's Disease", "normal") &
            rg %in% c("Entorhinal Cortex", "hippocampus")
pheno_val <- pheno_val[keep_val, ]
expr_val  <- expr_val[, keep_val]

diagnosis_val <- factor(pheno_val$`Disease State:ch1`)
region_val    <- factor(pheno_val$`Organ Region:ch1`)
sex_val       <- factor(pheno_val$`Sex:ch1`)
design_val <- model.matrix(~ diagnosis_val + region_val + sex_val)

fit_val <- eBayes(lmFit(expr_val, design_val))
coef_val <- grep("diagnosis_val", colnames(design_val), value = TRUE)[1]
tt_val <- topTable(fit_val, coef = coef_val, number = Inf, sort.by = "none")
tt_val$adj.P.Val <- p.adjust(tt_val$P.Value, method = "BH")
cat("GSE5281 DEPs (raw):",
    sum(abs(tt_val$logFC) > 0.5 & tt_val$adj.P.Val < 0.05), "\n")
write.csv(tt_val, file.path(OUT_DIR, "GSE5281_DEP_all_raw.csv"), row.names = FALSE)

cat("\nDONE: 01b_limma_deg_from_raw.R\n")
