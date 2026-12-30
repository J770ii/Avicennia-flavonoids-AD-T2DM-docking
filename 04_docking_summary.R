# =============================================================================
# 04_docking_summary.R
# Docking score matrices and summary tables
# =============================================================================

DOCK_DIR <- "D:/Microbiome_GBA_Project/results_revised/github/results/docking"
dir.create(DOCK_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Best Vina score per target-ligand (7 x 10 matrix) ---
# Source: CB-Dock3 Auto Blind Docking, best score per target-ligand pair
m <- read.csv(file.path(DOCK_DIR, "Table_Overall_Docking_BestScores_v2.csv"))

flavonoids <- c("Kaempferol.3.O.glucuronide", "Kaempferol.3.O.glucoside",
                "Quercetin", "Quercetin.3.O.glucoside", "Kaempferol")
drugs <- c("Donepezil", "Pioglitazone", "Ibuprofen", "Memantine", "Metformin")

scores <- as.matrix(m[, c(flavonoids, drugs)])
rownames(scores) <- m$Target

# --- Summary per target ---
summ <- data.frame(
  Target              = rownames(scores),
  Most_favorable_flavonoid = flavonoids[apply(scores[, flavonoids], 1, which.min)],
  Flavonoid_score     = apply(scores[, flavonoids], 1, min, na.rm = TRUE),
  Most_favorable_reference_drug = drugs[apply(scores[, drugs], 1, which.min)],
  Drug_score          = apply(scores[, drugs], 1, min, na.rm = TRUE)
)
summ$Delta <- summ$Flavonoid_score - summ$Drug_score
summ$Flavonoid_more_favorable_or_equal <- summ$Delta <= 0

cat("\n=== Summary per target ===\n")
print(summ)
cat("\nFlavonoid <= drug:", sum(summ$Flavonoid_more_favorable_or_equal), "/7\n")

write.csv(summ, file.path(DOCK_DIR, "Table_Summary_BestFlav_vs_BestDrug.csv"), row.names = FALSE)

# --- Sensitivity analysis at -6.5, -7.0, -7.5 ---
thresholds <- c(-6.5, -7.0, -7.5)
sens <- do.call(rbind, lapply(thresholds, function(t) {
  data.frame(
    Threshold = t,
    Target = rownames(scores),
    Flavonoid_pass = apply(scores[, flavonoids], 1, min, na.rm = TRUE) <= t,
    Drug_pass = apply(scores[, drugs], 1, min, na.rm = TRUE) <= t
  )
}))
write.csv(sens, file.path(DOCK_DIR, "Table_S6_sensitivity_thresholds.csv"), row.names = FALSE)

cat("\nDONE: 04_docking_summary.R\n")
