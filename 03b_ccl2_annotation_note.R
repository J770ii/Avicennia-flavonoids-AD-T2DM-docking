# =============================================================================
# 03b_ccl2_annotation_note.R
# Explicit annotation of CCL2 as non-canonical enzyme
# =============================================================================

cat("CCL2 primary GO molecular functions (from org.Hs.eg.db):\n")
library(org.Hs.eg.db)
library(AnnotationDbi)
go_ccl2 <- AnnotationDbi::select(org.Hs.eg.db, keys = "CCL2", keytype = "SYMBOL",
                                  columns = c("GO", "TERM"))
print(go_ccl2[!is.na(go_ccl2$GO), ])

cat("\nGO:0003824 appears in GOALL via ancestor traversal, not direct annotation.\n")
cat("CCL2 is primarily a chemokine (GO:0008009, GO:0048020).\n")
