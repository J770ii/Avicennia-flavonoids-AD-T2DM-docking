# Shared Inflammatory Signatures in AD and T2DM: Analysis Scripts and Derived Tables

Repository supporting the manuscript:

**Shared Inflammatory Signatures in Alzheimer's Disease and Type 2 Diabetes: Transcriptomic Analysis and Molecular Docking of *Avicennia marina* Flavonoids**

Authors: Jalal Shegofte, Raheleh Rahbarian
Manuscript ID: JPCM-2612-1413

## Repository structure

- `scripts/` — R scripts for differential expression, Hallmark GSEA, enzyme extraction, and docking summaries
- `metadata/` — sample metadata and preprocessing notes
- `results/DEG/` — differential expression outputs (exact data used in the manuscript)
- `results/DEG_raw/` — differential expression outputs from raw GEO (methodology; sample counts may differ slightly)
- `results/GSEA/` — Hallmark GSEA outputs and shared leading-edge gene set
- `results/enzyme/` — GO:0003824 enzyme annotation and intersection tables
- `results/docking/` — docking score matrices and summary tables
- `results/validation/` — validation of the 33 shared leading-edge genes in GSE5281

## Data sources

- **GSE122063** (human brain AD; GPL16699)
- **GSE161355** (T2DM; GPL570)
- **GSE5281** (independent AD; GPL570)

Normalized expression matrices are available from the corresponding GEO accession pages. Redistribution of the normalized matrices was not permitted by the original data providers; all derived tables are provided here.

MSigDB Hallmark GMT: `results/GSEA/Human_Hallmark_MSigdb_November_01_2026_symbol.gmt`

## Software versions

See `sessionInfo.txt`.

## Reproducibility

1. Download GSE122063, GSE161355, and GSE5281 from NCBI GEO (series matrix and GPL annotation files).
2. Adjust the `DATA_DIR` / `RDS_DIR` variables at the top of each script to your local path.
3. Run scripts in order:
   - `scripts/01a_limma_deg_from_RDS.R` — exact DEG tables used in the manuscript (from processed RDS)
   - `scripts/01b_limma_deg_from_raw.R` — full pipeline from raw GEO (methodology)
   - `scripts/02_gsea_hallmark.R` — Hallmark GSEA and shared leading-edge gene intersection
   - `scripts/03_enzyme_extraction.R` — GO:0003824 enzyme annotation
   - `scripts/04_docking_summary.R` — docking score matrices and summary tables

## Predefined biological scope for GSEA

The GSEA analysis was restricted a priori to seven Hallmark pathways related to inflammation, redox homeostasis, and metabolism (TNFα signaling via NF-κB, inflammatory response, ROS pathway, apoptosis, PI3K-AKT-mTOR, IL6-JAK-STAT3, oxidative phosphorylation). Full Hallmark results (all 50 pathways) and sensitivity table S7 (all shared pathways, including HALLMARK_MITOTIC_SPINDLE outside the predefined scope) are provided.

## Annotation note on CCL2

CCL2 mapped to GO:0003824 only via ancestor traversal through GO:0004672 (protein kinase activity, TAS legacy evidence) and is primarily a chemokine (GO:0008009); it was not treated as a catalytic docking target.

## License

MIT License (see LICENSE)

## Contact

Jalal Shegofte — Shegoftejalal@gmail.com
Department of Biology, Faculty of Basic Science, University of Sistan and Baluchestan, Zahedan, Iran.

## Update (final revision)

- CDK5 x Q3Glc updated to **-8.6 kcal/mol** (final repeated CB-Dock3 run; see Methods).
- Q3Glc = isoquercitrin (quercetin-3-O-glucoside, CID 5280804).
- Table_Overall and Table_Summary recomputed accordingly.
- Figure S3 regenerated with CDK5 Delta = -0.4 kcal/mol.
