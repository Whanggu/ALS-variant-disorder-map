# Scripts

Run in order (or `bash run_all.sh`). Each step reads from `../data` and writes to `../data` (derived tables) or `../results`.

| Step | Script | Does |
|---|---|---|
| 01 | `01_fetch_variants.py` | ClinVar and gnomAD r4 missense variants for each gene; adds rows to `data/data_manifest.tsv` |
| 02 | `02_annotate_vep.py` | Protein position and amino-acid change on the canonical transcript (Ensembl VEP) |
| 03 | `03_residue_features.py` | AlphaFold pLDDT, sequence disorder score, weak-linkage label, domains, regional constraint |
| 04 | `04_tests.py` | Fisher tests, logistic regression, clustering permutation, weak-linkage AUC, sensitivity analyses |
| 05 | `05_figures.py` | Lollipop plots, forest plot; file names follow manuscript numbering |
| 06 | `06_posthoc_revision.py` | Post hoc robustness analyses requested in review (residue-level, clustered SEs, pooled Firth, leave-one-gene-out, within-gene AUC, ALS/MND-condition subset, window FWER, FUS without PY-NLS). Reads `data/clinvar_PLP_conditions.tsv` (ClinVar conditions via NCBI E-utilities esummary, 2026-12-06) |
| – | `_assemble_fig1.py` | Joins the four lollipop panels into Figure 1 (600 dpi) |

Scripts are added as each step is written.
