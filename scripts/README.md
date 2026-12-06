# Scripts

Run in order (or `bash run_all.sh`). Each step reads from `../data` and writes to `../data` (derived tables) or `../results`.

| Step | Script | Does |
|---|---|---|
| 01 | `01_fetch_variants.py` | ClinVar and gnomAD r4 missense variants for each gene; adds rows to `data/data_manifest.tsv` |
| 02 | `02_annotate_vep.py` | Protein position and amino-acid change on the canonical transcript (Ensembl VEP) |
| 03 | `03_residue_features.py` | AlphaFold pLDDT, sequence disorder score, weak-linkage label, domains, regional constraint |
| 04 | `04_tests.py` | Fisher tests, logistic regression, clustering permutation, weak-linkage AUC, sensitivity analyses |
| 05 | `05_figures.py` | Lollipop plots, forest plot; file names follow manuscript numbering |

Scripts are added as each step is written.
