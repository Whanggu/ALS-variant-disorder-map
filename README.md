# Protein disorder and the location of pathogenic missense variants in ALS genes

Working title: *Where do disease-causing missense variants fall in ALS genes? Testing predicted protein disorder against ClinVar and gnomAD.*

Author: Jong Seok Bae (Department of Neurology, Kangdong Sacred Heart Hospital, Hallym University)

Status: manuscript in preparation for the Journal of the Neurological Sciences. The analysis plan is in `prereg/analysis_plan.md`; it was frozen as git tag `prereg-v1` before the main tests were run. Version 0.1.0 is archived at Zenodo: [doi:10.5281/zenodo.24884170](https://doi.org/10.5281/zenodo.24884170).

## Question

In ALS genes (SOD1, TARDBP, FUS, VCP), does predicted protein disorder (AlphaFold pLDDT, IUPred-type scores, GlobPlot-style "weak linkage") predict where pathogenic missense variants (ClinVar P/LP) occur, relative to missense variants tolerated in the population (gnomAD r4)?

## Layout

| Path | Contents | In git |
|---|---|---|
| `prereg/` | Analysis plan, frozen before the main tests | yes |
| `data/raw/` | Downloads from gnomAD, ClinVar, AlphaFold DB, UniProt/InterPro, VEP output | no (see `data/data_manifest.tsv`) |
| `data/` | Small derived tables (per-gene variant tables, per-residue features) | yes, if source licences allow |
| `data/data_manifest.tsv` | Source, release/version, download date, URL, SHA-256 for every input file | yes |
| `scripts/` | Numbered analysis steps (see `scripts/README.md`) | yes |
| `results/` | Tables and figures written by the scripts | no (regenerated) |
| `manuscript/` | Drafts | no |
| `Sub_<journal>/` | Submission files, created at submission | no |

## Reproduce

```
pip install -r requirements.txt
bash scripts/run_all.sh
```

Every Online Resource and figure in the manuscript is written by `scripts/run_all.sh`; file names match the manuscript numbering.

## Data sources

Input data are public and are cited, not redistributed, unless their licence allows it:

- ClinVar (via gnomAD's copy, release 2026-10-11): pathogenic / likely pathogenic missense variants
- gnomAD r4 exomes and genomes: population missense variants, gene and regional missense constraint
- AlphaFold Protein Structure Database: per-residue pLDDT
- UniProt and InterPro: domain annotation
- Ensembl VEP: protein position and amino-acid change on the canonical transcript

ClinVar classifications are not for clinical use.

## Citation

See `CITATION.cff`. Zenodo DOI for v0.1.0: [10.5281/zenodo.24884170](https://doi.org/10.5281/zenodo.24884170).

## Licence

Code: MIT (see `LICENSE`). Derived data tables: licence to be set once source terms are checked.
