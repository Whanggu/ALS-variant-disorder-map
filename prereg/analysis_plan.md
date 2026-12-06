# Analysis plan (pre-registration draft)

Study: Protein disorder and the location of pathogenic missense variants in ALS genes
Author: Jong Seok Bae
Version: 0.1 (draft, 2026-12-06). To be frozen and time-stamped on OSF or Zenodo before step 4 (main tests) is run.

Status of data at the time of writing: only gene-level feasibility counts (ClinVar class counts and gnomAD constraint per gene) have been looked at. No variant-level position, disorder or structure data have been analysed.

## 1. Background

Wiwanitkit's physiological genomics papers (FHM genes, J Neurol Sci 2009; estrogen receptor, Taiwan J Obstet Gynecol 2009) used GlobPlot to call disordered "weak linkage" segments and read them as mutation-prone or mutation-resistant positions. These predictions were not tested against observed variants. ClinVar, gnomAD and AlphaFold now allow that test.

## 2. Question

In ALS genes, does protein disorder predict where pathogenic missense variants occur, relative to missense variants tolerated in the population?

## 3. Hypotheses

- H1 (gene-dependent): in SOD1 and VCP, pathogenic missense variants are enriched in ordered regions (high AlphaFold pLDDT).
- H2 (counter-example): in TARDBP and FUS, pathogenic missense variants are enriched in the disordered low-complexity domains (TDP-43 C-terminal glycine-rich domain; FUS C-terminal NLS and low-complexity domain).
- H3: a single sequence-level rule (disorder = weak linkage) does not describe both groups.

## 4. Genes

Core: SOD1, TARDBP, FUS, VCP. Possible extension (reported as exploratory): OPTN, TBK1, UBQLN2, MATR3, PFN1, KIF5A.

## 5. Data

| Layer | Source |
|---|---|
| Pathogenic missense (cases) | ClinVar P/LP, via gnomAD's copy, release 2026-10-11 |
| Population missense (reference) | gnomAD r4 exomes and genomes, AC > 0, PASS |
| Constraint | gnomAD r4 gene and regional missense constraint |
| Structure / disorder | AlphaFold DB pLDDT per residue; IUPred-type sequence disorder score; UniProt / InterPro domains |
| Annotation | Ensembl VEP, canonical transcript |

Variants that are themselves P/LP are removed from the population set. VUS and conflicting variants are kept aside (used only in sensitivity analysis 8c).

## 6. Residue features

- pLDDT class: < 50 disordered, 50-70 low, >= 70 ordered
- Sequence disorder score (IUPred-type); GlobPlot-style "weak linkage" label reproduced where possible
- Domain membership (SOD1 Cu/Zn site; TDP-43 RRM1/2 and C-terminal domain; FUS LCD, RGG, RRM, ZnF, PY-NLS; VCP N, D1, D2)
- gnomAD regional missense constraint where available

## 7. Primary analyses

1. Fisher's exact test, P/LP vs population, ordered (pLDDT >= 70) vs not, per gene. Odds ratio with 95% CI.
2. Logistic regression of P/LP status on pLDDT (continuous) and domain, per gene and pooled with gene as covariate.
3. Clustering: mean nearest-neighbour distance of P/LP vs population variants along the sequence, permutation test with 10,000 permutations; hotspots located.
4. Direct test of the old prediction: sensitivity, specificity and AUC of the GlobPlot-type "weak linkage" label for P/LP vs population variants.

Expected direction under H1/H2: OR for "ordered" > 1 in SOD1 and VCP, < 1 in TARDBP and FUS. H3 is supported if the gene x pLDDT interaction in the pooled model is significant and the weak-linkage AUC is near 0.5 when pooled.

Significance: two-sided alpha 0.05; primary per-gene Fisher tests Bonferroni-corrected for 4 genes. TARDBP and FUS have about 24 P/LP variants each; their estimates are reported with CIs and interpreted with the pooled model.

## 8. Sensitivity analyses

a. ClinVar review status >= 1 gold star only
b. gnomAD allele frequency < 1e-4 only
c. VUS as a third class
d. gnomAD non-neuro subset as population reference (to limit ALS carriers)
e. Curated ALS variants (ALSoD) as an additional case set, if licensing allows

## 9. Outputs

- Per-gene variant tables (Online Resources)
- Lollipop plot per gene (P/LP above axis, population below) over pLDDT track and domain map
- Forest plot of odds ratios across genes
- Hotspot table; AUC table for the weak-linkage label

## 10. Deviations

Any change to this plan after it is frozen will be listed here with the date and reason, and reported in the manuscript.
