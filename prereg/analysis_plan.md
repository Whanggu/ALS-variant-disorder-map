# Analysis plan (pre-registration draft)

Study: Protein disorder and the location of pathogenic missense variants in ALS genes
Author: Jong Seok Bae
Version: 1.0 (frozen 2026-12-06 as git tag `prereg-v1` in the project repository, before step 4 (main tests) was run). An OSF or Zenodo copy of this same file may be added later.

Status of data at the time of freezing: the variant tables (steps 01-02) and per-residue features (step 03) have been built. What has been looked at: variant counts per gene and ClinVar class (data/variant_counts.tsv), quality checks (reference residues, sequence identity), and the number of residues per pLDDT class and per disorder label in each protein (data/qc_report.txt). No variant has been cross-tabulated against pLDDT, disorder or domain, and no test in section 7 or 8 has been run.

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

Variant sets (fixed by scripts 01-02): missense on the MANE Select transcript as called by Ensembl VEP, single-residue changes only. Cases: ClinVar P/LP (Pathogenic, Likely pathogenic, Pathogenic/Likely pathogenic, not conflicting). Population: gnomAD r4 variants with AC > 0 in at least one PASS data type (exomes or genomes), excluding variants that are ClinVar P/LP. The unit of analysis is the variant; several variants can fall on the same residue.

Definitions used in the tests (fixed by script 03):

- pLDDT from AlphaFold DB v6 model of the UniProt canonical sequence (identical to the MANE protein for all four genes).
- IUPred3 long-disorder score (web API); disordered if > 0.5.
- GlobPlot "weak linkage" = GlobPlot 2.3 disorder segments, recomputed with a Python 3 port of GlobPipe.py (Russell/Linding scale, web-server settings: smoothing frame 10, DIS join 4, DIS peak 5, DOM join 15, DOM peak 74). The original external Savitzky-Golay binary's polynomial order is not recorded; order 4 is primary and order 2 is a sensitivity analysis.
- Domain: residue inside any Pfam domain (InterPro API). Binding site: UniProt Binding site or Active site residue.

- pLDDT class: < 50 disordered, 50-70 low, >= 70 ordered
- Sequence disorder score (IUPred-type); GlobPlot-style "weak linkage" label reproduced where possible
- Domain membership (SOD1 Cu/Zn site; TDP-43 RRM1/2 and C-terminal domain; FUS LCD, RGG, RRM, ZnF, PY-NLS; VCP N, D1, D2)
- gnomAD regional missense constraint where available

## 7. Primary analyses

Amendment before freezing (SOD1): all 154 SOD1 residues have pLDDT >= 70, so the ordered vs not-ordered Fisher test (7.1) cannot be estimated for SOD1. For SOD1 the primary test is the logistic regression on continuous pLDDT (7.2), with Pfam-domain and binding-site membership as additional features; a Fisher test of binding-site membership (P/LP vs population) is reported for SOD1 as a secondary test. The Bonferroni correction for 7.1 stays at 4 genes.

Model specification: per gene, logit(P/LP) = pLDDT/10 + Pfam domain (domain term dropped where all variants fall in a domain). Pooled: logit(P/LP) = gene + pLDDT/10 + gene x pLDDT/10 + Pfam domain; the gene x pLDDT interaction is tested with a likelihood-ratio test. Clustering (7.3) permutes the P/LP label among all case + population variants of the gene. The weak-linkage AUC (7.4) treats the binary label as a predictor of P/LP (AUC = (sensitivity + specificity)/2); the IUPred3 score and 100 - pLDDT are reported as continuous comparators.

Hotspots (descriptive): sliding 15-residue windows; a window is a hotspot if its P/LP count is at least 3 and the one-sided binomial test of P/LP among the variants in the window, against the gene's overall P/LP fraction, has p < 0.01. Sensitivity analysis c repeats 7.1, 7.2 and 7.4 with VUS in place of P/LP as the case set.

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
d. gnomAD non-neuro subset as population reference (to limit ALS carriers). gnomAD r4 has no non-neuro subset; this requires the v2.1 non_neuro (GRCh37) data and is deferred.
e. Curated ALS variants (ALSoD) as an additional case set, if licensing allows

## 9. Outputs

- Per-gene variant tables (Online Resources)
- Lollipop plot per gene (P/LP above axis, population below) over pLDDT track and domain map
- Forest plot of odds ratios across genes
- Hotspot table; AUC table for the weak-linkage label

## 10. Deviations

Changes made before freezing (version 0.1 to 1.0, 2026-12-06): SOD1 primary test (section 7 amendment); explicit variant-set, feature and model definitions (sections 6 and 7); note that sensitivity analysis d needs gnomAD v2.1.

Any change to this plan after it is frozen will be listed here with the date and reason, and reported in the manuscript.

### Deviations after freezing

1. 2026-12-06 (after the first run of step 4). Analysis 7.2 per-gene logistic regression: the maximum-likelihood fit failed for two genes. In SOD1 the model is quasi-separated (all residues have pLDDT 70-99 and P/LP variants cluster at the top of that range; OR per 10 pLDDT units of the order 10^6-10^7). In FUS the fit did not converge because no P/LP variant falls in a Pfam domain (complete separation on that term). Change: the per-gene models of 7.2 are refitted with Firth's penalized-likelihood logistic regression (same terms), with profile penalized-likelihood 95% CIs and penalized likelihood-ratio p-values. Firth estimates are reported as primary for SOD1 and FUS; for TARDBP and VCP, where maximum likelihood converged, the ML estimates stay primary and Firth estimates are reported alongside for comparison. The pooled model and all other analyses are unchanged. Reason: separation makes the ML estimates and Wald intervals invalid; Firth's method gives finite, less biased estimates under separation. Decided after the step 4 results had been seen, and to be reported as a deviation in the manuscript.
   Note added after the Firth fit (2026-12-06): Firth and ML agree for SOD1 (coefficient about 1.5 per pLDDT unit); the extreme OR per 10 units reflects that SOD1 variant sites span only pLDDT 84-99, so the SOD1 estimate is also reported per 1 pLDDT unit (an exact rescaling, OR_1 = OR_10^(1/10)).
