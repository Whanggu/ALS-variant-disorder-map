"""Step 04. Main tests and sensitivity analyses, as specified in prereg/analysis_plan.md v1.0
(git tag prereg-v1).

Input : data/clinvar_missense.tsv, data/gnomad_missense.tsv, data/residue_features.tsv
Output: results/analysis_dataset.tsv   one row per case or population variant, with features
        results/T1_fisher_ordered.tsv  7.1 (and SOD1 binding-site secondary test)
        results/T2_logistic.tsv        7.2 per gene; results/T2_pooled_lrt.tsv pooled model
        results/T2b_firth.tsv          7.2 per gene, Firth penalized likelihood (deviation 1)
        results/T3_clustering.tsv      7.3; results/T3_hotspots.tsv
        results/T4_auc.tsv             7.4 weak-linkage label, IUPred3, 100 - pLDDT
        results/S_sensitivity.tsv      8a-8c
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.metrics import roc_auc_score

from _common import DATA, GENES, ROOT
from _firth import firth

RES = ROOT / "results"
RES.mkdir(exist_ok=True)
SEED = 20261206
N_PERM = 10_000
N_BOOT = 2_000
GENE_ORDER = list(GENES)


# ---------------------------------------------------------------- data
def load(case_class: str = "P/LP", min_stars: int = 0, max_af: float | None = None) -> pd.DataFrame:
    cv = pd.read_csv(DATA / "clinvar_missense.tsv", sep="\t")
    gn = pd.read_csv(DATA / "gnomad_missense.tsv", sep="\t")
    rf = pd.read_csv(DATA / "residue_features.tsv", sep="\t", keep_default_na=False, na_values=[""])
    cv = cv[cv.single_aa_missense == True]  # noqa: E712
    cases = cv[(cv.clinvar_class == case_class) & (cv.gold_stars >= min_stars)]
    pop = gn[gn.in_population_set == True]  # noqa: E712
    if case_class != "P/LP":  # 8c: keep the case set out of the reference set
        pop = pop[~pop.variant_id.isin(cases.variant_id)]
    if max_af is not None:
        pop = pop[pop.joint_af < max_af]
    df = pd.concat([
        cases.assign(case=1)[["gene", "variant_id", "protein_pos", "ref_aa", "alt_aa", "aa_change", "case",
                              "gold_stars", "clinvar_class"]],
        pop.assign(case=0)[["gene", "variant_id", "protein_pos", "ref_aa", "alt_aa", "aa_change", "case", "joint_af"]],
    ], ignore_index=True)
    df["protein_pos"] = df.protein_pos.astype(int)
    rf = rf.rename(columns={"residue": "protein_pos"})
    df = df.merge(rf, on=["gene", "protein_pos"], how="left", validate="many_to_one")
    df["ordered"] = (df.plddt >= 70).astype(int)
    df["plddt10"] = df.plddt / 10
    df["disorder_af"] = 100 - df.plddt
    df["pfam_domain"] = df.pfam.notna().astype(int)
    df["binding_site"] = df.uniprot_binding_site.notna().astype(int)
    for c in ("globplot_weak_linkage", "globplot_weak_linkage_order2", "iupred3_disordered", "uniprot_disordered"):
        df[c] = df[c].astype(str).str.lower().eq("true").astype(int)
    df["gene"] = pd.Categorical(df.gene, GENE_ORDER)
    return df


# ---------------------------------------------------------------- 7.1
def fisher_row(d: pd.DataFrame, feature: str) -> dict:
    a = int(((d.case == 1) & (d[feature] == 1)).sum()); b = int(((d.case == 1) & (d[feature] == 0)).sum())
    c = int(((d.case == 0) & (d[feature] == 1)).sum()); e = int(((d.case == 0) & (d[feature] == 0)).sum())
    row = {"feature": feature, "case_with": a, "case_without": b, "pop_with": c, "pop_without": e}
    if min(a + b, c + e) == 0 or (a + c) == 0 or (b + e) == 0:
        row.update(OR=np.nan, CI_low=np.nan, CI_high=np.nan, p=np.nan, note="not estimable (feature constant)")
        return row
    _, p = stats.fisher_exact([[a, b], [c, e]])
    res = stats.contingency.odds_ratio([[a, b], [c, e]], kind="conditional")
    ci = res.confidence_interval(0.95)
    row.update(OR=res.statistic, CI_low=ci.low, CI_high=ci.high, p=p, note="")
    return row


def t1(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for g in GENE_ORDER:
        d = df[df.gene == g]
        r = fisher_row(d, "ordered")
        r.update(gene=g, test="7.1 ordered (pLDDT>=70)")
        r["p_bonferroni"] = min(1.0, r["p"] * 4) if pd.notna(r["p"]) else np.nan
        rows.append(r)
    d = df[df.gene == "SOD1"]
    r = fisher_row(d, "binding_site"); r.update(gene="SOD1", test="7.1 SOD1 secondary: binding/active site")
    rows.append(r)
    return pd.DataFrame(rows)[["test", "gene", "feature", "case_with", "case_without", "pop_with", "pop_without",
                               "OR", "CI_low", "CI_high", "p", "p_bonferroni", "note"]]


# ---------------------------------------------------------------- 7.2
def logit(formula: str, d: pd.DataFrame):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return smf.logit(formula, data=d).fit(disp=0, maxiter=200)


def t2(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for g in GENE_ORDER:
        d = df[df.gene == g].copy()
        terms = ["plddt10"] + (["pfam_domain"] if d.pfam_domain.nunique() > 1 else [])
        if g == "SOD1" and d.binding_site.nunique() > 1:
            terms.append("binding_site")
        try:
            m = logit("case ~ " + " + ".join(terms), d)
            ci = m.conf_int()
            for t in terms:
                rows.append({"gene": g, "model": "case ~ " + " + ".join(terms), "term": t,
                             "OR": np.exp(m.params[t]), "CI_low": np.exp(ci.loc[t, 0]), "CI_high": np.exp(ci.loc[t, 1]),
                             "p": m.pvalues[t], "n_case": int(d.case.sum()), "n_pop": int((d.case == 0).sum()),
                             "converged": m.mle_retvals.get("converged")})
        except Exception as e:  # perfect separation etc.
            rows.append({"gene": g, "model": "case ~ " + " + ".join(terms), "term": "fit failed: " + str(e)[:80]})
    per_gene = pd.DataFrame(rows)

    full = logit("case ~ C(gene) * plddt10 + pfam_domain", df)
    red = logit("case ~ C(gene) + plddt10 + pfam_domain", df)
    lr = 2 * (full.llf - red.llf)
    dfree = int(full.df_model - red.df_model)
    pooled = [{"model": "pooled", "comparison": "gene x pLDDT interaction (LRT)", "chi2": lr, "df": dfree,
               "p": stats.chi2.sf(lr, dfree), "n_case": int(df.case.sum()), "n_pop": int((df.case == 0).sum())}]
    ci = red.conf_int()
    for t in ["plddt10", "pfam_domain"]:
        pooled.append({"model": "pooled, no interaction", "comparison": t, "OR": np.exp(red.params[t]),
                       "CI_low": np.exp(ci.loc[t, 0]), "CI_high": np.exp(ci.loc[t, 1]), "p": red.pvalues[t]})
    # gene-specific pLDDT slopes from the interaction model
    for g in GENE_ORDER:
        name = "plddt10" if g == GENE_ORDER[0] else f"C(gene)[T.{g}]:plddt10"
        cvec = pd.Series(0.0, index=full.params.index)
        cvec["plddt10"] = 1.0
        if g != GENE_ORDER[0]:
            cvec[name] = 1.0
        est = float(cvec @ full.params)
        se = float(np.sqrt(cvec @ full.cov_params() @ cvec))
        pooled.append({"model": "pooled, interaction", "comparison": f"pLDDT/10 slope in {g}", "OR": np.exp(est),
                       "CI_low": np.exp(est - 1.96 * se), "CI_high": np.exp(est + 1.96 * se),
                       "p": 2 * stats.norm.sf(abs(est / se))})
    return per_gene, pd.DataFrame(pooled)


def t2_firth(df: pd.DataFrame) -> pd.DataFrame:
    """Deviation 1: same per-gene terms as t2(), fitted by Firth's penalized likelihood.
    Primary for SOD1 and FUS (ML failed); comparison only for TARDBP and VCP."""
    rows = []
    for g in GENE_ORDER:
        d = df[df.gene == g]
        terms = ["plddt10"] + (["pfam_domain"] if d.pfam_domain.nunique() > 1 else [])
        if g == "SOD1" and d.binding_site.nunique() > 1:
            terms.append("binding_site")
        X = np.c_[np.ones(len(d)), d[terms].to_numpy(float)]
        for r in firth(X, d.case.to_numpy(float), ["Intercept"] + terms):
            rows.append({"gene": g, "model": "case ~ " + " + ".join(terms) + " (Firth)", **r,
                         "role": "primary" if g in ("SOD1", "FUS") else "comparison",
                         "n_case": int(d.case.sum()), "n_pop": int((d.case == 0).sum())})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 7.3
def mean_nn(pos: np.ndarray) -> float:
    pos = np.sort(pos)
    if len(pos) < 2:
        return np.nan
    gaps = np.diff(pos)
    nn = np.minimum(np.r_[np.inf, gaps], np.r_[gaps, np.inf])
    return float(nn.mean())


LENGTHS = pd.read_csv(DATA / "residue_features.tsv", sep="\t", usecols=["gene"]).gene.value_counts()


def t3(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(SEED)
    rows, hot = [], []
    for g in GENE_ORDER:
        d = df[df.gene == g]
        pos = d.protein_pos.to_numpy()
        lab = d.case.to_numpy()
        k = int(lab.sum())
        obs = mean_nn(pos[lab == 1])
        null = np.array([mean_nn(rng.choice(pos, size=k, replace=False)) for _ in range(N_PERM)])
        p = (np.sum(null <= obs) + 1) / (N_PERM + 1)
        rows.append({"gene": g, "n_case": k, "n_pop": int((lab == 0).sum()), "mean_nn_case": obs,
                     "mean_nn_pop": mean_nn(pos[lab == 0]), "null_mean": null.mean(),
                     "null_2.5%": np.percentile(null, 2.5), "p_clustered_one_sided": p, "n_perm": N_PERM})
        # hotspots: 15-residue windows
        L = int(LENGTHS[g])
        frac = k / len(lab)
        sig = []
        for start in range(1, L - 14 + 1):
            w = (pos >= start) & (pos <= start + 14)
            n_w, c_w = int(w.sum()), int(lab[w].sum())
            if c_w >= 3:
                pb = stats.binomtest(c_w, n_w, frac, alternative="greater").pvalue
                if pb < 0.01:
                    sig.append((start, start + 14, c_w, n_w, pb))
        # merge overlapping windows into regions
        merged = []
        for s, e, c, n, pb in sig:
            if merged and s <= merged[-1]["end"]:
                m = merged[-1]; m["end"] = e; m["min_p"] = min(m["min_p"], pb)
            else:
                merged.append({"gene": g, "start": s, "end": e, "min_p": pb})
        for m in merged:
            w = (pos >= m["start"]) & (pos <= m["end"])
            m.update(n_case=int(lab[w].sum()), n_pop=int((lab[w] == 0).sum()))
            hot.append(m)
    return pd.DataFrame(rows), pd.DataFrame(hot, columns=["gene", "start", "end", "n_case", "n_pop", "min_p"])


# ---------------------------------------------------------------- 7.4
def auc_ci(y: np.ndarray, s: np.ndarray, rng) -> tuple[float, float, float]:
    if len(np.unique(y)) < 2 or len(np.unique(s)) < 2:
        return (0.5 if len(np.unique(s)) < 2 else np.nan), np.nan, np.nan
    a = roc_auc_score(y, s)
    boots = []
    idx_c, idx_p = np.where(y == 1)[0], np.where(y == 0)[0]
    for _ in range(N_BOOT):
        i = np.r_[rng.choice(idx_c, len(idx_c)), rng.choice(idx_p, len(idx_p))]
        if len(np.unique(s[i])) > 1:
            boots.append(roc_auc_score(y[i], s[i]))
    return a, np.percentile(boots, 2.5), np.percentile(boots, 97.5)


def t4(df: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    rows = []
    for g in GENE_ORDER + ["pooled"]:
        d = df if g == "pooled" else df[df.gene == g]
        y = d.case.to_numpy()
        for pred, label in [("globplot_weak_linkage", "GlobPlot weak linkage (order 4)"),
                            ("globplot_weak_linkage_order2", "GlobPlot weak linkage (order 2)"),
                            ("iupred3_long", "IUPred3 long score"),
                            ("disorder_af", "100 - pLDDT")]:
            s = d[pred].to_numpy(dtype=float)
            a, lo, hi = auc_ci(y, s, rng)
            row = {"gene": g, "predictor": label, "AUC": a, "CI_low": lo, "CI_high": hi,
                   "n_case": int(y.sum()), "n_pop": int((y == 0).sum())}
            if pred.startswith("globplot"):
                row["sensitivity"] = float(s[y == 1].mean()) if y.sum() else np.nan
                row["specificity"] = float(1 - s[y == 0].mean()) if (y == 0).sum() else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- run
def main() -> None:
    df = load()
    df.to_csv(RES / "analysis_dataset.tsv", sep="\t", index=False)
    f1 = t1(df); f1.to_csv(RES / "T1_fisher_ordered.tsv", sep="\t", index=False)
    f2, f2p = t2(df); f2.to_csv(RES / "T2_logistic.tsv", sep="\t", index=False)
    f2p.to_csv(RES / "T2_pooled_lrt.tsv", sep="\t", index=False)
    f2b = t2_firth(df); f2b.to_csv(RES / "T2b_firth.tsv", sep="\t", index=False)
    f3, hs = t3(df); f3.to_csv(RES / "T3_clustering.tsv", sep="\t", index=False)
    hs.to_csv(RES / "T3_hotspots.tsv", sep="\t", index=False)
    f4 = t4(df); f4.to_csv(RES / "T4_auc.tsv", sep="\t", index=False)

    sens = []
    for tag, kw in [("8a ClinVar >= 1 star", {"min_stars": 1}),
                    ("8b gnomAD AF < 1e-4", {"max_af": 1e-4}),
                    ("8c VUS as cases", {"case_class": "VUS"})]:
        d = load(**kw)
        s1 = t1(d); s1 = s1[s1.test.str.startswith("7.1 ordered")]
        for _, r in s1.iterrows():
            sens.append({"analysis": tag, "gene": r.gene, "test": "7.1 ordered", "estimate": r.OR,
                         "CI_low": r.CI_low, "CI_high": r.CI_high, "p": r.p, "n_case": r.case_with + r.case_without})
        s2, s2p = t2(d)
        for _, r in s2[s2.term == "plddt10"].iterrows():
            sens.append({"analysis": tag, "gene": r.gene, "test": "7.2 OR per 10 pLDDT", "estimate": r.OR,
                         "CI_low": r.CI_low, "CI_high": r.CI_high, "p": r.p, "n_case": r.n_case})
        lrt = s2p.iloc[0]
        sens.append({"analysis": tag, "gene": "pooled", "test": "7.2 gene x pLDDT LRT", "estimate": lrt.chi2,
                     "p": lrt.p, "n_case": lrt.n_case})
        s4 = t4(d)
        for _, r in s4[s4.predictor == "GlobPlot weak linkage (order 4)"].iterrows():
            sens.append({"analysis": tag, "gene": r.gene, "test": "7.4 weak-linkage AUC", "estimate": r.AUC,
                         "CI_low": r.CI_low, "CI_high": r.CI_high, "n_case": r.n_case})
    pd.DataFrame(sens).to_csv(RES / "S_sensitivity.tsv", sep="\t", index=False)

    pd.set_option("display.width", 200)
    for name, t in [("7.1", f1), ("7.2", f2), ("7.2 pooled", f2p), ("7.2 Firth", f2b), ("7.3", f3), ("hotspots", hs), ("7.4", f4),
                    ("sensitivity", pd.DataFrame(sens))]:
        print(f"\n== {name}\n" + t.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
