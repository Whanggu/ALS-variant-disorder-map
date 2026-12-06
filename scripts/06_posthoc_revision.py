"""Step 06. Post-hoc sensitivity analyses added in response to peer review (not in analysis plan v1.0).

Every analysis here was decided after the results of steps 04-05 had been seen. They are reported in the
manuscript as post hoc and do not replace the prespecified analyses.

Input : data/*.tsv (as step 04), data/clinvar_PLP_conditions.tsv (ClinVar condition names per P/LP variant)
Output: results/R1_residue_level.tsv     variant-level vs residue-level results; cluster-robust pooled model
        results/R2_pooled_models.tsv      pooled-model diagnostics, alternative specifications, leave-one-gene-out
        results/R3_auc_stratified.tsv     within-gene (stratified) and macro-average AUC, residue-cluster bootstrap CIs
        results/R4_als_condition.tsv      primary tests restricted to P/LP variants with an ALS/MND condition in ClinVar
        results/R5_hotspots_fwer.tsv      hotspot windows with permutation-based family-wise error control
        results/R6_fus_without_nls.tsv    FUS descriptives with residues 508-526 removed
"""
from __future__ import annotations

import importlib.util
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.metrics import roc_auc_score

from _common import DATA, GENES, ROOT
from _firth import firth

spec = importlib.util.spec_from_file_location("t04", ROOT / "scripts" / "04_tests.py")
t04 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t04)

RES = ROOT / "results"
SEED = 20261207
N_BOOT = 2_000
N_PERM = 2_000
GENE_ORDER = list(GENES)
warnings.simplefilter("ignore")


def logit(formula, d, **kw):
    return smf.logit(formula, data=d).fit(disp=0, maxiter=500, **kw)


def lrt(full, red):
    lr = 2 * (full.llf - red.llf)
    k = int(full.df_model - red.df_model)
    return lr, k, stats.chi2.sf(lr, k)


def fisher(d, feature="ordered"):
    a = int(((d.case == 1) & (d[feature] == 1)).sum()); b = int(((d.case == 1) & (d[feature] == 0)).sum())
    c = int(((d.case == 0) & (d[feature] == 1)).sum()); e = int(((d.case == 0) & (d[feature] == 0)).sum())
    if min(a + b, c + e) == 0 or (a + c) == 0 or (b + e) == 0:
        return dict(OR=np.nan, CI_low=np.nan, CI_high=np.nan, p=np.nan)
    _, p = stats.fisher_exact([[a, b], [c, e]])
    r = stats.contingency.odds_ratio([[a, b], [c, e]], kind="conditional")
    ci = r.confidence_interval(0.95)
    return dict(OR=r.statistic, CI_low=ci.low, CI_high=ci.high, p=p)


def per_gene_slope(d, g):
    """OR per 10 pLDDT, Firth for SOD1 and FUS (as deviation 1), ML otherwise."""
    terms = ["plddt10"] + (["pfam_domain"] if d.pfam_domain.nunique() > 1 else [])
    if g == "SOD1" and "binding_site" in d and d.binding_site.nunique() > 1:
        terms.append("binding_site")   # as in the prespecified SOD1 model (04_tests.py)
    if g in ("SOD1", "FUS"):
        X = np.column_stack([np.ones(len(d))] + [d[t].to_numpy(float) for t in terms])
        r = [x for x in firth(X, d.case.to_numpy(float), ["Intercept"] + terms) if x["term"] == "plddt10"][0]
        return dict(OR=r["OR"], CI_low=r["CI_low"], CI_high=r["CI_high"], p=r["p"], method="Firth")
    m = logit("case ~ " + " + ".join(terms), d)
    ci = m.conf_int().loc["plddt10"]
    return dict(OR=np.exp(m.params["plddt10"]), CI_low=np.exp(ci[0]), CI_high=np.exp(ci[1]),
                p=m.pvalues["plddt10"], method="ML")


def residue_level(df):
    """One row per gene-residue with >= 1 variant; case = residue carries >= 1 P/LP variant."""
    keep = ["gene", "protein_pos", "plddt", "plddt10", "ordered", "pfam_domain", "globplot_weak_linkage",
            "iupred3_long", "disorder_af", "binding_site"]
    r = df.groupby(["gene", "protein_pos"], observed=True).agg(case=("case", "max")).reset_index()
    feats = df[keep].drop_duplicates(["gene", "protein_pos"])
    r = r.merge(feats, on=["gene", "protein_pos"])
    r["gene"] = pd.Categorical(r.gene, GENE_ORDER)
    return r


# ---------------------------------------------------------------- R1 residue dependence
def r1(df):
    rows = []
    rl = residue_level(df)
    for unit, d0 in (("variant", df), ("residue", rl)):
        for g in GENE_ORDER:
            d = d0[d0.gene == g]
            f = fisher(d)
            rows.append(dict(unit=unit, gene=g, test="Fisher ordered", n_case=int(d.case.sum()),
                             n_ref=int((d.case == 0).sum()), **f))
            s = per_gene_slope(d, g)
            rows.append(dict(unit=unit, gene=g, test=f"OR per 10 pLDDT ({s.pop('method')})",
                             n_case=int(d.case.sum()), n_ref=int((d.case == 0).sum()), **s))
        full = logit("case ~ C(gene) * plddt10 + pfam_domain", d0)
        red = logit("case ~ C(gene) + plddt10 + pfam_domain", d0)
        lr, k, p = lrt(full, red)
        rows.append(dict(unit=unit, gene="pooled", test="gene x pLDDT LRT", estimate=lr, df=k, p=p,
                         n_case=int(d0.case.sum()), n_ref=int((d0.case == 0).sum())))
    # variant-level pooled model with cluster-robust (gene-residue) covariance: Wald test of interaction
    df = df.copy()
    df["cluster"] = pd.factorize(df.gene.astype(str) + ":" + df.protein_pos.astype(str))[0]
    m = smf.logit("case ~ C(gene) * plddt10 + pfam_domain", data=df).fit(
        disp=0, maxiter=500, cov_type="cluster", cov_kwds={"groups": df.cluster})
    inter = [n for n in m.params.index if ":plddt10" in n]
    w = m.wald_test(" , ".join(f"{n} = 0" for n in inter), scalar=True)
    rows.append(dict(unit="variant, cluster-robust SE (gene-residue)", gene="pooled", test="gene x pLDDT Wald",
                     estimate=float(w.statistic), df=len(inter), p=float(w.pvalue),
                     n_case=int(df.case.sum()), n_ref=int((df.case == 0).sum()),
                     note=f"{df.cluster.nunique()} residue clusters"))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- R2 pooled model checks
def r2(df):
    rows = []
    full = logit("case ~ C(gene) * plddt10 + pfam_domain", df)
    rows.append(dict(analysis="primary pooled ML model", detail="converged=%s, iterations=%s" % (
        full.mle_retvals.get("converged"), full.mle_retvals.get("iterations"))))
    for n in full.params.index:
        rows.append(dict(analysis="primary pooled ML model: coefficient", detail=n, estimate=full.params[n],
                         se=full.bse[n], p=full.pvalues[n]))
    # Firth pooled interaction model, penalized LRT for the interaction block
    X = pd.get_dummies(df[["gene"]], drop_first=True).astype(float)
    for c in list(X.columns):
        X[c + ":plddt10"] = X[c] * df.plddt10
    X.insert(0, "plddt10", df.plddt10); X["pfam_domain"] = df.pfam_domain; X.insert(0, "Intercept", 1.0)
    from _firth import _fit
    y = df.case.to_numpy(float); Xa = X.to_numpy(float)
    b, pll = _fit(Xa, y)
    inter_idx = [i for i, c in enumerate(X.columns) if ":plddt10" in c]
    _, pll0 = _fit(Xa, y, {i: 0.0 for i in inter_idx}, start=b)
    lr = 2 * (pll - pll0)
    rows.append(dict(analysis="pooled Firth model", detail="gene x pLDDT penalized LRT", estimate=lr,
                     df=len(inter_idx), p=stats.chi2.sf(lr, len(inter_idx))))
    specs = {
        "no Pfam term": ("case ~ C(gene) * plddt10", "case ~ C(gene) + plddt10"),
        "gene x Pfam term added": ("case ~ C(gene) * plddt10 + C(gene) * pfam_domain",
                                   "case ~ C(gene) + plddt10 + C(gene) * pfam_domain"),
    }
    for name, (f, r) in specs.items():
        lr_, k, p = lrt(logit(f, df), logit(r, df))
        rows.append(dict(analysis="alternative specification", detail=name, estimate=lr_, df=k, p=p))
    # linearity: gene-specific quadratic pLDDT terms
    d2 = df.assign(pl2=(df.plddt10 - df.plddt10.mean()) ** 2)
    lr_, k, p = lrt(logit("case ~ C(gene) * plddt10 + C(gene) * pl2 + pfam_domain", d2),
                    logit("case ~ C(gene) * plddt10 + pfam_domain", d2))
    rows.append(dict(analysis="linearity", detail="gene-specific quadratic pLDDT terms added (LRT)",
                     estimate=lr_, df=k, p=p))
    # heterogeneity still present once each gene may have a curved pLDDT relation?
    for lab, dd in (("all genes", d2), ("without SOD1", d2[d2.gene != "SOD1"].copy())):
        dd["gene"] = dd.gene.cat.remove_unused_categories()
        lr_, k, p = lrt(logit("case ~ C(gene) * plddt10 + C(gene) * pl2 + pfam_domain", dd),
                        logit("case ~ C(gene) + plddt10 + pl2 + pfam_domain", dd))
        rows.append(dict(analysis="heterogeneity under quadratic model",
                         detail=f"gene x (pLDDT + pLDDT^2) LRT, {lab}", estimate=lr_, df=k, p=p))
    # leave-one-gene-out
    for g in GENE_ORDER:
        d = df[df.gene != g].copy(); d["gene"] = d.gene.cat.remove_unused_categories()
        lr_, k, p = lrt(logit("case ~ C(gene) * plddt10 + pfam_domain", d),
                        logit("case ~ C(gene) + plddt10 + pfam_domain", d))
        rows.append(dict(analysis="leave one gene out", detail=f"without {g}", estimate=lr_, df=k, p=p,
                         n_case=int(d.case.sum()), n_ref=int((d.case == 0).sum())))
    # predicted probabilities in SOD1 across its pLDDT range (explains the extreme OR)
    s = df[df.gene == "SOD1"]
    for q in (85, 90, 95, 97, 99):
        rows.append(dict(analysis="SOD1 description", detail=f"variants at residues with pLDDT < {q}",
                         estimate=int(((s.plddt < q) & (s.case == 1)).sum()),
                         n_case=int((s.case == 1).sum()), n_ref=int(((s.plddt < q) & (s.case == 0)).sum())))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- R3 stratified AUC
def stratified_auc(d, col):
    """Concordance over case-reference pairs from the same gene only (weighted by pairs)."""
    num = den = 0.0
    for g, x in d.groupby("gene", observed=True):
        y = x.case.to_numpy(); s = x[col].to_numpy(float)
        n1, n0 = (y == 1).sum(), (y == 0).sum()
        if n1 == 0 or n0 == 0:
            continue
        num += roc_auc_score(y, s) * n1 * n0 if len(np.unique(s)) > 1 else 0.5 * n1 * n0
        den += n1 * n0
    return num / den


def r3(df):
    preds = {"GlobPlot weak linkage (order 4)": "globplot_weak_linkage", "IUPred3 long score": "iupred3_long",
             "100 - pLDDT": "disorder_af"}
    rng = np.random.default_rng(SEED)
    clusters = {g: x.protein_pos.unique() for g, x in df.groupby("gene", observed=True)}
    by_res = {k: v for k, v in df.groupby(["gene", "protein_pos"], observed=True)}
    boots = []
    for _ in range(N_BOOT):  # residue-cluster bootstrap, stratified by gene
        parts = [by_res[(g, r)] for g in GENE_ORDER for r in rng.choice(clusters[g], len(clusters[g]))]
        boots.append(pd.concat(parts, ignore_index=True))
    rows = []
    for label, col in preds.items():
        per = {}
        for g in GENE_ORDER:
            x = df[df.gene == g]
            per[g] = roc_auc_score(x.case, x[col])
            bs = [roc_auc_score(b[b.gene == g].case, b[b.gene == g][col]) for b in boots
                  if b[b.gene == g].case.nunique() == 2]
            rows.append(dict(predictor=label, scope=g, AUC=per[g], CI_low=np.percentile(bs, 2.5),
                             CI_high=np.percentile(bs, 97.5), ci="residue-cluster bootstrap"))
        for scope, fn in (("pooled", lambda d: roc_auc_score(d.case, d[col])),
                          ("within-gene (stratified)", lambda d: stratified_auc(d, col)),
                          ("macro-average of 4 genes", lambda d: np.mean([roc_auc_score(d[d.gene == g].case,
                                                                                         d[d.gene == g][col])
                                                                           for g in GENE_ORDER]))):
            bs = [fn(b) for b in boots]
            rows.append(dict(predictor=label, scope=scope, AUC=fn(df), CI_low=np.percentile(bs, 2.5),
                             CI_high=np.percentile(bs, 97.5), ci="residue-cluster bootstrap"))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- R4 ALS-condition subset
def r4(df):
    cond = pd.read_csv(DATA / "clinvar_PLP_conditions.tsv", sep="\t")
    als_ids = set(cond.loc[cond.cond_als_mnd == 1, "variant_id"])
    d = df[(df.case == 0) | df.variant_id.isin(als_ids)].copy()
    rows = []
    for g in GENE_ORDER:
        x = d[d.gene == g]
        rows.append(dict(gene=g, test="Fisher ordered", n_case=int(x.case.sum()), n_ref=int((x.case == 0).sum()),
                         **fisher(x)))
        s = per_gene_slope(x, g)
        rows.append(dict(gene=g, test=f"OR per 10 pLDDT ({s.pop('method')})", n_case=int(x.case.sum()),
                         n_ref=int((x.case == 0).sum()), **s))
        rows.append(dict(gene=g, test="GlobPlot weak-linkage AUC", n_case=int(x.case.sum()),
                         n_ref=int((x.case == 0).sum()), OR=roc_auc_score(x.case, x.globplot_weak_linkage)))
    lr, k, p = lrt(logit("case ~ C(gene) * plddt10 + pfam_domain", d), logit("case ~ C(gene) + plddt10 + pfam_domain", d))
    rows.append(dict(gene="pooled", test="gene x pLDDT LRT", OR=lr, p=p, n_case=int(d.case.sum()),
                     n_ref=int((d.case == 0).sum()), note=f"chi2 in OR column, df={k}"))
    rows.append(dict(gene="pooled", test="GlobPlot weak-linkage AUC", OR=roc_auc_score(d.case, d.globplot_weak_linkage),
                     n_case=int(d.case.sum()), n_ref=int((d.case == 0).sum())))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- R5 hotspot FWER
def window_ps(pos, lab, L, frac):
    out = []
    for start in range(1, L - 14 + 1):
        w = (pos >= start) & (pos <= start + 14)
        n_w, c_w = int(w.sum()), int(lab[w].sum())
        p = stats.binom.sf(c_w - 1, n_w, frac) if c_w >= 3 else 1.0
        out.append((start, start + 14, c_w, n_w, p))
    return out


def r5(df):
    rng = np.random.default_rng(SEED)
    rows = []
    for g in GENE_ORDER:
        d = df[df.gene == g]
        pos, lab = d.protein_pos.to_numpy(), d.case.to_numpy()
        L, frac = int(t04.LENGTHS[g]), lab.mean()
        obs = window_ps(pos, lab, L, frac)
        null_min = np.array([min(p for *_, p in window_ps(pos, rng.permutation(lab), L, frac)) for _ in range(N_PERM)])
        for s, e, c, n, p in obs:
            if p < 0.01:
                rows.append(dict(gene=g, start=s, end=e, n_case=c, n_variants=n, p_nominal=p,
                                 p_fwer=(np.sum(null_min <= p) + 1) / (N_PERM + 1)))
    out = pd.DataFrame(rows)
    # merge overlapping windows; keep min p of each region
    merged = []
    for g, x in out.groupby("gene", sort=False):
        for r in x.itertuples():
            if merged and merged[-1]["gene"] == g and r.start <= merged[-1]["end"]:
                m = merged[-1]; m["end"] = r.end; m["p_nominal"] = min(m["p_nominal"], r.p_nominal)
                m["p_fwer"] = min(m["p_fwer"], r.p_fwer)
            else:
                merged.append(dict(gene=g, start=r.start, end=r.end, p_nominal=r.p_nominal, p_fwer=r.p_fwer))
    for m in merged:
        d = df[(df.gene == m["gene"]) & df.protein_pos.between(m["start"], m["end"])]
        m.update(n_case=int(d.case.sum()), n_pop=int((d.case == 0).sum()))
    return pd.DataFrame(merged)


# ---------------------------------------------------------------- R6 FUS without the PY-NLS
def r6(df):
    f = df[df.gene == "FUS"]
    rows = []
    for name, x in (("all residues", f), ("residues 508-526 removed", f[~f.protein_pos.between(508, 526)])):
        c, p = x[x.case == 1], x[x.case == 0]
        rows.append(dict(set=name, n_case=len(c), n_pop=len(p), case_positions=",".join(map(str, sorted(c.protein_pos))),
                         median_plddt_case=c.plddt.median(), median_plddt_pop=p.plddt.median(),
                         median_iupred3_case=c.iupred3_long.median(), median_iupred3_pop=p.iupred3_long.median()))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- R4b ClinVar condition categories of P/LP variants
def r4b(df):
    c = pd.read_csv(ROOT / "data" / "clinvar_PLP_conditions.tsv", sep="\t").fillna({"cond_other": ""})

    def cat(r):
        if r.cond_als_mnd: return "ALS/MND named"
        if r.cond_ftd or r.cond_ibm_paget_msp: return "FTD or IBM/Paget/MSP only"
        if r.cond_gene_related_disorder: return "gene-related disorder (unspecified)"
        if r.cond_other == "": return "not provided"
        return "other condition"
    c["category"] = c.apply(cat, axis=1)
    t = pd.crosstab(c.category, c.gene, margins=True, margins_name="all")
    return t.reindex(columns=GENE_ORDER + ["all"]).reset_index()


# ---------------------------------------------------------------- R7 other checks
def r7(df):
    from scipy.optimize import minimize
    rows = []
    d = df[df.variant_id != "1-11022444-C-G"].copy()   # population TARDBP N345K (same substitution as a P/LP variant)
    lr_, k, p = lrt(logit("case ~ C(gene) * plddt10 + pfam_domain", d), logit("case ~ C(gene) + plddt10 + pfam_domain", d))
    rows.append(dict(analysis="pooled gene x pLDDT LRT, population N345K variant removed", n=len(d), estimate=lr_, df=k, p=p))
    t = d[d.gene == "TARDBP"]
    f = fisher(t, "ordered"); rows.append(dict(analysis="TARDBP Fisher OR (pLDDT >= 70), N345K removed", n=len(t),
                                              estimate=f["OR"], CI_low=f["CI_low"], CI_high=f["CI_high"], p=f["p"]))
    sl = per_gene_slope(t, "TARDBP"); rows.append(dict(analysis="TARDBP ML OR per 10 pLDDT, N345K removed", n=len(t),
                                                         estimate=sl["OR"], CI_low=sl["CI_low"], CI_high=sl["CI_high"], p=sl["p"]))
    v = residue_level(df); v = v[v.gene == "VCP"]; f = fisher(v, "ordered")
    rows.append(dict(analysis="VCP residue-level Fisher OR (pLDDT >= 70); p Bonferroni x4", n=len(v), estimate=f["OR"],
                     CI_low=f["CI_low"], CI_high=f["CI_high"], p=min(1, 4 * f["p"])))
    # Firth implementation check: project code vs direct maximisation of the penalized log-likelihood
    from _firth import _fit

    def pen_nll(b, X, y):
        eta = X @ b; w = 1 / (1 + np.exp(-eta)); w = w * (1 - w)
        return -(np.sum(y * eta - np.logaddexp(0, eta)) + 0.5 * np.linalg.slogdet(X.T @ (X * w[:, None]))[1])
    for g, terms in (("SOD1", ["plddt10", "pfam_domain", "binding_site"]), ("FUS", ["plddt10", "pfam_domain"])):
        x = df[df.gene == g]
        X = np.column_stack([np.ones(len(x))] + [x[c].to_numpy(float) for c in terms]); y = x.case.to_numpy(float)
        b, _ = _fit(X, y)
        r = minimize(pen_nll, np.zeros(X.shape[1]), args=(X, y), method="Nelder-Mead",
                     options={"xatol": 1e-8, "fatol": 1e-12, "maxiter": 200000, "maxfev": 200000})
        r = minimize(pen_nll, r.x, args=(X, y), method="BFGS", options={"gtol": 1e-10})
        rows.append(dict(analysis=f"Firth check {g}: max |coef difference| project vs scipy", n=len(x),
                         estimate=float(np.max(np.abs(b - r.x)))))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    df = t04.load()
    for name, fn in (("R1_residue_level", r1), ("R2_pooled_models", r2), ("R3_auc_stratified", r3),
                     ("R4_als_condition", r4), ("R4b_condition_categories", r4b), ("R5_hotspots_fwer", r5), ("R6_fus_without_nls", r6), ("R7_other_checks", r7)):
        out = fn(df)
        out.to_csv(RES / f"{name}.tsv", sep="\t", index=False)
        print(f"== {name}"); print(out.to_string(index=False, max_colwidth=60))
