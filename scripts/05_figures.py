"""Step 05. Figures.

Input : results/analysis_dataset.tsv, results/T1_fisher_ordered.tsv, results/T2_logistic.tsv,
        results/T2_pooled_lrt.tsv, results/T2b_firth.tsv, data/residue_features.tsv, data/domains.tsv
Output: results/Fig1_lollipop_<GENE>.png (and .pdf)  P/LP above the axis, population below,
        with pLDDT, IUPred3 and annotation tracks
        results/Fig2_forest.png (and .pdf)          odds ratios across genes
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from _common import DATA, GENES, ROOT  # noqa: E402

RES = ROOT / "results"
CASE = "#f47230"   # P/LP
POP = "#257de0"    # population
TRACK = "#666666"
INK = "#191919"
SOFT = "#bdbdbd"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": SOFT, "axes.labelcolor": INK, "xtick.color": TRACK,
                     "ytick.color": TRACK, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans", "savefig.dpi": 600})


SHORT = {"RNA recognition motif": "RRM", "Zn-finger in Ran binding protein and others": "ZnF",
         "Copper/zinc superoxide dismutase (SODC)": "Cu/Zn SOD", "TAR DNA-binding protein 43, C-terminal": "TDP-43 CTD",
         "TAR DNA-binding protein 43, N-terminal domain": "TDP-43 NTD", "AAA+ lid domain": "lid",
         "ATPase family associated with various cellular activities (AAA)": "AAA ATPase",
         "Cell division protein 48 (CDC48), N-terminal domain": "N", "Cell division protein 48 (CDC48), domain 2": "N2"}


MOTIFS = {"FUS": [(508, 526, "PY-NLS")]}


def short_name(n: str) -> str:
    return SHORT.get(n, n if len(n) <= 16 else n[:15] + "…")


def lollipop(g: str, df: pd.DataFrame, rf: pd.DataFrame, dom: pd.DataFrame) -> None:
    d = df[df.gene == g]
    r = rf[rf.gene == g]
    L = len(r)
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 2.05), sharex=True,
                             gridspec_kw={"height_ratios": [2.4, 1.0, 1.05], "hspace": 0.18})
    ax = axes[0]
    for lab, sign, col, name in [(1, 1, CASE, "ClinVar P/LP"), (0, -1, POP, "gnomAD population")]:
        cnt = d[d.case == lab].protein_pos.value_counts().sort_index()
        ax.vlines(cnt.index, 0, sign * cnt.values, color=col, lw=0.8)
        ax.scatter(cnt.index, sign * cnt.values, s=9, color=col, edgecolor="white", linewidth=0.5, zorder=3,
                   label=f"{name} (n = {int((d.case == lab).sum())})")
    ax.axhline(0, color=SOFT, lw=0.8)
    ax.set_ylabel("variants per\nresidue", fontsize=7)
    top = max(1, ax.get_ylim()[1]); bot = min(-1, ax.get_ylim()[0])
    ax.set_ylim(bot * 1.1, top * 1.1)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=4))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{abs(int(round(v)))}"))
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.0), frameon=False, ncol=2, fontsize=7.5, handletextpad=0.3,
              borderaxespad=0.2)
    ax.set_title(f"{g} ({GENES[g]['uniprot']}, {L} aa)", loc="left", fontsize=9, color=INK)

    ax = axes[1]   # both disorder-related scores on one 0-1 track
    ax.fill_between(r.residue, r.plddt / 100, color=TRACK, alpha=0.25, lw=0)
    ax.plot(r.residue, r.plddt / 100, color=TRACK, lw=0.9, label="AlphaFold pLDDT / 100")
    ax.plot(r.residue, r.iupred3_long, color=INK, lw=0.8, ls=(0, (3, 1.5)), label="IUPred3 long")
    ax.axhline(0.7, color=SOFT, lw=0.5, ls=":"); ax.axhline(0.5, color=SOFT, lw=0.5, ls=":")
    ax.set_ylim(0, 1.02); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel("score", fontsize=7)

    ax = axes[2]
    rows = [("Pfam", dom[(dom.gene == g) & (dom.source == "InterPro:pfam")]),
            ("GlobPlot WL", dom[(dom.gene == g) & (dom.type == "disorder (weak linkage)")]),
            ("UniProt disorder", dom[(dom.gene == g) & (dom.source == "UniProt") & (dom.name == "Disordered")])]
    for yi, (name, dd) in enumerate(rows):
        y = len(rows) - 1 - yi
        ax.add_patch(plt.Rectangle((1, y - 0.04), L - 1, 0.08, color=SOFT, lw=0))
        seen = set()
        for _, f in dd.iterrows():
            key = (f.start, f.end)
            if key in seen:
                continue
            seen.add(key)
            ax.add_patch(plt.Rectangle((f.start, y - 0.42), f.end - f.start + 1, 0.84, color=TRACK if yi else INK,
                                       alpha=0.85 if yi == 0 else 0.55, lw=0))
            if yi == 0:
                label = short_name(str(f["name"]))
                width_in = (f.end - f.start + 1) / L * 6.3   # approximate box width in inches
                if len(label) * 0.065 < width_in:
                    ax.text((f.start + f.end) / 2, y, label, ha="center", va="center", fontsize=6, color="white")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([n for n, _ in rows][::-1], fontsize=7)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlim(0, L + 1)
    ax.set_xlabel("residue", fontsize=7, labelpad=1)
    for a, b, lab in MOTIFS.get(g, []):   # named functional motifs, shaded on every track
        for k, axk in enumerate(axes):
            axk.axvspan(a - 0.5, b + 0.5, color=CASE, alpha=0.10, lw=0, zorder=0)
        axes[0].text(a - 4, 0.93, lab + " (" + str(a) + "–" + str(b) + ")", transform=axes[0].get_xaxis_transform(), ha="right", va="top",
                     fontsize=7.5, color=CASE, fontweight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"Fig1_lollipop_{g}.{ext}", bbox_inches="tight")
    plt.close(fig)


def forest(t1: pd.DataFrame, t2: pd.DataFrame, t2p: pd.DataFrame, t2b: pd.DataFrame) -> None:
    XMIN, XMAX = 0.03, 30
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True)
    genes = list(GENES)
    panels = [
        ("A  Residue with pLDDT >= 70, Fisher OR",
         t1[t1.test.str.startswith("7.1 ordered")].set_index("gene")),
        ("B  OR per 10 pLDDT units, logistic\n    (Firth for SOD1 and FUS)",
         pd.concat([t2[(t2.term == "plddt10") & t2.gene.isin(["TARDBP", "VCP"])],
                    t2b[(t2b.term == "plddt10") & t2b.gene.isin(["SOD1", "FUS"])]]).set_index("gene")),
    ]
    for ax, (title, t) in zip(axes, panels):
        for i, g in enumerate(genes):
            y = len(genes) - 1 - i
            if g not in t.index or pd.isna(t.loc[g, "OR"]):
                ax.text(1, y - 0.15, "not estimable", ha="center", va="center", fontsize=7, color=TRACK)
                continue
            o, lo, hi = t.loc[g, ["OR", "CI_low", "CI_high"]]
            if o > XMAX * 10:  # quasi-separation: estimate far off any readable scale
                ax.text(1, y - 0.15, "not interpretable (see legend)", ha="center", va="center", fontsize=7,
                        color=TRACK)
                continue
            hi_c = min(hi, XMAX); lo_c = max(lo, XMIN)
            ax.hlines(y, lo_c, hi_c, color=INK, lw=1)
            if hi > XMAX:
                ax.annotate("", xy=(XMAX, y), xytext=(XMAX * 0.7, y), arrowprops=dict(arrowstyle="->", color=INK, lw=1))
            if lo < XMIN:
                ax.annotate("", xy=(XMIN, y), xytext=(XMIN / 0.7, y), arrowprops=dict(arrowstyle="->", color=INK, lw=1))
            if XMIN <= o <= XMAX:
                ax.scatter([o], [y], s=28, color=INK, zorder=3, marker="s")
            ax.text(1.03, y, f"{o:.3g} ({lo:.2g}-{hi:.3g})", transform=ax.get_yaxis_transform(), fontsize=6.5,
                    va="center", color=INK)
        ax.axvline(1, color=SOFT, lw=0.8, ls="--")
        ax.set_xscale("log")
        ax.set_xlim(XMIN, XMAX)
        ax.set_xticks([0.03, 0.1, 0.3, 1, 3, 10, 30])
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_title(title, loc="left", fontsize=8, color=INK)
        ax.set_xlabel("odds ratio (log scale); > 1 = P/LP enriched")
    axes[0].set_yticks(range(len(genes))); axes[0].set_yticklabels(genes[::-1])
    lrt = t2p.iloc[0]
    fig.text(0.01, -0.17, f"Pooled model, gene x pLDDT interaction: LRT chi2 = {lrt.chi2:.2f}, "
             f"df = {int(lrt.df)}, p = {lrt.p:.2g}.\nWith residue-clustered SEs (post hoc): "
             f"Wald chi2 = 34.07, df = 3, p = 1.9e-07", fontsize=7, color=TRACK)
    fig.subplots_adjust(wspace=0.75)
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"Fig2_forest.{ext}", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    df = pd.read_csv(RES / "analysis_dataset.tsv", sep="\t")
    rf = pd.read_csv(DATA / "residue_features.tsv", sep="\t")
    dom = pd.read_csv(DATA / "domains.tsv", sep="\t")
    for g in GENES:
        lollipop(g, df, rf, dom)
    forest(pd.read_csv(RES / "T1_fisher_ordered.tsv", sep="\t"), pd.read_csv(RES / "T2_logistic.tsv", sep="\t"),
           pd.read_csv(RES / "T2_pooled_lrt.tsv", sep="\t"), pd.read_csv(RES / "T2b_firth.tsv", sep="\t"))
    print("figures written to results/")


if __name__ == "__main__":
    main()
