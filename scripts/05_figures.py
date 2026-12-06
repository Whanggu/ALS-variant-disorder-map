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
                     "font.family": "DejaVu Sans", "savefig.dpi": 300})


SHORT = {"RNA recognition motif": "RRM", "Zn-finger in Ran binding protein and others": "ZnF",
         "Copper/zinc superoxide dismutase (SODC)": "Cu/Zn SOD", "TAR DNA-binding protein 43, C-terminal": "TDP-43 CTD",
         "TAR DNA-binding protein 43, N-terminal domain": "TDP-43 NTD", "AAA+ lid domain": "lid",
         "ATPase family associated with various cellular activities (AAA)": "AAA ATPase",
         "Cell division protein 48 (CDC48), N-terminal domain": "N", "Cell division protein 48 (CDC48), domain 2": "N2"}


def short_name(n: str) -> str:
    return SHORT.get(n, n if len(n) <= 16 else n[:15] + "…")


def lollipop(g: str, df: pd.DataFrame, rf: pd.DataFrame, dom: pd.DataFrame) -> None:
    d = df[df.gene == g]
    r = rf[rf.gene == g]
    L = len(r)
    fig, axes = plt.subplots(4, 1, figsize=(7.2, 4.6), sharex=True,
                             gridspec_kw={"height_ratios": [3.2, 1, 1, 1.1], "hspace": 0.12})
    ax = axes[0]
    for lab, sign, col, name in [(1, 1, CASE, "ClinVar P/LP"), (0, -1, POP, "gnomAD population")]:
        cnt = d[d.case == lab].protein_pos.value_counts().sort_index()
        ax.vlines(cnt.index, 0, sign * cnt.values, color=col, lw=0.8)
        ax.scatter(cnt.index, sign * cnt.values, s=9, color=col, edgecolor="white", linewidth=0.5, zorder=3,
                   label=f"{name} (n = {int((d.case == lab).sum())})")
    ax.axhline(0, color=SOFT, lw=0.8)
    ax.set_ylabel("variants\nper residue")
    top = max(1, ax.get_ylim()[1]); bot = min(-1, ax.get_ylim()[0])
    ax.set_ylim(bot * 1.1, top * 1.1)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{abs(int(v))}"))
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.0), frameon=False, ncol=2, fontsize=7, handletextpad=0.3,
              borderaxespad=0.2)
    ax.set_title(f"{g} ({GENES[g]['uniprot']}, {L} aa)", loc="left", fontsize=9, color=INK)

    ax = axes[1]
    ax.fill_between(r.residue, r.plddt, color=TRACK, alpha=0.25, lw=0)
    ax.plot(r.residue, r.plddt, color=TRACK, lw=1)
    ax.axhline(70, color=SOFT, lw=0.6, ls="--"); ax.axhline(50, color=SOFT, lw=0.6, ls=":")
    ax.set_ylim(0, 100); ax.set_yticks([0, 50, 70, 100]); ax.set_ylabel("pLDDT")

    ax = axes[2]
    ax.fill_between(r.residue, r.iupred3_long, color=TRACK, alpha=0.25, lw=0)
    ax.plot(r.residue, r.iupred3_long, color=TRACK, lw=1)
    ax.axhline(0.5, color=SOFT, lw=0.6, ls="--")
    ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel("IUPred3")

    ax = axes[3]
    rows = [("Pfam", dom[(dom.gene == g) & (dom.source == "InterPro:pfam")]),
            ("GlobPlot\nweak linkage", dom[(dom.gene == g) & (dom.type == "disorder (weak linkage)")]),
            ("UniProt\ndisordered", dom[(dom.gene == g) & (dom.source == "UniProt") & (dom.name == "Disordered")])]
    for yi, (name, dd) in enumerate(rows):
        y = len(rows) - 1 - yi
        ax.add_patch(plt.Rectangle((1, y - 0.04), L - 1, 0.08, color=SOFT, lw=0))
        seen = set()
        for _, f in dd.iterrows():
            key = (f.start, f.end)
            if key in seen:
                continue
            seen.add(key)
            ax.add_patch(plt.Rectangle((f.start, y - 0.3), f.end - f.start + 1, 0.6, color=TRACK if yi else INK,
                                       alpha=0.85 if yi == 0 else 0.55, lw=0))
            if yi == 0:
                label = short_name(str(f["name"]))
                width_in = (f.end - f.start + 1) / L * 6.3   # approximate box width in inches
                if len(label) * 0.05 < width_in:
                    ax.text((f.start + f.end) / 2, y, label, ha="center", va="center", fontsize=6, color="white")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([n for n, _ in rows][::-1], fontsize=6)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlim(0, L + 1)
    ax.set_xlabel("residue")
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"Fig1_lollipop_{g}.{ext}", bbox_inches="tight")
    plt.close(fig)


def forest(t1: pd.DataFrame, t2: pd.DataFrame, t2p: pd.DataFrame, t2b: pd.DataFrame) -> None:
    XMIN, XMAX = 0.03, 30
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True)
    genes = list(GENES)
    panels = [
        ("A  Ordered residue (pLDDT >= 70), Fisher OR",
         t1[t1.test.str.startswith("7.1 ordered")].set_index("gene")),
        ("B  OR per 10 pLDDT units, logistic\n    (Firth for SOD1 and FUS)",
         pd.concat([t2[(t2.term == "plddt10") & t2.gene.isin(["TARDBP", "VCP"])],
                    t2b[(t2b.term == "plddt10") & t2b.gene.isin(["SOD1", "FUS"])]]).set_index("gene")),
    ]
    for ax, (title, t) in zip(axes, panels):
        for i, g in enumerate(genes):
            y = len(genes) - 1 - i
            if g not in t.index or pd.isna(t.loc[g, "OR"]):
                ax.text(1, y, "not estimable", ha="center", va="center", fontsize=7, color=TRACK)
                continue
            o, lo, hi = t.loc[g, ["OR", "CI_low", "CI_high"]]
            if o > XMAX * 10:  # quasi-separation: estimate far off any readable scale
                ax.text(1, y, "off scale (see table)", ha="center", va="center", fontsize=7, color=TRACK)
                ax.text(1.03, y, f"{o:.3g} ({lo:.3g}-{hi:.3g})\nper 1 unit: {o**0.1:.2f} ({lo**0.1:.2f}-{hi**0.1:.2f})",
                        transform=ax.get_yaxis_transform(), fontsize=6.5, va="center", color=INK)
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
    fig.text(0.01, -0.12, f"Pooled model, gene x pLDDT interaction: LRT chi2 = {lrt.chi2:.2f}, "
             f"df = {int(lrt.df)}, p = {lrt.p:.3g}", fontsize=7, color=TRACK)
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
