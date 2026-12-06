"""Step 03. Per-residue features: AlphaFold pLDDT, UniProt and InterPro domains,
UniProt (MobiDB-lite) disordered regions, gnomAD v2 regional missense constraint.

Input : data/raw/gnomad_r4_<GENE>.json (step 01), data/clinvar_missense.tsv and
        data/gnomad_missense.tsv (step 02, for the reference-residue check)
Raw   : data/raw/alphafold_<ACC>.json, alphafold_<ACC>_confidence.json,
        data/raw/uniprot_<ACC>.json, data/raw/interpro_<ACC>.json, data/raw/iupred3_<ACC>.json
Output: data/residue_features.tsv  one row per residue per gene
        data/domains.tsv           one row per annotated feature (UniProt, InterPro/Pfam, RMC)
        data/qc_report.txt         sequence and reference-residue checks

Sequence-based disorder: IUPred3 long-disorder score (web API; > 0.5 = disordered) and the
GlobPlot 2.3 "weak linkage" (disorder) label, recomputed with the Python 3 port in _globplot.py
(web-server settings; Savitzky-Golay polynomial order 4 primary, order 2 as sensitivity).
"""
from __future__ import annotations

import json
import re

import pandas as pd

from _common import DATA, GENES, RAW, http, manifest_add, write_json
from _globplot import WEBSERVER, globplot

IUPRED3 = "https://iupred3.elte.hu/iupred3/long/{acc}.json"

UNIPROT_TYPES = {"Domain", "Region", "Motif", "Zinc finger", "Compositional bias", "Repeat",
                 "Coiled coil", "Binding site", "Active site", "DNA binding", "Site"}
DOMAIN_LIKE = {"Domain", "Zinc finger", "Motif", "Repeat", "DNA binding"}


def plddt_class(x: float) -> str:
    return "disordered" if x < 50 else ("low" if x < 70 else "ordered")


def fetch(g: str, acc: str):
    pred = http("GET", f"https://alphafold.ebi.ac.uk/api/prediction/{acc}").json()
    entry = [e for e in pred if e.get("uniprotAccession") == acc and e.get("uniprotStart", 1) == 1][0]
    p = RAW / f"alphafold_{acc}.json"
    write_json(p, pred)
    manifest_add(p, "AlphaFold DB API prediction record", f"{entry['entryId']} v{entry['latestVersion']}",
                 f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", g)
    conf_url = entry.get("plddtDocUrl") or \
        f"https://alphafold.ebi.ac.uk/files/{entry['entryId']}-confidence_v{entry['latestVersion']}.json"
    conf = http("GET", conf_url).json()
    p = RAW / f"alphafold_{acc}_confidence.json"
    write_json(p, conf)
    manifest_add(p, "AlphaFold DB per-residue pLDDT", f"{entry['entryId']} v{entry['latestVersion']}", conf_url, g)

    up = http("GET", f"https://rest.uniprot.org/uniprotkb/{acc}.json").json()
    p = RAW / f"uniprot_{acc}.json"
    write_json(p, up)
    audit = up.get("entryAudit", {})
    manifest_add(p, "UniProtKB REST entry",
                 f"entry v{audit.get('entryVersion')}, sequence v{audit.get('sequenceVersion')}, updated {audit.get('lastAnnotationUpdateDate')}",
                 f"https://rest.uniprot.org/uniprotkb/{acc}.json", g)

    # entry/all times out (HTTP 408 "Query timed out") for some proteins; query each member
    # database used below on its own and merge the result lists.
    ip_url = f"https://www.ebi.ac.uk/interpro/api/entry/{{interpro,pfam,smart,cdd}}/protein/uniprot/{acc}/?page_size=200"
    ip = {"results": []}
    for db in ("interpro", "pfam", "smart", "cdd"):
        r = http("GET", ip_url.replace("{interpro,pfam,smart,cdd}", db))
        if r.status_code != 204:  # 204 = no entries from this database
            ip["results"].extend(r.json().get("results", []))
    p = RAW / f"interpro_{acc}.json"
    write_json(p, ip)
    manifest_add(p, "InterPro API entries matching the protein", "InterPro (current release at download)", ip_url, g)
    iu_url = IUPRED3.format(acc=acc)
    iu = http("GET", iu_url).json()
    p = RAW / f"iupred3_{acc}.json"
    write_json(p, iu)
    manifest_add(p, "IUPred3 web API, long disorder (score key 'iupred2' holds the IUPred3 long score)",
                 "IUPred3 (Erdos et al. 2021, NAR 49:W297)", iu_url, g)
    return entry, conf, up, ip, iu


def aa_int(s) -> int | None:
    m = re.search(r"(\d+)$", str(s or ""))
    return int(m.group(1)) if m else None


def main() -> None:
    res_rows, dom_rows, qc = [], [], []
    seqs = {}
    for g, info in GENES.items():
        acc = info["uniprot"]
        entry, conf, up, ip, iu = fetch(g, acc)
        seq = up["sequence"]["value"]
        seqs[g] = seq
        iu_score = iu["iupred2"]
        qc.append(f"{g}: IUPred3 sequence == UniProt: {iu['sequence'] == seq}; "
                  f"residues with IUPred3 long > 0.5: {sum(x > 0.5 for x in iu_score)}")
        gp4 = globplot(seq, polyorder=4, **WEBSERVER)
        gp2 = globplot(seq, polyorder=2, **WEBSERVER)
        for tag, res_gp in (("order 4", gp4), ("order 2", gp2)):
            qc.append(f"{g}: GlobPlot ({tag}) disorder: {', '.join(f'{a+1}-{b+1}' for a, b in res_gp[2]) or 'none'}; "
                      f"GlobDoms: {', '.join(f'{a+1}-{b+1}' for a, b in res_gp[1]) or 'none'}")
        for a, b in gp4[2]:
            dom_rows.append({"gene": g, "uniprot": acc, "source": "GlobPlot 2.3 port (order 4)", "type": "disorder (weak linkage)",
                             "name": "GlobPlot disorder", "accession": "", "start": a + 1, "end": b + 1})
        for a, b in gp4[1]:
            dom_rows.append({"gene": g, "uniprot": acc, "source": "GlobPlot 2.3 port (order 4)", "type": "GlobDom",
                             "name": "GlobPlot globular domain", "accession": "", "start": a + 1, "end": b + 1})
        qc.append(f"{g} {acc}: UniProt length {len(seq)}; AlphaFold {entry['entryId']} v{entry['latestVersion']} "
                  f"covers {entry['uniprotStart']}-{entry['uniprotEnd']}; AF sequence == UniProt: {entry['uniprotSequence'] == seq}; "
                  f"pLDDT residues: {len(conf['residueNumber'])}")

        # Feature intervals
        feats = []
        for f in up.get("features", []):
            if f["type"] not in UNIPROT_TYPES:
                continue
            s, e = f["location"]["start"].get("value"), f["location"]["end"].get("value")
            if s is None or e is None:
                continue
            name = f.get("description") or (f.get("ligand", {}) or {}).get("name") or f["type"]
            feats.append(("UniProt", f["type"], name, "", s, e))
        for r in ip.get("results", []):
            md = r["metadata"]
            if md["source_database"] not in {"interpro", "pfam", "smart", "cdd"}:
                continue
            for prot in r.get("proteins", []):
                for loc in prot.get("entry_protein_locations") or []:
                    for fr in loc.get("fragments", []):
                        feats.append((f"InterPro:{md['source_database']}", md["type"], md["name"], md["accession"],
                                      fr["start"], fr["end"]))
        raw = json.loads((RAW / f"gnomad_r4_{g}.json").read_text())
        rmc = raw.get("gnomad_v2_regional_missense_constraint") or {}
        rmc_regions = []
        for r in rmc.get("regions") or []:
            s, e = aa_int(r["aa_start"]), aa_int(r["aa_stop"])
            rmc_regions.append((s, e, r["obs_exp"], r["p_value"]))
            feats.append(("gnomAD v2 RMC", "regional missense constraint", f"obs/exp {r['obs_exp']:.2f}", "", s, e))
        for src, typ, name, accn, s, e in feats:
            dom_rows.append({"gene": g, "uniprot": acc, "source": src, "type": typ, "name": name,
                             "accession": accn, "start": s, "end": e})

        plddt = dict(zip(conf["residueNumber"], conf["confidenceScore"]))
        cat = dict(zip(conf["residueNumber"], conf["confidenceCategory"]))
        for i, aa in enumerate(seq, start=1):
            def names(pred):
                return ";".join(sorted({n for src, typ, n, a, s, e in feats if s <= i <= e and pred(src, typ, n)}))
            rm = [x for x in rmc_regions if x[0] is not None and x[0] <= i <= x[1]]
            p = plddt.get(i)
            res_rows.append({
                "gene": g, "uniprot": acc, "residue": i, "aa": aa,
                "plddt": p, "af_confidence_category": cat.get(i),
                "plddt_class": plddt_class(p) if p is not None else None,
                "uniprot_disordered": any(src == "UniProt" and typ == "Region" and n == "Disordered"
                                          and s <= i <= e for src, typ, n, a, s, e in feats),
                "uniprot_domain": names(lambda src, typ, n: src == "UniProt" and typ in DOMAIN_LIKE),
                "uniprot_region": names(lambda src, typ, n: src == "UniProt" and typ == "Region" and n != "Disordered"),
                "uniprot_compositional_bias": names(lambda src, typ, n: src == "UniProt" and typ == "Compositional bias"),
                "uniprot_binding_site": names(lambda src, typ, n: src == "UniProt" and typ in {"Binding site", "Active site"}),
                "pfam": names(lambda src, typ, n: src == "InterPro:pfam"),
                "interpro_domain": names(lambda src, typ, n: src == "InterPro:interpro" and typ in {"domain", "repeat"}),
                "iupred3_long": iu_score[i - 1],
                "iupred3_disordered": iu_score[i - 1] > 0.5,
                "globplot_dydx": round(float(gp4[0][i - 1]), 6),
                "globplot_weak_linkage": gp4[3][i - 1],
                "globplot_globdom": gp4[4][i - 1],
                "globplot_weak_linkage_order2": gp2[3][i - 1],
                "rmc_v2_obs_exp": rm[-1][2] if rm else None,
                "rmc_v2_p": rm[-1][3] if rm else None,
            })

    res = pd.DataFrame(res_rows)
    res.to_csv(DATA / "residue_features.tsv", sep="\t", index=False)
    pd.DataFrame(dom_rows).to_csv(DATA / "domains.tsv", sep="\t", index=False)

    # Reference-residue check: VEP ref amino acid vs UniProt canonical sequence
    for fname in ("clinvar_missense.tsv", "gnomad_missense.tsv"):
        path = DATA / fname
        if not path.exists():
            qc.append(f"{fname}: not found, check skipped")
            continue
        df = pd.read_csv(path, sep="\t")
        df = df[df.single_aa_missense == True]  # noqa: E712
        bad = df[[seqs[g][int(p) - 1] != r if 0 < int(p) <= len(seqs[g]) else True
                  for g, p, r in zip(df.gene, df.protein_pos, df.ref_aa)]]
        qc.append(f"{fname}: {len(df)} single-residue missense rows; {len(bad)} with VEP ref aa != UniProt residue")
    summ = res.groupby("gene").agg(length=("residue", "size"), mean_plddt=("plddt", "mean"),
                                   ordered=("plddt_class", lambda s: (s == "ordered").sum()),
                                   low=("plddt_class", lambda s: (s == "low").sum()),
                                   disordered=("plddt_class", lambda s: (s == "disordered").sum()),
                                   uniprot_disordered=("uniprot_disordered", "sum"),
                                   iupred3_disordered=("iupred3_disordered", "sum"),
                                   globplot_weak_linkage=("globplot_weak_linkage", "sum"))
    qc.append("\nResidues by pLDDT class (<50 disordered, 50-70 low, >=70 ordered) and other disorder labels:\n" + summ.round(1).to_string())
    (DATA / "qc_report.txt").write_text("\n".join(qc) + "\n")
    print("\n".join(qc))


if __name__ == "__main__":
    main()
