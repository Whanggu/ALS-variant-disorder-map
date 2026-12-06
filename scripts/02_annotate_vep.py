"""Step 02. Annotate variants on the canonical (MANE Select) transcript with Ensembl VEP REST,
then write tidy missense tables.

Input : data/raw/gnomad_r4_<GENE>.json (step 01)
Raw   : data/raw/vep_<GENE>.json (VEP REST answers, all transcripts)
Output: data/clinvar_missense.tsv   ClinVar variants that are missense on the MANE transcript
        data/gnomad_missense.tsv    gnomAD r4 variants that are missense on the MANE transcript
        data/variant_counts.tsv     row counts per gene and class

VEP is run on every ClinVar variant and on every gnomAD variant whose most severe consequence
(any transcript) is at least as severe as missense; a variant cannot be missense on the MANE
transcript otherwise.
"""
from __future__ import annotations

import json
import re
import time

import pandas as pd

from _common import DATA, GENES, RAW, VEP_REGION, http, manifest_add, write_json

AT_LEAST_MISSENSE = {
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained",
    "frameshift_variant", "stop_lost", "start_lost", "transcript_amplification",
    "feature_elongation", "feature_truncation", "inframe_insertion", "inframe_deletion",
    "missense_variant", "protein_altering_variant",
}
BATCH = 200

AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly",
       "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser",
       "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter"}


def vep(variant_ids: list[str]) -> list[dict]:
    out = []
    for i in range(0, len(variant_ids), BATCH):
        chunk = variant_ids[i:i + BATCH]
        lines = []
        for vid in chunk:
            c, p, r, a = vid.split("-")
            lines.append(f"{c} {p} {vid} {r} {a} . . .")
        resp = http("POST", VEP_REGION, headers={"Content-Type": "application/json", "Accept": "application/json"},
                    data=json.dumps({"variants": lines, "mane": 1, "canonical": 1, "uniprot": 1}))
        out.extend(resp.json())
        print(f"  VEP {min(i + BATCH, len(variant_ids))}/{len(variant_ids)}")
        time.sleep(0.2)
    return out


def clinvar_class(sig: str | None) -> str:
    s = (sig or "").strip().lower()
    if "conflicting" in s:
        return "Conflicting"
    head = re.split(r"[;,]", s)[0].strip()
    if head in {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}:
        return "P/LP"
    if head.startswith("uncertain significance"):
        return "VUS"
    if head in {"benign", "likely benign", "benign/likely benign"}:
        return "B/LB"
    return "Other"


def mane_annotation(rec: dict, mane: str) -> dict | None:
    for t in rec.get("transcript_consequences", []):
        if t.get("transcript_id") == mane:
            return t
    return None


def protein_fields(t: dict | None) -> dict:
    if t is None:
        return {"mane_consequence": None}
    cons = "&".join(t.get("consequence_terms", []))
    aa = t.get("amino_acids") or ""
    ref_aa, alt_aa = (aa.split("/") + [None])[:2] if "/" in aa else (aa or None, None)
    ps, pe = t.get("protein_start"), t.get("protein_end")
    single = bool(ref_aa and alt_aa and len(ref_aa) == 1 and len(alt_aa) == 1 and ps == pe)
    return {
        "mane_consequence": cons,
        "protein_pos": ps,
        "protein_end": pe,
        "ref_aa": ref_aa,
        "alt_aa": alt_aa,
        "aa_change": f"{ref_aa}{ps}{alt_aa}" if single else None,
        "hgvsp_vep": f"p.{AA3.get(ref_aa, ref_aa)}{ps}{AA3.get(alt_aa, alt_aa)}" if single else None,
        "codons": t.get("codons"),
        "cds_pos": t.get("cds_start"),
        "single_aa_missense": single,
        "sift_score": t.get("sift_score"),
        "sift_pred": t.get("sift_prediction"),
        "polyphen_score": t.get("polyphen_score"),
        "polyphen_pred": t.get("polyphen_prediction"),
        "swissprot": ";".join(t.get("swissprot", []) or []),
    }


def seq_type(d: dict | None, prefix: str) -> dict:
    d = d or {}
    filt = d.get("filters")
    return {f"{prefix}_ac": d.get("ac"), f"{prefix}_an": d.get("an"),
            f"{prefix}_filters": ";".join(filt) if filt else ("PASS" if d else None)}


def main() -> None:
    cv_rows, gn_rows, counts = [], [], []
    vep_version = None
    for g, info in GENES.items():
        raw = json.loads((RAW / f"gnomad_r4_{g}.json").read_text())
        gene = raw["gene"]
        cv = gene["clinvar_variants"]
        gv = gene["variants"]
        ids = sorted({v["variant_id"] for v in cv} |
                     {v["variant_id"] for v in gv if v.get("consequence") in AT_LEAST_MISSENSE})
        print(f"{g}: VEP on {len(ids)} variants")
        ann = vep(ids)
        vpath = RAW / f"vep_{g}.json"
        write_json(vpath, ann)
        manifest_add(vpath, "Ensembl VEP REST (POST /vep/homo_sapiens/region; mane=1, canonical=1, uniprot=1)",
                     "Ensembl REST (current release at download)", VEP_REGION,
                     f"{g}: {len(ann)} variants (all ClinVar + gnomAD with worst consequence >= missense)")
        by_id = {a["id"]: a for a in ann}
        missing = [i for i in ids if i not in by_id]
        if missing:
            print(f"  WARNING {g}: {len(missing)} variants without a VEP answer, e.g. {missing[:3]}")

        plp_ids = set()
        for v in cv:
            t = mane_annotation(by_id.get(v["variant_id"], {}), info["mane"])
            pf = protein_fields(t)
            if not (pf["mane_consequence"] and "missense_variant" in pf["mane_consequence"]):
                continue
            cls = clinvar_class(v["clinical_significance"])
            if cls == "P/LP":
                plp_ids.add(v["variant_id"])
            cv_rows.append({
                "gene": g, "variant_id": v["variant_id"], "chrom": v["chrom"], "pos": v["pos"],
                "ref": v["ref"], "alt": v["alt"], "transcript": info["mane"], "refseq": info["refseq"],
                **pf,
                "clinvar_variation_id": v["clinvar_variation_id"],
                "clinical_significance": v["clinical_significance"], "clinvar_class": cls,
                "gold_stars": v["gold_stars"], "review_status": v["review_status"],
                "in_gnomad": v["in_gnomad"], "hgvsc_gnomad": v["hgvsc"] if v["transcript_id"] == info["mane"] else None,
                "hgvsp_gnomad": v["hgvsp"] if v["transcript_id"] == info["mane"] else None,
                "clinvar_release": raw["clinvar_release_date"],
            })

        for v in gv:
            if v.get("consequence") not in AT_LEAST_MISSENSE:
                continue
            t = mane_annotation(by_id.get(v["variant_id"], {}), info["mane"])
            pf = protein_fields(t)
            if not (pf["mane_consequence"] and "missense_variant" in pf["mane_consequence"]):
                continue
            ex, ge = seq_type(v["exome"], "exome"), seq_type(v["genome"], "genome")
            pass_ac = 0
            for d in (v["exome"], v["genome"]):
                if d and not d.get("filters") and (d.get("ac") or 0) > 0:
                    pass_ac += d["ac"]
            joint = v.get("joint") or {}
            jac, jan = joint.get("ac"), joint.get("an")
            row = {
                "gene": g, "variant_id": v["variant_id"], "chrom": v["chrom"], "pos": v["pos"],
                "ref": v["ref"], "alt": v["alt"], "rsids": ";".join(v.get("rsids") or []),
                "transcript": info["mane"], "refseq": info["refseq"], **pf,
                **ex, **ge,
                "joint_ac": jac, "joint_an": jan, "joint_af": (jac / jan) if jac and jan else 0.0,
                "joint_filters": ";".join(joint.get("filters") or []) or ("PASS" if joint else None),
                "pass_ac": pass_ac, "flags": ";".join(v.get("flags") or []),
                "is_clinvar_plp": v["variant_id"] in plp_ids,
            }
            row["in_population_set"] = bool(pass_ac > 0 and not row["is_clinvar_plp"] and pf["single_aa_missense"])
            gn_rows.append(row)

    cv_df = pd.DataFrame(cv_rows)
    gn_df = pd.DataFrame(gn_rows)
    cv_df.to_csv(DATA / "clinvar_missense.tsv", sep="\t", index=False)
    gn_df.to_csv(DATA / "gnomad_missense.tsv", sep="\t", index=False)

    for g in GENES:
        c = cv_df[cv_df.gene == g]
        n = gn_df[gn_df.gene == g]
        counts.append({
            "gene": g,
            "clinvar_missense": len(c),
            "clinvar_PLP": int((c.clinvar_class == "P/LP").sum()),
            "clinvar_PLP_ge1star": int(((c.clinvar_class == "P/LP") & (c.gold_stars >= 1)).sum()),
            "clinvar_VUS": int((c.clinvar_class == "VUS").sum()),
            "clinvar_BLB": int((c.clinvar_class == "B/LB").sum()),
            "clinvar_conflicting": int((c.clinvar_class == "Conflicting").sum()),
            "clinvar_other": int((c.clinvar_class == "Other").sum()),
            "clinvar_PLP_unique_residues": int(c.loc[c.clinvar_class == "P/LP", "protein_pos"].nunique()),
            "gnomad_missense_all": len(n),
            "gnomad_missense_pass_ac_gt0": int((n.pass_ac > 0).sum()),
            "population_set": int(n.in_population_set.sum()),
            "population_set_af_lt_1e-4": int((n.in_population_set & (n.joint_af < 1e-4)).sum()),
            "gnomad_also_clinvar_PLP": int(n.is_clinvar_plp.sum()),
        })
    pd.DataFrame(counts).to_csv(DATA / "variant_counts.tsv", sep="\t", index=False)
    print(pd.DataFrame(counts).to_string(index=False))


if __name__ == "__main__":
    main()
