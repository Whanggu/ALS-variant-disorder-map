"""Shared settings and helpers for the numbered pipeline scripts.

Paths are relative to the repository root (the folder that holds scripts/ and data/).
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RAW = DATA / "raw"
MANIFEST = DATA / "data_manifest.tsv"
RAW.mkdir(parents=True, exist_ok=True)

TODAY = dt.date.today().isoformat()

# Core genes. Canonical transcript = MANE Select (also gnomAD's canonical transcript).
GENES = {
    "SOD1":   {"uniprot": "P00441", "mane": "ENST00000270142", "refseq": "NM_000454.5"},
    "TARDBP": {"uniprot": "Q13148", "mane": "ENST00000240185", "refseq": "NM_007375.4"},
    "FUS":    {"uniprot": "P35637", "mane": "ENST00000254108", "refseq": "NM_004960.4"},
    "VCP":    {"uniprot": "P55072", "mane": "ENST00000358901", "refseq": "NM_007126.5"},
}

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
VEP_REGION = "https://rest.ensembl.org/vep/homo_sapiens/region"

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "als-variant-mapping/0.1 (research pipeline)"})


def http(method: str, url: str, *, tries: int = 6, **kw) -> requests.Response:
    """HTTP call with retries for 429/5xx and transient errors."""
    kw.setdefault("timeout", 180)
    for i in range(tries):
        try:
            r = SESSION.request(method, url, **kw)
        except requests.RequestException as e:  # network hiccup
            if i == tries - 1:
                raise
            time.sleep(2 ** i)
            continue
        if r.status_code == 429 or r.status_code >= 500:
            wait = float(r.headers.get("Retry-After", 2 ** i))
            time.sleep(wait)
            continue
        # InterPro sometimes answers 200 with {"detail": "Query timed out"}
        if r.headers.get("content-type", "").startswith("application/json"):
            try:
                body = r.json()
            except ValueError:
                body = None
            if isinstance(body, dict) and "timed out" in str(body.get("detail", "")).lower():
                time.sleep(2 ** i)
                continue
        r.raise_for_status()
        return r
    raise RuntimeError(f"{method} {url} failed after {tries} tries")


def gnomad_query(query: str) -> dict:
    r = http("POST", GNOMAD_API, json={"query": query})
    j = r.json()
    if j.get("errors"):
        raise RuntimeError(j["errors"])
    return j["data"]


def write_json(path: Path, obj) -> None:
    path.write_text(json.dumps(obj, indent=1))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


MANIFEST_COLS = ["file", "source", "release_or_version", "downloaded", "url_or_query", "sha256", "notes"]


def manifest_add(path: Path, source: str, version: str, url: str, notes: str = "") -> None:
    """Add or replace the manifest row for `path` (keyed on the repo-relative file path)."""
    rel = path.resolve().relative_to(ROOT).as_posix()
    rows = []
    if MANIFEST.exists():
        with open(MANIFEST, newline="") as f:
            rows = [r for r in csv.DictReader(f, delimiter="\t") if r["file"] != rel]
    rows.append({"file": rel, "source": source, "release_or_version": version, "downloaded": TODAY,
                 "url_or_query": url, "sha256": sha256(path), "notes": notes})
    with open(MANIFEST, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MANIFEST_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
