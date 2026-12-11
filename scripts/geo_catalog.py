#!/usr/bin/env python3
"""Verify candidate GEO datasets: accession, organism, sample count, platform,
and per-sample group labels parsed from the official series_matrix metadata.

Usage:
    python 00_scripts/geo_catalog.py

Output:
    docs/geo_catalog_verified.tsv   (machine-readable, one row per sample)
    printed summary per dataset
"""
import gzip
import io
import json
import os
import re
import sys
import urllib.request

CANDIDATES = [
    # ICH bulk
    "GSE288102", "GSE266602", "GSE149317", "GSE290311", "GSE228222",
    "GSE162526", "GSE163256",
    # ICH single cell
    "GSE266873", "GSE333172", "GSE167593",
    # TBI single cell
    "GSE277487", "GSE175430", "GSE129927",
    "GSE318960", "GSE300113", "GSE327284",
]

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
FTPBASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/"


def fetch_json(url, timeout=40):
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return json.load(r)


def series_matrix_url(gse):
    num = int(re.sub(r"^GSE", "", gse))
    prefix = f"GSE{num // 1000:03d}nnn"
    return f"{FTPBASE}{prefix}/{gse}/matrix/{gse}_series_matrix.txt.gz"


def get_summary(uids):
    url = f"{EUTILS}?db=gds&id={','.join(uids)}&retmode=json"
    return fetch_json(url)["result"]


def parse_sample_metadata(gse):
    """Stream the series matrix and collect !Sample_* header lines only."""
    url = series_matrix_url(gse)
    meta = {}
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=90) as r:
            raw = r.read()
        text = gzip.GzipFile(fileobj=io.BytesIO(raw)).read().decode("utf-8", "replace")
        for line in text.splitlines():
            if line.startswith("!Sample_"):
                parts = line.rstrip("\r").split("\t")
                key = parts[0][1:]  # e.g. 'Sample_title'
                meta[key] = [p.strip('"') for p in parts[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                break
    except Exception as e:
        meta["_error"] = [str(e)]
    return meta


def main():
    uids = [str(200000000 + int(g[3:])) for g in CANDIDATES]
    summaries = {}
    for i in range(0, len(uids), 10):
        summaries.update(get_summary(uids[i:i + 10]))

    rows = []
    print(f"{'GSE':<12} {'status':<8} {'organism':<18} {'n':<5} {'groups (from Sample_title)'}")
    print("-" * 110)
    for gse in CANDIDATES:
        uid = str(200000000 + int(gse[3:]))
        s = summaries.get(uid, {})
        meta = parse_sample_metadata(gse)
        if "_error" in meta:
            status = "ERROR"
            titles = [meta["_error"][0]]
            chars = []
        else:
            status = "OK" if s.get("accession") else "NOTFOUND"
            titles = meta.get("Sample_title", [])
            chars = [v for k, v in meta.items() if k.startswith("Sample_characteristics")]
        org = s.get("taxon", "?")
        n = s.get("n_samples", len(titles))
        gtxt = "; ".join(titles[:6]) + (" ..." if len(titles) > 6 else "")
        print(f"{gse:<12} {status:<8} {org:<18} {str(n):<5} {gtxt}")
        for j, t in enumerate(titles):
            rows.append({
                "gse": gse,
                "sample_index": j + 1,
                "gsm": (meta.get("Sample_geo_accession", [""] * len(titles)) + [""] * len(titles))[j],
                "title": t,
                "characteristics": " | ".join(c[j] for c in chars if j < len(c)),
                "source": (meta.get("Sample_source_name_ch1", [""] * len(titles)) + [""] * len(titles))[j],
                "organism": org,
                "n_samples": n,
                "platform": s.get("gpl", ""),
                "status": status,
            })

    out = os.path.join("docs", "geo_catalog_verified.tsv")
    if rows:
        keys = list(rows[0].keys())
        with open(out, "w", encoding="utf-8") as fh:
            fh.write("\t".join(keys) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[k]).replace("\t", " ").replace("\n", " ") for k in keys) + "\n")
        print(f"\n[OK] per-sample metadata written: {out} ({len(rows)} rows)")


if __name__ == "__main__":
    sys.exit(main())
