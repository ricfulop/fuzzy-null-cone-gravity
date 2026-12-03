"""Title-only DESI release check that never prints or stores abstracts or page bodies.

Usage: python -I release_titles.py <outdir>
Fetches the DESI release index and arXiv Atom listings into memory and extracts only
release labels, titles, ids and dates. A title counts as a DESI DR3-or-later hit when a
DESI release label >= 3 (DR3+, Data Release 3+, Y4+/Year 4+, five-year, final) is attached
to "DESI" in the title. In any such title every digit outside the release label is masked.
Raw responses are hashed and discarded, never saved.
"""
import hashlib
import json
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

OUT = Path(sys.argv[1])
UA = {"User-Agent": "research-metadata-check/1.0"}
LABEL = r"(?:DR\s?\d+|Data\s+Release\s+\d+|Y\d|Year[- ]?\d|five[- ]year|5[- ]year|final[- ]year|full[- ]survey)"
DESI_LABEL = re.compile(r"DESI(?:[- ]?(?:Legacy\s+Imaging\s+Surveys?))?\s*(?:\(?\s*)(" + LABEL + r")", re.I)
ANY_LABEL = re.compile(LABEL, re.I)


def label_rank(label):
    m = re.search(r"(\d+)", label)
    if m:
        return int(m.group(1))
    return 5  # five-year / final / full-survey wording


def fetch(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60) as resp:
        data = resp.read()
    return data, hashlib.sha256(data).hexdigest()


def classify(title):
    desi_labels = [m.group(1) for m in DESI_LABEL.finditer(title)]
    hit = any(label_rank(lab) >= 3 for lab in desi_labels)
    shown = title
    if hit:
        keep = [(m.start(), m.end()) for m in ANY_LABEL.finditer(title)]
        chars = list(title)
        for i, ch in enumerate(chars):
            if ch.isdigit() and not any(a <= i < b for a, b in keep):
                chars[i] = "#"
        shown = "".join(chars)
    return desi_labels, hit, shown


def desi_index():
    url = "https://data.desi.lbl.gov/doc/releases/"
    data, digest = fetch(url)
    text = data.decode("utf-8", "replace")
    labels = sorted(set(re.findall(r"\b(EDR|DR\d+|Data Release \d+|Early Data Release)\b", text)))
    # DESI's own spectroscopic releases are EDR, DR1, DR2, ...; Legacy Imaging DR9/DR10 are imaging.
    spectro = sorted(set(re.findall(r"DESI\s+(DR\d+|Data Release \d+)", text)))
    return {"url": url, "sha256_of_response": digest, "release_labels_seen": labels,
            "labels_attached_to_DESI": spectro}


def arxiv(query, n):
    url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode(
        {"search_query": query, "max_results": n, "sortBy": "submittedDate", "sortOrder": "descending"})
    data, digest = fetch(url)
    ns = {"a": "http://www.w3.org/2005/Atom"}
    root = ET.fromstring(data)
    rows = []
    for entry in root.findall("a:entry", ns):
        title = " ".join(entry.findtext("a:title", "", ns).split())
        ident = entry.findtext("a:id", "", ns).rsplit("/", 1)[-1]
        date = entry.findtext("a:published", "", ns)[:10]
        labels, hit, shown = classify(title)
        rows.append({"id": ident, "published": date, "desi_release_labels_in_title": labels,
                     "desi_dr3_or_later_title": hit, "title": shown})
    return {"query": query, "url": url, "sha256_of_response": digest, "n_entries": len(rows), "entries": rows}


QUERIES = {
    "desi_titles_recent_100": ("ti:DESI", 100),
    "desi_bao_titles": ("ti:DESI AND (ti:baryon OR ti:BAO)", 50),
    "ti_DESI_DR3": ('ti:"DESI DR3"', 50),
    "ti_DESI_DR4": ('ti:"DESI DR4"', 50),
    "ti_DESI_DR5": ('ti:"DESI DR5"', 50),
    "ti_DESI_and_data_release_3": ('ti:DESI AND ti:"Data Release 3"', 50),
    "ti_DESI_and_year5": ('ti:DESI AND (ti:"Year 5" OR ti:"five-year" OR ti:"Y5" OR ti:"final")', 50),
    "abs_DESI_DR3_titles_only": ('abs:"DESI DR3"', 50),
}

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    result = {
        "access_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "policy": ("Titles, ids, dates and release labels only. Abstracts and page bodies were parsed in memory "
                   "and discarded; any DESI DR3-or-later title has digits outside release labels masked."),
        "desi_index": desi_index(),
        "arxiv": {key: arxiv(q, n) for key, (q, n) in QUERIES.items()},
    }
    hits = sorted({(e["id"], e["published"], e["title"]) for v in result["arxiv"].values()
                   for e in v["entries"] if e["desi_dr3_or_later_title"]})
    result["desi_dr3_or_later_title_hits"] = [{"id": i, "published": d, "masked_title": t} for i, d, t in hits]
    labels = sorted({lab for v in result["arxiv"].values() for e in v["entries"] for lab in e["desi_release_labels_in_title"]})
    result["desi_release_labels_seen_in_titles"] = labels
    (OUT / "release_status_check.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    print("access", result["access_utc"])
    print("DESI index labels:", result["desi_index"]["release_labels_seen"], "| DESI-attached:", result["desi_index"]["labels_attached_to_DESI"])
    for k, v in result["arxiv"].items():
        print(k, v["n_entries"])
    print("DESI release labels in titles:", labels)
    print("DESI DR3-or-later title hits:", len(hits))
    for h in hits:
        print(h)
