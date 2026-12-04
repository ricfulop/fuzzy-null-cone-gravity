#!/usr/bin/env python3
"""Probe 6: deliverable hygiene of the audited Gate 5/6 folder at commit 90ccf20.

Checks, on the committed bytes (git archive into a temporary directory):
  * case-insensitive count of the banned three-letter token in every file (the audited test is case-sensitive);
  * fonts embedded in each committed PDF (pdffonts);
  * strict JSON parse (no NaN / Infinity) of every committed .json;
  * duplicate rows in decisions.tsv.
No audited module is imported or executed.

Usage: python3 p6_hygiene_audited.py   (writes p6_hygiene_results.json, a few seconds)
"""

from __future__ import annotations

import json
import os
import subprocess
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT = HERE / "p6_hygiene_results.json"
GATE6 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
G6DIR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology"
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def strict_json(path: Path):
    def bad(x):
        raise ValueError(f"non-finite constant {x}")
    try:
        json.loads(path.read_text(), parse_constant=bad)
        return True
    except ValueError:
        return False


def main():
    res = {"probe": "P6 audited-folder hygiene", "commit": GATE6, "imports_from_audited_code": 0}
    with tempfile.TemporaryDirectory(dir=os.environ.get("W15_TMP")) as td:
        td = Path(td)
        arch = subprocess.run(["git", "-C", str(REPO), "archive", GATE6, "--", G6DIR], capture_output=True, check=True).stdout
        (td / "a.tar").write_bytes(arch)
        with tarfile.open(td / "a.tar") as t:
            t.extractall(td, filter="data")
        root = td / G6DIR
        files = sorted(p for p in root.rglob("*") if p.is_file())
        res["n_files"] = len(files)
        hits = {str(p.relative_to(root)): p.read_bytes().lower().count(TOKEN) for p in files}
        res["token_hits_case_insensitive_total"] = sum(hits.values())
        res["token_hits_by_file"] = {k: v for k, v in hits.items() if v}
        fonts = {}
        for p in files:
            if p.suffix == ".pdf":
                out = subprocess.run([PDFFONTS, str(p)], capture_output=True, text=True).stdout.splitlines()[2:]
                fonts[str(p.relative_to(root))] = sorted({ln.split()[0].split("+")[-1] for ln in out if ln.strip()})
        res["pdf_fonts"] = fonts
        res["pdf_fonts_arial_only"] = all(set(v) <= {"ArialMT", "Arial-BoldMT"} for v in fonts.values()) and bool(fonts)
        js = {str(p.relative_to(root)): strict_json(p) for p in files if p.suffix == ".json"}
        res["strict_json"] = js
        res["strict_json_all"] = all(js.values())
        rows = (root / "decisions.tsv").read_text().splitlines()
        res["decisions_rows"] = len(rows)
        res["decisions_duplicate_rows"] = len(rows) - len(set(rows))
    OUT.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
