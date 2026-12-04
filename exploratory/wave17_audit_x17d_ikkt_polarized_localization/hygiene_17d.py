"""X17D Probe 6: byte-level hygiene of every Track 17D file (read-only via git show at 7b7c4ac).

For each file: count C0 control bytes other than TAB/LF (FF, CR, BS, ...), locate them with context,
and, for Markdown, count inline-math spans and TeX command names that appear inside $...$ WITHOUT
their leading backslash (the signature of a JSON-escape decode that consumed '\\f', '\\r', '\\b' and
dropped other backslashes).  Also records ancestry facts.  Writes results/hygiene_17d.json.
"""
from __future__ import annotations

import json
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
COMMIT = "7b7c4ac1a5a345471edb6777768ae80fc818e019"
FOLDER = "exploratory/wave17_track17d_ikkt_polarized_localization"
TEX_WORDS = ("frac", "mathrm", "delta", "sum", "prod", "Omega", "sqrt", "pi", "langle", "rangle", "left", "right",
             "bigoplus", "operatorname", "quad", "cdot", "times", "leq", "geq", "alpha", "phi", "infty", "log")
NAMES = {8: "BS", 9: "TAB", 10: "LF", 12: "FF", 13: "CR"}


def git(*args, text=True):
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True,
                         check=True).stdout.strip()
    return subprocess.run(["git", *args], cwd=top, capture_output=True, text=text)


def main():
    files = git("ls-tree", "-r", "--name-only", COMMIT, FOLDER).stdout.split()
    rows = {}
    for path in files:
        blob = git("show", f"{COMMIT}:{path}", text=False).stdout
        name = os.path.basename(path)
        if name.endswith((".png", ".pdf")):
            rows[name] = {"binary": True, "bytes": len(blob)}
            continue
        ctrl = [(i, b) for i, b in enumerate(blob) if b < 32 and b not in (9, 10)]
        counts = {}
        hits = []
        for i, b in ctrl:
            counts[NAMES.get(b, f"0x{b:02x}")] = counts.get(NAMES.get(b, f"0x{b:02x}"), 0) + 1
            hits.append({"offset": i, "byte": NAMES.get(b, f"0x{b:02x}"),
                         "context_after": blob[i + 1:i + 12].decode("utf-8", "replace")})
        row = {"bytes": len(blob), "control_counts": counts, "control_hits": hits}
        if name.endswith(".md"):
            text = blob.decode("utf-8", "replace")
            spans = re.findall(r"\$[^$\n]+\$", text)
            bare = {w: sum(len(re.findall(r"(?<![\\A-Za-z])" + w + r"(?![A-Za-z])", s)) for s in spans)
                    for w in TEX_WORDS}
            row.update({"math_spans": len(spans), "spans_with_backslash": sum("\\" in s for s in spans),
                        "bare_tex_words_in_math": {w: n for w, n in bare.items() if n}})
        rows[name] = row
    anc = {c: git("merge-base", "--is-ancestor", c, COMMIT).returncode for c in ("35f67a9", "c3c4dca", "a0a5f68", "417c8be")}
    out = {"commit": COMMIT, "files": rows,
           "ancestry_exit_codes_vs_7b7c4ac": anc,
           "files_with_control_bytes": sorted(n for n, r in rows.items() if r.get("control_counts"))}
    with open(os.path.join(HERE, "results", "hygiene_17d.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    for n, r in rows.items():
        if r.get("control_counts") or r.get("bare_tex_words_in_math"):
            print(n, r.get("control_counts"), r.get("math_spans"), r.get("spans_with_backslash"),
                  r.get("bare_tex_words_in_math"))
            for h in r.get("control_hits", []):
                print("   ", h["offset"], h["byte"], repr(h["context_after"]))
    print("ancestry", anc)


if __name__ == "__main__":
    main()
