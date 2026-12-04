#!/usr/bin/env python3
"""Consolidate the Wave 14 Gate 1 audit into audit_summary.json.

Sources (each counted once; a finding ID seen in an earlier area is dropped later):
  1. audit_track4_front_a/findings_front_a.md        (summary table)
  2. audit_track4_front_bc/findings_front_bc.md      (summary table)
  3. audit_citations/citation_evidence.json          (findings list)
  4. audit_revphys_paper2/findings_revphys_paper2.md (summary table)
  5. audit_lead/findings_lead.md                     (summary table)

A summary table is the first Markdown table whose header row has an "ID" column
and a "Severity" column. Severity cells are normalized by stripping Markdown
emphasis and must be one of CRITICAL / MAJOR / MINOR / VERIFIED_PASS.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "audit_summary.json"
SEV = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS")

AREAS = [
    {"name": "Track 4 Front A: Kerr Teukolsky and GWOSC echoes", "short": "T4 Front A",
     "kind": "md", "path": "audit_track4_front_a/findings_front_a.md", "auditor": "claude-opus-5.5 sub-audit"},
    {"name": "Track 4 Fronts B+C and Track 4 Lean", "short": "T4 Fronts B+C",
     "kind": "md", "path": "audit_track4_front_bc/findings_front_bc.md", "auditor": "claude-opus-5.5 sub-audit"},
    {"name": "Paper II v0.5.3 citations (Reverse Physics sources)", "short": "P2 citations",
     "kind": "json", "path": "audit_citations/citation_evidence.json", "auditor": "lead (claude-opus-5.5)"},
    {"name": "Reverse-Physics lattice v1 and Paper II v0.5.3", "short": "RevPhys + P2",
     "kind": "md", "path": "audit_revphys_paper2/findings_revphys_paper2.md", "auditor": "claude-fable-5.2 sub-audit"},
    {"name": "Lead: ancestry, lattice obligations, brief framing", "short": "Lead",
     "kind": "md", "path": "audit_lead/findings_lead.md", "auditor": "lead (claude-opus-5.5)"},
]


def _clean(cell: str) -> str:
    return cell.replace("**", "").replace("`", "").strip()


def _cells(line: str) -> list[str]:
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    # split on pipes not escaped as \|
    parts = re.split(r"(?<!\\)\|", s)
    return [p.strip() for p in parts]


def parse_md_table(path: Path) -> list[dict]:
    lines = path.read_text(encoding="utf-8").splitlines()
    for i, ln in enumerate(lines):
        if not ln.lstrip().startswith("|"):
            continue
        head = [c.lower() for c in _cells(ln)]
        if "id" not in head or "severity" not in head:
            continue
        i_id, i_sev = head.index("id"), head.index("severity")
        prefer = [k for k, h in enumerate(head) if h in ("finding", "claim audited")]
        i_txt = prefer[0] if prefer else next(
            (k for k, h in enumerate(head) if k not in (i_id, i_sev)), None)
        rows = []
        for ln2 in lines[i + 2:]:
            if not ln2.lstrip().startswith("|"):
                break
            c = _cells(ln2)
            fid = _clean(c[i_id])
            sev = _clean(c[i_sev]).upper().replace(" ", "_")
            if not fid or fid.startswith("("):
                raise ValueError(f"{path}: non-ID row {c[i_id]!r}")
            if sev not in SEV:
                raise ValueError(f"{path}: bad severity {c[i_sev]!r} for {fid}")
            title = c[i_txt] if i_txt is not None else ""
            rows.append({"id": fid, "severity": sev, "title": title[:240]})
        return rows
    raise ValueError(f"{path}: no ID/Severity summary table found")


def parse_citations(path: Path) -> list[dict]:
    d = json.loads(path.read_text(encoding="utf-8"))
    return [{"id": f["id"], "severity": f["severity"], "title": f["summary"][:240]} for f in d["findings"]]


def main() -> dict:
    seen: dict[str, str] = {}
    areas = []
    dropped = []
    for a in AREAS:
        p = HERE / a["path"]
        rows = parse_md_table(p) if a["kind"] == "md" else parse_citations(p)
        kept = []
        for r in rows:
            if r["id"] in seen:
                dropped.append({"id": r["id"], "area": a["short"], "kept_in": seen[r["id"]]})
                continue
            seen[r["id"]] = a["short"]
            kept.append(r)
        counts = {s: sum(1 for r in kept if r["severity"] == s) for s in SEV}
        areas.append({"name": a["name"], "short": a["short"], "auditor": a["auditor"],
                      "source": a["path"], "finding_ids": [r["id"] for r in kept],
                      "findings": kept, "counts": counts})
    totals = {s: sum(a["counts"][s] for a in areas) for s in SEV}
    out = {"taxonomy": list(SEV), "areas": areas, "totals": totals,
           "n_findings": sum(totals.values()), "duplicates_dropped": dropped}
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = main()
    for a in res["areas"]:
        print(f"{a['short']:>14}: " + "  ".join(f"{k}={v}" for k, v in a["counts"].items()))
    print(f"{'TOTAL':>14}: " + "  ".join(f"{k}={v}" for k, v in res["totals"].items()),
          f"(n={res['n_findings']}, dropped duplicates={len(res['duplicates_dropped'])})")
