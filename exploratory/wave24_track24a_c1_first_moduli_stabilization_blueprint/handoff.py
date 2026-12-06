"""Build and validate wave24_handoff.json.

build() derives every field from committed files (results/*.json, scores, report, Lean check, ledger) and the
verdict code.  validate(h) returns a list of (field, problem) pairs: each field has its own check, so a change
to any single field is detected (tests/test_handoff.py mutates every field once).
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

import scores
import verdict as vd

HERE = Path(__file__).resolve().parent
OUT = HERE / "wave24_handoff.json"

BRANCH = "research/wave24-track24a-c1-first-moduli-stabilization-blueprint-2026-12-04"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
TASK0 = "d8c297fc92701be3151723661dd758535cfb83d1"
LABELS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
CORE_LINK_3 = ("OPEN: C1 not met by any candidate; no C1 witness. Mechanism verdicts KKLT HOLD, HET HOLD, "
               "IIA_NG HOLD (verdict.py).")
DOD_GATE_MOVED = ("Core Link 3 (C1) moved on mechanism only: the K3 route (favorable small-W0 KKLT plus a "
                  "sequestered chiral D3 sector) is identified with a costed pre-flight and stop rule; scoped "
                  "NO-GOs recorded for K1, K2 (literal G3), A1, A2, A3; no vacuum-level gate moved.")
BEST_ROUTE = {"candidate": "K3", "variant": "K3a (MMNS-type moderate W0, SUSY AdS for C1)",
              "preflight_core_hours": 6.0, "preflight_cap_core_hours": 10.0,
              "stop_rule": "wave25_blueprint.md, section 'Stop rule'", "gpu": False}
FLIPS = [
    {"candidate": "K2", "gate": "G3", "to": "CONDITIONAL", "reason": "count the intended uplift anti-D3 in G3"},
    {"candidate": "H1", "gate": "G2", "to": "FAIL", "reason": "B_i = 0 (Beasley-Witten cancellation)"},
    {"candidate": "H1", "gate": "G1", "to": "CONDITIONAL", "reason": "W0 = -0.005 gives g_s = 0.316"},
    {"candidate": "A1", "gate": "G5", "to": "CONDITIONAL", "reason": "if a chiral sector existed"},
    {"candidate": "K1", "gate": "G4", "to": "CONDITIONAL", "reason": "if the D51 relative modulus were lifted"},
]
FIELDS = ("track", "branch", "base_commit", "design_gate_commit", "design_gate_sha256", "rubric_sha256",
          "verdict_line", "mechanism_verdicts", "candidates", "ranked", "c1_witness", "best_route",
          "tier_compatibility", "grade_flips", "severity_tally", "core_link_3", "dod_gate_moved", "uplift_status",
          "lean", "cpu_core_hours", "remote_spend_usd", "pushed", "pr_opened", "gpu_spec", "duplicates_track_24c",
          "results_sha256", "scores_tsv_sha256", "report_sha256", "blueprint_sha256", "decisions_sha256")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def severity_tally(text: str) -> dict:
    return {k: len(re.findall(r"^- \*\*\[%s\] " % k, text, flags=re.M)) for k in LABELS}


def ledger_core_hours() -> float:
    with (HERE / "compute_ledger.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return round(sum(float(r["cpu_seconds"]) for r in rows) / 3600.0, 3)


def _summary():
    rows, summary, ranked, mech = scores.finalize(scores.candidates())
    return summary, ranked, mech


def _flips(summary):
    out = []
    for f in FLIPS:
        g = dict(summary[f["candidate"]]["grades"])
        before = vd.verdict_for_grades(g)[0]
        frm = g[f["gate"]]
        g[f["gate"]] = f["to"]
        out.append({**f, "from": frm, "verdict_before": before, "verdict_after": vd.verdict_for_grades(g)[0]})
    return out


def _lean():
    rec = json.loads((HERE / "results" / "lean_check.json").read_text())
    return {"file": rec["file"], "sha256": sha(HERE / rec["file"]), "n_theorems": rec["n_theorems"],
            "n_mutations": len(rec["mutations"]), "n_mutations_killed": rec["n_mutations_killed"],
            "warnings": rec["warnings"], "sorry": rec["sorry"], "axioms_ok": rec["axioms_ok"], "ok": rec["ok"]}


def build() -> dict:
    summary, ranked, mech = _summary()
    cands = {k: {"family": v["family"], "grades": v["grades"], "verdict": v["verdict"], "score": v["score"],
                 "named_computation": v["named_computation"], "scored": v["scored"]} for k, v in summary.items()}
    g7 = {k: v["grades"]["G7"] for k, v in summary.items()}
    return {
        "track": "24A",
        "branch": BRANCH,
        "base_commit": BASE,
        "design_gate_commit": TASK0,
        "design_gate_sha256": sha(HERE / "design_gate.json"),
        "rubric_sha256": sha(HERE / "rubric.json"),
        "verdict_line": (f"No candidate reaches C1; mechanisms KKLT {mech['KKLT']}, HET {mech['HET']}, "
                         f"IIA_NG {mech['IIA_NG']}; no GO; best route {BEST_ROUTE['candidate']}"),
        "mechanism_verdicts": mech,
        "candidates": cands,
        "ranked": ranked,
        "c1_witness": False,
        "best_route": BEST_ROUTE,
        "tier_compatibility": {
            "M02_reachable": sorted(k for k, v in g7.items() if v in ("PASS", "CONDITIONAL")),
            "M02_incompatible_in_control": sorted(k for k, v in g7.items() if v == "FAIL"),
            "strict_tier_A": [],
        },
        "grade_flips": _flips(summary),
        "severity_tally": severity_tally((HERE / "report.md").read_text()),
        "core_link_3": CORE_LINK_3,
        "dod_gate_moved": DOD_GATE_MOVED,
        "uplift_status": {k: v["uplift_status"] for k, v in summary.items()},
        "lean": _lean(),
        "cpu_core_hours": ledger_core_hours(),
        "remote_spend_usd": 0,
        "pushed": False,
        "pr_opened": False,
        "gpu_spec": None,
        "duplicates_track_24c": False,
        "results_sha256": {p.name: sha(p) for p in sorted((HERE / "results").glob("*.json"))},
        "scores_tsv_sha256": sha(HERE / "scores.tsv"),
        "report_sha256": sha(HERE / "report.md"),
        "blueprint_sha256": sha(HERE / "wave25_blueprint.md"),
        "decisions_sha256": sha(HERE / "decisions.tsv"),
    }


def validate(h: dict) -> list:
    exp = build()
    errs = []
    if set(h) != set(FIELDS):
        errs.append(("_keys", f"fields differ: {sorted(set(h) ^ set(FIELDS))}"))
    for f in FIELDS:
        if f not in h:
            continue
        v = h[f]
        if v != exp[f]:
            errs.append((f, "differs from the value derived from committed files"))
        # semantic checks, independent of build()
        if f == "candidates" and isinstance(v, dict):
            for k, c in v.items():
                try:
                    if vd.verdict_for_grades(c["grades"])[0] != c["verdict"]:
                        errs.append((f, f"{k}: verdict not from verdict.py"))
                    if vd.weighted_score(c["grades"]) != c["score"]:
                        errs.append((f, f"{k}: score not from rubric"))
                except (KeyError, TypeError, ValueError) as e:
                    errs.append((f, f"{k}: malformed ({e})"))
        if f == "c1_witness" and v is not False:
            errs.append((f, "no candidate is a C1 witness"))
        if f == "remote_spend_usd" and v != 0:
            errs.append((f, "spend must be 0"))
        if f in ("pushed", "pr_opened", "duplicates_track_24c") and v is not False:
            errs.append((f, "must be false"))
        if f == "gpu_spec" and v is not None:
            errs.append((f, "no GPU spec is justified"))
        if f == "cpu_core_hours" and not (isinstance(v, (int, float)) and 0 <= v <= 16):
            errs.append((f, "outside the 16 core-hour cap"))
        if f == "best_route" and isinstance(v, dict):
            cand = h.get("candidates", {}).get(v.get("candidate"), {})
            if cand.get("verdict") == "NO-GO (scoped)":
                errs.append((f, "best route cannot be a NO-GO candidate"))
            if not (0 < v.get("preflight_core_hours", -1) <= v.get("preflight_cap_core_hours", 0) <= 16):
                errs.append((f, "pre-flight cost must be positive and within its cap"))
        if f == "grade_flips" and isinstance(v, list):
            for fl in v:
                try:
                    g = dict(h["candidates"][fl["candidate"]]["grades"])
                    g[fl["gate"]] = fl["to"]
                    if vd.verdict_for_grades(g)[0] != fl["verdict_after"]:
                        errs.append((f, f"{fl['candidate']}: flip verdict not from verdict.py"))
                except (KeyError, TypeError, ValueError) as e:
                    errs.append((f, f"malformed flip ({e})"))
        if f == "lean" and isinstance(v, dict) and not (v.get("ok") and v.get("n_mutations_killed", 0) >= 3):
            errs.append((f, "Lean check must pass with >= 3 live mutations"))
    return errs


def write():
    h = build()
    errs = validate(h)
    if errs:
        raise RuntimeError(f"handoff invalid: {errs}")
    OUT.write_text(json.dumps(h, indent=1, allow_nan=False) + "\n")
    return h


if __name__ == "__main__":
    h = write()
    print("handoff written:", h["verdict_line"])
