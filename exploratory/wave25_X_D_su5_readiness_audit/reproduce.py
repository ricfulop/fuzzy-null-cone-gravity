#!/usr/bin/env python3
"""Deterministic reproduction entry point for Wave 25 X-D1 cross-lab audit.

Usage:
  python3 -B reproduce.py           # full P1-P4 regeneration, figure draw, and handoff build
  python3 -B reproduce.py --check   # read-only verification against committed JSON outputs
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "lean") not in sys.path:
    sys.path.insert(0, str(HERE / "lean"))

import audit_p1_p3 as ap  # noqa: E402
import build_handoff as bh  # noqa: E402
import lean_verify as lv  # noqa: E402
import make_figures as mf  # noqa: E402


def _strict(val: str) -> None:
    raise ValueError(f"non-JSON constant {val}")


def _load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_strict)


def run_check() -> dict:
    gate = _load(HERE / "design_gate.json")
    saved_p13 = _load(HERE / "results" / "audit_p1_p3.json")
    saved_lean = _load(HERE / "results" / "lean_status.json")
    saved_ho = _load(HERE / "wave25_handoff.json")

    p1 = ap.run_p1_provenance_and_hygiene(gate)
    p2 = ap.independent_recompute_24i(gate)
    p3 = ap.run_p3_stress_and_variance(p2, gate)
    fresh_p13 = {"P1": p1, "P2": p2, "P3": p3}
    assert json.dumps(fresh_p13, sort_keys=True) == json.dumps(saved_p13, sort_keys=True), "P1-P3 drift"

    fresh_lean = lv.verify_all()
    assert json.dumps(fresh_lean, sort_keys=True) == json.dumps(saved_lean, sort_keys=True), "Lean status drift"

    assert saved_ho["verdict"] == bh.build()["verdict"], "Verdict drift"
    return saved_ho


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Verify outputs match fresh recomputation")
    args = parser.parse_args()
    if args.check:
        ho = run_check()
        print(json.dumps({"check": "PASS", "overall_verdict": ho["verdict"]["overall_verdict"]}, sort_keys=True))
        return

    ap.main()
    lv.verify_all()
    mf.main()
    ho = bh.build()
    print(json.dumps({"reproduced": "PASS", "overall_verdict": ho["verdict"]["overall_verdict"]}, sort_keys=True))


if __name__ == "__main__":
    main()
