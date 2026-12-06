"""Gate, reachability, mutation, and hygiene tests for Wave 25 Lane B5."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import b5_solver as B5
import verdict as V
BANNED = "".join(map(chr, (111, 114, 120)))


def _strict_load(path: Path):
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=V._reject_nan,
        object_pairs_hook=V._no_dup_pairs,
    )


def test_gate_frozen_and_strict_json():
    gate = _strict_load(HERE / "design_gate.json")
    assert gate["status"] == "FROZEN"
    assert gate["base_commit"] == "70cee3f"
    assert len(gate["stages"]) == 4
    assert gate["hygiene"]["remote_spend_usd"] == 0


def test_quarantine_not_ancestor():
    root = HERE.parent.parent
    if (root / ".git").exists():
        res = subprocess.run(
            ["git", "merge-base", "--is-ancestor", "c3c4dca", "HEAD"],
            cwd=root,
            capture_output=True,
        )
        assert res.returncode == 1
    else:
        # Isolated snapshot extraction: verify exact subset byte SHA-256 + 48f903c source pin
        inp_path = HERE / "inputs" / "b2_6_targets.json"
        assert hashlib.sha256(inp_path.read_bytes()).hexdigest() == B5.B2_SUBSET_SHA256
        inp = _strict_load(inp_path)
        assert inp["source_commit"] == "48f903c"
        assert inp["source_sha256"] == B5.B2_SOURCE_SHA256
        assert len(inp["polytopes"]) == 6


def test_all_verdict_classes_reachable():
    gate = V.load_gate()
    stages = list(gate["stages"].keys())
    all_pass = {k: "PASS" for k in stages}

    assert V.compute_verdict(
        all_pass, {"exchange_hit_found": True, "h3_minus_lcs_hit_found": False}, stages
    )["overall_verdict"] == "EXCHANGE_PFV_CHIRAL_HIT"

    assert V.compute_verdict(
        all_pass, {"exchange_hit_found": False, "h3_minus_lcs_hit_found": True}, stages
    )["overall_verdict"] == "H3_MINUS_SURVIVOR_ONLY"

    assert V.compute_verdict(
        all_pass, {"exchange_hit_found": False, "h3_minus_lcs_hit_found": False}, stages
    )["overall_verdict"] == "OBSTRUCTED_BOTH_MECHANISMS"

    with_open = dict(all_pass)
    with_open[stages[0]] = "OPEN"
    assert V.compute_verdict(
        with_open, {"exchange_hit_found": True, "h3_minus_lcs_hit_found": True}, stages
    )["overall_verdict"] == "INCOMPLETE"


def test_single_grade_and_flag_flip_mutations():
    gate = V.load_gate()
    stages = list(gate["stages"].keys())
    base = {k: "PASS" for k in stages}
    flags = {"exchange_hit_found": True, "h3_minus_lcs_hit_found": True}
    assert V.compute_verdict(base, flags, stages)["overall_verdict"] == "EXCHANGE_PFV_CHIRAL_HIT"

    # Flipping any stage to OPEN forces INCOMPLETE
    for s in stages:
        mut = copy.deepcopy(base)
        mut[s] = "OPEN"
        assert V.compute_verdict(mut, flags, stages)["overall_verdict"] == "INCOMPLETE"

    # Flipping exchange flag false switches to H3_MINUS_SURVIVOR_ONLY, then OBSTRUCTED
    f1 = {"exchange_hit_found": False, "h3_minus_lcs_hit_found": True}
    assert V.compute_verdict(base, f1, stages)["overall_verdict"] == "H3_MINUS_SURVIVOR_ONLY"
    f2 = {"exchange_hit_found": False, "h3_minus_lcs_hit_found": False}
    assert V.compute_verdict(base, f2, stages)["overall_verdict"] == "OBSTRUCTED_BOTH_MECHANISMS"


def test_hygiene_no_banned_token_and_valid_tsv():
    for path in HERE.rglob("*"):
        if path.is_dir() or "__pycache__" in path.parts or path.suffix == ".pyc":
            continue
        assert BANNED.encode() not in path.read_bytes().lower(), f"Banned token in {path}"
    for tsv_name in ("decisions.tsv", "sources.tsv"):
        lines = [ln for ln in (HERE / tsv_name).read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(lines) >= 2
        ids = [ln.split("\t")[0] for ln in lines[1:]]
        assert len(ids) == len(set(ids)), f"Duplicate IDs in {tsv_name}"
