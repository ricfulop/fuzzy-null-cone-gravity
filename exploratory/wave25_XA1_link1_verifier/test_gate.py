"""Frozen gate, reachability, mutation, and hygiene tests for wave25_XA1_link1_verifier."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess

import pytest

import verdict as V

HERE = Path(__file__).resolve().parent
BANNED = "".join(map(chr, (111, 114, 120)))


def _strict_load(path: Path):
    def bad(x):
        raise ValueError(f"Non-RFC-8259 constant: {x}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=bad)


def test_gate_frozen_and_strict_json():
    gate = _strict_load(HERE / "design_gate.json")
    assert gate["status"] == "FROZEN"
    assert gate["base_commit"] == "70cee3f"
    assert len(gate["probes"]) == 6
    assert gate["hygiene"]["remote_spend_usd"] == 0


def test_quarantine_not_ancestor():
    res = subprocess.run(
        ["git", "merge-base", "--is-ancestor", "c3c4dca", "HEAD"],
        cwd=HERE.parent.parent,
        capture_output=True,
    )
    assert res.returncode == 1


def test_all_verdict_classes_reachable():
    gate = V.load_gate()
    probes = list(gate["probes"].keys())

    all_pass = {k: "PASS" for k in probes}
    assert V.compute_verdict(all_pass, probes)["overall_verdict"] == "VERIFIED_PASS"

    with_corr = dict(all_pass)
    with_corr[probes[4]] = "PASS_WITH_CORRECTIONS"
    assert V.compute_verdict(with_corr, probes)["overall_verdict"] == "VERIFIED_WITH_CORRECTIONS"

    with_open = dict(all_pass)
    with_open[probes[0]] = "OPEN"
    assert V.compute_verdict(with_open, probes)["overall_verdict"] == "INCOMPLETE"

    with_fail = dict(with_open)
    with_fail[probes[1]] = "FAIL"
    assert V.compute_verdict(with_fail, probes)["overall_verdict"] == "REFUTED_OR_FAIL"


def test_single_probe_grade_flip_mutations():
    gate = V.load_gate()
    probes = list(gate["probes"].keys())
    base = {k: "PASS" for k in probes}
    base_v = V.compute_verdict(base, probes)["overall_verdict"]
    assert base_v == "VERIFIED_PASS"

    for p in probes:
        m_corr = copy.deepcopy(base)
        m_corr[p] = "PASS_WITH_CORRECTIONS"
        assert V.compute_verdict(m_corr, probes)["overall_verdict"] == "VERIFIED_WITH_CORRECTIONS"

        m_open = copy.deepcopy(base)
        m_open[p] = "OPEN"
        assert V.compute_verdict(m_open, probes)["overall_verdict"] == "INCOMPLETE"

        m_fail = copy.deepcopy(base)
        m_fail[p] = "FAIL"
        assert V.compute_verdict(m_fail, probes)["overall_verdict"] == "REFUTED_OR_FAIL"


def test_invalid_grade_and_extra_probe_rejected():
    gate = V.load_gate()
    probes = list(gate["probes"].keys())
    bad = {k: "PASS" for k in probes}
    bad[probes[0]] = "BOGUS"
    with pytest.raises(ValueError):
        V.compute_verdict(bad, probes)

    extra = {k: "PASS" for k in probes}
    extra["unknown_probe"] = "PASS"
    with pytest.raises(ValueError):
        V.compute_verdict(extra, probes)


def test_hygiene_no_banned_token_and_valid_tsv():
    for path in HERE.rglob("*"):
        if path.is_dir() or "__pycache__" in path.parts or path.suffix == ".pyc":
            continue
        raw = path.read_bytes()
        assert BANNED.encode() not in raw.lower(), f"Banned token in {path}"
    for tsv_name in ("decisions.tsv", "sources.tsv"):
        lines = [ln for ln in (HERE / tsv_name).read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(lines) >= 2
        ids = [ln.split("\t")[0] for ln in lines[1:]]
        assert len(ids) == len(set(ids)), f"Duplicate IDs in {tsv_name}"
