"""Pre-execution frozen gate tests for Wave 25 B6 dP0/dP1/F0 Quiver C2+C4 Gate."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess

import pytest

from verdict import ALLOWED_GRADES, OVERALL_VERDICTS, REQUIRED_PROBES, reduce_verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
GATE_PATH = HERE / "design_gate.json"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _load_strict(path: Path) -> dict:
    def _no_dups(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k}")
            out[k] = v
        return out

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_no_dups)


def test_design_gate_strict_json_and_structure():
    gate = _load_strict(GATE_PATH)
    assert gate["schema"] == "wave25.B6.dp0_quiver_c2_c4.design_gate.v1"
    assert gate["status"] == "FROZEN_BEFORE_EXECUTION"
    assert gate["baseline_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert set(gate["probes"].keys()) == set(REQUIRED_PROBES)
    assert set(gate["allowed_probe_grades"]) == set(ALLOWED_GRADES)
    assert tuple(gate["overall_verdict_rules"]["verdict_classes"]) == OVERALL_VERDICTS
    assert gate["guardrails"]["remote_spend_usd"] == 0
    assert gate["guardrails"]["gpu_runs"] == 0
    assert gate["guardrails"]["heavy_local_jobs"] == 0
    assert gate["guardrails"]["dfp_class3_excluded"] is True


def test_all_five_verdicts_reachable():
    all_pass = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    assert reduce_verdict(all_pass) == "C2_C4_PATH_OPEN_UNOBSTRUCTED"

    cond = {**all_pass, "Q2_dp0_caseII_and_caseI_quiver_c2_c4": "OBSTRUCTED_SCOPED"}
    assert reduce_verdict(cond) == "CONDITIONAL_ESCAPE_HATCH_OPEN"

    obstr = {
        **all_pass,
        "Q2_dp0_caseII_and_caseI_quiver_c2_c4": "OBSTRUCTED_SCOPED",
        "Q3_dp1_f0_and_h11minus_escape_hatches": "OBSTRUCTED_SCOPED",
    }
    assert reduce_verdict(obstr) == "SCOPED_DP0_QUIVER_OBSTRUCTION"

    incomp = {**all_pass, "Q4_freed_witten_and_br2_torsion_check": "OPEN"}
    assert reduce_verdict(incomp) == "INCOMPLETE"

    fail = {**incomp, "Q1_b1_b2_local_involution_classification": "FAIL"}
    assert reduce_verdict(fail) == "FAIL_AUDIT"


@pytest.mark.parametrize("probe", REQUIRED_PROBES)
def test_single_probe_mutation_flips_verdict(probe: str):
    base = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    assert reduce_verdict(base) == "C2_C4_PATH_OPEN_UNOBSTRUCTED"
    assert reduce_verdict({**base, probe: "PASS_CONDITIONAL"}) == "CONDITIONAL_ESCAPE_HATCH_OPEN"
    assert reduce_verdict({**base, probe: "OPEN"}) == "INCOMPLETE"
    assert reduce_verdict({**base, probe: "FAIL"}) == "FAIL_AUDIT"


def test_verdict_rejects_invalid_inputs():
    with pytest.raises(TypeError):
        reduce_verdict(["VERIFIED_PASS"] * 6)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="key mismatch"):
        reduce_verdict({"Q1_b1_b2_local_involution_classification": "VERIFIED_PASS"})
    bad = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    bad["Q2_dp0_caseII_and_caseI_quiver_c2_c4"] = "BOGUS"
    with pytest.raises(ValueError, match="invalid grade"):
        reduce_verdict(bad)


def test_decisions_tsv_deduplicated():
    lines = [ln for ln in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) >= 5
    assert len(lines) == len(set(lines))


def test_hygiene_no_banned_token_or_control_bytes():
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.suffix in {".png", ".pdf", ".pyc"} or "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        for b in raw:
            assert b >= 32 or b in (9, 10, 13), f"Control byte {b} in {p.name}"
        assert BANNED_TOKEN not in raw.decode("utf-8").lower(), f"Banned token in {p.name}"


def test_quarantined_commits_not_ancestors():
    gate = _load_strict(GATE_PATH)
    for q in gate["quarantined_commits"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", q, "HEAD"],
            cwd=REPO_ROOT,
            check=False,
        ).returncode
        assert rc == 1, f"Quarantined commit {q} is an ancestor of HEAD"
