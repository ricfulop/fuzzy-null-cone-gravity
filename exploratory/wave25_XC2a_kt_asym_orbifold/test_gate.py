"""Pre-execution gate tests for Wave 25 X-C2a KT Asymmetric Orbifold Audit."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from verdict import ALLOWED_GRADES, OVERALL_VERDICTS, REQUIRED_PROBES, reduce_verdict

ROOT = Path(__file__).resolve().parent
GATE_PATH = ROOT / "design_gate.json"
DECISIONS_PATH = ROOT / "decisions.tsv"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _load_strict_json(path: Path) -> dict:
    def reject_dup(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate key: {k}")
            out[k] = v
        return out

    def reject_const(val):
        raise ValueError(f"non-RFC-8259 constant: {val}")

    data = json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=reject_dup,
        parse_constant=reject_const,
    )
    json.dumps(data, allow_nan=False)
    return data


def test_design_gate_strict_json_and_structure():
    gate = _load_strict_json(GATE_PATH)
    assert gate["baseline_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert set(gate["probes"].keys()) == set(REQUIRED_PROBES)
    assert set(gate["allowed_probe_grades"]) == set(ALLOWED_GRADES)
    assert tuple(gate["overall_verdict_rules"]["verdict_classes"]) == OVERALL_VERDICTS
    assert gate["guardrails"]["remote_spend_usd"] == 0
    assert gate["guardrails"]["dfp_class3_excluded"] is True


def test_all_five_verdicts_reachable():
    base = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    assert reduce_verdict(base) == "C1_C2_PATH_OPEN_UNOBSTRUCTED"

    cond = dict(base, K4_c1_dilaton_stabilization="PASS_CONDITIONAL")
    assert reduce_verdict(cond) == "CONDITIONAL_C1_C2_OPEN"

    one_obs = dict(base, K4_c1_dilaton_stabilization="OBSTRUCTED_SCOPED")
    assert reduce_verdict(one_obs) == "CONDITIONAL_C1_C2_OPEN"

    both_obs = dict(
        base,
        K3_c2_dflat_matter_parity="OBSTRUCTED_SCOPED",
        K4_c1_dilaton_stabilization="OBSTRUCTED_SCOPED",
    )
    assert reduce_verdict(both_obs) == "SCOPED_OBSTRUCTION"

    inc = dict(both_obs, K5_lean_formalization="OPEN")
    assert reduce_verdict(inc) == "INCOMPLETE"

    fail = dict(inc, K2_full_spectrum_gs_anomalies="FAIL")
    assert reduce_verdict(fail) == "FAIL_AUDIT"


@pytest.mark.parametrize("probe", REQUIRED_PROBES)
def test_single_probe_mutation_flips_verdict(probe: str):
    base = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    assert reduce_verdict(base) == "C1_C2_PATH_OPEN_UNOBSTRUCTED"
    for grade, expected in [
        ("PASS_CONDITIONAL", "CONDITIONAL_C1_C2_OPEN"),
        ("OPEN", "INCOMPLETE"),
        ("FAIL", "FAIL_AUDIT"),
    ]:
        mut = dict(base)
        mut[probe] = grade
        assert reduce_verdict(mut) == expected


def test_verdict_rejects_invalid_inputs():
    base = {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}
    with pytest.raises(ValueError):
        reduce_verdict(dict(base, K1_c2a_g0_audit="INVALID"))
    with pytest.raises(ValueError):
        reduce_verdict({k: v for k, v in base.items() if k != "K6_repro_hygiene"})
    with pytest.raises(ValueError):
        reduce_verdict(dict(base, K1_c2a_g0_audit=False))  # type: ignore[arg-type]


def test_decisions_tsv_deduplicated():
    lines = DECISIONS_PATH.read_text(encoding="utf-8").splitlines()
    assert len(lines) >= 2
    assert lines[0] == "decision_id\tstage\tchoice\trationale"
    ids = [row.split("\t")[0] for row in lines[1:]]
    assert len(ids) == len(set(ids))


def test_hygiene_no_banned_token_or_control_bytes():
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.suffix in {".png", ".pdf"}:
            continue
        raw = path.read_bytes()
        for b in raw:
            assert b in (9, 10, 13) or b >= 32, f"control byte {b} in {path.name}"
        assert BANNED_TOKEN not in raw.decode("utf-8").lower(), f"banned token in {path.name}"


def test_quarantined_commits_not_ancestors():
    gate = _load_strict_json(GATE_PATH)
    for commit in gate["quarantined_commits"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", commit, "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1, f"quarantined commit {commit} is an ancestor!"
