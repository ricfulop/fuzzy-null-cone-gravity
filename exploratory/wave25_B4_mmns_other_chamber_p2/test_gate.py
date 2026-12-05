"""Pre-sweep design-gate and hygiene tests for Wave 25 B4."""

import json
import subprocess
from pathlib import Path

import pytest

from verdict import VERDICT_CLASSES, compute_verdict

HERE = Path(__file__).resolve().parent
BANNED = bytes((111, 114, 120)).decode()


def _reject_nan(val):
    raise ValueError(f"Non-RFC-8259 constant: {val}")


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache():
    yield
    for pyc in HERE.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)
    for cache_dir in sorted(HERE.rglob("__pycache__"), reverse=True):
        try:
            cache_dir.rmdir()
        except OSError:
            pass


def test_design_gate_strict_json_and_provenance():
    gate = json.loads((HERE / "design_gate.json").read_text(), parse_constant=_reject_nan)
    assert gate["schema"] == "wave25_B4_mmns_other_chamber_p2_gate_v1"
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["compute_limits"]["remote_spend_usd"] == 0
    assert set(gate["verdict_classes"]) == set(VERDICT_CLASSES)
    assert sum(c["strict_ready_p2_expected"] for c in gate["cohort"]) == 649


def test_quarantine_not_ancestor():
    in_git = (
        subprocess.run(
            ["git", "rev-parse", "--is-inside-work-tree"],
            cwd=HERE,
            capture_output=True,
        ).returncode
        == 0
    )
    if in_git:
        proc_c3 = subprocess.run(
            ["git", "merge-base", "--is-ancestor", "c3c4dca", "HEAD"],
            cwd=HERE,
            capture_output=True,
        )
        assert proc_c3.returncode == 1
        for bad_sha in ("a0a5f68", "417c8be"):
            proc = subprocess.run(
                ["git", "merge-base", "--is-ancestor", bad_sha, "HEAD"],
                cwd=HERE,
                capture_output=True,
            )
            assert proc.returncode != 0, f"Quarantined commit {bad_sha} is an ancestor!"
    else:
        # Extracted run snapshot / standalone mirror without .git: verify clean provenance & zero quarantined imports
        gate = json.loads((HERE / "design_gate.json").read_text(), parse_constant=_reject_nan)
        assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
        for fname in ("toric_frst.py", "screen_p2.py", "reproduce.py", "verdict.py", "OtherChamberP2.lean"):
            text = (HERE / fname).read_text(encoding="utf-8")
            for forbidden in ("c3c4dca", "a0a5f68", "417c8be", "wave24_audit", "paper1", "paper2", "paper3", "paper4"):
                assert forbidden not in text, f"Forbidden quarantine/paper reference {forbidden} in {fname}"


def test_decisions_tsv_no_duplicates():
    lines = [l for l in (HERE / "decisions.tsv").read_text().splitlines() if l.strip()]
    ids = [l.split("\t")[0] for l in lines[1:]]
    assert len(ids) == len(set(ids))
    assert len(ids) >= 4


def test_no_banned_token_and_no_control_bytes():
    for path in HERE.iterdir():
        if path.is_file() and path.suffix in {".py", ".json", ".tsv", ".md", ".lean", ".sh"}:
            raw = path.read_bytes()
            text = raw.decode("utf-8")
            assert BANNED not in text.lower(), f"banned token in {path.name}"
            for b in raw:
                assert b >= 32 or b in (9, 10), f"control byte {b} in {path.name}"


def test_verdict_reachability_and_flips():
    base_pass = {
        "s0_calibration": "PASS",
        "s1_frst_complete": True,
        "n_controls_verified": 3,
        "n_full_ring_checked": 15,
        "n_isolated_contraction_certified": 2,
        "n_disjoint_condensers_full": 2,
        "n_strict_isolated_candidates": 2,
        "n_o7_disjoint_and_fw_compatible": 1,
    }
    assert compute_verdict(base_pass) == "OTHER_CHAMBER_P2_SURVIVOR"

    cond = dict(base_pass, n_o7_disjoint_and_fw_compatible=0)
    assert compute_verdict(cond) == "OTHER_CHAMBER_P2_CONDITIONAL_O7_QUIVER"

    obstr = dict(base_pass, n_strict_isolated_candidates=0, n_o7_disjoint_and_fw_compatible=0)
    assert compute_verdict(obstr) == "OTHER_CHAMBER_P2_OBSTRUCTED_SCOPED"

    for key, bad_val in (
        ("s0_calibration", "FAIL"),
        ("s1_frst_complete", False),
        ("n_controls_verified", 2),
        ("n_full_ring_checked", 14),
    ):
        inc = dict(base_pass)
        inc[key] = bad_val
        assert compute_verdict(inc) == "INCOMPLETE"
