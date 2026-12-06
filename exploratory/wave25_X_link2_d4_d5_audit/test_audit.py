"""Full cross-lab audit verification, mutation, handoff-tamper, and hygiene tests."""

from __future__ import annotations

import copy
import hashlib
import subprocess
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from audit_d4 import independent_connected, independent_exact_symbolic_controls, independent_quadrupole_expm
from audit_d5 import dinkelbach_min_mean, exhaustive_vertex_interval, independent_phase_interval
from lean_verify import run_all_lean_checks
from reproduce import HANDOFF_PATH, RESULTS_PATH, build_artifacts, verify_handoff_payload
from verdict import (
    FOLDER,
    GATE_PATH,
    REQUIRED_D4_PROBES,
    REQUIRED_D5_PROBES,
    reduce_joint_verdict,
    strict_dumps,
    strict_loads,
)

PINNED_AUDIT_GATE_SHA256 = (
    "838ca94277b2a6ef0843f2ff08d9c6bf869db612c3fcda5e10d011202618b5c2"
)


@pytest.fixture(scope="session", autouse=True)
def clean_pycache():
    yield
    for pyc in FOLDER.rglob("*.pyc"):
        pyc.unlink()
    for d in sorted(FOLDER.rglob("__pycache__"), reverse=True):
        d.rmdir()


@pytest.fixture(scope="session")
def recomputed_artifacts():
    return build_artifacts()


def test_audit_gate_digest_pinned():
    assert hashlib.sha256(GATE_PATH.read_bytes()).hexdigest() == PINNED_AUDIT_GATE_SHA256


def test_committed_results_and_handoff_match_exact_replay(recomputed_artifacts):
    results, handoff = recomputed_artifacts
    committed_handoff_text = HANDOFF_PATH.read_text(encoding="utf-8")
    verify_handoff_payload(committed_handoff_text, handoff)
    committed_results = strict_loads(RESULTS_PATH.read_bytes())
    assert committed_results["verdicts"] == results["verdicts"]
    assert committed_results["d5_grades"] == results["d5_grades"]
    assert committed_results["d4_grades"] == results["d4_grades"]
    assert committed_results["Lean"]["D5"]["grade"] == "PASS"
    assert committed_results["Lean"]["D4"]["grade"] == "PASS"
    assert committed_results["Lean"]["D5"]["theorem_count"] == 10
    assert committed_results["Lean"]["D4"]["theorem_count"] == 8
    assert committed_results["Lean"]["D5"]["mutations_failed_count"] == 4
    assert committed_results["Lean"]["D4"]["mutations_failed_count"] == 4


def test_headline_numbers_and_verdicts(recomputed_artifacts):
    _, handoff = recomputed_artifacts
    assert handoff["verdicts"] == {
        "D5_verdict": "CONFIRMED_WITH_MINOR_NOTES",
        "D4_verdict": "CONFIRMED_WITH_MINOR_NOTES",
        "joint_verdict": "AUDIT_CONFIRMED_WITH_MINOR_NOTES",
    }
    assert handoff["severity_tally"]["CRITICAL"] == 0
    assert handoff["severity_tally"]["MAJOR"] == 0
    assert handoff["severity_tally"]["MINOR"] == 4
    assert handoff["severity_tally"]["VERIFIED_PASS"] == 8
    assert handoff["D5_summary"]["frozen_controls_verified"] == "4/4"
    assert handoff["D5_summary"]["stress_cases_verified"] == "256/256"
    assert handoff["D5_summary"]["adversarial_invalid_rejected"] == "16/16"
    assert handoff["D5_summary"]["handoff_tamper_caught"] == "20/20"
    assert handoff["D4_summary"]["exact_controls_verified"] == "6/6"
    assert handoff["D4_summary"]["factor_of_3_correction_verified"] is True
    assert handoff["D4_summary"]["noncommuting_samples_verified"] == "1000/1000"
    assert handoff["D4_summary"]["sharpened_2_3_bound_violations"] == 0


def test_input_mutation_breaks_d5_positive_control():
    bins = [[1, 2, -1, "-1/2"], [2, 3, 0, "1/2"], [8, 9, "1/2", 1]]
    base = independent_phase_interval(bins)
    assert base["lower"] == "2/13" and base["verdict"] == "POSITIVE"
    mutated = bins + [[0, 2, -1, 1]]
    mut_res = independent_phase_interval(mutated)
    assert mut_res["lower"] == "0" and mut_res["verdict"] == "UNRESOLVED"
    assert mut_res["verdict"] != base["verdict"]
    # Also check Dinkelbach matches exhaustive oracle on mutated bins
    ex_lo, ex_hi = exhaustive_vertex_interval(mutated)
    assert (str(ex_lo), str(ex_hi)) == (mut_res["lower"], mut_res["upper"])


def test_input_mutation_breaks_d4_pooling_and_factor3():
    exact = independent_exact_symbolic_controls()
    assert exact["paired_b_finite_momentum_squared"] == "13824/390625"
    assert exact["paired_finite_momentum_connected"] == "3456/390625"
    # Mutating spectrum B from (-4,-3,3,4) to (-5,0,0,5) collapses connected covariance to 0
    d_pair = np.asarray([3.0 / 5.0, 0.0, 0.0, 4.0 / 5.0] + [0.0] * 6)
    p_star = 5.0 * np.pi * np.sqrt(25.0 / 2.0) / 8.0
    qa = independent_quadrupole_expm(d_pair[:, None, None] * np.diag([-5.0, 0.0, 0.0, 5.0]), p_star)
    qb = independent_quadrupole_expm(d_pair[:, None, None] * np.diag([-4.0, -3.0, 3.0, 4.0]), p_star)
    c_true = independent_connected([qa, qb], [0.5, 0.5])
    c_mut = independent_connected([qa, qa], [0.5, 0.5])
    assert abs(c_true - float(Fraction("3456/390625"))) < 1e-15
    assert abs(c_mut) < 1e-15
    assert abs(c_true - c_mut) > 1e-3


def test_every_handoff_leaf_field_tamper_detected(recomputed_artifacts):
    _, expected = recomputed_artifacts
    committed = strict_loads(HANDOFF_PATH.read_bytes())
    assert committed == expected

    checked_leaves = 0

    def walk_and_tamper(root: dict, path: list[str], node: object) -> None:
        nonlocal checked_leaves
        if isinstance(node, dict):
            for k, v in node.items():
                walk_and_tamper(root, path + [k], v)
        else:
            checked_leaves += 1
            mutated = copy.deepcopy(root)
            cur = mutated
            for key in path[:-1]:
                cur = cur[key]
            orig = cur[path[-1]]
            if isinstance(orig, bool):
                cur[path[-1]] = not orig
            elif isinstance(orig, int):
                cur[path[-1]] = orig + 1
            else:
                cur[path[-1]] = "TAMPERED_VALUE"
            with pytest.raises(ValueError, match="differs from exact recomputation"):
                verify_handoff_payload(strict_dumps(mutated), expected)

    walk_and_tamper(committed, [], committed)
    assert checked_leaves >= 35


def test_all_deliverable_hygiene_and_report_structure():
    banned = "".join(map(chr, (111, 114, 120)))
    for path in sorted(FOLDER.rglob("*")):
        if not path.is_file():
            continue
        raw = path.read_bytes()
        for b in raw:
            assert not (b < 0x20 and b not in (0x09, 0x0A)) and b != 0x7F, (
                f"Control byte 0x{b:02x} in {path}"
            )
        txt = raw.decode("utf-8")
        assert banned not in txt.casefold(), f"Banned token in {path}"
        if path.suffix == ".json":
            strict_loads(raw)

    rows = (FOLDER / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == len(set(rows))
    assert all(line.count("\t") == 2 for line in rows)
    ids = [line.split("\t")[0] for line in rows[1:]]
    assert len(ids) == len(set(ids))

    report = (FOLDER / "report.md").read_text(encoding="utf-8")
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in report
    assert report.rstrip().split("\n## ")[-1].startswith("Honest Open Limits\n")

    # Check our branch commits since 70cee3f have no banned token in commit messages
    log_out = subprocess.check_output(
        ["git", "log", "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca..HEAD", "--format=%B"],
        cwd=FOLDER.parent.parent,
        text=True,
    )
    assert banned not in log_out.casefold()
