"""Full X-C3 cross-lab audit verification, mutation, tamper, and hygiene tests."""

from __future__ import annotations

import copy
import hashlib
import subprocess

import pytest

from audit_c3 import classify_sm_z3, classify_su5_zk
from reproduce import HANDOFF_PATH, RESULTS_PATH, build_artifacts, verify_handoff_payload
from verdict import FOLDER, GATE_PATH, strict_dumps, strict_loads

PINNED_GATE_SHA256 = (
    "1e998f6619523cc438a2b4acd682d98b73693af076ce461686bbe484cff54ef4"
)


@pytest.fixture(scope="session", autouse=True)
def clean_pycache():
    yield
    for pyc in FOLDER.rglob("*.pyc"):
        pyc.unlink()
    for d in sorted(FOLDER.rglob("__pycache__"), reverse=True):
        d.rmdir()


@pytest.fixture(scope="session")
def recomputed():
    return build_artifacts()


def test_gate_digest_pinned():
    assert hashlib.sha256(GATE_PATH.read_bytes()).hexdigest() == PINNED_GATE_SHA256


def test_committed_artifacts_match_exact_replay(recomputed):
    results, handoff = recomputed
    verify_handoff_payload(HANDOFF_PATH.read_text(encoding="utf-8"), handoff)
    committed_results = strict_loads(RESULTS_PATH.read_bytes())
    assert committed_results["audit_verdict"] == results["audit_verdict"]
    assert committed_results["probe_grades"] == results["probe_grades"]
    assert committed_results["Lean"]["grade"] == "PASS"
    assert committed_results["Lean"]["theorem_count"] == 9
    assert committed_results["Lean"]["mutations_failed_count"] == 5


def test_headline_verdict_and_findings(recomputed):
    _, handoff = recomputed
    assert handoff["audit_verdict"] == "AUDIT_AMENDED_MAJOR"
    assert handoff["severity_tally"] == {
        "CRITICAL": 0,
        "MAJOR": 4,
        "MINOR": 4,
        "VERIFIED_PASS": 2,
        "OPEN": 2,
    }
    kf = handoff["key_findings"]
    assert kf["erratum_18_26_regression_detected"] is True
    assert kf["verdict_hardcoded_on_charge_fail"] is True
    assert kf["hardcoded_witness_flags"] is True
    assert kf["universal_qqql_plus_mu_zero_k2_to_6"] is True
    assert kf["su5_z3_strict_tier_a_anom_free_count"] == 2
    assert kf["su5_z3_witnesses"] == [[1, 0, 1, 2], [2, 0, 2, 1]]
    assert kf["sm_z3_baryon_triality_count"] == 12
    assert kf["sm_z3_canonical_b3_verified"] is True
    assert kf["su5_z4_bare_mu_count"] == 3
    assert kf["su5_z4_dim5_forbid_s2_safe_count"] == 2
    assert kf["su5_z4_superior_witnesses"] == [[1, 3, 2, 0], [3, 1, 2, 0]]
    assert kf["target_lean_replay_ok"] is True
    assert kf["audit_lean_theorems"] == 9
    assert kf["audit_lean_mutations_failed"] == "5/5"


def test_input_mutation_changes_zk_classification():
    z3 = classify_su5_zk(3)
    z4 = classify_su5_zk(4)
    z5 = classify_su5_zk(5)
    assert z3["bare_mu_tier_a_anom_free_count"] == 2
    assert z4["dim5_forbid_s_dressed_safe_anom_free_count"] == 2
    assert z3["dim5_forbid_s_dressed_safe_anom_free_count"] == 0
    # Mutating order 4 -> 5 changes both center gcd (1 -> 5) and dim-5-safe dressed count (2 -> 0)
    assert z4["su5_center_gcd"] == 1 and z5["su5_center_gcd"] == 5
    assert z5["dim5_forbid_s_dressed_safe_anom_free_count"] == 0
    sm3 = classify_sm_z3()
    assert sm3["canonical_b3_present"] is True
    assert sm3["canonical_su5_z3_embedding_present"] is True


def test_every_handoff_leaf_tamper_detected(recomputed):
    _, expected = recomputed
    committed = strict_loads(HANDOFF_PATH.read_bytes())
    assert committed == expected

    leaves = 0

    def walk(root: dict, path: list[str], node: object) -> None:
        nonlocal leaves
        if isinstance(node, dict):
            for k, v in node.items():
                walk(root, path + [k], v)
        else:
            leaves += 1
            mutated = copy.deepcopy(root)
            cur = mutated
            for k in path[:-1]:
                cur = cur[k]
            orig = cur[path[-1]]
            if isinstance(orig, bool):
                cur[path[-1]] = not orig
            elif isinstance(orig, int):
                cur[path[-1]] = orig + 1
            elif isinstance(orig, list):
                cur[path[-1]] = orig + [[99]]
            else:
                cur[path[-1]] = "TAMPERED"
            with pytest.raises(ValueError, match="differs from exact recomputation"):
                verify_handoff_payload(strict_dumps(mutated), expected)

    walk(committed, [], committed)
    assert leaves >= 30


def test_deliverable_hygiene_and_report_structure():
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

    log_out = subprocess.check_output(
        ["git", "log", "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca..HEAD", "--format=%B"],
        cwd=FOLDER.parent.parent,
        text=True,
    )
    assert banned not in log_out.casefold()
