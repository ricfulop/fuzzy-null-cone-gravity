"""Check the close-out, the headline numbers and each serialized handoff field."""
import copy
import csv
from fractions import Fraction
import math
import os
from pathlib import Path
import re

import pytest

from make_handoff import evidence, validate_handoff
from reproduce import ALPHA, CACHE, audit, rank_at_alpha, strict_json
from verify_archive import BASE, HERE, QUARANTINE, THREADS, git, mutate_leaf

REPO = Path(os.environ.get("X21E_REPO", HERE.parents[1]))
BRANCH = "research/wave22-audit-x21e-conditional-dark-stress-bridge-2026-12-03"
FOLDER = f"exploratory/{HERE.name}/"
SEVERITIES = {"CRITICAL": 0, "MAJOR": 6, "MINOR": 4, "VERIFIED_PASS": 6, "OPEN": 2}
HANDOFF = "wave23_handoff.json"


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        if not any(path.iterdir()):
            path.rmdir()


def field_paths(value, parent=()):
    if isinstance(value, dict):
        members = value.items()
    elif isinstance(value, list):
        members = enumerate(value)
    else:
        return
    for key, child in members:
        path = parent + (key,)
        yield path
        yield from field_paths(child, path)


@pytest.mark.parametrize("path", list(field_paths(evidence(HANDOFF))), ids=lambda p: "/".join(map(str, p)))
def test_every_serialized_handoff_field_has_a_live_mutation(path):
    candidate = copy.deepcopy(evidence(HANDOFF))
    parent = candidate
    for key in path[:-1]:
        parent = parent[key]
    field = parent[path[-1]]
    if isinstance(field, dict):
        field["unexpected"] = "mutated"
    elif isinstance(field, list):
        field.append("mutated")
    else:
        mutate_leaf(candidate, path)
    with pytest.raises(AssertionError):
        validate_handoff(candidate)


def test_handoff_consistency():
    validate_handoff(evidence(HANDOFF))
    assert evidence(HANDOFF)["severity"] == SEVERITIES


def test_headline_reproduces_from_cache():
    replay = audit(REPO, CACHE)
    assert replay == evidence("recomputed.json")
    assert replay["size"]["counts"] == {"Q": 365, "Q_Lambda": 367, "both": 186}
    assert replay["size"]["draws"] == 15_000_000
    assert [v["counts"]["KILL_BRIDGE"] for v in replay["mode_C"].values()] == [4617, 3446, 1998, 134]
    assert replay["mode_C"]["N_Lambda"]["counts"]["Q_Lambda"] == 3863
    assert replay["mode_C"]["N_Lambda"]["counts"]["KILL_LAMBDA_ONLY"] == 3729
    assert [v["counts"]["KILL_BRIDGE"] for v in replay["mode_F"].values()] == [11082, 8219, 4621, 110]
    assert replay["mode_U"]["Q_bounds"] == [0.5898, 1.0]
    assert replay["mode_U"]["kill_bounds"] == [0.5894, 1.0]
    assert math.isclose(replay["dr2"]["program_p"], 0.119994000299985)


def test_rank_changes_if_frozen_alpha_changes():
    assert ALPHA == Fraction(9, 400_000)
    assert rank_at_alpha(1_000_000) == 22
    assert rank_at_alpha(1_000_000, Fraction(27, 600_000)) == 45


def test_size_sample_and_archived_replays():
    verification = evidence("verification.json")
    assert verification["archived_pytest"] == {"passed": 21, "failed": 0, "skipped": 0, "warnings": 0}
    mutations = verification["archived_handoff_mutations"]
    assert mutations["leaves_tested"] == 206 and len(set(mutations["escaped"])) == 59
    assert {"dr3_bao_public", "frozen_rule/K_program", "frozen_rule/threshold_program_familywise_p",
            "lean/premise_not_certified"} <= set(mutations["escaped"])
    lean = verification["archived_lean"]
    assert lean["version"] == "4.36.0" and lean["theorems"] == {"Prereg21E.lean": 10, "Bridge21E.lean": 16}
    assert lean["warnings"] == lean["sorry"] == 0 and lean["native_decide"] is False
    assert set(lean["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert lean["live_mutations"] == 10 and lean["outcome_witnesses"] == 5
    assert verification["independent_size_sample"] == {
        "cell": "C4|Union3", "draws": 1_000_000, "seed": 2026120422, "spawn_index": 11,
        "q_count": 30, "lambda_count": 30, "both_count": 17,
    }
    assert sum(verification["local_binary_checks_cpu_s"].values()) < 4 * 3600
    assert verification["desi_check"]["metadata_only"] is True
    assert verification["desi_check"]["dr3_bao_public"] is False


def test_point_and_upper_flags_lose_high_side_straddle():
    threshold = Fraction(270, 100_000)
    p = Fraction(271, 100_000)
    low_straddle, low_clear, upper = (Fraction(n, 100_000) for n in (260, 271, 282))
    assert low_straddle < threshold < p <= upper
    assert threshold < low_clear <= p <= upper
    assert (p <= threshold, upper <= threshold) == (False, False)


def test_hygiene_and_branch_scope():
    assert all(os.environ[k] == v for k, v in THREADS.items())
    branch = git(REPO, "branch", "--show-current", check=True, capture_output=True, text=True).stdout.strip()
    assert branch == BRANCH
    for excluded in QUARANTINE:
        assert git(REPO, "merge-base", "--is-ancestor", excluded, "HEAD").returncode == 1
    dirty = git(REPO, "status", "--porcelain", check=True, capture_output=True, text=True).stdout.splitlines()
    commits = git(REPO, "diff", "--name-only", BASE, "HEAD", check=True,
                  capture_output=True, text=True).stdout.splitlines()
    assert all(path[3:].startswith(FOLDER) for path in dirty)
    assert all(path.startswith(FOLDER) for path in commits)
    banned = bytes((111, 114, 120))
    for path in HERE.iterdir():
        if path.is_dir() and path.name == "__pycache__":
            continue
        assert path.is_file() and path.suffix in (".md", ".py", ".json", ".tsv")
        raw = path.read_bytes()
        assert banned not in path.name.lower().encode() and banned not in raw.lower(), path.name
        assert all(ch >= 32 or ch in (9, 10) for ch in raw) and 127 not in raw
        if path.suffix == ".json":
            strict_json(raw)
    with (HERE / "decisions.tsv").open(newline="") as source:
        rows = list(csv.reader(source, delimiter="\t"))
    assert rows[0] == ["id", "topic", "choice", "rationale", "evidence"]
    assert all(len(r) == 5 and all(r) for r in rows) and len(rows) == len({r[0] for r in rows})
    assert len(rows) == len({tuple(r[1:]) for r in rows})
    report = (HERE / "report.md").read_text()
    assert re.findall(r"^#+ (.+)$", report, re.M)[-1] == "Honest Open Limits"
    for severity in SEVERITIES:
        assert f"**{severity}**" in report
    assert "Certified and exact checks" in report and "Numerical checks" in report
    for num in range(1, 7):
        assert f"| {num}. " in report


@pytest.mark.parametrize("value", ["NaN", "Infinity", "-Infinity"])
def test_reject_non_rfc_8259_constants(value):
    with pytest.raises(ValueError):
        strict_json('{"bad":' + value + "}")
