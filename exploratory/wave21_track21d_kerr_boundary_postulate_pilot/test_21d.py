"""Scientific, reproduction and artifact hygiene checks for the 21D pilot."""

import csv
import json
import os
import re
import subprocess
from copy import deepcopy
from fractions import Fraction as Q

import pytest

from reproduce import HERE, INPUTS, calculate, dump_json, verify_inputs
from walls import GUARD, LABEL, PI, amplitude_square, compare_sample

BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
FREEZE = "ef0db239a3c4f70b442590cbb686d7515d62755a"
BRANCH = "research/wave21-track21d-kerr-boundary-postulate-pilot-2026-12-03"
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"


@pytest.fixture(scope="session", autouse=True)
def clear_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for folder in sorted(HERE.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        folder.rmdir()


@pytest.fixture(scope="session")
def replay():
    if os.getloadavg()[0] > 24:
        pytest.fail("One-minute load exceeds the 21D compute rule. Retry when it drops.")
    return calculate()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=HERE, text=True).strip()


def test_ancestry_and_unchanged_freeze():
    assert git("branch", "--show-current") == BRANCH
    assert git("rev-parse", FREEZE+"^") == BASE
    prefix = git("rev-parse", "--show-prefix")
    filenames = {"Freeze21D.lean", "prereg_21d.json"}
    assert set(git("diff-tree", "--no-commit-id", "--name-only", "-r", FREEZE).splitlines()) == {
        prefix + name for name in filenames}
    for name in filenames:
        pinned = subprocess.check_output(["git", "show", f"{FREEZE}:{prefix}{name}"], cwd=HERE)
        assert pinned == (HERE / name).read_bytes()
    assert git("merge-base", BASE, "HEAD") == BASE
    assert all(p.startswith(prefix) for p in git("diff", "--name-only", BASE).splitlines())
    pins = {BASE, "HEAD", *(e["commit"] for e in verify_inputs().values())}
    for pin in pins:
        for old in ("c3c4dca", "a0a5f68", "417c8be"):
            assert subprocess.run(["git", "merge-base", "--is-ancestor", old, pin],
                                  cwd=HERE).returncode == 1


def reject_constant(name):
    raise ValueError(f"Non-JSON value {name}")


def test_hygiene_and_provenance():
    token = bytes((111, 114, 120))
    for path in HERE.rglob("*"):
        if not path.is_file():
            continue
        assert token not in path.read_bytes().lower(), path
        if path.suffix == ".json":
            json.loads(path.read_bytes(), parse_constant=reject_constant)
        if path.suffix in (".md", ".json", ".py", ".tsv", ".lean"):
            assert not ({b for b in path.read_bytes() if b < 32 or b == 127} - {9, 10}), path
    messages = git("log", "--format=%B", BASE+"..HEAD").encode()
    assert token not in messages.lower()
    with (HERE / "decisions.tsv").open(encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    assert len(rows) == len({r["id"] for r in rows}) == len({r["choice"] for r in rows})
    assert all(all(row.values()) for row in rows)
    assert "## Honest Open Limits" in (HERE / "report.md").read_text(encoding="utf-8")
    assert not list(HERE.rglob("*.png")) and not list(HERE.rglob("*.pdf"))
    assert not list(HERE.rglob("*.pyc"))
    assert len(verify_inputs()) == 9
    assert set(p.name for p in INPUTS.iterdir()) == set(verify_inputs()) | {"manifest.json"}


def test_boot_environment_and_budget_guard():
    for key, expected in {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
                          "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
                          "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}.items():
        assert os.getenv(key) == expected
    frozen = json.loads((HERE / "prereg_21d.json").read_text())
    assert frozen["cpu_core_hour_cap"] == 32


def test_pilot_headlines(replay):
    _, handoff = replay
    assert handoff["verdict"] == "STOP"
    assert handoff["task2"] == "NOT TRIGGERED"
    assert handoff["fixed_passes"] == handoff["family_passes"] == []
    expected = {
        "P-M": ("FAIL", 1, 0, 1),
        "P-D": ("FAIL", 0, 1, 0),
        "P-B": ("UNDETERMINED", 3, 0, 0),
        "P-AQ": ("UNDETERMINED", 22, 28, 12),
        "P-II": ("UNDETERMINED", 9, 3, 6),
        "P-FN": ("UNDETERMINED", 1, 0, 1),
    }
    for key, item in handoff["candidate_results"].items():
        assert item["label"] == LABEL
        assert (item["outcome"], item["members_clearing_all_168_guarded_samples"],
                item["members_with_a_guarded_failure_in_168_samples"],
                item["members_clearing_all_21_empirical_peak_envelopes"]) == expected[key]
    ctx = handoff["context"]
    assert ctx["19E_rows"] == {"lead_g2": 6048, "stress_exact": 2016}
    assert ctx["20E_aggregates"] == 9072 and ctx["20E_underlying_comparisons"] == 217728
    assert ctx["distinct_gain_samples"] == 120 and ctx["draw_gain_samples"] == 168
    assert ctx["X20E_geometric_all_Lambda_bath_only"] == {"holes": 5985, "phase": 63}
    assert ctx["minimum_geometric_mirror_guarded_loop_minus_one_at_unit_overlap"] == pytest.approx(
        1.9977129915e-6, rel=1e-11)
    assert ctx["independent_max_absolute_amplitude_discrepancy"] < 2e-14


def test_main_margin_examples_and_all_archived_comparisons(replay):
    screen, _ = replay
    members = {(r["candidate"], tuple(r["parameters"])): r for r in screen["members"]}
    assert len(members) == 68
    assert members[("P-M", ())]["worst_sampled_signed_loop_margin_numerical"] == -1
    assert members[("P-D", ())]["worst_sampled_signed_loop_margin_numerical"] == pytest.approx(
        0.005318844075952)
    assert members[("P-B", ("0.1",))]["largest_guarded_upper_squared_loop_minus_one"] == pytest.approx(
        -5.3615644943e-6, rel=1e-8)
    for key, expected in [(("P-AQ", ("8pi", "1", True)), -0.09962339935281951),
                          (("P-II", ("0.003", "infinity")), -0.0006950268771444227),
                          (("P-FN", ()), -0.497340577712024)]:
        assert members[key]["guarded_band_peak_envelope_worst_signed_loop_margin"] == pytest.approx(
            expected, abs=1e-12)
    for r in members.values():
        assert sum(r["sample_counts"].values()) == 168 and len(r["per_draw_counts"]) == 7
        for counts in r["surrogates"].values():
            for key, expected in [("lead_g2", 6048), ("stress_exact", 2016),
                                  ("20E_distinct", 252), ("20E_aggregates", 2268)]:
                assert sum(counts[key].values()) == expected


def test_frozen_window_arithmetic(replay):
    _, handoff = replay
    counts = handoff["gate5_frozen_test_accounting"]
    n = (counts["local_number_of_postulates_including_controls"] * counts["events"]
         * counts["program_reserved_slots"])
    alpha = Q(counts["overall_alpha_fraction"])
    assert n == 144
    assert Q(1, 371) <= alpha < Q(1, 370)
    assert Q(1, 53334) <= alpha/n < Q(1, 53333)


def test_mutation_of_contact_changes_sign():
    g = Q("1.005318844075952")
    def assert_cleared(contact):
        square = amplitude_square("P-II", (contact, "infinity"), Q(0))
        assert compare_sample(g, square) == "clears"
    assert_cleared("0.003")
    with pytest.raises(AssertionError):
        assert_cleared("0.0003")


def test_certified_constant_enclosure():
    assert Q("3.14159265358979323846264") < PI[0] <= PI[1] < Q("3.14159265358979323846265")
    assert Q("1.005318844075952")-GUARD > 1


def assert_handoff_matches(proposed, regenerated):
    assert dump_json(proposed) == dump_json(regenerated)


def leaf_paths(tree, path=()):
    if isinstance(tree, dict) and tree:
        for key, val in tree.items():
            yield from leaf_paths(val, (*path, key))
    elif isinstance(tree, list) and tree:
        for i, val in enumerate(tree):
            yield from leaf_paths(val, (*path, i))
    else:
        yield path, tree


def test_reproduces_every_handoff_field_and_screen_byte(replay):
    screen, expected = replay
    actual_bytes = (HERE / "wave22_handoff.json").read_text()
    assert actual_bytes == dump_json(expected)
    assert (HERE / "screen_21d.json").read_text() == dump_json(screen)
    actual = json.loads(actual_bytes, parse_constant=reject_constant)
    assert_handoff_matches(actual, expected)
    for path, original in leaf_paths(actual):
        mutation = deepcopy(actual)
        parent = mutation
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] = "MUTATION" if original != "MUTATION" else None
        with pytest.raises(AssertionError):
            assert_handoff_matches(mutation, expected)


def lean(source):
    return subprocess.run([LEAN, str(source)], cwd=HERE, capture_output=True, text=True)


def test_lean_frozen_theorems_and_axioms():
    original = HERE / "Freeze21D.lean"
    source = original.read_text()
    assert re.findall(r"^import (.*)", source, re.M) == ["Init"]
    assert not re.search(r"\bsorry\b|native_decide", source)
    assert "version 4.36.0" in subprocess.check_output([LEAN, "--version"], text=True)
    result = lean(original)
    assert result.returncode == 0 and result.stderr == ""
    assert "warning" not in result.stdout.casefold()
    assert len(result.stdout.splitlines()) == len(re.findall(r"^theorem ", source, re.M)) == 11
    axioms = re.findall(r"depends on axioms: \[([^]]*)\]", result.stdout)
    assert {name.strip() for line in axioms for name in line.split(",")} <= {
        "propext", "Classical.choice", "Quot.sound"}


@pytest.mark.parametrize(("before", "after", "invalidates"), [
    ("weakest : Nat := 9991054975", "weakest : Nat := 9991054976", "thresholdPins"),
    ("programSlots : Nat := 8", "programSlots : Nat := 7", "frozenFamilySize"),
    ("decide (o = .fixedPass)", "decide (o = .familyPass)", "familyAloneStops"),
])
def test_live_lean_mutations(before, after, invalidates):
    source = (HERE / "Freeze21D.lean").read_text()
    assert source.count(before) == 1 and f"theorem {invalidates} " in source
    temporary = HERE / "LiveMutation21D.lean"
    with temporary.open("x", encoding="utf-8") as file:
        file.write(source.replace(before, after))
    try:
        result = lean(temporary)
        assert result.returncode != 0
        assert "error" in (result.stdout+result.stderr).casefold()
    finally:
        temporary.unlink()
