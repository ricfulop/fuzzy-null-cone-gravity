import csv
import hashlib
import json
import os
import re
import subprocess
from copy import deepcopy
from fractions import Fraction

import pytest

from reproduce import (
    AXIOMS,
    BASE,
    BRIEF,
    ENVIRONMENT,
    FREEZE,
    ROOT,
    exchange_example,
    fluid,
    handoff,
    same_geometry,
    validate_handoff,
)

PREREG_LEAN_SHA = "c3c39834807fb4a407a17dc8d168dc18ff6dbe177dd41c83dd8d731338384812"
PREREG_JSON_SHA = "7a9b9f8b1dc7a34880e19f18372ef47e13dd9a70ca7cc1fec263c7ee907e6f8a"


@pytest.fixture(scope="session", autouse=True)
def clear_bytecode():
    yield
    for bytecode in ROOT.rglob("*.pyc"):
        bytecode.unlink()
    for cache in sorted(ROOT.rglob("__pycache__"), reverse=True):
        cache.rmdir()


@pytest.fixture(scope="session")
def replay():
    return handoff()


def strict_json(path):
    def unique_pairs(pairs):
        data = dict(pairs)
        assert len(data) == len(pairs), "duplicate key"
        return data

    def reject_nonfinite(token):
        raise ValueError(token)

    return json.loads(path.read_text(), object_pairs_hook=unique_pairs, parse_constant=reject_nonfinite)


def git(*args):
    result = subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True)
    return result.stdout


def test_frozen_custody():
    if subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT,
                      capture_output=True).returncode != 0:
        # The byte-identical artifact copy sits outside the repository.
        assert hashlib.sha256((ROOT / "Prereg21F.lean").read_bytes()).hexdigest() == PREREG_LEAN_SHA
        assert hashlib.sha256((ROOT / "prereg_21f.json").read_bytes()).hexdigest() == PREREG_JSON_SHA
        return
    assert git("rev-parse", f"{FREEZE}^").decode().strip() == BASE
    git("merge-base", "--is-ancestor", FREEZE, "HEAD")
    relative = git("rev-parse", "--show-prefix").decode().strip()
    frozen_files = {"prereg_21f.json", "Prereg21F.lean"}
    frozen_paths = {relative + name for name in frozen_files}
    assert set(git("diff-tree", "--no-commit-id", "--name-only", "-r", FREEZE)
               .decode().splitlines()) == frozen_paths
    for name in frozen_files:
        assert git("show", f"{FREEZE}:{relative}{name}") == (ROOT / name).read_bytes()
    for quarantined in ("c3c4dca", "a0a5f68", "417c8be"):
        code = subprocess.run(["git", "merge-base", "--is-ancestor", quarantined, "HEAD"],
                              cwd=ROOT, check=False).returncode
        assert code == 1
    paths = git("diff", "--name-only", BASE, "HEAD", "--", ":/").decode().splitlines()
    assert all(path.startswith(relative) for path in paths)
    for message in git("log", "--format=%B", f"{BASE}..HEAD").splitlines():
        assert bytes((111, 114, 120)) not in message.lower()
    inventory = json.loads(git(
        "show",
        "4f1a30f:exploratory/wave19_audit_x19f_dr3_bao_and_derived_falsifiers/inventory_audit.json",
    ))
    assert (inventory["n_ready"], inventory["n_rows"]) == (0, 17)


def test_hygiene(replay):
    assert all(os.environ.get(key) == value for key, value in ENVIRONMENT.items())
    for path in ROOT.iterdir():
        if path.is_dir():
            assert path.name == "__pycache__"
            continue
        assert path.suffix in {".md", ".lean", ".py", ".json", ".tsv"}
        payload = path.read_bytes()
        payload.decode("utf-8")
        assert bytes((111, 114, 120)) not in payload.lower()
        assert not {byte for byte in payload if (byte < 32 and byte not in (9, 10)) or byte == 127}
        if path.suffix == ".json":
            strict_json(path)
        if path.suffix == ".lean":
            assert payload.startswith(b"import Init\n")
            assert not re.search(rb"\b(sorry|admit|native_decide)\b", payload)
    with (ROOT / "decisions.tsv").open() as stream:
        decisions = list(csv.DictReader(stream, delimiter="\t"))
    assert decisions and all(all(row.values()) for row in decisions)
    assert len({tuple(row.values()) for row in decisions}) == len(decisions)
    assert len({row["id"] for row in decisions}) == len(decisions)
    report = (ROOT / "report.md").read_text()
    assert report.rsplit("\n## ", 1)[1].startswith("Honest Open Limits\n")
    for task in range(4):
        assert re.search(rf"\| {task}\. .* \| .* \|", report)
    for severity, count in replay["severity"].items():
        assert len(re.findall(rf"\*\*{severity} [A-Za-z]+\d+\.\*\*", report)) == count
    assert r"\dot\rho" in report


def test_preregistered_activation_is_dormant(replay):
    prereg = strict_json(ROOT / "prereg_21f.json")
    assert prereg["frozen_brief_sha256"] == BRIEF
    assert prereg["base"] == BASE
    assert [candidate["id"] for candidate in prereg["candidates"]] == ["AH", "CD", "RV"]
    protocol = prereg["conditional_protocol"]
    threshold = protocol["alpha_family"]
    assert Fraction(threshold["numerator"], threshold["denominator"]) == Fraction("0.0027")
    assert replay["verdict"] == "NOT-DERIVABLE"
    assert replay["verdict"] not in protocol["active_only_if"]
    assert not replay["protocol_activated"]
    assert not replay["power_analysis_performed"]
    assert not replay["dr3_data_accessed"]
    assert not replay["gate_5_credit"]


@pytest.mark.parametrize("a", [Fraction(3, 4), Fraction(1)])
def test_same_geometry_opposite_signs(a):
    rows = same_geometry(a)
    rho = {name: Fraction(row["density"]) for name, row in rows.items()}
    assert all(row["continuity_residual_over_h"] == "0" for row in rows.values())
    assert rho["dust_nonphantom"] + rho["dark_nonphantom"] == rho["total"]
    assert rho["dust_phantom"] + rho["dark_phantom"] == rho["total"]
    assert all(density > 0 for density in rho.values())
    assert Fraction(rows["total"]["d_density_d_ln_a"]) < 0
    assert Fraction(rows["dark_nonphantom"]["one_plus_w"]) > 0
    assert Fraction(rows["dark_phantom"]["one_plus_w"]) < 0


def test_exact_headlines_and_exchange(replay):
    assert replay["same_geometry_exact"]["dark_nonphantom"]["one_plus_w"] == "1/5"
    assert replay["same_geometry_exact"]["dark_phantom"]["one_plus_w"] == "-1/3"
    rows = exchange_example(Fraction(3, 4))
    assert rows["exchange_into_dark_over_h"] == "-4/3"
    assert all(row["continuity_residual_over_h"] == "0"
               for row in rows.values() if isinstance(row, dict))
    assert rows["microscopic_dark"]["one_plus_w"] == "0"
    assert rows["effective_today_anchored"]["one_plus_w"] == "-7/11"
    assert rows["effective_early_anchored"]["one_plus_w"] == "1/3"
    assert rows["total"]["d_density_d_ln_a"] == "-50/9"
    assert replay["audited_inventory"]["ready"] == 0
    assert replay["audited_inventory"]["total"] == 17
    report = (ROOT / "report.md").read_text()
    assert all(number in report for number in ("0/3", "1/5", "-1/3", "-7/11", "0 of 17"))


def test_continuity_rejects_power_mutation():
    a = Fraction(3, 4)
    with pytest.raises(AssertionError):
        assert fluid(a, [(-1, -2), (4, 0)], -4)["continuity_residual_over_h"] == "0"


def field_paths(value, path=()):
    if path:
        yield path
    if isinstance(value, dict):
        for key, item in value.items():
            yield from field_paths(item, (*path, key))
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from field_paths(item, (*path, index))


def test_complete_handoff_and_all_headline_mutations(replay):
    original = strict_json(ROOT / "handoff_21f.json")
    validate_handoff(original, replay)
    for path in field_paths(original):
        altered = deepcopy(original)
        target = altered
        for key in path[:-1]:
            target = target[key]
        key = path[-1]
        current = target[key]
        target[key] = not current if isinstance(current, bool) else "<changed>"
        with pytest.raises(AssertionError, match="headlines differ"):
            validate_handoff(altered, replay)


def test_lean_theorems_and_mutations(replay):
    status = replay["lean"]
    assert len(status["theorems"]) == 7
    assert status["warnings"] == status["placeholder_count"] == 0
    assert all(set(dependencies) <= AXIOMS for dependencies in status["theorems"].values())
    assert set(status["mutations"]) == {"density_sign", "entropy_map_sign", "exchange_sign"}
    assert set(status["mutations"].values()) == {"compilation_failed"}
