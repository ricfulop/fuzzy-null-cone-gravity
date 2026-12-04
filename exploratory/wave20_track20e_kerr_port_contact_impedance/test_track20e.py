"""Preregistration, arithmetic, physics scope, serialized output, and hygiene checks."""

import copy
import csv
import gzip
import io
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

import pytest

from freeze_inputs import BASE, HERE, build, json_text, lean_text
from reproduce import PRE_SHA, run, table_text

LEAN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for file in HERE.rglob("*.pyc"):
        file.unlink()
    for folder in sorted(HERE.rglob("__pycache__"), reverse=True):
        folder.rmdir()


@pytest.fixture(scope="session")
def generated():
    return run()


def git(*args, check=True):
    return subprocess.run(("git", *args), check=check, cwd=HERE, capture_output=True, text=True)


def strict_json(path):
    def reject(nonfinite):
        raise ValueError(f"Non-finite value {nonfinite}")

    def unique(pairs):
        decoded = dict(pairs)
        assert len(pairs) == len(decoded)
        return decoded

    return json.loads(path.read_text(), parse_constant=reject, object_pairs_hook=unique)


def check_json(actual, expected):
    assert json_text(actual) == json_text(expected)


def test_frozen_inputs_from_pins():
    frozen = build()
    check_json(strict_json(HERE/"prereg_20e.json"), frozen)
    assert (HERE/"Freeze20E.lean").read_text() == lean_text(frozen)
    assert len(frozen["D_need"]["rows"]) == 84
    assert 9.99e-7 < frozen["D_need"]["weakest_witness"] < 1e-6
    assert 0.00265 < frozen["D_need"]["largest_band_estimate"] < 0.00266
    assert frozen["floor"]["alpha50_GW250114"] is None
    assert 0.97049 < frozen["floor"]["reflectivity_proxy_screen"] < 0.97050


def test_freeze_ancestry():
    assert git("rev-parse", PRE_SHA+"^").stdout.strip() == BASE
    assert git("merge-base","--is-ancestor",PRE_SHA,"HEAD",check=False).returncode == 0
    for excluded in ("c3c4dca", "a0a5f68", "417c8be"):
        for source in ("HEAD","2baf373","84b24ac","427b03c","7623682","ef74368"):
            assert git("merge-base","--is-ancestor",excluded,source,check=False).returncode == 1
    relative = HERE.relative_to(Path(git("rev-parse","--show-toplevel").stdout.strip()))
    paths = ("prereg_20e.json","Freeze20E.lean","freeze_inputs.py")
    for name in paths:
        assert git("show",f"{PRE_SHA}:{relative/name}").stdout == (HERE/name).read_text()
    assert all(x.startswith(str(relative)+"/") for x in
               git("diff","--name-only",BASE,"HEAD").stdout.splitlines())


def test_geometry_and_table_regeneration(generated):
    geometry, rows, _ = generated
    check_json(strict_json(HERE/"geometry.json"),geometry)
    assert gzip.decompress((HERE/"port_table.csv.gz").read_bytes()).decode() == table_text(rows)
    assert len(rows) == 9072
    assert {r["underlying_rows"] for r in rows} == {24}
    assert {r["passivity"] for r in rows} == {"POSITIVE_REAL"}
    for draw in geometry:
        assert len(draw["points"]) == 101
        for point in draw["points"]:
            assert point["Pi00"] < 0 < point["angular_min"]
            assert point["Pi_chi_chi_over_lapse_sq"] < 0
            assert 2.7e-81 < point["ratio"] < 1.06e-80


def test_three_contact_regimes(generated):
    _, rows, handoff = generated
    counts = handoff["numbers"]["counts"]
    assert counts == dict(geometric_rechecked_fail=6048, stress_rechecked_fail=2016,
                          FAIL_GUARDED_WITNESS=64479, CLEARS_EMPIRICAL_BAND_PEAK=147456, UNRESOLVED=5793)
    for contact, overlap, status in (
        (0, 1, "FAIL_GUARDED_WITNESS"), (0, 1e66, "FAIL_GUARDED_WITNESS"),
        (0.003, 1, "CLEARS_EMPIRICAL_BAND_PEAK"), (1, 0, "CLEARS_EMPIRICAL_BAND_PEAK"),
    ):
        subset = [r for r in rows if r["contact_re"] == contact and r["Lambda"] == overlap]
        assert len(subset) == 252
        assert {r["gain"] for r in subset} == {status}
        if contact == 0:
            assert min(r["guarded_loop_witness_lower_min"] for r in subset) > 1+1e-8
        elif contact == 0.003:
            assert min(r["abs_R_all_line_lower"] for r in subset) > 0.994
            assert max(r["estimated_loop_peak_upper_max"] for r in subset) < 0.99931
        else:
            assert all(r["abs_R_all_line_upper"] == 0 for r in subset)


def test_handoff_regeneration_and_headlines(generated):
    expected = generated[2]
    saved = strict_json(HERE/"wave21_handoff.json")
    check_json(saved, expected)
    assert saved["outcome"] == "UNDERDETERMINED" and saved["recommendation"] == "HOLD"
    assert not saved["detection_band_eligible"]
    assert all(value is None for value in saved["physical_port"].values())
    numbers = saved["numbers"]
    assert numbers["Sigma_B6"]["states"] == 2497
    assert abs(numbers["Sigma_B6"]["sigma_norm"] - 0.1604771169401506) < 1e-14
    assert numbers["max_all_line_at_unit_Lambda"] < 4.73e-73
    assert numbers["min_guarded_mirror_margin"] > 1.9977e-6
    assert numbers["max_relative_witness_density_error"] < 4e-14


def leaf_paths(value):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from ((key, *path) for path in leaf_paths(child))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from ((index, *path) for path in leaf_paths(child))
    else:
        yield ()


def test_every_handoff_leaf_mutation_is_caught(generated):
    expected = generated[2]
    for path in leaf_paths(expected):
        altered = copy.deepcopy(expected)
        node = altered
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = "changed serialized scalar"
        with pytest.raises(AssertionError):
            check_json(altered, expected)


def test_damping_threshold_mutation_is_caught():
    altered = strict_json(HERE/"prereg_20e.json")
    altered["D_need"]["rows"][0]["D_need_band_estimate"] *= 0.9
    with pytest.raises(AssertionError):
        check_json(altered, build())


def test_hygiene():
    banned = bytes((111, 114, 120))
    for path in HERE.iterdir():
        if path.is_dir():
            assert path.name == "__pycache__"
            continue
        content = path.read_bytes()
        assert banned not in path.name.lower().encode()
        if path.suffix == ".gz":
            content = gzip.decompress(content)
        assert banned not in content.lower()
        if path.suffix == ".json":
            strict_json(path)
    assert banned not in git("log","--format=%s",f"{BASE}..HEAD").stdout.lower().encode()
    report = (HERE/"report.md").read_bytes()
    assert re.search(rb"[\x00-\x08\x0b-\x1f\x7f]",report) is None
    assert b"## Honest Open Limits" in report
    decisions = list(csv.DictReader(io.StringIO((HERE/"decisions.tsv").read_text()),delimiter="\t"))
    assert len({r["id"] for r in decisions}) == len(decisions)
    assert len({tuple(r.values())[1:] for r in decisions}) == len(decisions)
    assert all(len(r)==4 and all(r.values()) for r in decisions)


def lean(path):
    return subprocess.run([LEAN, path], capture_output=True, text=True,
                          env=os.environ|{"ELAN_OFFLINE":"1"})


def test_lean_freeze_axioms():
    path = HERE/"Freeze20E.lean"
    src = path.read_text()
    assert "native_decide" not in src and "sorry" not in src
    assert re.findall(r"^import (.*)$",src,re.MULTILINE) == ["Init"]
    result = lean(path)
    assert result.returncode == 0 and result.stderr == ""
    assert result.stdout.count("does not depend on any axioms") == 4
    assert "warning" not in result.stdout.lower()


@pytest.mark.parametrize(("original","mutation"), [
    ("(1000002535713613,", "(1000003535713613,"),
    ("def mirrorTol : Nat := 100000", "def mirrorTol : Nat := 1000000000"),
    ("def weakScan : Nat := 3000000000000", "def weakScan : Nat := 2000000000000"),
    ("def proxyCeiling : Nat := 970496", "def proxyCeiling : Nat := 999999"),
])
def test_live_lean_mutations(original, mutation):
    source = (HERE/"Freeze20E.lean").read_text()
    assert source.count(original) == 1
    with tempfile.NamedTemporaryFile(mode="w",dir=HERE,suffix=".lean") as trial:
        trial.write(source.replace(original,mutation))
        trial.flush()
        result = lean(trial.name)
        assert result.returncode != 0
        assert "decide" in result.stdout + result.stderr
