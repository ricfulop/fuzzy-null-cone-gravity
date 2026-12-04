from copy import deepcopy
import csv
from fractions import Fraction
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np
from PIL import Image
import pytest

from localization import OrderedIntegral, partitions, spins, symmetry
from reproduce import ROOT, summarize, totals
from residues import normalized_prefactor, residues, target

SLUG = "wave17-track17d-ikkt-polarized-localization-2026-12-03"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def reject_constant(token):
    raise ValueError(f"JSON constant {token} violates RFC 8259")


def unique_members(items):
    output = dict(items)
    if len(output) != len(items):
        raise ValueError("Repeated JSON member")
    return output


def read_json(name):
    return json.loads((ROOT/name).read_text(), parse_constant=reject_constant,
                      object_pairs_hook=unique_members)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for file in ROOT.rglob("*.pyc"):
        file.unlink()
    for folder in sorted(ROOT.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        folder.rmdir()


@pytest.fixture(scope="module")
def ledger():
    return (read_json("real_benchmarks.json"), read_json("anchor_results.json"),
            read_json("residue_results.json"))


def test_partitions_and_multiplicities():
    assert list(partitions(3)) == [(1, 1, 1), (1, 2), (3,)]
    assert list(partitions(4)) == [(1, 1, 1, 1), (1, 1, 2), (1, 3), (2, 2), (4,)]
    assert [symmetry(p) for p in partitions(3)] == [6, 1, 1]
    assert [symmetry(p) for p in partitions(4)] == [24, 2, 1, 2, 1]
    assert list(spins(1, 2)) == [1]
    assert list(spins(2, 2)) == [0, 2]


def test_weighted_centre_and_moment():
    masses = np.array([0.25, 0.5, 1.5])
    weights = np.array([1, 1, 2])
    centre = np.average(masses, weights=weights)
    q = np.dot(weights, (masses-centre)**2)
    ordered = OrderedIntegral((1, 1, 2), 2, float("inf"))
    z, moment = ordered(np.diff(masses)[None, :])[0]
    assert moment/z == pytest.approx(q, rel=1e-14)


def test_sector_coverage_and_accuracy(ledger):
    real, _, _ = ledger
    expected = {(n, o, part) for n in (3, 4) for o in (2.0, 4.2, 8.0) for part in partitions(n)}
    found = {(sum(row["partition"]), row["omega"], tuple(row["partition"])) for row in real["sectors"]}
    assert len(found) == len(real["sectors"]) == 24 and found == expected
    assert not real["stopped"]
    assert real["thread_caps"] == {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
                                  "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4"}
    for row in real["sectors"]:
        assert all(item["status"] == "converged" for item in row["cubature"])
        methods = row["methods"]
        for name, error in (("Z", "Z_error"), ("numerator", "numerator_error")):
            a, b = (method[name] for method in methods.values())
            assert abs(a-b) <= sum(method[error] for method in methods.values())
    assert float(max(row["Z_relative_gap"] for row in totals(real["sectors"]))) == pytest.approx(
        3.24680747e-8, rel=5e-4
    )
    assert float(max(row["moment_relative_gap"] for row in totals(real["sectors"]))) == pytest.approx(
        2.04690667e-8, rel=5e-4
    )


@pytest.mark.parametrize("n,o,z,m", [
    (3, 2.0, 6.80286660e33, -8.46128486),
    (3, 4.2, 2.13074346e33, 2.36040007),
    (3, 8.0, 7.93084782e43, 17.99999999),
    (4, 2.0, 9.04869808e61, -12.03644729),
    (4, 4.2, 9.29081873e61, 10.78670598),
    (4, 8.0, 9.59953420e88, 45.0),
])
def test_headline_values(ledger, n, o, z, m):
    row = next(row for row in totals(ledger[0]["sectors"]) if (row["N"], row["omega"]) == (n, o))
    for method in row["methods"].values():
        assert method["Z_SU"] == pytest.approx(z, rel=1e-6)
        assert method["moment_SU"] == pytest.approx(m, rel=1e-6)
        assert method["moment_SU_error"] / abs(m) < 2e-5
    assert row["Z_relative_gap"] < 1e-6 and row["moment_relative_gap"] < 1e-6


def test_five_anchors(ledger):
    anchors = ledger[1]
    assert anchors["passed"] and anchors["max_relative_error"] < 1e-8
    assert len(anchors["T1"]) == 5 and len(anchors["irrep"]) == 9
    assert anchors["T2"]["omega_direct"] == pytest.approx(4.204650425067124, rel=1e-13)
    assert anchors["T2"]["paper_precision_consistent"]
    assert anchors["T3"]["exact_equal"]
    assert all(0 < anchors[key]["asymptotic_relative_error"] < 1e-8 for key in ("T4", "T5"))


def test_residue_exact_values(ledger):
    actual = ledger[2]
    for n, values in (
        (3, ("20003/154350", "499/51450", "1000/1029")),
        (4, ("21559315153/280985600000", "638072111/140492800000", "403/351232",
             "23375021/89915392", "1331/1372")),
    ):
        rows = actual[str(n)]["sectors"]
        assert tuple(r["Z_over_base"] for r in rows) == values
        assert tuple(r["alternative_Z_over_base"] for r in rows) == values
        assert sum(map(Fraction, values)) == target(n)
    assert actual["3"]["published_sectors_equal"]
    assert residues((1, 2))[0] * normalized_prefactor((1, 2)) == Fraction(499, 51450)
    assert residues((2, 2))[0] * normalized_prefactor((2, 2)) == Fraction(23375021, 89915392)


def assert_handoff(data, ledger):
    expected = summarize(*ledger)
    assert json.dumps(data, sort_keys=True, allow_nan=False) == json.dumps(
        expected, sort_keys=True, allow_nan=False
    )


def test_handoff_all_fields_and_mutations(ledger):
    data = read_json("handoff.json")
    assert_handoff(data, ledger)
    assert data["benchmark_verdict"] == data["anchor_verdict"] == "PASS"
    assert 0 < data["cpu_tasks_2_3_seconds"] < 7200 and data["remote_spend_usd"] == 0

    def leaves(node, location=()):
        if isinstance(node, dict):
            for key, value in node.items():
                yield from leaves(value, (*location, key))
        elif isinstance(node, list):
            for idx, value in enumerate(node):
                yield from leaves(value, (*location, idx))
        else:
            yield location

    for item in leaves(data):
        mutation = deepcopy(data)
        node = mutation
        for key in item[:-1]:
            node = node[key]
        node[item[-1]] = "__mutated__"
        with pytest.raises(AssertionError):
            assert_handoff(mutation, ledger)


def test_key_input_mutation_is_detected(ledger):
    changed, anchors, exact = deepcopy(ledger)
    row = next(row for row in changed["sectors"] if row["partition"] == [1, 1, 1]
               and row["omega"] == 2.0)
    row["methods"]["gauss"]["Z"] *= 1.1
    assert summarize(changed, anchors, exact)["benchmark_verdict"] == "FAIL"
    with pytest.raises(AssertionError):
        assert_handoff(read_json("handoff.json"), (changed, anchors, exact))


def test_sector_tsv_matches_ledger(ledger):
    with (ROOT/"sectors.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) == 48
    for data, sector in zip(rows, (r for r in ledger[0]["sectors"] for _ in range(2)), strict=True):
        assert int(data["N"]) == sum(sector["partition"])
        assert float(data["omega"]) == sector["omega"]
        assert data["partition"] == "+".join(map(str, sector["partition"]))
        method = sector["methods"][data["method"]]
        assert float(data["Z_SU"]) == method["Z"]
        assert float(data["moment_SU"]) == method["moment"]
        assert float(data["numerator_estimated_abs_error"]) == method["numerator_error"]


def test_strict_json_and_hygiene():
    expected = ("2", "2", "2", "4", "1", "1")
    required = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "TORCH_NUM_THREADS", "ELAN_OFFLINE", "PYTHONDONTWRITEBYTECODE")
    assert tuple(os.environ.get(key) for key in required) == expected
    token = bytes((111, 114, 120))
    for file in ROOT.rglob("*"):
        if file.is_file() and file.suffix != ".pyc":
            assert token not in file.read_bytes().lower(), file
            if file.suffix == ".json":
                read_json(file.name)
    with pytest.raises(ValueError):
        json.loads('{"n":NaN}', parse_constant=reject_constant)
    decisions = (ROOT/"decisions.tsv").read_text().splitlines()
    assert len(decisions) == len(set(decisions))
    assert len(decisions) == len({r.split("\t")[0] for r in decisions})
    report = (ROOT/"report.md").read_text()
    assert report.rsplit("\n## ", 1)[1].splitlines()[0] == "Honest Open Limits"
    for severity in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert severity in report


def test_figure_fonts_and_resolution():
    png = ROOT/"sector_shares.png"
    with Image.open(png) as image:
        assert image.format == "PNG"
        assert tuple(round(n) for n in image.info["dpi"]) == (300, 300)
    pdf = ROOT/"sector_shares.pdf"
    lines = subprocess.check_output(["/opt/homebrew/bin/pdffonts", pdf], text=True).splitlines()
    fonts = {line.split()[0].split("+")[-1] for line in lines[2:] if line.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    assert "$" not in (ROOT/"plot_sectors.py").read_text()


def test_lean_certificate():
    data = read_json("lean_results.json")
    assert len(data["theorems"]) == 10 and data["warnings"] == data["sorry"] == 0
    assert "4.36.0" in data["version"] and set(data["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert len({row["theorem"] for row in data["mutations"]}) == 3
    assert all(row["compiler_exit"] != 0 and "error:" in row["compiler_output"]
               for row in data["mutations"])
    source = (ROOT/"Bookkeeping.lean").read_text()
    assert re.findall(r"^import (.+)$", source, flags=re.M) == ["Init"]
    assert not re.search(r"\bsorry\b|\bnative_decide\b", source)


def test_git_provenance():
    def git(*args):
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True)
    assert git("branch", "--show-current").stdout.strip() == f"research/{SLUG}"
    assert git("merge-base", "--is-ancestor", "c3c4dca", "HEAD").returncode == 1
    assert git("merge-base", BASE, "HEAD").stdout.strip() == BASE
    token = "".join(map(chr, (111, 114, 120)))
    assert token not in git("log", "-1", "--format=%B").stdout.lower()
    assert all(Path(p).parts[:2] == ("exploratory", ROOT.name)
               for p in git("diff", "--name-only", BASE, "HEAD").stdout.splitlines())
