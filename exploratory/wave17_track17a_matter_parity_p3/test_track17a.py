import json
import os
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

import geometry
import intersections as ix
import reproduce
from lean_check import replay

HERE = Path(__file__).resolve().parent
BASE_SHA = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for p in sorted(HERE.rglob("__pycache__"), key=lambda p: -len(p.parts)):
        p.rmdir()


@pytest.fixture(scope="session")
def outputs():
    return tuple(json.loads(json.dumps(value, allow_nan=False)) for value in reproduce.handoffs())


def reject_constant(value):
    raise ValueError(value)


def finite_json(path):
    return json.loads(path.read_text(), parse_constant=reject_constant)


def test_scope_and_hygiene():
    caps = dict(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
                TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    for n, value in caps.items():
        assert os.environ.get(n) == value
    banned = bytes([111, 114, 120])
    for path in HERE.rglob("*"):
        assert banned not in path.name.lower().encode()
        if not path.is_file() or path.suffix == ".pyc":
            continue
        assert banned not in path.read_bytes().lower()
        if path.suffix == ".json":
            finite_json(path)
    root = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"],
                                       text=True, cwd=HERE).strip())
    for commit in ("HEAD", "ddc1b73", "6a4e603"):
        rc = subprocess.run(["git", "merge-base", "--is-ancestor", "c3c4dca", commit],
                            cwd=root).returncode
        assert rc == 1
    assert subprocess.check_output(["git", "merge-base", "HEAD", BASE_SHA],
                                   cwd=root, text=True).strip() == BASE_SHA
    changed = subprocess.check_output(["git", "diff", "--name-only", BASE_SHA], cwd=root,
                                      text=True).splitlines()
    assert all(p.startswith(str(HERE.relative_to(root))+"/") for p in changed)
    assert not any(HERE.rglob("*.png")) and not any(HERE.rglob("*.pdf"))
    rows = (HERE/"decisions.tsv").read_text().splitlines()
    assert len(rows) == len(set(rows))
    assert all(len(r.split("\t")) == 3 for r in rows)
    report = (HERE/"report.md").read_text()
    assert "## Honest Open Limits" in report
    assert report.rfind("\n## ") == report.index("\n## Honest Open Limits")
    for severity in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert severity in report


def test_fan_and_grading():
    assert len(geometry.CONES) == 67
    sr = set(map(frozenset, geometry.stanley_reisner()))
    assert {n for n in sr if n <= set(geometry.FIBRE)} == geometry.EXPECTED_SR
    cox = geometry.cox_degrees()

    def degree(p):
        return tuple(sum(c*cox[n][i] for (n,), c in p.items()) for i in range(7))

    assert degree(ix.QCLASS) == degree(
        ix.lin({"e0": 1, "e1": 1}))
    for i, m in geometry.MONOMIALS.items():
        poly = ix.lin({"a": geometry.DEGREES[i], "z": int("e0" not in m.split())})
        for name in m.split():
            poly = ix.add(poly, ix.divisor(name))
        assert degree(poly) == degree(ix.PCLASS)


@pytest.mark.parametrize("prime", [32003, 1000003])
def test_chart_coverage(prime):
    seen = []
    for row in finite_json(HERE/f"charts_{prime}.json"):
        cone = tuple(row["cone"])
        assert row["unit"] is True
        assert cone not in seen
        expected = sorted({next(iter(set(cone)-set(pre))) for pre in seen
                           if len(set(cone)-set(pre)) == 1})
        assert row["forced_zero"] == expected
        seen.append(cone)
    assert set(seen) == {c for c in geometry.CONES if "z" not in c}
    for c in set(geometry.CONES)-set(seen):
        assert "z" in c and not {"e0", "e1"} & set(c)
    checks = finite_json(HERE/f"base_{prime}.json")
    assert [row["chart"] for row in checks] == list(geometry.BASE)
    assert all(value is True for row in checks for k, value in row.items() if k != "chart")


def test_two_intersection_engines(outputs):
    g, _, cert = outputs
    products = list(map(tuple, g["divisor_products"]))
    for i, a in enumerate(products):
        for j, b in enumerate(products):
            p = ix.mul({ix.monomial(*a, *b): 1}, ix.YCLASS)
            assert ix.integrate(p, ix.chow_top) == cert["all_gram"][i][j]
    assert ix.integrate(ix.mul(ix.chern()[4], ix.YCLASS), ix.chow_top) == 1086
    flux = {tuple(m.split("*")): Fraction(c) for m, c in g["flux"]["class"].items()}
    cycle = {tuple(m.split("*")): Fraction(c) for m, c in g["obstruction"]["ambient_pushforward"].items()}
    assert ix.integrate(ix.mul(flux, cycle), ix.chow_top) == 0
    assert ix.integrate(ix.mul(ix.chern()[2], cycle), ix.chow_top) == 1


def assert_payload(actual, expected):
    assert json.dumps(actual, sort_keys=True, allow_nan=False) == json.dumps(
        expected, sort_keys=True, allow_nan=False)


@pytest.mark.parametrize("index,name", list(enumerate(
    ("p3_geometry_handoff.json", "p3_spectrum_handoff.json", "arithmetic.json"))))
def test_payload_consistency(outputs, index, name):
    assert_payload(finite_json(HERE/name), outputs[index])


def test_payload_mutations(outputs):
    probes = (("euler",), ("hodge_11_21_31_22", 1), ("flux", "x_L_order"),
              ("obstruction", "shifted_pairing"), ("flux", "N_D3_formal"),
              ("smoothness", "32003", "chart_count"),
              ("couplings", "tau_star_anticanonical"))
    for path in probes:
        m = json.loads(json.dumps(outputs[0]))
        node = m
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = "__mutation__"
        with pytest.raises(AssertionError):
            assert_payload(m, outputs[0])
    m = json.loads(json.dumps(outputs[1]))
    m["curves"]["22"]["parity_mod_2"] = 1
    with pytest.raises(AssertionError):
        assert_payload(m, outputs[1])


def test_headlines(outputs):
    g, s, _ = outputs
    assert g["hodge_11_21_31_22"] == [6, 0, 167, 736]
    assert (g["euler"], g["c2_squared"], g["rank"], g["discriminant_absolute"]) == (
        1086, 842, 11, 663552)
    f = g["flux"]
    assert (f["G_squared"], f["x_squared"], f["x_L_order"], f["N_D3_formal"]) == (
        "5/2", "207", 24, 44)
    assert g["obstruction"]["shifted_pairing"] == "1/2"
    assert g["obstruction"]["self_intersection"] == 5
    assert g["obstruction"]["vertical_projection_square"] == "-1/2"
    assert len(f["x_divisor_product_pairings"]) == 21
    assert f["smallest_integral_vertical_family_number"] is None
    assert list(s["operator_parities_mod_2"].values()) == [1, 1, 1]
    assert (s["yukawa"]["up"]["degree"], s["yukawa"]["down"]["degree"]) == (6, 22)
    assert (g["couplings"]["tau_star_anticanonical"], g["couplings"]["SU2_over_SU3_tree_inverse"]) == (2, 2)


def test_lean_replay():
    assert_payload(replay(), finite_json(HERE/"lean_result.json"))
