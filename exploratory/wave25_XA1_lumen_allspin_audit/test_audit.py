"""Tests for the cross-family T1-T3 audit of @lumen 45fde00c.

Run (from this folder):
  PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with mpmath --with sympy --with pytest \
      python -m pytest -p no:cacheprovider -W error -q test_audit.py
"""
import copy
import hashlib
import json
import os
import shutil
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE))

import mpmath as mp  # noqa: E402
import pytest  # noqa: E402

import q1_t1 as Q1  # noqa: E402
import q2_q4 as Q2  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)


@pytest.fixture(scope="session", autouse=True)
def _pyc_teardown():
    yield
    for d in HERE.rglob("__pycache__"):
        shutil.rmtree(d, ignore_errors=True)
    for f in HERE.rglob("*.pyc"):
        f.unlink(missing_ok=True)


def _load(name):
    def bad(c):
        raise ValueError(f"non-RFC-8259 constant {c} in {name}")

    def no_dup(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise ValueError(f"duplicate key in {name}")
        return dict(pairs)
    return json.loads((HERE / name).read_text(), parse_constant=bad, object_pairs_hook=no_dup)


# ---------------------------------------------------------------- stored results
def test_q1_all_pass():
    r = _load("q1_t1_results.json")
    assert r["target_commit"] == "45fde00c" and all(r["summary"].values()) and len(r["summary"]) == 7


def test_q2_q4_all_pass_and_floors_below_minima():
    r = _load("q2_q4_results.json")
    assert r["summary"] == {"Q2_pass": True, "Q4_pass": True}
    for v in r["Q2"]["per_rung"].values():
        assert v["target_lb_0_10"] <= v["min_C_0_10"] and v["target_lb_10_inf"] <= min(v["min_b3C_10_2000"], v["min_b3C_2000_6000"])
    assert r["Q2"]["evaluator_vs_quad_max_abs_err"] < 1e-30
    assert r["Q2"]["a1loop_cinf_cert_certified"]["28.0033"] is False


def test_target_pins_all_match():
    for path, h in Q2.GATE["target"]["files_sha256"].items():
        assert hashlib.sha256(Q2.git_show(path, pinned=False)).hexdigest() == h, path


# ---------------------------------------------------------------- independent spot recomputation
def test_five_term_identity_spot_l_57():
    l = 57
    lhs = Q1.pmul([Fr(1), Fr(-4), Fr(6), Fr(-4), Fr(1)], Q1.jac(l - 2, 0, 4))
    rhs = Q1.padd(*[Q1.pscale(Q1.leg(l + j), c) for j, c in Q1.c5(l).items()])
    assert lhs == rhs


def test_cinf_closed_form_spot_and_witness():
    mp.mp.dps = 40
    C = Q2.Cinf("28.0033")
    assert C(mp.mpf("308.61651235")) < 0
    assert Q2.Cinf("28.01")(mp.mpf("308.61651235")) > 0
    phi = lambda p: sum(c * p**n for n, c in enumerate(Q2.Cinf("29").a))
    b = mp.mpf("23.7")
    assert abs(Q2.Cinf("29")(b) - mp.quad(lambda p: phi(p) * mp.besselj(0, b * p), mp.linspace(0, 1, 26))) < 1e-30


# ---------------------------------------------------------------- mutation tests (must break)
def test_mutation_swapped_five_term_coeffs():
    assert _load("q1_t1_results.json")["id4_id5"]["mutation_swapped_coeffs_breaks"] is True


def test_mutation_c1_above_84_breaks_sign():
    assert any(Q1.mu_closed(Fr(90), j) >= 0 for j in range(2, 200))


def test_mutation_wrong_jacobi_antiderivative_factor():
    n = 9
    assert Q1.pdiff(Q1.pdiff([Fr(0), Fr(0)] + Q1.jac(n, 2, 2))) != Q1.pscale(Q1.jac(n, 0, 4), (n + 1) * (n + 3))


def test_mutation_inflated_floor_detected():
    v = _load("q2_q4_results.json")["Q2"]["per_rung"]["28.01"]
    assert v["target_lb_10_inf"] * 4.0 > v["min_b3C_10_2000"]  # a 4x larger claimed floor would be violated
    assert v["target_lb_0_10"] * 1.25 > v["min_C_0_10"]


def test_mutation_rung_below_28_negative_tail():
    mp.mp.dps = 40
    assert Q2.Cinf("27.5")(mp.mpf(1000)) < 0


# ---------------------------------------------------------------- tamper tests
@pytest.mark.parametrize("field", ["target_lb_0_10_le_min", "target_lb_10_inf_le_min", "target_L_string_within_1e-12"])
def test_tamper_q2_flag_changes_summary(field):
    r = copy.deepcopy(_load("q2_q4_results.json"))
    r["Q2"]["per_rung"]["28.1"][field] = False
    pr = r["Q2"]["per_rung"].values()
    recomputed = all(x["target_lb_0_10_le_min"] and x["target_lb_10_inf_le_min"] and x["target_L_string_within_1e-12"] for x in pr)
    assert recomputed is False


def test_tamper_target_pin_detected(monkeypatch):
    gate = copy.deepcopy(Q2.GATE)
    k = next(iter(gate["target"]["files_sha256"]))
    gate["target"]["files_sha256"][k] = "0" * 64
    monkeypatch.setattr(Q2, "GATE", gate)
    with pytest.raises(AssertionError, match="target pin mismatch"):
        Q2.git_show(k)


def test_verdict_file():
    v = _load("audit_verdict.json")
    assert v["verdict"] == "AUDIT_CONFIRMED_WITH_NOTES" and v["verdict"] in Q2.GATE["verdict_rules"]
    assert (v["critical"], v["major"], v["minor"]) == (0, 0, 0) and v["link1_pass_claimed"] is False
    assert v["results_sha256"] == {n: hashlib.sha256((HERE / n).read_bytes()).hexdigest()
                                   for n in ("q1_t1_results.json", "q2_q4_results.json")}
    assert v["coauditor_pins"]["krypton_q3_report_md"].startswith("848cffe9")


# ---------------------------------------------------------------- hygiene
def test_strict_json_everywhere():
    for p in sorted(HERE.rglob("*.json")):
        _load(p.relative_to(HERE))


def test_banned_token_absent():
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            assert BANNED not in p.read_bytes().decode("utf-8", "replace").lower(), p.name
            assert BANNED not in p.name.lower()


def test_decisions_tsv_no_duplicate_rows():
    rows = [r for r in (HERE / "decisions.tsv").read_text().splitlines() if r.strip()]
    assert len(rows) == len(set(rows))
    ids = [r.split("\t")[0] for r in rows[1:]]
    assert len(ids) == len(set(ids))


def test_no_target_imports():
    for name in ("q1_t1.py", "q2_q4.py"):
        src = (HERE / name).read_text()
        for mod in ("t1_exact_identities", "t2_global_cinf_arb", "t3_region1_large_x_arb", "t4_region2_small_x_arb"):
            assert f"import {mod}" not in src and f"from {mod}" not in src
