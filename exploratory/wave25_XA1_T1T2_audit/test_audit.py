"""Tests for the cross-family T1/T2 audit of @vertex 0a69325c (unchanged in 3fcc1d44 for T1/T2).

Run (from this folder):
  PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with numpy --with scipy --with mpmath --with sympy \
      --with pytest python -m pytest -p no:cacheprovider -W error -q test_audit.py
"""
import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE))

import mpmath as mp  # noqa: E402
import pytest  # noqa: E402
import sympy as sp  # noqa: E402

import audit_t1t2 as A  # noqa: E402
import p6_ibp as P6  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
T1T2_FILE = "exploratory/wave25_XA1_rtail_unconditional/certify_rtail_unconditional.py"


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
    return json.loads((HERE / name).read_text(), parse_constant=bad)


def _summary_from_rows(r):
    return {
        "P1_pass": all(x["target_ub_is_upper"] and x["target_lbs_conservative"] and x["markov_max_abs_dP_200_at_1"]
                       for x in r["P1"]),
        "P2_pass": not r["P2"]["failures"],
        "P3_pass": r["P3"]["all_exact_equal"] and r["P3"]["jacobi_coeffs_match_sympy"],
        "P4_pass": r["P4"]["wigner_ok"] and r["P4"]["szego_value_at_1"] and r["P4"]["szego_max_on_grid"],
        "P5_pass": all(v["ig1_max_ratio_to_bound"] <= 1 and v["ig2_max_ratio_to_bound"] <= 1 for v in r["P5"].values()),
    }


# ---------------------------------------------------------------- stored verdicts
def test_p1_p5_all_pass_and_consistent_with_rows():
    r = _load("audit_t1t2_results.json")
    assert r["target_commit"] == A.COMMIT
    assert r["summary"] == _summary_from_rows(r) and all(r["summary"].values())
    assert r["P3"]["n_rows"] == 136


def test_p6_all_pass():
    s = _load("p6_ibp_results.json")
    assert all(s["summary"].values())
    for v in s["E3_E4"].values():
        assert 0.04 < v["K_rel_slack"] < 0.05 and v["margin_x0_auditor"] > v["margin_x0_target"] > 3.5e-5


def test_target_pin_and_t1t2_code_unchanged_in_3fcc1d44():
    raw = A.git_show(A.RES_PATH)
    assert hashlib.sha256(raw).hexdigest() == A.GATE["target"]["files_sha256"][A.RES_PATH]
    diff = subprocess.run(["git", "diff", "-U0", "0a69325c", "3fcc1d44", "--", ":(top)" + T1T2_FILE],
                          check=True, capture_output=True, text=True).stdout
    changed = [ln for ln in diff.splitlines() if ln[:1] in "+-" and not ln.startswith(("+++", "---"))]
    # only Bessel-reference docstrings/comments changed (C_inf tail / T3 helpers), none in certify_T1/T2
    assert len(changed) == 9 and all(("DLMF" in ln) or ln.startswith("+      which proves") for ln in changed)
    hunks = [ln for ln in diff.splitlines() if ln.startswith("@@")]
    assert not any("certify_T2_high_l_large_x" in h or "certify_T1_low_l_large_m" in h for h in hunks)


# ---------------------------------------------------------------- independent spot recomputation
def test_p3_closed_form_exact_spot_l_1001():
    c1 = Fr("28.01")
    ph = A.phi_coeffs(c1)
    h4 = [0, 0, Fr(1125, 8) * (c1 - 28), 0, -Fr(15, 8) * (210 * c1 - 10584), 0, Fr(15, 8) * (63 * c1 - 3780)]
    l, x = 1001, Fr(3, 40)
    j04, j40 = A.jacobi_y_coeffs(l - 2, 0, 4), A.jacobi_y_coeffs(l - 2, 4, 0)
    direct = A.int_poly_times_jacobi(ph, j04, x)
    bdy = sum(c * x**k for k, c in enumerate(j40))
    cf = (15 * (c1 - 84) * bdy + A.int_poly_times_jacobi(h4, j40, x)) / (16 * (l - 1) * l * (l + 1) * (l + 2))
    assert direct == cf


def test_ig2_alternating_lemma_a_numeric_grid():
    # A_2(x) = int phi y/(1+y) dp >= (|mu2| - |mu3| x) x^2 on [3/40, 1] (numerical sanity, not a certificate)
    mp.mp.dps = 30
    for c1s in A.RUNGS:
        c1 = mp.mpf(Fr(c1s).numerator) / Fr(c1s).denominator
        phi = lambda t: (1 - t) ** 3 * (c1 * t + (2100 - 51 * c1) / 8 * t**2 + 63 * (c1 - 60) / 8 * t**3)
        m = [mp.quad(lambda t: phi(t) * t ** (2 * j), [0, 1]) for j in range(4)]
        assert abs(m[0] - 1) < 1e-25 and abs(m[1]) < 1e-25 and m[2] < 0 and m[3] < 0
        for k in range(41):
            x = mp.mpf(3) / 40 + (1 - mp.mpf(3) / 40) * k / 40
            a2 = mp.quad(lambda t: phi(t) * x * t * t / (1 + x * t * t), [0, 1])
            assert a2 >= (abs(m[2]) - abs(m[3]) * x) * x**2


# ---------------------------------------------------------------- mutation tests (must break)
def test_mutation_wrong_jacobi_parameters_break_closed_form():
    c1 = Fr("28.01")
    ph = A.phi_coeffs(c1)
    h4 = [0, 0, Fr(1125, 8) * (c1 - 28), 0, -Fr(15, 8) * (210 * c1 - 10584), 0, Fr(15, 8) * (63 * c1 - 3780)]
    l, x = 8, Fr(1, 2)
    direct = A.int_poly_times_jacobi(ph, A.jacobi_y_coeffs(l - 2, 0, 4), x)
    wrong = A.jacobi_y_coeffs(l - 2, 0, 4)  # (0,4) in place of (4,0)
    cf = (15 * (c1 - 84) * sum(c * x**k for k, c in enumerate(wrong)) + A.int_poly_times_jacobi(h4, wrong, x)) / (
        16 * (l - 1) * l * (l + 1) * (l + 2))
    assert direct != cf


def test_mutation_wrong_lowering_factor_detected():
    p, x = sp.symbols("p x")
    z = 1 - 2 * x * p**2
    n, k = 5, 2
    lhs = sp.diff(p ** (2 * k) * sp.jacobi(n, k, 4 - k, z), p)
    rhs_bad = 2 * (n + k + 1) * p ** (2 * k - 1) * sp.jacobi(n, k - 1, 5 - k, z)
    assert sp.expand(lhs - rhs_bad) != 0


def test_mutation_bernstein_and_power_break_p6():
    s = _load("p6_ibp_results.json")
    assert not any(s["E5_mutation_no_quarter"].values()) and not any(s["E5_mutation_nu_3_halves"].values())


def test_mutation_p5_detects_inflated_value():
    # a 2500x tighter claimed K must be violated by the direct values (worst ratio ~5.6e-4 at 28.01)
    r = _load("audit_t1t2_results.json")["P5"]["28.01"]
    assert r["ig1_max_ratio_to_bound"] * 2500 > 1


# ---------------------------------------------------------------- tamper tests
@pytest.mark.parametrize("key", ["P1_pass", "P2_pass", "P3_pass", "P4_pass", "P5_pass"])
def test_tamper_summary_detected(key):
    r = copy.deepcopy(_load("audit_t1t2_results.json"))
    r["P3"]["all_exact_equal"] = False if key == "P3_pass" else r["P3"]["all_exact_equal"]
    r["P2"]["failures"] = [[1, 1]] if key == "P2_pass" else r["P2"]["failures"]
    r["P1"][0]["target_ub_is_upper"] = False if key == "P1_pass" else r["P1"][0]["target_ub_is_upper"]
    r["P4"]["wigner_ok"] = False if key == "P4_pass" else r["P4"]["wigner_ok"]
    if key == "P5_pass":
        r["P5"]["30"]["ig2_max_ratio_to_bound"] = 1.5
    assert _summary_from_rows(r) != r["summary"]


def test_tamper_target_pin_detected(monkeypatch):
    gate = copy.deepcopy(A.GATE)
    gate["target"]["files_sha256"][A.RES_PATH] = "0" * 64
    monkeypatch.setattr(A, "GATE", gate)
    with pytest.raises(AssertionError, match="target pin mismatch"):
        A.target_constants()


def test_verdict_file_matches_gate_rule():
    v = _load("audit_verdict.json")
    assert v["verdict"] == "AUDIT_CONFIRMED_WITH_NOTES" and v["verdict"] in A.GATE["verdict_rules"]
    assert v["critical"] == 0 and v["major"] == 0
    assert v["p_results_sha256"] == {n: hashlib.sha256((HERE / n).read_bytes()).hexdigest()
                                     for n in ("audit_t1t2_results.json", "p6_ibp_results.json")}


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
    for name in ("audit_t1t2.py", "p6_ibp.py"):
        src = (HERE / name).read_text()
        assert "import certify_rtail" not in src and "from certify_rtail" not in src
