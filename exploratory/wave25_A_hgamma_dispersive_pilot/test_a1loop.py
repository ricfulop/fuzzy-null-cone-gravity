"""Tests for Wave 25 lane A1-loop.

Run (from this folder):
  PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with python-flint==0.9.0 --with sympy --with mpmath \
      --with pytest python -m pytest -p no:cacheprovider -W error -q test_a1loop.py
"""
import copy
import hashlib
import json
import math
import shutil
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pytest  # noqa: E402
from flint import arb, ctx  # noqa: E402

import cinf_cert  # noqa: E402
import g1_exact_ig1 as ig1  # noqa: E402
import g1_exact_ig2 as ig2  # noqa: E402
import g2_g3_sm  # noqa: E402
import reproduce  # noqa: E402
import tail_lemma_a  # noqa: E402

LADDER = ["28.0033", "28.01", "28.1", "29", "30"]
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
    return json.loads((HERE / name).read_text(), parse_constant=bad)


# ---------------------------------------------------------------- headline numbers
def test_g0_all_pass():
    g0 = _load("g0_results.json")
    assert all(g0[k] for k in ("G0a_pass", "G0b_pass", "G0c_pass", "G0d_pass"))


@pytest.mark.parametrize("c1", LADDER)
def test_r_low_counts(c1):
    a = _load("g1_ig1_results_L200.json")["ladder"][c1]
    b = _load("g1_ig2_results_L200.json")["ladder"][c1]
    assert (a["n_spins"], a["n_certified_positive"]) == (101, 101)
    assert (b["n_spins"], b["n_certified_positive"]) == (199, 199)


def test_cinf_headlines():
    res = {r["c1"]: r for r in _load("cinf_cert_results.json")["results"]}
    for c1 in ["30", "29", "28.1", "28.01"]:
        assert res[c1]["certified"] is True
    assert res["28.0033"]["certified"] is False
    assert res["28.0033"]["mid"]["status"] == "NEGATIVE"
    assert res["28.0033"]["mid"]["at"] == 296.0625


def test_lemma_a_all_ladder():
    rows = _load("tail_lemma_a.json")
    assert [r["c1"] for r in rows] == LADDER and all(r["lemma_holds"] for r in rows)
    assert {r["c1"]: r["mu2"] for r in rows}["28.01"] == "-9799/277200"


def test_g2_g3_recomputes_and_headlines():
    stored = _load("g2_g3_results.json")
    fresh = json.loads(json.dumps(g2_g3_sm.compute(), allow_nan=False))
    assert fresh == stored
    p = stored["M_eq_me_primary"]
    assert math.isclose(p["allowed_negativity_units_1_over_M2MP2"], 2443.398, rel_tol=1e-6)
    assert math.isclose(p["g2_SM_lower_units_1_over_M2MP2"], 2.95026e38, rel_tol=1e-5)
    assert math.isclose(p["k_star"], 8.2512e-36, rel_tol=1e-4)
    assert stored["G2_pass_primary"] and stored["G2_discriminates_sign"]
    assert p["C_scaled"] == {"1e-30": True, "1e-33": True, "1e-35": True, "1e-36": False, "1e-38": False}
    assert math.isclose(stored["G3"]["beta_SM_fermions_plus_W_GeV-2"], -26.6534, rel_tol=1e-5)


def test_g3_interval_and_per_poly_dump():
    g3 = _load("g2_g3_results.json")["G3"]
    lo, hi = g3["beta_SM_interval_GeV-2"]
    assert math.isclose(lo, -26.6534, rel_tol=1e-5) and math.isclose(hi, -24.7104, rel_tol=1e-5)
    hlo, hhi = g3["beta_SM_interval_HMRV_mostly_plus_GeV-2"]
    assert (hlo, hhi) == (-hi, -lo) and hlo > 0  # MAJOR-SIGN-01: beta_Dirac > 0 in (-,+,+,+)
    d = _load("g1_per_poly_verdicts_L200.json")
    assert d["n_rows"] == 1500 == len(d["rows"]) and all(r["verdict"] == "POS" for r in d["rows"])
    for c1 in LADDER:
        n1 = sum(r["c1"] == c1 and r["functional"] == "Ig1" for r in d["rows"])
        n2 = sum(r["c1"] == c1 and r["functional"] == "Ig2_lower_K60" for r in d["rows"])
        assert (n1, n2) == (101, 199)
    mu = ig1.moments(Fr("28.01"), 201)
    a = ig1.to_int_poly(ig1.lambda_poly(200, mu))
    row = next(r for r in d["rows"] if r == {**r, "functional": "Ig1", "l": 200, "c1": "28.01"})
    import g1_verdict_dump
    assert row["int_poly_sha256"] == g1_verdict_dump.poly_sha(a)


def test_handoff_matches_rebuild():
    assert _load("wave25_handoff.json") == json.loads(json.dumps(reproduce.build_handoff(), allow_nan=False))
    h = _load("wave25_handoff.json")
    assert h["c1_star"] == "28.01" and h["G1_per_c1"]["28.01"]["G1_grade"] == "CERTIFIED-FINITE"
    assert h["G2"]["grade"] == "PASS-CONDITIONAL-ON-R_TAIL"
    assert h["hmrv_delta_0p0033_refuted"] is True and h["link1_pass_claimed"] is False
    assert h["remote_spend_usd"] == 0


# ---------------------------------------------------------------- independent spot recomputation
def test_cinf_negative_at_28p0033_recomputed():
    ctx.prec = 256
    C = cinf_cert.Cert("28.0033")
    val = C.enclose_mid(arb(Fr(4737, 16).numerator) / 16)  # b = 296.0625
    assert val < 0 and abs(float(val.mid()) + 2.183e-12) < 2e-15


def test_cinf_positive_at_28p01_same_point():
    ctx.prec = 256
    assert cinf_cert.Cert("28.01").enclose_mid(arb(4737) / 16) > 0


def test_r_low_spot_l_200():
    mu = ig1.moments(Fr("28.01"), 201)
    assert ig1.certify_positive_01(ig1.to_int_poly(ig1.lambda_poly(200, mu)))[0] == "POS"
    mu2 = ig1.moments(Fr("28.01"), 202)
    assert ig1.certify_positive_01(ig1.to_int_poly(ig2.lower_poly(200, mu2, Fr("28.01"), 60)))[0] == "POS"


# ---------------------------------------------------------------- mutation tests (must FAIL the certificate)
def test_mutation_c1_below_28_tail_negative():
    # leading tail 75(c1-28)/8 b^-3 < 0 for c1 < 28: the certificate must see C_inf < 0 at large b
    ctx.prec = 256
    assert cinf_cert.Cert("27.5").enclose_mid(arb(1000)) < 0


def test_mutation_descartes_rejects_interior_root():
    # (2y-1)^2 - 1/100 has roots 0.45, 0.55 inside (0,1)
    a = ig1.to_int_poly([Fr(1) - Fr(1, 100), Fr(-4), Fr(4)])
    assert ig1.certify_positive_01(a)[0] != "POS"
    assert ig1.certify_positive_01(ig1.to_int_poly([Fr(1, 100), Fr(-4), Fr(4)]))[0] != "POS"


def test_mutation_lemma_a_sign_flip():
    # a functional with flipped sign must violate the lemma
    orig = ig1.phi_coeffs
    try:
        ig1.phi_coeffs = lambda c1: [-x for x in orig(c1)]
        assert tail_lemma_a.lemma("28.01")["lemma_holds"] is False
    finally:
        ig1.phi_coeffs = orig


def test_mutation_reverse_sign_sm_excluded_but_scaled_tiny_allowed():
    r = g2_g3_sm.compute()
    assert r["M_eq_me_primary"]["C_reverse_SM_excluded"] is True
    assert r["M_eq_me_primary"]["C_scaled"]["1e-38"] is False


# ---------------------------------------------------------------- tamper tests
def test_tamper_input_pin_detected(tmp_path, monkeypatch):
    d = tmp_path / "inputs"
    shutil.copytree(HERE / "inputs", d)
    f = d / "beta_g2_handoff.json"
    f.write_bytes(f.read_bytes().replace(b"360", b"361", 1))
    monkeypatch.setattr(g2_g3_sm, "INP", d)
    with pytest.raises(ValueError, match="pin mismatch"):
        g2_g3_sm.load_pinned()


@pytest.mark.parametrize("path,value", [
    (("G2", "grade"), "PASS"),
    (("G1_per_c1", "28.01", "G1_grade"), "CERTIFIED"),
    (("G1_per_c1", "28.0033", "G1_grade"), "CERTIFIED-FINITE"),
    (("link1_pass_claimed",), True),
    (("c1_star",), "28.0033"),
])
def test_tamper_handoff_detected(path, value):
    h = copy.deepcopy(_load("wave25_handoff.json"))
    node = h
    for k in path[:-1]:
        node = node[k]
    node[path[-1]] = value
    assert h != json.loads(json.dumps(reproduce.build_handoff(), allow_nan=False))


def test_handoff_input_shas_match_pins():
    assert _load("wave25_handoff.json")["inputs_sha256"] == g2_g3_sm.PINS


def test_design_gate_sha_in_handoff():
    assert _load("wave25_handoff.json")["design_gate_sha256"] == hashlib.sha256(
        (HERE / "design_gate.json").read_bytes()).hexdigest()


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
