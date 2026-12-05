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
import subprocess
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
    return reproduce._strict((HERE / name).read_bytes(), str(name))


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
    assert math.isclose(p["k_star"], 8.2820e-36, rel_tol=1e-4)  # D31: conservative (g2_SM_lower)
    assert math.isclose(p["k_star_total_informational"], 8.2512e-36, rel_tol=1e-4)
    assert p["k_star"] == p["allowed_negativity_units_1_over_M2MP2"] / p["g2_SM_lower_units_1_over_M2MP2"]
    assert p["k_star"] > p["k_star_total_informational"]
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
    assert h["c1_star"] == "28.01"
    assert {c: h["G1_per_c1"][c]["G1_grade"] for c in LADDER} == {
        "28.0033": "FAIL", "28.01": "CERTIFIED", "28.1": "CERTIFIED", "29": "CERTIFIED", "30": "CERTIFIED"}
    assert h["G2"]["grade"] == "PASS" and h["G2"]["c1_used"] == "28.01"
    assert h["R_tail_routes_agree_28p0033_refuted"] is True
    assert h["G2"]["G1c_import"]["consistent_with_G2_inputs"] is True
    assert h["G2"]["G1c_import"]["H0_GeV"] == "1.43692352e-42"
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
    (("G2", "grade"), "PASS-CONDITIONAL-ON-R_TAIL"),
    (("G1_per_c1", "28.01", "G1_grade"), "CERTIFIED-FINITE"),
    (("G1_per_c1", "30", "R_tail_finite_l_gt_200_rigorous"), False),
    (("R_tail_provenance", "vertex_3fcc1d44", "audit_ok"), False),
    (("G2", "G1c_import", "H0_GeV"), "1.4369e-42"),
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


# ---------------------------------------------------------------- R_tail provenance (D23)
@pytest.mark.parametrize("name", sorted(reproduce.RTAIL_ROUTES))
def test_rtail_vendored_handoff_equals_source_commit(name):
    r = reproduce.RTAIL_ROUTES[name]
    src = subprocess.run(["git", "show", f"{r['source_commit']}:{r['source_path']}"], cwd=HERE,
                         capture_output=True, check=True).stdout
    assert hashlib.sha256(src).hexdigest() == r["sha256"] == hashlib.sha256((HERE / r["file"]).read_bytes()).hexdigest()


@pytest.mark.parametrize("name", sorted(reproduce.RTAIL_ROUTES))
def test_rtail_audit_verdict_committed_at_audit_commit(name):
    r = reproduce.RTAIL_ROUTES[name]
    src = subprocess.run(["git", "show", f"{r['audit_commit']}:{r['audit_source_path']}"], cwd=HERE,
                         capture_output=True, check=True).stdout
    assert hashlib.sha256(src).hexdigest() == r["audit_sha256"] == hashlib.sha256(
        (HERE / r["audit_file"]).read_bytes()).hexdigest()


def test_lane_folder_self_contained_no_parent_paths():
    # krypton #2404: every pinned provenance file lives inside this folder, so the mirror replays standalone
    for r in reproduce.RTAIL_ROUTES.values():
        for k in ("file", "audit_file"):
            assert ".." not in Path(r[k]).parts and (HERE / r[k]).is_file()
    assert ".." not in Path(reproduce.G1C_PIN["file"]).parts


def test_tamper_rtail_pin_detected(monkeypatch):
    routes = copy.deepcopy(reproduce.RTAIL_ROUTES)
    routes["lumen_45fde00c"]["sha256"] = "0" * 64
    monkeypatch.setattr(reproduce, "RTAIL_ROUTES", routes)
    with pytest.raises(ValueError, match="pin mismatch"):
        reproduce.build_handoff()


def test_tamper_g1c_pin_detected(monkeypatch):
    monkeypatch.setattr(reproduce, "G1C_PIN", {**reproduce.G1C_PIN, "sha256": "f" * 64})
    with pytest.raises(ValueError, match="pin mismatch"):
        reproduce.build_handoff()


def test_mutation_one_route_drops_rung_reverts_to_finite(monkeypatch):
    orig = reproduce.route_rungs

    def drop(name, d):
        rungs, ref = orig(name, d)
        return (rungs - {Fr("28.01")} if name.startswith("vertex") else rungs), ref
    monkeypatch.setattr(reproduce, "route_rungs", drop)
    h = reproduce.build_handoff()
    assert h["G1_per_c1"]["28.01"]["G1_grade"] == "CERTIFIED-FINITE"
    assert h["G1_per_c1"]["28.1"]["G1_grade"] == "CERTIFIED"
    assert h["G2"]["grade"] == "PASS-CONDITIONAL-ON-R_TAIL"


def test_mutation_audit_major_finding_blocks_promotion(monkeypatch):
    orig = reproduce.load_pinned

    def bad_audit(rel, h):
        d = orig(rel, h)
        return {**d, "major": 1} if rel == reproduce.RTAIL_ROUTES["lumen_45fde00c"]["audit_file"] else d
    monkeypatch.setattr(reproduce, "load_pinned", bad_audit)
    h = reproduce.build_handoff()
    assert h["R_tail_provenance"]["lumen_45fde00c"]["audit_ok"] is False
    assert all(h["G1_per_c1"][c]["G1_grade"] in ("CERTIFIED-FINITE", "FAIL") for c in LADDER)
    assert h["G2"]["grade"] == "PASS-CONDITIONAL-ON-R_TAIL"


def test_mutation_refuted_rung_stays_fail_even_if_route_claims_it(monkeypatch):
    orig = reproduce.route_rungs
    monkeypatch.setattr(reproduce, "route_rungs", lambda n, d: (orig(n, d)[0] | {Fr("28.0033")}, orig(n, d)[1]))
    h = reproduce.build_handoff()
    assert h["G1_per_c1"]["28.0033"]["G1_grade"] == "FAIL" and h["c1_star"] == "28.01"


def test_mutation_g1c_h0_mismatch_flagged(monkeypatch):
    orig = reproduce.load_pinned

    def bad(rel, h):
        d = orig(rel, h)
        if rel == reproduce.G1C_PIN["file"]:
            d = copy.deepcopy(d)
            d["inputs"]["H0_GeV"] = "1.4369e-42"
        return d
    monkeypatch.setattr(reproduce, "load_pinned", bad)
    assert reproduce.build_handoff()["G2"]["G1c_import"]["consistent_with_G2_inputs"] is False


# ---------------------------------------------------------------- corrupted-promotion fixtures (pumice #2402, D25)
def _patched_json(monkeypatch, name, mutate):
    real = json.loads

    def fake_loads(txt, *a, **k):
        d = real(txt, *a, **k)
        if (isinstance(txt, str) and txt == (HERE / name).read_text()) or (
                isinstance(txt, bytes) and txt == (HERE / name).read_bytes()):
            d = mutate(copy.deepcopy(d))
        return d
    monkeypatch.setattr(reproduce.json, "loads", fake_loads)


@pytest.mark.parametrize("pair", [(0, 0), (1, 1), (100, 100)])
def test_corrupt_rlow_counts_block_promotion(monkeypatch, pair):
    def m(d):
        d["ladder"]["28.01"]["n_spins"], d["ladder"]["28.01"]["n_certified_positive"] = pair
        return d
    for name in ("g1_ig1_results_L200.json", "g1_ig2_results_L200.json"):
        _patched_json(monkeypatch, name, m)
        h = reproduce.build_handoff()
        assert h["G1_per_c1"]["28.01"]["G1_grade"] == "OPEN" and h["G2"]["grade"] == "FAIL"
        monkeypatch.undo()


@pytest.mark.parametrize("name,key,value", [
    ("g1_ig1_results_L200.json", "L", 198), ("g1_ig1_results_L200.json", "L", 0),
    ("g1_ig1_results_L200.json", "L", 200.0), ("g1_ig1_results_L200.json", "L", "200"),
    ("g1_ig2_results_L200.json", "L", 198), ("g1_ig2_results_L200.json", "K_remainder", 40),
])
def test_corrupt_rlow_header_blocks_promotion(monkeypatch, name, key, value):
    def m(d):
        d[key] = value
        return d
    _patched_json(monkeypatch, name, m)
    h = reproduce.build_handoff()
    assert all(h["G1_per_c1"][c]["G1_grade"] in ("OPEN", "FAIL") for c in LADDER)
    assert h["c1_star"] is None and h["G2"]["grade"] == "FAIL"


def test_relabelled_g2_rung_fails(monkeypatch):
    def drop(d):
        d["ladder"]["28.01"]["n_certified_positive"] -= 1
        return d

    def relabel(d):
        d["c1_star"] = "281/10"
        return d
    real = json.loads
    txt1 = (HERE / "g1_ig1_results_L200.json").read_bytes()
    txt2 = (HERE / "g2_g3_results.json").read_bytes()

    def fake(txt, *a, **k):
        d = real(txt, *a, **k)
        return drop(copy.deepcopy(d)) if txt == txt1 else relabel(copy.deepcopy(d)) if txt == txt2 else d
    monkeypatch.setattr(reproduce.json, "loads", fake)
    h = reproduce.build_handoff()
    assert h["c1_star"] == "28.1" and h["G1_per_c1"]["28.01"]["G1_grade"] == "OPEN"
    assert h["G2"]["grade"] == "FAIL" and h["G2"]["G1c_import"]["consistent_with_G2_inputs"] is False


def test_g1c_inconsistency_alone_fails_g2(monkeypatch):
    orig = reproduce.g1c_import
    monkeypatch.setattr(reproduce, "g1c_import", lambda g2: {**orig(g2), "consistent_with_G2_inputs": False})
    h = reproduce.build_handoff()
    assert h["G1_per_c1"]["28.01"]["G1_grade"] == "CERTIFIED" and h["G2"]["grade"] == "FAIL"


@pytest.mark.parametrize("blob,msg", [
    (b'{"a": 1, "a": 2}', "duplicate key"),
    (b'{"x": {"b": 1, "b": 1}}', "duplicate key"),
    (b'{"a": NaN}', "non-RFC-8259"),
    (b'{"a": Infinity}', "non-RFC-8259"),
    (b'{"a": "x\x01y"}', "control byte"),
    (b'{"a": 1}\x00', "control byte"),
    (b'{"a": 1e999}', "non-finite"),
    (b'{"a": [-1E+400]}', "non-finite"),
    (b'{"a": 1e-400}', "underflows"),
    (b'{"a": -2.5E-999}', "underflows"),
])
def test_strict_loader_rejects(blob, msg):
    with pytest.raises(ValueError, match=msg):
        reproduce._strict(blob, "fixture")


def test_strict_loader_keeps_true_zeros_and_subnormals():
    assert reproduce._strict(b'[0.0, -0.0, 0e5, 0.000e-400, 5e-324, 2.2e-308]', "fixture") == [0.0, -0.0, 0.0, 0.0, 5e-324, 2.2e-308]


def test_strict_loader_accepts_whitespace_controls():
    assert reproduce._strict(b'{\n\t"a": 1\r\n}', "fixture") == {"a": 1}


def test_pinned_file_with_duplicate_key_rejected(monkeypatch, tmp_path):
    f = tmp_path / "dup.json"
    f.write_bytes(b'{"verdict": "AUDIT_CONFIRMED", "verdict": "x"}')
    monkeypatch.setattr(reproduce, "HERE", tmp_path)
    with pytest.raises(ValueError, match="duplicate key"):
        reproduce.load_pinned("dup.json", hashlib.sha256(f.read_bytes()).hexdigest())


# ---------------------------------------------------------------- W inputs pinned (cobalt XA1G-m2, D29)
def test_w_inputs_bound_to_pinned_sources():
    w = _load("g2_g3_results.json")["W_inputs"]
    assert w["M_W_GeV"] == g2_g3_sm.M_W_DECLARED == "80.3692" and all(w["checks"].values())
    assert (w["beta_W_alpha_over_pi_m2"], w["g2_W_alpha2_over_m4"]) == ("1/240", "14/5")


def test_a4b_blob_equals_source_commit():
    src = subprocess.run(["git", "show", "f10e255:exploratory/wave25_A4b_sm_matching_enclosure/results/m1_results.json"],
                         cwd=HERE, capture_output=True, check=True).stdout
    assert hashlib.sha256(src).hexdigest() == g2_g3_sm.PINS["a4b_m1_results_f10e255.json"]


def test_mutation_declared_m_w_mismatch_raises(monkeypatch):
    monkeypatch.setattr(g2_g3_sm, "M_W_DECLARED", "80.377")
    with pytest.raises(ValueError, match="W input cross-check failed"):
        g2_g3_sm.compute()


@pytest.mark.parametrize("path,value", [
    (("drummond_hathrell_a6", "species", "w_boson", "beta_Lag_over_alpha_pi_m2"), "1/120"),
    (("euler_heisenberg", "species", "w_boson", "g2_over_alpha2_m4"), "28/5"),
])
def test_mutation_w_coefficient_mismatch_raises(monkeypatch, path, value):
    orig = g2_g3_sm.load_pinned

    def bad():
        d = copy.deepcopy(orig())
        node = d["a4b_m1_results_f10e255.json"]
        for k in path[:-1]:
            node = node[k]
        node[path[-1]] = value
        return d
    monkeypatch.setattr(g2_g3_sm, "load_pinned", bad)
    with pytest.raises(ValueError, match="W input cross-check failed"):
        g2_g3_sm.compute()


# ---------------------------------------------------------------- build_handoff bypasses (cobalt XA1G-m3, D31)
def _with(monkeypatch, name, mutate):
    _patched_json(monkeypatch, name, mutate)
    return reproduce.build_handoff()


def test_g0a_false_kills_r_v0_and_promotion(monkeypatch):
    h = _with(monkeypatch, "g0_results.json", lambda d: {**d, "G0a_pass": False})
    assert all(h["G1_per_c1"][c]["R_V0"] is False for c in LADDER) and h["G0_all_pass"] is False
    assert all(h["G1_per_c1"][c]["G1_grade"] in ("OPEN", "FAIL") for c in LADDER) and h["G2"]["grade"] == "FAIL"


def test_sign_discrimination_false_fails_g2(monkeypatch):
    h = _with(monkeypatch, "g2_g3_results.json", lambda d: {**d, "G2_discriminates_sign": False})
    assert h["G1_per_c1"]["28.01"]["G1_grade"] == "CERTIFIED" and h["G2"]["grade"] == "FAIL"


@pytest.mark.parametrize("value", ["false", "true", 1, None])
def test_truthy_non_bool_rejected(monkeypatch, value):
    def m(d):
        for r in d["results"]:
            if r["c1"] == "28.01":
                r["certified"] = value
        return d
    h = _with(monkeypatch, "cinf_cert_results.json", m)
    assert h["G1_per_c1"]["28.01"]["G1_grade"] == "OPEN" and h["G2"]["grade"] == "FAIL"


@pytest.mark.parametrize("value", ["true", 1])
def test_truthy_g2_pass_flag_rejected(monkeypatch, value):
    h = _with(monkeypatch, "g2_g3_results.json", lambda d: {**d, "G2_pass_primary": value})
    assert h["G2"]["grade"] == "FAIL"


def test_float_count_rejected(monkeypatch):
    def m(d):
        d["ladder"]["28.01"]["n_spins"] = d["ladder"]["28.01"]["n_certified_positive"] = 101.0
        return d
    assert _with(monkeypatch, "g1_ig1_results_L200.json", m)["G1_per_c1"]["28.01"]["G1_grade"] == "OPEN"


def test_nan_in_results_file_rejected(monkeypatch):
    real = reproduce._strict

    def nan(b, name):
        return real(b.replace(b'"G0a_pass": true', b'"G0a_pass": NaN') if name == "g0_results.json" else b, name)
    monkeypatch.setattr(reproduce, "_strict", nan)
    with pytest.raises(ValueError, match="non-RFC-8259"):
        reproduce.build_handoff()


@pytest.mark.parametrize("label,k", [("M_eq_me_primary", 8.2666e-36), ("M_eq_2me_secondary", 2.0831e-36)])
def test_between_threshold_k_separates_conservative_from_total(label, k):
    # pumice #2606: between k*_total and k*_lower the total-SM test excludes the reverse sign, the conservative one admits it
    p = _load("g2_g3_results.json")[label]
    neg, lo, tot = (p["allowed_negativity_units_1_over_M2MP2"], p["g2_SM_lower_units_1_over_M2MP2"],
                    p["g2_SM_total_units_1_over_M2MP2"])
    assert p["k_star_total_informational"] < k < p["k_star"]
    assert -k * tot < -neg and not (-k * lo < -neg)
    assert math.isclose(p["k_star"] / p["k_star_total_informational"] - 1, 0.0037284, rel_tol=1e-4)


# ---------------------------------------------------------------- component co-audits (swift-basalt #2440, D34)
def _mutate_coaudits(monkeypatch, fn):
    orig = reproduce.load_pinned

    def patched(rel, h):
        d = orig(rel, h)
        return fn(copy.deepcopy(d)) if rel == reproduce.COAUDIT_PIN["file"] else d
    monkeypatch.setattr(reproduce, "load_pinned", patched)
    return reproduce.build_handoff()


def _demoted(h):
    return (all(h["G1_per_c1"][c]["G1_grade"] in ("CERTIFIED-FINITE", "FAIL") for c in LADDER)
            and h["G2"]["grade"] == "PASS-CONDITIONAL-ON-R_TAIL")


@pytest.mark.parametrize("route", ["lumen_45fde00c", "vertex_3fcc1d44"])
def test_missing_coaudit_blocks_promotion(monkeypatch, route):
    def drop(d):
        d["routes"][route] = []
        return d
    h = _mutate_coaudits(monkeypatch, drop)
    assert h["R_tail_provenance"][route]["audit_ok"] is False and _demoted(h)


@pytest.mark.parametrize("route", ["lumen_45fde00c", "vertex_3fcc1d44"])
@pytest.mark.parametrize("field,value", [("major", 1), ("critical", 1), ("minor_open", 1), ("major", "0"),
                                         ("major", False), ("verdict", "FAIL"), ("verdict", "pass"),
                                         ("task", "T5")])
def test_bad_coaudit_field_blocks_promotion(monkeypatch, route, field, value):
    def bad(d):
        d["routes"][route][0][field] = value
        return d
    h = _mutate_coaudits(monkeypatch, bad)
    assert h["R_tail_provenance"][route]["audit_ok"] is False and _demoted(h)


@pytest.mark.parametrize("route", ["lumen_45fde00c", "vertex_3fcc1d44"])
@pytest.mark.parametrize("value", [{}, None, [], {"x.py": "ABC"}, {"x.py": "g" * 64}])
def test_coaudit_without_valid_target_shas_blocks_promotion(monkeypatch, route, value):
    # swift-krypton #2932 (D36): an empty or malformed target_files_sha256 must not pass vacuously
    def bad(d):
        d["routes"][route][0]["target_files_sha256"] = value
        return d
    h = _mutate_coaudits(monkeypatch, bad)
    assert h["R_tail_provenance"][route]["audit_ok"] is False and _demoted(h)


@pytest.mark.parametrize("route,edit", [
    ("lumen_45fde00c", lambda tf: tf.pop("results/t4_results.json")),
    ("vertex_3fcc1d44", lambda tf: tf.update({"certify_rtail_unconditional.py": "a" * 64})),
    ("vertex_3fcc1d44", lambda tf: (tf.clear(), tf.update({"missing.py": "b" * 64}))),
    ("vertex_3fcc1d44", lambda tf: tf.update({"extra.py": "c" * 64})),
])
def test_coaudit_file_set_bound_in_code(monkeypatch, route, edit):
    # pumice #2978 (D37): omitted file, wrong 64-hex digest, substituted or extra file all fail closed
    def bad(d):
        edit(d["routes"][route][0]["target_files_sha256"])
        return d
    h = _mutate_coaudits(monkeypatch, bad)
    assert h["R_tail_provenance"][route]["audit_ok"] is False and _demoted(h)


def test_coaudit_expected_files_equal_record():
    rec = _load(reproduce.COAUDIT_PIN["file"])["routes"]
    for (route, task), files in reproduce.COAUDIT_EXPECTED_FILES.items():
        assert [c["target_files_sha256"] for c in rec[route] if c["task"] == task] == [files]


@pytest.mark.parametrize("route", ["lumen_45fde00c", "vertex_3fcc1d44"])
@pytest.mark.parametrize("field,value", [("critical", False), ("major", False), ("major", 0.0), ("major", "0")])
def test_main_audit_counts_must_be_exact_int(monkeypatch, route, field, value):
    # quasar #2974 (D37): main-audit counts get the same exact-int rule as co-audits
    orig = reproduce.load_pinned
    target = reproduce.RTAIL_ROUTES[route]["audit_file"]

    def bad(rel, h):
        d = orig(rel, h)
        return {**d, field: value} if rel == target else d
    monkeypatch.setattr(reproduce, "load_pinned", bad)
    h = reproduce.build_handoff()
    assert h["R_tail_provenance"][route]["audit_ok"] is False and _demoted(h)


def test_lumen_t4_coaudit_must_match_route_artifacts(monkeypatch):
    def bad(d):
        d["routes"]["lumen_45fde00c"][0]["target_files_sha256"]["results/t4_results.json"] = "0" * 64
        return d
    assert _demoted(_mutate_coaudits(monkeypatch, bad))


def test_tamper_coaudit_pin_detected(monkeypatch):
    monkeypatch.setattr(reproduce, "COAUDIT_PIN", {**reproduce.COAUDIT_PIN, "sha256": "e" * 64})
    with pytest.raises(ValueError, match="pin mismatch"):
        reproduce.build_handoff()


def _git_blob(commit, path):
    return subprocess.run(["git", "show", f"{commit}:{path}"], cwd=HERE, capture_output=True, check=True).stdout


@pytest.mark.parametrize("route,base", [("lumen_45fde00c", "exploratory/wave25_A1_rtail_allspin_cert"),
                                        ("vertex_3fcc1d44", "exploratory/wave25_XA1_rtail_unconditional")])
def test_coaudit_target_shas_equal_target_commit_blobs(route, base):
    for c in _load(reproduce.COAUDIT_PIN["file"])["routes"][route]:
        for f, h in c["target_files_sha256"].items():
            assert hashlib.sha256(_git_blob(c["target_commit"], f"{base}/{f}")).hexdigest() == h, f


def test_vertex_t3_coaudit_carries_to_route_commit():
    base = "exploratory/wave25_XA1_rtail_unconditional"
    c = _load(reproduce.COAUDIT_PIN["file"])["routes"]["vertex_3fcc1d44"][0]
    car = c["carried_to_route_commit"]
    assert car["route_commit"].startswith(reproduce.RTAIL_ROUTES["vertex_3fcc1d44"]["source_commit"])
    for f in car["identical"]:
        assert _git_blob(car["route_commit"], f"{base}/{f}") == _git_blob(c["target_commit"], f"{base}/{f}")
    for f, h in car["comment_only_diff"].items():
        assert hashlib.sha256(_git_blob(car["route_commit"], f"{base}/{f}")).hexdigest() == h
        old, new = (_git_blob(x, f"{base}/{f}") for x in (c["target_commit"], car["route_commit"]))
        assert old != new and _ast_no_docstrings(old) == _ast_no_docstrings(new)  # comments/docstrings only


def _ast_no_docstrings(src):
    import ast
    tree = ast.parse(src)
    for node in ast.walk(tree):
        body = getattr(node, "body", None)
        if (isinstance(body, list) and body and isinstance(body[0], ast.Expr)
                and isinstance(body[0].value, ast.Constant) and isinstance(body[0].value.value, str)):
            node.body = body[1:] or [ast.Pass()]
    return ast.dump(tree)


def test_ast_check_detects_code_change():
    assert _ast_no_docstrings(b"def f():\n    \"doc\"\n    return 1  # c\n") == _ast_no_docstrings(
        b"def f():\n    \"other\"\n    return 1\n")
    assert _ast_no_docstrings(b"def f():\n    return 1\n") != _ast_no_docstrings(b"def f():\n    return 2\n")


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
