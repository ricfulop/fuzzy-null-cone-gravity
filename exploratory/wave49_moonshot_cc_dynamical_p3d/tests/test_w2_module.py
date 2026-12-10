"""Fast tests for w2_ckn_regulator.py (no production result is read; no T5 fit is run).

Run from the lane: python3 -B -m pytest -W error -p no:cacheprovider tests/test_w2_module.py
"""
from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import w2_ckn_regulator as W  # noqa: E402

_spec = importlib.util.spec_from_file_location("w49_verdict_for_w2_tests", LANE / "verdict.py")
V = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V)
GATE = V.load_gate()

mpmath = pytest.importorskip("mpmath")


def test_interface_and_parts():
    assert W.MECHANISM == "w2" and W.RESULTS_NAME == "w2_ckn_regulator.json"
    full = W.parts("full")
    assert full[0] == "common" and len(full) == 61 and len(set(full)) == 61
    assert len(W.parts("smoke")) == 4
    for p in full[1:]:
        shape, arg, gi, dof = W._parse_part(p)
        assert W._profile_part(shape, arg, gi, dof) == p
    with pytest.raises(ValueError):
        W.run_part("rho-Q-omega-g9-free")


def test_spectrum_aggregation():
    n_free, m_free = W.spectrum("free")
    n_conf, m_conf = W.spectrum("confined")
    assert n_free[m_free == 0.0].tolist() == [16.0]          # photon 2 + graviton 2 + gluons 16 - nu1 4
    assert 0.0 not in m_conf.tolist()                          # photon + graviton - nu1 cancels exactly
    assert sum(n for _, n, _ in W.field_rows("free")) == -127
    assert sum(n for _, n, _ in W.field_rows("confined")) == -98


@pytest.mark.parametrize("shape", ["Q", "GAUSS", "HARD", "GAMMA1", "GAMMA2"])
def test_g_against_mpmath(shape):
    pts = {"k": (0.0, 9.99e-6, 2e-5, 0.37, 2.9, 3.1, 999.0, 1001.0, 1e30),
           "omega": (0.0, 9.99e-6, 2e-5, 0.4999, 0.5001, 0.97, 3.0, 9.99e3, 1.01e4, 1e10)}
    for arg in ("k", "omega"):
        for mu in pts[arg]:
            ref = W.g_reference_mpmath(shape, arg, mu)
            fast = float(W.lnG(shape, arg, np.array([mu]))[0])
            if not math.isfinite(float(ref)):
                assert fast == -math.inf
                continue
            assert abs(math.expm1(fast - float(ref))) <= 1e-10, (shape, arg, mu)


def test_kve_wrapper():
    mpmath.mp.dps = 40
    for nu in (1, 2, 3, 4):
        for z in (9.9e3, 1.01e4, 1e12):
            ref = float(mpmath.besselk(nu, z) * mpmath.exp(z))
            assert abs(float(W.kve(nu, np.array([z]))[0]) / ref - 1.0) <= 1e-14


def test_t1_kernel_and_g2_control():
    mpmath.mp.dps = 30

    def t1_mp(r):
        def g(u):
            s = mpmath.sqrt(u * u + 4)
            return 32 / (s * (u + s) ** 4) * (mpmath.exp(-u / r) - 1)
        pts = sorted({mpmath.mpf(0), mpmath.mpf(r) / 10, mpmath.mpf(r), 10 * mpmath.mpf(r), mpmath.mpf(1)})
        return W.ALPHA / math.pi * float(mpmath.quad(g, pts + [mpmath.inf]))

    for r in (1e-6, 0.7, 3e4):
        assert abs(W._t1_quad("GAMMA1", r) / t1_mp(r) - 1.0) <= 1e-12
    for r in (1e-6, 0.5, 3.0, 1e4):
        assert abs(W.delta_a_e("HARD", r * W.ME) / W._t1_quad("HARD", r, breakpoint=True) - 1.0) <= 1e-12
    r = 0.1
    direct = W.ALPHA / math.pi * float(mpmath.quad(lambda x: x * x * (1 - x) / (x * x + (1 - x) * r * r), [0, r, 1]))
    assert abs(W.g2_massive_photon_closed(r) / direct - 1.0) <= 1e-13
    assert W.g2_control()["rel_err"] <= 1e-8
    assert abs(W.delta_a_e("GAMMA1", 1e-20) + W.ALPHA / (2 * math.pi)) <= 1e-12 * W.ALPHA


def test_casimir_kernels():
    mpmath.mp.dps = 30
    wfun = {"Q": lambda x: x / mpmath.sinh(x) if x else mpmath.mpf(1), "GAUSS": lambda x: mpmath.exp(-x * x),
            "GAMMA1": lambda x: mpmath.exp(-x), "GAMMA2": lambda x: (1 + x) * mpmath.exp(-x)}
    for shape, w in wfun.items():
        for b in (9.0, 14.5, 45.0):
            ref = float(mpmath.quadosc(lambda x: x ** 3 * w(x) * mpmath.cos(b * x), [0, mpmath.inf], omega=b)) * b ** 4
            assert abs(float(W.casimir_J(shape, np.array([b]))[0]) / ref - 1.0) <= 1e-9, (shape, b)
    for shape in W.SHAPES:
        for u in (4.5, 7.0):
            p, d = W.casimir_poisson(shape, u), W.casimir_direct(shape, u)
            assert abs(p - d) <= 1e-9 * max(abs(d), 1e-12), (shape, u, p, d)
    ctl = W.casimir_control()
    assert ctl["rel_err"] <= 1e-6 and ctl["w1_exact_direct_rel_err"] <= 1e-14
    c = ctl["gamma1_eps2_coefficient"]
    assert abs(c[0] / c[1] - 1.0) <= 1e-5                       # the Abel residual scales as eps^2
    assert abs(W.casimir_ratio("GAMMA1", 1e-14)) <= 1e-12        # strongly regulated plates: ratio -> 0


def test_t3_and_t4():
    f = W.f_vp_values()
    assert 9e-6 < f["Ti48"] < 1.1e-5 and 1.5e-5 < f["Pt195"] < 1.8e-5 and abs(f["abs_diff"] - 6.824e-6) < 1e-8
    q = W.t4_continuation("Q")
    assert q["n_neg_weight_poles"] == 2 and len(q["poles"]) == 3
    for n, p in enumerate(q["poles"], start=1):
        assert abs(p["y"] - n * math.pi) <= 1e-12 and abs(p["Z_limit"] - 2.0 * (-1) ** n) <= 1e-8
        assert abs(p["Z_derivative"] - 2.0 * (-1) ** n) <= 1e-7
    g = W.t4_continuation("GAUSS")
    assert g["n_neg_weight_poles"] == 0 and abs(g["growth_excess"] - (100.0 - 4.0 * math.log(10.0))) <= 1e-9
    assert W.t4_continuation("GAMMA1")["min_cut_spectral_weight"] < -300.0
    assert W.t4_continuation("GAMMA2")["min_cut_spectral_weight"] < 0.0
    h = W.t4_continuation("HARD")
    assert h["continuable"] is False and h["min_cut_spectral_weight"] is None


def _synthetic_profile(cls, shape, arg, gam, dof):
    xs = V.kappa_log_grid(GATE["w2"])
    rows = [W._row(10 ** xs[i], False, W.kc_of(10 ** xs[i], gam), 1e-30, -1e-3, 0.5, 6.8e-6, None)
            for i in sorted(V.natural_indices(GATE["w2"]))]
    return {"class": cls, "shape": shape, "argument": arg, "gamma": gam, "dof": dof, "n_grid_matched": 0,
            "min_abs_log10_rho_ratio": 17.0, "rows": rows}


def test_real_profiles_pass_reducer_integrity():
    real = {}
    for shape, arg, gi, dof in (("Q", "omega", 0, "free"), ("GAMMA1", "omega", 0, "confined"), ("HARD", "k", 2, "free")):
        res = W.run_rho_profile(shape, arg, gi, dof, progress=lambda *a: None, do_t5=False)
        for prof in res["profiles"]:
            real[(prof["class"], shape, arg, gi, dof)] = prof
    g = GATE["w2"]
    profiles = []
    for cls in ("UNIV", "GRAV"):
        for s in g["shapes"]:
            for a in g["arguments"]:
                for gi, gam in enumerate(g["gamma_grid"]):
                    for d in g["dof_variants"]:
                        profiles.append(real.get((cls, s, a, gi, d)) or _synthetic_profile(cls, s, a, gam, d))
    profiles.append(_synthetic_profile("TRACE_NORM", "Q", "k", 0.25, "free"))
    conts = {s: {"continuable": s != "HARD", "n_neg_weight_poles": 0,
                 "min_cut_spectral_weight": None if s == "HARD" else 0.0,
                 "growth_excess": None if s == "HARD" else 0.0} for s in W.SHAPES}
    res = {"mechanism": "w2", "schema_version": 1, "inputs": {}, "t4": W.t4_records("ADMISSIBLE", conts),
           "profiles": profiles, "obstruction_bounds": {},
           "controls": {"g2_massive_photon_rel_err": 1e-15, "casimir_w1_rel_err": 1e-10, "chi2_cpl_ref": 1.0,
                        "chi2_lcdm": 2.0}}
    m = V.w2_metrics(res, GATE)
    roots = [r for r in m["rows"] if r["root"]]
    assert roots and all(abs(r["log10_rho_ratio"]) <= 1e-6 for r in roots)
    nat = [r for r in m["rows"] if r["natural"] and r["matched"] and r["class"] in ("UNIV", "GRAV")]
    assert nat, "the gamma = 0.25 omega free profile should have natural rho-matched rows"
    assert V.w2_label(m)["label"] in ("OBSTRUCTED", "PARTIAL", "BREAKTHROUGH")
