"""A1b-4: action beta W F F -> HMRV (2.12) amplitudes; Weyl vs Riemann mutation; tamper."""
import copy
import json
import os

import beta_amplitude_map as B
import reproduce
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a1_treekit_checks.json")


def test_all_four_hmrv_terms_reproduced():
    d = B.build()
    assert set(d["checks"]) == set(B.CHECKS)
    assert all(r["n_points"] == 16 for r in d["checks"].values())
    assert d["max_abs_ratio_minus_1"] < 1e-12
    assert d["vertex_conservation_residual"] < 1e-12
    assert d["weyl_trace_residual"] < 1e-12


def test_mutation_riemann_instead_of_weyl(monkeypatch):
    monkeypatch.setattr(B, "WEYL", False)
    rows = B.sweep()
    # order-beta h is blind to Ricci terms; the beta^2 terms are not
    assert abs(rows["h(s,t,u) M^{+++-} order beta"]["ratio_max"] - 1) < 1e-12
    assert abs(rows["f(s,t,u) M^{++++} order beta^2"]["ratio_max"] - 1.2) < 1e-12
    assert rows["g(u|s,t) M^{+-+-} order beta^2"]["ratio_max"] > 2


def test_mutation_factor_two_in_beta_vertex_detected(monkeypatch):
    orig = B.v_beta
    monkeypatch.setattr(B, "v_beta", lambda *a: 2 * orig(*a))
    rows = B.sweep(Es=(1.0,), thetas=(1.1,), phis=(0.3,))
    assert abs(rows["h(s,t,u) M^{+++-} order beta"]["ratio_max"] - 2) < 1e-12


def test_serialized_and_tamper():
    with open(RESULT) as f:
        data = strict_json.load(f)
    fresh = strict_json.loads(json.dumps(reproduce.build()["a1b4_beta_amplitude_map"], sort_keys=True))
    assert data["a1b4_beta_amplitude_map"] == fresh
    bad = copy.deepcopy(data)
    bad["a1b4_beta_amplitude_map"]["checks"]["h(s,t,u) M^{+++-} order beta"]["ratio_max"] = 2.0
    assert bad["a1b4_beta_amplitude_map"] != fresh
