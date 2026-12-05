"""Gate-owner handoff: values derived from the kit, tamper and mutation detection."""
import copy
import os
from fractions import Fraction as Fr

import dh_crosscheck
import handoff
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(HERE, "results")


def _load(name):
    with open(os.path.join(RES, name)) as f:
        return strict_json.load(f)


def _fresh():
    d = _load("a1_treekit_checks.json")
    return strict_json.loads(strict_json.dumps(handoff.build(d["a1b_eh_control"], d["a1b3_heat_kernel_dh"]), sort_keys=True))


def test_handoff_values():
    h = _load("beta_g2_handoff.json")
    d, s = h["species"]["dirac"], h["species"]["complex_scalar"]
    assert (d["g2_alpha2_over_m4"], d["f2_alpha2_over_m4"], d["beta_alpha_over_pi_m2"]) == ("11/45", "-1/15", "-1/360")
    assert (s["g2_alpha2_over_m4"], s["f2_alpha2_over_m4"], s["beta_alpha_over_pi_m2"]) == ("2/45", "1/30", "1/720")
    assert d["hmrv_over_derived"] == s["hmrv_over_derived"] == "1/2"
    assert d["betahat_times_pi_at_M_eq_2m"] == "-1/90"


def test_serialized_matches_and_tamper_caught():
    fresh = _fresh()
    assert _load("beta_g2_handoff.json") == fresh
    for path in (("species", "dirac", "beta_alpha_over_pi_m2"), ("species", "complex_scalar", "g2_alpha2_over_m4")):
        bad = copy.deepcopy(fresh)
        bad[path[0]][path[1]][path[2]] = "0"
        assert bad != fresh


def test_mutation_sign_map_requires_matching_ratio(monkeypatch):
    d = _load("a1_treekit_checks.json")
    monkeypatch.setattr(dh_crosscheck, "hmrv", lambda M=2: {"fermion": Fr(-1, 720), "scalar": Fr(-1, 1440)})
    try:
        handoff.build(d["a1b_eh_control"], d["a1b3_heat_kernel_dh"])
        raised = False
    except AssertionError:
        raised = True
    assert raised


def _fresh_v2():
    d = _load("a1_treekit_checks.json")
    return strict_json.loads(strict_json.dumps(handoff.build_v2(d["a1b_eh_control"], d["a1b3_heat_kernel_dh"]), sort_keys=True))


def test_v2_sign_values_and_v1_pin():
    import hashlib
    v2, v1 = _load("beta_g2_handoff_v2.json"), _load("beta_g2_handoff.json")
    assert v2 == _fresh_v2()
    with open(os.path.join(RES, "beta_g2_handoff.json"), "rb") as f:
        assert hashlib.sha256(f.read()).hexdigest() == v2["supersedes"]["sha256"]
    d, s = v2["species"]["dirac"], v2["species"]["complex_scalar"]
    assert (d["beta_alpha_over_pi_m2"], s["beta_alpha_over_pi_m2"]) == ("1/360", "-1/720")
    assert (d["betahat_times_pi_at_M_eq_2m"], s["betahat_times_pi_at_M_eq_2m"]) == ("1/90", "-1/180")
    for sp in ("dirac", "complex_scalar"):
        a, b = v2["species"][sp], v1["species"][sp]
        assert Fr(a["beta_alpha_over_pi_m2"]) == -Fr(b["beta_alpha_over_pi_m2"])
        assert (a["g2_alpha2_over_m4"], a["f2_alpha2_over_m4"]) == (b["g2_alpha2_over_m4"], b["f2_alpha2_over_m4"])
        assert Fr(a["beta_alpha_over_pi_m2"]) == -Fr(a["euclidean_Q_coefficient"])
    assert Fr(d["beta_alpha_over_pi_m2"]) / Fr(s["beta_alpha_over_pi_m2"]) == -2


def test_v2_mutation_dropping_wick_sign_detected(monkeypatch):
    d = _load("a1_treekit_checks.json")
    hk = copy.deepcopy(d["a1b3_heat_kernel_dh"])
    for k in ("dirac", "scalar_minimal"):
        hk[k]["Q"] = str(-Fr(hk[k]["Q"]))  # equivalent to omitting L = -L_E
    bad = strict_json.loads(strict_json.dumps(handoff.build_v2(d["a1b_eh_control"], hk), sort_keys=True))
    assert bad["species"]["dirac"]["beta_alpha_over_pi_m2"] != _load("beta_g2_handoff_v2.json")["species"]["dirac"]["beta_alpha_over_pi_m2"]
