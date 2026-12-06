"""Exact topology, tadpoles, slopes, spectra and headline numbers (no external data needed)."""
import json
from fractions import Fraction

import heterotic_potential as hp
import iia_ng
import kklt_k1
from conftest import FOLDER

RES = FOLDER / "results"


def _j(name):
    return json.loads((RES / name).read_text())


def test_tadpole_formula_exact():
    assert kklt_k1.q_d3_tadpole(51, 7) == Fraction(30) and kklt_k1.q_d3_tadpole(113, 5) == Fraction(60)


def test_k1_k1x_tadpoles_from_results():
    a, b = _j("k1_7-51-13590.json"), _j("k1_5-113-4627-main.json")
    assert (a["Q_D3_formula"], a["N_flux"], a["N_D3_mobile"]) == (30.0, 25.0, 5.0)
    assert (b["Q_D3_formula"], b["N_flux"], b["N_D3_mobile"]) == (60.0, 56.0, 4.0)
    assert a["favorable"] is False and b["favorable"] is True


def test_k2_aule_tadpole():
    k2 = _j("k2_aule.json")
    M, K = k2["M"], k2["K"]
    assert M == [20, 4, 8, -18, -20] and K == [-5, -1, 0, 1, -1]
    assert -sum(m * k for m, k in zip(M, K)) == k2["Q_flux"] == 102
    assert k2["Q_O_stated"] == 2 + k2["h11"] + k2["h21"] == 100 and k2["N_D3_mobile"] == -1.0


def test_k1_nonfavorable_sector():
    nf = _j("k1_7-51-13590.json")["nonfavorable"]
    assert nf["n_nontoric_classes"] == 3 == nf["h11_minus_toric_classes"]
    assert nf["published_kahler_vector_length"] == 48
    assert nf["unlifted_relative_moduli"] == [51]
    d51 = [r for r in nf["split_divisors"] if r["ray"] == 51][0]
    assert not d51["in_kklt_basis"] and d51["component_action_c6_over_log_invW0"] > 6


def test_k1_volume_check():
    v = _j("k1_volume_check.json")
    assert abs(v["7-51-13590"]["printed_over_definition"] - 13.75) < 0.01
    assert abs(v["5-81-3213"]["printed_over_definition"] - 9.71) < 0.01
    assert abs(v["5-113-4627-main"]["printed_over_definition"] - 1.0) < 0.01


def test_chirality_tension():
    c = _j("k1_chirality_tension.json")
    assert c["7-51-13590"]["min_basis_divisors_met"] == 3 and c["5-113-4627-main"]["min_basis_divisors_met"] == 2
    assert c["7-51-13590"]["n_divisors_meeting_no_basis_divisor"] == 0
    assert c["5-113-4627-main"]["n_divisors_meeting_no_basis_divisor"] == 0


def test_k2_window():
    k2 = _j("k2_aule.json")
    lo, hi = 1e10 / 2.435e18, 1e12 / 2.435e18
    assert lo < k2["m32_over_MP"] < hi
    w = k2["W0_window_at_this_geometry"]
    assert w[0] < k2["W0"] < w[1]


def test_tetraquadric_topology_exact():
    t = hp.tetraquadric_topology()
    assert t["chi_cover"] == -128 and t["c2_dot_J_cover"] == [24, 24, 24, 24]
    assert (t["h11_quotient"], t["h21_quotient"], t["chi_quotient"]) == (4, 20, -32)


def test_22b_bianchi_margins():
    m = {k: v["margin"] for k, v in hp.bianchi_22b().items()}
    assert m == {"bcl_v0": 0, "m1": 4, "m2": 0, "m4": 10, "m5": 8, "m7": 10, "m8": 6}


def test_22b_slopes():
    s = hp.slopes_symmetric_ray_22b()
    assert all(v["c1_zero"] for v in s.values())
    assert [k for k, v in s.items() if v["symmetric_ray_polystable_tree"]] == ["bcl_v0", "m1", "m2", "m7", "m8"]
    assert s["m4"]["mu_over_t2"] == [-24, 24, 0, 0, 0] == s["m5"]["mu_over_t2"]


def test_bhop_topology():
    b = hp.bhop_topology()
    assert b["fivebrane_cover"] == [144, 90, 0] and b["fivebrane_quotient"] == ["16", "10", "0"]
    assert b["fivebrane_integral"] and b["margin"] == 0.0


def test_heterotic_results():
    h = _j("heterotic.json")
    t = h["thresholds_only_22B"]
    assert abs(t["Re_f_vis"] + 2 * t["s"]) < 1e-9 and abs(t["loop_ratio_threshold"] - 3) < 1e-9
    assert t["hess_min_over_absV0"] < 0 and h["thresholds_only_BHOP"]["hess_min_over_absV0"] < 0
    assert h["nonsusy_search_22B"]["minima"] == []
    for key in ("wsi_grid_22B", "wsi_grid_BHOP"):
        found = [r for r in h[key] if r["found"]]
        assert found and all(r["hess_min_over_absV0"] > 0 for r in found)
        inctrl = [r for r in found if r["t_min"] >= 1 and r["g_s"] < 1]
        assert min(r["m32_GeV"] for r in inctrl) > 1e15  # MJ4: three decades above the window
        assert len([r for r in found if r["g_s"] <= 0.3 and r["t_min"] >= 1]) == 1  # mn2


def test_dgkt_spectrum_and_bf():
    z = iia_ng.dgkt_g4_inputs(12, 0)
    assert z["min_m2L2"] == 10 and z["bf_ok"] and z["n_massless"] == 0 and z["n_negative"] == 0
    c = iia_ng.dgkt_g4_inputs(3, 3)
    assert c["min_m2L2"] == -2 and c["bf_ok"] and c["n_massless"] == 3 and c["n_negative"] == 3


def test_rigid_chiral_index_vanishes():
    assert all(iia_ng.chiral_index_rigid(a, b) == 0 for a in range(-3, 4) for b in range(-3, 4))


def test_lg_bounds():
    assert iia_ng.lg_norm_min("i") == 1 and iia_ng.lg_norm_min("w") == 1


def test_results_on_disk_match_iia_run():
    assert _j("iia_ng.json") == json.loads(json.dumps(iia_ng.run()))
