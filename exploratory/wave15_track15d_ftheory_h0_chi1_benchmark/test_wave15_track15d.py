"""Wave 15 Track 15D tests: run with  python3 -m pytest -p no:cacheprovider -W error  (0 skips expected)."""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

import base_geometry as bg  # noqa: E402
import fourfold_invariants as ffi  # noqa: E402
import gravity_cone as gc  # noqa: E402
import kmw_reference as kmw  # noqa: E402
import moduli_lvs as lvs  # noqa: E402
import pheno  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02")
PDFFONTS = Path("/opt/homebrew/bin/pdffonts")


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for p in HERE.rglob("*.pyc"):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


def load(name):
    def bad(x):
        raise ValueError(x)
    return json.loads((HERE / name).read_text(), parse_constant=bad)


def test_fourfold_symbolic_invariants():
    out, _ = ffi.compute()
    assert out["euler_chi_Y4"] == {"S^3": "-30", "L*c2": "12", "L*S^2": "162", "L^2*S": "-264", "L^3": "144"}
    assert out["pushforward_c2"] == {"L": "12"}
    assert out["height_pairing_b_XX"] == {"S": "-30", "L": "50"}
    assert out["pi_star_wX_s"] == {"S": "6", "L": "-10"}
    assert out["todd_3c2sq_minus_chi"] == {"L*c2": "60"}           # = 1440 for L.c2 = 24
    assert out["c1_Y_vanishes"]
    assert all(v == {} for v in out["w_X_orthogonality"].values())


def test_six_dimensional_anomaly_cancellation():
    chi = ffi.validate_6d()                  # chi(Y3) = -36 L^2 + 46 L S - 18 S^2
    assert chi == {"S^2": "-18", "L*S": "46", "L^2": "-36"}
    # P^2 base, S = H: L^2 = 9, L.S = 3, S^2 = 1
    chi3 = -36 * 9 + 46 * 3 - 18
    h11 = 1 + 1 + 1 + 4
    h21 = h11 - chi3 // 2
    charged = 10 * 3 + 5 * (9 - 2) + 5 * (15 - 3) + (3 * 4 * 9 - 9 * 3 - 8 * 3 + 6)
    vectors = 24 + 1
    assert (h21 + 1 + charged) - vectors == 273


def test_kmw_reproduction_and_hypercharge_root():
    rep, n = kmw.kmw_reproduction()
    for key in ("chi_over_24", "tadpole", "chi_10", "chi_5bar", "chi_5H", "singlets"):
        assert rep[key] == rep["published"][key]
    assert rep["todd_identity_3c2sq_minus_chi"] == 1440
    lat = kmw.restriction_lattice()
    assert lat["rank"] == 4 and lat["det"] == -2
    vals = {k: Fr(v) for k, v in rep["dterm_on_generators"].items()}
    assert [2 * vals[k] for k in ("v1", "v2", "v4", "v5")] == [100, 190, 75, -90] and vals["v3"] == 0


def test_hypercharge_quantization_obstruction_on_kmw():
    for m, expect in ((0, 1), (1, 0), (2, 0), (5, 0)):
        stats, sols = kmw.flux_search(m, R=400)
        assert stats["after_ND3_Gamma_sq_selfdual"] == expect
        if m in (1, 2):
            c = stats["individually_passing_among_dterm_points"]
            assert c["ND3_integral"] == 0 and c["Gamma_sq_integral"] == 0
    stats, sols = kmw.flux_search(0, R=400)
    assert sols[0]["F"] == ["-1/2", "-1/2", "-5", "4"] and sols[0]["N_D3"] == 15


def test_scan_summary_and_one_recomputed_geometry():
    d = load("candidate_scan.json")
    s = d["summary"]
    assert s["n_geometries_generic_tate"] == 127 and s["n_with_three_generation_flux"] == 33
    assert s["n_passing_tadpole_without_hypercharge"] == 0 and s["n_passing_tadpole_with_hypercharge_m5"] == 0
    assert Fr(s["best_N_D3_without_hypercharge"]) == -86
    X = bg.Surface("F0")
    B = bg.Base(X, [Fr(1), Fr(0)])
    S = B.lin(((Fr(1), [Fr(1), Fr(0)]), 1), ((Fr(0), [Fr(0), Fr(2)]), 1))
    rec = bg.evaluate_geometry(B, S, "graph", 40)
    assert Fr(rec["chi_over_24"]) == 79 and Fr(rec["min_selfdual_dterm_tadpole"]) == 165
    assert Fr(rec["N_D3_no_hypercharge"]) == -86


def test_unification_and_proton():
    out = pheno.analysis()
    tl = out["two_loop_MSSM"]
    assert 16.0 < tl["log10_MGUT_alpha1_eq_alpha2"] < 16.4
    assert 0.119 < tl["alpha_s_MZ_required_for_exact_unification"] < 0.123
    th = out["hypercharge_flux_threshold"]
    assert th["Delta_low_energy_alpha2inv_minus_alpha3inv"] < 0 and th["sign_compatible"] is False
    pd = out["proton_decay"]
    assert pd["passes_dim6"] and pd["dim6_tau_p_to_epi0_years_at_MGUT"] > 2.4e34


def test_lvs_handoff():
    d = load("stabilized_moduli_handoff.json")
    rep = d["representative_point"]
    assert rep["AdS"] and rep["hessian_positive"] and rep["V_min_MP4"] < 0
    v, vol, _ = lvs.potential(rep["tau_b"], rep["tau_s"], rep["g_s"], rep["W0"])
    assert abs(v - rep["V_min_MP4"]) <= 1e-9 * abs(rep["V_min_MP4"])
    gut = d["gut_on_big_cycle_g_s_0p2"]["solution"]
    assert gut["controlled_tau_s_gt_1_and_xi_over_V_lt_0p1"] is False and gut["xi_hat_over_volume"] > 0.1
    assert "AdS" in d["AdS_or_dS"] and "no uplift" in d["AdS_or_dS"]


def test_wilson_coefficients_and_cone():
    w = gc.wilson_coefficients()
    assert w["a3"] == 0.0 and w["f0"] == 0.0
    assert set(w["one_loop_supertrace_per_multiplet_a3_over_G"].values()) == {"0"}
    assert "photon" not in w["a3_justification"].replace("NOT photon", "")
    c = load("cone_membership.json")
    for r in c["results"]:
        assert r["ftheory_tree_point"]["gate0_dual"]["t_margin"] < 0          # no exclusion certificate
        assert 30 < r["g0_dual_threshold"] < 40
        win = r["a3_window_at_g0_2zeta3"]
        assert 1.0 < win["upper"] < 1.5 and -1.5 < win["lower"] < -1.0
        for far in ("3.0", "-3.0"):
            chk = win[f"exact_raw_fraction_check_at_{far}"]
            assert chk["raw_exact_b_dot_y"] < 0 and chk["raw_exact_min_nn"] > 0 and chk["raw_exact_min_psd_u"] > 0


def test_lean_certificate_and_mutations():
    import lean_mutations
    lean_mutations.main()
    st = load("lean_status.json")
    assert st["returncode"] == 0 and st["warnings"] == 0 and st["errors"] == 0
    assert st["sorry"] == 0 and st["native_decide"] == 0 and st["axioms_allowed"]
    assert st["theorems"] >= 18 and st["all_mutations_rejected"]
    assert set(st["mutations"]) >= {"tadpole_hypercharge", "quantization_parity", "anomaly_coefficient", "yukawa_rank"}


def test_figures_are_arial_only():
    pdfs = sorted((HERE / "figures").glob("*.pdf"))
    assert len(pdfs) == 3
    for pdf in pdfs:
        out = subprocess.run([str(PDFFONTS), str(pdf)], capture_output=True, text=True, check=True).stdout
        fonts = [line.split()[0] for line in out.splitlines()[2:] if line.strip()]
        assert fonts and all("Arial" in f for f in fonts), (pdf.name, fonts)
    assert "$" not in (HERE / "make_figures.py").read_text()


def test_json_strict_and_hygiene():
    for p in HERE.glob("*.json"):
        load(p.name)
    allowed = {".py", ".json", ".md", ".tsv", ".lean", ".pdf", ".svg"}
    roots = [HERE] + ([MIRROR] if MIRROR.exists() else [])
    for root in roots:
        for p in root.rglob("*"):
            if p.is_dir() or "__pycache__" in p.parts or p.suffix == ".pyc":
                continue
            assert p.suffix in allowed, p
            assert BANNED not in p.name.lower()
            assert BANNED not in p.read_bytes().decode("utf-8", errors="ignore").lower(), p
