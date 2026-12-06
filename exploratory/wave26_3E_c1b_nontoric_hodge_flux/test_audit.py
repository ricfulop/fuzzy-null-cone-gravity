"""Comprehensive verification test suite for Wave 26 Track W26-3E."""
from __future__ import annotations

from fractions import Fraction as Fr
from pathlib import Path
import sys

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import audit_hodge_flux as aud
import hodge_cycle_engine as eng
import lean_verify as lv
import make_figures as mf
import reproduce as rep
from verdict import evaluate_results, strict_load_json_file


def test_task0_immutable_gate_custody() -> None:
    custody = rep.verify_task0_custody()
    assert set(custody.keys()) == {"design_gate.json", "verdict.py", "test_gate.py"}


def test_universal_tau41_localization_and_section_classes() -> None:
    assert eng.SECTION_CLASSES_KLS["c4"] == (2, -2, -2)
    assert eng.SECTION_CLASSES_KLS["c0"] == (2, 2, -3)
    assert eng.SECTION_CLASSES_KLS["b1"] == (1, 0, 0)
    univ = eng.compute_universal_tau41_polys()
    assert univ.y4_vs_x5_mismatches == 0
    assert univ.held_out_checks_passed == 19824


def test_c1b_baseline_replay_and_enriched_lattice_all_bases() -> None:
    gate = strict_load_json_file(LANE_DIR / "design_gate.json")
    pinned = gate["pinned_target_bases"]
    univ = eng.compute_universal_tau41_polys()
    for base in eng.build_target_bases_B0_B5_B6_B7():
        tgt = pinned[base.base_id]
        a = aud.BaseLatticeAudit(base, univ)
        assert a.ctx.chi_Y4 == Fr(tgt["chi_Y4"])
        assert a.ctx.c2_sq_hrr == Fr(tgt["c2_sq_hrr"])
        assert a.ctx.c2_sq_vert_proj == a.ctx.c2_sq_hrr
        assert a.r == tgt["h22_vert_rank"]
        assert a.G4_alg_sq == Fr(tgt["G4_alg_squared"])
        assert a.n_D3_without_hyp == Fr(tgt["n_D3_without_hypercharge"])
        assert a.ext_index == 3
        assert a.c2_half_in_ext is False
        assert a.theta_c2 == -36
        assert a.wv_dot_SHC1 == 1


def test_modp_irreducibility_catches_reducible_divisors() -> None:
    rep_modp = aud.verify_divisors_modp_on_bl_p3()
    divs = rep_modp["divisors"]
    # Reducible divisors with P fixed component MUST be caught
    assert divs["2H-2S-G1 (REDUCIBLE_REJECTED)"]["P_is_fixed_component"] is True
    assert divs["L_B7 = 2H-S-G1 (REDUCIBLE_REJECTED)"]["P_is_fixed_component"] is True
    # Irreducible cubic divisors MUST have P_fixed == False and h0 >= 6
    assert divs["3H-2S-G1 (IRREDUCIBLE_CUBIC)"]["P_is_fixed_component"] is False
    assert divs["3H-2S-G1 (IRREDUCIBLE_CUBIC)"]["h0"] == 10
    assert divs["3H-2S-G1-G2-G3 = K-H (IRREDUCIBLE_CUBIC)"]["P_is_fixed_component"] is False
    assert divs["3H-2S-G1-G2-G3 = K-H (IRREDUCIBLE_CUBIC)"]["h0"] == 6


def test_saved_results_rfc8259_and_immutable_gate_verdict() -> None:
    res_path = LANE_DIR / "results.json"
    assert res_path.exists()
    doc = strict_load_json_file(res_path)
    gate = strict_load_json_file(LANE_DIR / "design_gate.json")
    ev = evaluate_results(doc, gate)
    assert ev["gate_ok"] is True
    assert ev["overall_verdict"] == "SCOPED_OBSTRUCTION"
    assert len(ev["obstructed_bases"]) == 4
    assert len(ev["realized_bases"]) == 0
    assert doc["link4_status"] == "OPEN"
    assert doc["compute_budget"]["remote_spend_usd"] == 0
    assert doc["compute_budget"]["tracked_runs_count"] == 0
    assert doc["non_overclaiming_flags"]["dim5_proton_decay_protected_by_z2"] is False


def test_b7_k0_unbroken_su5_realization_and_k5_bhv_obstruction() -> None:
    doc = strict_load_json_file(LANE_DIR / "results.json")
    b7 = next(b for b in doc["bases"] if b["short_id"] == "B7")
    fac1 = b7["configurations_audited"][1]
    assert fac1["config_id"] == "B7_Fac1_H1_plus_IrreducibleH2_d1"
    assert fac1["hodge_riemann_positive_definite"] is True

    k0 = fac1["regimes"]["SU5_avg"]["k=0"]
    assert k0["solutions_within_tadpole"] == 7
    assert k0["min_G4_sq_within_tadpole"] == "148"
    assert k0["max_N_D3"] == "17"
    wit = k0["verified_k0_witness"]
    assert wit["G4_squared"] == "148"
    assert wit["N_D3"] == "17"
    assert wit["hypercharge_k"] == 0

    for k in (1, 2, 3, 4):
        assert fac1["regimes"]["SU5_avg"][f"k={k}"]["solvable_in_Z"] is False
    k5 = fac1["regimes"]["SU5_avg"]["k=5"]
    assert k5["solutions_within_tadpole"] == 0
    assert k5["exact_min_G4_sq_above_cap"] == "208"
    assert k5["exact_N_D3_at_min"] == "-13"

    bhv1 = fac1["regimes"]["BHV_DT"]["k=1"]
    assert bhv1["solvable_in_Z"] is True
    assert bhv1["cvp_exhausted"] is True
    assert bhv1["solutions_within_tadpole"] == 0


def test_lean_436_pure_init_and_12_live_mutations() -> None:
    res = lv.verify_lean_certificate()
    assert res["lean_version"] == "4.36.0"
    assert res["zero_imports"] is True
    assert res["zero_sorry_and_forbidden_tokens"] is True
    assert res["zero_custom_axioms"] is True
    assert res["theorem_count"] == 20
    assert res["live_mutations_killed"] == 12
    assert set(res["axioms_used"]).issubset({"propext", "Quot.sound"})


def test_figure_arial_only_pdffonts_and_300dpi_png() -> None:
    gate = strict_load_json_file(LANE_DIR / "design_gate.json")
    pdf_path = LANE_DIR / "figures" / "w26_3E_hodge_flux_summary.pdf"
    png_path = LANE_DIR / "figures" / "w26_3E_hodge_flux_summary.png"
    assert pdf_path.exists() and png_path.exists()
    fver = mf.verify_pdffonts_arial_only(pdf_path, gate)
    assert fver["arial_only_pdffonts_verified"] is True
    assert fver["forbidden_fonts_found"] == []
    dpi_x, dpi_y = rep.read_png_dpi(png_path)
    assert dpi_x == 300 and dpi_y == 300


def test_no_host_paths_leaked() -> None:
    rep.check_no_host_paths()
