"""Pytest checks of the key outcomes of the Wave 13 Pillar 2 analytic audit (target < 90 s).

Run from anywhere:
    python3 -m pytest -p no:cacheprovider -q exploratory/wave13_cross_family_audit/pillar2_analytic/test_pillar2_analytic_probes.py

Cheap quantities are recomputed live from the probe module (which imports the Wave 12 modules as
read-only libraries); the expensive ones (SDP solves, L/order scans, live run of the original suite)
are read from probe_results_pillar2_analytic.json, which ``probes_pillar2_analytic.py`` writes.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import probes_pillar2_analytic as P  # noqa: E402

RESULTS = HERE / "probe_results_pillar2_analytic.json"


def _reject_constant(name: str) -> None:
    raise ValueError(f"non-finite JSON constant {name}")


@pytest.fixture(scope="module")
def res() -> dict:
    if not RESULTS.exists():
        pytest.skip("run probes_pillar2_analytic.py first")
    return json.loads(RESULTS.read_text(encoding="utf-8"), parse_constant=_reject_constant)


# ---------------------------------------------------------------- results file hygiene
def test_results_json_strict_complete_and_clean(res: dict) -> None:
    names = {n for n, _ in P.PROBES}
    assert names <= set(res["probes"]), "every probe must have a recorded result"
    assert all(v["status"] == "ok" for v in res["probes"].values())
    assert res["changes_outside_audit_dir"] == []
    json.dumps(res, allow_nan=False)


def test_no_banned_token_or_local_links_in_my_files() -> None:
    banned = chr(111) + chr(114) + chr(120)
    for p in HERE.iterdir():
        if p.is_file() and p.suffix in {".py", ".md", ".tsv", ".json"}:
            text = p.read_text(encoding="utf-8")
            assert banned not in text.lower(), p.name
            if p.suffix == ".md":
                assert "file://" not in text and "worktrees/" not in text, p.name


# ---------------------------------------------------------------- module 2a
def test_floor_quarter_is_max_floor_and_11_36_is_quarter_plus_eighteenth() -> None:
    lv = P.exact_vs_partial_waves(4)
    n1 = lv[0]
    assert Fraction(str(n1["d4s"][0]["floor"])) == Fraction(1, 4)
    assert Fraction(str(n1["opt_hh_sum"])) == Fraction(11, 36) == Fraction(1, 4) + Fraction(1, 18)
    floors = [Fraction(str(r["floor"])) for lvl in lv for ch in ("d4s", "d4d44") for r in lvl[ch]]
    assert max(floors) == Fraction(1, 4)


def test_full_run_max_floor_is_moonshot2_quarter(res: dict) -> None:
    pw = res["probes"]["vs_partial_waves_exact"]
    assert pw["max_floor_over_all_n_J_channels"]["value"] == 0.25
    assert pw["max_floor_equals_moonshot2_bound_0p25"] is True
    assert pw["moonshot2_bound_source_lines"], "the Moonshot 2 bound formula should be located"


def test_inclusive_rates_are_prefactor_ratios_independent_of_amplitude() -> None:
    out = P.probe_inclusive_rates_by_construction()
    assert out["max_abs_dev_c4d_from_2pi_over_n"] < 1e-12
    assert out["max_abs_dev_c10d_from_2pi_v6_over_n"] < 1e-12
    fw = out["fw_b_shift_vs_width_choice_at_benchmark"]
    # the 2.93% FW-B shift is reproduced, and depends on the 1/4-vs-11/36 width choice at the 10% level
    assert abs(fw["11/36"]["delta_g0_pct"] + 2.932) < 5e-3
    assert fw["1/4"]["delta_g0_pct"] > fw["11/36"]["delta_g0_pct"]


def test_winding_control_works_only_at_tuned_gamma() -> None:
    g_phys = (11.0 / 36.0) * P.pc.gn_mgap2_4d(P.pc.G_S_BENCHMARK, P.pc.V6_BENCHMARK)
    w_tuned = P.m2a._herglotz_pi_and_winding_test(0.10, wrong_sign=True)["uhp_winding_real"]
    w_phys = P.m2a._herglotz_pi_and_winding_test(g_phys, wrong_sign=True)["uhp_winding_real"]
    assert abs(w_tuned - 1.0) < 1e-6
    assert abs(w_phys) < 0.1, "at the physical width the wrong-sign ghost is below the contour and is missed"


# ---------------------------------------------------------------- module 2b
def test_genus1_independent_reproduction_and_anisotropy_ratio() -> None:
    aniso = P.rn_integrals_T6((0.75, 2.0, 2.0), 36.0)
    a3 = 3.0 ** (1.0 / 3.0)
    iso = P.rn_integrals_T6((a3, a3, a3), 36.0)
    assert abs(aniso["I_0"] - 0.88930) < 1e-5
    assert abs(aniso["I_E2"] - 0.86190) < 1e-5
    assert abs(aniso["I_E3"] - 0.55880) < 1e-5
    assert abs(iso["I_E2"] - 0.2358) < 1e-4
    assert abs(aniso["I_E2"] / iso["I_E2"] - 3.655) < 2e-3


def test_d8_closed_form_reproduced(res: dict) -> None:
    g1 = res["probes"]["genus1_independent"]
    assert g1["D8_T2_closed_form_max_rel_diff"] < 1e-8
    assert all(r["Gamma_s_Es_iA_Es_i"] > 0 for r in g1["D8_T2_closed_form_check"])


def test_I_E2_grows_with_isotropic_volume_contrary_to_decompactification_claim(res: dict) -> None:
    g1 = res["probes"]["genus1_independent"]
    assert g1["I_E2_increases_with_volume"] is True
    scan = g1["isotropic_volume_scan_4D_RN"]
    assert scan[-1]["I_E2"] > 10 * scan[0]["I_E2"]
    # at fixed shape (isotropic) doubling v6 increases I_E2; the reported halving is a shape change
    iso3, iso6 = g1["T6_geometries"]["Isotropic_v6_3"], g1["T6_geometries"]["Isotropic_v6_6"]
    assert iso6["reference_L36"]["I_E2"] > iso3["reference_L36"]["I_E2"]


def test_genus1_exit_points_reproduced(res: dict) -> None:
    ex = res["probes"]["genus1_exit_points"]
    assert abs(ex["exits"]["g2_exit_R10_no_j0_module2d_solver_v6_3"] - 0.7162) < 2e-3
    assert abs(ex["exits"]["g0_exit_Attack1_no_j0_hardcoded_v6_3"] - 0.7859) < 2e-3
    assert ex["benchmark_inside_every_ceiling"] is True


# ---------------------------------------------------------------- module 2c / 2d
def test_two_loop_rg_ratio_is_log_ratio_and_209_unused(res: dict) -> None:
    rg = res["probes"]["two_loop_rg"]
    assert rg["SM_states_Nb_Nf_Neff"][2] == -60
    assert rg["MSSM_states_Nb_Nf_Neff"][2] == 0
    assert abs(rg["SM_over_MSSM_json"] / rg["log_ratio_ln(Mnew/MZ)/ln(MSUSY/MZ)"] - 1.0) < 1e-6
    assert rg["delta_a3_function_uses_209"] is False
    assert rg["sdp_builders_reference_delta_a3"] is False
    assert rg["divergence_equals_ln_mu_coefficient"] is False


def test_g0_min_equals_hand_input_floor(res: dict) -> None:
    fl = res["probes"]["floor_circularity_and_c_gr_lowj"]
    assert fl["n_rows"] >= 30
    assert 0.0 <= fl["g0_min_minus_input_floor_min"]
    assert fl["g0_min_minus_input_floor_max"] < 2e-4
    assert fl["closed_form_dg0_vs_json_max_rel"] < 1e-9
    assert fl["b_raw_max_abs_diff_across_theories_R10_MZ"] < 1e-10 * max(1.0, fl["b_raw_norm"])


def test_c_gr_lowj_only_translates_window(res: dict) -> None:
    runs = res["probes"]["floor_circularity_and_c_gr_lowj"]["c_gr_lowj_sdp_runs_R10"]
    assert len(runs) == 3
    widths = [r["g0_max_minus_floor"] for r in runs]
    assert max(widths) - min(widths) < 1e-3
    assert all(abs(r["g0_min_minus_floor"]) < 2e-4 for r in runs)


def test_dg0_closed_form_matches_module_constants() -> None:
    assert abs(P.m2d.C_GR_LOWJ - (261.0 / 30.0) / 120.0) < 1e-15
    assert abs(P.m2d.C_SM_G0 - 5458.0 / 1575.0) < 1e-12
    assert abs(P.m2d.C_MSSM_G0 - 7890.0 / 1575.0) < 1e-12


# ---------------------------------------------------------------- Lean
def test_lean_compiles_with_standard_axioms_only(res: dict) -> None:
    ln = res["probes"]["lean"]
    if not ln.get("original_compile_rc", None) == 0 and not P.LEAN_BIN.exists():
        pytest.skip("Lean toolchain not available")
    assert ln["original_compile_rc"] == 0
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name, axs in ln["axioms_by_theorem"].items():
        if axs != "none":
            assert {a.strip() for a in axs.split(",")} <= allowed, name
    assert ln["vacuity_copy_compile_rc"] == 0
    assert ln["types_used"]["mentions_Real"] is False and ln["types_used"]["mentions_Complex"] is False


def test_git_status_has_no_changes_outside_audit_area() -> None:
    out = subprocess.run(
        ["git", "-C", str(P.REPO), "status", "--porcelain", "--untracked-files=all"], capture_output=True, text=True, check=False
    ).stdout
    assert P._outside_my_dir([ln for ln in out.splitlines() if ln.strip()]) == []
