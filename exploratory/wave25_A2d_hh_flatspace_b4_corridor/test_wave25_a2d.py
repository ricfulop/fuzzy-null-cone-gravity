"""Comprehensive verification & live tamper-resistance test suite for Wave 25 Lane A2d."""
from __future__ import annotations

import copy
from decimal import Decimal
from fractions import Fraction as Q
import math
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import reproduce
import s2_erratum_and_matter
from strict_json import (
    dumps_canonical,
    load_json_strict,
    verify_outward_dyadic_export,
    write_json_strict,
)
from verdict import compute_verdict
from verdict_guarded import compute_verdict_guarded


def _load_full_payload() -> tuple[dict, dict, dict, dict]:
    gate = load_json_strict(HERE / "design_gate.json")
    amend01 = load_json_strict(HERE / "design_gate_amendment_01.json")
    s1 = load_json_strict(HERE / "results" / "stage_S1_lean.json")
    s2 = load_json_strict(HERE / "results" / "stage_S2_erratum_matter.json")
    s3 = load_json_strict(HERE / "results" / "stage_S3_continuum_arb.json")
    s4 = load_json_strict(HERE / "results" / "stage_S4_ir_corridor.json")
    handoff = load_json_strict(HERE / "wave25_handoff.json")
    payload = {
        "link1_full_pass_granted": handoff["link1_full_pass_granted"],
        "provenance": s4["provenance"],
        "S1": s1,
        "S2": s2,
        "S3": s3,
        "S4": s4,
    }
    return gate, amend01, payload, handoff


def test_frozen_task0_immutability_and_hygiene() -> None:
    reproduce.check_frozen_task0_immutability(HERE)
    reproduce.check_amendment_01_chain(HERE)
    hyg = reproduce.check_hygiene_and_strict_json(HERE)
    assert hyg["banned_hits"] == 0
    assert hyg["strict_json_files_verified"] >= 7


def test_stage_s1_lean_pure_init_and_mutations() -> None:
    s1 = load_json_strict(HERE / "results" / "stage_S1_lean.json")
    assert s1["status"] == "COMPLETED"
    assert s1["imports"] == ["Init"]
    assert s1["theorems_proved"] >= 24
    assert s1["mutations_tested"] >= 12
    assert s1["mutations_killed"] == s1["mutations_tested"]
    assert s1["compiler_warnings"] == 0
    assert s1["zero_sorry_and_native_decide"] is True
    assert "Classical.choice" not in s1["used_axioms"]
    for tname in (
        "thm21_heavy_density_dB4_minus_B5_pp_exact",
        "thm22_heavy_density_dB4_minus_B5_pm_exact",
        "thm23_literal_eq33b_strict_interior_m_gt_1_negative",
        "thm24_eq313_literal_g5_counterexample_vs_b5_cancellation",
    ):
        assert tname in s1["theorem_axioms"]


def test_stage_s2_live_exact_replay() -> None:
    s2_stored = load_json_strict(HERE / "results" / "stage_S2_erratum_matter.json")
    s2_fresh = s2_erratum_and_matter.run_s2(write=False)
    assert dumps_canonical(s2_fresh) == dumps_canonical(s2_stored)
    assert Q(s2_fresh["literal_F_g4_J2_m1_pp_exact"]) == Q(-87757, 360360)
    assert Q(s2_fresh["improved_F_g4_J2_m1_pp_exact"]) == Q(272603, 360360)
    assert s2_fresh["eq39_6of6_exact"] is True
    assert s2_fresh["jacobi_9term_convex_verified"] is True
    assert s2_fresh["heavy_density_identity_exact"]["verified"] is True
    assert len(s2_fresh["heavy_density_identity_exact"]["pp_rows"]) == 16
    assert len(s2_fresh["heavy_density_identity_exact"]["pm_rows"]) == 27
    assert s2_fresh["b5_light_matter_vanishes_exact"]["verified"] is True
    assert s2_fresh["eq313_literal_g5_counterexample"]["verified"] is True
    w4 = s2_fresh["strict_interior_m_gt_1_witness"]
    assert Q(w4["sigma_exact"]) == Q(99, 100)
    assert Q(w4["literal_eq33b_exact"]) == Q(-83759563, 455000000)
    assert Q(w4["b5_subtracted_repaired_exact"]) == Q(178863241, 227500000)
    assert verify_outward_dyadic_export(w4["literal_eq33b_upper_bound"], "up") < 0


def test_stage_s3_allspin_continuum_and_negative_witnesses() -> None:
    s3 = load_json_strict(HERE / "results" / "stage_S3_continuum_arb.json")
    assert s3["status"] == "COMPLETED"
    assert s3["arb_prec_bits"] >= 80
    for fn, exp_min_a in [("F_g3_imp", Q(70, 1)), ("F_g4_imp", Q(20, 1))]:
        fb = s3["functionals"][fn]
        assert fb["zero_gap_3zone_partition_verified"] is True
        a_tail = verify_outward_dyadic_export(fb["certified_A_tail_lb"], "down")
        assert a_tail >= exp_min_a
        for sec in ("++", "+-"):
            sb = fb["sectors"][sec]
            assert sb["zone1_high_sigma_certified"] is True
            assert sb["zone2_asymptotic_tail_certified"] is True
            assert sb["zone3_compact_core_certified"] is True
            assert verify_outward_dyadic_export(sb["min_global_margin_lb"], "down") > 0
            assert verify_outward_dyadic_export(sb["min_b3_weighted_lb"], "down") > 0
    witnesses = s3["overthreshold_negative_witnesses"]
    assert len(witnesses) >= 3
    for w in witnesses:
        ub = verify_outward_dyadic_export(w["certified_upper_bound"], "up")
        assert ub < 0


def test_stage_s4_ir_corridor_and_handoff_consistency() -> None:
    gate, amend01, payload, handoff = _load_full_payload()
    vres = compute_verdict_guarded(payload, gate, amend01)
    assert vres["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"
    assert vres["amendment_01_passed"] is True
    assert vres["link1_full_pass_granted"] is False
    assert vres["errors"] == []
    assert vres["incomplete"] == []
    assert handoff["link1_full_pass_granted"] is False
    assert handoff["amendment_01_passed"] is True
    assert handoff["scope_and_honest_closures"]["hpsi_half_of_L1_OPEN_07_remains_open"] is True
    assert handoff["a5_c3_pending_channel_certificate"]["coord_factor_to_linear_Mb"] == "1"

    s4 = payload["S4"]
    s3 = payload["S3"]
    M_primary = Q(gate["shared_a5_c3_scales"]["common_M_primary_GeV"])
    cert = handoff["a5_c3_pending_channel_certificate"]
    for fn in ("F_g3_imp", "F_g4_imp"):
        a_eff = Q(s4["functionals"][fn]["A_eff_exact"])
        a_tail = verify_outward_dyadic_export(s3["functionals"][fn]["certified_A_tail_lb"], "down")
        assert Q(0) < a_eff <= a_tail
        for sc in ("H0_over_me", "1e-10", "1e-6"):
            row = s4["functionals"][fn]["per_mir_scheme"][sc]
            b_lin = row["b_lin_max_int"]
            delta_ir = Q(row["delta_ir_total_upper_exact"])
            # Stronger (b_lin + 1)^3 inequality covering b_tilde - b_lin = sqrt(sigma) <= 1
            assert Q((b_lin + 1) ** 3) * delta_ir < a_eff
            assert Q((b_lin + 2) ** 3) * delta_ir >= a_eff
            assert row["b_tilde_max_int"] <= b_lin
            # Reverse delta-swap regression control (A3g's eps^2/(1-eps^2)^5 loss would falsely accept 2*b_lin!)
            eps = Q(row["m_IR_over_M"])
            delta_a3g = (eps * eps) / ((Q(1) - eps * eps) ** 5)
            assert Q((2 * b_lin + 1) ** 3) * delta_a3g < a_eff
            assert Q((2 * b_lin + 1) ** 3) * delta_ir >= a_eff
            phys_ex = Q(row["physical_b_lin_max_GeV_inv_exact"])
            assert phys_ex == Q(b_lin, 1) / M_primary
            assert Q(Decimal(row["physical_b_lin_max_GeV_inv_floor"])) <= phys_ex
            assert row["exceeds_a5_binding_lumen_cap"] is True
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        c_row = cert["per_mir_scheme"][sc]
        expected_joint = min(
            s4["functionals"]["F_g3_imp"]["per_mir_scheme"][sc]["b_tilde_max_int"],
            s4["functionals"]["F_g4_imp"]["per_mir_scheme"][sc]["b_tilde_max_int"],
        )
        assert c_row["hh_joint_b_tilde_max_int"] == expected_joint
        assert c_row["hh_joint_b_raw_Mb_max_int"] == expected_joint
        assert c_row["does_not_shrink_a5_common_corridor"] is True


def test_live_tamper_mutations_on_production_payload() -> None:
    gate, amend01, base_payload, _ = _load_full_payload()
    assert compute_verdict(base_payload, gate)["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"
    assert compute_verdict_guarded(base_payload, gate, amend01)["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"

    # M1: Flip link1_full_pass_granted to True
    p = copy.deepcopy(base_payload)
    p["link1_full_pass_granted"] = True
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M2: Inject Classical.choice into S1 axioms
    p = copy.deepcopy(base_payload)
    p["S1"]["used_axioms"].append("Classical.choice")
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M3: Corrupt S2 literal Eq. (3.3b) rational
    p = copy.deepcopy(base_payload)
    p["S2"]["literal_F_g4_J2_m1_pp_exact"] = "1/1"
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M4: Inward rounding on S3 certified_A_tail_lb (+1 ULP upward)
    p = copy.deepcopy(base_payload)
    f0 = p["S3"]["functionals"]["F_g3_imp"]["certified_A_tail_lb"]["float_outward"]
    p["S3"]["functionals"]["F_g3_imp"]["certified_A_tail_lb"]["float_outward"] = math.nextafter(f0, math.inf)
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M5: Zero/positive negative witness
    p = copy.deepcopy(base_payload)
    p["S3"]["overthreshold_negative_witnesses"][0]["certified_upper_bound"] = {
        "dyadic": {"man": "0", "exp": 0},
        "float_outward": 0.0,
    }
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M6: Double S4 b_lin_max_int (violating b^3 * delta_ir < A_eff)
    p = copy.deepcopy(base_payload)
    p["S4"]["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-6"]["b_lin_max_int"] *= 2
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M7: Inflate S4 physical_b_lin_max_GeV_inv_floor above exact
    p = copy.deepcopy(base_payload)
    p["S4"]["functionals"]["F_g4_imp"]["per_mir_scheme"]["1e-6"]["physical_b_lin_max_GeV_inv_floor"] = "9.999999e+09"
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M8: Delete F_g4_imp while doubling F_g3_imp 1e-10 cap (no early-continue bypass!)
    p = copy.deepcopy(base_payload)
    del p["S4"]["functionals"]["F_g4_imp"]
    p["S4"]["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-10"]["b_lin_max_int"] *= 2
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M9: Quarantine commit rc = 0 or 128
    for bad_rc in (0, 128):
        p = copy.deepcopy(base_payload)
        p["provenance"]["quarantine_merge_base_rcs"]["c3c4dca"] = bad_rc
        assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M10 (Amend01): Corrupt heavy-side density row even while keeping verified=True
    p = copy.deepcopy(base_payload)
    p["S2"]["heavy_density_identity_exact"]["pm_rows"][0]["B5_0_coeff"] = 1
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M11 (Amend01): Break B_5|_matter == 0 check
    p = copy.deepcopy(base_payload)
    p["S2"]["b5_light_matter_vanishes_exact"]["rational_mass_checks"][0]["spin2_B5_0_exact"] = "1/1"
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M12 (Amend01): Replace strict interior sigma=99/100 witness with boundary sigma=1/1
    p = copy.deepcopy(base_payload)
    p["S2"]["strict_interior_m_gt_1_witness"]["sigma_exact"] = "1/1"
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M13 (Amend01): Remove required Lean heavy-density theorem thm21
    p = copy.deepcopy(base_payload)
    del p["S1"]["theorem_axioms"]["thm21_heavy_density_dB4_minus_B5_pp_exact"]
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M14 (Amend01): Tamper Eq. (3.13) counterexample (pretending printed Eq. 3.13 cancels g5)
    p = copy.deepcopy(base_payload)
    p["S2"]["eq313_literal_g5_counterexample"]["literal_eq313_O_p2_g5_subtraction_exact"] = "1/1"
    assert compute_verdict_guarded(p, gate, amend01)["overall_verdict"] == "A2D_OBSTRUCTED"


def test_reproduce_check_subprocess_and_tamper_kill(tmp_path: Path) -> None:
    # Live isolated subprocess check (-I -B)
    proc = subprocess.run(
        [sys.executable, "-I", "-B", str(HERE / "reproduce.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"reproduce --check failed:\n{proc.stdout}\n{proc.stderr}"
    assert "REPRODUCE CHECK PASS" in proc.stdout

    # Copy lane into a .git-less temp dir (mirror simulation), verify PASS, then test tamper kills!
    mirror = tmp_path / "mirror_a2d"
    shutil.copytree(HERE, mirror, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    res = reproduce.run_check(mirror)
    assert res["check_status"] == "PASS"
    assert res["git_provenance"]["git_mode"] == "mirror_no_git"

    # M15 (Amend01 acyclic anti-swap attack): swap verdict_guarded.py AND update design_gate_amendment_01.json
    # to its new hash AND update wave25_handoff.json -> code-pinned AMEND01_SHA256 in reproduce.py MUST reject!
    mirror_swap = tmp_path / "mirror_a2d_swap"
    shutil.copytree(HERE, mirror_swap, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    vg_p = mirror_swap / "verdict_guarded.py"
    vg_p.write_text(vg_p.read_text(encoding="utf-8") + "\n# swapped\n", encoding="utf-8")
    am_p = mirror_swap / "design_gate_amendment_01.json"
    am_obj = load_json_strict(am_p)
    am_obj["guarded_verdict_code"]["sha256"] = reproduce.sha256_file(vg_p)
    am_new_sha = write_json_strict(am_p, am_obj)
    h_swap_p = mirror_swap / "wave25_handoff.json"
    h_swap = load_json_strict(h_swap_p)
    h_swap["stage_artifact_sha256"]["verdict_guarded.py"] = reproduce.sha256_file(vg_p)
    h_swap["stage_artifact_sha256"]["design_gate_amendment_01.json"] = am_new_sha
    write_json_strict(h_swap_p, h_swap)
    with pytest.raises(RuntimeError, match="Amendment 01 SHA-256 mismatch"):
        reproduce.run_check(mirror_swap)

    # Tamper handoff cap entry -> must fail closed!
    h_path = mirror / "wave25_handoff.json"
    h_obj = load_json_strict(h_path)
    h_obj["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"]["hh_joint_b_tilde_max_int"] += 1
    write_json_strict(h_path, h_obj)
    with pytest.raises(RuntimeError):
        reproduce.run_check(mirror)


def test_publication_figures_exist_and_arial_only() -> None:
    pdf_info = reproduce.check_pdf_fonts(HERE)
    assert pdf_info["pdfs_checked"] == 2
    for stem in ("fig1_hh_erratum_and_continuum_margins", "fig2_hh_ir_corridor_vs_a5_c3"):
        assert (HERE / "figures" / f"{stem}.pdf").stat().st_size > 1000
        assert (HERE / "figures" / f"{stem}.png").stat().st_size > 5000
