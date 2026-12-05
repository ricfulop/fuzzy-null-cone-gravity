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


def _load_full_payload() -> tuple[dict, dict, dict]:
    gate = load_json_strict(HERE / "design_gate.json")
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
    return gate, payload, handoff


def test_frozen_task0_immutability_and_hygiene() -> None:
    reproduce.check_frozen_task0_immutability(HERE)
    hyg = reproduce.check_hygiene_and_strict_json(HERE)
    assert hyg["banned_hits"] == 0
    assert hyg["strict_json_files_verified"] >= 6


def test_stage_s1_lean_pure_init_and_mutations() -> None:
    s1 = load_json_strict(HERE / "results" / "stage_S1_lean.json")
    assert s1["status"] == "COMPLETED"
    assert s1["imports"] == ["Init"]
    assert s1["theorems_proved"] >= 20
    assert s1["mutations_tested"] >= 8
    assert s1["mutations_killed"] == s1["mutations_tested"]
    assert s1["compiler_warnings"] == 0
    assert s1["zero_sorry_and_native_decide"] is True
    assert "Classical.choice" not in s1["used_axioms"]


def test_stage_s2_live_exact_replay() -> None:
    s2_stored = load_json_strict(HERE / "results" / "stage_S2_erratum_matter.json")
    s2_fresh = s2_erratum_and_matter.run_s2(write=False)
    assert dumps_canonical(s2_fresh) == dumps_canonical(s2_stored)
    assert Q(s2_fresh["literal_F_g4_J2_m1_pp_exact"]) == Q(-87757, 360360)
    assert Q(s2_fresh["improved_F_g4_J2_m1_pp_exact"]) == Q(272603, 360360)
    assert s2_fresh["eq39_6of6_exact"] is True
    assert s2_fresh["jacobi_9term_convex_verified"] is True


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
    gate, payload, handoff = _load_full_payload()
    vres = compute_verdict(payload, gate)
    assert vres["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"
    assert vres["link1_full_pass_granted"] is False
    assert vres["errors"] == []
    assert vres["incomplete"] == []
    assert handoff["link1_full_pass_granted"] is False
    assert handoff["scope_and_honest_closures"]["hpsi_half_of_L1_OPEN_07_remains_open"] is True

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
            # Stronger (b_lin + 1)^3 inequality covering b_tilde - b_lin = sqrt(sigma) < 1
            assert Q((b_lin + 1) ** 3) * delta_ir < a_eff
            assert row["b_tilde_max_int"] <= b_lin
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
        assert c_row["does_not_shrink_a5_common_corridor"] is True


def test_live_tamper_mutations_on_production_payload() -> None:
    gate, base_payload, _ = _load_full_payload()
    assert compute_verdict(base_payload, gate)["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"

    # M1: Flip link1_full_pass_granted to True
    p = copy.deepcopy(base_payload)
    p["link1_full_pass_granted"] = True
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M2: Inject Classical.choice into S1 axioms
    p = copy.deepcopy(base_payload)
    p["S1"]["used_axioms"].append("Classical.choice")
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M3: Corrupt S2 literal Eq. (3.3b) rational
    p = copy.deepcopy(base_payload)
    p["S2"]["literal_F_g4_J2_m1_pp_exact"] = "1/1"
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M4: Inward rounding on S3 certified_A_tail_lb (+1 ULP upward)
    p = copy.deepcopy(base_payload)
    f0 = p["S3"]["functionals"]["F_g3_imp"]["certified_A_tail_lb"]["float_outward"]
    p["S3"]["functionals"]["F_g3_imp"]["certified_A_tail_lb"]["float_outward"] = math.nextafter(f0, math.inf)
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M5: Zero/positive negative witness
    p = copy.deepcopy(base_payload)
    p["S3"]["overthreshold_negative_witnesses"][0]["certified_upper_bound"] = {
        "dyadic": {"man": "0", "exp": 0},
        "float_outward": 0.0,
    }
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M6: Double S4 b_lin_max_int (violating b^3 * delta_ir < A_eff)
    p = copy.deepcopy(base_payload)
    p["S4"]["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-6"]["b_lin_max_int"] *= 2
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M7: Inflate S4 physical_b_lin_max_GeV_inv_floor above exact
    p = copy.deepcopy(base_payload)
    p["S4"]["functionals"]["F_g4_imp"]["per_mir_scheme"]["1e-6"]["physical_b_lin_max_GeV_inv_floor"] = "9.999999e+09"
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M8: Delete F_g4_imp while doubling F_g3_imp 1e-10 cap (no early-continue bypass!)
    p = copy.deepcopy(base_payload)
    del p["S4"]["functionals"]["F_g4_imp"]
    p["S4"]["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-10"]["b_lin_max_int"] *= 2
    assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # M9: Quarantine commit rc = 0 or 128
    for bad_rc in (0, 128):
        p = copy.deepcopy(base_payload)
        p["provenance"]["quarantine_merge_base_rcs"]["c3c4dca"] = bad_rc
        assert compute_verdict(p, gate)["overall_verdict"] == "A2D_OBSTRUCTED"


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

    # Copy lane into a .git-less temp dir (mirror simulation), verify PASS, then tamper and verify FAIL!
    mirror = tmp_path / "mirror_a2d"
    shutil.copytree(HERE, mirror, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    res = reproduce.run_check(mirror)
    assert res["check_status"] == "PASS"
    assert res["git_provenance"]["git_mode"] == "mirror_no_git"

    # Tamper handoff SHA-256 entry -> must fail closed!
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
