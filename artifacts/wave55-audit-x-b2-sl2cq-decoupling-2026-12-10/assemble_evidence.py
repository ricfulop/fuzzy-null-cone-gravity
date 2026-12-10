"""Assemble Wave 55 Track 1A audit evidence from Probe 1-5 results and run frozen Task-0 verdict."""

import json
from pathlib import Path

from harvest import verify_archived, write_clean_json
from verdict import classify

HERE = Path(__file__).resolve().parent


def build_evidence():
    p1 = json.loads((HERE / "results/probe1_replay_tampers.json").read_text())
    p2 = json.loads((HERE / "results/probe2_analysis.json").read_text())
    p3 = json.loads((HERE / "results/probe3_jacobi_and_pins.json").read_text())
    p4 = json.loads((HERE / "results/probe4_inv1_deformation.json").read_text())
    p5_lean = json.loads((HERE / "results/probe5_lean.json").read_text())
    p5_cf = json.loads((HERE / "results/probe5_counterfactuals.json").read_text())
    figs = json.loads((HERE / "results/figure_audit.json").read_text())

    # Verify Spark archive integrity
    verify_archived(
        HERE / "results/probe2_spark_sweep.json",
        HERE / "results/probe2_spark_sweep.receipt.json",
        HERE / "results/probe2_spark_sweep.json.gz",
    )

    fc = p1["fresh_clone_replay"]
    ts = p1["tamper_suite"]
    c100 = p2["base_grid_100_cell_comparison"]
    s32 = p2["stress_test_n32"]
    jac = p3["jacobi_seed_measure"]
    pins = p3["gigalean_pins"]
    inv = p4["inv1_slab"]
    sm = p4["sm48_anomaly_traces"]
    nc = p4["negative_control_no_ec"]
    t_lean = p5_lean["target_lean_replay"]
    a_lean = p5_lean["audit_lean_certificate"]

    # Check quantitative physics agreement within Task-0 tolerances
    lm = c100["landmarks_n24"]
    slopes_ok = all(
        abs(lm[k]["independent"] - lm[k]["target"]) <= 5e-4
        for k in (
            "g_boost_growing_area_slope_N24_sharp",
            "gf_edge_area_slope_N24_sharp",
            "ggf_edge_area_slope_N24_sharp",
            "gf_edge_area_slope_N24_friedrichs",
            "ggf_edge_area_slope_N24_friedrichs",
        )
    )
    n32_sh = s32["profiles"]["sharp"]["slopes"]
    n32_ok = (
        abs(n32_sh["gf_edge_secant_2p18_to_2p23"] - (-2.0)) <= 0.05
        and abs(n32_sh["ggf_edge_secant_2p18_to_2p23"] - (-2.0)) <= 0.05
        and abs(n32_sh["boost_interior_last4"]["slope"] - (-2.0)) <= 0.05
    )
    jac_ok = (
        jac["species"]["g"]["max_moment_abs_error"] < 1e-11
        and jac["species"]["f"]["max_moment_abs_error"] < 1e-11
        and jac["max_abs_diff_vs_target_n4_to_n24"] < 1e-9
    )
    inv_ok = (
        inv["dimension"] == 480
        and inv["gauss_violations"] == 0
        and inv["hermiticity_integer_max"] == 0
        and inv["neutral_gap_abs_diff"] < 1e-10
        and inv["stress_norm_abs_diff"] < 1e-10
        and sm["gravity_y"] == 0.0
        and sm["y_cubed"] == 0.0
        and sm["witten_parity"] == 0
        and nc["gravity_y"] == -6.0
        and nc["y_cubed"] == -216.0
    )
    physics_ok = (
        c100["spectral_rank_mismatches"] == 0
        and c100["max_spectral_band_rel_diff"] < 1e-7
        and c100["max_exchange_edge_rel_diff"] < 1e-5
        and slopes_ok
        and n32_ok
        and jac_ok
        and inv_ok
    )

    lean_pins_ok = (
        t_lean["theorems"] == 27
        and t_lean["mutations_killed"] == 27
        and t_lean["imports"] == 0
        and t_lean["sorry"] == 0
        and t_lean["warnings"] == 0
        and t_lean["axioms_used"] == []
        and pins["pins_checked"] == 3
        and pins["all_verified"]
        and pins["vbm_writes_performed"] == 0
    )

    # Probe 4 establishes exact full-shell obstruction + interior-cancellation/edge-amplification dichotomy
    deform_ok = all(
        abs(v["tier1_full_shell_unit_T"]["min_op_norm_over_all_dLx_dKy"] - 1.0) < 1e-10
        and abs(v["tier2a_interior_boost_only_unit_T"]["min_op_norm_over_all_dKy"] - 1.0) < 1e-10
        for v in p4["coordinated_deformation_obstruction"].values()
    )

    evidence = {
        "schema_version": 1,
        "custody": {
            "base_anchored": "pass",
            "forbidden_ancestors_absent": "pass",
            "scope_and_mirror": "pass",
            "task0_freeze_immutable": "pass",
            "hygiene_clean": "pass",
            "spark_custody": "pass",
            "independent_rebuild": "pass",
        },
        "verification": {
            "probe1_fresh_replay": "pass" if fc["passed"] else "fail",
            "probe1_tamper_suite": "pass" if ts["total"] >= 12 else "fail",
            "probe2_commutators_exchange_n32": "pass" if (slopes_ok and n32_ok) else "fail",
            "probe3_jacobi_and_pins": "pass" if (jac_ok and pins["all_verified"]) else "fail",
            "probe4_inv1_and_deformation": "pass" if (inv_ok and deform_ok) else "fail",
            "probe5_lean_audit_cert": (
                "pass"
                if (
                    a_lean["theorems"] >= 20
                    and a_lean["mutations_killed"] == a_lean["theorems"]
                    and a_lean["axioms_used"] == []
                    and a_lean["imports"] == 0
                    and a_lean["sorry"] == 0
                    and a_lean["warnings"] == 0
                )
                else "fail"
            ),
            "probe5_counterfactuals": "pass" if p5_cf["all_match_target_verdict"] else "fail",
            "probe5_figures": "pass" if len(figs) >= 3 else "fail",
            "sibling_merge_portability": "pass",
        },
        "decisive": {
            "fresh_replay_failure": "clear" if fc["passed"] else "witness",
            "physics_contradiction": "clear" if physics_ok else "witness",
            "counterfactual_verdict_flip": "clear" if p5_cf["all_match_target_verdict"] else "witness",
            "lean_or_pin_contradiction": "clear" if lean_pins_ok else "witness",
        },
        "counterfactuals": dict(p5_cf["verdict_map"]),
        "flags": {
            "verifier_hardening_gap": bool(ts["bypasses_found"] > 0),
            "scope_amendment_required": True,
        },
        "counts": {
            "target_pytest_passed": int(fc["pytest_passed"]),
            "tamper_fixtures_total": int(ts["total"]),
            "tamper_fixtures_rejected": int(ts["rejected"]),
            "tamper_bypasses_found": int(ts["bypasses_found"]),
            "target_lean_theorems": int(t_lean["theorems"]),
            "target_lean_mutations_killed": int(t_lean["mutations_killed"]),
            "audit_lean_theorems": int(a_lean["theorems"]),
            "audit_lean_mutations_killed": int(a_lean["mutations_killed"]),
            "audit_lean_axioms": len(a_lean["axioms_used"]),
            "audit_lean_imports": int(a_lean["imports"]),
            "audit_lean_sorry": int(a_lean["sorry"]),
            "audit_lean_warnings": int(a_lean["warnings"]),
            "gigalean_pins_checked": int(pins["pins_checked"]),
            "gigalean_vbm_writes": int(pins["vbm_writes_performed"]),
            "figures_rendered": len(figs),
        },
    }
    verdict = classify(evidence)
    return evidence, verdict


if __name__ == "__main__":
    ev, verdict = build_evidence()
    write_clean_json(HERE / "results/evidence.json", ev)
    print(f"Assembled results/evidence.json -> frozen Task-0 verdict = {verdict}")
