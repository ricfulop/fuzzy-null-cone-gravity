"""Task-0 frozen tests for Wave 51 Track 6 (R3) fail-closed reducer and tamper resistance."""
from copy import deepcopy
import hashlib
from itertools import product
from math import pi, sqrt
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import (
    FULL,
    GATE,
    INVALID,
    OBSTRUCTED,
    PARTIAL,
    canonical_digest,
    canonical_payload_bytes,
    check_five_field_copositivity,
    reduce,
)


def _sync_spark_manifest(ev: dict) -> None:
    """Recompute exact Spark manifest SHA-256 and byte counts for test fixtures."""
    model_hash = ev["parameter_sha256"]
    boxes_raw = canonical_payload_bytes(
        {"parameter_sha256": model_hash, "2": ev["rge"]["grids"]["2"], "3": ev["rge"]["grids"]["3"]}
    )
    ctrl_raw = canonical_payload_bytes(ev["rge"]["controls"])
    ev["spark_manifest"]["parameter_sha256"] = model_hash
    ev["spark_manifest"]["files"]["spark_boxes.json"].update(
        sha256=hashlib.sha256(boxes_raw).hexdigest(),
        bytes=len(boxes_raw),
    )
    ev["spark_manifest"]["files"]["spark_controls.json"].update(
        sha256=hashlib.sha256(ctrl_raw).hexdigest(),
        bytes=len(ctrl_raw),
    )


@pytest.fixture
def evidence():
    params = {
        "model": "C1a-N1",
        "schema": 2,
        "PQ_charges": {"P": 1, "D1L": 1, "D1R": 0},
        "f_a": 190160000000.0,
        "lambda_PQ": 0.1,
        "M_S": 1.0e7,
        "lambda_S": 5.0e-7,
        "delta_lambda_H_reference": 0.05,
        "mu_3": 1.0e-4,
        "mu_HS": 1.0e-4,
        "r_QD": 4.0,
        "y_mix": 1.0e-7,
        "M_Phi1": 4.0e10,
        "M_Phi2": 1.6e11,
        "y_nu_Phi": [0.0015, 0.1],
        "y_u_Phi": [0.02, 0.1],
        "lambda_Phi_init": [0.05, 0.05],
        "cp_phase_sin_delta_seed": 0.2363,
        "xi_H": 1.0,
        "xi_S": 34.3,
        "V_cb_CKM": 0.041,
        "SMG": 3.29e15,
    }
    fingerprint = canonical_digest(params)

    anchors = GATE["Lambda_sp_anchors"]
    sp_w48 = anchors["W48"] * sqrt(anchors["base_W"] / GATE["W"])
    sp_cinf = anchors["W49_CINF"] * sqrt(anchors["base_W"] / GATE["W"])
    m_s = params["M_S"]
    m_d = 6.086e8
    m_q = 4.0 * m_d
    m_pq = sqrt(2.0 * params["lambda_PQ"]) * params["f_a"]
    m_phi1 = params["M_Phi1"]
    m_phi2 = params["M_Phi2"]
    t_reh = 1.734e12
    z_reh = m_phi1 / t_reh

    # Compute exact naive vacuum T_reh for reheating consistency check
    lhs = sqrt(4.0 * params["lambda_S"] * params["delta_lambda_H_reference"])
    v_true = (-params["mu_3"] / 2.0 - sqrt((params["mu_3"] / 2.0) ** 2 + 8.0 * params["lambda_S"] * m_s ** 2)) / (
        4.0 * params["lambda_S"]
    )
    kap_h = lhs * v_true + params["mu_HS"]
    gamma_vac = kap_h ** 2 / (8.0 * pi * m_s)
    g_rho_reh = 180.74
    t_reh_vac = sqrt(gamma_vac * GATE["MP_GeV"] / sqrt(pi ** 2 * g_rho_reh / 90.0))
    h_at_treh = sqrt(pi ** 2 * g_rho_reh / 90.0) * t_reh ** 2 / GATE["MP_GeV"]

    phi1_state = {
        "scale_GeV": m_phi1,
        "g1": 0.52,
        "g2": 0.56,
        "g3": 0.65,
        "gY": 0.40,
        "y_nu1": 0.0015,
        "y_u1": 0.02,
        "lH": 0.04,
        "lP1": 0.05,
    }
    phi1_sha = canonical_digest(phi1_state)

    beta_orders = {key: 2 for key in GATE["required_two_loop_sectors"]}
    cov_manifest = {
        "beta_orders": beta_orders,
        "state_count": 67,
        "dim4_count": 52,
        "quartic_count": 32,
        "oracle_phases_checked": list(GATE["required_oracle_phases"]),
        "oracle_max_err": 1.2e-14,
    }
    cov_sha = canonical_digest(cov_manifest)

    portals_safe = {
        "H_S": 3.16e-4,
        "H_PQ": -1.6e-9,
        "S_PQ": 0.0,
        "H_Phi1": 1.0e-3,
        "S_Phi1": 1.0e-6,
        "PQ_Phi1": -1.5e-9,
        "H_Phi2": 1.0e-3,
        "S_Phi2": 1.0e-6,
        "PQ_Phi2": -1.5e-9,
        "Phi1_Phi2": 1.0e-3,
    }
    diag_safe = [0.02, 5.0e-7, 0.1, 0.05, 0.05]
    cert = check_five_field_copositivity(diag_safe, portals_safe)

    def _row(offsets):
        return dict(
            offsets=list(offsets),
            M_U=1.8e16,
            M_D=m_d,
            M_Q=m_q,
            min_lambda_H=diag_safe[0],
            min_lambda_S=diag_safe[1],
            min_lambda_PQ=diag_safe[2],
            min_lambda_Phi1=diag_safe[3],
            min_lambda_Phi2=diag_safe[4],
            min_portals_10=deepcopy(portals_safe),
            worst_knot_diagonal_5=list(diag_safe),
            worst_knot_portals_10=deepcopy(portals_safe),
            min_copositivity_margin=cert["copositivity_margin"],
            min_gershgorin_ratio=cert["gershgorin_ratio"],
            min_sylvester_minor=cert["min_sylvester_minor"],
            max_alpha=0.05,
            max_yukawa_squared=1.0,
            max_abs_lambda=0.3,
            inverse_alpha_residual=1e-13,
        )

    deg_cube = [
        dict(offsets=list(o), M_U=(0.95e16 if o[1] == -3 else 1.2e16), M_D=1.0e9, M_Q=1.0e9, r_QD=1.0)
        for o in product((-3, 0, 3), repeat=3)
    ]

    rge = {
        key: GATE[key]
        for key in ("W", "gstar_UV", "supertrace_UV", "fa_GeV", "PQ", "E_over_N", "N_DW")
    }
    rge.update(
        Lambda_sp_W48=sp_w48,
        Lambda_sp_Cinf=sp_cinf,
        M_S=m_s,
        M_D=m_d,
        M_Q=m_q,
        M_PQ_radial=m_pq,
        M_Phi1=m_phi1,
        M_Phi2=m_phi2,
        M_U=1.8e16,
        additional_colored_multiplets=0,
        phi_quark_yukawa_flavor="charm_gen2",
        phi1_state=phi1_state,
        phi1_state_sha256=phi1_sha,
        two_loop_coverage_manifest=cov_manifest,
        two_loop_coverage_sha256=cov_sha,
        beta_orders=beta_orders,
        generated_portal={
            "beta_lambda_HPQ_fermion_det": -1.2e-20,
            "expected_minus_12_ypq2_yd12_over_16pi2": -1.2e-20,
        },
        finite_threshold_matching={
            "delta_lambda_H_tree": 0.05,
            "delta_lambda_H_1loop": 1.0e-4,
            "delta_mH2_1loop": 6.3e10,
            "delta_mS2_1loop": -2.5e11,
            "delta_tS_1loop": -9.5e15,
        },
        grids={
            str(n): [_row(o) for o in product(range(-n, n + 1), repeat=3)]
            for n in (2, 3)
        },
        controls={
            "parameter_sha256": fingerprint,
            "degenerate_rQD1_cube": deg_cube,
        },
        decay=dict(
            y_mix=1e-7,
            y_lo=0.2596,
            y_hi=0.259602,
            margin_lo=1e-6,
            margin_hi=-1e-6,
            tau_max_s=5.4e-18,
            fcnc_ratio=4.1e-25,
        ),
    )

    m_h_th = 0.412 * t_reh
    vac_cut = GATE["MP_GeV"] / params["xi_S"]
    cosmology = dict(
        axion=dict(
            angle_min=0,
            angle_max=GATE["perturbative_limit"] / 4.0,
            Omega_h2=0.120,
            H_star_over_2pi_GeV=2.35e12,
            scan=[dict(fa_GeV=fa, Omega_h2=0.12) for fa in (1e11, 1.9016e11, 2.5e11)],
        ),
        wall=dict(
            Delta_V=3.3e25,
            T_ann=1.05e8,
            T_dom=6.52e3,
            T_reh=t_reh,
            tau_S=1.65e-29,
            pta_ratio_max=2.2e-36,
            cmb_ratio=6.7e-18,
        ),
        reheating=dict(
            method="coupled_finite_T_oscillating_condensate_landau_damping",
            T_reh_GeV=t_reh,
            T_max_GeV=4.59e13,
            T_c_Z2_GeV=9.73e8,
            T_unblock_1to2_GeV=1.21e7,
            T_reh_naive_vacuum_1to2_GeV=t_reh_vac,
            m_H_thermal_at_Treh_GeV=m_h_th,
            two_mH_over_MS_at_Treh=2.0 * m_h_th / m_s,
            on_shell_1to2_blocked_at_Treh=True,
            on_shell_1to2_rate_at_Treh_GeV=0.0,
            landau_damping_rate_at_Treh_GeV=3.6 * h_at_treh,
            preheating_rate_at_Treh_GeV=0.003 * h_at_treh,
            scattering_2to2_rate_at_Treh_GeV=1e-5 * h_at_treh,
            H_at_Treh_GeV=h_at_treh,
            gstar_rho_at_Treh=g_rho_reh,
            gstar_s_at_Treh=180.74,
            M_S_scan=[
                {"M_S_GeV": ms_v, "min_lambda_H_3sigma": (0.01 if ms_v < 3e8 else -0.002)}
                for ms_v in (1e7, 1e8, 2e8, 5e8, 1e9)
            ],
        ),
        inflation=dict(
            N_star=55,
            ns=0.9649,
            r=0.00357,
            As=2.095e-9,
            beta_iso=3.0e-29,
            s_star_MP=1.497,
            Lambda_uni_vac_GeV=vac_cut,
            Lambda_uni_bg_GeV=1.27e20,
            mu_3_at_pivot_GeV=1.0e-4,
            mu_HS_at_pivot_GeV=1.05e-4,
        ),
    )

    sin_can = 0.2363
    sol_eq = dict(eta_B=6.120007e-10, Delta_N_eff=0.02205)
    sol_em = dict(eta_B=6.119993e-10, Delta_N_eff=0.02205)
    kinetics = dict(
        phi1_state_sha256=phi1_sha,
        canonical_sin_delta=sin_can,
        gstar_rho_reheat=180.74,
        gstar_s_reheat=180.74,
        phi1_gauge_relaxation_over_H=1.4e4,
        Delta_N_eff_3gen_distributed=0.0441,
        Delta_N_eff_3gen_full_FD=0.0697,
        equilibrium_Phi1=dict(
            Radau=deepcopy(sol_eq),
            LSODA=deepcopy(sol_eq),
            z_initial=z_reh,
            initial_doublet_fraction=1.0,
            sin_delta=sin_can,
        ),
        empty_Phi1=dict(
            Radau=deepcopy(sol_em),
            LSODA=deepcopy(sol_em),
            z_initial=z_reh,
            initial_doublet_fraction=0.0,
            sin_delta=sin_can,
        ),
        symmetry="Z3_lep",
        majorana_operator_charge_mod3=2,
        m_beta_beta=0,
    )

    masses = {
        "S": m_s,
        "D": m_d,
        "Q": m_q,
        "PQ_radial": m_pq,
        "Phi1": m_phi1,
        "Phi2": m_phi2,
    }
    matching = {}
    for ch in GATE["wilson_channels"]:
        terms = [
            dict(
                field=f,
                mass_GeV=masses[f],
                shift=(0.0 if (ch == "c_hpsi" and f in ("Phi1", "Phi2")) else (1e-40 if f == "S" else 0.0)),
            )
            for f in GATE["heavy_fields"]
        ]
        matching[ch] = dict(
            shift=sum(t["shift"] for t in terms),
            unit=GATE["wilson_physical_units"][ch],
            source="test fixture first-principles derivation",
            mass_terms=terms,
        )

    rung_scales = {
        "sub_S": 0.5 * m_s,
        "S": m_s,
        "2D": m_d,
        "2Q": m_q,
        "Phi1": m_phi1,
        "PQ_radial": m_pq,
        "Phi2": m_phi2,
        "SMG": 3.29e15,
        "MU": 1.8e16,
    }
    live_scores = []
    for r, b, u in product(GATE["rungs"], GATE["wilson_bases"], GATE["units"]):
        sc = rung_scales[r]
        integ = [{"field": f, "mass_GeV": mv} for f, mv in masses.items() if mv > sc]
        live_scores.append(
            dict(
                rung=r,
                scale_GeV=sc,
                baseline=b,
                unit=u,
                status="ADMISSIBLE",
                coupled_margin=280.0,
                integrated_masses=integ,
            )
        )

    eft = dict(
        probe_fermion_flavor="top_gen3",
        phi_quark_yukawa_flavor="charm_gen2",
        exact_ward_and_amplitude_checks={k: True for k in GATE["required_ward_checks"]},
        crossing_average_convention={
            "summed_forward_moment_over_crossing_avg": 2,
            "c_R2F2_summed_over_avg": 2,
            "c_hpsi_summed_over_avg": 2,
            "unaveraged_2x_live_gate_all_admissible": True,
        },
        matching=matching,
        live_scores=live_scores,
        controls=[
            dict(control=c, unit=u, status=v)
            for c, v in GATE["controls"].items()
            for u in GATE["units"]
        ],
        bounds_sha256=GATE["amd_bounds_sha256"],
        c_hh=0.0,
        c_R2=0.0,
    )

    spark_manifest = {
        "parameter_sha256": fingerprint,
        "host": "spark-0808",
        "paid_usd": 0,
        "workers": 3,
        "peak_sampled_tree_RSS_KiB": 380000,
        "MemAvailable_KiB": 120_000_000,
        "gzip_archive_bytes": 120_000,
        "files": {
            "spark_boxes.json": {"sha256": "0" * 64, "bytes": 1, "chunks": 2},
            "spark_controls.json": {"sha256": "0" * 64, "bytes": 1, "chunks": 1},
        },
    }

    result = dict(
        schema=2,
        model=GATE["model"],
        parameter_sha256=fingerprint,
        parameters=params,
        spark_manifest=spark_manifest,
        rge=rge,
        cosmology=cosmology,
        kinetics=kinetics,
        eft=eft,
    )
    for block in (rge, cosmology, kinetics, eft):
        block["parameter_sha256"] = fingerprint
    _sync_spark_manifest(result)
    return result


def test_full_closure(evidence):
    res = reduce(evidence)
    assert res["verdict"] == FULL
    assert res["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}
    assert res["box_pass_counts"] == {2: 125, 3: 343}
    assert res["degenerate_rQD1_pass_count"] == 18


# --- All 7 surgical tamper & audit-weakness rejections ---

def test_rejects_repeated_replacement_fingerprint(evidence):
    fake = "a" * 64
    evidence["parameter_sha256"] = fake
    evidence["spark_manifest"]["parameter_sha256"] = fake
    for block in ("rge", "cosmology", "kinetics", "eft"):
        evidence[block]["parameter_sha256"] = fake
    assert reduce(evidence)["verdict"] == INVALID


def test_rejects_invented_coverage_digest(evidence):
    evidence["rge"]["two_loop_coverage_sha256"] = "b" * 64
    assert reduce(evidence)["verdict"] == INVALID


def test_rejects_false_or_invented_ward_entries(evidence):
    ev_inv = deepcopy(evidence)
    ev_inv["eft"]["exact_ward_and_amplitude_checks"] = {"invented": False}
    assert reduce(ev_inv)["verdict"] == INVALID

    ev_false = deepcopy(evidence)
    ev_false["eft"]["exact_ward_and_amplitude_checks"]["scalar_hgamma_graviton_ward_zero"] = False
    assert reduce(ev_false)["verdict"] == INVALID


def test_rejects_missing_or_tampered_spark_manifest_entries(evidence):
    ev_miss = deepcopy(evidence)
    del ev_miss["spark_manifest"]["files"]["spark_controls.json"]
    assert reduce(ev_miss)["verdict"] == INVALID

    ev_tamper = deepcopy(evidence)
    ev_tamper["spark_manifest"]["files"]["spark_boxes.json"]["sha256"] = "f" * 64
    assert reduce(ev_tamper)["verdict"] == INVALID

    ev_silent = deepcopy(evidence)
    ev_silent["rge"]["grids"]["3"][0]["M_U"] = 1.9e16
    assert reduce(ev_silent)["verdict"] == INVALID


def test_rejects_non_copositive_five_field_matrix(evidence):
    # Direct unit test matching the audit's counterexample (d_H=0.0143, d_P=0.05, M=-0.07)
    bad_portals = {k: 0.0 for k in GATE["quartic_portal_pairs"]}
    bad_portals["H_PQ"] = -0.07
    cert = check_five_field_copositivity([0.0143, 5e-7, 0.05, 0.05, 0.05], bad_portals)
    assert cert["copositive"] is False
    assert cert["sylvester_ok"] is False

    # Inject non-copositive portal into one outer +/-3sigma box row (updating manifest honestly)
    row = evidence["rge"]["grids"]["3"][0]
    row["min_lambda_H"] = 0.0143
    row["min_lambda_PQ"] = 0.05
    row["min_portals_10"]["H_PQ"] = -0.07
    row["worst_knot_diagonal_5"][0] = 0.0143
    row["worst_knot_diagonal_5"][2] = 0.05
    row["worst_knot_portals_10"]["H_PQ"] = -0.07
    _sync_spark_manifest(evidence)
    res = reduce(evidence)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R1"] is False
    assert res["box_pass_counts"][3] == 342


def test_rejects_unblocked_vacuum_width_treh_mismatch(evidence):
    # Case 1: Substitute naive vacuum-width T_reh while 2 m_H(T) >= M_S
    ev1 = deepcopy(evidence)
    t_vac = ev1["cosmology"]["reheating"]["T_reh_naive_vacuum_1to2_GeV"]
    ev1["cosmology"]["reheating"]["T_reh_GeV"] = t_vac
    ev1["cosmology"]["wall"]["T_reh"] = t_vac
    ev1["cosmology"]["reheating"]["m_H_thermal_at_Treh_GeV"] = 0.412 * t_vac
    ev1["cosmology"]["reheating"]["two_mH_over_MS_at_Treh"] = 2.0 * 0.412 * t_vac / ev1["rge"]["M_S"]
    assert reduce(ev1)["verdict"] == INVALID

    # Case 2: Claim nonzero on-shell 1->2 rate while 2 m_H(T) >= M_S
    ev2 = deepcopy(evidence)
    ev2["cosmology"]["reheating"]["on_shell_1to2_rate_at_Treh_GeV"] = 1e4
    assert reduce(ev2)["verdict"] == INVALID

    # Case 3: Claim unblocked while 2 m_H(T) >= M_S
    ev3 = deepcopy(evidence)
    ev3["cosmology"]["reheating"]["on_shell_1to2_blocked_at_Treh"] = False
    assert reduce(ev3)["verdict"] == INVALID


def test_rejects_mismatched_quark_flavor_labels_and_charm_top_leak(evidence):
    ev_lbl = deepcopy(evidence)
    ev_lbl["eft"]["phi_quark_yukawa_flavor"] = "top_gen3"
    assert reduce(ev_lbl)["verdict"] == INVALID

    ev_leak = deepcopy(evidence)
    for item in ev_leak["eft"]["matching"]["c_hpsi"]["mass_terms"]:
        if item["field"] == "Phi1":
            item["shift"] = 1.04e-108
    ev_leak["eft"]["matching"]["c_hpsi"]["shift"] += 1.04e-108
    assert reduce(ev_leak)["verdict"] == INVALID


# --- Additional R3 boundary, single-phase, cutoff, sub_S, and schema tests ---

def test_rejects_dual_phase_fitting_and_planck_window_failure(evidence):
    ev_dual = deepcopy(evidence)
    ev_dual["kinetics"]["empty_Phi1"]["sin_delta"] = 0.2364
    assert reduce(ev_dual)["verdict"] == INVALID

    ev_off = deepcopy(evidence)
    ev_off["kinetics"]["empty_Phi1"]["Radau"]["eta_B"] = 5.50e-10
    ev_off["kinetics"]["empty_Phi1"]["LSODA"]["eta_B"] = 5.50e-10
    res = reduce(ev_off)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R3"] is False


def test_rejects_3gen_neff_excess_or_non_massive_gstar(evidence):
    ev_n3 = deepcopy(evidence)
    ev_n3["kinetics"]["Delta_N_eff_3gen_full_FD"] = 0.21
    res = reduce(ev_n3)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R3"] is False

    ev_gs = deepcopy(evidence)
    ev_gs["kinetics"]["gstar_s_reheat"] = 176.75
    res2 = reduce(ev_gs)
    assert res2["verdict"] == OBSTRUCTED
    assert res2["pillars"]["R3"] is False


def test_rejects_overwritten_background_inflation_cutoff(evidence):
    evidence["cosmology"]["inflation"]["Lambda_uni_bg_GeV"] = evidence["cosmology"]["inflation"]["Lambda_uni_vac_GeV"]
    assert reduce(evidence)["verdict"] == INVALID


def test_rejects_sub_S_rung_missing_S_or_above_MS(evidence):
    ev_no_s = deepcopy(evidence)
    for row in ev_no_s["eft"]["live_scores"]:
        if row["rung"] == "sub_S":
            row["integrated_masses"] = [m for m in row["integrated_masses"] if m["field"] != "S"]
    assert reduce(ev_no_s)["verdict"] == INVALID

    ev_hi = deepcopy(evidence)
    for row in ev_hi["eft"]["live_scores"]:
        if row["rung"] == "sub_S":
            row["scale_GeV"] = ev_hi["rge"]["M_S"]
    assert reduce(ev_hi)["verdict"] == INVALID


def test_real_two_loop_box_counterexample_obstructs(evidence):
    evidence["rge"]["grids"]["3"][0]["M_U"] = GATE["MU_floor_GeV"]
    _sync_spark_manifest(evidence)
    res = reduce(evidence)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R1"] is False


def test_mixed_order_is_partial(evidence):
    evidence["rge"]["beta_orders"]["Phi_quartics"] = 1
    evidence["rge"]["two_loop_coverage_manifest"]["beta_orders"]["Phi_quartics"] = 1
    evidence["rge"]["two_loop_coverage_sha256"] = canonical_digest(evidence["rge"]["two_loop_coverage_manifest"])
    res = reduce(evidence)
    assert res["verdict"] == PARTIAL
    assert res["pillars"]["R1"] is False
    assert res["pillars"]["R2"] is False


def test_uncomputed_or_wrong_unit_channel_is_partial(evidence):
    ev_null = deepcopy(evidence)
    ev_null["eft"]["matching"]["c_hpsi"] = None
    assert reduce(ev_null)["verdict"] == PARTIAL

    ev_unit = deepcopy(evidence)
    ev_unit["eft"]["matching"]["g_3"]["unit"] = "GeV^-6"
    assert reduce(ev_unit)["verdict"] == PARTIAL


@pytest.mark.parametrize("change", [
    "duplicate_grid", "pooled_model", "wrong_channel", "nested_mismatch", "bad_species", "wrong_schema"
])
def test_invalid_fail_closed(evidence, change):
    if change == "duplicate_grid":
        evidence["rge"]["grids"]["2"][0] = evidence["rge"]["grids"]["2"][1]
        _sync_spark_manifest(evidence)
    elif change == "pooled_model":
        evidence["eft"]["parameter_sha256"] = "d" * 64
    elif change == "wrong_channel":
        del evidence["eft"]["matching"]["g_3"]
    elif change == "nested_mismatch":
        evidence["rge"]["grids"]["2"][0]["M_U"] = 1.79e16
        _sync_spark_manifest(evidence)
    elif change == "bad_species":
        evidence["rge"]["Lambda_sp_Cinf"] = 5.0e16
    elif change == "wrong_schema":
        evidence["schema"] = 1
    assert reduce(evidence)["verdict"] == INVALID
