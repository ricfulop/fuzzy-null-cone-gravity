"""Task-0 frozen tests for Wave 51 Track 8 (R4) fail-closed reducer and tamper resistance.

Covers all 4 stronger Wave 51 Track 7 tamper vectors plus all prior R3 tamper & boundary tests:
  1. Altered stored Wilson payload (1x or 2x, incl. sub_S) with forged passing status/margin.
  2. Zero H_eq and zero open dissipation rates at equality (in any coherence/fragmentation regime).
  3. Kinetic embedded Phi_1 state differing from canonical RGE Phi_1 state while keeping hash.
  4. Forged zero dense-oracle residual with rehashed coverage digest, raw vector corruption, or zeroed vectors.
  5. Plus repeated replacement fingerprints, invented coverage digest, false Ward checks,
     missing/tampered Spark manifest, non-copositive 5-field matrix, unblocked vacuum width,
     fragmentation dropping below M_Phi1, flavor leak, dual-phase fitting, >0.1 sigma leptogenesis,
     3-gen Delta N_eff excess, collapsed inflation cutoff, sub_S rung violations, and schema checks.
"""
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import hashlib
from itertools import product
from math import pi, sqrt
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import (
    AMD_STATUS_MAP,
    FULL,
    GATE,
    INVALID,
    OBSTRUCTED,
    PARTIAL,
    _load_pinned_amd01_gate,
    canonical_digest,
    canonical_payload_bytes,
    check_five_field_copositivity,
    reduce,
)


def _sync_spark_manifest(ev: dict) -> None:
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


def _dec(q: Q) -> str:
    with localcontext() as ctx:
        ctx.prec = 37
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def _dim_factors(m: Q) -> dict[str, Q]:
    mp = Q(int(GATE["MP_GeV"]))
    low = m * m * mp * mp
    high = m ** 4 * low
    return {
        "g_2": low, "f_2": low, "beta": m * m, "g_3": m ** 4,
        "c_R2F2": high, "c_4psi": low, "c_hpsi": high, "c_hh": low, "c_R2": Q(1),
    }


def _make_live_payload(scale: float, dimless_at_anchor: dict[str, Q], anchor: float, unit: str, extra_phys: dict[str, Q] | None = None) -> dict[str, str]:
    m = Q(str(scale))
    norm_a = _dim_factors(Q(str(anchor)))
    phys = {k: v / norm_a[k] for k, v in dimless_at_anchor.items()}
    if extra_phys:
        for k, v in extra_phys.items():
            phys[k] = phys.get(k, Q(0)) + v
    fac = _dim_factors(m)
    out = {k: _dec(v * fac[k] if unit == "dimensionless_M" else v) for k, v in phys.items()}
    mass_s = _dec(m)
    return out | {
        "M_s": mass_s,
        "M_KK": mass_s,
        "M_P_GeV": str(int(GATE["MP_GeV"])),
        "m_IR_over_M": "1/1000000",
        "units": unit,
    }


def _make_regime_record(
    t_reh: float,
    g_rho: float,
    g_s: float,
    m_s: float,
    m_phi1: float,
    lhs: float,
    *,
    n_eq: float,
    t_max: float,
    g_pre: float,
    g_ld_coh: float,
    g_ld_brk: float,
    g_bulk: float,
) -> dict:
    rho_r = (pi * pi / 30.0) * g_rho * (t_reh ** 4)
    rho_s = rho_r
    h_eq = sqrt((rho_s + rho_r) / (3.0 * GATE["MP_GeV"] ** 2))
    g22 = (lhs * lhs / (64.0 * pi ** 3)) * t_reh
    m_h = 0.42 * t_reh
    gtot = g_pre + g_ld_coh + g_ld_brk + g_bulk + g22
    return {
        "T_reh_GeV": t_reh,
        "T_max_GeV": t_max,
        "N_eq_efolds": n_eq,
        "z_reheat": m_phi1 / t_reh,
        "rho_S_eq_GeV4": rho_s,
        "rho_R_eq_GeV4": rho_r,
        "H_eq_GeV": h_eq,
        "gstar_rho_at_Treh": g_rho,
        "gstar_s_at_Treh": g_s,
        "m_H_thermal_at_Treh_GeV": m_h,
        "two_mH_over_MS_at_Treh": 2.0 * m_h / m_s,
        "on_shell_1to2_blocked_at_Treh": True,
        "G_12_eq_GeV": 0.0,
        "G_pre_eq_GeV": g_pre,
        "G_LD_coherent_eq_GeV": g_ld_coh,
        "G_LD_broken_eq_GeV": g_ld_brk,
        "G_bulk_eq_GeV": g_bulk,
        "G_22_eq_GeV": g22,
        "Gamma_total_eq_GeV": gtot,
    }


@pytest.fixture
def evidence():
    gate_mod, bounds = _load_pinned_amd01_gate()

    params = {
        "model": "C1a-N1",
        "schema": 2,
        "PQ_charges": {"P": 1, "D1L": 1, "D1R": 0},
        "f_a": 190160000000.0,
        "lambda_PQ": 0.1,
        "M_S": 1.0e8,
        "lambda_S": 5.0e-7,
        "delta_lambda_H_reference": 0.05,
        "mu_3": 1.0e-4,
        "mu_HS": 1.0e-4,
        "r_QD": 12.0,
        "y_mix": 1.0e-7,
        "M_Phi1": 2.0e8,
        "M_Phi2": 8.0e8,
        "y_nu_Phi": [1.0e-4, 0.1],
        "y_u_Phi": [1.5e-3, 0.1],
        "lambda_Phi_init": [0.05, 0.05],
        "cp_phase_sin_delta_seed": 0.4689,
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
    m_d = 2.294088e8
    m_q = 12.0 * m_d
    m_pq = sqrt(2.0 * params["lambda_PQ"]) * params["f_a"]
    m_phi1 = params["M_Phi1"]
    m_phi2 = params["M_Phi2"]
    m_u = 1.6827e16

    lhs = sqrt(4.0 * params["lambda_S"] * params["delta_lambda_H_reference"])
    v_true = (-params["mu_3"] / 2.0 - sqrt((params["mu_3"] / 2.0) ** 2 + 8.0 * params["lambda_S"] * m_s ** 2)) / (
        4.0 * params["lambda_S"]
    )
    kap_h = lhs * v_true + params["mu_HS"]
    gamma_vac = kap_h ** 2 / (8.0 * pi * m_s)

    phi1_state = {
        "scale_GeV": m_phi1,
        "m1": m_phi1,
        "m2": m_phi2,
        "g1": 0.49,
        "g2": 0.59,
        "g3": 0.72,
        "gY": sqrt(3.0 / 5.0) * 0.49,
        "y_nu1": 1.0e-4,
        "y_u1": 1.5e-3,
        "y_nu2": 0.1,
        "y_u2": 0.1,
        "lH": 0.04,
        "lP1": 0.05,
    }
    phi1_sha = canonical_digest(phi1_state)

    beta_orders = {key: 2 for key in GATE["required_two_loop_sectors"]}
    oracle_vecs = {}
    for idx, ph in enumerate(GATE["required_oracle_phases"]):
        n_comp = 67 if ph == "FULL_UV" else (12 + idx * 4)
        names = [f"c_{i}" for i in range(n_comp)]
        orc1 = [0.5 + 0.01 * i for i in range(n_comp)]
        orc2 = [0.25 + 0.005 * i for i in range(n_comp)]
        eng1 = [v + (1.0e-14 if i == 0 else 0.0) for i, v in enumerate(orc1)]
        eng2 = [v - (1.2e-14 if i == 0 else 0.0) for i, v in enumerate(orc2)]
        oracle_vecs[ph] = {
            "active_coupling_names": names,
            "engine_beta_1loop": eng1,
            "oracle_beta_1loop": orc1,
            "engine_beta_2loop": eng2,
            "oracle_beta_2loop": orc2,
            "closure_s1": 2.0e-15,
            "closure_s2": 3.0e-15,
            "reported_max_err": max(
                max(abs(a - b) for a, b in zip(eng1, orc1, strict=True)),
                max(abs(a - b) for a, b in zip(eng2, orc2, strict=True)),
                2.0e-15,
                3.0e-15,
            ),
        }
    cov_manifest = {
        "beta_orders": beta_orders,
        "state_count": 67,
        "dim4_count": 52,
        "quartic_count": 32,
        "oracle_phases_checked": list(GATE["required_oracle_phases"]),
        "oracle_phase_vectors": oracle_vecs,
        "oracle_max_err": max(v["reported_max_err"] for v in oracle_vecs.values()),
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
    diag_safe = [0.014, 5.0e-7, 0.1, 0.05, 0.05]
    cert = check_five_field_copositivity(diag_safe, portals_safe)

    def _row(offsets):
        return dict(
            offsets=list(offsets),
            M_U=m_u,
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
            min_unit_sphere_V4_lower_bound=cert["unit_sphere_V4_lower_bound"],
            min_unit_sphere_V4_upper_bound=cert["unit_sphere_V4_upper_bound"],
            max_alpha=0.05,
            max_yukawa_squared=1.0,
            max_abs_lambda=0.3,
            inverse_alpha_residual=1e-13,
        )

    deg_cube = [
        dict(offsets=list(o), M_U=7.2e15, M_D=1.06e10, M_Q=1.06e10, r_QD=1.0)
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
        M_U=m_u,
        additional_colored_multiplets=0,
        phi_quark_yukawa_flavor="charm_gen2",
        phi1_state=phi1_state,
        phi1_state_sha256=phi1_sha,
        two_loop_coverage_manifest=cov_manifest,
        two_loop_coverage_sha256=cov_sha,
        beta_orders=beta_orders,
        backward_sm_mz_extension={
            "scale_min_GeV": 91.1876,
            "scale_max_GeV": 173.34,
            "knots": 32,
            "min_lambda_H_MZ_to_mt": 0.126,
        },
        generated_portal={
            "beta_lambda_HPQ_fermion_det": -1.7e-21,
            "expected_minus_12_ypq2_yd12_over_16pi2": -1.7e-21,
        },
        finite_threshold_matching={
            "delta_lambda_H_tree": 0.05,
            "delta_lambda_H_1loop": 1.0e-4,
            "delta_mH2_1loop": 6.3e12,
            "delta_mS2_1loop": -2.5e13,
            "delta_tS_1loop": -9.5e18,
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
            tau_max_s=1.44e-17,
            fcnc_ratio=2.9e-24,
            charm_phi1_fcnc_ratio=5.0e-18,
        ),
    )

    t_coh = 1.6236e12
    t_frag = 6.14e8
    g_rho_coh, g_s_coh = 180.75, 180.75
    g_rho_frag, g_s_frag = 144.4, 144.4
    h_coh = sqrt((2.0 * (pi * pi / 30.0) * g_rho_coh * t_coh ** 4) / (3.0 * GATE["MP_GeV"] ** 2))
    t_reh_vac = sqrt(gamma_vac * GATE["MP_GeV"] / sqrt(pi * pi * g_rho_coh / 90.0))

    regimes = {
        "coupled_oscillating_condensate": _make_regime_record(
            t_coh, g_rho_coh, g_s_coh, m_s, m_phi1, lhs,
            n_eq=5.52, t_max=4.59e13, g_pre=0.003 * h_coh, g_ld_coh=3.5 * h_coh, g_ld_brk=0.0, g_bulk=90.0,
        ),
        "perturbative_coherent_only": _make_regime_record(
            2.90e10, 180.4, 180.4, m_s, m_phi1, lhs,
            n_eq=9.54, t_max=2.90e10, g_pre=0.0, g_ld_coh=4.7e5, g_ld_brk=0.0, g_bulk=1.0,
        ),
        "coherent_cutoff_N2": _make_regime_record(
            6.16e8, g_rho_frag, g_s_frag, m_s, m_phi1, lhs,
            n_eq=13.45, t_max=4.59e13, g_pre=0.0, g_ld_coh=0.0, g_ld_brk=1.65e5, g_bulk=0.0,
        ),
        "coherent_cutoff_N4": _make_regime_record(
            6.21e8, g_rho_frag, g_s_frag, m_s, m_phi1, lhs,
            n_eq=13.44, t_max=4.59e13, g_pre=0.0, g_ld_coh=0.0, g_ld_brk=1.66e5, g_bulk=0.0,
        ),
        "incoherent_fragmented": _make_regime_record(
            t_frag, g_rho_frag, g_s_frag, m_s, m_phi1, lhs,
            n_eq=13.45, t_max=t_frag, g_pre=0.0, g_ld_coh=0.0, g_ld_brk=1.64e5, g_bulk=0.0,
        ),
        "half_gamma_H": _make_regime_record(
            1.02e12, g_rho_coh, g_s_coh, m_s, m_phi1, lhs,
            n_eq=5.98, t_max=4.59e13, g_pre=1e3, g_ld_coh=7.86e6, g_ld_brk=0.0, g_bulk=40.0,
        ),
        "double_gamma_H": _make_regime_record(
            2.55e12, g_rho_coh, g_s_coh, m_s, m_phi1, lhs,
            n_eq=5.07, t_max=4.59e13, g_pre=1e4, g_ld_coh=6.47e7, g_ld_brk=0.0, g_bulk=200.0,
        ),
        "half_coherent_prefactor": _make_regime_record(
            1.01e12, g_rho_coh, g_s_coh, m_s, m_phi1, lhs,
            n_eq=5.99, t_max=4.59e13, g_pre=1e3, g_ld_coh=7.47e6, g_ld_brk=0.0, g_bulk=40.0,
        ),
        "detailed_balance_omega_eff": _make_regime_record(
            1.48e12, g_rho_coh, g_s_coh, m_s, m_phi1, lhs,
            n_eq=5.61, t_max=4.59e13, g_pre=5e3, g_ld_coh=2.10e7, g_ld_brk=0.0, g_bulk=80.0,
        ),
    }
    prim = regimes["coupled_oscillating_condensate"]
    vac_cut = GATE["MP_GeV"] / params["xi_S"]
    cosmology = dict(
        axion=dict(
            angle_min=0,
            angle_max=GATE["perturbative_limit"] / 4.0,
            Omega_h2=0.120,
            H_star_over_2pi_GeV=2.34e12,
            scan=[dict(fa_GeV=fa, Omega_h2=0.12) for fa in (1e11, 1.9016e11, 2.5e11)],
        ),
        wall=dict(
            Delta_V=3.3e28,
            T_ann=1.052e8,
            T_dom=2.061e5,
            T_reh=t_coh,
            tau_S=1.65e-30,
            pta_ratio_max=2.27e-30,
            cmb_ratio=6.7e-16,
        ),
        reheating=dict(
            method="coupled_finite_T_all_regimes_unconditional",
            T_reh_GeV=prim["T_reh_GeV"],
            T_max_GeV=prim["T_max_GeV"],
            T_c_Z2_GeV=9.73e9,
            T_unblock_1to2_GeV=1.17e8,
            T_reh_naive_vacuum_1to2_GeV=t_reh_vac,
            m_H_thermal_at_Treh_GeV=prim["m_H_thermal_at_Treh_GeV"],
            two_mH_over_MS_at_Treh=prim["two_mH_over_MS_at_Treh"],
            on_shell_1to2_blocked_at_Treh=prim["on_shell_1to2_blocked_at_Treh"],
            on_shell_1to2_rate_at_Treh_GeV=prim["G_12_eq_GeV"],
            landau_damping_rate_at_Treh_GeV=prim["G_LD_coherent_eq_GeV"] + prim["G_LD_broken_eq_GeV"] + prim["G_bulk_eq_GeV"],
            preheating_rate_at_Treh_GeV=prim["G_pre_eq_GeV"],
            scattering_2to2_rate_at_Treh_GeV=prim["G_22_eq_GeV"],
            Gamma_total_eq_GeV=prim["Gamma_total_eq_GeV"],
            H_at_Treh_GeV=prim["H_eq_GeV"],
            rho_R_eq_GeV4=prim["rho_R_eq_GeV4"],
            rho_S_eq_GeV4=prim["rho_S_eq_GeV4"],
            gstar_rho_at_Treh=prim["gstar_rho_at_Treh"],
            gstar_s_at_Treh=prim["gstar_s_at_Treh"],
            regimes=regimes,
            M_S_scan=[
                {"M_S_GeV": ms_v, "min_lambda_H_3sigma": (0.01 if ms_v < 3.31e8 else -0.002)}
                for ms_v in (1e7, 5e7, 1e8, 2e8, 5e8, 1e9)
            ],
        ),
        inflation=dict(
            N_star=55,
            ns=0.9649,
            r=0.00357,
            As=2.078e-9,
            beta_iso=3.8e-29,
            s_star_MP=1.486,
            Lambda_uni_vac_GeV=vac_cut,
            Lambda_uni_bg_GeV=1.27e20,
            mu_3_at_pivot_GeV=1.0e-4,
            mu_HS_at_pivot_GeV=1.05e-4,
        ),
    )

    sin_can = 0.468946
    z_coh = m_phi1 / t_coh
    z_frag = m_phi1 / t_frag
    sol_ce = dict(eta_B=6.120012e-10, Delta_N_eff=0.04271)
    sol_cm = dict(eta_B=6.120011e-10, Delta_N_eff=0.04271)
    sol_fe = dict(eta_B=6.120013e-10, Delta_N_eff=0.04270)
    sol_fm = dict(eta_B=6.119987e-10, Delta_N_eff=0.04270)
    kinetics = dict(
        phi1_state=deepcopy(phi1_state),
        phi1_state_sha256=phi1_sha,
        canonical_sin_delta=sin_can,
        gstar_rho_coh=g_rho_coh,
        gstar_s_coh=g_s_coh,
        gstar_rho_frag=g_rho_frag,
        gstar_s_frag=g_s_frag,
        phi1_gauge_relaxation_over_H_rad_coh=160.0,
        phi1_gauge_relaxation_over_H_total_coh=160.0 / sqrt(2.0),
        phi1_gauge_relaxation_over_H_rad_frag=1.5e5,
        phi1_gauge_relaxation_over_H_total_frag=1.5e5 / sqrt(2.0),
        Delta_N_eff_1gen_frag=0.04270,
        Delta_N_eff_3gen_distributed_frag=0.08601,
        Delta_N_eff_3gen_full_FD_frag=0.09395,
        Delta_N_eff_3gen_full_FD_coh=0.06965,
        coherent_equilibrium_Phi1=dict(
            Radau=deepcopy(sol_ce), LSODA=deepcopy(sol_ce),
            z_initial=z_coh, initial_doublet_fraction=1.0, sin_delta=sin_can,
        ),
        coherent_empty_Phi1=dict(
            Radau=deepcopy(sol_cm), LSODA=deepcopy(sol_cm),
            z_initial=z_coh, initial_doublet_fraction=0.0, sin_delta=sin_can,
        ),
        fragmented_equilibrium_Phi1=dict(
            Radau=deepcopy(sol_fe), LSODA=deepcopy(sol_fe),
            z_initial=z_frag, initial_doublet_fraction=1.0, sin_delta=sin_can,
        ),
        fragmented_empty_Phi1=dict(
            Radau=deepcopy(sol_fm), LSODA=deepcopy(sol_fm),
            z_initial=z_frag, initial_doublet_fraction=0.0, sin_delta=sin_can,
        ),
        symmetry="Z3_lep",
        majorana_operator_charge_mod3=2,
        m_beta_beta=0,
    )

    masses = {"S": m_s, "D": m_d, "Q": m_q, "PQ_radial": m_pq, "Phi1": m_phi1, "Phi2": m_phi2}
    matching = {}
    for ch in GATE["wilson_channels"]:
        terms = [
            dict(
                field=f,
                mass_GeV=masses[f],
                shift=(0.0 if (ch == "c_hpsi" and f in ("Phi1", "Phi2")) else (1e-45 if f == "S" else 0.0)),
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
        "Phi1": m_phi1,
        "2D": m_d,
        "Phi2": m_phi2,
        "2Q": m_q,
        "PQ_radial": m_pq,
        "SMG": 3.29e15,
        "MU": m_u,
    }
    base_dimless = {
        "g_2": Q(12), "f_2": Q(0), "beta": Q(0), "g_3": Q(0),
        "c_R2F2": Q(0), "c_4psi": Q(1), "c_hpsi": Q(0), "c_hh": Q(0), "c_R2": Q(0),
    }

    def _build_scores(mult_mixed: int) -> list[dict]:
        rows = []
        for r, b, u in product(GATE["rungs"], GATE["wilson_bases"], GATE["units"]):
            sc = rung_scales[r]
            anchor = sc if r in ("SMG", "MU") else m_u
            integ = [{"field": f, "mass_GeV": mv} for f, mv in masses.items() if mv > sc]
            extra = {"c_hpsi": Q(mult_mixed, 10 ** 95)} if sc < m_s else None
            pl = _make_live_payload(sc, base_dimless, anchor, u, extra_phys=extra)
            res = gate_mod.evaluate_uv_vacuum(pl, bounds=bounds)
            rows.append(dict(
                rung=r,
                scale_GeV=sc,
                baseline=b,
                unit=u,
                status=AMD_STATUS_MAP[res["status"]],
                native_status=res["status"],
                coupled_margin=res["min_coupled_margin"],
                single_channel_margin=res["min_single_channel_margin"],
                coefficient_payload=pl,
                integrated_masses=integ,
            ))
        return rows

    ctrl_rows = []
    for c_name in GATE["controls"]:
        for u in GATE["units"]:
            m_ctl = GATE["MP_GeV"] / 2.0 if c_name == "M_eff" else 3.29e15
            var = dict(base_dimless)
            if c_name == "g_3":
                var["g_3"] = Q(10 ** 7)
            elif c_name == "coupled_wall":
                var["c_hpsi"] = Q(25_000_000)
            elif c_name == "missing_coefficient":
                del var["g_2"]
            pl = _make_live_payload(m_ctl, var, m_ctl, u)
            res = gate_mod.evaluate_uv_vacuum(pl, bounds=bounds)
            ctrl_rows.append(dict(
                control=c_name,
                unit=u,
                status=AMD_STATUS_MAP[res["status"]],
                native_status=res["status"],
                coefficient_payload=pl,
            ))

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
        live_scores=_build_scores(1),
        live_scores_2x=_build_scores(2),
        controls=ctrl_rows,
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


def test_unconditional_closure(evidence):
    res = reduce(evidence)
    assert res["verdict"] == FULL
    assert res["pillars"] == {"R1": True, "R2": True, "R3": True, "R4": True}
    assert res["box_pass_counts"] == {2: 125, 3: 343}
    assert res["degenerate_rQD1_pass_count"] == 0
    assert res["recomputed_oracle_max_err"] <= 1e-12


# =============================================================================
# ALL 4 STRONGER TRACK 7 TAMPER VECTORS MUST IMMEDIATELY FAIL CLOSED
# =============================================================================

def test_track7_tamper1_altered_amd_payload_with_stale_scores(evidence):
    # Attack 1a: Forge sub_S g_3 to 1e100 in 1x payload while leaving status=ADMISSIBLE
    ev1 = deepcopy(evidence)
    row = next(r for r in ev1["eft"]["live_scores"] if r["rung"] == "sub_S")
    row["coefficient_payload"]["g_3"] = "1e100"
    assert reduce(ev1)["verdict"] == INVALID

    # Attack 1b: Forge 2x payload c_hpsi to 1e20 while leaving status=ADMISSIBLE
    ev2 = deepcopy(evidence)
    row2 = next(r for r in ev2["eft"]["live_scores_2x"] if r["rung"] == "sub_S")
    row2["coefficient_payload"]["c_hpsi"] = "1e20"
    assert reduce(ev2)["verdict"] == INVALID

    # Attack 1c: Alter payload subtly so margin shifts while archived coupled_margin is stale
    ev3 = deepcopy(evidence)
    row3 = next(r for r in ev3["eft"]["live_scores"] if r["rung"] == "MU" and r["unit"] == "dimensionless_M")
    row3["coefficient_payload"]["g_2"] = "15"
    assert reduce(ev3)["verdict"] == INVALID


def test_track7_tamper2_zero_H_and_zero_dissipation_at_equality(evidence):
    # Attack 2a: Set H_eq and all open dissipation rates to 0 together in primary regime
    ev1 = deepcopy(evidence)
    rh = ev1["cosmology"]["reheating"]
    prim = rh["regimes"]["coupled_oscillating_condensate"]
    for k in ("H_at_Treh_GeV", "landau_damping_rate_at_Treh_GeV", "preheating_rate_at_Treh_GeV",
              "scattering_2to2_rate_at_Treh_GeV", "Gamma_total_eq_GeV"):
        rh[k] = 0.0
    for k in ("H_eq_GeV", "G_pre_eq_GeV", "G_LD_coherent_eq_GeV", "G_LD_broken_eq_GeV",
              "G_bulk_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV"):
        prim[k] = 0.0
    assert reduce(ev1)["verdict"] == INVALID

    # Attack 2b: Zero H_eq and rates in incoherent_fragmented regime
    ev2 = deepcopy(evidence)
    frag = ev2["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]
    for k in ("H_eq_GeV", "G_LD_broken_eq_GeV", "G_22_eq_GeV", "Gamma_total_eq_GeV", "rho_R_eq_GeV4", "rho_S_eq_GeV4"):
        frag[k] = 0.0
    assert reduce(ev2)["verdict"] == INVALID

    # Attack 2c: Zero only G_22 in coherent_cutoff_N2
    ev3 = deepcopy(evidence)
    ev3["cosmology"]["reheating"]["regimes"]["coherent_cutoff_N2"]["G_22_eq_GeV"] = 0.0
    assert reduce(ev3)["verdict"] == INVALID


def test_track7_tamper3_kinetic_embedded_phi1_state_differs_from_hash(evidence):
    # Exact Track 7 attack: mutate kinetics.phi1_state.y_nu1 while leaving phi1_state_sha256 unchanged
    ev1 = deepcopy(evidence)
    ev1["kinetics"]["phi1_state"]["y_nu1"] = 0.0
    assert reduce(ev1)["verdict"] == INVALID

    # Even if attacker also rehashes kinetics.phi1_state_sha256, it disagrees with rge.phi1_state
    ev2 = deepcopy(evidence)
    ev2["kinetics"]["phi1_state"]["y_u1"] = 0.02
    ev2["kinetics"]["phi1_state_sha256"] = canonical_digest(ev2["kinetics"]["phi1_state"])
    assert reduce(ev2)["verdict"] == INVALID

    # Mutate m2 in kinetics.phi1_state
    ev3 = deepcopy(evidence)
    ev3["kinetics"]["phi1_state"]["m2"] = 1.6e11
    assert reduce(ev3)["verdict"] == INVALID


def test_track7_tamper4_forged_oracle_residual_with_rehashed_digest(evidence):
    # Attack 4a: Exact Track 7 attack — replace oracle_max_err with 0.0 and rehash coverage digest
    ev1 = deepcopy(evidence)
    ev1["rge"]["two_loop_coverage_manifest"]["oracle_max_err"] = 0.0
    ev1["rge"]["two_loop_coverage_sha256"] = canonical_digest(ev1["rge"]["two_loop_coverage_manifest"])
    assert reduce(ev1)["verdict"] == INVALID

    # Attack 4b: Corrupt raw engine beta vector beyond tolerance and rehash digest
    ev2 = deepcopy(evidence)
    ev2["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"]["FULL_UV"]["engine_beta_2loop"][0] += 1e-6
    ev2["rge"]["two_loop_coverage_sha256"] = canonical_digest(ev2["rge"]["two_loop_coverage_manifest"])
    assert reduce(ev2)["verdict"] == INVALID

    # Attack 4c: Zero out raw oracle & engine vectors to forge 0.0 residual and rehash digest
    ev3 = deepcopy(evidence)
    for ph_rec in ev3["rge"]["two_loop_coverage_manifest"]["oracle_phase_vectors"].values():
        n = len(ph_rec["active_coupling_names"])
        ph_rec["engine_beta_1loop"] = [0.0] * n
        ph_rec["oracle_beta_1loop"] = [0.0] * n
        ph_rec["engine_beta_2loop"] = [0.0] * n
        ph_rec["oracle_beta_2loop"] = [0.0] * n
        ph_rec["closure_s1"] = 0.0
        ph_rec["closure_s2"] = 0.0
        ph_rec["reported_max_err"] = 0.0
    ev3["rge"]["two_loop_coverage_manifest"]["oracle_max_err"] = 0.0
    ev3["rge"]["two_loop_coverage_sha256"] = canonical_digest(ev3["rge"]["two_loop_coverage_manifest"])
    assert reduce(ev3)["verdict"] == INVALID


# =============================================================================
# PRIOR R3 TAMPER, COHERENCE-OBSTRUCTION, AND BOUNDARY TESTS
# =============================================================================

def test_fragmentation_below_MPhi1_obstructs_unconditional_closure(evidence):
    # Honest physics where incoherent_fragmented drops below M_Phi1 must return OBSTRUCTED
    p = evidence["parameters"]
    lhs = sqrt(4.0 * p["lambda_S"] * p["delta_lambda_H_reference"])
    cold_frag = _make_regime_record(
        1.5e8, 130.0, 130.0, p["M_S"], p["M_Phi1"], lhs,
        n_eq=15.0, t_max=1.5e8, g_pre=0.0, g_ld_coh=0.0, g_ld_brk=1.0e5, g_bulk=0.0,
    )
    evidence["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"] = cold_frag
    res = reduce(evidence)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R1"] is False
    assert res["pillars"]["R2"] is False
    assert res["diagnostics"]["thermal_phi1_unconditional"] is False
    assert res["diagnostics"]["reheating_regimes_above_MPhi1"]["incoherent_fragmented"] is False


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
    bad_portals = {k: 0.0 for k in GATE["quartic_portal_pairs"]}
    bad_portals["H_PQ"] = -0.07
    cert = check_five_field_copositivity([0.0143, 5e-7, 0.05, 0.05, 0.05], bad_portals)
    assert cert["copositive"] is False
    assert cert["sylvester_ok"] is False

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
    ev1 = deepcopy(evidence)
    t_vac = ev1["cosmology"]["reheating"]["T_reh_naive_vacuum_1to2_GeV"]
    p = ev1["parameters"]
    lhs = sqrt(4.0 * p["lambda_S"] * p["delta_lambda_H_reference"])
    bad_reg = _make_regime_record(
        t_vac, 180.75, 180.75, p["M_S"], p["M_Phi1"], lhs,
        n_eq=6.0, t_max=4.59e13, g_pre=1e3, g_ld_coh=1e7, g_ld_brk=0.0, g_bulk=50.0,
    )
    ev1["cosmology"]["reheating"]["regimes"]["coupled_oscillating_condensate"] = bad_reg
    ev1["cosmology"]["reheating"]["T_reh_GeV"] = t_vac
    ev1["cosmology"]["wall"]["T_reh"] = t_vac
    assert reduce(ev1)["verdict"] == INVALID

    ev2 = deepcopy(evidence)
    ev2["cosmology"]["reheating"]["regimes"]["coupled_oscillating_condensate"]["G_12_eq_GeV"] = 1e4
    assert reduce(ev2)["verdict"] == INVALID

    ev3 = deepcopy(evidence)
    ev3["cosmology"]["reheating"]["regimes"]["incoherent_fragmented"]["G_pre_eq_GeV"] = 10.0
    assert reduce(ev3)["verdict"] == INVALID


def test_rejects_mismatched_quark_flavor_labels_and_charm_top_leak(evidence):
    ev_lbl = deepcopy(evidence)
    ev_lbl["eft"]["phi_quark_yukawa_flavor"] = "top_gen3"
    assert reduce(ev_lbl)["verdict"] == INVALID

    ev_leak = deepcopy(evidence)
    for item in ev_leak["eft"]["matching"]["c_hpsi"]["mass_terms"]:
        if item["field"] == "Phi1":
            item["shift"] = 1.04e-100
    ev_leak["eft"]["matching"]["c_hpsi"]["shift"] += 1.04e-100
    assert reduce(ev_leak)["verdict"] == INVALID


def test_rejects_dual_phase_fitting_and_4way_planck_drift(evidence):
    ev_dual = deepcopy(evidence)
    ev_dual["kinetics"]["fragmented_empty_Phi1"]["sin_delta"] = 0.4700
    assert reduce(ev_dual)["verdict"] == INVALID

    # Exceeding 0.1 sigma (0.004e-10) in any of the 4 histories must obstruct R3
    ev_off = deepcopy(evidence)
    ev_off["kinetics"]["fragmented_empty_Phi1"]["Radau"]["eta_B"] = 6.05e-10
    ev_off["kinetics"]["fragmented_empty_Phi1"]["LSODA"]["eta_B"] = 6.05e-10
    res = reduce(ev_off)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R3"] is False


def test_rejects_3gen_neff_excess_or_bad_hubble_ratio(evidence):
    ev_n3 = deepcopy(evidence)
    ev_n3["kinetics"]["Delta_N_eff_3gen_full_FD_frag"] = 0.21
    res = reduce(ev_n3)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R3"] is False

    ev_h = deepcopy(evidence)
    ev_h["kinetics"]["phi1_gauge_relaxation_over_H_total_frag"] = ev_h["kinetics"]["phi1_gauge_relaxation_over_H_rad_frag"]
    assert reduce(ev_h)["verdict"] == INVALID


def test_rejects_overwritten_background_inflation_cutoff_and_missing_sub_S(evidence):
    ev_cut = deepcopy(evidence)
    ev_cut["cosmology"]["inflation"]["Lambda_uni_bg_GeV"] = ev_cut["cosmology"]["inflation"]["Lambda_uni_vac_GeV"]
    assert reduce(ev_cut)["verdict"] == INVALID

    ev_miss = deepcopy(evidence)
    ev_miss["eft"]["live_scores"] = [r for r in ev_miss["eft"]["live_scores"] if r["rung"] != "sub_S"]
    res = reduce(ev_miss)
    assert res["verdict"] == OBSTRUCTED
    assert res["pillars"]["R4"] is False


def test_mixed_order_or_wrong_unit_is_partial(evidence):
    ev_mix = deepcopy(evidence)
    ev_mix["rge"]["beta_orders"]["Phi_quartics"] = 1
    ev_mix["rge"]["two_loop_coverage_manifest"]["beta_orders"]["Phi_quartics"] = 1
    ev_mix["rge"]["two_loop_coverage_sha256"] = canonical_digest(ev_mix["rge"]["two_loop_coverage_manifest"])
    res = reduce(ev_mix)
    assert res["verdict"] == PARTIAL
    assert res["pillars"]["R1"] is False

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
