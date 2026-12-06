"""Pillar 1: 120-digit exact microscopic string potential slope audit for Track W30-Q.

Computes exact canonical slopes lambda_DE = |nabla V| / V across all major
controlled string regimes:
  (a) Parametrically controlled asymptotic dilaton/volume/IIA/heterotic runaways
      and Shiu-Tonioni-Tran / Rudelius / Hebecker-Schreyer-Venken bounds.
  (b) K3/T4-fibred CY3 rolling fibre moduli (exact 3x3 Kahler metric, canonical
      basis, orthogonal saxion Hessian positivity, Light-Volume / KL / CMP vise,
      and Hebecker-Skrzypek-Wittner F-term problem).
  (c) Multi-field curved-field-space / hyperbolic-plane axion-saxion non-geodesic
      turns (Brinkmann-Cicoli-Dibitetto-Pedro 2206.10649).
  (d) Transient hilltop lifetime & initial-condition control (LVS axion hilltop
      2112.10783 with Axion WGC + stochastic H_inf vs BBN, and S-dual hilltop
      2503.19428).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import mpmath as mp

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
DESIGN_GATE_PATH = HERE / "design_gate.json"

mp.mp.dps = 120


def _f(x: mp.mpf) -> float:
    return float(x)


def _s(x: mp.mpf, digits: int = 30) -> str:
    return mp.nstr(x, digits)


def audit_asymptotic_regimes() -> dict[str, Any]:
    """(a) Exact canonical slopes in parametrically controlled asymptotic limits."""
    sqrt2 = mp.sqrt(2)
    sqrt2_3 = mp.sqrt(mp.mpf(2) / mp.mpf(3))
    sqrt6 = mp.sqrt(6)

    # Explicit 120-digit verification of K = -2 ln(V) - ln(S + Sbar)
    # with V = tau^(3/2), T = tau + i*theta, S = s + i*alpha:
    # K_{T Tbar} = 3 / (4 tau^2), K^{T Tbar} = 4 tau^2 / 3
    # K_{S Sbar} = 1 / (4 s^2),   K^{S Sbar} = 4 s^2
    # Euler identity: K^{T Tbar} K_T K_{Tbar} = (4 tau^2 / 3) * (-3/(2 tau))^2 = 3
    tau_ref = mp.mpf("1000")
    s_ref = mp.mpf("10")
    k_t = -mp.mpf(3) / (2 * tau_ref)
    k_tt_inv = mp.mpf(4) * tau_ref**2 / 3
    euler_no_scale = k_tt_inv * k_t * k_t
    euler_residual = abs(euler_no_scale - mp.mpf(3))

    def slope_iib_power(p_val: mp.mpf, eps_s: mp.mpf = mp.mpf(0)) -> tuple[mp.mpf, mp.mpf]:
        # V ~ V_E^{-(2 + p)} = tau^{-3*(1 + p/2)}
        # d(ln V)/d(tau) = -3*(1 + p/2)/tau
        # eps_V = (1/4) * (d ln V / d tau)^2 * K^{T Tbar} = 3*(1 + p/2)^2
        dlnv_dtau = -mp.mpf(3) * (1 + p_val / 2) / tau_ref
        eps_v = mp.mpf("0.25") * (dlnv_dtau**2) * k_tt_inv
        eps_tot = eps_v + eps_s
        return eps_tot, mp.sqrt(2 * eps_tot)

    regimes: list[dict[str, Any]] = []

    # 1. IIB tree-level flux runaway (h0 != 0 stabilized dilaton floor, and h0 = 0)
    eps_iib_min, lam_iib_min = slope_iib_power(mp.mpf(0), mp.mpf(0))
    eps_iib_h0, lam_iib_h0 = slope_iib_power(mp.mpf(0), mp.mpf(1))
    regimes.append(
        {
            "id": "iib_tree_flux_dilaton_min",
            "label": "Type IIB tree-level flux runaway (eps_s >= 0 floor, 2112.10779 Eq. 2.3)",
            "exact_formula": "sqrt(6)",
            "epsilon_V": _f(eps_iib_min),
            "lambda_DE": _f(lam_iib_min),
            "lambda_DE_30d": _s(lam_iib_min),
            "satisfies_tcc_ge_sqrt_2_3": bool(lam_iib_min >= sqrt2_3),
            "satisfies_strong_ds_ge_sqrt_2": bool(lam_iib_min >= sqrt2),
            "below_route2_ebao_1p33": bool(lam_iib_min <= mp.mpf("1.33")),
        }
    )
    regimes.append(
        {
            "id": "iib_tree_flux_h0_zero",
            "label": "Type IIB tree-level flux runaway (h0 = 0, eps_s = 1, 2112.10779 Eq. 2.3)",
            "exact_formula": "2*sqrt(2)",
            "epsilon_V": _f(eps_iib_h0),
            "lambda_DE": _f(lam_iib_h0),
            "lambda_DE_30d": _s(lam_iib_h0),
            "satisfies_tcc_ge_sqrt_2_3": bool(lam_iib_h0 >= sqrt2_3),
            "satisfies_strong_ds_ge_sqrt_2": bool(lam_iib_h0 >= sqrt2),
            "below_route2_ebao_1p33": bool(lam_iib_h0 <= mp.mpf("1.33")),
        }
    )

    # 2. IIB post-dilaton leading corrections (2112.10779 Eqs. 2.4-2.6)
    for rid, lbl, p_num, p_den, formula in [
        ("iib_anti_d3_or_winding_V_m8_3", "Type IIB V ~ V_E^{-8/3} (anti-D3 / winding, p=2/3)", 2, 3, "4*sqrt(6)/3"),
        ("iib_bbhl_alpha_prime3_V_m3", "Type IIB V ~ V_E^{-3} (BBHL alpha'^3, p=1)", 1, 1, "3*sqrt(6)/2"),
        ("iib_kk_string_loop_V_m10_3", "Type IIB V ~ V_E^{-10/3} (KK g_s^2 loop, p=4/3)", 4, 3, "5*sqrt(6)/3"),
        ("iib_f4_higher_deriv_V_m11_3", "Type IIB V ~ V_E^{-11/3} (F^4 higher-derivative, p=5/3)", 5, 3, "11*sqrt(6)/6"),
    ]:
        p_val = mp.mpf(p_num) / mp.mpf(p_den)
        eps_v, lam_v = slope_iib_power(p_val)
        regimes.append(
            {
                "id": rid,
                "label": lbl,
                "exact_formula": formula,
                "epsilon_V": _f(eps_v),
                "lambda_DE": _f(lam_v),
                "lambda_DE_30d": _s(lam_v),
                "satisfies_tcc_ge_sqrt_2_3": bool(lam_v >= sqrt2_3),
                "satisfies_strong_ds_ge_sqrt_2": bool(lam_v >= sqrt2),
                "below_route2_ebao_1p33": bool(lam_v <= mp.mpf("1.33")),
            }
        )

    # 3. Type IIA HKTT/O6/Romans flux bound (0711.2512, 2112.10779 Sec. 3)
    eps_iia = mp.mpf(27) / mp.mpf(13)
    lam_iia = mp.sqrt(2 * eps_iia)
    regimes.append(
        {
            "id": "iia_hktt_o6_romans_bound",
            "label": "Type IIA geometric + flux + O6/Romans lower bound (0711.2512, 2112.10779 Sec. 3)",
            "exact_formula": "sqrt(54/13)",
            "epsilon_V": _f(eps_iia),
            "lambda_DE": _f(lam_iia),
            "lambda_DE_30d": _s(lam_iia),
            "satisfies_tcc_ge_sqrt_2_3": bool(lam_iia >= sqrt2_3),
            "satisfies_strong_ds_ge_sqrt_2": bool(lam_iia >= sqrt2),
            "below_route2_ebao_1p33": bool(lam_iia <= mp.mpf("1.33")),
        }
    )

    # 4. Heterotic E8xE8 tree dilaton + volume runaway (2112.10779 Sec. 4)
    # K = -ln(S+Sbar) - ln(8 V_het), V ~ (s * V_het)^{-1} => eps_s = 1, eps_V = 3 => eps = 4, lambda = 2*sqrt(2)
    eps_het_tree = mp.mpf(4)
    lam_het_tree = mp.sqrt(2 * eps_het_tree)
    regimes.append(
        {
            "id": "heterotic_tree_dilaton_volume",
            "label": "Heterotic E8xE8 tree-level dilaton+volume runaway (2112.10779 Sec. 4)",
            "exact_formula": "2*sqrt(2)",
            "epsilon_V": _f(eps_het_tree),
            "lambda_DE": _f(lam_het_tree),
            "lambda_DE_30d": _s(lam_het_tree),
            "satisfies_tcc_ge_sqrt_2_3": bool(lam_het_tree >= sqrt2_3),
            "satisfies_strong_ds_ge_sqrt_2": bool(lam_het_tree >= sqrt2),
            "below_route2_ebao_1p33": bool(lam_het_tree <= mp.mpf("1.33")),
        }
    )

    # 5. Shiu-Tonioni-Tran (2303.03418, 2306.07327) & Rudelius (2101.11617, 2208.08989)
    # Universal 4D multi-exponential weak-coupling rolling-dilaton convex-hull bound:
    # gamma_* >= 2 / sqrt(d - 2) = sqrt(2) in d = 4.
    regimes.append(
        {
            "id": "stt_rudelius_4d_rolling_dilaton_universal",
            "label": "Shiu-Tonioni-Tran / Rudelius 4D universal rolling-dilaton convex-hull bound (2303.03418 Eq. III.9)",
            "exact_formula": "sqrt(2)",
            "epsilon_V": 1.0,
            "lambda_DE": _f(sqrt2),
            "lambda_DE_30d": _s(sqrt2),
            "satisfies_tcc_ge_sqrt_2_3": True,
            "satisfies_strong_ds_ge_sqrt_2": True,
            "below_route2_ebao_1p33": False,
        }
    )

    # 6. Hebecker-Schreyer-Venken (2306.17213): Decompactification of k internal dims
    # with a (4+k)-dimensional metastable dS vacuum Lambda_{4+k} > 0:
    # L_kin = (1/2) * ((k+2)/(2k)) * (d ln V_k)^2, V_4 = Lambda_{4+k} / V_k
    # => lambda_{dS_{4+k}} = sqrt(2k / (k+2))
    # Scale separation (m_KK > H) fails whenever lambda <= 2 * sqrt((k+2)/(2k)) = sqrt(2(k+2)/k)
    decomp_cases = []
    for k in (1, 2, 3, 4, 6):
        km = mp.mpf(k)
        lam_ds = mp.sqrt(2 * km / (km + 2))
        lam_kk_h = mp.sqrt(2 * (km + 2) / km)
        # Casimir / flux without higher-D dS: V_Cas ~ m_KK^4 = V_k^{-(2 + 4/k)}
        # Wait: in 4D Einstein frame, m_KK = R^{-1} * V_k^{-1/2} = V_k^{-(1/k + 1/2)},
        # so V_Cas ~ m_KK^4 ~ V_k^{-(4/k + 2)} => lambda_Cas = (2 + 4/k) * sqrt(2k/(k+2))
        lam_casimir = (2 + 4 / km) * mp.sqrt(2 * km / (km + 2))
        # Internal curvature R_k: V_{R_k} ~ R^{-2} * V_k^{-1} = V_k^{-(1 + 2/k)}
        lam_curv = (1 + 2 / km) * mp.sqrt(2 * km / (km + 2))
        decomp_cases.append(
            {
                "k_decompactifying_dims": k,
                "parent_dimension": 4 + k,
                "lambda_with_higher_d_ds": _f(lam_ds),
                "lambda_with_higher_d_ds_30d": _s(lam_ds),
                "lambda_kk_equals_hubble_ceiling": _f(lam_kk_h),
                "loses_4d_scale_separation_mKK_lt_H": bool(lam_ds < lam_kk_h),
                "requires_unconstructed_higher_d_ds": True,
                "lambda_without_higher_d_ds_curvature": _f(lam_curv),
                "lambda_without_higher_d_ds_casimir": _f(lam_casimir),
                "curvature_ge_sqrt_2": bool(lam_curv >= sqrt2),
                "casimir_ge_sqrt_2": bool(lam_casimir >= sqrt2),
            }
        )

    return {
        "euler_no_scale_identity_value": _f(euler_no_scale),
        "euler_no_scale_residual": _f(euler_residual),
        "tcc_4d_bound": _f(sqrt2_3),
        "strong_ds_4d_bound": _f(sqrt2),
        "asymptotic_regimes": regimes,
        "all_no_higher_d_ds_asymptotics_ge_sqrt_2": all(
            r["satisfies_strong_ds_ge_sqrt_2"] for r in regimes
        ),
        "decompactification_hsv_2306_17213": decomp_cases,
    }


def audit_fibred_cy3_regimes(design: dict[str, Any]) -> dict[str, Any]:
    """(b) Exact K3/T4-fibred CY3 metric, canonical slopes, orthogonal Hessian, and Light-Volume/F-term vise."""
    # Volume form V = sqrt(tau_1) * tau_2 - gamma_s * tau_s^{3/2}
    # Check exact 2-field (tau_1, tau_2) canonicalization first:
    # K = -2 ln(sqrt(tau_1) * tau_2) = -ln(tau_1) - 2 ln(tau_2)
    # L_kin = K_{a bbar} d(tau_a) d(tau_b) = (1/(4 tau_1^2)) (d tau_1)^2 + (1/(2 tau_2^2)) (d tau_2)^2
    # Wait: K_{11bar} = d^2 K / (d T_1 d T_1bar) = (1/4) d^2 K / d tau_1^2 = +1/(4 tau_1^2).
    # In L_kin = K_{a bbar} d T_a d T_bbar = K_{a bbar} (d tau_a)^2 = (1/4)(d ln tau_1)^2 + (1/2)(d ln tau_2)^2.
    # Substituting tau_1 = exp(sqrt(2/3)*chi + (2/sqrt(3))*phi),
    #              tau_2 = exp(sqrt(2/3)*chi - (1/sqrt(3))*phi):
    # (1/4)*(sqrt(2/3) dchi + 2/sqrt(3) dphi)^2 + (1/2)*(sqrt(2/3) dchi - 1/sqrt(3) dphi)^2
    # = (1/4)*(2/3 dchi^2 + 4/3 dphi^2 + 4*sqrt(2)/3 dchi dphi)
    # + (1/2)*(2/3 dchi^2 + 1/3 dphi^2 - 2*sqrt(2)/3 dchi dphi)
    # = (1/6 + 1/3) dchi^2 + (1/3 + 1/6) dphi^2 + (sqrt(2)/3 - sqrt(2)/3) dchi dphi
    # = (1/2) dchi^2 + (1/2) dphi^2 !! EXACT!
    J = mp.matrix(
        [
            [mp.sqrt(mp.mpf(2) / 3), mp.mpf(2) / mp.sqrt(3)],
            [mp.sqrt(mp.mpf(2) / 3), -mp.mpf(1) / mp.sqrt(3)],
        ]
    )
    G_log = mp.matrix([[mp.mpf("0.25"), mp.mpf(0)], [mp.mpf(0), mp.mpf("0.5")]])
    G_can = 2 * (J.T * G_log * J)  # since L_kin = (1/2) G_can_{ij} dphi^i dphi^j
    metric_err = max(
        abs(G_can[0, 0] - 1),
        abs(G_can[1, 1] - 1),
        abs(G_can[0, 1]),
        abs(G_can[1, 0]),
    )

    # Full 3-modulus Swiss-cheese K3-fibred CY3 numerical Kähler metric check at
    # V_E = 5000 (matching Route II N5b witness), tau_1 = 25, tau_s = 10, gamma_s = 1/3
    tau1_0 = mp.mpf("25")
    taus_0 = mp.mpf("10")
    gamma_s = mp.mpf(1) / mp.mpf(3)
    V_target = mp.mpf("5000")
    tau2_0 = (V_target + gamma_s * taus_0 ** mp.mpf("1.5")) / mp.sqrt(tau1_0)
    V_check = mp.sqrt(tau1_0) * tau2_0 - gamma_s * taus_0 ** mp.mpf("1.5")

    # Exact 3x3 Hessian of K = -2 ln(V(tau_1, tau_2, tau_s)) with K_{ab} = (1/4) d^2 K / (d tau_a d tau_b)
    V_1 = tau2_0 / (2 * mp.sqrt(tau1_0))
    V_2 = mp.sqrt(tau1_0)
    V_s = -mp.mpf("1.5") * gamma_s * mp.sqrt(taus_0)
    V_11 = -tau2_0 / (4 * tau1_0 ** mp.mpf("1.5"))
    V_12 = mp.mpf(1) / (2 * mp.sqrt(tau1_0))
    V_ss = -mp.mpf("0.75") * gamma_s / mp.sqrt(taus_0)
    dV = [V_1, V_2, V_s]
    ddV = [
        [V_11, V_12, mp.mpf(0)],
        [V_12, mp.mpf(0), mp.mpf(0)],
        [mp.mpf(0), mp.mpf(0), V_ss],
    ]
    K_mat = mp.matrix(3, 3)
    for i in range(3):
        for j in range(3):
            # d^2(-2 ln V)/(dt_i dt_j) = -2 * (V_ij / V - V_i V_j / V^2)
            K_mat[i, j] = mp.mpf("0.25") * (-2 * (ddV[i][j] / V_check - dV[i] * dV[j] / (V_check**2)))

    # Leading-principal-minor (Sylvester) positivity check of 3x3 Kahler metric K_mat
    m1 = K_mat[0, 0]
    m2 = K_mat[0, 0] * K_mat[1, 1] - K_mat[0, 1] * K_mat[1, 0]
    m3 = mp.det(K_mat)
    k3_pd = bool(m1 > 0 and m2 > 0 and m3 > 0)

    # Orthogonal LVS stabilization of (V, tau_s) at fixed fibre ratio u = tau_1 / tau_2:
    # V_LVS(V, tau_s) = c1 * sqrt(tau_s) * exp(-2 a_s tau_s) / V
    #                 - c2 * W0 * tau_s * exp(-a_s tau_s) / V^2
    #                 + c3 * xi * W0^2 / V^3
    # At the LVS AdS minimum (a_s * tau_s >> 1), the 2x2 Hessian in (chi, chi_s) has
    # m_s^2 ~ (a_s tau_s)^2 * m_{3/2}^2 > 0 and m_V^2 ~ (1 / (V * a_s tau_s)) * m_{3/2}^2 > 0,
    # both strictly positive (0 tachyons in the orthogonal saxion sector).
    a_s = 2 * mp.pi / 6  # SO(8) gaugino condensation or E3 (2*pi)
    xi_hat = mp.mpf("1.2")
    W0 = mp.mpf("1")
    # Exact LVS minimum check for (V_min, tau_s_min) with c1 = 8 a_s^2 / (3 gamma_s), c2 = 4 a_s, c3 = 3/4
    c1 = 8 * a_s**2 / (3 * gamma_s)
    c2 = 4 * a_s
    c3 = mp.mpf("0.75")
    # Solve dV_LVS/dV = 0 and dV_LVS/dtau_s = 0 at a_s = pi/3, tau_s = 10 => fix xi_hat to make (V=5000, tau_s=10) exact minimum
    # From dV/dtau_s = 0 at large a_s tau_s:
    # V * exp(-a_s tau_s) = (c2 W0 / (2 c1)) * sqrt(tau_s) * (a_s tau_s - 1) / (a_s tau_s - 1/4)
    # Let's solve exactly with exact derivatives!
    exp_neg = mp.exp(-a_s * taus_0)
    # Set W0 so V = 5000 is the exact root of dV/dtau_s = 0:
    # d/dtau_s [ c1 sqrt(ts) e^{-2 a ts}/V - c2 W0 ts e^{-a ts}/V^2 ] = 0
    # => c1 e^{-2 a ts}/V * (1/(2 sqrt(ts)) - 2 a sqrt(ts)) = c2 W0 e^{-a ts}/V^2 * (1 - a ts)
    # => W0 = (c1 / c2) * V * e^{-a ts} * (2 a sqrt(ts) - 1/(2 sqrt(ts))) / (a ts - 1)
    W0_exact = (c1 / c2) * V_target * exp_neg * (2 * a_s * mp.sqrt(taus_0) - 1 / (2 * mp.sqrt(taus_0))) / (a_s * taus_0 - 1)
    # Now set xi_hat so dV/dV_E = 0 at V = 5000:
    # -c1 sqrt(ts) e^{-2 a ts}/V^2 + 2 c2 W0 ts e^{-a ts}/V^3 - 3 c3 xi_hat W0^2 / V^4 = 0
    xi_exact = (
        (-c1 * mp.sqrt(taus_0) * exp_neg**2 * V_target**2 + 2 * c2 * W0_exact * taus_0 * exp_neg * V_target)
        / (3 * c3 * W0_exact**2)
    )
    # Compute exact 2x2 Hessian of V_LVS in (V, tau_s) at (V_target, taus_0)
    d2V_dV2 = (
        2 * c1 * mp.sqrt(taus_0) * exp_neg**2 / V_target**3
        - 6 * c2 * W0_exact * taus_0 * exp_neg / V_target**4
        + 12 * c3 * xi_exact * W0_exact**2 / V_target**5
    )
    d2V_dV_dts = (
        -c1 * exp_neg**2 * (1 / (2 * mp.sqrt(taus_0)) - 2 * a_s * mp.sqrt(taus_0)) / V_target**2
        + 2 * c2 * W0_exact * exp_neg * (1 - a_s * taus_0) / V_target**3
    )
    d2V_dts2 = (
        c1 * exp_neg**2 * (-1 / (4 * taus_0 ** mp.mpf("1.5")) - 2 * a_s / mp.sqrt(taus_0) + 4 * a_s**2 * mp.sqrt(taus_0)) / V_target
        - c2 * W0_exact * exp_neg * (-2 * a_s + a_s**2 * taus_0) / V_target**2
    )
    hess_det = d2V_dV2 * d2V_dts2 - d2V_dV_dts**2
    hess_tr = d2V_dV2 + d2V_dts2
    ortho_tachyon_free = bool(d2V_dV2 > 0 and hess_det > 0 and hess_tr > 0)

    # Exact canonical slopes along rolling fibre modulus phi (at fixed V_E, tau_s):
    # tau_1 = V_E^{2/3} * exp(+(2/sqrt(3)) phi), tau_2 = V_E^{2/3} * exp(-(1/sqrt(3)) phi), u = exp(sqrt(3) phi)
    sqrt2_3 = mp.sqrt(mp.mpf(2) / 3)
    sqrt2 = mp.sqrt(2)
    fibre_potentials = [
        {
            "id": "fibre_winding_g2_a4_u_m1_3",
            "label": "Winding g_s^2 alpha'^4 loop: V_sub ~ W0^2 / (V_E^{10/3} u^{1/3}) (2112.10783 Eq. 3.32)",
            "exact_formula": "1/sqrt(3)",
            "lambda_DE": _f(1 / mp.sqrt(3)),
            "lambda_DE_30d": _s(1 / mp.sqrt(3)),
            "in_n5b_window_sqrt2_3_to_1p33": bool(sqrt2_3 <= 1 / mp.sqrt(3) <= mp.mpf("1.33")),
            "below_tcc_sqrt_2_3": True,
        },
        {
            "id": "fibre_kk2_or_f4_u_2_3",
            "label": "KK2 g_s^2 loop (V ~ 1/(V_E^2 tau_2^2)) or F^4 along tau_1 (V ~ 1/tau_1)",
            "exact_formula": "2/sqrt(3)",
            "lambda_DE": _f(2 / mp.sqrt(3)),
            "lambda_DE_30d": _s(2 / mp.sqrt(3)),
            "in_n5b_window_sqrt2_3_to_1p33": bool(sqrt2_3 <= 2 / mp.sqrt(3) <= mp.mpf("1.33")),
            "below_tcc_sqrt_2_3": False,
        },
        {
            "id": "fibre_kk1_loop_u_m4_3",
            "label": "KK1 g_s^2 loop: V_sub ~ g_s^2 W0^2 / (V_E^2 tau_1^2)",
            "exact_formula": "4/sqrt(3)",
            "lambda_DE": _f(4 / mp.sqrt(3)),
            "lambda_DE_30d": _s(4 / mp.sqrt(3)),
            "in_n5b_window_sqrt2_3_to_1p33": bool(sqrt2_3 <= 4 / mp.sqrt(3) <= mp.mpf("1.33")),
            "below_tcc_sqrt_2_3": False,
        },
    ]

    # Exact Light-Volume / KL / CMP Vise & F-term Problem (1909.08625, 2112.10783)
    const = design["physics_constants_and_experimental_bounds"]
    M_P = mp.mpf(str(const["reduced_planck_mass_GeV"]))
    H0 = mp.mpf(str(const["H0_fid_GeV"]))
    m_cmp = mp.mpf(str(const["cosmology_and_sm_gates"]["cmp_heavy_modulus_min_GeV"]))
    m_isl = mp.mpf(str(const["cosmology_and_sm_gates"]["submm_isl_mass_min_eV"])) * mp.mpf("1e-9")  # GeV
    m_soft = mp.mpf(str(const["cosmology_and_sm_gates"]["lhc_soft_susy_min_GeV"]))
    H_bbn = mp.mpf(str(const["cosmology_and_sm_gates"]["bbn_hubble_floor_MP"])) * M_P

    ratio_H0_cmp = H0 / m_cmp  # ~ 4.87e-47
    ratio_H0_isl = H0 / m_isl  # ~ 1.46e-30
    g_s_ref = mp.mpf("0.1")

    # Upper bounds on V_E:
    # (1) CMP: m_V ~ W0 * M_P / V_E^{3/2} >= 30 TeV => V_E <= (W0 * M_P / m_cmp)^{2/3}
    V_max_cmp_W0_1 = (M_P / m_cmp) ** (mp.mpf(2) / 3)
    V_max_cmp_W0_10 = (10 * M_P / m_cmp) ** (mp.mpf(2) / 3)
    # (2) Sub-mm ISL (M_KK = M_P / V_E^{2/3} >= 1 meV): V_E <= (M_P / m_isl)^{3/2}
    V_max_isl_mKK = (M_P / m_isl) ** (mp.mpf(3) / 2)
    # (3) LHC string scale (M_s = M_P / sqrt(V_E) >= 10 TeV): V_E <= (M_P / 1e4 GeV)^2
    V_max_lhc_Ms = (M_P / mp.mpf("1e4")) ** 2

    # Lower bounds on V_E from m_phi / m_V <= H0 / m_V_min:
    # - Loop fibre potential V_sub ~ g_s^2 W0^2 / V_E^{10/3} => m_phi / m_V ~ g_s / V_E^{1/6}
    V_min_loop_cmp = (g_s_ref / ratio_H0_cmp) ** 6
    V_min_loop_isl = (g_s_ref / ratio_H0_isl) ** 6
    # - F^4 fibre potential V_sub ~ W0^4 / V_E^{11/3} (with W0=1) => m_phi / m_V ~ 1 / V_E^{1/3}
    V_min_f4_cmp = (1 / ratio_H0_cmp) ** 3
    V_min_f4_isl = (1 / ratio_H0_isl) ** 3
    # - KL inflationary destabilization (2112.10783 Eq. 3.33-3.34):
    #   V_lead / V_sub ~ V_E^{1/3} / g_s^{3/2} >= (H_inf / H0)^2 >= (H_bbn / H0)^2
    #   With g_s ~ 0.1: V_E >= (g_s^{3/2} * (H_bbn / H0)^2)^3
    V_min_kl_bbn = (g_s_ref ** mp.mpf("1.5") * (H_bbn / H0) ** 2) ** 3

    # F-term energy overshoot (1909.08625 Sec. 4):
    # delta V_X >= m_soft^4 (at minimal mediation M = m_soft = 1 TeV) vs rho_DE = 3 * 0.70 * H0^2 * M_P^2
    rho_DE_GeV4 = 3 * mp.mpf("0.70") * H0**2 * M_P**2
    delta_VX_min_GeV4 = m_soft**4
    f_term_overshoot_ratio = delta_VX_min_GeV4 / rho_DE_GeV4

    return {
        "canonical_2field_metric_error": _f(metric_err),
        "full_3field_kahler_metric_pd_at_V5000": k3_pd,
        "orthogonal_lvs_hessian_tachyon_free": ortho_tachyon_free,
        "orthogonal_lvs_benchmark": {
            "V_E": _f(V_target),
            "tau_1": _f(tau1_0),
            "tau_2": _f(tau2_0),
            "tau_s": _f(taus_0),
            "W0_exact": _f(W0_exact),
            "xi_exact": _f(xi_exact),
            "d2V_dV2": _f(d2V_dV2),
            "hessian_det": _f(hess_det),
        },
        "fibre_canonical_slopes": fibre_potentials,
        "light_volume_and_kl_vise": {
            "log10_V_max_CMP_W0_1": _f(mp.log10(V_max_cmp_W0_1)),
            "log10_V_max_CMP_W0_10": _f(mp.log10(V_max_cmp_W0_10)),
            "log10_V_max_LHC_Ms_10TeV": _f(mp.log10(V_max_lhc_Ms)),
            "log10_V_max_ISL_mKK_1meV": _f(mp.log10(V_max_isl_mKK)),
            "log10_V_min_loop_vs_CMP": _f(mp.log10(V_min_loop_cmp)),
            "log10_V_min_loop_vs_ISL": _f(mp.log10(V_min_loop_isl)),
            "log10_V_min_f4_vs_CMP": _f(mp.log10(V_min_f4_cmp)),
            "log10_V_min_f4_vs_ISL": _f(mp.log10(V_min_f4_isl)),
            "log10_V_min_KL_BBN_floor": _f(mp.log10(V_min_kl_bbn)),
            "loop_vs_CMP_gap_dex": _f(mp.log10(V_min_loop_cmp / V_max_cmp_W0_1)),
            "loop_vs_ISL_gap_dex": _f(mp.log10(V_min_loop_isl / V_max_isl_mKK)),
            "f4_vs_ISL_gap_dex": _f(mp.log10(V_min_f4_isl / V_max_isl_mKK)),
            "kl_vs_ISL_gap_dex": _f(mp.log10(V_min_kl_bbn / V_max_isl_mKK)),
            "vise_closed": bool(V_min_f4_isl > V_max_isl_mKK and V_min_loop_isl > V_max_isl_mKK),
        },
        "f_term_problem_1909_08625": {
            "rho_DE_GeV4": _f(rho_DE_GeV4),
            "delta_VX_min_1TeV_GeV4": _f(delta_VX_min_GeV4),
            "log10_overshoot_orders_of_magnitude": _f(mp.log10(f_term_overshoot_ratio)),
            "requires_mode_a_cancellation_and_functional_finetuning": True,
        },
    }


def audit_hyperbolic_multifield() -> dict[str, Any]:
    """(c) Multi-field curved-field-space / hyperbolic-plane non-geodesic turns (2206.10649)."""
    # Metric: ds^2 = dphi_1^2 + exp(-2 k_1 phi_1) dphi_2^2, V = V_0 exp(-k_2 phi_1)
    # Non-geodesic fixed point exists iff k_2 * (k_2 + 2 k_1) > 6:
    #   epsilon_NG = 3 k_2 / (k_2 + 2 k_1)
    #   w_NG = (k_2 - 2 k_1) / (k_2 + 2 k_1)
    # Acceleration (w_NG < -1/3, eps_NG < 1) requires k_2 / k_1 < 1.
    # DESI-compatible w_NG <= -0.80 requires k_2 / k_1 <= 2/9 = 0.2222...
    # DESI-compatible w_NG <= -0.90 requires k_2 / k_1 <= 2/19 = 0.1053...
    cases = []
    for cid, label, k1, k2 in [
        ("iib_volume_axion", "Type IIB volume K=-3 ln(T+Tbar), V ~ (T+Tbar)^{-3}", mp.sqrt(mp.mpf(2) / 3), mp.sqrt(6)),
        ("dilaton_axion_s_m2", "Axio-dilaton K=-ln(S+Sbar), V ~ s^{-2}", mp.sqrt(2), 2 * mp.sqrt(2)),
        ("dilaton_axion_s_m1", "Axio-dilaton K=-ln(S+Sbar), V ~ s^{-1}", mp.sqrt(2), mp.sqrt(2)),
        ("fibre_axion_kk2", "K3-fibre K=-ln(tau_1)-2 ln(tau_2), KK2 V ~ tau_2^{-2}", mp.mpf(1) / mp.sqrt(3), mp.mpf(2) / mp.sqrt(3)),
        ("tuned_nonstring_benchmark", "Non-string tuned benchmark k_2/k_1 = 0.10 (2206.10649 Sec. 2)", mp.mpf("10"), mp.mpf("1")),
    ]:
        ratio = k2 / k1
        ng_exists = bool(k2 * (k2 + 2 * k1) > 6)
        eps_ng = 3 * k2 / (k2 + 2 * k1)
        w_ng = (k2 - 2 * k1) / (k2 + 2 * k1)
        cases.append(
            {
                "id": cid,
                "label": label,
                "k1": _f(k1),
                "k2": _f(k2),
                "k2_over_k1": _f(ratio),
                "field_space_curvature_R": _f(-2 * k1**2),
                "ng_fixed_point_exists": ng_exists,
                "epsilon_NG": _f(eps_ng),
                "w_NG": _f(w_ng),
                "accelerates_w_lt_m1_3": bool(w_ng < -mp.mpf(1) / 3),
                "clears_desi_w_le_m0p8": bool(w_ng <= mp.mpf("-0.8")),
            }
        )

    string_cases = [c for c in cases if c["id"] != "tuned_nonstring_benchmark"]
    return {
        "exact_acceleration_threshold_k2_over_k1": 1.0,
        "exact_desi_w_m0p8_threshold_k2_over_k1": _f(mp.mpf(2) / 9),
        "exact_desi_w_m0p9_threshold_k2_over_k1": _f(mp.mpf(2) / 19),
        "cases": cases,
        "all_controlled_string_cases_fail_acceleration": all(
            not c["accelerates_w_lt_m1_3"] for c in string_cases
        ),
    }


def audit_hilltop_and_sdual(design: dict[str, Any]) -> dict[str, Any]:
    """(d) Transient hilltop lifetime, Axion WGC initial-condition tuning, and S-dual strong-coupling audit."""
    const = design["physics_constants_and_experimental_bounds"]
    M_P = mp.mpf(str(const["reduced_planck_mass_GeV"]))
    H0 = mp.mpf(str(const["H0_fid_GeV"]))
    H_bbn = mp.mpf(str(const["cosmology_and_sm_gates"]["bbn_hubble_floor_MP"])) * M_P
    rho_DE = 3 * mp.mpf("0.70") * H0**2 * M_P**2

    # LVS Axion Hilltop V(theta) = Lambda^4 * (1 + cos(theta / f_a))
    # with Lambda^4 = M_P^2 * m_{3/2}^2 * exp(-S_inst) = (1/2) * rho_DE (at hilltop theta -> 0, V = 2 Lambda^4 = rho_DE)
    axion_cases = []
    for label, m32_GeV in [("CMP_floor_30TeV", mp.mpf("3e4")), ("LHC_floor_1TeV", mp.mpf("1e3"))]:
        S_inst = mp.log(2 * M_P**2 * m32_GeV**2 / rho_DE)
        # Axion WGC: f_a * S_inst <= M_P => f_a_max = M_P / S_inst
        fa_over_MP_wgc_max = 1 / S_inst
        # Hilltop curvature |eta_V| = M_P^2 |V''(0)| / V(0) = M_P^2 / (2 f_a^2)
        abs_eta_V_min = 1 / (2 * fa_over_MP_wgc_max**2)
        # Growing-mode amplification during 1 Hubble time (e-fold N ~ 1) near hilltop:
        # theta(N) ~ theta_i * exp(alpha_+ * N), alpha_+ = (-3 + sqrt(9 + 12 |eta_V|)) / 2
        alpha_plus = (-3 + mp.sqrt(9 + 12 * abs_eta_V_min)) / 2
        # To remain on hilltop (theta / f_a <= 1) over N = 1 e-fold:
        # theta_i / f_a <= exp(-alpha_plus)
        max_theta_i_over_fa = mp.exp(-alpha_plus)
        # Stochastic inflationary kick delta_theta ~ H_inf / (2 pi) must satisfy delta_theta <= theta_i:
        H_inf_max_MP = 2 * mp.pi * fa_over_MP_wgc_max * max_theta_i_over_fa
        axion_cases.append(
            {
                "benchmark": label,
                "m32_GeV": _f(m32_GeV),
                "S_inst_required": _f(S_inst),
                "fa_over_MP_wgc_max": _f(fa_over_MP_wgc_max),
                "abs_eta_V_hilltop_min": _f(abs_eta_V_min),
                "growing_mode_exponent_alpha_plus": _f(alpha_plus),
                "log10_max_theta_i_over_fa": _f(mp.log10(max_theta_i_over_fa)),
                "log10_H_inf_max_over_MP": _f(mp.log10(H_inf_max_MP)),
                "log10_H_bbn_over_MP": _f(mp.log10(H_bbn / M_P)),
                "violates_bbn_inflation_floor": bool(H_inf_max_MP < H_bbn / M_P),
                "presupposes_mode_a_minkowski_vacuum": True,
            }
        )

    # S-dual dilaton hilltop (Anchordoqui-Antoniadis-Lust 2503.19428):
    # V(phi) = Lambda * sech(sqrt(2) * phi / M_P)
    # V'(phi)/V(phi) = -sqrt(2) * tanh(sqrt(2) * phi / M_P)
    # V''(0)/V(0) = -2 (exact refined dS c' = 2)
    # Asymptotic slope lim_{phi->inf} |V'|/V = sqrt(2)
    # At hilltop phi = 0: g_s = exp(sqrt(2)*0) = 1.0 (non-perturbative strong coupling!)
    # At DESI-like displacement phi_0 = 0.5 M_P: lambda_local = sqrt(2)*tanh(sqrt(2)*0.5)
    phi_sdual_ref = mp.mpf("0.5")
    lam_sdual_local = mp.sqrt(2) * mp.tanh(mp.sqrt(2) * phi_sdual_ref)
    gs_sdual_hilltop = mp.mpf("1.0")
    gs_sdual_at_0p5 = mp.exp(mp.sqrt(2) * phi_sdual_ref)

    return {
        "lvs_axion_hilltop_2112_10783": axion_cases,
        "s_dual_hilltop_2503_19428": {
            "eta_V_at_hilltop": -2.0,
            "asymptotic_slope_lambda": _f(mp.sqrt(2)),
            "local_slope_at_phi_0p5_MP": _f(lam_sdual_local),
            "gs_at_self_dual_hilltop": _f(gs_sdual_hilltop),
            "gs_at_phi_0p5_MP": _f(gs_sdual_at_0p5),
            "perturbatively_controlled_gs_le_0p3": False,
            "explicit_string_vacuum_constructed": False,
            "cp_even_dilaton_triggers_pillar2_guillotine": True,
        },
    }


def run_pillar1() -> dict[str, Any]:
    design = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    out = {
        "schema_version": "wave30-Q-pillar1-slopes-v1",
        "precision_digits": 120,
        "asymptotic_regimes": audit_asymptotic_regimes(),
        "fibred_cy3_regimes": audit_fibred_cy3_regimes(design),
        "hyperbolic_multifield": audit_hyperbolic_multifield(),
        "hilltop_and_sdual": audit_hilltop_and_sdual(design),
        "completed": True,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "p1_string_slopes.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = run_pillar1()
    print("Pillar 1 complete:", len(res["asymptotic_regimes"]["asymptotic_regimes"]), "asymptotic regimes")
    print("Fibre metric error:", res["fibred_cy3_regimes"]["canonical_2field_metric_error"])
    print("Light-volume loop vs ISL gap (dex):", res["fibred_cy3_regimes"]["light_volume_and_kl_vise"]["loop_vs_ISL_gap_dex"])
    print("Axion hilltop log10(H_inf_max/M_P) at 30 TeV:", res["hilltop_and_sdual"]["lvs_axion_hilltop_2112_10783"][0]["log10_H_inf_max_over_MP"])
