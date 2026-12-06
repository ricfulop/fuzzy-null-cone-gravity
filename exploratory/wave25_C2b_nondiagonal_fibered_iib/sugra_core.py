"""Primary arbitrary-precision N=1 SUGRA engine for Wave 25 C2b (Non-Diagonal Fibered IIB).

Implements exact full N=1 supergravity scalar potentials (no large-volume truncation of K^{IJ}),
exact 2*h11 x 2*h11 saxion+axion Hessians, and exact control/stretch diagnostics for:
  - T1a: Decoupled K3-fibered LVS V = lambda_f * tau_2 * sqrt(tau_1) - d * tau_s^(3/2)
  - T1b: Coupled non-diagonal intersecting-divisor LVS V = t1*t2^2 - (3/2)*ts^3 + eps*t2*ts^2
  - T2a: Perturbative LVS (pLVS) 1-loop / BBHL dominance ratio in exact & leading SUGRA
  - T3:  Polytope 249 (LS22 S1-S9, BCLS24 M1-M8) + magnetized-divisor NP axion lifting
  - T4:  Non-diagonal K3-fibered KKLT / racetrack on Polytope 249, P4_{1,1,2,2,6}[12], P4_{1,1,2,2,2}[8]

Conventions match LS22 (arXiv:2203.03362), CCQ08 (arXiv:0805.1029), and X23G (commit 1b3520a).
"""

from __future__ import annotations

from fractions import Fraction as Q
import math
from typing import Any

import mpmath as mp


def xi_of(chi_hat: int | Q | float) -> mp.mpf:
    return -mp.mpf(str(chi_hat)) * mp.zeta(3) / (2 * (2 * mp.pi) ** 3)


def eta_of(chi_hat: int | Q | float) -> mp.mpf:
    """LS22 Eq. (2.8): eta = +chi*zeta(2) / (2*(2*pi)^3) = -sigma, so xi/eta = -zeta(3)/zeta(2)."""
    return mp.mpf(str(chi_hat)) * mp.zeta(2) / (2 * (2 * mp.pi) ** 3)


def d_of(kappa_sss: int | Q | float) -> mp.mpf:
    return mp.sqrt(mp.mpf(2) / mp.mpf(str(kappa_sss))) / 3


def u_leading_diag(chi_hat: int | Q | float, kappa_sss: int | Q | float, n_holes: int = 1) -> mp.mpf:
    xi = xi_of(chi_hat)
    return (xi / (2 * n_holes * d_of(kappa_sss))) ** (mp.mpf(2) / 3)


def _real_eigenvalues(M: mp.matrix) -> list[mp.mpf]:
    """Eigenvalues of a real symmetric mpmath matrix, sorted ascending."""
    eigs = mp.eigsy(M, eigvals_only=True)
    return sorted([mp.re(e) for e in eigs])


def _canonical_masses_m2L2(H_full: mp.matrix, K_metric_tau: mp.matrix, V0: mp.mpf) -> list[mp.mpf]:
    """Compute canonical m^2 * L_AdS^2 eigenvalues at an AdS critical point (V0 < 0).

    Kinetic term for real fields (tau_i, c_i) with T_i = tau_i + i c_i:
      L_kin = -K_{i jbar} (d tau_i d tau_j + d c_i d c_j) = -(1/2) (2 K_{i jbar}) (d phi^A d phi^B)
    Wait: in standard N=1 SUGRA (M_P = 1), L_kin = -K_{i jbar} d T^i d Tbar^j
      = -(1/2) G_{AB} d phi^A d phi^B  with  G_tau = G_c = 2 K_{i jbar} = (1/2) d^2 K / (d tau_i d tau_j).
    Mass-squared matrix is M^2 = G^{-1} H_full, and in AdS_4 with V0 = -3 / L_AdS^2:
      L_AdS^2 = -3 / V0, so m^2 L_AdS^2 = (-3 / V0) * eig(G^{-1} H_full).
    BF bound in AdS_4 is m^2 L_AdS^2 >= -9/4 = -2.25.
    """
    n = K_metric_tau.rows
    G = mp.zeros(2 * n, 2 * n)
    for i in range(n):
        for j in range(n):
            G[i, j] = 2 * K_metric_tau[i, j]
            G[n + i, n + j] = 2 * K_metric_tau[i, j]
    # Symmetrize via Cholesky G = L L^T -> M_sym = L^{-1} H L^{-T}
    L = mp.cholesky(G)
    Linv = L ** -1
    Msym = Linv * H_full * Linv.T
    Msym = (Msym + Msym.T) / 2
    scale = -mp.mpf(3) / V0
    return sorted([scale * e for e in _real_eigenvalues(Msym)])


# ---------------------------------------------------------------------------
# General exact N=1 SUGRA evaluator for K = -2 ln(Y(tau)) + K_0, W = W0 + sum A_i exp(-a_i T_i)
# ---------------------------------------------------------------------------

def sugra_vf_exact(
    tau: list[mp.mpf],
    axion: list[mp.mpf],
    Y_func,
    W0: mp.mpf,
    A_vec: list[mp.mpf],
    a_vec: list[mp.mpf],
    prefactor: mp.mpf = mp.mpf(1),
) -> tuple[mp.mpf, mp.matrix, list[mp.mpc]]:
    """Exact full N=1 SUGRA F-term potential V_F, K_{i jbar}, and D_i W.

    Here T_i = tau_i + i c_i, so d/dT_i = (1/2)(d/dtau_i - i d/dc_i).
    Since K = -2 ln Y(tau) depends only on tau_i:
      K_i = dK/dT_i = (1/2) dK/dtau_i = -Y_i / Y
      K_{i jbar} = (1/4) d^2K/(dtau_i dtau_j) = (1/2) (Y_i Y_j / Y^2 - Y_{ij} / Y)
    Returns (V_F, K_{i jbar}, D_W_list).
    """
    n = len(tau)
    Y, gY, HY = Y_func(tau)
    if Y <= 0:
        raise ValueError("Non-positive corrected volume Y")

    K_i = [-gY[i] / Y for i in range(n)]
    K_mat = mp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            K_mat[i, j] = (gY[i] * gY[j] / (Y * Y) - HY[i, j] / Y) / 2

    K_inv = K_mat ** -1

    W = mp.mpc(W0)
    dW = [mp.mpc(0) for _ in range(n)]
    for i in range(n):
        if A_vec[i] != 0 and a_vec[i] != 0:
            term = A_vec[i] * mp.exp(-a_vec[i] * mp.mpc(tau[i], axion[i]))
            W += term
            dW[i] = -a_vec[i] * term

    DW = [dW[i] + K_i[i] * W for i in range(n)]
    quad = mp.mpf(0)
    for i in range(n):
        for j in range(n):
            quad += mp.re(K_inv[i, j] * DW[i] * mp.conj(DW[j]))

    VF = prefactor * (quad - 3 * abs(W) ** 2) / (Y * Y)
    return VF, K_mat, DW


def numeric_hessian_mp(f, x: list[mp.mpf], h: mp.mpf) -> mp.matrix:
    """Central second-order finite-difference Hessian in arbitrary-precision mpmath."""
    d = len(x)
    H = mp.zeros(d, d)
    f0 = f(x)
    for i in range(d):
        xp = list(x)
        xm = list(x)
        xp[i] += h
        xm[i] -= h
        H[i, i] = (f(xp) - 2 * f0 + f(xm)) / (h * h)
        for j in range(i + 1, d):
            xpp = list(x); xpp[i] += h; xpp[j] += h
            xpm = list(x); xpm[i] += h; xpm[j] -= h
            xmp = list(x); xmp[i] -= h; xmp[j] += h
            xmm = list(x); xmm[i] -= h; xmm[j] -= h
            val = (f(xpp) - f(xpm) - f(xmp) + f(xmm)) / (4 * h * h)
            H[i, j] = H[j, i] = val
    return H


# ---------------------------------------------------------------------------
# T1: Decoupled K3-fibered LVS inheritance & Coupled intersecting-divisor LVS
# ---------------------------------------------------------------------------

def y_fibred_lvs(tau: list[mp.mpf], lam_f: mp.mpf, d_s: mp.mpf, xi_hat: mp.mpf):
    """V = lam_f * tau_2 * sqrt(tau_1) - d_s * tau_s^(3/2), Y = V + xi_hat/2."""
    t1, t2, ts = tau
    s1 = mp.sqrt(t1)
    ss = mp.sqrt(ts)
    V = lam_f * t2 * s1 - d_s * ts * ss
    Y = V + xi_hat / 2
    g = [
        mp.mpf("0.5") * lam_f * t2 / s1,
        lam_f * s1,
        -mp.mpf("1.5") * d_s * ss,
    ]
    H = mp.zeros(3, 3)
    H[0, 0] = -mp.mpf("0.25") * lam_f * t2 / (t1 * s1)
    H[0, 1] = H[1, 0] = mp.mpf("0.5") * lam_f / s1
    H[2, 2] = -mp.mpf("0.75") * d_s / ss
    return Y, g, H


def run_t1_fibred_lvs() -> dict[str, Any]:
    """Verify exact 3-modulus decoupled K3-fibered LVS equals 2-modulus diagonal LVS,
    and test coupled non-diagonal intersecting-divisor LVS V = t1*t2^2 - (3/2)*ts^3 + eps*t2*ts^2.
    """
    mp.mp.dps = 80
    cases = [
        {"id": "poly249_scale_p2_hole", "chi_hat": -224, "kappa_sss": 9, "g_s": Q(1, 10), "a_s": 2 * mp.pi},
        {"id": "x23g_appA_control", "chi_hat": -420, "kappa_sss": 9, "g_s": Q(1, 10), "a_s": 2 * mp.pi},
        {"id": "dp5_scale_chi224", "chi_hat": -224, "kappa_sss": 4, "g_s": Q(1, 10), "a_s": 2 * mp.pi},
    ]
    decoupled_results = []
    for cfg in cases:
        g_s = mp.mpf(str(cfg["g_s"]))
        xi = xi_of(cfg["chi_hat"])
        xi_hat = xi / (g_s ** mp.mpf("1.5"))
        d_s = d_of(cfg["kappa_sss"])
        u_lead = u_leading_diag(cfg["chi_hat"], cfg["kappa_sss"], 1)
        a_s = cfg["a_s"]
        W0 = mp.mpf(10)
        A_s = mp.mpf(1)
        lam_f = mp.mpf("0.5")

        # Initial guess from leading LVS
        ts0 = u_lead / g_s + 1 / (3 * a_s)
        V0 = 3 * d_s * mp.sqrt(ts0) * W0 / (4 * a_s * A_s) * mp.exp(a_s * ts0)
        # Set precision high enough for V0^2 no-scale cancellation
        mp.mp.dps = max(80, int(2.5 * float(mp.log10(V0))) + 50)
        g_s = mp.mpf(str(cfg["g_s"]))
        xi = xi_of(cfg["chi_hat"])
        xi_hat = xi / (g_s ** mp.mpf("1.5"))
        d_s = d_of(cfg["kappa_sss"])
        a_s = 2 * mp.pi
        W0 = mp.mpf(10)
        A_s = mp.mpf(1)
        lam_f = mp.mpf("0.5")

        # Fix fiber modulus tau_1 at two very different values (100 and 10000) to prove
        # exact independence of (V, tau_s) from the non-diagonal K3 fiber ratio!
        fiber_checks = []
        for tau1_fixed in (mp.mpf(100), mp.mpf(10000)):
            def eval_2d(lnV: mp.mpf, ts: mp.mpf) -> mp.mpf:
                V_cur = mp.exp(lnV)
                t2 = (V_cur + d_s * ts ** mp.mpf("1.5")) / (lam_f * mp.sqrt(tau1_fixed))
                vf, _, _ = sugra_vf_exact(
                    [tau1_fixed, t2, ts],
                    [mp.mpf(0), mp.mpf(0), mp.mpf(0)],
                    lambda t: y_fibred_lvs(t, lam_f, d_s, xi_hat),
                    W0,
                    [mp.mpf(0), mp.mpf(0), -A_s],
                    [mp.mpf(0), mp.mpf(0), a_s],
                )
                return vf

            # Newton solve on (ln V, tau_s)
            x = [mp.log(V0), ts0]
            h_step = mp.mpf("1e-18")
            for _ in range(30):
                f0 = eval_2d(x[0], x[1])
                g0 = (eval_2d(x[0] + h_step, x[1]) - eval_2d(x[0] - h_step, x[1])) / (2 * h_step)
                g1 = (eval_2d(x[0], x[1] + h_step) - eval_2d(x[0], x[1] - h_step)) / (2 * h_step)
                H = numeric_hessian_mp(lambda v: eval_2d(v[0], v[1]), x, h_step)
                step = H ** -1 * mp.matrix([g0, g1])
                x = [x[0] - step[0], x[1] - step[1]]
                if max(abs(step[0]), abs(step[1])) < mp.mpf("1e-22"):
                    break
            V_min = mp.exp(x[0])
            ts_min = x[1]
            u_exact = g_s * ts_min
            t2_min = (V_min + d_s * ts_min ** mp.mpf("1.5")) / (lam_f * mp.sqrt(tau1_fixed))
            vf_min, _, _ = sugra_vf_exact(
                [tau1_fixed, t2_min, ts_min],
                [mp.mpf(0), mp.mpf(0), mp.mpf(0)],
                lambda t: y_fibred_lvs(t, lam_f, d_s, xi_hat),
                W0,
                [mp.mpf(0), mp.mpf(0), -A_s],
                [mp.mpf(0), mp.mpf(0), a_s],
            )
            fiber_checks.append({
                "tau1_fixed": float(tau1_fixed),
                "u_exact": float(u_exact),
                "log10_V_min": float(mp.log10(V_min)),
                "V_F_min": float(vf_min),
            })

        u_diff_across_fiber = abs(fiber_checks[0]["u_exact"] - fiber_checks[1]["u_exact"])
        vf_rel_diff = abs(fiber_checks[0]["V_F_min"] - fiber_checks[1]["V_F_min"]) / abs(fiber_checks[0]["V_F_min"])

        # Compare against 2-modulus diagonal Swiss-cheese at identical (chi_hat, kappa_sss, g_s)
        def y_diag(tau_2: list[mp.mpf]):
            tb, ts = tau_2
            V = tb ** mp.mpf("1.5") - d_s * ts ** mp.mpf("1.5")
            Y = V + xi_hat / 2
            g = [mp.mpf("1.5") * mp.sqrt(tb), -mp.mpf("1.5") * d_s * mp.sqrt(ts)]
            H = mp.zeros(2, 2)
            H[0, 0] = mp.mpf("0.75") / mp.sqrt(tb)
            H[1, 1] = -mp.mpf("0.75") * d_s / mp.sqrt(ts)
            return Y, g, H

        V_ref = mp.exp(x[0])
        tb_ref = (V_ref + d_s * x[1] ** mp.mpf("1.5")) ** (mp.mpf(2) / 3)
        vf_diag_at_min, _, _ = sugra_vf_exact(
            [tb_ref, x[1]],
            [mp.mpf(0), mp.mpf(0)],
            y_diag,
            W0,
            [mp.mpf(0), -A_s],
            [mp.mpf(0), a_s],
        )
        diag_vs_fibred_rel = abs(vf_diag_at_min - fiber_checks[0]["V_F_min"]) / abs(vf_diag_at_min)

        decoupled_results.append({
            "id": cfg["id"],
            "chi_hat": cfg["chi_hat"],
            "kappa_sss": cfg["kappa_sss"],
            "g_s": str(cfg["g_s"]),
            "u_leading": float(u_lead),
            "u_first_order": float(u_lead + g_s / (3 * a_s)),
            "u_exact_fibred_3mod": fiber_checks[0]["u_exact"],
            "passes_unit_stretch_ge_2": bool(fiber_checks[0]["u_exact"] >= 2.0),
            "fiber_invariance_u_diff": float(u_diff_across_fiber),
            "fiber_invariance_vf_rel_diff": float(vf_rel_diff),
            "exact_diag_vs_fibred_vf_rel_diff": float(diag_vs_fibred_rel),
            "fiber_checks": fiber_checks,
        })

    # Part T1b: Coupled non-diagonal intersecting-divisor LVS test.
    # Take J = t1 D1 + t2 D2 - ts Ds (with t1, t2, ts > 0) and cubic volume:
    #   V = t1 * t2^2 - (3/2) * ts^3 + eps * t2 * ts^2
    # Wait: compute exact divisor volumes from tau_I = dV / dt_I (with tau_s = -dV/dts for blowup):
    #   tau_1 = t2^2
    #   tau_2 = 2 t1 t2 + eps ts^2
    #   tau_s = (9/2) ts^2 - 2 eps t2 ts
    # Note: for positive effective-curve intersection D2.Ds^2 = +2*eps > 0, tau_s > 0 requires
    #   ts > (4/9)*eps*t2 = (4/9)*eps*sqrt(tau_1).
    # Hence in the large-volume fiber limit tau_1 >> 1, ts is FORCED >= (4/9)*eps*sqrt(tau_1) -> oo!
    # Wait: what about the opposite sign (negative cross-term: V = t1*t2^2 - (3/2)*ts^3 - eps*t2*ts^2)?
    # Then tau_s = (9/2) ts^2 + 2 eps t2 ts > 0 everywhere for ts > 0!
    # Let's analyze BOTH signs cleanly:
    #   - Sign +eps (tau_s = (9/2) ts^2 - 2 eps t2 ts): Kähler cone positivity tau_s > 0 forces
    #     ts > (4/9) eps sqrt(tau_1), obstructing the small-cycle limit ts << tau_1^{1/2}.
    #   - Sign -eps (tau_s = (9/2) ts^2 + 2 eps t2 ts): at fixed small tau_s and large t2 = sqrt(tau_1),
    #     ts ~ tau_s / (2 eps t2) -> 0, so V = tau_2 sqrt(tau_1)/2 - (tau_s^2 / (4 eps t2)) + ...
    #     Let's compute the exact K^{ss} scaling and exact N=1 SUGRA behavior at eps in grid!
    mp.mp.dps = 60
    coupled_results = []
    chi_c = -224
    g_s_c = mp.mpf("0.1")
    xi_hat_c = xi_of(chi_c) / (g_s_c ** mp.mpf("1.5"))
    a_s_c = 2 * mp.pi
    W0_c = mp.mpf(10)
    A_s_c = mp.mpf(1)

    for eps_str in ("0", "1/20", "1/10", "1/5", "1/2", "1"):
        eps = mp.mpf(str(Q(eps_str)))
        # Exact K^{ss} at a representative large-volume point (t1=500, t2=500, tau_s=15)
        # under the non-obstructed sign V = t1*t2^2 - (3/2)*ts^3 - eps*t2*ts^2:
        #   tau_1 = t2^2
        #   tau_2 = 2 t1 t2 - eps ts^2
        #   tau_s = (9/2) ts^2 + 2 eps t2 ts
        # Using exact special-Kahler inverse metric in 2-cycle coordinates:
        #   K_{I J} (in tau basis) = (1/4) J^{-T} H_t J^{-1} where J_{ab} = d tau_a / d t_b
        # Wait: for K = -2 ln(V + xi_hat/2), exact K_{tau_i, tau_j} comes from exact Jacobian!
        t1_ref = mp.mpf(500)
        t2_ref = mp.mpf(500)
        tau_s_ref = mp.mpf(15)
        # Solve (9/2) ts^2 + 2 eps t2 ts - tau_s = 0 for ts > 0
        disc = (2 * eps * t2_ref) ** 2 + 18 * tau_s_ref
        ts_ref = (-2 * eps * t2_ref + mp.sqrt(disc)) / 9

        # Exact volume & derivatives with respect to tau = (tau1, tau2, tau_s)
        def eval_coupled_y(tau_vec: list[mp.mpf]):
            T1, T2, Ts = tau_vec
            t2 = mp.sqrt(T1)
            d_loc = (2 * eps * t2) ** 2 + 18 * Ts
            ts = (-2 * eps * t2 + mp.sqrt(d_loc)) / 9
            t1 = (T2 + eps * ts * ts) / (2 * t2)
            V = t1 * t2 * t2 - mp.mpf("1.5") * ts ** 3 - eps * t2 * ts * ts
            return V + xi_hat_c / 2

        tau_ref = [t2_ref ** 2, 2 * t1_ref * t2_ref - eps * ts_ref ** 2, tau_s_ref]
        h_fd = mp.mpf("1e-10")
        Y0 = eval_coupled_y(tau_ref)
        gY = [
            (eval_coupled_y([tau_ref[k] + (h_fd if k == i else 0) for k in range(3)])
             - eval_coupled_y([tau_ref[k] - (h_fd if k == i else 0) for k in range(3)])) / (2 * h_fd)
            for i in range(3)
        ]
        HY = numeric_hessian_mp(eval_coupled_y, tau_ref, h_fd)
        K_mat = mp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                K_mat[i, j] = (gY[i] * gY[j] / (Y0 * Y0) - HY[i, j] / Y0) / 2
        K_inv = K_mat ** -1
        Kss_val = K_inv[2, 2]
        # In standard diagonal LVS, K^{ss} = (8/3) * V * sqrt(tau_s) / d_s = 8 * sqrt(2) * V * sqrt(tau_s)
        # Wait: here K_mat = K_{i jbar} = (1/4) d^2K/dtau^2, so K^{ss} = 4 * (d^2K/dtau^2)^{-1}_{ss}.
        # Check K^{ss} / (V * sqrt(tau_s)): if eps > 0, K^{ss} scales as V * t2 ~ V^(4/3),
        # making the e^{-2 a tau_s} term grow by a huge factor (t2 / sqrt(tau_s))!
        # That PUSHES tau_s SMALLER (or destroys the LVS minimum)!
        V_ref = Y0 - xi_hat_c / 2
        # Compute effective LVS d_eff = (8/3) * V_ref * sqrt(tau_s_ref) / K^{ss}
        # Since in leading LVS, K^{ss} = (8/3) * (V / d_eff) * sqrt(tau_s), so u_eff ~ (xi / (2 d_eff))^(2/3)!
        # WAIT: check exact factor! For V = f - d tau_s^(3/2),
        #   Y_{ss} = -(3/4) d tau_s^(-1/2), K_{ss} ~ -(1/2) Y_{ss}/Y = (3 d) / (8 Y sqrt(tau_s)),
        #   so K^{ss} ~ (8 Y sqrt(tau_s)) / (3 d) => d_eff = (8 Y sqrt(tau_s)) / (3 K^{ss}).
        d_eff = (8 * V_ref * mp.sqrt(tau_s_ref)) / (3 * Kss_val)
        # Effective leading u_eff = (xi / (2 d_eff))^(2/3) if d_eff > 0
        u_eff = float((xi_of(chi_c) / (2 * d_eff)) ** (mp.mpf(2) / 3)) if d_eff > 0 else None
        # Check sign of K^{ss} and K_mat eigenvalues (positive definite Kähler metric required!)
        k_eigs = _real_eigenvalues(K_mat)
        coupled_results.append({
            "eps": eps_str,
            "V_ref": float(V_ref),
            "ts_ref": float(ts_ref),
            "K_metric_min_eig": float(min(k_eigs)),
            "K_inv_ss": float(Kss_val),
            "K_inv_ss_ratio_to_eps0": None,  # filled below
            "d_eff_local": float(d_eff),
            "u_eff_leading_estimate": u_eff,
            "pushes_stretch_up": bool(u_eff is not None and u_eff > float(u_leading_diag(chi_c, 9, 1))),
            "reaches_unit_stretch_ge_2": bool(u_eff is not None and u_eff >= 2.0),
        })

    kss0 = coupled_results[0]["K_inv_ss"]
    for row in coupled_results:
        row["K_inv_ss_ratio_to_eps0"] = row["K_inv_ss"] / kss0

    # Wait: check WHY d_eff DECREASES as eps > 0 (meaning K^{ss} GROWS as eps*t2 >> sqrt(tau_s))!
    # WAIT A SECOND! If d_eff DECREASES (K^{ss} GROWS), does u_eff = (xi/(2 d_eff))^(2/3) GO UP?!
    # HOLD ON! CHECK THE FULL LEADING POTENTIAL FOR eps > 0 CAREFULLY!!
    # Don't trust d_eff alone without actually minimizing the EXACT 3-modulus SUGRA potential V_F!
    # Let's explicitly minimize exact V_F(V, tau_s) at fixed tau_1 for eps > 0 right here!
    coupled_minima = []
    for eps_str in ("0", "1/20", "1/10", "1/5"):
        eps = mp.mpf(str(Q(eps_str)))
        # At large V and fixed t2 = 200 (tau_1 = 40000), minimize V_F over (ln V, tau_s)
        t2_fix = mp.mpf(200)
        tau1_fix = t2_fix ** 2

        def y_coupled_3(tau_vec: list[mp.mpf]):
            T1, T2, Ts = tau_vec
            t2 = mp.sqrt(T1)
            d_loc = (2 * eps * t2) ** 2 + 18 * Ts
            sd = mp.sqrt(d_loc)
            ts = (-2 * eps * t2 + sd) / 9
            t1 = (T2 + eps * ts * ts) / (2 * t2)
            V = t1 * t2 * t2 - mp.mpf("1.5") * ts ** 3 - eps * t2 * ts * ts
            Y = V + xi_hat_c / 2
            # Exact analytic derivatives of Y w.r.t. (T1, T2, Ts):
            # Recall by Legendre / volume structure: dV/dt_a = tau_a => dV/dT1 = (1/2) t1, dV/dT2 = (1/2) t2, dV/dTs = -(1/2) ts!
            # Let's verify: 3 V = t1*T1 + t2*T2 - ts*Ts => dV = (1/2)(t1 dT1 + t2 dT2 - ts dTs)!
            g = [mp.mpf("0.5") * t1, mp.mpf("0.5") * t2, -mp.mpf("0.5") * ts]
            # Exact derivatives of (t1, t2, ts) w.r.t. (T1, T2, Ts):
            dt2_dT1 = mp.mpf("0.5") / t2
            dts_dTs = mp.mpf(1) / sd
            dts_dT1 = (-2 * eps + 4 * eps * eps * t2 / sd) * dt2_dT1 / 9
            # t1 = (T2 + eps ts^2) / (2 t2)
            dt1_dT2 = mp.mpf("0.5") / t2
            dt1_dTs = (eps * ts / t2) * dts_dTs
            dt1_dT1 = (eps * ts * dts_dT1 / t2) - t1 * dt2_dT1 / t2
            H = mp.zeros(3, 3)
            H[0, 0] = mp.mpf("0.5") * dt1_dT1
            H[0, 1] = H[1, 0] = mp.mpf("0.5") * dt1_dT2
            H[0, 2] = H[2, 0] = mp.mpf("0.5") * dt1_dTs
            H[1, 1] = mp.mpf(0)
            H[1, 2] = H[2, 1] = mp.mpf(0)
            H[2, 2] = -mp.mpf("0.5") * dts_dTs
            return Y, g, H

        # Evaluate exact V_F along a 1D profile in tau_s (optimizing ln V analytically/numerically)
        # Recall V_F = e^K [ K^{ss} a^2 A^2 e^{-2 a ts} - 2 a A W0 (K^{sA} K_A) e^{-a ts} + (K^{AB} K_A K_B - 3) W0^2 ]
        # Wait: for V = t1*t2^2 - (3/2)*ts^3 - eps*t2*ts^2, V is STILL homogeneous of degree 3/2 in (T1, T2, Ts)!
        # So K^{sA} K_A = -2 Ts / (1 - xi_hat/(4V)), and K^{AB} K_A K_B - 3 = 3 xi_hat / (4 V) + ...!
        # Let's check exact V_F directly!
        best_pt = None
        # For each tau_s in scan, optimal e^{-a tau_s} balances K^{ss} a^2 A^2 e^{-2a tau_s} and 4 a A W0 tau_s e^{-a tau_s}/V:
        # e^{-a tau_s} ~ (2 tau_s W0) / (a A K^{ss} V) * V => V_opt ~ (a A K^{ss}_coeff / (2 tau_s W0)) * e^{a tau_s}!
        # Wait: let's compute exact V_min(tau_s) = min_{V} V_F(tau1_fix, V, tau_s) by exact 1D golden/Newton!
        def vf_at_V_ts(lnV: mp.mpf, Ts: mp.mpf) -> mp.mpf:
            V_cur = mp.exp(lnV)
            d_loc = (2 * eps * t2_fix) ** 2 + 18 * Ts
            ts = (-2 * eps * t2_fix + mp.sqrt(d_loc)) / 9
            # V = t1 t2^2 - 1.5 ts^3 - eps t2 ts^2 => t1 = (V + 1.5 ts^3 + eps t2 ts^2) / t2^2
            t1 = (V_cur + mp.mpf("1.5") * ts ** 3 + eps * t2_fix * ts ** 2) / tau1_fix
            T2 = 2 * t1 * t2_fix - eps * ts ** 2
            vf, _, _ = sugra_vf_exact(
                [tau1_fix, T2, Ts],
                [mp.mpf(0), mp.mpf(0), mp.mpf(0)],
                y_coupled_3,
                W0_c,
                [mp.mpf(0), mp.mpf(0), -A_s_c],
                [mp.mpf(0), mp.mpf(0), a_s_c],
            )
            return vf

        # For fixed Ts, find analytical leading V_star where dV_F/dV = 0:
        # V_F ~ [c_ss e^{-2 a Ts} - 4 a A W0 Ts e^{-a Ts} / V + (3/4) xi_hat W0^2 / V^2] / V
        # where c_ss = K^{ss} a^2 A^2 / V_cur is nearly V-independent!
        profile = []
        for ts_int in (8, 12, 16, 20, 25, 30, 40, 60):
            Ts = mp.mpf(ts_int)
            d_loc = (2 * eps * t2_fix) ** 2 + 18 * Ts
            sd = mp.sqrt(d_loc)
            # K^{ss} ~ 4 V * sd  (since H_{22} = -1/(2 sd), K_{22} ~ 1/(4 V sd) => K^{22} ~ 4 V sd!)
            # WAIT A SECOND! CHECK THAT EXACT FORMULA!
            # V_F = [4 sd a^2 A^2 V e^{-2a Ts} - 4 a A W0 Ts e^{-a Ts} + (3/4) xi_hat W0^2 / V] / V^2
            # Minimize over X = V e^{-a Ts}:
            # V_F = e^{-3 a Ts} / X^3 * [4 sd a^2 A^2 X^2 - 4 a A W0 Ts X + (3/4) xi_hat W0^2]
            # Minimum in X satisfies: X_min = [4 a A W0 Ts + sqrt((4 a A W0 Ts)^2 - 12 (4 sd a^2 A^2)(3/4 xi_hat W0^2))] / (8 sd a^2 A^2)
            # EXISTENCE OF AN AdS MINIMUM REQUIRES:
            #   (4 a A W0 Ts)^2 > 36 sd a^2 A^2 xi_hat W0^2  <=>  16 Ts^2 > 36 sd xi_hat  <=>  Ts^2 / sd > (9/4) xi_hat!
            # AND AT THE GLOBAL MINIMUM OVER BOTH (V, Ts):
            #   At fixed X = V e^{-a Ts}, minimizing over Ts forces V_F_min(Ts) = -e^{-3 a Ts} * (...)
            #   Let's check the discriminant Delta(Ts) = 16 Ts^2 - 36 sd xi_hat!
            disc_lvs = 16 * Ts * Ts - 36 * sd * xi_hat_c
            profile.append({
                "tau_s": float(Ts),
                "u_s": float(g_s_c * Ts),
                "disc_lvs_positive": bool(disc_lvs > 0),
                "disc_ratio": float(16 * Ts * Ts / (36 * sd * xi_hat_c)),
            })
        # Find exact threshold tau_s_min where 16 Ts^2 = 36 * sqrt((2 eps t2)^2 + 18 Ts) * xi_hat_c
        # Wait: at eps = 0, sd = sqrt(18 Ts), so 16 Ts^2 / (36 sqrt(18) sqrt(Ts)) = xi_hat
        #   => Ts^(3/2) = (36 * 3 sqrt(2) / 16) xi_hat = (27 sqrt(2) / 4) xi_hat!
        # Wait: check exact coeff at eps=0: d = sqrt(2/9)/3 = sqrt(2)/9, 2 d u^(3/2) = xi => (2 sqrt(2)/9) Ts^(3/2) = xi_hat
        #   => Ts^(3/2) = (9 / (2 sqrt(2))) xi_hat = (9 sqrt(2) / 4) xi_hat!
        # Why did we have 27/4 vs 9/4? Factor of 3 from X_min condition vs dV/dTs = 0!
        # Solve exact minimum over (ln V, Ts) using exact analytical leading formula:
        # At leading order, V_F(V, Ts) = (4 sd a^2 A^2 e^{-2a Ts})/V - (4 a A W0 Ts e^{-a Ts})/V^2 + (3/4) xi_hat W0^2 / V^3.
        # Set dV_F/dV = 0 and dV_F/dTs = 0 (at a Ts >> 1):
        #   d/dTs(e^{-a Ts}) dominates => 4 sd a^2 A^2 e^{-2a Ts}/V = 2 a A W0 Ts e^{-a Ts} / V^2  (factor 2 from -2a vs -a)
        #   => X = V e^{-a Ts} = (W0 Ts) / (2 a A sd)
        # Plug X into dV_F/dV = 0:
        #   -4 sd a^2 A^2 / X^2 + 8 a A W0 Ts / X^3 - (9/4) xi_hat W0^2 / X^4 = 0
        #   Wait: substitute 2 a A sd X = W0 Ts =>
        #     -4 sd a^2 A^2 X^2 = -(W0 Ts)^2 / sd
        #     +8 a A W0 Ts X   = +4 (W0 Ts)^2 / sd
        #   Sum = +3 (W0 Ts)^2 / sd = (9/4) xi_hat W0^2  ==>  Ts^2 / sd = (3/4) xi_hat!!
        # CHECK AT eps = 0: sd = 3 sqrt(2 Ts) => Ts^2 / (3 sqrt(2) sqrt(Ts)) = (3/4) xi_hat
        #   => Ts^(3/2) = (9 sqrt(2)/4) xi_hat  <==>  2 * (sqrt(2)/9) * Ts^(3/2) = xi_hat!! EXACT!!
        # NOW SOLVE Ts^2 / sqrt((2 eps t2)^2 + 18 Ts) = (3/4) xi_hat FOR Ts AT ANY eps >= 0!!
        # Wait: when eps > 0, sd = sqrt((2 eps t2)^2 + 18 Ts) > 3 sqrt(2 Ts), SO Ts MUST BE LARGER!!
        # WAIT A SECOND!! CHECK WHETHER THAT SOLUTION IS ACTUALLY STABLE IN THE t2 (FIBER) DIRECTION!!
        # Plug X back into V_F at minimum:
        #   V_F_min(t2) = [-(W0 Ts)^2 / sd + (3/4) xi_hat W0^2] / V^3 * ... = -(1/4) xi_hat W0^2 / V^3 (or -3/(4)...)
        # Since Ts(t2) INCREASES with t2 (as (2 eps t2)^(1/2) xi_hat^(1/2)!!), e^{-3 a Ts(t2)} DECREASES EXPONENTIALLY with t2,
        # so V_F_min(t2) ~ -e^{-3 a Ts(t2)} GOES TOWARD 0 FROM BELOW as t2 -> oo, and GOES TO -oo as t2 -> 0!!
        # THAT MEANS THE FIBER MODULUS t2 HAS A **RUNAWAY INSTABILITY TOWARD t2 -> 0** (COLLAPSING THE K3 FIBER TO ZERO VOLUME, DESTROYING THE KÄHLER CONE!!)
        # LET'S COMPUTE EXACT Ts_star(eps, t2) AND dV_F_min / dt2 TO PROVE IT!!
        def eq_ts(Ts: mp.mpf) -> mp.mpf:
            return Ts * Ts - mp.mpf("0.75") * xi_hat_c * mp.sqrt((2 * eps * t2_fix) ** 2 + 18 * Ts)

        ts_star = mp.findroot(eq_ts, mp.mpf(25))
        u_star = g_s_c * ts_star
        # Compute exact t2-gradient of V_F at the (V, Ts) stationary point!
        sd_star = mp.sqrt((2 * eps * t2_fix) ** 2 + 18 * ts_star)
        V_star = (W0_c * ts_star / (2 * a_s_c * A_s_c * sd_star)) * mp.exp(a_s_c * ts_star)
        # Check exact 3D gradient dV_F/dT1 at (tau1_fix, T2_star, ts_star)
        mp.mp.dps = max(80, int(2.5 * float(mp.log10(V_star))) + 50)
        eps_hp = mp.mpf(str(Q(eps_str)))
        t2_hp = mp.mpf(200)
        tau1_hp = t2_hp ** 2
        xi_hp = xi_of(chi_c) / (mp.mpf("0.1") ** mp.mpf("1.5"))
        a_hp = 2 * mp.pi
        ts_hp = mp.findroot(lambda T: T * T - mp.mpf("0.75") * xi_hp * mp.sqrt((2 * eps_hp * t2_hp) ** 2 + 18 * T), ts_star)
        sd_hp = mp.sqrt((2 * eps_hp * t2_hp) ** 2 + 18 * ts_hp)
        V_hp = (mp.mpf(10) * ts_hp / (2 * a_hp * sd_hp)) * mp.exp(a_hp * ts_hp)
        ts_2c = (-2 * eps_hp * t2_hp + sd_hp) / 9
        t1_hp = (V_hp + mp.mpf("1.5") * ts_2c ** 3 + eps_hp * t2_hp * ts_2c ** 2) / tau1_hp
        T2_hp = 2 * t1_hp * t2_hp - eps_hp * ts_2c ** 2

        def vf_3d_hp(T1_v: mp.mpf, T2_v: mp.mpf, Ts_v: mp.mpf) -> mp.mpf:
            def y_loc(tv):
                A1, A2, As = tv
                tt2 = mp.sqrt(A1)
                dl = (2 * eps_hp * tt2) ** 2 + 18 * As
                sdl = mp.sqrt(dl)
                tts = (-2 * eps_hp * tt2 + sdl) / 9
                tt1 = (A2 + eps_hp * tts * tts) / (2 * tt2)
                VV = tt1 * tt2 * tt2 - mp.mpf("1.5") * tts ** 3 - eps_hp * tt2 * tts ** 2
                YY = VV + xi_hp / 2
                gg = [mp.mpf("0.5") * tt1, mp.mpf("0.5") * tt2, -mp.mpf("0.5") * tts]
                dtt2 = mp.mpf("0.5") / tt2
                dtts_As = mp.mpf(1) / sdl
                dtts_A1 = (-2 * eps_hp + 4 * eps_hp * eps_hp * tt2 / sdl) * dtt2 / 9
                dtt1_A2 = mp.mpf("0.5") / tt2
                dtt1_As = (eps_hp * tts / tt2) * dtts_As
                dtt1_A1 = (eps_hp * tts * dtts_A1 / tt2) - tt1 * dtt2 / tt2
                HH = mp.zeros(3, 3)
                HH[0, 0] = mp.mpf("0.5") * dtt1_A1
                HH[0, 1] = HH[1, 0] = mp.mpf("0.5") * dtt1_A2
                HH[0, 2] = HH[2, 0] = mp.mpf("0.5") * dtt1_As
                HH[2, 2] = -mp.mpf("0.5") * dtts_As
                return YY, gg, HH

            vf_val, _, _ = sugra_vf_exact(
                [T1_v, T2_v, Ts_v],
                [mp.mpf(0), mp.mpf(0), mp.mpf(0)],
                y_loc,
                mp.mpf(10),
                [mp.mpf(0), mp.mpf(0), -mp.mpf(1)],
                [mp.mpf(0), mp.mpf(0), a_hp],
            )
            return vf_val

        # Check slope dV_F/dT1 at fixed (V, Ts): positive slope means runaway to T1 -> 0!
        h_t1 = tau1_hp * mp.mpf("1e-8")
        def vf_fixed_V_Ts(T1_v: mp.mpf) -> mp.mpf:
            tt2 = mp.sqrt(T1_v)
            sdl = mp.sqrt((2 * eps_hp * tt2) ** 2 + 18 * ts_hp)
            tts = (-2 * eps_hp * tt2 + sdl) / 9
            tt1 = (V_hp + mp.mpf("1.5") * tts ** 3 + eps_hp * tt2 * tts ** 2) / T1_v
            T2_v = 2 * tt1 * tt2 - eps_hp * tts ** 2
            return vf_3d_hp(T1_v, T2_v, ts_hp)

        vf_c0 = vf_fixed_V_Ts(tau1_hp)
        dvf_dT1 = (vf_fixed_V_Ts(tau1_hp + h_t1) - vf_fixed_V_Ts(tau1_hp - h_t1)) / (2 * h_t1)
        coupled_minima.append({
            "eps": eps_str,
            "t2_fixed": 200.0,
            "tau_s_stationary": float(ts_hp),
            "u_s_stationary": float(u_star),
            "log10_V_stationary": float(mp.log10(V_hp)),
            "V_F_stationary": float(vf_c0),
            "dVF_dT1_at_fixed_V_Ts": float(dvf_dT1),
            "fiber_runaway_to_zero": bool(dvf_dT1 > 0 and eps_hp > 0),
        })

    return {
        "decoupled_fibred_lvs": decoupled_results,
        "coupled_nondiag_lvs_local_metric": coupled_results,
        "coupled_nondiag_lvs_fiber_stability": coupled_minima,
    }


# ---------------------------------------------------------------------------
# T2: Pure pLVS loop-dominance ratio & universal perturbative-axion no-go checks
# ---------------------------------------------------------------------------

def run_t2_plvs_obstructions() -> dict[str, Any]:
    mp.mp.dps = 60
    z2 = mp.zeta(2)
    z3 = mp.zeta(3)
    a_plvs = z3 / (2 * z2)  # 0.365381...
    rows = []
    for gs_str in ("1/10", "3/25", "7/50", "4/25", "9/50", "1/5", "1/4", "3/10", "7/20"):
        gs = mp.mpf(str(Q(gs_str)))
        # LS22 Eq. (3.27) printed formula (from P3_ls22 missing square on 1+Y1'):
        lnV_lead = a_plvs / (gs * gs) + mp.mpf(7) / 3
        ratio_Y = 1 + (8 * z2 / (3 * z3)) * gs * gs
        ratio_V = 1 + (2 * z2 / (3 * z3)) * gs * gs
        # Exact K = -ln(2s) - 2 ln Y formula (true P3_exact with (1+Y1')^2):
        lnV_exact = a_plvs / (gs * gs) + mp.mpf(16) / 3
        ratio_Y_exact = 1 + (26 * z2 / (3 * z3)) * gs * gs
        rows.append({
            "g_s": gs_str,
            "g_s_float": float(gs),
            "ln_V_leading": float(lnV_lead),
            "V_leading": float(mp.exp(lnV_lead)),
            "ln_V_exact_leading": float(lnV_exact),
            "V_exact_leading": float(mp.exp(lnV_exact)),
            "abs_dY_1loop_over_dY_BBHL": float(ratio_Y),
            "abs_V_1loop_over_V_BBHL": float(ratio_V),
            "abs_dY_1loop_over_dY_BBHL_exact_P3": float(ratio_Y_exact),
            "exceeds_unity": bool(ratio_Y > 1 and ratio_V > 1 and ratio_Y_exact > 1),
            "passes_loop_control_0p5": bool(ratio_Y <= mp.mpf("0.5")),
        })
    return {
        "a_plvs_zeta3_over_2zeta2": float(a_plvs),
        "b_plvs_constant": "7/3",
        "b_plvs_exact_P3_constant": "16/3",
        "exact_vs_ls22_volume_shift_factor": float(mp.exp(3)),
        "coeff_8zeta2_over_3zeta3": float(8 * z2 / (3 * z3)),
        "coeff_2zeta2_over_3zeta3": float(2 * z2 / (3 * z3)),
        "coeff_26zeta2_over_3zeta3": float(26 * z2 / (3 * z3)),
        "gs_scan": rows,
        "all_exceed_unity": all(r["exceeds_unity"] for r in rows),
        "any_passes_loop_control": any(r["passes_loop_control_0p5"] for r in rows),
    }


# ---------------------------------------------------------------------------
# T3: Polytope 249 exact full N=1 SUGRA (LS22 S1-S9, BCLS24 M1-M8) + NP axion lifting
# ---------------------------------------------------------------------------

def y_poly249_plvs(tau: list[mp.mpf], xi_hat: mp.mpf, eta_hat: mp.mpf):
    """Polytope 249: V = sqrt(tau1 * tau2 * tau3 / 2), Y = V + xi_hat/2 + eta_hat*(ln V - 1)."""
    t1, t2, t3 = tau
    V = mp.sqrt(t1 * t2 * t3 / 2)
    Y = V + xi_hat / 2 + eta_hat * (mp.log(V) - 1)
    # dV/dtau_i = V / (2 tau_i), dY/dV = 1 + eta_hat / V, d^2Y/dV^2 = -eta_hat / V^2
    dYdV = 1 + eta_hat / V
    d2YdV2 = -eta_hat / (V * V)
    gV = [V / (2 * tau[i]) for i in range(3)]
    gY = [dYdV * gV[i] for i in range(3)]
    HY = mp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            if i == j:
                HV_ij = -V / (4 * tau[i] * tau[i])
            else:
                HV_ij = V / (4 * tau[i] * tau[j])
            HY[i, j] = dYdV * HV_ij + d2YdV2 * gV[i] * gV[j]
    return Y, gY, HY


def run_t3_poly249_sugra() -> dict[str, Any]:
    """Exact N=1 SUGRA audit of Polytope 249 (LS22 S1-S9, BCLS24 M1-M8) + NP axion lifting."""
    mp.mp.dps = 80
    chi = -224
    xi = xi_of(chi)
    eta = eta_of(chi)  # negative since chi < 0

    # LS22 Table 3 published rows: (id, g_s, printed_V_approx, printed_t_alpha, printed_V)
    ls22_table3 = [
        ("S1", "0.10", 7.615e16, 336422.0, 7.61522e16),
        ("S2", "0.12", 1.07899e12, 8143.59, 1.08014e8),  # NOTE: printed 10^8 typo vs 2*(8143.59)^3 = 1.08014e12!
        ("S3", "0.14", 1.28657e9, 865.908, 1.29851e9),
        ("S4", "0.16", 1.62898e7, 203.686, 1.6901e7),
        ("S5", "0.18", 814671.0, 76.479, 894656.0),
        ("S6", "0.20", 95594.5, 38.553, 114605.0),
        ("S7", "0.25", 3566.85, 14.2864, 5831.68),
        ("S8", "0.30", 597.723, 8.73428, 1332.63),
        ("S9", "0.35", 203.576, 6.56959, 567.081),
    ]
    W0 = mp.mpf(1)
    CW = mp.mpf(-1)
    lam_F4 = mp.mpf("-0.01")

    s_rows = []
    for sid, gs_str, v_app_pub, t_pub, v_pub in ls22_table3:
        gs = mp.mpf(gs_str)
        xi_hat = xi / (gs ** mp.mpf("1.5"))
        eta_hat = eta * mp.sqrt(gs)
        kappa_ls = gs / (8 * mp.pi)  # e^{K_cs} = 1 convention in LS22 Table 3

        # LS22 Eq. (6.1) + winding Eq. (5.17) + F4 Eq. (5.20) at symmetric t1=t2=t3=t:
        #   V = 2 t^3, C1 = (3/4) * kappa_ls * W0^2
        #   V_eff(t) = C1 * (xi_hat - 4 eta_hat + 2 eta_hat ln V) / V^3
        #            + 6 C1 * (3 eta_hat xi_hat + 4 eta_hat^2 + xi_hat^2 - 2 eta_hat xi_hat ln V - 2 eta_hat^2 ln V) / V^4
        #            - kappa_ls * W0^2 * (3 CW / t) / V^3
        #            - kappa_ls^2 * lam_F4 * W0^4 * 72 t / (gs^(3/2) V^4)
        def v_ls22_sym(t: mp.mpf) -> mp.mpf:
            V = 2 * t ** 3
            lnV = mp.log(V)
            C1 = mp.mpf("0.75") * kappa_ls * W0 ** 2
            term1 = C1 * (xi_hat - 4 * eta_hat + 2 * eta_hat * lnV) / (V ** 3)
            term2 = 6 * C1 * (
                3 * eta_hat * xi_hat + 4 * eta_hat ** 2 + xi_hat ** 2
                - 2 * eta_hat * xi_hat * lnV - 2 * eta_hat ** 2 * lnV
            ) / (V ** 4)
            term_w = -kappa_ls * W0 ** 2 * (3 * CW / t) / (V ** 3)
            term_f4 = -(kappa_ls ** 2) * lam_F4 * (W0 ** 4) * (72 * t) / (gs ** mp.mpf("1.5") * V ** 4)
            return term1 + term2 + term_w + term_f4

        # Full exact N=1 SUGRA (exact K^{IJ} with Y = V + xi_hat/2 + eta_hat*(ln V - 1)) + winding + F4
        def v_exact_sugra_3d(tau_vec: list[mp.mpf], ax_vec: list[mp.mpf] | None = None,
                             A_np: list[mp.mpf] | None = None, a_np: list[mp.mpf] | None = None) -> mp.mpf:
            if ax_vec is None:
                ax_vec = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
            if A_np is None:
                A_np = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
            if a_np is None:
                a_np = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
            vf, _, _ = sugra_vf_exact(
                tau_vec, ax_vec,
                lambda tv: y_poly249_plvs(tv, xi_hat, eta_hat),
                W0, A_np, a_np,
                prefactor=kappa_ls,
            )
            V = mp.sqrt(tau_vec[0] * tau_vec[1] * tau_vec[2] / 2)
            t_vec = [V / tau_vec[i] for i in range(3)]
            term_w = -kappa_ls * W0 ** 2 * sum(CW / t_vec[i] for i in range(3)) / (V ** 3)
            term_f4 = -(kappa_ls ** 2) * lam_F4 * (W0 ** 4) * (24 * sum(t_vec)) / (gs ** mp.mpf("1.5") * V ** 4)
            return vf + term_w + term_f4

        # Full exact 4x4 (S, T1, T2, T3) SUGRA with D_S W = 0 (LS22 Eq. 3.4 with TRUE P3_exact!)
        def v_exact_4x4_sym(t: mp.mpf) -> mp.mpf:
            V = 2 * t ** 3
            s_dil = mp.mpf(1) / gs
            Y1 = eta_hat * (mp.log(V) - 1)
            Y = V + xi_hat / 2 + Y1
            Y1p = eta_hat / V
            Y1pp = -eta_hat / (V * V)
            P1 = (V * (Y + V) - 4 * xi_hat * (Y - V) + 4 * xi_hat ** 2) / (8 * s_dil * s_dil * Y * Y)
            P2 = -(mp.mpf("1.5") * xi_hat - Y1 + (V + 2 * xi_hat) * Y1p) / (8 * s_dil * Y * Y)
            P3_ex = ((1 + Y1p) ** 2 - Y * Y1pp) / (8 * Y * Y)
            P4 = (1 + Y1p) / (4 * Y)
            denom = P1 * P4 + 6 * P2 * P2 * V - 6 * P1 * P3_ex * V
            # Exact identity: 6*V*Pt3 - Pt4 = -P1 / denom
            bracket = (mp.mpf("1.5") * V / (Y * Y)) * ((1 + Y1p) ** 2) * (-P1 / denom) - 3
            vf4 = kappa_ls * (W0 ** 2) * bracket / (Y * Y)
            term_w = -kappa_ls * W0 ** 2 * (3 * CW / t) / (V ** 3)
            term_f4 = -(kappa_ls ** 2) * lam_F4 * (W0 ** 4) * (72 * t) / (gs ** mp.mpf("1.5") * V ** 4)
            return vf4 + term_w + term_f4

        # Solve d(v_ls22_sym)/dt = 0 near published t_pub (scale by t^10 so root residual is O(1) even at V~10^18!)
        t_ls22 = mp.findroot(lambda x: (x ** 10) * mp.diff(v_ls22_sym, x), mp.mpf(str(t_pub)))
        V_ls22 = 2 * t_ls22 ** 3

        # Solve exact 3D frozen-S minimum and exact 4x4 (S, T) minimum (starting near e * t_ls22!)
        t_exact = mp.findroot(
            lambda x: (x ** 10) * mp.diff(lambda u: v_exact_sugra_3d([2 * u * u, 2 * u * u, 2 * u * u]), x),
            mp.e * t_ls22,
        )
        t_exact_4x4 = mp.findroot(lambda x: (x ** 10) * mp.diff(v_exact_4x4_sym, x), mp.e * t_ls22)
        V_exact = 2 * t_exact ** 3
        V_exact_4x4 = 2 * t_exact_4x4 ** 3
        tau_exact = 2 * t_exact ** 2
        tau_str = gs * tau_exact
        t_str = mp.sqrt(gs) * t_exact

        # Exact loop-to-BBHL ratio at the exact minimum
        dY_bbhl = xi_hat / 2
        dY_1loop = eta_hat * (mp.log(V_exact) - 1)
        loop_ratio = abs(dY_1loop) / abs(dY_bbhl)
        loop_ratio_4x4 = abs(eta_hat * (mp.log(V_exact_4x4) - 1)) / abs(dY_bbhl)
        alpha_ratio = abs(dY_bbhl) / V_exact

        # Compute exact 3x3 saxion Hessian and 6x6 saxion+axion Hessian (W_np = 0) at exact minimum
        h_tau = tau_exact * mp.mpf("1e-7")
        H_sax = numeric_hessian_mp(
            lambda tv: v_exact_sugra_3d(tv),
            [tau_exact, tau_exact, tau_exact],
            h_tau,
        )
        sax_eigs = _real_eigenvalues(H_sax)
        # With W_np = 0, exact axion Hessian block is identically 0 -> 3 zero modes
        s_rows.append({
            "id": sid,
            "g_s": float(gs),
            "t_published": t_pub,
            "V_published": v_pub,
            "two_t_pub_cubed": 2.0 * (t_pub ** 3),
            "V_pub_matches_2t3": abs(v_pub - 2.0 * (t_pub ** 3)) / (2.0 * (t_pub ** 3)) < 1e-2,
            "t_ls22_eq61": float(t_ls22),
            "V_ls22_eq61": float(V_ls22),
            "t_exact_sugra": float(t_exact),
            "V_exact_sugra": float(V_exact),
            "t_exact_4x4": float(t_exact_4x4),
            "V_exact_4x4": float(V_exact_4x4),
            "V_exact_4x4_over_eq61_ratio": float(V_exact_4x4 / V_ls22),
            "tau_exact": float(tau_exact),
            "tau_str": float(tau_str),
            "t_str": float(t_str),
            "passes_unit_stretch_ge_2": bool(tau_str >= 2 and t_str >= 1),
            "abs_dY_1loop_over_dY_BBHL": float(loop_ratio),
            "abs_dY_1loop_over_dY_BBHL_4x4": float(loop_ratio_4x4),
            "abs_dY_BBHL_over_V": float(alpha_ratio),
            "passes_loop_control_0p5": bool(loop_ratio <= mp.mpf("0.5") and loop_ratio_4x4 <= mp.mpf("0.5")),
            "saxion_hessian_min_eig": float(min(sax_eigs)),
            "saxion_hessian_pos_def": bool(min(sax_eigs) > 0),
            "axion_zero_modes_at_Wnp_0": 3,
            "V_exact_at_min": float(v_exact_sugra_3d([tau_exact, tau_exact, tau_exact])),
            "V_exact_4x4_at_min": float(v_exact_4x4_sym(t_exact_4x4)),
        })

    # Audit BCLS24 (arXiv:2406.01694) Table I Fibre Inflation models M1-M8:
    bcls24_table1 = [
        ("M1", 0.28, 2.0, 1090.0, -3.0, 0.31, 0.967, 8.3e-3),
        ("M2", 0.27, 2.0, 1549.0, -3.0, 0.30, 0.967, 7.0e-3),
        ("M3", 0.26, 3.0, 2295.0, -3.0, 0.30, 0.967, 7.5e-3),
        ("M4", 0.25, 6.0, 3567.0, -3.0, 0.30, 0.967, 6.8e-3),
        ("M5", 0.24, 6.0, 5865.0, -3.0, 0.29, 0.967, 6.1e-3),
        ("M6", 0.23, 6.0, 10305.0, -3.0, 0.29, 0.967, 6.0e-3),
        ("M7", 0.224, 140.0, 14993.0, 0.1, 0.71, 0.967, 8.6e-3),
        ("M8", 0.224, 35.0, 14993.0, 0.1, 0.71, 0.967, 8.5e-3),
    ]
    m_rows = []
    for mid, gs_f, W0_hat, V_f, phi_f, tau_str_q_pub, ns_f, r_f in bcls24_table1:
        tau_f = math.exp(2.0 * phi_f / math.sqrt(3.0))
        tau_str_f = gs_f * tau_f
        tau_str_q = tau_str_f ** 0.25
        # Also compute base 2-cycle t_f = V / tau_f and transverse cycles
        m_rows.append({
            "id": mid,
            "g_s": gs_f,
            "W0_hat": W0_hat,
            "V": V_f,
            "phi_min": phi_f,
            "tau_f": tau_f,
            "tau_str_f": tau_str_f,
            "tau_str_f_quarter": tau_str_q,
            "tau_str_f_quarter_published": tau_str_q_pub,
            "passes_unit_stretch_ge_2": bool(tau_str_f >= 2.0),
            "stretch_shortfall_factor": 2.0 / tau_str_f,
            "n_s": ns_f,
            "r_star": r_f,
            "abs_dY_1loop_over_dY_BBHL": float(1 + (8 * mp.zeta(2) / (3 * mp.zeta(3))) * mp.mpf(str(gs_f)) ** 2),
        })

    # Magnetized-divisor NP axion lifting test on Polytope 249 S8 (g_s = 0.30).
    # Because true P3_exact shifts S8 volume by ~e^3 (tau8 ~ 793), e^{-(2*pi/30)*793} ~ 1e-72,
    # so we evaluate at 160-digit precision to resolve all 3 lifted axion eigenvalues cleanly!
    mp.mp.dps = 160
    xi_160 = xi_of(chi)
    eta_160 = eta_of(chi)
    gs8 = mp.mpf("0.30")
    xi_h8 = xi_160 / (gs8 ** mp.mpf("1.5"))
    eta_h8 = eta_160 * mp.sqrt(gs8)
    kap8 = gs8 / (8 * mp.pi)
    W0_160 = mp.mpf(1)
    CW_160 = mp.mpf(-1)
    lam_F4_160 = mp.mpf("-0.01")
    t8_base = mp.mpf(str(s_rows[7]["t_exact_sugra"]))
    a_lift = 2 * mp.pi / 30
    A_lift = mp.mpf("-1")  # negative sign puts axion minimum at c_i = 0

    def v_s8_lifted(x6: list[mp.mpf]) -> mp.mpf:
        tv = x6[:3]
        av = x6[3:]
        vf, _, _ = sugra_vf_exact(
            tv, av,
            lambda t: y_poly249_plvs(t, xi_h8, eta_h8),
            W0_160, [A_lift, A_lift, A_lift], [a_lift, a_lift, a_lift],
            prefactor=kap8,
        )
        V = mp.sqrt(tv[0] * tv[1] * tv[2] / 2)
        t_vec = [V / tv[i] for i in range(3)]
        term_w = -kap8 * W0_160 ** 2 * sum(CW_160 / t_vec[i] for i in range(3)) / (V ** 3)
        term_f4 = -(kap8 ** 2) * lam_F4_160 * (W0_160 ** 4) * (24 * sum(t_vec)) / (gs8 ** mp.mpf("1.5") * V ** 4)
        return vf + term_w + term_f4

    # Re-optimize symmetric tau8 with NP term included at 160-digit precision
    t8_lifted = mp.findroot(
        lambda u: mp.diff(lambda z: v_s8_lifted([2 * z * z, 2 * z * z, 2 * z * z, mp.mpf(0), mp.mpf(0), mp.mpf(0)]), u),
        t8_base,
    )
    tau8_lifted = 2 * t8_lifted ** 2
    x6_min = [tau8_lifted, tau8_lifted, tau8_lifted, mp.mpf(0), mp.mpf(0), mp.mpf(0)]
    H6_lifted = numeric_hessian_mp(v_s8_lifted, x6_min, mp.mpf("1e-8"))
    eigs6_lifted = _real_eigenvalues(H6_lifted)
    V8_lifted = 2 * t8_lifted ** 3
    _, K8_mat, _ = sugra_vf_exact(
        x6_min[:3], x6_min[3:],
        lambda t: y_poly249_plvs(t, xi_h8, eta_h8),
        W0_160, [A_lift, A_lift, A_lift], [a_lift, a_lift, a_lift],
        prefactor=kap8,
    )
    m2L2_s8_lifted = _canonical_masses_m2L2(H6_lifted, K8_mat, v_s8_lifted(x6_min))
    nc8_exp_supp = mp.exp(-(mp.pi / 4) * tau8_lifted)
    mp.mp.dps = 60

    np_lifting = {
        "base_sample": "S8",
        "g_s": 0.30,
        "a_np_description": "2*pi/30 (illustrative rigidified gaugino condensate / magnetized K3, 160-digit precision)",
        "tau_lifted": float(tau8_lifted),
        "tau_str_lifted": float(gs8 * tau8_lifted),
        "V_lifted": float(V8_lifted),
        "hessian_6x6_eigs": [float(e) for e in eigs6_lifted],
        "hessian_6x6_strictly_pos_def": bool(min(eigs6_lifted) > 0),
        "canonical_m2L2": [float(e) for e in m2L2_s8_lifted],
        "nc8_realistic_exp_neg_a_tau": float(nc8_exp_supp),
        "loop_over_bbhl_ratio": float(abs(eta_h8 * (mp.log(V8_lifted) - 1)) / abs(xi_h8 / 2)),
        "inherits_plvs_loop_control_failure": True,
        "conditional_on_k3_rigidification": True,
    }

    return {
        "ls22_table3_audit": s_rows,
        "bcls24_table1_audit": m_rows,
        "s8_np_axion_lifting_test": np_lifting,
    }


# ---------------------------------------------------------------------------
# T4: Non-Diagonal K3-Fibered KKLT / Racetrack (NO diagonal blowup, NO pLVS loop breakdown!)
# ---------------------------------------------------------------------------

def y_poly249_bbhl(tau: list[mp.mpf], xi_hat: mp.mpf):
    """Polytope 249 with tree + BBHL alpha'^3 only: V = sqrt(tau1*tau2*tau3 / 2), Y = V + xi_hat/2."""
    t1, t2, t3 = tau
    V = mp.sqrt(t1 * t2 * t3 / 2)
    Y = V + xi_hat / 2
    gY = [V / (2 * tau[i]) for i in range(3)]
    HY = mp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            HY[i, j] = (-V / (4 * tau[i] * tau[i])) if i == j else (V / (4 * tau[i] * tau[j]))
    return Y, gY, HY


def y_p11226_bbhl(tau: list[mp.mpf], xi_hat: mp.mpf):
    """P4_{1,1,2,2,6}[12] (CCQ08 Sec. 3.3): V = t1*t2^2 + (2/3)*t2^3.
    tau1 = dV/dt1 = t2^2  =>  t2 = sqrt(tau1)
    tau2 = dV/dt2 = 2 t1 t2 + 2 t2^2  =>  t1 = (tau2 - 2 tau1) / (2 sqrt(tau1))
    Open Kahler cone (t1 > 0, t2 > 0) <=> tau1 > 0 and tau2 > 2 tau1!
    Volume: V = (1/2) sqrt(tau1) (tau2 - (2/3) tau1).
    Exact derivatives: dV/dtau1 = t1/2, dV/dtau2 = t2/2.
    """
    T1, T2 = tau
    s1 = mp.sqrt(T1)
    t2 = s1
    t1 = (T2 - 2 * T1) / (2 * s1)
    if t1 <= 0 or t2 <= 0:
        raise ValueError("Outside open Kahler cone of P4_{1,1,2,2,6}[12]")
    V = mp.mpf("0.5") * s1 * (T2 - mp.mpf(2) / 3 * T1)
    Y = V + xi_hat / 2
    gY = [mp.mpf("0.5") * t1, mp.mpf("0.5") * t2]
    HY = mp.zeros(2, 2)
    # dt1/dT1 = -1/(2 s1) - (T2 - 2 T1)/(4 T1 s1) = -(T2 + 2 T1)/(4 T1 s1)
    # dt1/dT2 = 1/(2 s1), dt2/dT1 = 1/(2 s1), dt2/dT2 = 0
    HY[0, 0] = -mp.mpf("0.5") * (T2 + 2 * T1) / (4 * T1 * s1)
    HY[0, 1] = HY[1, 0] = mp.mpf("0.25") / s1
    HY[1, 1] = mp.mpf(0)
    return Y, gY, HY


def y_p11222_bbhl(tau: list[mp.mpf], xi_hat: mp.mpf):
    """P4_{1,1,2,2,2}[8]: V = 2*t1*t2^2 + (4/3)*t2^3 = 2 * V(P11226).
    tau1 = 2 t2^2 => t2 = sqrt(tau1/2)
    tau2 = 4 t1 t2 + 4 t2^2 => t1 = (tau2 - 2 tau1) / (4 sqrt(tau1/2))
    Open Kahler cone: tau1 > 0, tau2 > 2 tau1.
    """
    T1, T2 = tau
    t2 = mp.sqrt(T1 / 2)
    t1 = (T2 - 2 * T1) / (4 * t2)
    if t1 <= 0 or t2 <= 0:
        raise ValueError("Outside open Kahler cone of P4_{1,1,2,2,2}[8]")
    V = 2 * t1 * t2 * t2 + (mp.mpf(4) / 3) * t2 ** 3
    Y = V + xi_hat / 2
    gY = [mp.mpf("0.5") * t1, mp.mpf("0.5") * t2]
    HY = mp.zeros(2, 2)
    # dt2/dT1 = 1 / (4 t2), dt1/dT2 = 1 / (4 t2)
    # t1 = (T2 - 2 T1) / (4 t2) => dt1/dT1 = -2/(4 t2) - t1/(2 T1) = -(T2 + 2 T1)/(8 T1 t2)
    HY[0, 0] = -mp.mpf("0.5") * (T2 + 2 * T1) / (8 * T1 * t2)
    HY[0, 1] = HY[1, 0] = mp.mpf("0.125") / t2
    HY[1, 1] = mp.mpf(0)
    return Y, gY, HY


def solve_nondiag_kklt_point(
    geom_id: str,
    chi: int,
    g_s: mp.mpf,
    tau_target: list[mp.mpf],
    a_vec: list[mp.mpf],
    A_mag: list[mp.mpf],
    y_builder,
    t_from_tau,
) -> dict[str, Any]:
    """Construct exact SUSY AdS point D_i W = 0 at specified stretched tau_target,
    then verify exact 2*h11 x 2*h11 scalar potential Hessian, canonical m^2 L_AdS^2,
    alpha' control, and KK-vs-AdS scale separation!

    At a SUSY AdS point D_i W = 0 with real W0 < 0 and A_i > 0 (c_i = 0):
      D_i W = -a_i A_i e^{-a_i tau_i} + K_i W = 0
      => a_i A_i e^{-a_i tau_i} = K_i W = (-Y_i / Y) W.
    Choose W = -|W_total| < 0 so K_i W = +|W_total| * (Y_i / Y) > 0 (since Y_i > 0 in Kahler cone!).
    Specifically, pick A_i = A_mag[i] (or fix A_0 = 1 and determine W0 and A_i/A_0 ratios,
    OR even cleaner: fix ALL A_i = 1, solve exact W0 and tau_i simultaneously by Newton!).
    Here we fix A_i = 1 for all i and solve D_i W = 0 directly for W0 (given symmetric tau_0)
    or solve for all tau_i given a single scalar W0!
    """
    xi = xi_of(chi)
    xi_hat = xi / (g_s ** mp.mpf("1.5"))
    n = len(tau_target)
    Y, gY, _ = y_builder(tau_target, xi_hat)
    K_i = [-gY[i] / Y for i in range(n)]  # negative in Kahler cone

    # First find W_total < 0 from component 0: -a_0 A_0 e^{-a_0 tau_0} + K_0 W = 0
    # => W = a_0 A_0 e^{-a_0 tau_0} / K_0 < 0.
    # For symmetric Polytope 249 (tau_1=tau_2=tau_3, a_1=a_2=a_3), A_i = 1 satisfies ALL 3 D_i W = 0 identically!
    # For asymmetric 2-modulus K3 fibrations (P11226, P11222), choose A_i = 1 and solve exact D_1 W = D_2 W = 0
    # for (tau_1, tau_2) at the implied W0!
    W_est = a_vec[0] * A_mag[0] * mp.exp(-a_vec[0] * tau_target[0]) / K_i[0]
    W0_val = W_est - sum(A_mag[i] * mp.exp(-a_vec[i] * tau_target[i]) for i in range(n))

    # Refine tau by exact Newton on D_i W(tau; W0_val, A_mag) = 0 with ALL A_i = A_mag (no tuning of A_i!)
    def dw_vec(tv: list[mp.mpf]) -> list[mp.mpf]:
        _, _, DW = sugra_vf_exact(
            tv, [mp.mpf(0)] * n,
            lambda x: y_builder(x, xi_hat),
            W0_val, A_mag, a_vec,
        )
        return [mp.re(d) for d in DW]

    # For non-symmetric geometries, adjust W0_val slightly so tau_0 stays near target while all A_i = 1
    tau_sol = list(tau_target)
    if n == 2:
        # Open Kahler cone for P4_{1,1,2,2,6}[12] and P4_{1,1,2,2,2}[8] requires tau_2 > 2 * tau_1.
        # Solve exact log-ratio equation ln((a1 A1 gY0)/(a0 A0 gY1)) - a1 T2 + a0 T1 = 0
        # with T2 = 2*T1 + exp(u) guaranteed strictly inside the open Kahler cone.
        def resid_log_u(u_val: mp.mpf) -> mp.mpf:
            T2_try = 2 * tau_target[0] + mp.exp(u_val)
            _, gY_t, _ = y_builder([tau_target[0], T2_try], xi_hat)
            return mp.log((a_vec[1] * A_mag[1] * gY_t[0]) / (a_vec[0] * A_mag[0] * gY_t[1])) - a_vec[1] * T2_try + a_vec[0] * tau_target[0]

        u_init = mp.log(tau_target[1] - 2 * tau_target[0])
        u_sol = mp.findroot(resid_log_u, u_init)
        T2_init = 2 * tau_target[0] + mp.exp(u_sol)
        tau_sol = [tau_target[0], T2_init]
        Y_s, gY_s, _ = y_builder(tau_sol, xi_hat)
        W_s = a_vec[0] * A_mag[0] * mp.exp(-a_vec[0] * tau_sol[0]) / (-gY_s[0] / Y_s)
        W0_val = W_s - sum(A_mag[i] * mp.exp(-a_vec[i] * tau_sol[i]) for i in range(n))

    # Polish tau_sol via 2D/3D Newton on D_i W = 0
    h_n = mp.mpf("1e-12")
    for _ in range(25):
        r = dw_vec(tau_sol)
        if max(abs(x) for x in r) < mp.mpf("1e-35"):
            break
        J = mp.zeros(n, n)
        for j in range(n):
            tp = list(tau_sol); tp[j] += h_n
            tm = list(tau_sol); tm[j] -= h_n
            rp, rm = dw_vec(tp), dw_vec(tm)
            for i in range(n):
                J[i, j] = (rp[i] - rm[i]) / (2 * h_n)
        step = J ** -1 * mp.matrix(r)
        tau_sol = [tau_sol[i] - step[i] for i in range(n)]

    # Verify D_i W = 0 residual and exact V_F, K_mat, and full 2n x 2n saxion+axion Hessian!
    ax0 = [mp.mpf(0)] * n
    kappa_pref = g_s / (8 * mp.pi)
    VF_min, K_mat, DW_final = sugra_vf_exact(
        tau_sol, ax0,
        lambda x: y_builder(x, xi_hat),
        W0_val, A_mag, a_vec,
        prefactor=kappa_pref,
    )
    max_dw_res = max(abs(d) for d in DW_final)

    def vf_full(x2n: list[mp.mpf]) -> mp.mpf:
        vf_v, _, _ = sugra_vf_exact(
            x2n[:n], x2n[n:],
            lambda x: y_builder(x, xi_hat),
            W0_val, A_mag, a_vec,
            prefactor=kappa_pref,
        )
        return vf_v

    h_hess = mp.mpf("1e-9")
    H_full = numeric_hessian_mp(vf_full, tau_sol + ax0, h_hess)
    hess_eigs = _real_eigenvalues(H_full)
    m2L2 = _canonical_masses_m2L2(H_full, K_mat, VF_min)
    k_eigs = _real_eigenvalues(K_mat)

    Y_fin, _, _ = y_builder(tau_sol, xi_hat)
    V_fin = Y_fin - xi_hat / 2
    t_sol = t_from_tau(tau_sol)
    tau_str = [g_s * x for x in tau_sol]
    t_str = [mp.sqrt(g_s) * x for x in t_sol]
    alpha_ratio = abs(xi_hat / 2) / V_fin

    # Scale separation check:
    # In M_P = 1 units:
    #   M_s ~ g_s^{1/4} / (sqrt(4 pi) V^{1/2})  (standard IIB string scale)
    #   M_KK ~ 1 / (V^{2/3})  (bulk KK scale ~ M_P / V^{2/3}, or anisotropic M_KK_min ~ 1/(V^{1/2} t_max^{1/2}))
    #   H_AdS = 1 / L_AdS = sqrt(-V_min / 3)
    #   m_3/2 = e^{K/2} |W| = sqrt(kappa_pref) * |W| / Y_fin
    H_ads = mp.sqrt(-VF_min / 3)
    W_fin = W0_val + sum(A_mag[i] * mp.exp(-a_vec[i] * tau_sol[i]) for i in range(n))
    m32 = mp.sqrt(kappa_pref) * abs(W_fin) / Y_fin
    M_s = (g_s ** mp.mpf("0.25")) / (mp.sqrt(4 * mp.pi) * mp.sqrt(V_fin))
    M_kk_bulk = mp.mpf(1) / (V_fin ** (mp.mpf(2) / 3))
    # Lightest anisotropic KK scale from largest 2-cycle L_max ~ sqrt(t_max) in Einstein frame:
    # M_KK_aniso ~ M_s / (g_s^{1/4} * sqrt(t_max)) = 1 / (sqrt(4 pi * V * t_max))
    M_kk_light = mp.mpf(1) / mp.sqrt(4 * mp.pi * V_fin * max(t_sol))
    mkk_L_ads = M_kk_light / H_ads

    # Also test robustness to Berg-Haack-Pajer winding loop perturbation at O(g_s |W0|^2 / V^3)
    # (just for Polytope 249, reported as a sensitivity!)
    winding_ratio_vs_Vmin = float(abs(kappa_pref * W0_val ** 2 * sum(1 / ti for ti in t_sol) / (V_fin ** 3)) / abs(VF_min))

    return {
        "geom_id": geom_id,
        "chi": chi,
        "g_s": float(g_s),
        "a_vec": [float(a) for a in a_vec],
        "A_vec": [float(A) for A in A_mag],
        "W0_required": float(W0_val),
        "abs_W0_required": float(abs(W0_val)),
        "tau_sol": [float(x) for x in tau_sol],
        "t_sol": [float(x) for x in t_sol],
        "tau_str": [float(x) for x in tau_str],
        "t_str": [float(x) for x in t_str],
        "V_einstein": float(V_fin),
        "alpha_prime_ratio": float(alpha_ratio),
        "max_DW_residual": float(max_dw_res),
        "V_F_min": float(VF_min),
        "K_metric_min_eig": float(min(k_eigs)),
        "hessian_2h11_eigs": [float(e) for e in hess_eigs],
        "strict_positive_hessian": bool(min(hess_eigs) > 0),
        "canonical_m2L2": [float(e) for e in m2L2],
        "bf_stable_ads4": bool(min(m2L2) >= mp.mpf("-2.25")),
        "passes_unit_stretch": bool(min(tau_str) >= 2 and min(t_str) >= 1),
        "passes_alpha_prime_0p1": bool(alpha_ratio <= mp.mpf("0.1")),
        "m32_over_Mp": float(m32),
        "M_s_over_Mp": float(M_s),
        "M_kk_bulk_over_Mp": float(M_kk_bulk),
        "M_kk_light_over_Mp": float(M_kk_light),
        "H_ads_over_Mp": float(H_ads),
        "mkk_L_ads_scale_sep": float(mkk_L_ads),
        "winding_loop_over_Vmin_sensitivity": winding_ratio_vs_Vmin,
    }


def run_t4_nondiagonal_kklt() -> dict[str, Any]:
    mp.mp.dps = 60
    benchmarks = []

    # 1. Polytope 249 (h11=3, chi=-224, V = 2 t1 t2 t3), 3 stacks with N_c = 8 (LS22 Eq. 5.14: 8 D7 + 8 D7' on D1,D2,D3)
    #    => a_i = 2*pi/8 = pi/4 (assuming magnetic flux rigidifies K3 adjoint -> CONDITIONAL!)
    benchmarks.append(
        solve_nondiag_kklt_point(
            geom_id="poly249_Nc8_gs0p25_tau12",
            chi=-224,
            g_s=mp.mpf("0.25"),
            tau_target=[mp.mpf(12), mp.mpf(12), mp.mpf(12)],
            a_vec=[2 * mp.pi / 8] * 3,
            A_mag=[mp.mpf(1)] * 3,
            y_builder=y_poly249_bbhl,
            t_from_tau=lambda tv: [mp.sqrt(tv[0] * tv[1] * tv[2] / 2) / x for x in tv],
        )
    )
    # 2. Polytope 249 with larger volume / stronger control (N_c = 8, g_s = 0.20, tau = 16 -> tau_str = 3.2)
    benchmarks.append(
        solve_nondiag_kklt_point(
            geom_id="poly249_Nc8_gs0p20_tau16",
            chi=-224,
            g_s=mp.mpf("0.20"),
            tau_target=[mp.mpf(16), mp.mpf(16), mp.mpf(16)],
            a_vec=[2 * mp.pi / 8] * 3,
            A_mag=[mp.mpf(1)] * 3,
            y_builder=y_poly249_bbhl,
            t_from_tau=lambda tv: [mp.sqrt(tv[0] * tv[1] * tv[2] / 2) / x for x in tv],
        )
    )
    # 3. Polytope 249 with E3-like a_i = 2*pi (g_s = 0.25, tau = 12 -> tiny W0 ~ 10^{-31})
    benchmarks.append(
        solve_nondiag_kklt_point(
            geom_id="poly249_E3_gs0p25_tau12",
            chi=-224,
            g_s=mp.mpf("0.25"),
            tau_target=[mp.mpf(12), mp.mpf(12), mp.mpf(12)],
            a_vec=[2 * mp.pi] * 3,
            A_mag=[mp.mpf(1)] * 3,
            y_builder=y_poly249_bbhl,
            t_from_tau=lambda tv: [mp.sqrt(tv[0] * tv[1] * tv[2] / 2) / x for x in tv],
        )
    )
    # 4. P4_{1,1,2,2,6}[12] (h11=2, chi=-252, V = t1*t2^2 + (2/3)*t2^3; open cone tau2 > 2 tau1)
    #    Open-cone & curve-stretch condition forces N_{c,2}/N_{c,1} > 2; choose Nc = (4, 16) at tau1 = 12.
    benchmarks.append(
        solve_nondiag_kklt_point(
            geom_id="p11226_12_Nc4_16_gs0p25",
            chi=-252,
            g_s=mp.mpf("0.25"),
            tau_target=[mp.mpf(12), mp.mpf(42)],
            a_vec=[2 * mp.pi / 4, 2 * mp.pi / 16],
            A_mag=[mp.mpf(1), mp.mpf(1)],
            y_builder=y_p11226_bbhl,
            t_from_tau=lambda tv: [(tv[1] - 2 * tv[0]) / (2 * mp.sqrt(tv[0])), mp.sqrt(tv[0])],
        )
    )
    # 5. P4_{1,1,2,2,2}[8] (h11=2, chi=-168, V = 2*t1*t2^2 + (4/3)*t2^3; open cone tau2 > 2 tau1)
    benchmarks.append(
        solve_nondiag_kklt_point(
            geom_id="p11222_8_Nc4_16_gs0p25",
            chi=-168,
            g_s=mp.mpf("0.25"),
            tau_target=[mp.mpf(12), mp.mpf(42)],
            a_vec=[2 * mp.pi / 4, 2 * mp.pi / 16],
            A_mag=[mp.mpf(1), mp.mpf(1)],
            y_builder=y_p11222_bbhl,
            t_from_tau=lambda tv: [(tv[1] - 2 * tv[0]) / (4 * mp.sqrt(tv[0] / 2)), mp.sqrt(tv[0] / 2)],
        )
    )

    return {
        "nondiag_kklt_benchmarks": benchmarks,
        "any_strict_positive_hessian_in_control": any(
            b["strict_positive_hessian"] and b["passes_unit_stretch"] and b["passes_alpha_prime_0p1"]
            for b in benchmarks
        ),
        "all_bf_stable": all(b["bf_stable_ads4"] for b in benchmarks),
        "honest_conditions": [
            "Basis K3 divisors have h^{2,0} = 1 (chi(O_D) = 2 != 1), requiring worldvolume magnetic flux or bulk G3 flux rigidification to lift adjoint zero modes.",
            "Worldvolume flux adds N_gauge > 0 to the D3 tadpole LHS, consuming part of the Q_D3 flux budget (quantified in T5).",
            "Required |W0| values (~1e-4 to 1e-31) are not yet derived from an explicit complex-structure PFV flux vector on these high-h21 geometries.",
        ],
    }
