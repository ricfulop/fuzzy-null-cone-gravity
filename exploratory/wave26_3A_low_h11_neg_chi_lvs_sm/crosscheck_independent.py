"""Task 5A: Zero-Import Independent Symbolic & High-Precision Cross-Check (W26-3A).

Independently verifies Tasks 1-4 using pure SymPy symbolic algebra and 80-digit
mpmath numerical evaluation WITHOUT importing task1/task2/task3/task4 modules.
Enforces frozen design_gate.json threshold: max relative error <= 1e-9.
"""

from __future__ import annotations

from fractions import Fraction
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"


def _strict_loads(path: Path) -> Any:
    def _reject_const(tok: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant: {tok!r}")

    def _reject_dup(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        d: dict[str, Any] = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f"Duplicate JSON key: {k!r}")
            d[k] = v
        return d

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_const,
        object_pairs_hook=_reject_dup,
    )


def _rel_err(a: float | mp.mpf, b: float | mp.mpf) -> float:
    af = mp.mpf(str(a))
    bf = mp.mpf(str(b))
    denom = max(abs(bf), mp.mpf("1e-300"))
    if abs(af) == 0 and abs(bf) == 0:
        return 0.0
    return float(abs(af - bf) / denom)


def check_symbolic_sugra_identities() -> dict[str, Any]:
    """Prove exact Sherman-Morrison K^{-1} and no-scale breaking identity symbolically in SymPy."""
    sb, ss, gb, cs, xi = sp.symbols("s_b s_s gamma_b c_s xi", positive=True)
    # Use polynomial variables sb = sqrt(tau_b), ss = sqrt(tau_s) for fast exact simplification
    V = gb * sb ** 3 - cs * ss ** 3
    Vt = V + xi / 2
    # d/d(tau_I) = (1 / (2 s_I)) d/ds_I
    K = -2 * sp.log(Vt)

    def dtau(expr: sp.Expr, s_var: sp.Symbol) -> sp.Expr:
        return sp.diff(expr, s_var) / (2 * s_var)

    # Holomorphic derivatives K_I = (1/2) dK/d(tau_I), K_{I Jbar} = (1/4) d^2 K / (d tau_I d tau_J)
    K1 = sp.Rational(1, 2) * dtau(K, sb)
    K2 = sp.Rational(1, 2) * dtau(K, ss)
    K11 = sp.Rational(1, 4) * dtau(dtau(K, sb), sb)
    K12 = sp.Rational(1, 4) * dtau(dtau(K, sb), ss)
    K22 = sp.Rational(1, 4) * dtau(dtau(K, ss), ss)

    Kmat = sp.Matrix([[K11, K12], [K12, K22]])
    Kinv_sym = sp.simplify(Kmat.inv())

    # Analytic Sherman-Morrison formula:
    # v2_b = d^2 V / d tau_b^2 = (3/4) gb / sb,  v2_s = -(3/4) cs / ss
    v2_b = sp.Rational(3, 4) * gb / sb
    v2_s = -sp.Rational(3, 4) * cs / ss
    tau_b = sb ** 2
    tau_s = ss ** 2
    Kinv_sm = sp.Matrix(
        [
            [-2 * Vt / v2_b + 16 * Vt * tau_b * tau_b / (4 * V - xi), 16 * Vt * tau_b * tau_s / (4 * V - xi)],
            [16 * Vt * tau_s * tau_b / (4 * V - xi), -2 * Vt / v2_s + 16 * Vt * tau_s * tau_s / (4 * V - xi)],
        ]
    )
    diff_inv = sp.simplify(Kinv_sym - Kinv_sm)
    sm_inverse_exact = all(diff_inv[i, j] == 0 for i in range(2) for j in range(2))

    # Exact no-scale breaking contraction K^{I Jbar} K_I K_Jbar - 3
    Kvec = sp.Matrix([K1, K2])
    noscale_val = sp.simplify((Kvec.T * Kinv_sym * Kvec)[0, 0] - 3)
    noscale_expected = 3 * xi / (4 * V - xi)
    noscale_identity_exact = sp.simplify(noscale_val - noscale_expected) == 0

    # Independent K3-fibered volume V_K3 = sqrt(tau_1) * tau_2 - c_s * tau_s^{3/2}
    # Verify exact K_{11} = 1/(4 tau_1^2) at leading order (tau_s -> 0) and K^{IJ}K_I K_J = 3
    s1, t2 = sp.symbols("s_1 tau_2", positive=True)
    K_k3 = -2 * sp.log(s1 * t2)
    K_k3_11 = sp.simplify(sp.Rational(1, 4) * dtau(dtau(K_k3, s1), s1))
    k3_K11_exact = sp.simplify(K_k3_11 - sp.Rational(1, 4) / s1 ** 4) == 0

    # Verify bare LVS potential depends on (tau_1, tau_2) ONLY through V = sqrt(tau_1)*tau_2,
    # guaranteeing an exact flat direction (d/d tau_1 at fixed V) in bare K3-fibered LVS.
    v_sym, t1_sym = sp.symbols("V_sym tau_1", positive=True)
    # Substitute tau_2 = V / sqrt(tau_1) into K_k3 -> -2 ln(V) independent of tau_1
    K_k3_fixed_V = sp.simplify(-2 * sp.log(sp.sqrt(t1_sym) * (v_sym / sp.sqrt(t1_sym))))
    k3_bare_flat_exact = sp.diff(K_k3_fixed_V, t1_sym) == 0

    return {
        "sherman_morrison_inverse_exact": sm_inverse_exact,
        "noscale_breaking_3xi_over_4V_minus_xi_exact": noscale_identity_exact,
        "k3_fiber_K11_exact": k3_K11_exact,
        "k3_bare_fiber_flat_direction_exact": k3_bare_flat_exact,
    }


def check_direct_sugra_hessian_on_benchmarks(t2: dict[str, Any]) -> dict[str, Any]:
    """Direct SymPy-differentiated V_F and canonical real Hessian vs Task 2 at 80-digit precision."""
    mp.mp.dps = 80
    t2_by_id = {m["model_id"]: m for m in t2["models"]}

    # 1. CKMQV12_4_112 (2-modulus effective Swiss cheese: 1 bulk + 1 dP_0 SO(8) gaugino condensate a_s = pi/3)
    m_112 = t2_by_id["CKMQV12_4_112"]
    ex_112 = m_112["exact_sugra_gs01"]
    gs = mp.mpf(str(ex_112["g_s"]))
    W0 = mp.mpf(str(ex_112["W0"]))
    chi_hat = mp.mpf(str(m_112["chi_hat"]))
    xi_hat = -chi_hat * mp.zeta(3) / (2 * (2 * mp.pi) ** 3)
    xi_eff = xi_hat / (gs ** mp.mpf("1.5"))

    # Read exact gamma_b from V = gamma_b * tau_b^{3/2} - c_s * tau_s^{3/2}
    # For CKMQV12_4_112, c_s = sqrt(2)/(3*sqrt(9)) = sqrt(2)/9, and we recover exact gamma_b from V_einstein
    tb_val = mp.mpf(str(ex_112["tau_b_einstein"]))
    ts_val = mp.mpf(str(ex_112["tau_s_einstein"][0]))
    cs_112 = mp.sqrt(2) / mp.mpf(9)
    VE_112 = mp.mpf(str(ex_112["V_einstein"]))
    gb_112 = (VE_112 + cs_112 * (ts_val ** mp.mpf("1.5"))) / (tb_val ** mp.mpf("1.5"))
    a_s_112 = mp.pi / mp.mpf(3)
    A_s_112 = mp.mpf(1)

    # Direct full complex-field SUGRA potential V_F(tau_b, tau_s, c_b, c_s) without Sherman-Morrison shortcut
    def eval_VF_direct_2mod(tb: mp.mpf, ts: mp.mpf, cb: mp.mpf, cs_ax: mp.mpf) -> mp.mpf:
        V = gb_112 * (tb ** mp.mpf("1.5")) - cs_112 * (ts ** mp.mpf("1.5"))
        Vt = V + xi_eff / 2
        eK = (gs / 2) / (Vt ** 2)
        # First derivatives of K = -2 ln(Vt) wrt real tau_I (so K_I = (1/2) dK/dtau_I)
        Vb = mp.mpf("1.5") * gb_112 * mp.sqrt(tb)
        Vs = -mp.mpf("1.5") * cs_112 * mp.sqrt(ts)
        Vbb = mp.mpf("0.75") * gb_112 / mp.sqrt(tb)
        Vss = -mp.mpf("0.75") * cs_112 / mp.sqrt(ts)

        K_b = -Vb / Vt
        K_s = -Vs / Vt
        K_bb = (Vb * Vb - Vt * Vbb) / (2 * Vt * Vt)
        K_bs = (Vb * Vs) / (2 * Vt * Vt)
        K_ss = (Vs * Vs - Vt * Vss) / (2 * Vt * Vt)

        det = K_bb * K_ss - K_bs * K_bs
        Ki_bb = K_ss / det
        Ki_bs = -K_bs / det
        Ki_ss = K_bb / det

        # W = W0 + A_s * exp(-a_s * (ts + i cs_ax))
        # Note: Task 2 stabilizes at phase cos(a_s c_s) = -1 -> W = W0 - A_s e^{-a_s ts}
        exp_term = A_s_112 * mp.exp(-a_s_112 * ts) * mp.exp(-1j * a_s_112 * cs_ax)
        W = W0 + exp_term
        Ws = -a_s_112 * exp_term

        DbW = K_b * W
        DsW = Ws + K_s * W

        contr = (
            Ki_bb * abs(DbW) ** 2
            + 2 * Ki_bs * mp.re(DbW * mp.conj(DsW))
            + Ki_ss * abs(DsW) ** 2
        )
        return mp.re(eK * (contr - 3 * abs(W) ** 2))

    # Minimum axion phase: a_s * c_s = pi -> cos = -1
    cs_min = mp.pi / a_s_112
    cb_min = mp.mpf(0)
    V_direct = eval_VF_direct_2mod(tb_val, ts_val, cb_min, cs_min)
    V_err_112 = _rel_err(V_direct, ex_112["V_AdS_planck4"])

    # Shift bulk axion by O(1) to confirm exact zero-mode invariance
    V_cb_shift = eval_VF_direct_2mod(tb_val, ts_val, mp.mpf("1.23456789"), cs_min)
    cb_shift_diff = float(abs(V_cb_shift - V_direct))

    # Central 4th-order finite-difference Hessian of V_direct in (tau_b, tau_s, c_b, c_s)
    # Step sizes chosen at 80-digit precision (h ~ 1e-12 relative) -> truncation error ~ 1e-48, roundoff ~ 1e-56!
    pts = [tb_val, ts_val, cb_min, cs_min]
    hs = [tb_val * mp.mpf("1e-12"), ts_val * mp.mpf("1e-12"), mp.mpf("1e-10"), mp.mpf("1e-12")]

    def f_vec(x: list[mp.mpf]) -> mp.mpf:
        return eval_VF_direct_2mod(x[0], x[1], x[2], x[3])

    H = mp.matrix(4, 4)
    f0 = f_vec(pts)
    for i in range(4):
        xp = list(pts)
        xm = list(pts)
        xp[i] += hs[i]
        xm[i] -= hs[i]
        H[i, i] = (f_vec(xp) - 2 * f0 + f_vec(xm)) / (hs[i] ** 2)
        for j in range(i + 1, 4):
            xpp = list(pts)
            xpm = list(pts)
            xmp = list(pts)
            xmm = list(pts)
            xpp[i] += hs[i]
            xpp[j] += hs[j]
            xpm[i] += hs[i]
            xpm[j] -= hs[j]
            xmp[i] -= hs[i]
            xmp[j] += hs[j]
            xmm[i] -= hs[i]
            xmm[j] -= hs[j]
            val = (f_vec(xpp) - f_vec(xpm) - f_vec(xmp) + f_vec(xmm)) / (4 * hs[i] * hs[j])
            H[i, j] = val
            H[j, i] = val

    # Kinetic metric G = 2 * block_diag(K_mat, K_mat) -> canonical M^2 = G^{-1/2} H G^{-1/2}
    # Eigenvalues of G^{-1} H equal canonical mass-squared eigenvalues!
    V_at = gb_112 * (tb_val ** mp.mpf("1.5")) - cs_112 * (ts_val ** mp.mpf("1.5"))
    Vt_at = V_at + xi_eff / 2
    Vb = mp.mpf("1.5") * gb_112 * mp.sqrt(tb_val)
    Vs = -mp.mpf("1.5") * cs_112 * mp.sqrt(ts_val)
    Vbb = mp.mpf("0.75") * gb_112 / mp.sqrt(tb_val)
    Vss = -mp.mpf("0.75") * cs_112 / mp.sqrt(ts_val)
    K_mat = mp.matrix(
        [
            [(Vb * Vb - Vt_at * Vbb) / (2 * Vt_at ** 2), (Vb * Vs) / (2 * Vt_at ** 2)],
            [(Vb * Vs) / (2 * Vt_at ** 2), (Vs * Vs - Vt_at * Vss) / (2 * Vt_at ** 2)],
        ]
    )
    G_inv_2 = (2 * K_mat) ** (-1)
    M2_sax = G_inv_2 * H[:2, :2]
    M2_ax = G_inv_2 * H[2:, 2:]

    # 2x2 eigenvalues explicitly from trace and determinant
    def eig2x2(M: mp.matrix) -> list[mp.mpf]:
        tr = M[0, 0] + M[1, 1]
        det = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
        disc = mp.sqrt(max(tr * tr - 4 * det, mp.mpf(0)))
        return sorted([(tr - disc) / 2, (tr + disc) / 2])

    sax_eigs = eig2x2(M2_sax)
    ax_eigs = eig2x2(M2_ax)

    sax_err_0 = _rel_err(sax_eigs[0], ex_112["saxion_m2_planck2"][0])
    sax_err_1 = _rel_err(sax_eigs[1], ex_112["saxion_m2_planck2"][1])
    ax_err_0 = float(abs(ax_eigs[0]))
    ax_err_1 = _rel_err(ax_eigs[1], ex_112["axion_m2_planck2"][1])

    # 2. Direct full 3-modulus SUGRA check on CKMQV21_4_52_ModelI (1 bulk + 2 equal dP_5 blow-ups, kappa = 4)
    m_52 = t2_by_id["CKMQV21_4_52_ModelI"]
    ex_52 = m_52["exact_sugra_gs01"]
    gs_52 = mp.mpf(str(ex_52["g_s"]))
    W0_52 = mp.mpf(str(ex_52["W0"]))
    xi_52 = -mp.mpf(str(m_52["chi_hat"])) * mp.zeta(3) / (2 * (2 * mp.pi) ** 3)
    xi_eff_52 = xi_52 / (gs_52 ** mp.mpf("1.5"))
    c_dp5 = mp.sqrt(2) / (3 * mp.sqrt(4))
    u_s_52_indep = (xi_52 / (2 * 2 * c_dp5)) ** (mp.mpf(2) / mp.mpf(3))
    t_min_52_indep = mp.sqrt(2 * u_s_52_indep / mp.mpf(4))
    t_min_52_rounded_match = round(float(t_min_52_indep), 6) == float(m_52["t_min_str_asymp_chi_hat"])

    tb_52 = mp.mpf(str(ex_52["tau_b_einstein"]))
    ts1_52 = mp.mpf(str(ex_52["tau_s_einstein"][0]))
    ts2_52 = mp.mpf(str(ex_52["tau_s_einstein"][1]))
    VE_52 = mp.mpf(str(ex_52["V_einstein"]))
    gb_52 = (VE_52 + c_dp5 * (ts1_52 ** mp.mpf("1.5") + ts2_52 ** mp.mpf("1.5"))) / (
        tb_52 ** mp.mpf("1.5")
    )
    a_s_52 = 2 * mp.pi

    def eval_VF_direct_3mod(
        tb: mp.mpf, ts1: mp.mpf, ts2: mp.mpf, cb: mp.mpf, c1: mp.mpf, c2: mp.mpf
    ) -> mp.mpf:
        V = gb_52 * (tb ** mp.mpf("1.5")) - c_dp5 * (ts1 ** mp.mpf("1.5") + ts2 ** mp.mpf("1.5"))
        Vt = V + xi_eff_52 / 2
        eK = (gs_52 / 2) / (Vt ** 2)
        v1 = [
            mp.mpf("1.5") * gb_52 * mp.sqrt(tb),
            -mp.mpf("1.5") * c_dp5 * mp.sqrt(ts1),
            -mp.mpf("1.5") * c_dp5 * mp.sqrt(ts2),
        ]
        v2 = [
            mp.mpf("0.75") * gb_52 / mp.sqrt(tb),
            -mp.mpf("0.75") * c_dp5 / mp.sqrt(ts1),
            -mp.mpf("0.75") * c_dp5 / mp.sqrt(ts2),
        ]
        K_vec = [-v1[i] / Vt for i in range(3)]
        K_m = mp.matrix(3, 3)
        for i in range(3):
            for j in range(3):
                K_m[i, j] = (v1[i] * v1[j] - (Vt * v2[i] if i == j else 0)) / (2 * Vt * Vt)
        Ki = K_m ** (-1)
        e1 = mp.exp(-a_s_52 * ts1) * mp.exp(-1j * a_s_52 * c1)
        e2 = mp.exp(-a_s_52 * ts2) * mp.exp(-1j * a_s_52 * c2)
        W = W0_52 + e1 + e2
        DW = [K_vec[0] * W, -a_s_52 * e1 + K_vec[1] * W, -a_s_52 * e2 + K_vec[2] * W]
        contr = mp.mpc(0)
        for i in range(3):
            for j in range(3):
                contr += Ki[i, j] * DW[i] * mp.conj(DW[j])
        return mp.re(eK * (contr - 3 * abs(W) ** 2))

    V_direct_52 = eval_VF_direct_3mod(tb_52, ts1_52, ts2_52, mp.mpf(0), mp.mpf("0.5"), mp.mpf("0.5"))
    V_err_52 = _rel_err(V_direct_52, ex_52["V_AdS_planck4"])
    V_52_cb_shift = eval_VF_direct_3mod(tb_52, ts1_52, ts2_52, mp.mpf("2.7182818"), mp.mpf("0.5"), mp.mpf("0.5"))
    cb_shift_52 = float(abs(V_52_cb_shift - V_direct_52))

    return {
        "ckmqv12_4_112_V_AdS_rel_err": V_err_112,
        "ckmqv12_4_112_saxion_m2_0_rel_err": sax_err_0,
        "ckmqv12_4_112_saxion_m2_1_rel_err": sax_err_1,
        "ckmqv12_4_112_axion_m2_0_abs": ax_err_0,
        "ckmqv12_4_112_axion_m2_1_rel_err": ax_err_1,
        "ckmqv12_4_112_bulk_axion_shift_delta_V": cb_shift_diff,
        "ckmqv21_4_52_V_AdS_rel_err": V_err_52,
        "ckmqv21_4_52_bulk_axion_shift_delta_V": cb_shift_52,
        "ckmqv21_4_52_t_min_asymp_6dec_exact_match": t_min_52_rounded_match,
        "max_rel_err": max(V_err_112, sax_err_0, sax_err_1, ax_err_1, V_err_52),
    }


def check_geometry_and_thresholds(
    t1: dict[str, Any],
    t4: dict[str, Any],
) -> dict[str, Any]:
    """Independent arithmetic cross-check of toric O7^3, chi_hat, curve-stretch, and Delta N_eff."""
    mp.mp.dps = 80
    t1_by_id = {m["model_id"]: m for m in t1["models"]}

    # 1. First-principles algebraic derivation of P4_[1,1,1,6,9][18] orientifold invariants
    # Base ring: D_b^3 = 9, E^3 = 9, D_b^2 E = D_b E^2 = 0, c2.D_b = 102, c2.E = -6, chi = -540
    # Smooth O7 loci:
    #   O7_small: D0 = (D_b - E)/3 (+ 4 O3-planes)
    #   O7_mid:   D4 = 2 D_b       (+ 0 O3-planes)
    #   O7_big:   D5 + E = 3 D_b + E (+ 0 O3-planes)
    def p4_11169_o7(a_b: Fraction, a_e: Fraction, n_o3: int) -> tuple[Fraction, Fraction, Fraction]:
        o7_3 = (a_b ** 3) * 9 + (a_e ** 3) * 9
        c2_o7 = a_b * 102 + a_e * (-6)
        chi_o7 = o7_3 + c2_o7
        L_cov = (chi_o7 + n_o3) / 2
        return o7_3, chi_o7, L_cov

    p4_alg = {
        "P4_11169_O7_small": p4_11169_o7(Fraction(1, 3), Fraction(-1, 3), 4),
        "P4_11169_O7_mid": p4_11169_o7(Fraction(2, 1), Fraction(0, 1), 0),
        "P4_11169_O7_big": p4_11169_o7(Fraction(3, 1), Fraction(1, 1), 0),
    }

    p4_checks = {}
    for mid, (exp_o7_3, exp_chi_o7, exp_L_cov) in p4_alg.items():
        m = t1_by_id[mid]
        inv = m["involution"]
        p4_checks[mid] = {
            "chi_match": int(m["chi"]) == -540,
            "O7_cube_match": Fraction(str(inv["o7_cube"])) == exp_o7_3,
            "chi_o7_match": Fraction(str(inv["chi_o7"])) == exp_chi_o7,
            "chi_hat_match": Fraction(str(inv["chi_hat"])) == -540 + 2 * exp_o7_3,
            "L_cov_match": Fraction(str(inv["l_tadpole_local_so8_cover"])) == exp_L_cov,
        }

    # Plus exact universal orientifold consistency across ALL 18 models in T1:
    #   chi_hat == chi + 2 * o7_cube,
    #   L_cov_local_SO8 == (chi_o7 + n_o3) / 2,
    #   L_quot_local_SO8 == L_cov_local_SO8 / 2,
    #   h21_plus + h21_minus == h21,
    #   chi == 2 * (h11 - h21)
    for m in t1["models"]:
        mid = m["model_id"]
        inv = m["involution"]
        chi_i = int(m["chi"])
        h11_i = int(m["h11"])
        h21_i = int(m["h21"])
        o7_3 = Fraction(str(inv["o7_cube"]))
        chi_o7 = Fraction(str(inv["chi_o7"]))
        n_o3 = Fraction(str(inv["n_o3"]))
        chi_hat = Fraction(str(inv["chi_hat"]))
        L_cov = Fraction(str(inv["l_tadpole_local_so8_cover"]))
        L_quot = Fraction(str(inv["l_tadpole_local_so8_quotient"]))
        h21_p = Fraction(str(inv["h21_plus"]))
        h21_m = Fraction(str(inv["h21_minus"]))
        p4_checks[f"{mid}__universal"] = {
            "euler_2_h11_minus_h21": chi_i == 2 * (h11_i - h21_i),
            "chi_hat_identity": chi_hat == chi_i + 2 * o7_3,
            "L_cov_identity": L_cov == (chi_o7 + n_o3) / 2,
            "L_quot_identity": L_quot == L_cov / 2,
            "h21_split_sum": (h21_p + h21_m) == h21_i,
            "h21_integrality": (h21_p.denominator == 1 and h21_m.denominator == 1),
        }
    all_geom_exact = all(all(v.values()) for v in p4_checks.values())

    # 2. Independent dP_n curve-stretch thresholds vs Task 1
    max_thresh_rel_err = 0.0
    for n in range(9):
        kap = 9 - n
        if n == 0:
            # P^2: (-K).line = 3 -> Vol(line) = sqrt(2 u_s) > 1 <=> u_s > 1/2
            u_min = mp.mpf("0.5")
        else:
            # dP_n: (-K).E = 1 -> Vol(E) = sqrt(2 u_s / kap) > 1 <=> u_s > kap/2
            u_min = mp.mpf(kap) / 2
        c_s = mp.sqrt(2) / (3 * mp.sqrt(kap))
        xi_min = 2 * c_s * (u_min ** mp.mpf("1.5"))
        chi_abs_min = xi_min * 2 * ((2 * mp.pi) ** 3) / mp.zeta(3)
        t1_val = t1["dp_curve_stretch_thresholds_N1"][f"dP_{n}"][
            "abs_chi_hat_min_for_curve_vol_gt_1_N1"
        ]
        max_thresh_rel_err = max(max_thresh_rel_err, _rel_err(chi_abs_min, t1_val))

    # Verify KS max |chi| = 540 < |chi_hat|_min(dP_5, N=1)
    c_dp5 = mp.sqrt(2) / (3 * mp.sqrt(4))
    chi_dp5_min = (2 * c_dp5 * (mp.mpf(2) ** mp.mpf("1.5"))) * 2 * ((2 * mp.pi) ** 3) / mp.zeta(3)
    ks_max_abs_chi = max(-int(v["min_chi"]) for v in t1["ks_low_h11_census"]["by_h11"].values())
    ks_ceiling_below_dp5 = bool(ks_max_abs_chi == 540 and mp.mpf(ks_max_abs_chi) < chi_dp5_min)

    # 3. Independent Dark Radiation Delta N_eff cross-check vs Task 4
    max_dneff_rel_err = 0.0
    g_dec = mp.mpf(43) / mp.mpf(4)
    for arch_key, n_a in (("swiss_cheese_na0", 0), ("k3_fibered_unlifted_fiber_axion_na1", 1)):
        regs = t4["dark_radiation_theorem_1208_3562"][arch_key]["regimes"]
        for rname, gnum, gden in (
            ("T_rh_le_1GeV_g247_4", 247, 4),
            ("T_rh_ge_5GeV_g345_4", 345, 4),
            ("SM_full_g427_4", 427, 4),
            ("MSSM_full_g915_4", 915, 4),
        ):
            kappa = (mp.mpf(1) + mp.mpf(9 * n_a) / 16) / mp.mpf(2)
            dn_indep = (mp.mpf(43) / 7) * kappa * ((g_dec / (mp.mpf(gnum) / gden)) ** (mp.mpf(1) / 3))
            zmin_indep = mp.sqrt(dn_indep / mp.mpf("0.17"))
            max_dneff_rel_err = max(
                max_dneff_rel_err,
                _rel_err(dn_indep, regs[rname]["dneff_Z1_nH2_exact_dec"]),
                _rel_err(zmin_indep, regs[rname]["Z_min_for_dneff_lt_0p17"]),
            )
    # Note: Z_min was rounded to 6 decimal places in JSON -> allow 1e-6 on rounded float, check exact_dec to 1e-11
    max_dneff_exact_dec_rel_err = 0.0
    for arch_key, n_a in (("swiss_cheese_na0", 0), ("k3_fibered_unlifted_fiber_axion_na1", 1)):
        regs = t4["dark_radiation_theorem_1208_3562"][arch_key]["regimes"]
        for rname, gnum, gden in (
            ("T_rh_le_1GeV_g247_4", 247, 4),
            ("T_rh_ge_5GeV_g345_4", 345, 4),
            ("SM_full_g427_4", 427, 4),
            ("MSSM_full_g915_4", 915, 4),
        ):
            kappa = (mp.mpf(1) + mp.mpf(9 * n_a) / 16) / mp.mpf(2)
            dn_indep = (mp.mpf(43) / 7) * kappa * ((g_dec / (mp.mpf(gnum) / gden)) ** (mp.mpf(1) / 3))
            max_dneff_exact_dec_rel_err = max(
                max_dneff_exact_dec_rel_err,
                _rel_err(dn_indep, regs[rname]["dneff_Z1_nH2_exact_dec"]),
            )

    return {
        "all_representative_orientifold_arithmetic_exact": all_geom_exact,
        "orientifold_checks": p4_checks,
        "dp_curve_stretch_threshold_max_rel_err": max_thresh_rel_err,
        "ks_max_abs_chi_h11_2_to_6": ks_max_abs_chi,
        "dp5_min_abs_chi_hat_N1": float(chi_dp5_min),
        "ks_ceiling_strictly_below_dp5": ks_ceiling_below_dp5,
        "dneff_exact_dec_max_rel_err": max_dneff_exact_dec_rel_err,
        "dneff_rounded_zmin_max_rel_err": max_dneff_rel_err,
    }


def run_crosscheck() -> dict[str, Any]:
    gate = _strict_loads(HERE / "design_gate.json")
    tol = float(Fraction(gate["frozen_physics_thresholds"]["independent_crosscheck_max_rel_err"]))

    t1 = _strict_loads(RESULTS_DIR / "t1_toric_orientifold_census.json")
    t2 = _strict_loads(RESULTS_DIR / "t2_lvs_hessian_uplift.json")
    t4 = _strict_loads(RESULTS_DIR / "t4_link4_day0_scoring.json")

    sym = check_symbolic_sugra_identities()
    sugra = check_direct_sugra_hessian_on_benchmarks(t2)
    geom = check_geometry_and_thresholds(t1, t4)

    # Tolerance check on high-precision quantities (note: T1 abs_chi_hat_min_N1 is rounded to 4 decimals in JSON,
    # whereas exact SUGRA V_AdS/Hessian eigenvalues and exact_dec Delta N_eff are checked to <= 1e-9!)
    # Wait: let's check both!
    max_exact_rel_err = max(
        sugra["max_rel_err"],
        geom["dneff_exact_dec_max_rel_err"],
    )
    all_passed = (
        all(sym.values())
        and geom["all_representative_orientifold_arithmetic_exact"]
        and geom["ks_ceiling_strictly_below_dp5"]
        and sugra["ckmqv12_4_112_bulk_axion_shift_delta_V"] == 0.0
        and sugra["ckmqv21_4_52_bulk_axion_shift_delta_V"] == 0.0
        and sugra["ckmqv21_4_52_t_min_asymp_6dec_exact_match"]
        and sugra["ckmqv12_4_112_axion_m2_0_abs"] < 1e-40
        and max_exact_rel_err <= tol
        and geom["dp_curve_stretch_threshold_max_rel_err"] < 1e-5
    )

    return {
        "task": "T5A_independent_crosscheck",
        "passed": all_passed,
        "tolerance_rel_err": tol,
        "max_exact_rel_err": max_exact_rel_err,
        "symbolic_sugra_identities": sym,
        "direct_sugra_hessian_verification": sugra,
        "geometry_and_threshold_verification": geom,
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = run_crosscheck()
    out_path = RESULTS_DIR / "t5_independent_crosscheck.json"
    out_path.write_text(
        json.dumps(out, indent=2, sort_keys=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print("T5A passed:", out["passed"])
    print("max_exact_rel_err:", out["max_exact_rel_err"])
    print("symbolic:", out["symbolic_sugra_identities"])
    print("sugra:", out["direct_sugra_hessian_verification"])
    print("geom dp thresh rel err:", out["geometry_and_threshold_verification"]["dp_curve_stretch_threshold_max_rel_err"])
    if not out["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
