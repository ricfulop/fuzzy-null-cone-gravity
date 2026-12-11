"""Pillar M1: Single 4D Palatini-Holst + C1a-N1 action and exact symbolic axial-torsion corner-to-bulk bridge."""
from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path

from scipy.optimize import brentq
import sympy as sp

from verdict import DESIGN, HERE, canonical_bytes, parse, require, verify_local_sources

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "pillar_m1.json"


def _build_eps4() -> dict[tuple[int, int, int, int], int]:
    eps: dict[tuple[int, int, int, int], int] = {}
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        eps[perm] = 1 if (inv % 2 == 0) else -1
    return eps


def _verify_c1a_n1_matter_content(repo: Path) -> dict:
    card = parse(
        (repo / "exploratory/wave51_unified_desert_cosmo_r5/results/toe_parameter_card.json").read_bytes()
    )
    uv = card["uv_spectrum"]
    ms = card["mass_spectrum_GeV"]
    cp = card["canonical_parameters"]

    # Exact C1a-N1 field sectors: (name, threshold_GeV, N_S, N_W, N_V, xi_sum)
    sectors = [
        {"name": "SM_gauge_bosons", "threshold_GeV": 0.0, "N_S": 0, "N_W": 0, "N_V": 12, "xi_sum": 0.0},
        {"name": "SM_Higgs_doublet_H", "threshold_GeV": 125.20, "N_S": 4, "N_W": 0, "N_V": 0, "xi_sum": 4.0 * float(cp["xi_H"])},
        {"name": "SM_Weyl_45", "threshold_GeV": 91.1876, "N_S": 0, "N_W": 45, "N_V": 0, "xi_sum": 0.0},
        {"name": "RH_neutrinos_3_nuR", "threshold_GeV": 91.1876, "N_S": 0, "N_W": 3, "N_V": 0, "xi_sum": 0.0},
        {"name": "Real_singlet_S", "threshold_GeV": float(cp["M_S"]), "N_S": 1, "N_W": 0, "N_V": 0, "xi_sum": 1.0 * float(cp["xi_S"])},
        {"name": "Complex_doublet_Phi1", "threshold_GeV": float(cp["M_Phi1"]), "N_S": 4, "N_W": 0, "N_V": 0, "xi_sum": 0.0},
        {"name": "Two_Dirac_VL_D", "threshold_GeV": float(ms["M_D"]), "N_S": 0, "N_W": 12, "N_V": 0, "xi_sum": 0.0},
        {"name": "Complex_doublet_Phi2", "threshold_GeV": float(cp["M_Phi2"]), "N_S": 4, "N_W": 0, "N_V": 0, "xi_sum": 0.0},
        {"name": "Two_Dirac_VL_Q", "threshold_GeV": float(ms["M_Q"]), "N_S": 0, "N_W": 24, "N_V": 0, "xi_sum": 0.0},
        {"name": "Complex_PQ_scalar_P", "threshold_GeV": float(ms["M_PQ_radial"]), "N_S": 2, "N_W": 0, "N_V": 0, "xi_sum": 0.0},
    ]

    for row in sectors:
        row["N_D_equiv"] = row["N_W"] / 2.0
        row["B_dof"] = row["N_S"] + 2 * row["N_V"]
        row["F_dof"] = 2 * row["N_W"]
        row["W_contrib"] = row["N_S"] + 3 * row["N_W"] + 12 * row["N_V"]

    sm48_sectors = sectors[:4]
    sm48_N_S = sum(r["N_S"] for r in sm48_sectors)
    sm48_N_W = sum(r["N_W"] for r in sm48_sectors)
    sm48_N_V = sum(r["N_V"] for r in sm48_sectors)
    sm48_W = sum(r["W_contrib"] for r in sm48_sectors)
    require(sm48_N_S == 4 and sm48_N_W == 48 and sm48_N_V == 12 and sm48_W == 292, "SM48 counts mismatch")

    N_S = sum(r["N_S"] for r in sectors)
    N_W = sum(r["N_W"] for r in sectors)
    require(N_W % 2 == 0, "N_W must be even for pure-Dirac pairing")
    N_D = N_W // 2
    N_V = sum(r["N_V"] for r in sectors)
    B = sum(r["B_dof"] for r in sectors)
    F = sum(r["F_dof"] for r in sectors)
    W = sum(r["W_contrib"] for r in sectors)
    gstar_UV = B + 7.0 * F / 8.0
    supertrace_UV = B - F
    xi_sum_total = sum(r["xi_sum"] for r in sectors)

    # Exact cross-check against archived Wave 51 C1a-N1 parameter card
    require(B == int(uv["UV_bosonic_dof"]) == 39, "UV_bosonic_dof mismatch")
    require(F == int(uv["UV_fermionic_dof"]) == 168, "UV_fermionic_dof mismatch")
    require(W == int(uv["W"]) == 411, "W mismatch")
    require(abs(gstar_UV - float(uv["gstar_UV"])) < 1e-12 and gstar_UV == 186.0, "gstar_UV mismatch")
    require(supertrace_UV == int(uv["supertrace_UV"]) == -129, "supertrace_UV mismatch")

    # Build cumulative threshold staircase
    thresholds_GeV = [
        ("M_Z", 91.1876),
        ("M_S", float(cp["M_S"])),
        ("M_Phi1", float(cp["M_Phi1"])),
        ("M_D", float(ms["M_D"])),
        ("M_Phi2", float(cp["M_Phi2"])),
        ("M_Q", float(ms["M_Q"])),
        ("M_PQ_radial", float(ms["M_PQ_radial"])),
        ("f_a", float(cp["f_a"])),
        ("M_U", float(ms["M_U"])),
        ("Lambda_sp", float(uv["Lambda_sp_W48"])),
    ]
    staircase = []
    for label, mu in thresholds_GeV:
        active = [r for r in sectors if r["threshold_GeV"] <= mu + 1e-6]
        ns = sum(r["N_S"] for r in active)
        nw = sum(r["N_W"] for r in active)
        nd = nw / 2.0
        nv = sum(r["N_V"] for r in active)
        b_c = ns + 2 * nv
        f_c = 2 * nw
        xi_c = sum(r["xi_sum"] for r in active)
        staircase.append({
            "label": label,
            "scale_GeV": mu,
            "N_S": ns,
            "N_W": nw,
            "N_D": nd,
            "N_V": nv,
            "B": b_c,
            "F": f_c,
            "W": ns + 3 * nw + 12 * nv,
            "gstar": b_c + 7.0 * f_c / 8.0,
            "Str_M0": b_c - f_c,
            "B_mat_minimal": ns + 2.0 * nd - 4.0 * nv,
            "B_mat_nonminimal": (ns - 6.0 * xi_c) + 2.0 * nd - 4.0 * nv,
            "xi_sum": xi_c,
        })

    return {
        "N_S": N_S,
        "N_W": N_W,
        "N_D": N_D,
        "N_V": N_V,
        "B": B,
        "F": F,
        "W": W,
        "SM48_W": sm48_W,
        "gstar_UV": gstar_UV,
        "supertrace_UV": supertrace_UV,
        "xi_H": float(cp["xi_H"]),
        "xi_S": float(cp["xi_S"]),
        "xi_sum_total": xi_sum_total,
        "sectors": sectors,
        "threshold_staircase": staircase,
    }


def _symbolic_derivations() -> dict:
    gamma = sp.Symbol("gamma", nonzero=True)
    alpha_H = sp.Symbol("alpha_H", real=True)
    G_N, hbar, ell_P, A, R_s, E_max = sp.symbols("G_N hbar ell_P A R_star E_max", positive=True)
    gamma_0, gamma_J, gamma_eta1, a_bar = sp.symbols("gamma_0 gamma_J gamma_eta1 a_bar", positive=True)
    k_sym = sp.Symbol("k", positive=True)
    E_i, dG_i, dK_i = sp.symbols("E_i dGamma_i dK_i", real=True)
    T_vec, S_vec, J5 = sp.symbols("T S J_5", real=True)

    # 1. Exact 6D Lorentzian bivector Holst operator P(gamma) = star - (1/gamma) I_6
    eps4 = _build_eps4()
    pairs = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]
    eta_diag = [-1, 1, 1, 1]
    star_mat = sp.zeros(6, 6)
    for r_idx, (I, J) in enumerate(pairs):
        for c_idx, (K, L) in enumerate(pairs):
            val = eps4.get((I, J, K, L), 0) * eta_diag[K] * eta_diag[L]
            star_mat[r_idx, c_idx] = val
    star_sq_err = int(sp.simplify((star_mat * star_mat + sp.eye(6)).norm()))
    P_holst = star_mat - (1 / gamma) * sp.eye(6)
    det_P = sp.factor(P_holst.det())
    expected_det = (gamma**2 + 1) ** 3 / gamma**6
    det_residual = sp.simplify(det_P - expected_det)
    proj_plus = sp.simplify((star_mat + sp.I * sp.eye(6)) / (2 * sp.I))
    proj_idem_err = int((proj_plus * proj_plus - proj_plus).norm())
    proj_rank = int(proj_plus.rank())
    holst_det_identity_zero = (star_sq_err == 0 and det_residual == 0 and proj_idem_err == 0 and proj_rank == 3)

    # 2. Time-gauge symplectic potential and 2D isolated-horizon SU(2)_k CS level R4
    theta_pal = (2 * E_i * dK_i) / (16 * sp.pi * G_N)
    theta_holst = ((2 / gamma) * E_i * dG_i) / (16 * sp.pi * G_N)
    theta_bi = E_i * (dG_i + gamma * dK_i) / (8 * sp.pi * G_N * gamma)
    theta_diff = sp.simplify((theta_pal + theta_holst) - theta_bi)

    # Matching (1 / (8 pi G_N gamma hbar)) * (-k / (2 pi))^{-1} <-> -k / (4 pi):
    # With F^i|_S = -(2 pi / k) Sigma^i|_S and bulk symplectic form (1/(8 pi gamma ell_P^2)) int delta Sigma ^ delta A,
    # the isolated horizon boundary condition fixes (1 / (8 pi gamma ell_P^2)) * (2 A) = k / (2 pi)?
    # Specifically: Omega_bdy = -(k / (4 pi)) int delta A ^ delta A, while substituting Sigma = -(k / (2 pi)) F gives
    # Omega_CS_coeff = A / (4 pi gamma ell_P^2). Verify exact Brown-York ceiling equivalence:
    k_of_A = A / (4 * sp.pi * gamma * ell_P**2)
    k_BY = sp.simplify(k_of_A.subs({A: 4 * sp.pi * R_s**2, R_s: G_N * E_max, ell_P: sp.sqrt(G_N * hbar)}))
    k_BY_expected = G_N * E_max**2 / (gamma * hbar)
    cs_level_diff = sp.simplify(k_BY - k_BY_expected)
    symplectic_cs_level_identity_zero = (theta_diff == 0 and cs_level_diff == 0)

    # 3. Exact U_q(sl_2)_k spin-1/2 area gap and k -> inf limit
    def q_int(x_expr):
        return sp.sin(sp.pi * x_expr / (k_sym + 2)) / sp.sin(sp.pi / (k_sym + 2))

    a_half_q = 8 * sp.pi * gamma * ell_P**2 * sp.sqrt(q_int(sp.Rational(1, 2)) * q_int(sp.Rational(3, 2)))
    a_half_inf = sp.simplify(sp.limit(a_half_q, k_sym, sp.oo))
    a_half_expected = 4 * sp.sqrt(3) * sp.pi * gamma * ell_P**2
    area_gap_limit_diff = sp.simplify(a_half_inf - a_half_expected)
    # Leading finite-k O(1/(k+2)^2) expansion of [1/2]_q [3/2]_q
    u = sp.Symbol("u", positive=True)
    prod_u = (sp.sin(sp.pi * u / 2) * sp.sin(3 * sp.pi * u / 2)) / (sp.sin(sp.pi * u) ** 2)
    prod_series = sp.series(prod_u, u, 0, 5).removeO()
    area_gap_large_k_limit_zero = (area_gap_limit_diff == 0)

    # 4. Exact algebraic elimination of non-propagating axial torsion (T_mu, S_mu)
    L_torsion = (
        (1 / (16 * sp.pi * G_N))
        * (-sp.Rational(2, 3) * T_vec**2 + sp.Rational(1, 24) * S_vec**2 - (1 / (3 * gamma)) * T_vec * S_vec)
        - sp.Rational(1, 8) * S_vec * J5
        - (alpha_H / 2) * T_vec * J5
    )
    eq_T = sp.diff(L_torsion, T_vec)
    eq_S = sp.diff(L_torsion, S_vec)
    sol = sp.solve([eq_T, eq_S], [T_vec, S_vec], dict=True)
    require(len(sol) == 1, "expected unique algebraic torsion solution")
    T_sol = sp.simplify(sol[0][T_vec])
    S_sol = sp.simplify(sol[0][S_vec])

    # Hessian determinant of quadratic torsion block
    H_torsion = sp.hessian(L_torsion, (T_vec, S_vec))
    det_H_torsion = sp.factor(H_torsion.det())
    det_H_expected = -(gamma**2 + 1) / (2304 * sp.pi**2 * G_N**2 * gamma**2)
    det_H_diff = sp.simplify(det_H_torsion - det_H_expected)

    L_4psi = sp.factor(sp.simplify(L_torsion.subs({T_vec: T_sol, S_vec: S_sol})))
    L_4psi_target = (
        -sp.Rational(3, 2) * sp.pi * G_N * (gamma**2 / (gamma**2 + 1)) * (1 - 2 * alpha_H / gamma - alpha_H**2) * J5**2
    )
    torsion_elim_diff = sp.simplify(L_4psi - L_4psi_target)
    torsion_elimination_identity_zero = (torsion_elim_diff == 0 and det_H_diff == 0)

    # Limiting checks:
    L_minimal = sp.simplify(L_4psi.subs(alpha_H, 0))
    L_minimal_target = -sp.Rational(3, 2) * sp.pi * G_N * (gamma**2 / (gamma**2 + 1)) * J5**2
    minimal_diff = sp.simplify(L_minimal - L_minimal_target)
    pref_min = gamma**2 / (gamma**2 + 1)
    dpref_dgamma2 = sp.simplify(sp.diff(pref_min.subs(gamma**2, sp.Symbol("x", positive=True)), sp.Symbol("x", positive=True)))
    minimal_limit_identity_zero = (minimal_diff == 0)

    L_ec = sp.simplify(sp.limit(L_minimal, gamma, sp.oo))
    L_ec_target = -sp.Rational(3, 2) * sp.pi * G_N * J5**2
    ec_diff = sp.simplify(L_ec - L_ec_target)
    einstein_cartan_limit_identity_zero = (ec_diff == 0)

    # Self-dual Ashtekar poles at gamma = +-I
    det_at_i = sp.simplify(det_H_torsion.subs(gamma, sp.I))
    det_at_mi = sp.simplify(det_H_torsion.subs(gamma, -sp.I))
    res_at_i = sp.residue(pref_min, gamma, sp.I)
    res_at_mi = sp.residue(pref_min, gamma, -sp.I)
    self_dual_pole_verified = (
        det_at_i == 0 and det_at_mi == 0 and res_at_i == sp.I / 2 and res_at_mi == -sp.I / 2
    )

    # Mercuri / Nieh-Yan fine-tuned cancellation at alpha_H = -1 / gamma
    L_ny = sp.simplify(L_4psi.subs(alpha_H, -1 / gamma))
    ny_diff = sp.simplify(L_ny - L_ec_target)
    nieh_yan_cancellation_identity_zero = (ny_diff == 0)

    # 5. Exact radius-independence of Omega_c^2 under extensive puncture scaling
    A_star_s = 4 * sp.pi * R_s**2
    N_punc_s = A_star_s / a_bar
    gamma_eta_eff = N_punc_s * gamma_eta1
    Omega_c_sq = sp.simplify((gamma_0**2 * gamma_J * gamma_eta_eff) / (4 * R_s**2))
    Omega_c_sq_target = sp.pi * gamma_0**2 * gamma_J * gamma_eta1 / a_bar
    omega_diff = sp.simplify(Omega_c_sq - Omega_c_sq_target)
    dOmega_dR = sp.simplify(sp.diff(Omega_c_sq, R_s))
    omega_c_radius_invariance_zero = (omega_diff == 0 and dOmega_dR == 0)

    symbolic_bridge_exact = all([
        holst_det_identity_zero,
        symplectic_cs_level_identity_zero,
        area_gap_large_k_limit_zero,
        torsion_elimination_identity_zero,
        minimal_limit_identity_zero,
        einstein_cartan_limit_identity_zero,
        self_dual_pole_verified,
        nieh_yan_cancellation_identity_zero,
        omega_c_radius_invariance_zero,
    ])

    return {
        "holst_det_formula": str(det_P),
        "holst_det_identity_zero": holst_det_identity_zero,
        "symplectic_cs_level_formula": str(k_of_A),
        "symplectic_cs_level_BY_formula": str(k_BY),
        "symplectic_cs_level_identity_zero": symplectic_cs_level_identity_zero,
        "area_gap_q_formula": str(a_half_q),
        "area_gap_large_k_limit": str(a_half_inf),
        "q_product_series_in_u": str(prod_series),
        "area_gap_large_k_limit_zero": area_gap_large_k_limit_zero,
        "torsion_T_sol": str(T_sol),
        "torsion_S_sol": str(S_sol),
        "torsion_hessian_det": str(det_H_torsion),
        "L_4psi_formula": str(L_4psi),
        "torsion_elimination_identity_zero": torsion_elimination_identity_zero,
        "L_4psi_minimal_formula": str(L_minimal),
        "d_prefactor_d_gamma2": str(dpref_dgamma2),
        "minimal_limit_identity_zero": minimal_limit_identity_zero,
        "L_4psi_einstein_cartan_formula": str(L_ec),
        "einstein_cartan_limit_identity_zero": einstein_cartan_limit_identity_zero,
        "self_dual_pole_residue_plus_i": str(res_at_i),
        "self_dual_pole_residue_minus_i": str(res_at_mi),
        "self_dual_pole_verified": self_dual_pole_verified,
        "L_4psi_nieh_yan_formula": str(L_ny),
        "nieh_yan_cancellation_identity_zero": nieh_yan_cancellation_identity_zero,
        "Omega_c_sq_formula": str(Omega_c_sq),
        "d_Omega_c_sq_d_R": str(dOmega_dR),
        "omega_c_radius_invariance_zero": omega_c_radius_invariance_zero,
        "symbolic_bridge_exact": symbolic_bridge_exact,
    }


def _solve_canonical_barbero_immirzi() -> dict:
    # Exact isolated-horizon area-law condition in large-k limit:
    #   U(1) / Meissner projection: sum_{2j=1}^inf 2 * exp(-2 pi gamma sqrt(j(j+1))) = 1
    #   SU(2) full degeneracy:      sum_{2j=1}^inf (2j+1) * exp(-2 pi gamma sqrt(j(j+1))) = 1
    def z_u1(g: float) -> float:
        return sum(2.0 * math.exp(-2.0 * math.pi * g * math.sqrt(0.5 * tj * (0.5 * tj + 1.0))) for tj in range(1, 200)) - 1.0

    def z_su2(g: float) -> float:
        return sum((tj + 1.0) * math.exp(-2.0 * math.pi * g * math.sqrt(0.5 * tj * (0.5 * tj + 1.0))) for tj in range(1, 200)) - 1.0

    g_u1 = float(brentq(z_u1, 0.1, 0.5, xtol=1e-15, rtol=1e-15))
    g_su2 = float(brentq(z_su2, 0.1, 0.5, xtol=1e-15, rtol=1e-15))

    def mean_area_over_ellP2(g: float, mode: str) -> float:
        num = 0.0
        den = 0.0
        for tj in range(1, 200):
            j = 0.5 * tj
            area_j = 8.0 * math.pi * g * math.sqrt(j * (j + 1.0))
            deg = 2.0 if mode == "U1" else float(tj + 1)
            w = deg * math.exp(-0.25 * area_j)
            num += w * area_j
            den += w
        return num / den

    a_half_u1 = 4.0 * math.sqrt(3.0) * math.pi * g_u1
    a_half_su2 = 4.0 * math.sqrt(3.0) * math.pi * g_su2
    a_bar_u1 = mean_area_over_ellP2(g_u1, "U1")
    a_bar_su2 = mean_area_over_ellP2(g_su2, "SU2")

    return {
        "gamma_0_U1": g_u1,
        "gamma_0_SU2": g_su2,
        "a_half_over_ellP2_U1": a_half_u1,
        "a_half_over_ellP2_SU2": a_half_su2,
        "a_bar_thermal_over_ellP2_U1": a_bar_u1,
        "a_bar_thermal_over_ellP2_SU2": a_bar_su2,
        "prefactor_minimal_U1": (g_u1**2) / (g_u1**2 + 1.0),
        "prefactor_minimal_SU2": (g_su2**2) / (g_su2**2 + 1.0),
    }


def compute_m1(repo: Path = REPO) -> dict:
    verify_local_sources(repo)
    matter = _verify_c1a_n1_matter_content(repo)
    sym = _symbolic_derivations()
    bi = _solve_canonical_barbero_immirzi()

    require(sym["symbolic_bridge_exact"], "M1 symbolic derivations failed")
    require(abs(bi["gamma_0_U1"] - float(DESIGN["canonical_gamma_values"]["U1"])) < 1e-6, "gamma_0_U1 drift")
    require(abs(bi["gamma_0_SU2"] - float(DESIGN["canonical_gamma_values"]["SU2"])) < 1e-5, "gamma_0_SU2 drift")

    return {
        "matter_content": matter,
        "symbolic_proofs": sym,
        "barbero_immirzi": bi,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()

    doc = compute_m1(args.repo.resolve())
    encoded = canonical_bytes(doc)
    RESULTS.mkdir(exist_ok=True)
    if args.check:
        require(OUT.read_bytes() == encoded, "pillar_m1.json replay drift")
    else:
        OUT.write_bytes(encoded)
    m = doc["matter_content"]
    bi = doc["barbero_immirzi"]
    print(
        f"Pillar M1 {'verified' if args.check else 'computed'}: "
        f"(N_S={m['N_S']}, N_W={m['N_W']}, N_D={m['N_D']}, N_V={m['N_V']}), "
        f"W={m['W']}, g*_UV={m['gstar_UV']:.1f}, Str(M^0)={m['supertrace_UV']}, "
        f"symbolic_exact={doc['symbolic_proofs']['symbolic_bridge_exact']}, "
        f"gamma_0(U1)={bi['gamma_0_U1']:.6f}, gamma_0(SU2)={bi['gamma_0_SU2']:.6f}."
    )


if __name__ == "__main__":
    main()
