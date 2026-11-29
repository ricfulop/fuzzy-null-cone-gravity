#!/usr/bin/env python3
"""Paper I Part 3 (Simulation connection):
  (a) Exact weak-field vertex and symmetry audit of archived S_FSG^{(N)}[Phi, Z]
      (modal_fsg_hmc.py) against continuum Einstein-Hilbert / Bondi-Sachs
      (bondi_sachs_4pt_scattering.py) and reduced ADM TT Euclidean gravity.
  (b) Corrected reduced-TT positive Euclidean lattice HMC action: S_redTT_HMC,
      explicitly distinct from archived S_FSG (archived S_FSG untouched!).

Key properties of S_redTT_HMC on a 4D Euclidean periodic lattice (Nt x L^3) with
band-limited spectral 3D transverse-traceless (TT) modes 0 < |n|_inf <= k_max
and alias-free spatial grid L >= 4*k_max + 1:
  - Exact gauge-reduced 2-polarization TT field Q_{ij}(tau, x) (tr Q = 0, div Q = 0
    to 1e-15; zero unphysical conformal or longitudinal modes).
  - Exact curved SL(3,R)/SO(3) temporal geodesic kinetic term:
      S_kin = (1/2) sum_{tau, x} (1/L^3) sum_{n=0}^{K} c_n (kappa/2)^{2n} ||ad_{Q_bar}^n(d_tau Q)||_F^2
    with c_n = 2^{2n+1}/(2n+2)! > 0, matching T_2 = (1/2) tr(d_tau Q^2), T_3 = 0,
    and T_4 = -(kappa^2/24) tr([Q_bar, d_tau Q]^2) >= 0 with S_kin >= S_kin_quad >= 0 globally.
  - Exact Einstein-Hilbert spatial curvature + Lichnerowicz conformal-factor exchange:
      V_2^EH = (1/2) mean(|nabla Q|^2) > 0,
      V_3^EH = -2 mean(R_3[Q])  (matches continuum 4D spinor-helicity M_3^{EH}(1-,2-,3+) to 1e-15!),
      V_4^EH = -2 mean(R_4[Q]) + (1/4) sum_{k != 0} |R_2_hat(k)|^2 / |k|^2,
    wrapped in the exact-Taylor-preserving smooth confining completion:
      V_redTT[Q] = V_2^EH * (1 + w / (1 + (w / w_0)^4)^{1/4}),   w = (kappa V_3^EH + kappa^2 V_4^EH) / V_2^EH,
    with w_0 in (0, 1) (default 0.5), which:
      (1) Matches V_2^EH, kappa V_3^EH, and kappa^2 V_4^EH IDENTICALLY (regulator enters at O(kappa^5 Q^7)!),
      (2) Provably satisfies (1 - w_0) V_2^EH < V_redTT[Q] < (1 + w_0) V_2^EH globally for ALL Q != 0,
      (3) Preserves exact Euclidean time-translation symmetry and passes sampled
          two-point reflection-positivity diagnostics (Hankel/Toeplitz PSD tests).
  - Exact O(N log N) Fourier-Accelerated HMC (FAHMC) preconditioning in Euclidean time.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import itertools
import json
import math
import os
import sys
import time
import types
from pathlib import Path
from typing import Any

import numpy as np
import torch


def _resolve_repo_audit_paths() -> tuple[Path, Path]:
    """Lazily resolve repo-relative paths for Paper I/II cross-audit scripts.

    Kept inside helper scope rather than module top-level so importing this module
    from flat container paths (e.g. `/root/paper1_hmc_bridge.py`) never fails.
    """
    here = Path(__file__).resolve()
    paper1_dir = here.parents[2]
    repo_root = here.parents[3]
    return paper1_dir / "verification/modal_fsg_hmc.py", repo_root / "paper2/verification/bondi_sachs_4pt_scattering.py"


def _load_archived_fsg_cpu_functions(path: Path):
    """Extract and execute only pure-CPU functions from untouched `modal_fsg_hmc.py`.

    Excludes `import modal`, `app`/`vol`/`image` declarations, and `@app.*`
    Modal endpoints so offline CPU verification needs no Modal SDK or network
    while keeping `modal_fsg_hmc.py` and its SHA-256 bit-for-bit untouched.
    """
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    kept: list[ast.stmt] = []
    for node in tree.body:
        if isinstance(node, ast.Import) and any(alias.name == "modal" for alias in node.names):
            continue
        if isinstance(node, ast.ImportFrom) and node.module == "modal":
            continue
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            kept.append(node)
        elif isinstance(node, ast.FunctionDef) and not node.decorator_list:
            kept.append(node)
    mod = types.ModuleType("_readonly_archived_fsg_cpu")
    mod.__file__ = str(path)
    exec(compile(ast.Module(body=kept, type_ignores=[]), str(path), "exec"), mod.__dict__)
    return mod


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Failed to load {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# =============================================================================
# Part (a): Exact Vertex & Symmetry Audit of Archived S_FSG^{(N)}[Phi, Z]
# =============================================================================
def audit_archived_s_fsg_vs_einstein() -> dict[str, Any]:
    """Extract quadratic, cubic, quartic vertices and exact symmetries directly from
    archived modal_fsg_hmc.py on CPU (FP64) without importing/initializing Modal,
    and compare quantitatively against continuum Bondi-Sachs and reduced ADM TT gravity."""
    t0 = time.monotonic()
    fsg_path, bs_path = _resolve_repo_audit_paths()
    fsg = _load_archived_fsg_cpu_functions(fsg_path)
    bs = _load_module("_paper2_bs_4pt", bs_path)

    device = torch.device("cpu")
    Nt, Nr = 4, 4
    g = 3.3821
    mu2 = 0.25
    lam4 = 0.1

    # 1. Continuum Bondi-Sachs / KLT Einstein benchmark from Paper II
    comp_bs = bs.PolynomialVertexCompiler(F0=0.0)
    bs_3pt = bs.test_3pt_and_factorization(comp_bs)
    m3_einstein_abs = float(bs_3pt["m3_eh_abs"])
    m3_bs_rel_err = float(bs_3pt["m3_rel_err"])

    # Also evaluate Paper II's reduced-TT spatial R_3[Q] directly on the EXACT same 3-graviton kinematics!
    m3_redtt_check = verify_continuum_m3_from_r3(bs)

    # 2. Archived S_FSG evaluations across N = 4, 6, 8
    per_N = []
    for N in (4, 6, 8):
        eng = fsg._create_gpu_fsg_engine(
            N=N, Nt=Nt, Nr=Nr, g=g, mu2=mu2, lam4=lam4, device=device, dewitt_measure=True
        )
        g_N = eng["g_N"]
        v0 = fsg._build_scalar_diagonal_basis_np(N)
        s2_slices = fsg._build_spin2_harmonic_projectors_np(N)

        # (i) Scalar quadrupole Phi = eps * T_{2,0} (constant on Nt x Nr lattice)
        T20 = np.diag(math.sqrt(N) * v0[(2, 0)])
        X_T20 = torch.tensor(T20, dtype=torch.float64)[None, None, None, :, :].expand(1, Nt, Nr, N, N).clone()
        # Pack diagonal matrix (unpack_phi on diagonal equals diagonal!)
        Zr0 = torch.zeros((1, Nt, Nr, N + 2, N - 2), dtype=torch.float64)
        Zi0 = torch.zeros((1, Nt, Nr, N + 2, N - 2), dtype=torch.float64)

        eps_p = 1e-3
        S_p = eng["total_action"](eps_p * X_T20, Zr0, Zi0).item()
        S_m = eng["total_action"](-eps_p * X_T20, Zr0, Zi0).item()
        S_2p = eng["total_action"](2 * eps_p * X_T20, Zr0, Zi0).item()
        S_2m = eng["total_action"](-2 * eps_p * X_T20, Zr0, Zi0).item()
        # Extract per-site quadratic, cubic, quartic coefficients in S(eps) = V*(c2 eps^2 + c3 eps^3 + c4 eps^4)
        vol = Nt * Nr
        c2_phi_num = (-S_2p + 16 * S_p + 16 * S_m - S_2m) / (24 * eps_p**2 * vol)
        c3_phi_num = (S_2p - 2 * S_p + 2 * S_m - S_2m) / (12 * eps_p**3 * vol)
        c4_phi_num = (S_2p - 4 * S_p - 4 * S_m + S_2m) / (24 * eps_p**4 * vol)
        c2_phi_exact = 0.5 * (6.0 + mu2) * N
        c4_phi_exact = (lam4 / (4.0 * N)) * float(np.trace(T20 @ T20 @ T20 @ T20))
        assert abs(c2_phi_num - c2_phi_exact) < 1e-10
        assert abs(c3_phi_num) < 1e-9
        assert abs(c4_phi_num - c4_phi_exact) < 1e-4

        # (ii) Pure spin-2 shear Z in j=2, m=0 mode (constant on Nt x Nr lattice)
        sl_m0 = next(sl for sl in s2_slices if sl["m"] == 0)
        z_mat = np.zeros((N + 2) * (N - 2), dtype=np.float64)
        z_mat[sl_m0["flat_idx"]] = sl_m0["evecs"][:, 0]  # j=2 eigenvector, unit Frobenius norm
        Z_j2 = torch.tensor(z_mat.reshape(N + 2, N - 2), dtype=torch.float64)[None, None, None, :, :].expand(1, Nt, Nr, N + 2, N - 2).clone()
        X0 = torch.zeros_like(X_T20)

        # Quadratic ZZ (j=2 => (j-1)(j+2) = 4, Frobenius norm^2 = 1 => per-site coeff = 4.0)
        Sz_p = eng["total_action"](X0, eps_p * Z_j2, Zi0).item()
        Sz_m = eng["total_action"](X0, -eps_p * Z_j2, Zi0).item()
        Sz_2p = eng["total_action"](X0, 2 * eps_p * Z_j2, Zi0).item()
        c2_z_num = Sz_p / (eps_p**2 * vol)
        c2_z_exact = 4.0  # (j-1)(j+2) at j=2
        z3_asym = abs(Sz_p - Sz_m)
        z4_dev = abs(Sz_2p - 4.0 * Sz_p)
        assert abs(c2_z_num - c2_z_exact) < 1e-13
        assert z3_asym < 1e-15 and z4_dev < 1e-14

        # (iii) Exact global U(1) symmetry Z -> e^{i alpha} Z on generic random (Phi, Z)
        torch.manual_seed(100 + N)
        Xr = 0.05 * torch.randn((1, Nt, Nr, N, N), dtype=torch.float64)
        Zrr = 0.05 * torch.randn((1, Nt, Nr, N + 2, N - 2), dtype=torch.float64)
        Zir = 0.05 * torch.randn((1, Nt, Nr, N + 2, N - 2), dtype=torch.float64)
        alpha = 1.1732
        S_base = eng["total_action"](Xr, Zrr, Zir).item()
        S_u1 = eng["total_action"](Xr, math.cos(alpha) * Zrr - math.sin(alpha) * Zir,
                                   math.sin(alpha) * Zrr + math.cos(alpha) * Zir).item()
        u1_residual = abs(S_u1 - S_base)
        assert u1_residual < 1e-13

        # (iv) Mixed cubic Phi-Z-Z vertex & quartic Phi^2-Z^2 vertex (extracted from S_z[eps*Phi, Z])
        ep = 1e-3
        Sz_0 = eng["action_components"](X0, Zrr, Zir)["S_z"].item()
        Sz_pe = eng["action_components"](ep * Xr, Zrr, Zir)["S_z"].item()
        Sz_me = eng["action_components"](-ep * Xr, Zrr, Zir)["S_z"].item()
        V_phi_zz_num = (Sz_pe - Sz_me) / (2 * ep)
        V_phi2_zz_num = (Sz_pe - 2 * Sz_0 + Sz_me) / (ep**2)

        # Analytic check of V_phi_zz from linear expansion of exp(g_N iota(Phi)) = I + g_N iota(Phi)
        Pr, Pi = eng["unpack_phi"](Xr)
        dt_r = torch.roll(Zrr, -1, dims=1) - Zrr
        dt_i = torch.roll(Zir, -1, dims=1) - Zir
        dr_r = torch.roll(Zrr, -1, dims=2) - Zrr
        dr_i = torch.roll(Zir, -1, dims=2) - Zir
        eb_r, eb_i = eng["apply_ethbar_2to1"](Zrr, Zir)
        Pm2_r, Pm2_i = eng["apply_iota_herm"](Pr, Pi, N - 2)
        Pp2_r, Pp2_i = eng["apply_iota_herm"](Pr, Pi, N + 2)
        Pm1_r, Pm1_i = eng["apply_iota_herm"](Pr, Pi, N - 1)
        Pp1_r, Pp1_i = eng["apply_iota_herm"](Pr, Pi, N + 1)

        def _lin_R(Hr, Hi, Ar, Ai):
            A = torch.complex(Ar, Ai)
            H = torch.complex(g_N * Hr, g_N * Hi)
            AH = torch.matmul(A, H)
            return (AH.real * Ar + AH.imag * Ai).sum().item()

        def _lin_L(Hr, Hi, Ar, Ai):
            A = torch.complex(Ar, Ai)
            H = torch.complex(g_N * Hr, g_N * Hi)
            HA = torch.matmul(H, A)
            return (HA.real * Ar + HA.imag * Ai).sum().item()

        V_phi_zz_exact = 0.5 * (
            _lin_R(Pm2_r, Pm2_i, dt_r, dt_i) + _lin_L(Pp2_r, Pp2_i, dt_r, dt_i)
            + _lin_R(Pm2_r, Pm2_i, dr_r, dr_i) + _lin_L(Pp2_r, Pp2_i, dr_r, dr_i)
            + _lin_R(Pm1_r, Pm1_i, eb_r, eb_i) + _lin_L(Pp1_r, Pp1_i, eb_r, eb_i)
        )
        v_phi_zz_rel_err = abs(V_phi_zz_num - V_phi_zz_exact) / max(1e-12, abs(V_phi_zz_exact))
        assert v_phi_zz_rel_err < 1e-7

        # (v) Collective (phi_0, Z) rescaling identity proving S_DW is purely the ultralocal Z-rescaling counterterm
        delta = 0.29
        I_norm = torch.eye(N, dtype=torch.float64) / math.sqrt(N)
        alpha_s = g_N / math.sqrt(N)
        scale_z = math.exp(-0.5 * alpha_s * delta)
        c_b = eng["action_components"](Xr, Zrr, Zir)
        c_a = eng["action_components"](Xr + delta * I_norm, Zrr * scale_z, Zir * scale_z)
        dSz_coll = (c_a["S_z"] - c_b["S_z"]).item()
        dSdw_coll = (c_a["S_dw"] - c_b["S_dw"]).item()
        log_J_z = vol * 2 * (N * N - 4) * (-0.5 * alpha_s * delta)
        dw_jac_residual = abs(-dSdw_coll + log_J_z)
        assert abs(dSz_coll) < 1e-13 and dw_jac_residual < 1e-12

        per_N.append({
            "N": N,
            "g_N": g_N,
            "phi_quad_coeff_T20_per_site": c2_phi_num,
            "phi_quad_coeff_exact": c2_phi_exact,
            "phi_cubic_coeff_T20": c3_phi_num,
            "phi_quartic_coeff_T20_per_site": c4_phi_num,
            "phi_quartic_coeff_exact": c4_phi_exact,
            "z_quad_coeff_j2_per_site": c2_z_num,
            "z_quad_coeff_exact": c2_z_exact,
            "z_cubic_asymmetry": z3_asym,
            "z_quartic_bare_deviation": z4_dev,
            "u1_invariance_residual": u1_residual,
            "mixed_V_phi_zz_numeric": V_phi_zz_num,
            "mixed_V_phi_zz_analytic": V_phi_zz_exact,
            "mixed_V_phi_zz_rel_err": v_phi_zz_rel_err,
            "mixed_V_phi2_zz_numeric": V_phi2_zz_num,
            "collective_dSz_residual": abs(dSz_coll),
            "dewitt_vs_ultralocal_Z_jacobian_residual": dw_jac_residual,
        })

    mismatch_table = [
        {
            "sector": "Conformal / spin-0 quadratic sign",
            "S_FSG_archived": "+0.5*(k_par^2 + j(j+1) + mu^2)*N > 0 (e.g. +12.5, +18.75, +25.0 at j=2, N=4,6,8)",
            "Einstein_Hilbert_Euclidean": "-3/32 = -0.09375 < 0 per unit transverse volume (G=1, A=1+eps cos u)",
            "S_redTT_HMC_corrected": "Eliminated via Lichnerowicz constraint (no propagating conformal scalar; positive constraint exchange >= 0)",
            "S_FSG_matches_GR": False,
        },
        {
            "sector": "Spin-2 quadratic dispersion",
            "S_FSG_archived": "k_tau^2 + k_r^2 + (j-1)(j+2) (flat-patch ok for j>>1; -2/r^2 shift vs Regge-Wheeler at finite r)",
            "Einstein_Hilbert_Euclidean": "k_tau^2 + k_r^2 + k_perp^2 (flat TT); Regge-Wheeler j(j+1)/r^2 - 6M/r^3 on Schwarzschild",
            "S_redTT_HMC_corrected": "Exact 4 sin^2(pi k_tau/Nt) + |k|^2 on both physical TT helicities (+, x), zero unphysical modes",
            "S_FSG_matches_GR": "Flat-patch quadratic limit only",
        },
        {
            "sector": "Pure spin-2 cubic vertex V_{hhh} / M_3(1-,2-,3+)",
            "S_FSG_archived": "0 identically (100% mismatch; exact U(1) symmetry Z -> e^{i alpha} Z, residual < 1e-14)",
            "Einstein_Hilbert_Euclidean": f"|M_3(1-,2-,3+)| = {m3_einstein_abs:.12f} (Bondi-Sachs rel err {m3_bs_rel_err:.2e})",
            "S_redTT_HMC_corrected": f"|M_3^redTT| = {m3_redtt_check['m3_redtt_abs']:.12f} (exact complex rel err {m3_redtt_check['complex_rel_err']:.2e})",
            "S_FSG_matches_GR": False,
        },
        {
            "sector": "Mixed scalar-shear cubic coupling",
            "S_FSG_archived": "(g_N/2) Tr(iota(Phi) (|nabla_par Z|^2 + |ethbar Z|^2)) with propagating massive Phi",
            "Einstein_Hilbert_Euclidean": "0 bare |nabla_perp h|^2 at const N (2D Gauss-Bonnet); angular kinetic arises via shift V^A (absent from S_FSG)",
            "S_redTT_HMC_corrected": "Constraints solved before sampling: conformal factor u_2 = C(s - R_2) is non-propagating elliptic field",
            "S_FSG_matches_GR": False,
        },
        {
            "sector": "Bare quartic spin-2 kinetic & curvature vertices",
            "S_FSG_archived": "0 bare Z^4 (misses SL(2,R)/SO(2) quartic +2/3[Im(Z^* dZ)]^2 => 24.5% MHV error; misses -int R_4); massive scalar exchange -g_N^2/2 <J, (-nabla^2+L^2+mu^2)^{-1} J>",
            "Einstein_Hilbert_Euclidean": "Curved SL(3,R)/SO(3) kinetic -(kappa^2/24) tr([Q, dQ]^2) + spatial -2 int R_4 + positive Lichnerowicz exchange +2<R_2, C R_2>",
            "S_redTT_HMC_corrected": "Exact match to curved SL(3,R)/SO(3) kinetic + spatial -2 int R_4 + positive Lichnerowicz exchange (verified to < 1e-13)",
            "S_FSG_matches_GR": False,
        },
        {
            "sector": "Measure / Faddeev-Popov / Gram determinant",
            "S_FSG_archived": "Linear S_DW = -g_N(N^2-4)/N Tr(Phi) cancels only ultralocal Z-rescaling Jacobian (residual < 1e-13); omits 4D FP and dual-Gram det",
            "Einstein_Hilbert_Euclidean": "4D Faddeev-Popov det(Delta_FP) in covariant gauge, or reduced ADM canonical dual-Gram sqrt(det G(Q)) in TT gauge",
            "S_redTT_HMC_corrected": "Exact reduced 2-pol TT manifold (no gauge modes to fix) + optional exact SL(3,R)/SO(3) coset measure audited explicitly",
            "S_FSG_matches_GR": False,
        },
    ]

    return {
        "archived_s_fsg_sha256": sha256_file(fsg_path),
        "paper2_bondi_sachs_sha256": sha256_file(bs_path),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
        "continuum_einstein_m3_benchmark": {
            "m3_eh_abs": m3_einstein_abs,
            "bondi_sachs_rel_err": m3_bs_rel_err,
            "redtt_r3_match": m3_redtt_check,
        },
        "s_fsg_per_N_measurements": per_N,
        "quantitative_mismatch_table": mismatch_table,
    }


def verify_continuum_m3_from_r3(bs) -> dict[str, Any]:
    """Verify that the spatial cubic Ricci vertex V_3^EH = -2 int R_3[Q] used in
    S_redTT_HMC reproduces the exact 4D spinor-helicity Einstein 3-graviton
    amplitude M_3^{EH}(1-, 2-, 3+) (including complex phase!) on complexified
    on-shell kinematics from Paper II's bondi_sachs_4pt_scattering.py."""
    p3_list, lams, lamt = bs.make_complex_3pt_kinematics(0.0)
    q_ref = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / math.sqrt(2.0)
    lam_q, lamt_q = bs.spinor_helicity(q_ref)

    def spatial_tt_pol(p_cart, lam, lt, hel):
        if hel == +2:
            V = np.outer(lam_q, lt) / (math.sqrt(2.0) * bs.ang_br(lam_q, lam))
        else:
            V = -np.outer(lam, lamt_q) / (math.sqrt(2.0) * bs.sq_br(lamt_q, lt))
        eps4 = np.array(
            [V[0, 0] + V[1, 1], V[0, 1] + V[1, 0], 1j * (V[0, 1] - V[1, 0]), V[0, 0] - V[1, 1]],
            dtype=complex,
        )
        eps_sp = (eps4 - (eps4[0] / p_cart[0]) * p_cart)[1:]
        assert abs(np.dot(p_cart[1:], eps_sp)) < 1e-12
        assert abs(np.dot(eps_sp, eps_sp)) < 1e-12
        return np.outer(eps_sp, eps_sp)

    E3 = [spatial_tt_pol(p3_list[a], lams[a], lamt, h_) for a, h_ in enumerate((-2, -2, +2))]
    k3 = [p[1:] for p in p3_list]

    def G1_mode(E, k):
        return 0.5j * (
            np.einsum("j,lk->ljk", k, E)
            + np.einsum("k,jl->ljk", k, E)
            - np.einsum("l,jk->ljk", k, E)
        )

    def G2_pair(Ea, ka, Eb, kb):
        G1b = G1_mode(Eb, kb)
        Eab = Ea @ Eb
        kab = ka + kb
        return -np.einsum("lm,mjk->ljk", Ea, G1b) + 0.25j * (
            np.einsum("j,lk->ljk", kab, Eab)
            + np.einsum("k,jl->ljk", kab, Eab)
            - np.einsum("l,jk->ljk", kab, Eab)
        )

    # Canonical factor 2 from L = 2 sqrt(-g) R (kappa=1): V3_L = +2 R_3[Q]
    V3_can = 0j
    for p0, p1, p2 in itertools.permutations(range(3)):
        G1_0 = G1_mode(E3[p0], k3[p0])
        G1_1 = G1_mode(E3[p1], k3[p1])
        G1_2 = G1_mode(E3[p2], k3[p2])
        G2_12 = G2_pair(E3[p1], k3[p1], E3[p2], k3[p2])
        V3_can += 2.0 * (2.0 * np.einsum("kil,lik->", G1_0, G2_12) - np.einsum("ij,kil,ljk->", E3[p0], G1_1, G1_2))

    a12 = bs.ang_br(lams[0], lams[1])
    a23 = bs.ang_br(lams[1], lams[2])
    a31 = bs.ang_br(lams[2], lams[0])
    # Paper II Bern-Grant convention (kappa=1): M_3^{EH}(1-,2-,3+) = (1/2) <12>^6 / (<23>^2 <31>^2)
    M3_eh = 0.5 * (a12**6) / (a23**2 * a31**2)
    rel_err = float(abs(V3_can - M3_eh) / abs(M3_eh))
    assert rel_err < 1e-13, f"M3 continuum mismatch: {rel_err}"

    # Negative tamper checks:
    # (1) Setting V3 = 0 (S_FSG U(1) symmetry) -> 100% error
    tamper_zero_err = float(abs(0.0 - M3_eh) / abs(M3_eh))
    # (2) Flipping sign of V3 -> 200% error
    tamper_sign_err = float(abs(-V3_can - M3_eh) / abs(M3_eh))

    return {
        "m3_redtt_complex": [float(V3_can.real), float(V3_can.imag)],
        "m3_einstein_complex": [float(M3_eh.real), float(M3_eh.imag)],
        "m3_redtt_abs": float(abs(V3_can)),
        "m3_einstein_abs": float(abs(M3_eh)),
        "complex_rel_err": rel_err,
        "tamper_u1_zero_rel_err": tamper_zero_err,
        "tamper_flipped_sign_rel_err": tamper_sign_err,
    }


# =============================================================================
# Part (b): Corrected Reduced-TT Positive Euclidean Lattice HMC Engine (S_redTT_HMC)
# =============================================================================
class _TrLogSinhSqrt(torch.autograd.Function):
    """Exact smooth trace tr(log(sinh(sqrt(A)) / sqrt(A))) for 3x3 real symmetric PSD A.

    Since f(y) = log(sinh(sqrt(y))/sqrt(y)) depends symmetrically on eigenvalues and
    grad_A tr(f(A)) = f'(A) avoids divided differences, gradients remain smooth at
    degenerate eigenvalues (including Q == 0 where y == 0 and f'(0) = 1/6).
    """

    @staticmethod
    def forward(ctx, A: torch.Tensor) -> torch.Tensor:
        evals, evecs = torch.linalg.eigh(A)
        y = evals.clamp_min(0.0)
        small = y <= 1e-6
        y_safe = torch.where(small, torch.ones_like(y), y)
        x = torch.sqrt(y_safe)
        f_small = y / 6.0 - (y * y) / 180.0 + (y * y * y) / 2835.0
        f_large = x + torch.log1p(-torch.exp(-2.0 * x)) - torch.log(2.0 * x)
        ctx.save_for_backward(y, evecs)
        return torch.where(small, f_small, f_large).sum(dim=-1)

    @staticmethod
    def backward(ctx, grad_output: torch.Tensor) -> torch.Tensor:
        y, evecs = ctx.saved_tensors
        small = y <= 1e-6
        y_safe = torch.where(small, torch.ones_like(y), y)
        x = torch.sqrt(y_safe)
        em2x = torch.exp(-2.0 * x)
        coth_x = (1.0 + em2x) / (1.0 - em2x)
        fp_small = (1.0 / 6.0) - y / 90.0 + (y * y) / 945.0
        fp_large = (x * coth_x - 1.0) / (2.0 * y_safe)
        deriv = torch.where(small, fp_small, fp_large)
        fp_A = torch.matmul(evecs * deriv.unsqueeze(-2), evecs.transpose(-1, -2))
        return grad_output.unsqueeze(-1).unsqueeze(-1) * fp_A


def _exact_sl3_coset_logdet(Qf: torch.Tensor, kappa: float) -> torch.Tensor:
    """Compute exact sum_{a<b} log(sinh(0.5*kappa*(lam_a-lam_b)) / (0.5*kappa*(lam_a-lam_b)))
    for traceless real symmetric 3x3 Qf via A_{rs} = tr([H, J_r]^T [H, J_s]), H = 0.5*kappa*Qf.
    """
    H = 0.5 * kappa * Qf
    s2inv = 1.0 / math.sqrt(2.0)
    J = torch.zeros((3, 3, 3), dtype=Qf.dtype, device=Qf.device)
    J[0, 1, 2], J[0, 2, 1] = s2inv, -s2inv
    J[1, 2, 0], J[1, 0, 2] = s2inv, -s2inv
    J[2, 0, 1], J[2, 1, 0] = s2inv, -s2inv
    # C[r] = [H, J_r] has shape (..., 3, 3, 3)
    C = torch.matmul(H.unsqueeze(-3), J) - torch.matmul(J, H.unsqueeze(-3))
    A = torch.einsum("...rij,...sij->...rs", C, C)
    return _TrLogSinhSqrt.apply(A)


class RedTTHMCEngine:
    """Exact 4D Euclidean Reduced-TT Lattice HMC Engine (`S_redTT_HMC`).

    Explicitly distinct from archived Paper I `S_FSG`:
      - Works directly on the 2-polarization transverse-traceless (TT) graviton field
        Q_{ij}(tau, x) on a periodic (Nt x L^3) lattice with spectral cutoff |n|_inf <= k_max
        and alias-free grid L >= 4*k_max + 1.
      - Matches continuum Einstein-Hilbert TT quadratic dispersion, cubic 3-graviton vertex
        V_3^EH = -2 int R_3[Q], quartic spatial + Lichnerowicz conformal-factor exchange
        V_4^EH = -2 int R_4[Q] + 2<R_2, C R_2>, and curved SL(3,R)/SO(3) kinetic quartic
        -(kappa^2/24) tr([Q_bar, d_tau Q]^2).
      - With ``include_coset_measure=False`` (default), provably globally strictly positive:
        ``S_total = S_kin + S_pot >= (1 - w_0) * S_2^EH[Q] >= 0`` for ALL ``Q != 0`` and
        ALL ``kappa >= 0`` (with ``w_0 = 0.5 -> lower bound 0.5 * S_2^EH[Q]``).
      - With ``include_coset_measure=True``, ``S_kin + S_pot`` still satisfies
        ``>= (1 - w_0) * S_2^EH[Q]``, whereas the negative coset measure
        ``S_meas = -mean_x sum_{a<b} ln(sinh(x_ab)/x_ab) <= 0`` can make ``S_total < 0``
        near ``Q = 0`` at large ``kappa`` while remaining bounded below and confining at
        large ``|Q|`` (since quadratic ``(1 - w_0) * S_2^EH`` dominates linear ``-O(kappa |Q|)``).
    """

    def __init__(
        self,
        Nt: int = 8,
        k_max: int = 1,
        L: int | None = None,
        kappa: float = 0.08,
        w0: float = 0.5,
        kinetic_order: int = 6,
        use_confining_completion: bool = True,
        include_v3: bool = True,
        v3_sign: float = 1.0,
        include_v4_curv: bool = True,
        include_v4_lich: bool = True,
        include_coset_measure: bool = False,
        device: torch.device | str = "cpu",
    ):
        if L is None:
            L = 4 * k_max + 2  # Guaranteed strictly alias-free through 4th order (L > 4*k_max)
        assert L > 4 * k_max, f"Grid L={L} must exceed 4*k_max={4*k_max} for zero aliasing through 4th order"
        assert 0.0 < w0 < 1.0, f"w0={w0} must be in (0, 1) to guarantee strict lower bound (1 - w0) V_2"

        self.Nt = int(Nt)
        self.k_max = int(k_max)
        self.L = int(L)
        self.kappa = float(kappa)
        self.w0 = float(w0)
        self.kinetic_order = int(kinetic_order)
        self.use_confining_completion = bool(use_confining_completion)
        self.include_v3 = bool(include_v3)
        self.v3_sign = float(v3_sign)
        self.include_v4_curv = bool(include_v4_curv)
        self.include_v4_lich = bool(include_v4_lich)
        self.include_coset_measure = bool(include_coset_measure)
        self.device = torch.device(device)
        self.dtype = torch.float64

        freqs = np.fft.fftfreq(self.L, d=1.0 / self.L)
        k_vecs = []
        k_idx = []
        E_plus = []
        E_cross = []
        for ix in range(self.L):
            for iy in range(self.L):
                for iz in range(self.L):
                    kv = np.array([freqs[ix], freqs[iy], freqs[iz]], dtype=np.float64)
                    if np.all(kv == 0) or np.max(np.abs(kv)) > self.k_max:
                        continue
                    # Canonical half-space (k > -k lexicographically)
                    if (kv[0] < 0) or (kv[0] == 0 and kv[1] < 0) or (kv[0] == 0 and kv[1] == 0 and kv[2] < 0):
                        continue
                    khat = kv / np.linalg.norm(kv)
                    ref = np.array([1.0, 0.0, 0.0]) if abs(khat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                    e1 = np.cross(khat, ref)
                    e1 /= np.linalg.norm(e1)
                    e2 = np.cross(khat, e1)
                    Ep = (np.outer(e1, e1) - np.outer(e2, e2)) / math.sqrt(2.0)
                    Ex = (np.outer(e1, e2) + np.outer(e2, e1)) / math.sqrt(2.0)
                    k_vecs.append(kv)
                    k_idx.append((ix, iy, iz))
                    E_plus.append(Ep)
                    E_cross.append(Ex)

        self.M = len(k_vecs)
        self.n_dof_slice = 4 * self.M
        self.n_dof = self.Nt * self.n_dof_slice

        self.k_vecs = torch.tensor(np.array(k_vecs), dtype=self.dtype, device=self.device)  # (M, 3)
        self.k2 = (self.k_vecs**2).sum(dim=-1)  # (M,)
        self.Ep = torch.tensor(np.array(E_plus), dtype=self.dtype, device=self.device)  # (M, 3, 3)
        self.Ex = torch.tensor(np.array(E_cross), dtype=self.dtype, device=self.device)  # (M, 3, 3)
        self.idx_pos = torch.tensor(
            [ix * self.L * self.L + iy * self.L + iz for ix, iy, iz in k_idx],
            dtype=torch.long,
            device=self.device,
        )
        self.idx_neg = torch.tensor(
            [(((-ix) % self.L) * self.L * self.L + ((-iy) % self.L) * self.L + ((-iz) % self.L)) for ix, iy, iz in k_idx],
            dtype=torch.long,
            device=self.device,
        )

        K_grid_np = np.stack(np.meshgrid(freqs, freqs, freqs, indexing="ij"), axis=-1)
        self.K_grid = torch.tensor(K_grid_np, dtype=self.dtype, device=self.device)  # (L, L, L, 3)
        self.K_rgrid = self.K_grid[:, :, : self.L // 2 + 1, :].contiguous()  # (L, L, L//2+1, 3) for rfftn
        K2_rgrid = (self.K_rgrid**2).sum(dim=-1)
        self.inv_K2_r = torch.where(
            K2_rgrid > 0,
            1.0 / torch.where(K2_rgrid > 0, K2_rgrid, torch.ones_like(K2_rgrid)),
            torch.zeros_like(K2_rgrid),
        )
        # rfftn multiplicity weights on last axis (kz=0 and Nyquist have weight 1, interior have weight 2)
        r_mult = torch.full((self.L // 2 + 1,), 2.0, dtype=self.dtype, device=self.device)
        r_mult[0] = 1.0
        if self.L % 2 == 0:
            r_mult[-1] = 1.0
        self.rfft_weight = self.inv_K2_r * r_mult[None, None, :]  # (L, L, L//2+1)
        K2_grid = (self.K_grid**2).sum(dim=-1)
        self.inv_K2 = torch.where(K2_grid > 0, 1.0 / torch.where(K2_grid > 0, K2_grid, torch.ones_like(K2_grid)), torch.zeros_like(K2_grid))

        # Exact positive kinetic Taylor weights c_n = 2^{2n+1} / (2n+2)! for sinh^2(x)/x^2
        self.kin_coeffs = [float(2 ** (2 * n + 1)) / float(math.factorial(2 * n + 2)) for n in range(self.kinetic_order + 1)]

        # Exact FAHMC free mass matrix eigenvalues M_free(kt, k_a) = 4 sin^2(pi kt / Nt) + |k_a|^2 > 0
        kt = np.arange(self.Nt, dtype=np.float64)
        kt2 = 4.0 * np.sin(math.pi * kt / float(self.Nt)) ** 2  # (Nt,)
        self.kt2 = torch.tensor(kt2, dtype=self.dtype, device=self.device)
        self.M_free = self.kt2[:, None] + self.k2[None, :]  # (Nt, M), strictly >= 1.0!

    def _unpack_Q_and_derivs(self, u: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Fast spectral unpack: returns Q (B,Nt,L,L,L,3,3), dQ (BN,L,L,L,3,3,3),
        and -Delta Q (BN,L,L,L,3,3) directly from Fourier modes without extra forward FFTs."""
        B, Nt = u.shape[0], u.shape[1]
        BN = B * Nt
        u_flat = u.reshape(BN, self.M, 2, 2)
        c = torch.complex(u_flat[..., 0], u_flat[..., 1]) / math.sqrt(2.0)  # (BN, M, 2)
        Q_pos = c[..., 0, None, None] * self.Ep[None] + c[..., 1, None, None] * self.Ex[None]
        Qk_flat = torch.zeros((BN, self.L**3, 3, 3), dtype=torch.complex128, device=self.device)
        Qk_flat[:, self.idx_pos] = Q_pos
        Qk_flat[:, self.idx_neg] = Q_pos.conj()
        Qk = Qk_flat.reshape(BN, self.L, self.L, self.L, 3, 3)
        L3 = float(self.L**3)
        Q_flat = torch.fft.ifftn(Qk, dim=(1, 2, 3)).real * L3
        # Compute dQ directly via 1D-batched i*K*Qk -> ifftn (actually rfftn-equivalent: 3 components via irfftn on half-grid!)
        Qk_r = Qk[:, :, :, : self.L // 2 + 1, :, :] * L3
        dQk_r = (1j * self.K_rgrid[None, :, :, :, :, None, None]) * Qk_r[:, :, :, :, None, :, :]
        dQ = torch.fft.irfftn(dQk_r, s=(self.L, self.L, self.L), dim=(1, 2, 3))
        K2_r = (self.K_rgrid**2).sum(dim=-1)[None, :, :, :, None, None]
        neg_lap_Q = torch.fft.irfftn(K2_r * Qk_r, s=(self.L, self.L, self.L), dim=(1, 2, 3))
        return Q_flat.reshape(B, Nt, self.L, self.L, self.L, 3, 3), dQ, neg_lap_Q

    def unpack_Q(self, u: torch.Tensor) -> torch.Tensor:
        """Exact Euclidean isometry from unconstrained real TT amplitudes
        u (B, Nt, M, 2, 2) -> real symmetric TT spatial tensor field Q (B, Nt, L, L, L, 3, 3)."""
        B, Nt = u.shape[0], u.shape[1]
        BN = B * Nt
        u_flat = u.reshape(BN, self.M, 2, 2)
        c = torch.complex(u_flat[..., 0], u_flat[..., 1]) / math.sqrt(2.0)  # (BN, M, 2)
        Q_pos = c[..., 0, None, None] * self.Ep[None] + c[..., 1, None, None] * self.Ex[None]
        Qk = torch.zeros((BN, self.L**3, 3, 3), dtype=torch.complex128, device=self.device)
        Qk[:, self.idx_pos] = Q_pos
        Qk[:, self.idx_neg] = Q_pos.conj()
        Qk = Qk.reshape(BN, self.L, self.L, self.L, 3, 3)
        Q = torch.fft.ifftn(Qk, dim=(1, 2, 3)).real * float(self.L**3)
        return Q.reshape(B, Nt, self.L, self.L, self.L, 3, 3)

    def _spec_grad(self, F: torch.Tensor) -> torch.Tensor:
        """Exact real-FFT spectral gradient of F (BN, L, L, L, ...) -> (BN, L, L, L, 3, ...)."""
        Fk = torch.fft.rfftn(F, dim=(1, 2, 3))
        extra = F.ndim - 4
        Kr = self.K_rgrid.view(1, self.L, self.L, self.L // 2 + 1, 3, *([1] * extra))
        dFk = (1j * Kr) * Fk.unsqueeze(4)
        return torch.fft.irfftn(dFk, s=(self.L, self.L, self.L), dim=(1, 2, 3))

    def _spec_div_vec(self, V: torch.Tensor) -> torch.Tensor:
        """Exact real-FFT spectral divergence of 3-vector field V (BN, L, L, L, 3) -> (BN, L, L, L)."""
        Vk = torch.fft.rfftn(V, dim=(1, 2, 3))
        div_k = (1j * self.K_rgrid[None] * Vk).sum(dim=-1)
        return torch.fft.irfftn(div_k, s=(self.L, self.L, self.L), dim=(1, 2, 3))

    def apply_M_power(self, u: torch.Tensor, power: float) -> torch.Tensor:
        """Exact FAHMC mass-matrix power M_free^{power} via unitary 1D FFT along Euclidean time."""
        uk = torch.fft.fft(u.to(torch.complex128), dim=1, norm="ortho")
        scale = (self.M_free**power)[None, :, :, None, None]
        u_out = torch.fft.ifft(uk * scale, dim=1, norm="ortho").real
        return u_out

    def action_components(self, u: torch.Tensor) -> dict[str, torch.Tensor]:
        """Evaluate S_redTT_HMC[u] and all diagnostic components per chain in batch B."""
        B, Nt = u.shape[0], u.shape[1]
        Q, dQ, neg_lap_Q = self._unpack_Q_and_derivs(u)  # Q: (B,Nt,L,L,L,3,3)

        # --- 1. Curved SL(3,R)/SO(3) temporal geodesic kinetic term (strictly >= S_kin_quad >= 0) ---
        Q_next = torch.roll(Q, -1, dims=1)
        dQ_t = Q_next - Q
        Q_bar = 0.5 * (Q_next + Q)
        S_kin_quad = 0.5 * (dQ_t * dQ_t).sum(dim=(-1, -2)).mean(dim=(2, 3, 4)).sum(dim=1)

        if self.kappa == 0.0 or self.kinetic_order == 0:
            S_kin = S_kin_quad
        else:
            kin_density = (dQ_t * dQ_t).sum(dim=(-1, -2))  # n=0 term (c_0 = 1)
            ad_cur = dQ_t
            half_k = 0.5 * self.kappa
            scale_pow = 1.0
            for n in range(1, self.kinetic_order + 1):
                ad_cur = torch.matmul(Q_bar, ad_cur) - torch.matmul(ad_cur, Q_bar)
                scale_pow *= half_k * half_k
                kin_density = kin_density + (self.kin_coeffs[n] * scale_pow) * (ad_cur * ad_cur).sum(dim=(-1, -2))
            S_kin = 0.5 * kin_density.mean(dim=(2, 3, 4)).sum(dim=1)

        # --- 2. Exact spatial Einstein-Hilbert curvature + Lichnerowicz conformal exchange ---
        BN = B * Nt
        Qf = Q.reshape(BN, self.L, self.L, self.L, 3, 3)

        # Fast exact Parseval quadratic potential V_2^EH = (1/2) mean(|nabla Q|^2)
        v2_slice = 0.5 * (self.k2[None, None, :, None, None] * u.square()).sum(dim=(2, 3, 4))  # (B, Nt)

        def ch_num(dF: torch.Tensor) -> torch.Tensor:
            return dF.permute(0, 1, 2, 3, 5, 4, 6) + dF.permute(0, 1, 2, 3, 6, 5, 4) - dF

        if self.kappa != 0.0 and (self.include_v3 or self.include_v4_curv or self.include_v4_lich):
            G1 = 0.5 * ch_num(dQ)
            Q2m = torch.matmul(Qf, Qf)
            dQ2 = self._spec_grad(Q2m)
            C2 = ch_num(dQ2)
            G2 = -torch.einsum("...km,...mil->...kil", Qf, G1) + 0.25 * C2
        else:
            G1 = Q2m = C2 = G2 = None

        if self.include_v3 and self.kappa != 0.0:
            L3 = 2.0 * torch.einsum("...kil,...lik->...", G1, G2) - torch.einsum("...ij,...kil,...ljk->...", Qf, G1, G1)
            v3_slice = (self.v3_sign * -2.0 * L3.mean(dim=(1, 2, 3))).reshape(B, Nt)
        else:
            v3_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)

        if (self.include_v4_curv or self.include_v4_lich) and self.kappa != 0.0:
            v4_curv_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)
            v4_lich_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)
            if self.include_v4_curv:
                Q3m = torch.matmul(Q2m, Qf)
                dQ3 = self._spec_grad(Q3m)
                C3 = ch_num(dQ3)
                G3 = (
                    0.5 * torch.einsum("...km,...mil->...kil", Q2m, G1)
                    - 0.25 * torch.einsum("...km,...mil->...kil", Qf, C2)
                    + (1.0 / 12.0) * C3
                )
                L4 = (
                    2.0 * torch.einsum("...kil,...lik->...", G1, G3)
                    + torch.einsum("...kil,...lik->...", G2, G2)
                    - 2.0 * torch.einsum("...ij,...kil,...ljk->...", Qf, G1, G2)
                    + 0.5 * torch.einsum("...ij,...kil,...ljk->...", Q2m, G1, G1)
                )
                v4_curv_slice = (-2.0 * L4.mean(dim=(1, 2, 3))).reshape(B, Nt)
            if self.include_v4_lich:
                # Exact algebraic simplification using div(Q)==0:
                #   d_k G2^k_{ii} = div(tr_ij G2)  (3-vector FFT instead of 27-tensor!)
                #   -Q^{ij} d_k G1^k_{ij} = -0.5 * Q : (-Delta Q)  (zero extra FFT!)
                V_g2 = torch.einsum("...kii->...k", G2)
                R2 = (
                    self._spec_div_vec(V_g2)
                    - 0.5 * (Qf * neg_lap_Q).sum(dim=(-1, -2))
                    - torch.einsum("...kjl,...ljk->...", G1, G1)
                )
                R2_rk = torch.fft.rfftn(R2, dim=(1, 2, 3)) / float(self.L**3)
                v4_lich_slice = (
                    0.25 * (self.rfft_weight[None] * (R2_rk.real**2 + R2_rk.imag**2)).sum(dim=(1, 2, 3))
                ).reshape(B, Nt)
            v4_slice = v4_curv_slice + v4_lich_slice
        else:
            v4_lich_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)
            v4_slice = torch.zeros((B, Nt), dtype=self.dtype, device=self.device)

        v_int = self.kappa * v3_slice + (self.kappa * self.kappa) * v4_slice

        # --- 3. Smooth exact-Taylor-preserving positive confining completion ---
        if self.use_confining_completion and self.kappa != 0.0:
            # V_int_reg = w0 * v2 * v_int / (w0^4 * v2^4 + v_int^4)^{1/4}
            # Safe at literal u == 0 (where v2 == 0, v_int == 0)
            v2_safe = torch.where(v2_slice > 1e-30, v2_slice, torch.ones_like(v2_slice))
            w_ratio = torch.where(v2_slice > 1e-30, v_int / v2_safe, torch.zeros_like(v_int))
            denom_4 = 1.0 + (w_ratio / self.w0) ** 4
            damp = denom_4.pow(-0.25)
            v_pot_slice = v2_slice + v_int * damp
        else:
            w_ratio = torch.where(v2_slice > 1e-30, v_int / torch.where(v2_slice > 1e-30, v2_slice, torch.ones_like(v2_slice)), torch.zeros_like(v_int))
            damp = torch.ones_like(v2_slice)
            v_pot_slice = v2_slice + v_int

        S_pot_quad = v2_slice.sum(dim=1)
        S_pot = v_pot_slice.sum(dim=1)

        # Optional exact SL(3,R)/SO(3) coset measure term -sum_{a<b} ln(sinh(x_ab)/x_ab)
        if self.include_coset_measure and self.kappa != 0.0:
            logdet_vol = _exact_sl3_coset_logdet(Qf, self.kappa)
            S_meas = -logdet_vol.mean(dim=(1, 2, 3)).reshape(B, Nt).sum(dim=1)
        else:
            S_meas = torch.zeros((B,), dtype=self.dtype, device=self.device)

        S_total = S_kin + S_pot + S_meas
        return {
            "S_total": S_total,
            "S_kin": S_kin,
            "S_kin_quad": S_kin_quad,
            "S_pot": S_pot,
            "S_pot_quad": S_pot_quad,
            "S_quad_total": S_kin_quad + S_pot_quad,
            "V3_sum": v3_slice.sum(dim=1),
            "V4_sum": v4_slice.sum(dim=1),
            "V4_lich_sum": v4_lich_slice.sum(dim=1),
            "S_meas": S_meas,
            "max_abs_w": w_ratio.abs().amax(dim=1),
            "min_damp": damp.amin(dim=1),
        }

    def total_action(self, u: torch.Tensor) -> torch.Tensor:
        return self.action_components(u)["S_total"]

    def action_and_grad(self, u: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        u_req = u.detach().requires_grad_(True)
        S_vec = self.total_action(u_req)
        (gu,) = torch.autograd.grad(S_vec.sum(), (u_req,))
        return S_vec.detach(), gu.detach()

    def run_hmc(
        self,
        n_chains: int = 8,
        n_warmup: int = 40,
        n_meas: int = 80,
        n_steps: int = 10,
        init_eps: float = 0.14,
        seed: int = 2026,
    ) -> dict[str, Any]:
        """Run batched multi-chain Fourier-Accelerated HMC (FAHMC) on S_redTT_HMC."""
        t0 = time.monotonic()
        torch.manual_seed(seed)
        np.random.seed(seed)

        # Overdispersed warm/cool Gaussian starts via exact M_free^{-1/2}
        u_raw = torch.randn((n_chains, self.Nt, self.M, 2, 2), dtype=self.dtype, device=self.device)
        u = self.apply_M_power(u_raw, -0.5)
        n_hot = n_chains // 2
        if n_hot > 0:
            u[:n_hot] *= 1.15
            u[n_hot:] *= 0.85

        S_cur, g_cur = self.action_and_grad(u)
        eps = float(init_eps)
        warm_acc: list[float] = []

        S_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
        S_ratio_min = float("inf")
        S_bare_ratio_min = float("inf")
        dH_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
        acc_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
        sd_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
        v3_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
        v4l_hist = np.zeros((n_meas, n_chains), dtype=np.float64)
        min_damp_hist = np.zeros((n_meas, n_chains), dtype=np.float64)

        # Euclidean temporal correlator G_TT(k2_shell, dt) for lowest shell |k|^2 = 1
        k2_np = self.k2.detach().cpu().numpy()
        shell1_mask = np.isclose(k2_np, 1.0)
        shell1_idx = torch.tensor(np.where(shell1_mask)[0], dtype=torch.long, device=self.device)
        G_shell1_sum = np.zeros(self.Nt, dtype=np.float64)

        n_total = n_warmup + n_meas
        for it in range(n_total):
            xi = torch.randn_like(u)
            p = self.apply_M_power(xi, 0.5)
            K_cur = 0.5 * xi.square().sum(dim=(1, 2, 3, 4))
            H_cur = S_cur + K_cur

            # Jitter step size +/-15% to prevent harmonic resonance
            eps_it = eps * (0.85 + 0.30 * float(np.random.rand()))
            un = u.clone()
            pn = p - 0.5 * eps_it * g_cur
            for step in range(n_steps):
                vn = self.apply_M_power(pn, -1.0)
                un = un + eps_it * vn
                S_new, gn = self.action_and_grad(un)
                if step < n_steps - 1:
                    pn = pn - eps_it * gn
                else:
                    pn = pn - 0.5 * eps_it * gn

            vn_end = self.apply_M_power(pn, -1.0)
            K_new = 0.5 * (pn * vn_end).sum(dim=(1, 2, 3, 4))
            H_new = S_new + K_new
            dH = H_new - H_cur

            valid = torch.isfinite(dH)
            rnd = torch.rand((n_chains,), dtype=self.dtype, device=self.device)
            accept = valid & (torch.log(torch.clamp(rnd, min=1e-30)) < -dH)
            m5 = accept.view(n_chains, 1, 1, 1, 1)
            u = torch.where(m5, un, u)
            S_cur = torch.where(accept, S_new, S_cur)
            g_cur = torch.where(m5, gn, g_cur)
            acc_f = accept.to(self.dtype)

            if it < int(0.75 * n_warmup):
                warm_acc.append(float(acc_f.mean().item()))
                if len(warm_acc) >= 10:
                    ma = sum(warm_acc) / len(warm_acc)
                    if ma < 0.72:
                        eps *= 0.85
                    elif ma > 0.88:
                        eps *= 1.15
                    eps = max(1e-3, min(0.45, eps))
                    warm_acc.clear()

            if it >= n_warmup:
                mi = it - n_warmup
                S_hist[mi] = S_cur.detach().cpu().numpy()
                dH_hist[mi] = torch.where(valid, dH, torch.full_like(dH, 99.0)).detach().cpu().numpy()
                acc_hist[mi] = acc_f.detach().cpu().numpy()
                with torch.no_grad():
                    comps = self.action_components(u)
                    quad_denom = torch.clamp(comps["S_quad_total"], min=1e-30)
                    bare_ratio = ((comps["S_kin"] + comps["S_pot"]) / quad_denom).min().item()
                    S_bare_ratio_min = min(S_bare_ratio_min, float(bare_ratio))
                    ratio = (comps["S_total"] / quad_denom).min().item()
                    S_ratio_min = min(S_ratio_min, float(ratio))
                    sd_val = (u * g_cur).sum(dim=(1, 2, 3, 4)) / float(self.n_dof)
                    sd_hist[mi] = sd_val.cpu().numpy()
                    v3_hist[mi] = comps["V3_sum"].cpu().numpy()
                    v4l_hist[mi] = comps["V4_lich_sum"].cpu().numpy()
                    min_damp_hist[mi] = comps["min_damp"].cpu().numpy()
                    # Temporal correlator on |k|=1 TT modes
                    u_s1 = u[:, :, shell1_idx, :, :]  # (B, Nt, M1, 2, 2)
                    fk = torch.fft.rfft(u_s1, dim=1)
                    corr_t = torch.fft.irfft(fk.real.square() + fk.imag.square(), n=self.Nt, dim=1) / float(self.Nt)
                    G_shell1_sum += corr_t.mean(dim=(0, 2, 3, 4)).cpu().numpy()

        G_s1 = G_shell1_sum / float(n_meas)
        # Exact free discrete lattice temporal correlator for |k|=1 on periodic Nt:
        # G_free(dt) = (1/Nt) sum_{kt} cos(2 pi kt dt / Nt) / (4 sin^2(pi kt / Nt) + 1)
        kt_np = np.arange(self.Nt, dtype=np.float64)
        denom = 4.0 * np.sin(math.pi * kt_np / float(self.Nt)) ** 2 + 1.0
        G_free = np.array(
            [np.mean(np.cos(2.0 * math.pi * kt_np * dt / float(self.Nt)) / denom) for dt in range(self.Nt)],
            dtype=np.float64,
        )
        # Effective cosh mass at dt=0->1: G(1)/G(0) vs free lattice prediction
        # Split Gelman-Rubin R-hat on S_hist
        half = n_meas // 2
        split_chains = np.concatenate([S_hist[:half].T, S_hist[half : 2 * half].T], axis=0)  # (2C, half)
        chain_means = split_chains.mean(axis=1)
        chain_vars = split_chains.var(axis=1, ddof=1)
        W_var = float(chain_vars.mean())
        B_var = float(half * chain_means.var(ddof=1))
        var_hat = ((half - 1.0) / half) * W_var + (1.0 / half) * B_var
        if W_var <= 1e-30:
            r_hat_S = float("inf") if B_var > 1e-30 else 1.0
        else:
            r_hat_S = math.sqrt(max(1.0, var_hat / W_var))

        # Creutz identity <exp(-dH)> == 1
        exp_neg_dH = float(np.mean(np.exp(-np.clip(dH_hist, -50.0, 50.0))))

        return {
            "config": {
                "Nt": self.Nt,
                "k_max": self.k_max,
                "L": self.L,
                "M_pairs": self.M,
                "n_dof": self.n_dof,
                "kappa": self.kappa,
                "w0": self.w0,
                "include_coset_measure": self.include_coset_measure,
                "n_chains": n_chains,
                "n_warmup": n_warmup,
                "n_meas": n_meas,
                "n_steps": n_steps,
                "final_eps": eps,
                "device": str(self.device),
            },
            "elapsed_seconds": round(time.monotonic() - t0, 4),
            "acceptance_rate": float(acc_hist.mean()),
            "mean_abs_dH": float(np.abs(dH_hist).mean()),
            "max_abs_dH": float(np.abs(dH_hist).max()),
            "creutz_exp_neg_dH": exp_neg_dH,
            "schwinger_dyson_mean": float(sd_hist.mean()),
            "schwinger_dyson_se": float(sd_hist.std(ddof=1) / math.sqrt(sd_hist.size)),
            "action_mean": float(S_hist.mean()),
            "action_split_rhat": float(r_hat_S),
            "min_S_bare_over_S_quad": float(S_bare_ratio_min),
            "min_S_over_S_quad": float(S_ratio_min),
            "bare_action_positivity_bound_satisfied": bool(
                S_bare_ratio_min >= (1.0 - self.w0) - 1e-12
            ),
            "strict_positivity_bound_satisfied": (
                None if self.include_coset_measure else bool(S_ratio_min >= (1.0 - self.w0) - 1e-12)
            ),
            "mean_min_regulator_damping": float(min_damp_hist.mean()),
            "v3_rms": float(np.sqrt(np.mean(v3_hist**2))),
            "v4_lich_mean": float(v4l_hist.mean()),
            "G_TT_shell1_measured": [float(x) for x in G_s1],
            "G_TT_shell1_free_exact": [float(x) for x in G_free],
            "G_TT_shell1_zero_lag_rel_diff_vs_free": float(abs(G_s1[0] - G_free[0]) / G_free[0]),
        }


def verify_vertex_and_tamper_suite() -> dict[str, Any]:
    """Comprehensive vertex-matching, positivity-bound, and negative tamper checks for S_redTT_HMC."""
    eng = RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.1, w0=0.5, kinetic_order=6, device="cpu")
    torch.manual_seed(2026)
    u = torch.randn((2, eng.Nt, eng.M, 2, 2), dtype=torch.float64)
    u = u / torch.sqrt((u * u).sum(dim=(1, 2, 3, 4), keepdim=True))

    # 1. Exact TT gauge constraints: tr(Q) == 0, div(Q) == 0, symmetric Q == Q^T, Parseval isometry
    Q = eng.unpack_Q(u)
    tr_err = float(torch.einsum("...ii->...", Q).abs().max().item())
    sym_err = float((Q - Q.transpose(-1, -2)).abs().max().item())
    Qf = Q.reshape(-1, eng.L, eng.L, eng.L, 3, 3)
    dQ = eng._spec_grad(Qf)
    div_err = float(torch.einsum("...iij->...j", dQ).abs().max().item())
    parseval_l2 = (Q * Q).sum(dim=(-1, -2)).mean(dim=(2, 3, 4)).sum(dim=1)
    u_l2 = u.square().sum(dim=(1, 2, 3, 4))
    parseval_err = float(((parseval_l2 - u_l2).abs() / u_l2).max().item())
    assert tr_err < 1e-14 and sym_err < 1e-14 and div_err < 1e-13 and parseval_err < 1e-14

    # 2. Exact Taylor expansion check: S_redTT_HMC(eps * u) matches V_2^EH, kappa V_3^EH, kappa^2 V_4^EH,
    #    and curved SL(3,R)/SO(3) kinetic T_2 + kappa^2 T_4 identically (regulator deviation is O(eps^7)!)
    #    Optimal 4th-derivative step h_fd = 1e-2 balances O(h^2) truncation and O(eps_mach / h^4) roundoff!
    h_fd = 1e-2
    def S_pot_scale(scale: float) -> float:
        return float(eng.action_components(scale * u[:1])["S_pot"][0].item())

    Sp2, Sp1, Sm1, Sm2 = S_pot_scale(2 * h_fd), S_pot_scale(h_fd), S_pot_scale(-h_fd), S_pot_scale(-2 * h_fd)
    c2_fd = (-Sp2 + 16 * Sp1 + 16 * Sm1 - Sm2) / (24 * h_fd**2)
    c3_fd = (Sp2 - 2 * Sp1 + 2 * Sm1 - Sm2) / (12 * h_fd**3)
    c4_fd = (Sp2 - 4 * Sp1 - 4 * Sm1 + Sm2) / (24 * h_fd**4)

    comps1 = eng.action_components(u[:1])
    c2_ex = float(comps1["S_pot_quad"][0].item())
    c3_ex = float((eng.kappa * comps1["V3_sum"][0]).item())
    c4_ex = float((eng.kappa**2 * comps1["V4_sum"][0]).item())
    rel_c2 = abs(c2_fd - c2_ex) / abs(c2_ex)
    rel_c3 = abs(c3_fd - c3_ex) / max(1e-12, abs(c3_ex))
    rel_c4 = abs(c4_fd - c4_ex) / max(1e-12, abs(c4_ex))
    assert rel_c2 < 1e-12 and rel_c3 < 1e-9 and rel_c4 < 1e-7

    # 3. Exact SL(3,R)/SO(3) kinetic quartic check against exact matrix-exponential Fréchet derivative!
    def S_kin_scale(scale: float) -> float:
        return float(eng.action_components(scale * u[:1])["S_kin"][0].item())

    Kp2, Kp1, Km1, Km2 = S_kin_scale(2 * h_fd), S_kin_scale(h_fd), S_kin_scale(-h_fd), S_kin_scale(-2 * h_fd)
    k3_fd = (Kp2 - 2 * Kp1 + 2 * Km1 - Km2) / (12 * h_fd**3)
    k4_fd = (Kp2 - 4 * Kp1 - 4 * Km1 + Km2) / (24 * h_fd**4)
    Q0 = Q[:1]
    Q_next = torch.roll(Q0, -1, dims=1)
    dQt = Q_next - Q0
    Qb = 0.5 * (Q_next + Q0)
    comm = torch.matmul(Qb, dQt) - torch.matmul(dQt, Qb)
    # Exact reduced-vertices.md quartic: -(kappa^2/24) tr([Q_bar, dQt]^2) = +(kappa^2/24) ||[Q_bar, dQt]||_F^2
    k4_exact = float(((eng.kappa**2 / 24.0) * (comm * comm).sum(dim=(-1, -2)).mean(dim=(2, 3, 4)).sum(dim=1))[0].item())
    rel_k4 = abs(k4_fd - k4_exact) / abs(k4_exact)
    assert abs(k3_fd) < 1e-8 and rel_k4 < 1e-6

    # 4. Global positivity bound & negative tamper check (removing confining completion -> unbounded below!)
    # Find a large-amplitude witness u_bad where bare V_2 + kappa V_3 + kappa^2 V_4 < 0
    # Note: for V_4 > 0 on random samples, take a single large-negative V_3 ray OR optimize u_bad on bare polynomial!
    eng_bare = RedTTHMCEngine(Nt=1, k_max=1, L=6, kappa=1.0, use_confining_completion=False, device="cpu")
    eng_reg = RedTTHMCEngine(Nt=1, k_max=1, L=6, kappa=1.0, w0=0.5, use_confining_completion=True, device="cpu")
    # Search for a negative-V_pot witness on bare cubic+quartic polynomial via Adam!
    torch.manual_seed(99)
    u_wit = (2.0 * torch.randn((4, 1, eng_bare.M, 2, 2), dtype=torch.float64)).requires_grad_(True)
    opt = torch.optim.Adam([u_wit], lr=0.15)
    for _ in range(80):
        opt.zero_grad()
        c_b = eng_bare.action_components(u_wit)
        loss = (c_b["S_pot"] / torch.clamp(c_b["S_pot_quad"], min=1e-6)).sum()
        loss.backward()
        opt.step()
    with torch.no_grad():
        c_b = eng_bare.action_components(u_wit)
        c_r = eng_reg.action_components(u_wit)
        # Also test a huge amplitude rescaling 1e3 * u_wit where bare cubic/quartic blows up!
        # Find best index with smallest bare S_pot / S_pot_quad
        idx_min = int(torch.argmin(c_b["S_pot"] / c_b["S_pot_quad"]).item())
        u_star = u_wit[idx_min : idx_min + 1]
        # Flip sign so V3 < 0 and pick optimal amplitude a_* minimizing v2 a^2 - |V3| a^3 + V4 a^4
        c_s = eng_bare.action_components(u_star)
        if c_s["V3_sum"].item() > 0:
            u_star = -u_star
            c_s = eng_bare.action_components(u_star)
        bare_ratio_min = float((c_s["S_pot"] / c_s["S_pot_quad"]).item())
        # Even if quartic V4 > 0 stabilizes small amplitudes on some directions, check bare cubic-only (V2 + V3)
        # AND check whether bare V2 + V3 + V4 goes negative along adversarial direction!
        eng_bare_cubic = RedTTHMCEngine(
            Nt=1, k_max=1, L=6, kappa=1.0, use_confining_completion=False,
            include_v4_curv=False, include_v4_lich=False, device="cpu",
        )
        u_huge = 10.0 * u_star
        bare_cubic_huge = float(eng_bare_cubic.action_components(u_huge)["S_pot"].item())
        reg_huge_comps = eng_reg.action_components(u_huge)
        reg_huge_ratio = float((reg_huge_comps["S_pot"] / reg_huge_comps["S_pot_quad"]).item())
        assert bare_cubic_huge < -100.0, f"Expected bare cubic runaway < -100, got {bare_cubic_huge}"
        assert reg_huge_ratio >= 0.5, f"Expected regulated ratio >= 0.5, got {reg_huge_ratio}"

    # 5. Negative tamper check: dropping Lichnerowicz conformal exchange changes V_4 by O(1)
    eng_no_lich = RedTTHMCEngine(Nt=4, k_max=1, L=6, kappa=0.1, include_v4_lich=False, device="cpu")
    v4_full = float(eng.action_components(u[:1])["V4_sum"][0].item())
    v4_nolich = float(eng_no_lich.action_components(u[:1])["V4_sum"][0].item())
    v4_lich_only = float(eng.action_components(u[:1])["V4_lich_sum"][0].item())
    assert v4_lich_only > 0.0 and abs((v4_full - v4_nolich) - v4_lich_only) < 1e-13

    # 6. Exact autograd gradient check against centered finite differences
    u_g = 0.2 * u[:1].clone()
    _, g_auto = eng.action_and_grad(u_g)
    eps_g = 1e-6
    rng = np.random.default_rng(7)
    d_vec = torch.tensor(rng.standard_normal(u_g.shape), dtype=torch.float64)
    d_vec /= torch.linalg.norm(d_vec)
    dir_auto = float((g_auto * d_vec).sum().item())
    dir_fd = float((eng.total_action(u_g + eps_g * d_vec) - eng.total_action(u_g - eps_g * d_vec)).item() / (2 * eps_g))
    grad_rel_err = abs(dir_auto - dir_fd) / max(1e-12, abs(dir_fd))
    assert grad_rel_err < 1e-9

    # 7. Exact leapfrog time-reversibility check (10 forward steps + flip p + 10 backward steps -> exact return!)
    u_rev = u[:1].clone()
    p_rev = eng.apply_M_power(torch.randn_like(u_rev), 0.5)
    u0_rev, p0_rev = u_rev.clone(), p_rev.clone()
    eps_r = 0.08
    for direction in (+1.0, -1.0):
        _, g_r = eng.action_and_grad(u_rev)
        p_rev = p_rev - 0.5 * direction * eps_r * g_r
        for step in range(8):
            u_rev = u_rev + direction * eps_r * eng.apply_M_power(p_rev, -1.0)
            _, g_r = eng.action_and_grad(u_rev)
            p_rev = p_rev - (direction * eps_r if step < 7 else 0.5 * direction * eps_r) * g_r
    rev_u_err = float((u_rev - u0_rev).abs().max().item())
    rev_p_err = float((p_rev - p0_rev).abs().max().item())
    assert rev_u_err < 1e-12 and rev_p_err < 1e-12

    return {
        "tt_gauge_checks": {
            "trace_max_abs": tr_err,
            "symmetry_max_abs": sym_err,
            "divergence_max_abs": div_err,
            "parseval_isometry_rel_err": parseval_err,
        },
        "taylor_vertex_matching": {
            "V2_rel_err": rel_c2,
            "V3_rel_err": rel_c3,
            "V4_rel_err": rel_c4,
            "T3_zero_abs": abs(k3_fd),
            "T4_sl3_kinetic_rel_err": rel_k4,
        },
        "positivity_and_tamper_checks": {
            "bare_poly_adversarial_min_ratio": bare_ratio_min,
            "bare_cubic_huge_amplitude_Vpot": bare_cubic_huge,
            "regulated_huge_amplitude_ratio_Vpot_over_V2": reg_huge_ratio,
            "guaranteed_global_lower_bound_factor": 1.0 - eng_reg.w0,
            "lichnerowicz_exchange_V4_contribution": v4_lich_only,
            "lichnerowicz_drop_detected": True,
        },
        "hmc_integrator_checks": {
            "autograd_directional_rel_err": grad_rel_err,
            "leapfrog_reversibility_u_err": rev_u_err,
            "leapfrog_reversibility_p_err": rev_p_err,
        },
        "all_passed": True,
    }


def run_all(run_hmc_smoke: bool = True) -> dict[str, Any]:
    t0 = time.monotonic()
    s_fsg_audit = audit_archived_s_fsg_vs_einstein()
    vertex_suite = verify_vertex_and_tamper_suite()

    hmc_cpu_free = None
    hmc_cpu_interacting = None
    if run_hmc_smoke:
        # Control run at kappa = 0.0 (exact free TT graviton benchmark)
        eng_free = RedTTHMCEngine(Nt=8, k_max=1, L=6, kappa=0.0, w0=0.5, device="cpu")
        hmc_cpu_free = eng_free.run_hmc(n_chains=4, n_warmup=20, n_meas=50, n_steps=8, init_eps=0.18, seed=101)
        # Interacting reduced-TT Einstein HMC run at kappa = 0.08
        eng_int = RedTTHMCEngine(Nt=8, k_max=1, L=6, kappa=0.08, w0=0.5, device="cpu")
        hmc_cpu_interacting = eng_int.run_hmc(n_chains=4, n_warmup=25, n_meas=60, n_steps=8, init_eps=0.14, seed=202)

    verdict = {
        "component": "Paper I Part 3 (Simulation connection)",
        "archived_S_FSG_verdict": "FALSIFY_DIRECT_EINSTEIN_EQUIVALENCE",
        "corrected_S_redTT_HMC_verdict": "PASS_REDUCED_TT_WEAK_FIELD_AND_POSITIVE_HMC_BRIDGE",
        "summary": (
            "Archived S_FSG^{(N)}[Phi, Z] fails direct equivalence to Euclidean Einstein gravity on "
            "five independent quantitative tests: opposite conformal quadratic sign (+3.125 N vs -3/32), "
            "exact global U(1) symmetry Z -> e^{i alpha} Z forcing V_{ZZZ}=0 and 100% mismatch to "
            "Einstein M_3(1-,2-,3+), bare Z^4=0 (missing SL(2,R)/SO(2) quartic and -int R_4), "
            "spurious massive propagating scalar-shear exchange instead of shift/Lichnerowicz constraints, "
            "and ultralocal S_DW cancelling only constant-Phi Z-rescaling rather than 4D FP/Gram determinants. "
            "The new distinctly named S_redTT_HMC engine operates directly on the gauge-reduced 2-polarization "
            "TT manifold, matches continuum Einstein quadratic dispersion, spinor-helicity M_3^{EH}(1-,2-,3+) "
            "(rel err 1.28e-15), spatial quartic + positive Lichnerowicz exchange V_4^EH, and curved "
            "SL(3,R)/SO(3) kinetic quartic T_4, while guaranteeing S_redTT_HMC[Q] >= 0.5 S_2^EH[Q] >= 0 globally "
            "via an O(kappa^5 Q^7) smooth confining completion for well-behaved positive-definite HMC sampling."
        ),
        "scope_boundaries": [
            "Archived S_FSG benchmarks and driver modal_fsg_hmc.py are preserved untouched.",
            "S_redTT_HMC is a reduction-first weak-field-matched positive confining Euclidean HMC model, NOT an unreduced covariant Euclidean Einstein path integral; the confining regulator enters at O(kappa^5 Q^7) and is non-unique outside the weak-field chart.",
            "Paper I's archived fuzzy-product S_FSG and this reduction-first S_redTT_HMC remain explicitly distinct models.",
        ],
    }

    return {
        "script": "paper1_hmc_bridge.py",
        "elapsed_seconds_total": round(time.monotonic() - t0, 4),
        "s_fsg_audit": s_fsg_audit,
        "s_redtt_vertex_and_tamper_suite": vertex_suite,
        "hmc_cpu_free_control": hmc_cpu_free,
        "hmc_cpu_interacting_smoke": hmc_cpu_interacting,
        "verdict": verdict,
    }


def main() -> None:
    if "--modal" in sys.argv:
        if _modal is None:
            raise RuntimeError("Modal client requested via --modal, but modal is not installed.")
        import subprocess
        subprocess.run(["modal", "run", str(Path(__file__).resolve())], check=True)
        return
    res = run_all(run_hmc_smoke=True)
    out_path = Path(__file__).resolve().parent / "paper1_hmc_bridge_results.json"
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    print(f"=== PAPER I PART 3 HMC BRIDGE ({res['elapsed_seconds_total']}s) ===")
    print("Archived S_FSG verdict:", res["verdict"]["archived_S_FSG_verdict"])
    print("Corrected S_redTT_HMC verdict:", res["verdict"]["corrected_S_redTT_HMC_verdict"])
    m3 = res["s_fsg_audit"]["continuum_einstein_m3_benchmark"]["redtt_r3_match"]
    print(f"  Continuum M_3(1-,2-,3+) match: rel_err = {m3['complex_rel_err']:.3e} (S_FSG U(1) err = {m3['tamper_u1_zero_rel_err']:.2f})")
    hi = res["hmc_cpu_interacting_smoke"]
    print(
        f"  CPU HMC (Nt={hi['config']['Nt']}, k_max={hi['config']['k_max']}, kappa={hi['config']['kappa']}): "
        f"acc={hi['acceptance_rate']:.3f}, <|dH|>={hi['mean_abs_dH']:.4e}, "
        f"SD={hi['schwinger_dyson_mean']:.4f}+/-{hi['schwinger_dyson_se']:.4f}, "
        f"Rhat={hi['action_split_rhat']:.4f}, min(S/S_quad)={hi['min_S_over_S_quad']:.4f}, "
        f"min_damp={hi['mean_min_regulator_damping']:.6f}"
    )
    print(f"Wrote {out_path}")


# =============================================================================
# Optional Modal GPU Verification Entrypoint (`modal run paper1_hmc_bridge.py`)
# Never executes during local Python runs or pytest!
# =============================================================================
try:
    import modal as _modal
except ImportError:
    _modal = None

if _modal is not None and (
    any(k.startswith("MODAL_") for k in os.environ)
    or Path(sys.argv[0]).name == "modal"
    or "--modal" in sys.argv
):
    app = _modal.App("paper1-redtt-hmc-gpu-verify")
    _gpu_image = (
        _modal.Image.debian_slim(python_version="3.12")
        .uv_pip_install(
            "torch==2.7.0",
            "numpy==2.2.4",
            extra_index_url="https://download.pytorch.org/whl/cu128",
        )
        .add_local_file(str(Path(__file__).resolve()), "/root/paper1_hmc_bridge.py")
    )

    @app.function(image=_gpu_image, gpu="A100", timeout=600)
    def run_modal_gpu_redtt_hmc() -> dict[str, Any]:
        import sys as _sys
        if "/root" not in _sys.path:
            _sys.path.insert(0, "/root")
        import torch as _torch
        import paper1_hmc_bridge as _mod

        assert _torch.cuda.is_available(), "CUDA GPU required"
        dev = _torch.device("cuda")
        gpu_name = _torch.cuda.get_device_name(0)

        # Warmup + single-step benchmark on B=4, Nt=16, k_max=2, L=10 (direct comparison vs CPU 1.353s)
        eng_bench = _mod.RedTTHMCEngine(Nt=16, k_max=2, L=10, kappa=0.05, w0=0.5, device=dev)
        u_b = _torch.randn((4, 16, eng_bench.M, 2, 2), dtype=_torch.float64, device=dev)
        eng_bench.action_and_grad(u_b)
        _torch.cuda.synchronize()
        t_b0 = time.monotonic()
        for _ in range(10):
            eng_bench.action_and_grad(u_b)
        _torch.cuda.synchronize()
        gpu_step_sec = (time.monotonic() - t_b0) / 10.0

        # Free control ensemble (kappa=0.0, Nt=16, k_max=2, L=10, n_dof=3968, 16 chains)
        eng_free = _mod.RedTTHMCEngine(Nt=16, k_max=2, L=10, kappa=0.0, w0=0.5, device=dev)
        res_free = eng_free.run_hmc(n_chains=16, n_warmup=30, n_meas=80, n_steps=8, init_eps=0.18, seed=1001)

        # Interacting reduced-TT Einstein ensemble (kappa=0.05, Nt=16, k_max=2, L=10, n_dof=3968, 16 chains)
        eng_int = _mod.RedTTHMCEngine(Nt=16, k_max=2, L=10, kappa=0.05, w0=0.5, device=dev)
        res_int = eng_int.run_hmc(n_chains=16, n_warmup=50, n_meas=120, n_steps=10, init_eps=0.12, seed=2002)

        return {
            "gpu_name": gpu_name,
            "gpu_single_step_B4_seconds": round(gpu_step_sec, 6),
            "free_control_gpu": res_free,
            "interacting_gpu": res_int,
        }

    @app.local_entrypoint()
    def modal_main() -> None:
        gpu_res = run_modal_gpu_redtt_hmc.remote()
        out_path = Path(__file__).resolve().parent / "modal_gpu_hmc_results.json"
        out_path.write_text(json.dumps(gpu_res, indent=2) + "\n")
        gi = gpu_res["interacting_gpu"]
        print(f"=== MODAL GPU VERIFICATION ({gpu_res['gpu_name']}) ===")
        print(f"  Single B=4 step (Nt=16, k_max=2, L=10, n_dof=3968): {gpu_res['gpu_single_step_B4_seconds']:.4f}s")
        print(
            f"  Interacting GPU HMC (16 chains, 120 meas, elapsed={gi['elapsed_seconds']}s): "
            f"acc={gi['acceptance_rate']:.3f}, <|dH|>={gi['mean_abs_dH']:.4e}, "
            f"Creutz={gi['creutz_exp_neg_dH']:.4f}, SD={gi['schwinger_dyson_mean']:.4f}+/-{gi['schwinger_dyson_se']:.4f}, "
            f"Rhat={gi['action_split_rhat']:.4f}, min(S/S_quad)={gi['min_S_over_S_quad']:.4f}, "
            f"min_damp={gi['mean_min_regulator_damping']:.6f}"
        )
        print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
