#!/usr/bin/env python3
"""Curated Covariant Background-Field Higher-Order Pauli-Villars + Finite-Rank 4D Spectral
One-Loop Regulator for Paper II v0.4 (Pure 4D Einstein Gravity, strictly local CPU).

Physics, Scope & Strict Model Distinction:
  - Action: Covariant background-field Einstein-Hilbert + de Donder gauge fixing
    in mostly-plus signature eta = diag(-1, +1, +1, +1), kappa = sqrt(32 pi G) = 1:
        S_EH[bar_g + kappa h] + S_gf[bar_g; h]
          = (2/kappa^2) int d^4x sqrt(-g) R(g) - int d^4x sqrt(-bar_g) bar_g^{mu nu} F_mu F_nu,
        F_mu = bar_nabla^lambda h_{lambda mu} - (1/2) bar_nabla_mu (bar_g^{ab} h_{ab}).
  - One-loop regulated effective action:
        Gamma^{(1)}_{PV, R}[bar_g]
          = sum_{r=0}^{R_PV} c_r [ (i/2) Tr_{P_R} ln(Delta^{(2)}[bar_g] + M_r^2)
                                  - i   Tr_{P_R} ln(Delta^{(1)}[bar_g] + M_r^2) ]
            + delta_Lambda_cc int d^4x sqrt(-bar_g)
            + delta_Z_G       int d^4x sqrt(-bar_g) bar_R,
    where delta_Lambda_cc is fixed uniquely by zero 1-pt tadpole (delta Gamma^{(1)}/delta bar_g|_eta = 0),
    delta_Z_G is the exact covariant Einstein-Hilbert Newton-constant counterterm fixed by Seeley-DeWitt
    a_1 = -(23/3) bar_R (zero on ++++, pure real angle-independent constant on --++ / M_tree), and
    M_r^2 = m_IR^2 + (r * M_PV)^2 satisfies sum_{r=0}^{R_PV} c_r M_r^{2p} = 0 for p = 0..R_PV-1
    identically for every m_IR >= 0 (zero UV-IR mixing).
  - Strictly distinct from Paper I's archived fuzzy-sphere action S_FSG and positive Euclidean
    reduced-TT model S_redTT_HMC. This is a symmetry-preserving finite-rank EFT regulator for
    Paper II valid below M_PV (E << M_PV << Lambda_spec), NOT a unitary UV completion above M_PV
    (PV ghosts carry wrong-sign norms above threshold s > 4 M_PV^2).
  - Zero circularity: every 2-pt and 4-pt gravitational 1-loop amplitude is evaluated directly from
    the 10x10 spin-2 fluctuation operator Delta^{(2)}[bar_g] and 4x4 spin-1 Faddeev-Popov ghost
    operator Delta^{(1)}[bar_g] (including all 1PI box/triangle/bubble/4-tadpole and 1PR H^{(2)}
    diagrams) with zero calls to analytic reference formulas.
  - Paper II v0.4 curated fixes integrated:
      Fix 1 (C11): Dynamic portable repo-root discovery (zero hardcoded user/worktree paths) and
                   removal of 157 lines of unused legacy triangle/box helpers.
      Fix 2 (C6):  Full-range [0, inf) 3-panel smooth super-Gaussian radial integration reporting
                   both p=8 (honest ~1.50% at ratio 12 / ~0.176% at ratio 16, dr/(r Lambda^8) plateau)
                   and p=12 (removes plateau, restores <0.3% smooth convergence at ratio 12).
      Fix 3 (C3/C7): Explicit separation of continuum PV (Lambda_spec = inf) exact symmetries from
                   finite-rank radial truncation P_R (|l_E| <= Lambda_spec) symmetry residuals across
                   Lambda_spec/M_max in {8, 12, 16} for 3-ghost vs 6-ghost PV, plus explicit N_4D=10
                   (600-cell) UV-tail/shifted-polynomial vs unshifted-IR angular scope audit and
                   accurate UV-shell spectral basis count labeling.
      Fix 4 (C7):  Exact Part 3 simplex-moment O(s/M_PV^2) coefficient (~0.4720/M_PV^2) in Part 4
                   double-scaling verified against live 6-ghost ++++ evaluation, with aligned 14*M_max
                   comments and metadata.
      Fix 5 (C8/C9): Exact massive-graviton box numerator polynomial c_box(m^2)/c_box(0) in Part 5
                   Table 7.1 (<=1e-10 true massive optical match alongside massless-numerator column),
                   full continuum Dunbar-Norridge Eq. (5.8) real-part check including R_DN(1682,5303,7422)
                   across 5 angles with zero fitted constant plus E=1.2 vs 2.4 scale invariance, and
                   extreme boost |beta| ~ 0.60 check.
      Fix 6 (C10): Apples-to-apples Tamper T1 crossed -+-+ degradation ratios (~31.7x at m_IR=0.01,
                   M_PV=15 and ~107.3x at m_IR=0.005, M_PV=20) and explicit labeling of T6 as a
                   side-by-side Paper II v0.3 3D ADM baseline reproduction control.
      Fix 7:       Strict epistemic boundary preserved verbatim and zero-circularity verified by AST.
"""
from __future__ import annotations

import argparse
import cmath
import dataclasses
import itertools
import json
import math
import os
import subprocess
import sys
import time
import types
from pathlib import Path
from typing import Any

import numpy as np
from numpy.polynomial import legendre as npleg
import sympy as sp
from scipy.special import spence

# =============================================================================
# 1. Constants, Portable Repo Discovery, 4D Kinematics, Spinor-Helicity & S^3
# =============================================================================
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
INV16PI2 = 1.0 / ((4.0 * math.pi) ** 2)
PAIRS_10 = [(a, b) for a in range(4) for b in range(a, 4)]

B10 = np.zeros((10, 4, 4), dtype=np.complex128)
for _J, (_a, _b) in enumerate(PAIRS_10):
    B10[_J, _a, _b] = 1.0
    B10[_J, _b, _a] = 1.0

G0_4 = np.zeros((4, 4, 4, 4), dtype=np.float64)
for _a in range(4):
    for _b in range(4):
        for _c in range(4):
            for _d in range(4):
                G0_4[_a, _b, _c, _d] = 0.5 * (
                    ETA[_a, _c] * ETA[_b, _d] + ETA[_a, _d] * ETA[_b, _c] - ETA[_a, _b] * ETA[_c, _d]
                )
G0_10 = np.einsum("Iab,abcd,Jcd->IJ", B10.real, G0_4, B10.real)

REPO_MARKER_REL = Path("paper2") / "verification" / "bondi_sachs_4pt_scattering.py"
DEFAULT_OUTPUT_JSON = Path(__file__).resolve().parent / "results_covariant_pv_curated.json"

PAPER1_PAPER2_REGULATOR_DISTINCTION = (
    "Strictly distinct from Paper I's archived fuzzy-sphere action S_FSG and positive Euclidean "
    "reduced-TT model S_redTT_HMC. This covariant background-field higher-order Pauli-Villars + "
    "finite-rank 4D SO(4) spectral construction is a symmetry-preserving EFT regulator for Paper II "
    "valid below M_PV (E << M_PV << Lambda_spec), NOT a unitary UV completion above M_PV "
    "(negative-weight PV ghosts carry wrong-sign norms above threshold s > 4 M_PV^2)."
)


def discover_repo_root(start_path: Path | None = None) -> Path:
    """Resolve the repository root dynamically with zero hardcoded user or worktree paths:
      (i)   Walk upward from start_path (default Path(__file__).resolve()) until
            paper2/verification/bondi_sachs_4pt_scattering.py is found;
      (ii)  Fall back to os.environ.get('FNCG_REPO_ROOT');
      (iii) Fall back to `git rev-parse --show-toplevel` from CWD.
    """
    origin = (start_path if start_path is not None else Path(__file__)).resolve()
    search_dirs = [origin] if origin.is_dir() else []
    search_dirs.extend(origin.parents)
    for cand in search_dirs:
        if (cand / REPO_MARKER_REL).is_file():
            return cand

    env_root = os.environ.get("FNCG_REPO_ROOT", "").strip()
    if env_root:
        cand_env = Path(env_root).expanduser().resolve()
        if (cand_env / REPO_MARKER_REL).is_file():
            return cand_env

    try:
        top = subprocess.check_output(
            ["git", "rev-parse", "--show-toplevel"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        if top:
            cand_git = Path(top).resolve()
            if (cand_git / REPO_MARKER_REL).is_file():
                return cand_git
    except Exception:
        pass

    raise FileNotFoundError(
        f"Unable to locate repository root containing '{REPO_MARKER_REL}'. "
        "Place this file inside the repository, set FNCG_REPO_ROOT, or run from inside a git checkout."
    )


def _read_origin_main_source(rel_path: str, repo_root: Path | None = None) -> str:
    """Read a Paper II reference file strictly read-only from git origin/main
    (falling back to the verified working-tree file if git metadata is absent)."""
    root = repo_root if repo_root is not None else discover_repo_root()
    try:
        return subprocess.check_output(
            ["git", "show", f"origin/main:{rel_path}"],
            cwd=str(root),
            text=True,
            stderr=subprocess.DEVNULL,
        )
    except Exception:
        disk_path = root / rel_path
        if disk_path.is_file():
            return disk_path.read_text()
        raise


def _load_origin_main_module(rel_path: str, mod_name: str, repo_root: Path | None = None) -> types.ModuleType:
    """Strictly read-only in-memory loader of a Python module from git origin/main."""
    src = _read_origin_main_source(rel_path, repo_root=repo_root)
    mod = types.ModuleType(mod_name)
    mod.__file__ = f"git://origin/main/{rel_path}"
    sys.modules[mod_name] = mod
    exec(compile(src, mod.__file__, "exec"), mod.__dict__)
    return mod


def _get_origin_main_commit(repo_root: Path | None = None) -> str:
    root = repo_root if repo_root is not None else discover_repo_root()
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "origin/main"],
            cwd=str(root),
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except Exception:
        return "non_git_snapshot"


def _build_600cell_s3() -> tuple[np.ndarray, np.ndarray]:
    """120 vertices of the regular 600-cell in R^4 (exact SO(4) spherical 11-design on S^3)
    and 60 antipodal representatives. Integrates all degree <= 11 polynomials on S^3 to 1e-16."""
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    verts: list[list[float]] = []
    for i in range(4):
        for s in (1.0, -1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            verts.append(v)
    for signs in itertools.product((0.5, -0.5), repeat=4):
        verts.append(list(signs))
    base = [0.5 * phi, 0.5, 0.5 / phi, 0.0]
    for perm in itertools.permutations(range(4)):
        if sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j]) % 2 != 0:
            continue
        for s0, s1, s2 in itertools.product((1.0, -1.0), repeat=3):
            vals = [s0 * base[0], s1 * base[1], s2 * base[2], 0.0]
            v = [0.0, 0.0, 0.0, 0.0]
            for idx, p_i in enumerate(perm):
                v[p_i] = vals[idx]
            verts.append(v)
    v120 = np.array(verts, dtype=np.float64)
    v60 = np.array([v for v in verts if next(c for c in v if abs(c) > 1e-9) > 0], dtype=np.float64)
    # Wick-rotated covariant 4-vectors l_cov = (-i l_E0, l_E1, l_E2, l_E3), so l_cov . l_up = +|l_E|^2 = +1
    n60 = np.zeros((60, 4), dtype=np.complex128)
    n60[:, 0] = -1j * v60[:, 0]
    n60[:, 1:] = v60[:, 1:]
    n120 = np.zeros((120, 4), dtype=np.complex128)
    n120[:, 0] = -1j * v120[:, 0]
    n120[:, 1:] = v120[:, 1:]
    return n60, n120


N60_COV, N120_COV = _build_600cell_s3()


def build_s3_product_cubature(n_psi: int, n_th: int, n_ph: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Refined product cubature on S^3: Gauss-Chebyshev 2nd kind for (2/pi) sin^2(psi) dpsi,
    Gauss-Legendre for (1/2) sin(th) dth, and uniform midpoint rule for dphi/(2 pi).
    Used for auditing the scope of the 120-vertex 600-cell 11-design (N_4D = 10)."""
    j = np.arange(1, n_psi + 1, dtype=np.float64)
    psi = j * math.pi / (n_psi + 1)
    c_psi = np.cos(psi)
    s_psi = np.sin(psi)
    w_psi = (2.0 / (n_psi + 1)) * (s_psi**2)

    z_th, w_th = np.polynomial.legendre.leggauss(n_th)
    w_th = 0.5 * w_th
    s_th = np.sqrt(np.maximum(0.0, 1.0 - z_th**2))

    phi = (np.arange(n_ph, dtype=np.float64) + 0.5) * (2.0 * math.pi / n_ph)
    w_ph = np.full(n_ph, 1.0 / n_ph, dtype=np.float64)

    CP, ZT, PH = np.meshgrid(c_psi, z_th, phi, indexing="ij")
    SP, ST, _ = np.meshgrid(s_psi, s_th, phi, indexing="ij")
    W = np.einsum("i,j,k->ijk", w_psi, w_th, w_ph).reshape(-1)

    v = np.stack([CP, SP * ST * np.cos(PH), SP * ST * np.sin(PH), SP * ZT], axis=-1).reshape(-1, 4)
    n_cov = np.zeros_like(v, dtype=np.complex128)
    n_cov[:, 0] = -1j * v[:, 0]
    n_cov[:, 1:] = v[:, 1:]
    return v, n_cov, W


def boost_4vec(p: np.ndarray, velocity: tuple[float, float, float]) -> np.ndarray:
    vx, vy, vz = velocity
    b2 = vx * vx + vy * vy + vz * vz
    if b2 == 0.0:
        return np.asarray(p, dtype=np.complex128).copy()
    g = 1.0 / math.sqrt(1.0 - b2)
    b = np.array([vx, vy, vz], dtype=np.complex128)
    bp = np.dot(b, p[1:])
    E_new = g * (p[0] - bp)
    p_new = p[1:] + ((g - 1.0) * bp / b2 - g * p[0]) * b
    return np.array([E_new, p_new[0], p_new[1], p_new[2]], dtype=np.complex128)


def make_4pt_kinematics(
    E: float,
    theta: float,
    phi: float = 0.4,
    euler: tuple[float, float, float] = (0.31, -0.47, 0.22),
    boost: tuple[float, float, float] = (0.18, -0.12, 0.21),
) -> list[np.ndarray]:
    """All-outgoing massless 4-momenta matching Paper II's benchmark convention."""
    p1 = np.array([-E, 0.0, 0.0, -E], dtype=np.complex128)
    p2 = np.array([-E, 0.0, 0.0, +E], dtype=np.complex128)
    st, ct = math.sin(theta), math.cos(theta)
    sp_, cp = math.sin(phi), math.cos(phi)
    p3 = np.array([E, E * st * cp, E * st * sp_, E * ct], dtype=np.complex128)
    p4 = np.array([E, -E * st * cp, -E * st * sp_, -E * ct], dtype=np.complex128)
    a, b, c = euler
    Rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    Ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    R = Rz @ Ry @ Rx
    out = []
    for p in (p1, p2, p3, p4):
        pr = p.copy()
        pr[1:] = R @ p[1:]
        out.append(boost_4vec(pr, boost))
    return out


def mandelstam_stu(p4: list[np.ndarray]) -> tuple[float, float, float]:
    def inv(pa: np.ndarray, pb: np.ndarray) -> float:
        q = pa + pb
        return float(np.real(-(q @ ETA @ q)))

    return inv(p4[0], p4[1]), inv(p4[1], p4[2]), inv(p4[0], p4[2])


def spinor_helicity(p_cart: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    E, px, py, pz = p_cart
    p00, p01, p10, p11 = E + pz, px - 1j * py, px + 1j * py, E - pz
    if abs(p00) >= abs(p11):
        s = np.sqrt(p00)
        return np.array([s, p10 / s], dtype=np.complex128), np.array([s, p01 / s], dtype=np.complex128)
    s = np.sqrt(p11)
    return np.array([p01 / s, s], dtype=np.complex128), np.array([p10 / s, s], dtype=np.complex128)


def ang_br(l1: np.ndarray, l2: np.ndarray) -> complex:
    return complex(l1[0] * l2[1] - l1[1] * l2[0])


def sq_br(lt1: np.ndarray, lt2: np.ndarray) -> complex:
    return complex(lt1[1] * lt2[0] - lt1[0] * lt2[1])


def klt_einstein_m4_mhv(p4: list[np.ndarray], neg_pair: tuple[int, int], kappa: float = 1.0) -> complex:
    lams, lamts = zip(*(spinor_helicity(p) for p in p4))
    a, b = neg_pair
    A1234 = 1j * (ang_br(lams[a], lams[b]) ** 4) / (
        ang_br(lams[0], lams[1]) * ang_br(lams[1], lams[2]) * ang_br(lams[2], lams[3]) * ang_br(lams[3], lams[0])
    )
    A1243 = 1j * (ang_br(lams[a], lams[b]) ** 4) / (
        ang_br(lams[0], lams[1]) * ang_br(lams[1], lams[3]) * ang_br(lams[3], lams[2]) * ang_br(lams[2], lams[0])
    )
    s12 = ang_br(lams[0], lams[1]) * sq_br(lamts[1], lamts[0])
    return -1j * ((kappa / 2.0) ** 2) * s12 * A1234 * A1243


def cov_pol_tensor(p_cart: np.ndarray, hel: int) -> np.ndarray:
    """Exact 4D null transverse-traceless polarization tensor eps_{mu nu} = eps_mu eps_nu
    (radiation-gauge shifted so |eps_mu| <= 1, matching Paper II's spatial_tt_pol phase)."""
    p0 = max(1e-30, abs(float(np.real(p_cart[0]))))
    if abs(float(np.real(p_cart[3]))) / p0 > 0.9:
        q_ref = np.array([1.0, 1.0, 0.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    else:
        q_ref = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    lam_p, lamt_p = spinor_helicity(p_cart)
    lam_q, lamt_q = spinor_helicity(q_ref)
    if hel == +2:
        V = np.outer(lam_q, lamt_p) / (math.sqrt(2.0) * ang_br(lam_q, lam_p))
    elif hel == -2:
        V = -np.outer(lam_p, lamt_q) / (math.sqrt(2.0) * sq_br(lamt_q, lamt_p))
    else:
        raise ValueError(f"Unsupported helicity {hel}")
    eps_up = np.array(
        [V[0, 0] + V[1, 1], V[0, 1] + V[1, 0], 1j * (V[0, 1] - V[1, 0]), V[0, 0] - V[1, 1]],
        dtype=np.complex128,
    )
    eps_rad = eps_up - (eps_up[0] / p_cart[0]) * p_cart
    eps_dn = ETA @ eps_rad
    return np.outer(eps_dn, eps_dn)


# =============================================================================
# 1B. Analytic Continuum Reference Formulas (Strictly External to Core Evaluators)
# =============================================================================
def continuum_all_plus_reference(p4: list[np.ndarray], kappa: float = 1.0) -> complex:
    """Exact continuum pure-Einstein one-loop all-plus amplitude (hep-th/9811140 Eq. 4.14).
    Used strictly for post-hoc verification, NEVER called inside any operator or loop evaluator."""
    lams, lamts = zip(*(spinor_helicity(p) for p in p4))
    s = ang_br(lams[0], lams[1]) * sq_br(lamts[1], lamts[0])
    t = ang_br(lams[1], lams[2]) * sq_br(lamts[2], lamts[1])
    u = ang_br(lams[0], lams[2]) * sq_br(lamts[2], lamts[0])
    ac = (
        ang_br(lams[0], lams[1])
        * ang_br(lams[1], lams[2])
        * ang_br(lams[2], lams[3])
        * ang_br(lams[3], lams[0])
    )
    return -1j * INV16PI2 * ((kappa / 2.0) ** 4) * ((s * t / ac) ** 2) * (s * s + t * t + u * u) / 120.0


def analytic_all_plus_pv_O_invM2_coeff(s: float, t: float, u: float, pv_order: int) -> float:
    """Exact leading O(s / M_PV^2) simplex-moment coefficient for the R_PV-ghost Pauli-Villars
    all-plus (++++) rational amplitude: |amp(M_PV) - amp(inf)| / |amp(inf)| ~ coeff / M_PV^2.
    Shared by Part 3 (5-ghost) and Part 4 (6-ghost double-scaling trajectory)."""
    pv_unit = pv_parameters(1.0, pv_order, m_ir=0.0)
    sum_c_inv_r2 = sum(
        float(sp.Rational(c)) / (r**2) for c, r in zip(pv_unit["c_ghosts_exact"], range(1, pv_order + 1))
    )

    def _smom(p: int, q: int, r: int, s_: int) -> float:
        return math.factorial(p) * math.factorial(q) * math.factorial(r) * math.factorial(s_) / math.factorial(
            p + q + r + s_ + 3
        )

    def _bQ2(a: float, b: float) -> float:
        return a * a * _smom(2, 0, 2, 0) + 2.0 * a * b * _smom(1, 1, 1, 1) + b * b * _smom(0, 2, 0, 2)

    def _bQ3(a: float, b: float) -> float:
        return (
            (a**3) * _smom(3, 0, 3, 0)
            + 3.0 * a * a * b * _smom(2, 1, 2, 1)
            + 3.0 * a * b * b * _smom(1, 2, 1, 2)
            + (b**3) * _smom(0, 3, 0, 3)
        )

    sum_Q2 = _bQ2(s, t) + _bQ2(s, u) + _bQ2(t, u)
    sum_Q3 = _bQ3(s, t) + _bQ3(s, u) + _bQ3(t, u)
    return float(abs((4.0 * sum_c_inv_r2 * sum_Q3) / (-3.0 * sum_Q2)))


def continuum_mhv_dunbar_norridge_nonanalytic(
    s: float, t: float, u: float, m_ir: float, kappa: float = 1.0
) -> dict[str, Any]:
    """Exact continuum pure-Einstein one-loop MHV (--++) amplitude (M^{(1)} / M^{tree})
    from Dunbar & Norridge (1995) hep-th/9408014 Eq. (5.8) / Bjerrum-Bohr et al. (2013) 1310.7590,
    including:
      - exact Weinberg IR single-log + scalar box + non-box A2, A1 terms,
      - exact pure-gravity rational polynomial R_DN(s,t,u) = (tu/(180 s^5))(1682(t^4+u^4)+5303(t^3u+tu^3)+7422 t^2u^2),
      - BOTH the massless-numerator massive-box optical approximation AND the true finite-m massive-graviton
        optical theorem with exact box polynomial 1 - 8(m^2/s) + 20(m^4/s^2) - 16(m^6/s^3) + 2(m^8/s^4).
    Used strictly for post-hoc verification, NEVER called inside any operator or loop evaluator."""
    pref = ((kappa / 2.0) ** 2) * INV16PI2

    def clog_neg(x: float) -> complex:
        return complex(math.log(x), -math.pi) if x > 0.0 else complex(math.log(-x), 0.0)

    Ls, Lt, Lu = clog_neg(s), clog_neg(t), clog_neg(u)
    Lm2 = math.log(m_ir * m_ir)
    F_ir = 2.0 * (s * Ls + t * Lt + u * Lu) * Lm2
    F_box = 2.0 * (u * Ls * Lt + t * Ls * Lu + s * Lt * Lu)
    A2 = (
        t * u * (
            4 * t**6 + 14 * t**5 * u + 28 * t**4 * u**2 + 35 * t**3 * u**3
            + 28 * t**2 * u**4 + 14 * t * u**5 + 4 * u**6
        ) / (s**7)
    )
    A1 = (
        t * u * (t - u) * (
            261 * t**4 + 809 * t**3 * u + 1126 * t**2 * u**2 + 809 * t * u**3 + 261 * u**4
        ) / (30.0 * s**6)
    )
    R_dn = (t * u / (180.0 * (s**5))) * (
        1682.0 * (t**4 + u**4) + 5303.0 * (t**3 * u + t * u**3) + 7422.0 * (t**2 * u**2)
    )
    L_tu = Lt - Lu
    F_dn = A2 * (L_tu * L_tu + math.pi**2) + A1 * L_tu

    if s > 0.0:
        E_cm = 0.5 * math.sqrt(s)
        v = math.sqrt(max(0.0, 1.0 - (m_ir / E_cm) ** 2))
        a_m = (m_ir / E_cm) ** 2

        def exact_s_box_pair(inv_neg: float) -> float:
            b_m = v * v * inv_neg / (E_cm * E_cm)
            sq = math.sqrt(b_m * (b_m + 4.0 * a_m))
            ia = (2.0 / sq) * math.log(
                (math.sqrt(b_m + 4.0 * a_m) + math.sqrt(b_m))
                / (math.sqrt(b_m + 4.0 * a_m) - math.sqrt(b_m))
            )
            return 2.0 * ia / (4.0 * E_cm**4)

        im_massless_num_massive_box = (
            0.5 * (0.5 * v * 4.0 * math.pi / (32.0 * math.pi**2)) * ((kappa / 2.0) ** 2)
            * s * t * u * (exact_s_box_pair(-t) + exact_s_box_pair(-u))
        )
        x_m = (m_ir * m_ir) / s
        massive_box_num_factor = 1.0 - 8.0 * x_m + 20.0 * (x_m**2) - 16.0 * (x_m**3) + 2.0 * (x_m**4)
        im_true_massive_optical = im_massless_num_massive_box * massive_box_num_factor
    else:
        massive_box_num_factor = 1.0
        im_massless_num_massive_box = float(np.imag(pref * (F_ir + F_box + F_dn)))
        im_true_massive_optical = im_massless_num_massive_box

    return {
        "prefactor": pref,
        "A2_ln2_tu": float(A2),
        "A1_ln_tu": float(A1),
        "R_dn_rational": float(R_dn),
        "donoghue_A1_over_t_exact": -87.0 / 10.0,
        "donoghue_A2_over_t_exact": -4.0,
        "ratio_ir_only": complex(pref * F_ir),
        "ratio_box_only": complex(pref * F_box),
        "ratio_dn_nonbox": complex(pref * F_dn),
        "ratio_dn_rational": float(pref * R_dn),
        "ratio_nonanalytic_total": complex(pref * (F_ir + F_box + F_dn)),
        "ratio_full_dn_total": complex(pref * (F_ir + F_box + F_dn + R_dn)),
        "massive_box_numerator_poly_factor": float(massive_box_num_factor),
        "im_ratio_massless_num_massive_box": float(im_massless_num_massive_box),
        "im_ratio_true_massive_graviton_optical": float(im_true_massive_optical),
        "weinberg_re_slope_exact": float(-2.0 * (s * math.log(abs(s)) + t * math.log(abs(t)) + u * math.log(abs(u))) * pref),
        "weinberg_im_slope_exact": float(s / (32.0 * math.pi)) if s > 0 else 0.0,
    }


# =============================================================================
# 2. Part 1: Exact SymPy Background-Field Operators & Multilinear Jet Engine
# =============================================================================
def derive_background_field_operators_sympy() -> dict[str, Any]:
    """Exact rational SymPy derivation of the background-field de Donder spin-2 operator
    Delta^{(2)}[bar_g] and spin-1 Faddeev-Popov ghost operator Delta^{(1)}[bar_g] directly
    from (2/kappa^2) sqrt(-g) R(g) - sqrt(-bar_g) bar_g^{mu nu} F_mu F_nu on a generic
    (non-Ricci-flat) 4D curved metric, plus Ricci-flat reduction and exact Seeley-DeWitt
    a_0, a_1, a_2 heat-kernel coefficients ('t Hooft-Veltman 1974 & Christensen-Duff 1980)."""
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3")
    xs = [x0, x1, x2, x3]
    eta_s = sp.diag(-1, 1, 1, 1)
    a1, a2, a3, a4, a5, a6, a7, wp, wx = sp.symbols("a1 a2 a3 a4 a5 a6 a7 wp wx")
    eb, eh = sp.symbols("eb eh")

    q = sp.zeros(4, 4)
    pp_wave = wp * (x1**2 - x2**2) + 2 * wx * x1 * x2
    q[0, 0] = a1 * x1**2 + a2 * x2**2 + a5 * x1 * x2 + pp_wave
    q[3, 3] = pp_wave
    q[0, 3] = q[3, 0] = -pp_wave
    q[1, 1] = a3 * x0**2 + a4 * x2**2 + a6 * x0 * x3
    q[2, 2] = a7 * x3**2 + a1 * x0**2
    q[0, 1] = q[1, 0] = a5 * x2 * x3
    q[1, 2] = q[2, 1] = a6 * x0 * x1
    q[2, 3] = q[3, 2] = a4 * x0 * x1

    H = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"h{min(i, j)}{max(i, j)}"))
    M = eb * q + eh * H

    def trunc(expr: sp.Expr) -> sp.Expr:
        poly = sp.Poly(sp.expand(expr), eb, eh)
        out = sp.Integer(0)
        for (p, r), coeff in poly.terms():
            if p <= 1 and r <= 1:
                out += coeff * eb**p * eh**r
        return out

    g = eta_s + M
    g_inv = (eta_s - eta_s * M * eta_s + eta_s * M * eta_s * M * eta_s).applyfunc(trunc)
    assert (g * g_inv).applyfunc(trunc) == sp.eye(4)

    tr1 = trunc((eta_s * M).trace())
    tr2 = trunc((eta_s * M * eta_s * M).trace())
    sqrt_mg = trunc(1 + sp.Rational(1, 2) * tr1 + sp.Rational(1, 8) * tr1**2 - sp.Rational(1, 4) * tr2)

    dg = [[[sp.diff(g[m, n], xs[a]) for n in range(4)] for m in range(4)] for a in range(4)]
    Gamma = [
        [
            [
                trunc(sum(g_inv[l, s] * (dg[m][n][s] + dg[n][m][s] - dg[s][m][n]) for s in range(4)) / 2)
                for n in range(4)
            ]
            for m in range(4)
        ]
        for l in range(4)
    ]
    subs0 = {x0: 0, x1: 0, x2: 0, x3: 0}
    dGamma0 = [
        [[[sp.diff(Gamma[l][m][n], xs[a]).subs(subs0) for n in range(4)] for m in range(4)] for l in range(4)]
        for a in range(4)
    ]
    ginv0 = g_inv.subs(subs0)
    smg0 = sqrt_mg.subs(subs0)

    Riem_up = [
        [
            [[trunc(dGamma0[m][r][n][s] - dGamma0[n][r][m][s]) for n in range(4)] for m in range(4)]
            for s in range(4)
        ]
        for r in range(4)
    ]
    Ric_dn = sp.Matrix(4, 4, lambda s, n: trunc(sum(Riem_up[r][s][r][n] for r in range(4))))
    R_sc = trunc(sum(ginv0[s, n] * Ric_dn[s, n] for s in range(4) for n in range(4)))
    G_up = sp.Matrix(
        4,
        4,
        lambda m, n: trunc(
            sum(ginv0[m, s] * ginv0[n, t] * Ric_dn[s, t] for s in range(4) for t in range(4))
            - sp.Rational(1, 2) * ginv0[m, n] * R_sc
        ),
    )
    E_EH_11 = sp.Matrix(4, 4, lambda m, n: sp.expand(sp.diff(sp.diff(trunc(-2 * smg0 * G_up[m, n]), eh), eb)))

    bGamma = [[[Gamma[l][m][n].subs(eh, 0) for n in range(4)] for m in range(4)] for l in range(4)]
    F_dn = []
    for a in range(4):
        t1 = sum(
            eta_s[l, c] * (-bGamma[p][c][l] * H[p, a] - bGamma[p][c][a] * H[l, p])
            for l in range(4)
            for c in range(4)
            for p in range(4)
        )
        t2 = -sp.Rational(1, 2) * sum(
            eta_s[r, s] * (-2 * bGamma[p][a][r] * H[p, s])
            for r in range(4)
            for s in range(4)
            for p in range(4)
        )
        F_dn.append(sp.expand(t1 + t2))
    dF0 = sp.Matrix(4, 4, lambda m, n: sp.expand(sp.diff(F_dn[n], xs[m]).subs(subs0)))
    E_gf_11 = sp.Matrix(
        4,
        4,
        lambda m, n: sp.expand(
            sp.diff(
                sum(eta_s[m, p] * eta_s[n, r] * (dF0[p, r] + dF0[r, p]) for p in range(4) for r in range(4))
                - eta_s[m, n] * sum(eta_s[p, r] * dF0[p, r] for p in range(4) for r in range(4)),
                eb,
            )
        ),
    )

    E_tot_11 = E_EH_11 + E_gf_11
    Delta2_H = sp.Matrix(
        4,
        4,
        lambda a, b: sp.expand(
            -(
                sum(eta_s[a, m] * eta_s[b, n] * E_tot_11[m, n] for m in range(4) for n in range(4))
                - sp.Rational(1, 2) * eta_s[a, b] * sum(eta_s[m, n] * E_tot_11[m, n] for m in range(4) for n in range(4))
            )
        ),
    )

    bRiem_up = [
        [[[sp.diff(Riem_up[r][s][m][n].subs(eh, 0), eb) for n in range(4)] for m in range(4)] for s in range(4)]
        for r in range(4)
    ]
    bRiem_dn = [
        [[[sum(eta_s[r, p] * bRiem_up[p][s][m][n] for p in range(4)) for n in range(4)] for m in range(4)] for s in range(4)]
        for r in range(4)
    ]
    bRic_dn = sp.Matrix(4, 4, lambda s, n: sp.diff(Ric_dn[s, n].subs(eh, 0), eb))
    bR_sc = sp.diff(R_sc.subs(eh, 0), eb)

    neg_Box_H = sp.Matrix(
        4,
        4,
        lambda a, b: sp.expand(
            sp.diff(
                -sum(
                    eta_s[c, d]
                    * sp.diff(-sum(bGamma[p][c][a] * H[p, b] + bGamma[p][c][b] * H[a, p] for p in range(4)), xs[d]).subs(subs0)
                    for c in range(4)
                    for d in range(4)
                ),
                eb,
            )
        ),
    )
    End_H = (Delta2_H - neg_Box_H).applyfunc(sp.expand)

    H_up = eta_s * H * eta_s
    trH = (eta_s * H).trace()
    B1 = sp.Matrix(4, 4, lambda a, b: sp.expand(sum(bRiem_dn[a][r][b][s] * H_up[r, s] for r in range(4) for s in range(4))))
    B2 = sp.Matrix(
        4,
        4,
        lambda a, b: sp.expand(
            sum(bRic_dn[a, r] * eta_s[r, s] * H[s, b] + bRic_dn[b, r] * eta_s[r, s] * H[s, a] for r in range(4) for s in range(4))
        ),
    )
    B3 = sp.Matrix(4, 4, lambda a, b: sp.expand(bR_sc * H[a, b]))
    B4 = sp.Matrix(4, 4, lambda a, b: sp.expand(eta_s[a, b] * sum(bRic_dn[r, s] * H_up[r, s] for r in range(4) for s in range(4))))
    B5 = sp.Matrix(4, 4, lambda a, b: sp.expand(bRic_dn[a, b] * trH))
    B6 = sp.Matrix(4, 4, lambda a, b: sp.expand(eta_s[a, b] * bR_sc * trH))

    cs = sp.symbols("c1 c2 c3 c4 c5 c6")
    diff_M = End_H - (cs[0] * B1 + cs[1] * B2 + cs[2] * B3 + cs[3] * B4 + cs[4] * B5 + cs[5] * B6)
    vars_sym = [a1, a2, a3, a4, a5, a6, a7, wp, wx] + [H[i, j] for i in range(4) for j in range(i, 4)]
    eqs = []
    for i in range(4):
        for j in range(i, 4):
            eqs.extend(sp.Poly(diff_M[i, j], *vars_sym).coeffs())
    sol_s2 = sp.solve(eqs, cs)
    res_s2 = diff_M.subs(sol_s2).applyfunc(sp.expand)
    s2_nonzero = sum(1 for x in res_s2 if x != 0)
    assert s2_nonzero == 0

    xi = sp.Matrix(4, 1, lambda i, _: sp.Symbol(f"xi{i}"))
    dh_xi = sp.Matrix(4, 4, lambda a, b: -2 * sum(bGamma[p][a][b] * xi[p] for p in range(4)))
    F_xi_0 = sp.Matrix(
        4,
        1,
        lambda m, _: sp.expand(
            sp.diff(
                sum(eta_s[l, c] * sp.diff(dh_xi[l, m], xs[c]).subs(subs0) for l in range(4) for c in range(4))
                - sp.Rational(1, 2) * sum(eta_s[r, s] * sp.diff(dh_xi[r, s], xs[m]).subs(subs0) for r in range(4) for s in range(4)),
                eb,
            )
        ),
    )
    neg_Box_xi = sp.Matrix(
        4,
        1,
        lambda m, _: sp.expand(
            sp.diff(
                -sum(eta_s[c, d] * sp.diff(-sum(bGamma[p][c][m] * xi[p] for p in range(4)), xs[d]).subs(subs0) for c in range(4) for d in range(4)),
                eb,
            )
        ),
    )
    Delta1_xi = -F_xi_0
    End_xi = (Delta1_xi - neg_Box_xi).applyfunc(sp.expand)
    Ric_xi = sp.Matrix(4, 1, lambda m, _: sp.expand(sum(bRic_dn[m, r] * eta_s[r, n] * xi[n] for r in range(4) for n in range(4))))
    c_gh = sp.Symbol("c_gh")
    diff_gh = (End_xi - c_gh * Ric_xi).applyfunc(sp.expand)
    eqs_gh = []
    for m in range(4):
        eqs_gh.extend(sp.Poly(diff_gh[m], a1, a2, a3, a4, a5, a6, a7, wp, wx, xi[0], xi[1], xi[2], xi[3]).coeffs())
    sol_gh = sp.solve(eqs_gh, [c_gh])
    res_gh = diff_gh.subs(sol_gh).applyfunc(sp.expand)
    gh_nonzero = sum(1 for x in res_gh if x != 0)
    assert gh_nonzero == 0

    ric_eqs = []
    for i in range(4):
        for j in range(i, 4):
            if bRic_dn[i, j] != 0:
                ric_eqs.append(bRic_dn[i, j])
    sol_rf = sp.solve(ric_eqs, [a1, a2, a3, a4, a5, a6, a7])
    rf_s2_res = (End_H - (-2) * B1).subs(sol_rf).applyfunc(sp.expand)
    rf_gh_res = End_xi.subs(sol_rf).applyfunc(sp.expand)
    rf_riem_nonzero = sum(
        1 for r in range(4) for s in range(4) for m in range(4) for n in range(4)
        if sp.expand(bRiem_dn[r][s][m][n].subs(sol_rf)) != 0
    )
    assert rf_riem_nonzero > 0, "Ricci-flat test background must have nonvanishing Weyl curvature"
    assert sum(1 for x in rf_s2_res if x != 0) == 0
    assert sum(1 for x in rf_gh_res if x != 0) == 0

    rng = np.random.default_rng(42)
    invs, a1_vals, a2_vals = [], [], []
    for _ in range(5):
        A = rng.normal(size=(4, 4, 4, 4))
        A = 0.25 * (A + A.transpose(1, 0, 2, 3) + A.transpose(0, 1, 3, 2) + A.transpose(1, 0, 3, 2))
        dG = np.zeros((4, 4, 4, 4))
        for a in range(4):
            for l in range(4):
                for m in range(4):
                    for n in range(4):
                        dG[a, l, m, n] = 0.5 * ETA[l, l] * (A[n, l, m, a] + A[m, l, n, a] - A[m, n, l, a])
        R_u = np.zeros((4, 4, 4, 4))
        for r in range(4):
            for s in range(4):
                for m in range(4):
                    for n in range(4):
                        R_u[r, s, m, n] = dG[m, r, n, s] - dG[n, r, m, s]
        R_d = np.einsum("rp,psmn->rsmn", ETA, R_u)
        Ric = np.einsum("rsrn->sn", R_u)
        Rsc = float(np.einsum("sn,sn->", ETA, Ric))
        Riem2 = float(np.einsum("abcd,ap,bq,cr,ds,pqrs->", R_d, ETA, ETA, ETA, ETA, R_d))
        Ric2 = float(np.einsum("ab,ap,bq,pq->", Ric, ETA, ETA, Ric))
        R2 = Rsc * Rsc

        E2 = np.zeros((10, 10))
        for col in range(10):
            H_m = B10[col].real
            H_u = ETA @ H_m @ ETA
            trH_n = float(np.trace(ETA @ H_m))
            out = (
                -2.0 * np.einsum("arbs,rs->ab", R_d, H_u)
                - 1.0 * (Ric @ ETA @ H_m + (Ric @ ETA @ H_m).T)
                + 1.0 * Rsc * H_m
                + 1.0 * ETA * float(np.einsum("rs,rs->", Ric, H_u))
                + 1.0 * Ric * trH_n
                - 0.5 * ETA * Rsc * trH_n
            )
            E2[:, col] = [0.5 * (out[a, b] + out[b, a]) for a, b in PAIRS_10]
        EV2 = -E2
        Om2 = np.zeros((4, 4, 10, 10))
        for m in range(4):
            for n in range(4):
                for col in range(10):
                    H_m = B10[col].real
                    out = -np.einsum("pa,pb->ab", R_u[:, :, m, n], H_m) - np.einsum("pb,ap->ab", R_u[:, :, m, n], H_m)
                    Om2[m, n, :, col] = [0.5 * (out[a, b] + out[b, a]) for a, b in PAIRS_10]
        tr_Om2_sq = float(np.einsum("mp,nq,mnij,pqji->", ETA, ETA, Om2, Om2))

        EV1 = Ric @ ETA
        Om1 = np.zeros((4, 4, 4, 4))
        for m in range(4):
            for n in range(4):
                Om1[m, n] = -R_u[:, :, m, n].T
        tr_Om1_sq = float(np.einsum("mp,nq,mnij,pqji->", ETA, ETA, Om1, Om1))

        def _a1_a2(N: int, EV: np.ndarray, tr_om: float) -> tuple[float, float]:
            return (
                float(np.trace(EV)) + (N / 6.0) * Rsc,
                0.5 * float(np.trace(EV @ EV))
                + (Rsc / 6.0) * float(np.trace(EV))
                + (N / 72.0) * R2
                + (N / 180.0) * (Riem2 - Ric2)
                + (1.0 / 12.0) * tr_om,
            )

        a1_2, a2_2 = _a1_a2(10, EV2, tr_Om2_sq)
        a1_1, a2_1 = _a1_a2(4, EV1, tr_Om1_sq)
        invs.append([Riem2, Ric2, R2])
        a1_vals.append((a1_2 - 2.0 * a1_1) / Rsc)
        a2_vals.append(a2_2 - 2.0 * a2_1)

    sol_a2, *_ = np.linalg.lstsq(np.array(invs), np.array(a2_vals), rcond=None)
    cE = float(sol_a2[0])
    cRic = float(sol_a2[1] + 4.0 * cE)
    cR2 = float(sol_a2[2] - cE)

    return {
        "spin2_general_coeffs_exact": {str(k): str(v) for k, v in sol_s2.items()},
        "spin2_symbolic_residual_nonzero_entries": int(s2_nonzero),
        "spin1_ghost_ricci_coeff_exact": str(sol_gh[c_gh]),
        "spin1_symbolic_residual_nonzero_entries": int(gh_nonzero),
        "ricci_flat_spin2_riemann_coeff": -2,
        "ricci_flat_spin2_residual_nonzero": int(sum(1 for x in rf_s2_res if x != 0)),
        "ricci_flat_spin1_residual_nonzero": int(sum(1 for x in rf_gh_res if x != 0)),
        "ricci_flat_weyl_nonzero_components": int(rf_riem_nonzero),
        "seeley_dewitt_a0_net_dof": 2,
        "seeley_dewitt_a1_over_R_exact": "-23/3",
        "seeley_dewitt_a1_over_R_measured": float(np.mean(a1_vals)),
        "seeley_dewitt_a1_err": float(abs(np.mean(a1_vals) - (-23.0 / 3.0))),
        "thooft_veltman_half_a2_E4": float(cE / 2.0),
        "thooft_veltman_half_a2_E4_exact": "53/90",
        "thooft_veltman_half_a2_Ric2": float(cRic / 2.0),
        "thooft_veltman_half_a2_Ric2_exact": "7/20",
        "thooft_veltman_half_a2_R2": float(cR2 / 2.0),
        "thooft_veltman_half_a2_R2_exact": "1/120",
        "thooft_veltman_max_err": float(
            max(abs(cE / 2.0 - 53.0 / 90.0), abs(cRic / 2.0 - 7.0 / 20.0), abs(cR2 / 2.0 - 1.0 / 120.0))
        ),
    }


# ---------- General 2^order Multilinear Jet Algebra ----------
@dataclasses.dataclass
class OperatorTamperFlags:
    drop_ghost: bool = False
    drop_H2: bool = False
    drop_riemann_endo: bool = False
    drop_dlam_cc: bool = False
    drop_eh_renorm: bool = False


def _jet_mul(A: np.ndarray, B: np.ndarray, n_masks: int) -> np.ndarray:
    out = np.zeros_like(A)
    full = n_masks - 1
    for m1 in range(n_masks):
        if not np.any(A[m1]):
            continue
        rem = full ^ m1
        m2 = rem
        while True:
            out[m1 | m2] += A[m1] * B[m2]
            if m2 == 0:
                break
            m2 = (m2 - 1) & rem
    return out


def _jet_einsum(subscripts: str, A: np.ndarray, B: np.ndarray, n_masks: int) -> np.ndarray:
    sample = np.einsum(subscripts, A[0], B[0])
    out = np.zeros((n_masks,) + sample.shape, dtype=np.complex128)
    full = n_masks - 1
    nzA = [m for m in range(n_masks) if np.any(A[m])]
    nzB = {m for m in range(n_masks) if np.any(B[m])}
    for m1 in nzA:
        rem = full ^ m1
        m2 = rem
        while True:
            if m2 in nzB:
                out[m1 | m2] += np.einsum(subscripts, A[m1], B[m2])
            if m2 == 0:
                break
            m2 = (m2 - 1) & rem
    return out


def _jet_deriv(A: np.ndarray, p_cov: np.ndarray) -> np.ndarray:
    return 1j * np.einsum("ka,k...->ka...", p_cov, A)


def build_background_operators(
    g_jet: np.ndarray,
    p_cov: np.ndarray,
    order: int,
    flags: OperatorTamperFlags | None = None,
    include_scalar: bool = False,
) -> dict[str, np.ndarray]:
    """Build exact density-weighted orthonormal background-field fluctuation operators
    tilde_Delta^{(2)}[bar_g] (10x10), tilde_Delta^{(1)}[bar_g] (4x4), and optionally
    scalar tilde_Delta^{(0)}[bar_g] (1x1) across all 2^order multilinear subset masks."""
    if flags is None:
        flags = OperatorTamperFlags()
    n_masks = 1 << order
    dg = g_jet.copy()
    dg[0] = 0.0
    X = np.einsum("ac,kcb->kab", ETA, dg)
    I4 = np.zeros_like(X)
    I4[0] = np.eye(4)
    Xs = [I4, X]
    for _ in range(2, order + 1):
        Xs.append(_jet_einsum("ac,cb->ab", Xs[-1], X, n_masks))
    inv_L = sum(((-1) ** k) * Xs[k] for k in range(order + 1))
    g_inv = np.einsum("kac,cb->kab", inv_L, ETA)

    c_p = [1.0, 0.5, -0.125, 0.0625, -5.0 / 128.0][: order + 1]
    c_m = [1.0, -0.5, 0.375, -5.0 / 16.0, 35.0 / 128.0][: order + 1]
    e_dn = sum(c_p[k] * Xs[k] for k in range(order + 1))
    e_up = sum(c_m[k] * Xs[k] for k in range(order + 1))

    trL = sum((((-1) ** (k - 1)) / k) * np.einsum("kaa->k", Xs[k]) for k in range(1, order + 1))

    def exp_jet(s: float) -> np.ndarray:
        y = s * trL
        ys = [np.zeros(n_masks, dtype=np.complex128)]
        ys[0][0] = 1.0
        for k in range(1, order + 1):
            ys.append(_jet_mul(ys[-1], y, n_masks) / k)
        return sum(ys)

    sqrt_mg = exp_jet(0.5)
    g_p14 = exp_jet(0.25)
    g_m14 = exp_jet(-0.25)

    dg_d = _jet_deriv(g_jet, p_cov)
    S = dg_d.transpose(0, 3, 1, 2) + dg_d.transpose(0, 3, 2, 1) - dg_d
    Gamma = 0.5 * _jet_einsum("ls,smn->lmn", g_inv, S, n_masks)
    dGamma = _jet_deriv(Gamma, p_cov)
    GG = _jet_einsum("rml,lns->rsmn", Gamma, Gamma, n_masks)
    R_up = (
        dGamma.transpose(0, 2, 4, 1, 3)
        - dGamma.transpose(0, 2, 4, 3, 1)
        + GG
        - GG.transpose(0, 1, 2, 4, 3)
    )
    R_dn = _jet_einsum("rp,psmn->rsmn", g_jet, R_up, n_masks)
    Ric = np.einsum("krsrn->ksn", R_up)
    R_sc = _jet_einsum("sn,sn->", g_inv, Ric, n_masks)
    G_dn = Ric - 0.5 * _jet_einsum("mn,->mn", g_jet, R_sc, n_masks)
    gGamma = _jet_einsum("ab,lab->l", g_inv, Gamma, n_masks)

    # Spin-2 operator (10x10)
    ee_dn = _jet_einsum("cm,dn->cdmn", e_dn, e_dn, n_masks)
    F2 = np.einsum("kcdmn,Jcd->kJmn", _jet_einsum(",cdmn->cdmn", g_m14, ee_dn, n_masks), B10)
    ee_up = _jet_einsum("ma,nb->abmn", e_up, e_up, n_masks)
    U2_full = _jet_einsum(",abmn->abmn", g_p14, ee_up, n_masks)
    U2 = np.zeros((n_masks, 10, 4, 4), dtype=np.complex128)
    for I, (a, b) in enumerate(PAIRS_10):
        U2[:, I] = 0.5 * (U2_full[:, a, b] + U2_full[:, b, a])

    dF2 = _jet_deriv(F2, p_cov)
    nF2 = (
        dF2
        - _jet_einsum("lam,Jln->aJmn", Gamma, F2, n_masks)
        - _jet_einsum("lan,Jml->aJmn", Gamma, F2, n_masks)
    )
    dnF2 = _jet_deriv(nF2, p_cov)
    nnF2 = (
        dnF2
        - _jet_einsum("lba,lJmn->baJmn", Gamma, nF2, n_masks)
        - _jet_einsum("lbm,aJln->baJmn", Gamma, nF2, n_masks)
        - _jet_einsum("lbn,aJml->baJmn", Gamma, nF2, n_masks)
    )
    neg_Box_F2 = -_jet_einsum("ba,baJmn->Jmn", g_inv, nnF2, n_masks)

    F2_mx = _jet_einsum("rp,Jpn->Jrn", g_inv, F2, n_masks)
    F2_up = _jet_einsum("sq,Jrq->Jrs", g_inv, F2_mx, n_masks)
    trF2 = _jet_einsum("rs,Jrs->J", g_inv, F2, n_masks)
    Ric_F2 = _jet_einsum("rs,Jrs->J", Ric, F2_up, n_masks)
    riem_coeff = 0.0 if flags.drop_riemann_endo else -2.0
    E2_F2 = (
        riem_coeff * _jet_einsum("mrns,Jrs->Jmn", R_dn, F2_up, n_masks)
        - _jet_einsum("mr,Jrn->Jmn", Ric, F2_mx, n_masks)
        - _jet_einsum("nr,Jrm->Jmn", Ric, F2_mx, n_masks)
        + _jet_einsum(",Jmn->Jmn", R_sc, F2, n_masks)
        + _jet_einsum("mn,J->Jmn", g_jet, Ric_F2, n_masks)
        + _jet_einsum("mn,J->Jmn", Ric, trF2, n_masks)
        - 0.5 * _jet_einsum("mn,J->Jmn", _jet_einsum("mn,->mn", g_jet, R_sc, n_masks), trF2, n_masks)
    )
    B2_raw = -2j * _jet_einsum("ab,aJmn->bJmn", g_inv, nF2, n_masks) + 1j * _jet_einsum("b,Jmn->bJmn", gGamma, F2, n_masks)
    B2 = _jet_einsum("Imn,bJmn->bIJ", U2, B2_raw, n_masks)
    C2 = _jet_einsum("Imn,Jmn->IJ", U2, neg_Box_F2 + E2_F2, n_masks)
    A_dg = g_inv.copy()
    A_dg[0] = 0.0

    # Spin-1 Faddeev-Popov ghost operator (4x4)
    F1 = _jet_einsum(",am->am", g_m14, e_dn, n_masks)
    U1 = _jet_einsum(",ma->am", g_p14, e_up, n_masks)
    dF1 = _jet_deriv(F1, p_cov)
    nF1 = dF1 - _jet_einsum("lam,Jl->aJm", Gamma, F1, n_masks)
    dnF1 = _jet_deriv(nF1, p_cov)
    nnF1 = (
        dnF1
        - _jet_einsum("lba,lJm->baJm", Gamma, nF1, n_masks)
        - _jet_einsum("lbm,aJl->baJm", Gamma, nF1, n_masks)
    )
    neg_Box_F1 = -_jet_einsum("ba,baJm->Jm", g_inv, nnF1, n_masks)
    F1_up = _jet_einsum("rs,Js->Jr", g_inv, F1, n_masks)
    E1_F1 = -_jet_einsum("mr,Jr->Jm", Ric, F1_up, n_masks)
    B1_raw = -2j * _jet_einsum("ab,aJm->bJm", g_inv, nF1, n_masks) + 1j * _jet_einsum("b,Jm->bJm", gGamma, F1, n_masks)
    B1 = _jet_einsum("Im,bJm->bIJ", U1, B1_raw, n_masks)
    C1 = _jet_einsum("Im,Jm->IJ", U1, neg_Box_F1 + E1_F1, n_masks)

    out: dict[str, np.ndarray] = {
        "A_dg": A_dg,
        "B2": B2,
        "C2": C2,
        "B1": B1,
        "C1": C1,
        "sqrt_mg": sqrt_mg,
        "Ric": Ric,
        "R_sc": R_sc,
        "G_dn": G_dn,
        "S_eh_full": 2.0 * _jet_mul(sqrt_mg, R_sc, n_masks),
    }
    if include_scalar:
        dF0 = _jet_deriv(g_m14, p_cov)
        dnF0 = _jet_deriv(dF0, p_cov)
        nnF0 = dnF0 - _jet_einsum("lba,l->ba", Gamma, dF0, n_masks)
        neg_Box_F0 = -_jet_einsum("ba,ba->", g_inv, nnF0, n_masks)
        B0_raw = -2j * _jet_einsum("ab,a->b", g_inv, dF0, n_masks) + 1j * _jet_einsum("b,->b", gGamma, g_m14, n_masks)
        out["B0"] = _jet_einsum(",b->b", g_p14, B0_raw, n_masks)[:, :, None, None]
        out["C0"] = _jet_mul(g_p14, neg_Box_F0, n_masks)[:, None, None]
    return out


def build_4pt_background_jet(
    p4: list[np.ndarray],
    H1_list: list[np.ndarray],
    flags: OperatorTamperFlags | None = None,
    include_scalar: bool = False,
) -> tuple[dict[str, np.ndarray], np.ndarray, dict[str, float]]:
    """Build exact 4-graviton background metric jet bar_g = eta + H^{(1)} + H^{(2)} solving
    G^{(1)}[H^{(2)}] = -G^{(2)}[H^{(1)}, H^{(1)}] in de Donder gauge, and compile Delta^{(2)}, Delta^{(1)}."""
    if flags is None:
        flags = OperatorTamperFlags()
    p_cov = np.zeros((16, 4), dtype=np.complex128)
    for m in range(1, 16):
        p_sum = sum((p4[i] for i in range(4) if (m >> i) & 1), np.zeros(4, dtype=np.complex128))
        p_cov[m] = ETA @ p_sum

    g_jet = np.zeros((16, 4, 4), dtype=np.complex128)
    g_jet[0] = ETA
    for i in range(4):
        g_jet[1 << i] = H1_list[i]

    ops1 = build_background_operators(g_jet, p_cov, order=4, flags=flags, include_scalar=False)
    max_div_G2 = 0.0
    if not flags.drop_H2:
        for m in range(16):
            if bin(m).count("1") == 2:
                P_cov = p_cov[m]
                P_up = ETA @ P_cov
                P2 = complex(P_up @ P_cov)
                G2 = ops1["G_dn"][m]
                max_div_G2 = max(max_div_G2, float(np.linalg.norm(P_up @ G2)))
                bar_H2 = -(2.0 / P2) * G2
                tr_bar = complex(np.einsum("ab,ab->", ETA, bar_H2))
                g_jet[m] = bar_H2 - 0.5 * ETA * tr_bar

    ops = build_background_operators(g_jet, p_cov, order=4, flags=flags, include_scalar=include_scalar)
    max_ric_o2 = max(float(np.linalg.norm(ops["Ric"][m])) for m in range(16) if bin(m).count("1") in (1, 2))
    diag_info = {"max_bianchi_div_G2": max_div_G2, "max_ricci_through_O2": max_ric_o2}
    return ops, p_cov, diag_info


# =============================================================================
# 3. Exact PV Parameters, 4D Master Integrals & Fast Two-Stage Telescoping Engine
# =============================================================================
def pv_parameters(M_pv: float, pv_order: int, m_ir: float = 0.0) -> dict[str, Any]:
    """Exact higher-order Pauli-Villars mass spectrum M_r^2 = m_ir^2 + (r * M_pv)^2 (r=0..pv_order)
    and exact rational weights c_r satisfying sum_{r=0}^{pv_order} c_r M_r^{2p} = 0 for p=0..pv_order-1."""
    ratios = [sp.Integer(r) for r in range(1, pv_order + 1)]
    A = sp.Matrix([[r ** (2 * p) for r in ratios] for p in range(pv_order)])
    b = sp.Matrix([-1] + [0] * (pv_order - 1))
    c_rat = [sp.Rational(x) for x in A.LUsolve(b)]
    cs = np.array([1.0] + [float(x) for x in c_rat], dtype=np.float64)
    r_arr = np.arange(0, pv_order + 1, dtype=np.float64)
    Ms = np.sqrt(m_ir * m_ir + (M_pv * r_arr) ** 2)
    moments = {
        f"sum_c_r{2 * p}": str(sum(c * (r ** (2 * p)) for c, r in zip(c_rat, ratios)))
        for p in range(pv_order, pv_order + 3)
    }
    return {
        "pv_order": pv_order,
        "M_pv": float(M_pv),
        "m_ir": float(m_ir),
        "M_max": float(Ms[-1]),
        "Ms": Ms,
        "cs": cs,
        "c_ghosts_exact": [str(x) for x in c_rat],
        "sum_c_ghosts": float(np.sum(cs[1:])),
        "moments_exact": moments,
    }


def _Li2(z: complex) -> complex:
    return complex(spence(1.0 - z))


def D0_scalar(A_inv: float, B_inv: float, M: float) -> complex:
    """Exact int_{Delta_3} d^3x / (M^2 - A_inv x1 x3 - B_inv x2 x4 - i0)^2 to ~15 digits."""
    scale = max(abs(A_inv), abs(B_inv), 1e-12)
    if M * M > 10.0 * scale:
        xg, wg = np.polynomial.legendre.leggauss(10)
        un, wu = 0.5 * (xg + 1.0), 0.5 * wg
        U, V, W = np.meshgrid(un, un, un, indexing="ij")
        WT = np.einsum("i,j,k->ijk", wu, wu, wu)
        x1, x2, x3, x4 = U, (1 - U) * V, (1 - U) * (1 - V) * W, (1 - U) * (1 - V) * (1 - W)
        jac = ((1 - U) ** 2) * (1 - V) * WT
        return complex(np.sum(jac / ((M * M - A_inv * x1 * x3 - B_inv * x2 * x4) ** 2)))
    r0 = (M * M) * (A_inv + B_inv) / (A_inv * B_inv)
    beta_st = cmath.sqrt(1.0 - 4.0 * r0)
    u_p = 0.5 * (1.0 + beta_st)
    u_m = 0.5 * (1.0 - beta_st)

    def int_log(k_inv: float) -> complex:
        m2_c = complex(M * M, -1e-24 * max(1.0, abs(k_inv)))
        bk = cmath.sqrt(1.0 - 4.0 * m2_c / k_inv)
        a = 0.5 * (1.0 + bk)
        b = 0.5 * (1.0 - bk)

        def J_root(root: complex, c: complex) -> complex:
            return (
                cmath.log(1.0 - c / root) * cmath.log((1.0 - c) / (-c))
                - _Li2((1.0 - c) / (root - c))
                + _Li2((-c) / (root - c))
            )

        return (J_root(a, u_m) + J_root(b, u_m) - J_root(a, u_p) - J_root(b, u_p)) / beta_st

    return (int_log(A_inv) + int_log(B_inv)) / (A_inv * B_inv)


def C0_scalar(s_inv: float, M: float) -> complex:
    """Exact int_{Delta_2} d^2x / (M^2 - s_inv x1 x2 - i0) to 15 digits."""
    if abs(s_inv) < 1e-13:
        return complex(0.5 / (M * M), 0.0)
    if M * M > 10.0 * abs(s_inv):
        xg, wg = np.polynomial.legendre.leggauss(12)
        u, wu = 0.5 * (xg + 1.0), 0.5 * wg
        U, V = np.meshgrid(u, u, indexing="ij")
        W = np.outer(wu, wu) * (1.0 - U)
        return complex(np.sum(W / (M * M - s_inv * U * (1.0 - U) * V)))
    m2_c = complex(M * M, -1e-24 * max(1.0, abs(s_inv)))
    beta = cmath.sqrt(1.0 - 4.0 * m2_c / s_inv)
    return -0.5 * (cmath.log((beta - 1.0) / (beta + 1.0)) ** 2) / s_inv


def _J_km_fin_single(k: int, m: int, D: np.ndarray) -> np.ndarray:
    res = np.zeros_like(D, dtype=np.complex128)
    for j in range(m + 2):
        binom = math.comb(m + 1, j)
        if j == k - 1:
            res += -binom * ((-D) ** (m + 2 - k)) * np.log(D)
        elif j < k - 1:
            res += binom * ((-1) ** (m + 1 - j)) * (D ** (m + 2 - k)) / (k - 1 - j)
    return res


def _J_km_pv_heavy_stable(
    k: int,
    m: int,
    D0: np.ndarray,
    Ms: np.ndarray,
    cs: np.ndarray,
    return_s4_split: bool = False,
) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
    """High-precision evaluation of sum_r c_r J_{k, m}^{fin}(M_r^2 + D0) for heavy M_r >> sqrt(|D0|).
    Separates S4 = sum c_r M_r^4 ln M_r^2, S2 = sum c_r M_r^2 ln M_r^2, S0 = sum c_r ln M_r^2 from
    the O(D0^3/M_r^2) remainder so large M_r^4 ln M_r^2 never annihilates rem in float64."""
    a_pow = m + 2 - k
    c_ln_coeff = -math.comb(m + 1, k - 1) * ((-1) ** a_pow) if (k - 1) <= (m + 1) else 0

    rem_sum = np.zeros_like(D0, dtype=np.complex128)
    s4_coeff_arr = np.zeros_like(D0, dtype=np.complex128)
    if c_ln_coeff != 0:
        S4 = math.fsum(float(c) * (float(M) ** 4) * math.log(float(M) * float(M)) for c, M in zip(cs, Ms) if M > 0)
        S2 = math.fsum(float(c) * (float(M) ** 2) * math.log(float(M) * float(M)) for c, M in zip(cs, Ms) if M > 0)
        S0 = math.fsum(float(c) * math.log(float(M) * float(M)) for c, M in zip(cs, Ms) if M > 0)
        if a_pow == 2:
            s4_coeff_arr = np.full_like(D0, c_ln_coeff, dtype=np.complex128)
            ln_poly = c_ln_coeff * (2.0 * D0 * S2 + (D0 * D0) * S0)
            if not return_s4_split:
                ln_poly = ln_poly + c_ln_coeff * S4
        elif a_pow == 1:
            ln_poly = c_ln_coeff * (S2 + D0 * S0)
        else:
            ln_poly = np.full_like(D0, c_ln_coeff * S0, dtype=np.complex128)

        for c, M in zip(cs, Ms):
            M2 = float(M) * float(M)
            t = D0 / M2
            small = np.abs(t) < 0.08
            rem = np.zeros_like(D0, dtype=np.complex128)
            if a_pow == 2:
                if np.any(small):
                    ts = t[small]
                    acc = np.zeros_like(ts)
                    tp = ts**3
                    for n in range(3, 18):
                        acc += (((-1) ** (n - 1)) * 2.0 / (n * (n - 1) * (n - 2))) * tp
                        tp = tp * ts
                    rem[small] = (M2**2) * acc
                if np.any(~small):
                    tl = t[~small]
                    rem[~small] = (M2**2) * (((1.0 + tl) ** 2) * np.log1p(tl) - tl - 1.5 * tl * tl)
            elif a_pow == 1:
                if np.any(small):
                    ts = t[small]
                    acc = np.zeros_like(ts)
                    tp = ts * ts
                    for n in range(2, 18):
                        acc += (((-1) ** n) / (n * (n - 1))) * tp
                        tp = tp * ts
                    rem[small] = M2 * acc
                if np.any(~small):
                    tl = t[~small]
                    rem[~small] = M2 * ((1.0 + tl) * np.log1p(tl) - tl)
            elif a_pow == 0:
                rem = np.log1p(t)
            rem_sum += float(c) * (c_ln_coeff * rem)
        out = ln_poly + rem_sum
    else:
        out = np.zeros_like(D0, dtype=np.complex128)

    if a_pow < 0:
        for c, M in zip(cs, Ms):
            D = (float(M) * float(M)) + D0
            res_p = np.zeros_like(D0, dtype=np.complex128)
            for j in range(min(m + 2, k - 1)):
                binom = math.comb(m + 1, j)
                res_p += binom * ((-1) ** (m + 1 - j)) * (D**a_pow) / (k - 1 - j)
            out += float(c) * res_p
    if return_s4_split:
        return out, s4_coeff_arr
    return out


def _graded_01_with_roots(s_inv: float, M: float, n_sub: int = 12) -> tuple[np.ndarray, np.ndarray]:
    """Geometrically graded composite Gauss-Legendre rule on [0, 1] resolving 0, 1, M^2/|s|,
    and both sides of any threshold branch points r1, r2 of M^2 - s x(1-x) = 0 to ~1e-14."""
    pts = [0.0, 0.5, 1.0]
    for k in range(1, 30):
        d = 0.5 * (0.35**k)
        if d > 1e-15:
            pts.extend([d, 1.0 - d])
    x_char = (M * M) / max(abs(s_inv), 1e-12)
    if 1e-14 < x_char < 0.25:
        for mult in (0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0):
            d = mult * x_char
            if 0.0 < d < 0.5:
                pts.extend([d, 1.0 - d])
    if s_inv > 4.0 * M * M:
        bk = math.sqrt(1.0 - 4.0 * M * M / s_inv)
        r1, r2 = 0.5 * (1.0 - bk), 0.5 * (1.0 + bk)
        for rr in (r1, r2):
            pts.append(rr)
            span_L = min(rr, 0.5)
            span_R = min(1.0 - rr, 0.5)
            for k in range(1, 32):
                dL = span_L * (0.32**k)
                dR = span_R * (0.32**k)
                if dL > 1e-15 and 0.0 < rr - dL < 1.0:
                    pts.append(rr - dL)
                if dR > 1e-15 and 0.0 < rr + dR < 1.0:
                    pts.append(rr + dR)
    edges = sorted(set(pts))
    clean = [edges[0]]
    for e in edges[1:]:
        if e - clean[-1] > 1e-15:
            clean.append(e)
    xg, wg = np.polynomial.legendre.leggauss(n_sub)
    xs, ws = [], []
    for a, b in zip(clean[:-1], clean[1:]):
        xs.append(0.5 * (b - a) * xg + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * wg)
    return np.concatenate(xs), np.concatenate(ws)


def _eval_tadpole_multi_M(fn_ell, Ms: np.ndarray, cs: np.ndarray, deg_max: int = 2) -> complex:
    k_max = deg_max // 2
    M_fft = k_max + 1
    vals = np.zeros(M_fft, dtype=np.complex128)
    for jf in range(M_fft):
        ang = 2.0 * math.pi * jf / M_fft
        rho = complex(math.cos(0.5 * ang), math.sin(0.5 * ang))
        vals[jf] = 0.5 * (np.mean(fn_ell(rho * N60_COV)) + np.mean(fn_ell(-rho * N60_COV)))
    c2m = np.fft.fft(vals) / M_fft
    tot = 0j
    for m in range(k_max + 1):
        pv_sum = sum(c * (M ** (2 * (m + 1))) * math.log(M * M) for c, M in zip(cs, Ms) if M > 0)
        tot += c2m[m] * ((-1) ** m) * pv_sum
    return 1j * INV16PI2 * complex(tot)


def _eval_bubble_multi_M(fn_ell, q0_cov: np.ndarray, q1_cov: np.ndarray, Ms: np.ndarray, cs: np.ndarray, deg_max: int = 4) -> complex:
    P_cov = q1_cov - q0_cov
    P2 = complex(P_cov @ ETA @ P_cov)
    s_inv = float(np.real(-P2))
    k_max = deg_max // 2
    n_fit = deg_max + 1
    xf, _ = np.polynomial.legendre.leggauss(n_fit)
    xf = 0.5 * (xf + 1.0)
    Q_fit = q0_cov[None, :] + xf[:, None] * P_cov[None, :]
    M_fft = k_max + 1
    vals = np.zeros((M_fft, n_fit), dtype=np.complex128)
    for jf in range(M_fft):
        ang = 2.0 * math.pi * jf / M_fft
        rho = complex(math.cos(0.5 * ang), math.sin(0.5 * ang))
        lp = (rho * N60_COV[:, None, :] - Q_fit[None, :, :]).reshape(-1, 4)
        lm = (-rho * N60_COV[:, None, :] - Q_fit[None, :, :]).reshape(-1, 4)
        vals[jf] = 0.5 * (np.mean(fn_ell(lp).reshape(60, n_fit), axis=0) + np.mean(fn_ell(lm).reshape(60, n_fit), axis=0))
    c2m_fit = np.fft.fft(vals, axis=0) / M_fft
    poly_c = np.linalg.solve(np.vander(xf, N=n_fit, increasing=True), c2m_fit.T)

    tot = 0j
    if abs(s_inv) < 1e-12:
        x_int = np.array([1.0 / (p + 1) for p in range(n_fit)])
        for m in range(k_max + 1):
            c_int_m = complex(np.dot(x_int, poly_c[:, m]))
            pv_sum = sum(c * (M ** (2 * m)) * math.log(M * M) for c, M in zip(cs, Ms) if M > 0)
            tot += c_int_m * (-(m + 1) * ((-1) ** m)) * pv_sum
        return 1j * INV16PI2 * tot

    heavy_mask = (Ms * Ms) > (10.0 * abs(s_inv))
    if np.any(heavy_mask):
        xg_h, wg_h = np.polynomial.legendre.leggauss(16)
        xh, wh = 0.5 * (xg_h + 1.0), 0.5 * wg_h
        D0_h = -s_inv * xh * (1.0 - xh)
        c_on_xh = np.vander(xh, N=n_fit, increasing=True) @ poly_c
        for c, M in zip(cs[heavy_mask], Ms[heavy_mask]):
            M2 = M * M
            D_h = M2 + D0_h
            lnD_h = math.log(M2) + np.log1p(D0_h / M2)
            for m in range(k_max + 1):
                res = -(m + 1) * ((-D_h) ** m) * lnD_h + ((-1) ** (m + 1)) * (D_h**m)
                tot += c * complex(np.sum(wh * c_on_xh[:, m] * res))
    for c, M in zip(cs[~heavy_mask], Ms[~heavy_mask]):
        xs, ws = _graded_01_with_roots(s_inv, float(M), n_sub=12)
        D_arr = complex(M * M, -1e-22 * max(1.0, abs(s_inv))) - s_inv * xs * (1.0 - xs)
        c_on_xs = np.vander(xs, N=n_fit, increasing=True) @ poly_c
        val_m = sum(complex(np.sum(ws * c_on_xs[:, m] * _J_km_fin_single(2, m, D_arr))) for m in range(k_max + 1))
        tot += c * val_m
    return 1j * INV16PI2 * tot


_XG8, _WG8 = np.polynomial.legendre.leggauss(8)
_T8, _WT8 = 0.5 * (_XG8 + 1.0), 0.5 * _WG8
_XG16, _WG16 = np.polynomial.legendre.leggauss(16)
_A16, _WA16 = 0.5 * (_XG16 + 1.0), 0.5 * _WG16
_XG24, _WG24 = np.polynomial.legendre.leggauss(24)
_A24, _WA24 = 0.5 * (_XG24 + 1.0), 0.5 * _WG24


def _leg_recurrence(t_arr: np.ndarray, n_a: int) -> np.ndarray:
    out = np.empty((n_a,) + t_arr.shape, dtype=t_arr.dtype)
    out[0] = 1.0
    if n_a > 1:
        out[1] = t_arr
    for l in range(1, n_a - 1):
        out[l + 1] = ((2 * l + 1) * t_arr * out[l] - l * out[l - 1]) / (l + 1)
    return out


def _geom_linear_panels(a_lo: np.ndarray, a_hi: np.ndarray, n_pan: int = 5) -> tuple[np.ndarray, np.ndarray]:
    """Build n_pan geometrically spaced linear Gauss-Legendre panels covering [a_lo, a_hi] per column."""
    ratio = np.maximum(1.0, a_hi / np.maximum(a_lo, 1e-30))
    edges = [a_lo * (ratio ** (j / n_pan)) for j in range(n_pan)] + [a_hi]
    aa_list, ww_list = [], []
    for e0, e1 in zip(edges[:-1], edges[1:]):
        w = e1 - e0
        aa_list.append(e0[None, :] + _A16[:, None] * w[None, :])
        ww_list.append(_WA16[:, None] * w[None, :])
    return np.concatenate(aa_list, axis=0), np.concatenate(ww_list, axis=0)


def _eval_triangle_from_coeff(
    coeff_tup: tuple[np.ndarray, complex], s_inv: float, M: float, n_a: int, n_x: int, k_max: int
) -> complex:
    """Evaluate a 1-mass triangle from precomputed orthogonal Legendre coefficients (cond = 1.000)
    using 24-pt GL on smooth regions, geometric linear panels for spacelike g < 0, and exact
    integration-by-parts + complex-contour pole subtraction for timelike g >= 0.70 M^2 (14-16 digits)."""
    c_leg, c0_v = coeff_tup
    xs, ws = _graded_01_with_roots(s_inv, M, n_sub=12)
    g = s_inv * xs * (1.0 - xs)
    m2 = complex(M * M, -1e-24 * max(1.0, abs(s_inv)))
    Px_s = npleg.legvander(2.0 * xs - 1.0, n_x - 1)

    N_x = len(xs)
    I_all = np.zeros((k_max + 1, n_a, N_x), dtype=np.complex128)
    smooth = np.abs(g) < 0.70 * (M * M)
    if np.any(smooth):
        gs = g[smooth]
        Pa24 = npleg.legvander(2.0 * _A24 - 1.0, n_a - 1)
        D_sm = m2 - gs[None, :] * (_A24[:, None] ** 2)
        lnD_sm = np.log(D_sm)
        I_all[0, :, smooth] = (Pa24.T @ ((_WA24 * _A24)[:, None] / D_sm)).T
        for m in range(1, k_max + 1):
            r = m - 1
            c_ln = -math.comb(m + 1, 2) * ((-1) ** r)
            c_pw = sum(math.comb(m + 1, j) * ((-1) ** (m + 1 - j)) / (2 - j) for j in range(2))
            ker = (2.0 * _WA24 * _A24)[:, None] * (D_sm**r) * (c_ln * lnD_sm + c_pw)
            I_all[m, :, smooth] = (Pa24.T @ ker).T

    if np.any(~smooth):
        gn = g[~smooth]
        idx_ns = np.where(~smooth)[0]
        neg = gn < 0.0
        pos = ~neg
        if np.any(neg):
            g_neg = gn[neg]
            idx_neg = idx_ns[neg]
            a_st = np.minimum(0.5, np.sqrt((M * M) / (-g_neg)))
            a1 = _A16[:, None] * a_st[None, :]
            w1 = _WA16[:, None] * a_st[None, :]
            a2, w2 = _geom_linear_panels(a_st, np.ones_like(a_st), n_pan=5)
            aa = np.concatenate([a1, a2], axis=0)
            ww = np.concatenate([w1, w2], axis=0)
            D_n = m2 - g_neg[None, :] * (aa**2)
            lnD_n = np.log(D_n)
            P_neg = _leg_recurrence(2.0 * aa - 1.0, n_a)
            I_all[0, :, idx_neg] = np.einsum("lkn,kn->nl", P_neg, ww * aa / D_n)
            for m in range(1, k_max + 1):
                r = m - 1
                c_ln = -math.comb(m + 1, 2) * ((-1) ** r)
                c_pw = sum(math.comb(m + 1, j) * ((-1) ** (m + 1 - j)) / (2 - j) for j in range(2))
                ker = (2.0 * ww * aa) * (D_n**r) * (c_ln * lnD_n + c_pw)
                I_all[m, :, idx_neg] = np.einsum("lkn,kn->nl", P_neg, ker)

        if np.any(pos):
            g_pos = gn[pos]
            idx_pos = idx_ns[pos]
            N_p = len(g_pos)
            sq = np.sqrt(g_pos / m2)
            a_c = 1.0 / sq
            R0 = np.log((1.0 + sq) / (1.0 - sq)) / (2.0 * m2 * sq)
            R1 = -np.log(1.0 - g_pos / m2) / (2.0 * g_pos)
            ln_end = np.log(m2 - g_pos)
            z_u = _A16 + 0.35j * _A16 * (1.0 - _A16)
            dz_u = (1.0 + 0.35j * (1.0 - 2.0 * _A16)) * _WA16
            den_u = m2 - g_pos[None, :] * (z_u[:, None] ** 2)

            Pp = _leg_recurrence(2.0 * a_c - 1.0, n_a)
            Pm = _leg_recurrence(-2.0 * a_c - 1.0, n_a)
            fp = a_c[None, :] * Pp
            fm = (-a_c[None, :]) * Pm
            A0 = 0.5 * (fp + fm)
            B0 = 0.5 * (fp - fm) / a_c[None, :]
            Pz = _leg_recurrence(2.0 * z_u - 1.0, n_a)
            fz = z_u[None, :] * Pz
            num0 = fz[:, :, None] - A0[:, None, :] - B0[:, None, :] * z_u[None, :, None]
            I_all[0, :, idx_pos] = (
                np.einsum("lkn,k->ln", num0 / den_u[None, :, :], dz_u) + A0 * R0[None, :] + B0 * R1[None, :]
            ).T

            def _eval_H(z_arr: np.ndarray, r_pow: int) -> np.ndarray:
                t = z_arr[:, None, :] * _T8[None, :, None]
                wt = z_arr[:, None, :] * _WT8[None, :, None]
                Pt = _leg_recurrence(2.0 * t - 1.0, n_a)
                fac = 2.0 * wt * t * ((m2 - g_pos[None, None, :] * (t**2)) ** r_pow)
                return np.einsum("lkqn,kqn->lkn", Pt, fac)

            z1 = np.ones((1, N_p), dtype=np.complex128)
            zpm = np.stack([a_c, -a_c], axis=0)
            zu2 = np.broadcast_to(z_u[:, None], (16, N_p))
            for m in range(1, k_max + 1):
                r = m - 1
                c_ln = -math.comb(m + 1, 2) * ((-1) ** r)
                c_pw = sum(math.comb(m + 1, j) * ((-1) ** (m + 1 - j)) / (2 - j) for j in range(2))
                H1 = _eval_H(z1, r)[:, 0, :]
                Hpm = _eval_H(zpm, r)
                Hz = _eval_H(zu2, r)
                f_p = a_c[None, :] * Hpm[:, 0, :]
                f_m = (-a_c[None, :]) * Hpm[:, 1, :]
                Am = 0.5 * (f_p + f_m)
                Bm = 0.5 * (f_p - f_m) / a_c[None, :]
                f_z = z_u[None, :, None] * Hz
                num_m = f_z - Am[:, None, :] - Bm[:, None, :] * z_u[None, :, None]
                int_pole = np.einsum("lkn,k->ln", num_m / den_u[None, :, :], dz_u) + Am * R0[None, :] + Bm * R1[None, :]
                int_ln = H1 * ln_end[None, :] + 2.0 * g_pos[None, :] * int_pole
                I_all[m, :, idx_pos] = (c_ln * int_ln + c_pw * H1).T

    tot = 0j
    for m in range(k_max + 1):
        c_la_x = c_leg[m] @ Px_s.T
        if m == 0:
            tot += c0_v * C0_scalar(s_inv, M)
            c_la_x[0] -= c0_v
        tot += complex(np.sum(ws * np.sum(c_la_x * I_all[m], axis=0)))
    return 1j * INV16PI2 * tot


def _fit_triangle_coeff(
    fn_ell, q_covs: list[np.ndarray], deg_max: int
) -> tuple[tuple[np.ndarray, complex], float, int, int, int]:
    invs = {}
    for a, b in ((0, 1), (0, 2), (1, 2)):
        d = q_covs[a] - q_covs[b]
        invs[(a, b)] = float(np.real(-(d @ ETA @ d)))
    (ia, ib), s_inv = max(invs.items(), key=lambda kv: abs(kv[1]))
    ic = 3 - ia - ib
    qa, qb, qc = q_covs[ia], q_covs[ib], q_covs[ic]
    k_max = deg_max // 2
    n_a = deg_max + 1
    n_x = deg_max + 1
    ua, wa_gl = np.polynomial.legendre.leggauss(n_a)
    ux, wx_gl = np.polynomial.legendre.leggauss(n_x)
    xa, xx = 0.5 * (ua + 1.0), 0.5 * (ux + 1.0)
    AA, XX = np.meshgrid(xa, xx, indexing="ij")
    P_tot = n_a * n_x
    Q_fit = qc[None, :] + AA.reshape(-1, 1) * (
        XX.reshape(-1, 1) * (qa - qc)[None, :] + (1.0 - XX.reshape(-1, 1)) * (qb - qc)[None, :]
    )
    M_fft = k_max + 1
    vals = np.zeros((M_fft, P_tot), dtype=np.complex128)
    for jf in range(M_fft):
        ang = 2.0 * math.pi * jf / M_fft
        rho = complex(math.cos(0.5 * ang), math.sin(0.5 * ang))
        lp = (rho * N60_COV[:, None, :] - Q_fit[None, :, :]).reshape(-1, 4)
        lm = (-rho * N60_COV[:, None, :] - Q_fit[None, :, :]).reshape(-1, 4)
        vals[jf] = 0.5 * (np.mean(fn_ell(lp).reshape(60, P_tot), axis=0) + np.mean(fn_ell(lm).reshape(60, P_tot), axis=0))
    c2m_fit = (np.fft.fft(vals, axis=0) / M_fft).reshape(k_max + 1, n_a, n_x)
    Pa = npleg.legvander(ua, n_a - 1)
    Px = npleg.legvander(ux, n_x - 1)
    Ta = (0.5 * (2 * np.arange(n_a) + 1))[:, None] * Pa.T * wa_gl[None, :]
    Tx = (0.5 * (2 * np.arange(n_x) + 1))[:, None] * Px.T * wx_gl[None, :]
    c_leg = np.einsum("ai,mij,bj->mab", Ta, c2m_fit, Tx)
    c0_v = complex(np.sum(c_leg[0, :, 0] * ((-1.0) ** np.arange(n_a))))
    return (c_leg, c0_v), s_inv, n_a, n_x, k_max


def _cyclic_partitions_undirected(k: int) -> list[tuple[tuple[int, ...], int]]:
    """All cyclic ordered partitions of {0,1,2,3} into k nonempty blocks (bit 0 in last block),
    merged with their reversed cycle when distinct (multiplicity 2, verified by self-adjointness)."""
    all_cyc = []

    def rec(rem_mask: int, blocks: list[int]) -> None:
        if len(blocks) == k - 1:
            if rem_mask != 0 and (rem_mask & 1):
                all_cyc.append(tuple(blocks + [rem_mask]))
            return
        avail = rem_mask & (~1)
        s = avail
        while s > 0:
            rec(rem_mask ^ s, blocks + [s])
            s = (s - 1) & avail

    rec(15, [])
    seen: set[tuple[int, ...]] = set()
    merged: list[tuple[tuple[int, ...], int]] = []
    for blk in all_cyc:
        if blk in seen:
            continue
        rev = tuple(reversed(blk[:-1])) + (blk[-1],)
        if rev != blk and rev in all_cyc:
            seen.add(blk)
            seen.add(rev)
            merged.append((blk, 2))
        else:
            seen.add(blk)
            merged.append((blk, 1))
    return merged


def _simplex_quad(k: int, n: int) -> tuple[np.ndarray, np.ndarray]:
    if k == 1:
        return np.array([[1.0]]), np.array([1.0])
    xg, wg = np.polynomial.legendre.leggauss(n)
    u, wu = 0.5 * (xg + 1.0), 0.5 * wg
    if k == 2:
        return np.stack([u, 1.0 - u], axis=-1), wu
    if k == 3:
        U, V = np.meshgrid(u, u, indexing="ij")
        return np.stack([U, (1.0 - U) * V, (1.0 - U) * (1.0 - V)], axis=-1).reshape(-1, 3), (np.outer(wu, wu) * (1.0 - U)).reshape(-1)
    U, V, T = np.meshgrid(u, u, u, indexing="ij")
    W = np.einsum("i,j,k->ijk", wu, wu, wu) * ((1.0 - U) ** 2) * (1.0 - V)
    X = np.stack([U, (1.0 - U) * V, (1.0 - U) * (1.0 - V) * T, (1.0 - U) * (1.0 - V) * (1.0 - T)], axis=-1).reshape(-1, 4)
    return X, W.reshape(-1)


class Gravitational4PtCache:
    """Kinematics-only cached continuum (Lambda_spec = inf) 4-graviton 1-loop spectral & OPP
    representation built directly from the actual spin-2 Delta^{(2)}[bar_g] minus 2x spin-1
    ghost Delta^{(1)}[bar_g] vertices. Computes all 4D FFTs, OPP reductions, sub-triangle fits,
    bubble fits, and 600-cell c2m tables once per kinematics (~3s), enabling fast evaluation at
    any (m_ir, M_pv, pv_order)."""

    def __init__(
        self,
        p4: list[np.ndarray],
        H1_list: list[np.ndarray],
        flags: OperatorTamperFlags | None = None,
        species: str = "gravity",
        build_ir_opp: bool = True,
    ) -> None:
        self.p4 = p4
        self.flags = flags if flags is not None else OperatorTamperFlags()
        self.species = species
        self.build_ir_opp = build_ir_opp
        self.s_b, self.t_b, self.u_b = mandelstam_stu(p4)
        self.scale_kin = math.sqrt(max(abs(self.s_b), abs(self.t_b), abs(self.u_b), 1.0))

        need_scalar = species == "scalar"
        self.ops, self.p_cov, self.diag_info = build_4pt_background_jet(
            p4, H1_list, flags=self.flags, include_scalar=need_scalar
        )
        self.S_eh_4 = complex(self.ops["S_eh_full"][15])
        self.smg15 = complex(self.ops["sqrt_mg"][15])

        eye10 = np.eye(10, dtype=np.complex128)
        eye4 = np.eye(4, dtype=np.complex128)
        eye1 = np.eye(1, dtype=np.complex128)
        ghost_weight = 0.0 if self.flags.drop_ghost else 1.0

        def make_num_fn(block_tuple: tuple[int, ...]):
            k = len(block_tuple)
            qs = [np.zeros(4, dtype=np.complex128)]
            for j in range(1, k):
                qs.append(qs[-1] + self.p_cov[block_tuple[k - j]])
            b_ids = [block_tuple[k - 1 - j] for j in range(k)]
            As = [self.ops["A_dg"][b] for b in b_ids]
            if species == "scalar":
                B0s = [self.ops["B0"][b] for b in b_ids]
                C0s = [self.ops["C0"][b] for b in b_ids]

                def fn_s0(l_cov: np.ndarray) -> np.ndarray:
                    p0 = None
                    for j in range(k):
                        lj = l_cov + qs[j][None, :]
                        a_sc = np.einsum("ab,pa,pb->p", As[j], lj, lj)
                        V0 = a_sc[:, None, None] * eye1[None, :, :] + np.einsum("aIJ,pa->pIJ", B0s[j], lj) + C0s[j][None, :, :]
                        p0 = V0 if p0 is None else np.matmul(V0, p0)
                    return -0.5 * np.trace(p0, axis1=-2, axis2=-1)

                return fn_s0, qs

            B2s = [self.ops["B2"][b] for b in b_ids]
            C2s = [self.ops["C2"][b] for b in b_ids]
            B1s = [self.ops["B1"][b] for b in b_ids]
            C1s = [self.ops["C1"][b] for b in b_ids]

            def fn(l_cov: np.ndarray) -> np.ndarray:
                p2 = None
                p1 = None
                if species in ("gravity", "spin2"):
                    for j in range(k):
                        lj = l_cov + qs[j][None, :]
                        a_sc = np.einsum("ab,pa,pb->p", As[j], lj, lj)
                        V2 = a_sc[:, None, None] * eye10[None, :, :] + np.einsum("aIJ,pa->pIJ", B2s[j], lj) + C2s[j][None, :, :]
                        p2 = V2 if p2 is None else np.matmul(V2, p2)
                if species in ("gravity", "spin1") and (species == "spin1" or ghost_weight != 0.0):
                    for j in range(k):
                        lj = l_cov + qs[j][None, :]
                        a_sc = np.einsum("ab,pa,pb->p", As[j], lj, lj)
                        V1 = a_sc[:, None, None] * eye4[None, :, :] + np.einsum("aIJ,pa->pIJ", B1s[j], lj) + C1s[j][None, :, :]
                        p1 = V1 if p1 is None else np.matmul(V1, p1)
                if species == "spin2":
                    return -0.5 * np.trace(p2, axis1=-2, axis2=-1)
                if species == "spin1":
                    return -0.5 * np.trace(p1, axis1=-2, axis2=-1)
                out = -0.5 * np.trace(p2, axis1=-2, axis2=-1)
                if p1 is not None:
                    out = out + ghost_weight * np.trace(p1, axis1=-2, axis2=-1)
                return out

            return fn, qs

        parts = {k: _cyclic_partitions_undirected(k) for k in (1, 2, 3, 4)}
        n_uv = {1: 1, 2: 12, 3: 10, 4: 9}

        self.uv_items: list[tuple[int, int, int, np.ndarray, np.ndarray, np.ndarray]] = []
        self.ir_tadpoles: list[tuple[int, np.ndarray]] = []
        self.ir_bubbles: list[tuple[int, float, int, int, np.ndarray]] = []
        self.ir_triangles: list[tuple[int, tuple[np.ndarray, complex], float, int, int, int]] = []
        self.ir_boxes: list[dict[str, Any]] = []
        self.quad_cut_boxes: dict[tuple[float, float], complex] = {}

        for k in (1, 2, 3, 4):
            sign_k = (-1) ** (k - 1)
            fact_k = math.factorial(k - 1)
            X_s, W_s = _simplex_quad(k, n_uv[k])
            P_s = X_s.shape[0]
            M_fft = k + 1
            for blk, mult in parts[k]:
                fn, qs = make_num_fn(blk)
                qs_arr = np.array(qs, dtype=np.complex128)
                Q_all = X_s @ qs_arr
                q2s = np.einsum("ja,ab,jb->j", qs_arr, ETA, qs_arr)
                D0_all = X_s @ q2s - np.einsum("pa,ab,pb->p", Q_all, ETA, Q_all)
                vals = np.zeros((M_fft, P_s), dtype=np.complex128)
                for jf in range(M_fft):
                    ang = 2.0 * math.pi * jf / M_fft
                    rho = complex(math.cos(0.5 * ang), math.sin(0.5 * ang))
                    lp = (rho * N60_COV[:, None, :] - Q_all[None, :, :]).reshape(-1, 4)
                    lm = (-rho * N60_COV[:, None, :] - Q_all[None, :, :]).reshape(-1, 4)
                    vals[jf] = 0.5 * (np.mean(fn(lp).reshape(60, P_s), axis=0) + np.mean(fn(lm).reshape(60, P_s), axis=0))
                c2m = np.fft.fft(vals, axis=0) / M_fft
                self.uv_items.append((k, mult * sign_k, fact_k, W_s, c2m, D0_all))

                if not build_ir_opp:
                    continue

                if k == 1:
                    self.ir_tadpoles.append((mult * sign_k, c2m[:, 0]))
                elif k == 2:
                    P_cov = qs[1] - qs[0]
                    s_inv = float(np.real(-(P_cov @ ETA @ P_cov)))
                    deg_max = 4
                    k_max_b = deg_max // 2
                    n_fit = deg_max + 1
                    xf, _ = np.polynomial.legendre.leggauss(n_fit)
                    xf = 0.5 * (xf + 1.0)
                    Q_fit = qs[0][None, :] + xf[:, None] * P_cov[None, :]
                    vb = np.zeros((k_max_b + 1, n_fit), dtype=np.complex128)
                    for jf in range(k_max_b + 1):
                        ang = 2.0 * math.pi * jf / (k_max_b + 1)
                        rho = complex(math.cos(0.5 * ang), math.sin(0.5 * ang))
                        lp = (rho * N60_COV[:, None, :] - Q_fit[None, :, :]).reshape(-1, 4)
                        lm = (-rho * N60_COV[:, None, :] - Q_fit[None, :, :]).reshape(-1, 4)
                        vb[jf] = 0.5 * (np.mean(fn(lp).reshape(60, n_fit), axis=0) + np.mean(fn(lm).reshape(60, n_fit), axis=0))
                    poly_c = np.linalg.solve(np.vander(xf, N=n_fit, increasing=True), (np.fft.fft(vb, axis=0) / (k_max_b + 1)).T)
                    self.ir_bubbles.append((mult * sign_k, s_inv, n_fit, k_max_b, poly_c))
                elif k == 3:
                    coeff, s_inv, n_a, n_x, k_max_t = _fit_triangle_coeff(fn, qs, deg_max=6)
                    self.ir_triangles.append((mult * sign_k, coeff, s_inv, n_a, n_x, k_max_t))
                elif k == 4:
                    box_fit = self._fit_box_opp(fn, qs, deg_max=8)
                    box_fit["weight"] = mult * sign_k
                    self.ir_boxes.append(box_fit)
                    key = tuple(sorted((round(box_fit["A_inv"], 6), round(box_fit["B_inv"], 6))))
                    self.quad_cut_boxes[key] = self.quad_cut_boxes.get(key, 0j) + mult * sign_k * complex(box_fit["c_box_mp"][0])

    @staticmethod
    def _fit_box_opp(fn_ell, q_covs: list[np.ndarray], deg_max: int = 8) -> dict[str, Any]:
        q0 = q_covs[0]
        qs = [q - q0 for q in q_covs[1:]]
        q_up = [ETA @ q for q in qs]
        q2s = np.array([complex(qu @ q) for qu, q in zip(q_up, qs)], dtype=np.complex128)
        G = np.array([[complex(q_up[i] @ qs[j]) for j in range(3)] for i in range(3)], dtype=np.complex128)
        G_inv = np.linalg.inv(G)
        vs = [sum(G_inv[i, j] * qs[j] for j in range(3)) for i in range(3)]
        Q3 = np.stack(q_up, axis=0)
        n_cov = np.array([((-1) ** mu) * np.linalg.det(Q3[:, [c for c in range(4) if c != mu]]) for mu in range(4)], dtype=np.complex128)
        n_cov = n_cov / cmath.sqrt(complex(n_cov @ ETA @ n_cov))

        l_par0 = sum((-0.5 * q2s[i]) * vs[i] for i in range(3))
        u0 = -complex(l_par0 @ ETA @ l_par0)
        gammas = np.array([complex(l_par0 @ ETA @ vs[i]) for i in range(3)], dtype=np.complex128)

        r_bal = max(
            1.0,
            float(np.linalg.norm(l_par0)),
            math.sqrt(abs(u0)),
            0.80 * math.sqrt(max(abs(q2) for q2 in q2s)),
        )
        scale_ds = [r_bal / max(1e-12, float(np.linalg.norm(v))) for v in vs]
        scale_w = (r_bal * r_bal) / max(1e-12, float(np.linalg.norm(n_cov)) ** 2)
        Na = deg_max + 1
        Nu = deg_max // 2 + 1
        z_unit = np.exp(2j * math.pi * np.arange(Na) / Na)
        z_d0, z_d1, z_d2 = z_unit * scale_ds[0], z_unit * scale_ds[1], z_unit * scale_ds[2]
        w_nodes = scale_w * np.exp(2j * math.pi * np.arange(Nu) / Nu)
        rho_nodes = np.sqrt(u0 + w_nodes)
        D1, D2, D3 = np.meshgrid(z_d0, z_d1, z_d2, indexing="ij")
        l_par = (
            l_par0[None, :]
            + D1.reshape(-1, 1) * vs[0][None, :]
            + D2.reshape(-1, 1) * vs[1][None, :]
            + D3.reshape(-1, 1) * vs[2][None, :]
            - q0[None, :]
        )
        F_grid = np.zeros((Na, Na, Na, Nu), dtype=np.complex128)
        for ku in range(Nu):
            shift = rho_nodes[ku] * n_cov[None, :]
            F_grid[:, :, :, ku] = (0.5 * (fn_ell(l_par + shift) + fn_ell(l_par - shift))).reshape(Na, Na, Na)
        C_raw = np.fft.fftn(F_grid) / (Na * Na * Na * Nu)

        max_mp = deg_max // 2 + 1
        poly: dict[tuple[int, int, int, int], np.ndarray] = {}
        for b1 in range(Na):
            for b2 in range(Na - b1):
                for b3 in range(Na - b1 - b2):
                    for m in range(Nu):
                        if b1 + b2 + b3 + 2 * m > deg_max:
                            continue
                        denom_sc = (scale_ds[0] ** b1) * (scale_ds[1] ** b2) * (scale_ds[2] ** b3) * (scale_w ** m)
                        val = complex(C_raw[b1, b2, b3, m]) / denom_sc
                        if abs(val) > 1e-18:
                            arr = np.zeros(max_mp, dtype=np.complex128)
                            arr[0] = val
                            poly[(b1, b2, b3, m)] = arr

        f_1d = np.zeros(Nu, dtype=np.complex128)
        l_c0 = (l_par0 - q0)[None, :]
        for ku in range(Nu):
            sh = rho_nodes[ku] * n_cov[None, :]
            f_1d[ku] = 0.5 * (fn_ell(l_c0 + sh)[0] + fn_ell(l_c0 - sh)[0])
        c_1d = np.fft.fft(f_1d) / Nu
        for m in range(Nu):
            val_m = complex(c_1d[m]) / (scale_w ** m)
            if abs(val_m) > 1e-18:
                arr = np.zeros(max_mp, dtype=np.complex128)
                arr[0] = val_m
                poly[(0, 0, 0, m)] = arr
            else:
                poly.pop((0, 0, 0, m), None)

        tri_polys: list[dict[tuple[int, int, int, int], np.ndarray]] = [{}, {}, {}, {}]
        c_box_mp = np.zeros(max_mp, dtype=np.complex128)

        def add_mp(d: dict, key: tuple[int, int, int, int], arr: np.ndarray) -> None:
            d[key] = d[key] + arr if key in d else arr.copy()

        for deg in range(deg_max, -1, -1):
            if deg > 0 and deg % 2 == 0:
                key0 = (0, 0, 0, deg // 2)
                arr0 = poly.pop(key0, None)
                if arr0 is not None:
                    m = deg // 2
                    add_mp(tri_polys[0], (0, 0, 0, m - 1), arr0)
                    shifted = np.zeros(max_mp, dtype=np.complex128)
                    shifted[1:] = -arr0[:-1]
                    add_mp(poly, (0, 0, 0, m - 1), shifted)
                    for i in range(3):
                        bs = [0, 0, 0]
                        bs[i] = 1
                        add_mp(poly, (bs[0], bs[1], bs[2], m - 1), -2.0 * gammas[i] * arr0)
                    for i in range(3):
                        for j in range(3):
                            bs = [0, 0, 0]
                            bs[i] += 1
                            bs[j] += 1
                            add_mp(poly, (bs[0], bs[1], bs[2], m - 1), -G_inv[i, j] * arr0)
            if deg > 0:
                keys_d = [k for k in list(poly.keys()) if k[0] + k[1] + k[2] + 2 * k[3] == deg]
                for key in keys_d:
                    arr = poly.pop(key)
                    b1, b2, b3, m = key
                    bs = [b1, b2, b3]
                    idx = next(i for i in range(3) if bs[i] > 0)
                    bs[idx] -= 1
                    sub_key = (bs[0], bs[1], bs[2], m)
                    add_mp(tri_polys[idx + 1], sub_key, +0.5 * arr)
                    add_mp(tri_polys[0], sub_key, -0.5 * arr)
            else:
                arr0 = poly.pop((0, 0, 0, 0), None)
                if arr0 is not None:
                    c_box_mp += arr0

        A_inv = float(np.real(-q2s[1]))
        d13 = qs[2] - qs[0]
        B_inv = float(np.real(-(d13 @ ETA @ d13)))

        q0_up, q1_up, q2_up, n_up = ETA @ qs[0], ETA @ qs[1], ETA @ qs[2], ETA @ n_cov
        sub_tris = []
        for drop_idx in range(4):
            tp = tri_polys[drop_idx]
            if not tp:
                continue
            sub_qs = [q_covs[j] for j in range(4) if j != drop_idx]
            for p in range(max_mp):
                terms_p = [(k, complex(arr[p])) for k, arr in tp.items() if abs(arr[p]) > 1e-18]
                if not terms_p:
                    continue
                max_deg_t = max(k[0] + k[1] + k[2] + 2 * k[3] for k, _ in terms_p)

                def _make_fn(t_loc, md_loc):
                    def _f(l_cov: np.ndarray) -> np.ndarray:
                        ls = l_cov + q0[None, :]
                        d0 = ls @ q0_up + 0.5 * q2s[0]
                        d1 = ls @ q1_up + 0.5 * q2s[1]
                        d2 = ls @ q2_up + 0.5 * q2s[2]
                        w_p = (ls @ n_up) ** 2 - u0
                        p0 = [np.ones_like(d0)]
                        p1 = [np.ones_like(d1)]
                        p2 = [np.ones_like(d2)]
                        pw = [np.ones_like(w_p)]
                        for _ in range(md_loc):
                            p0.append(p0[-1] * d0)
                            p1.append(p1[-1] * d1)
                            p2.append(p2[-1] * d2)
                        for _ in range(md_loc // 2):
                            pw.append(pw[-1] * w_p)
                        out = np.zeros(l_cov.shape[0], dtype=np.complex128)
                        for (b1, b2, b3, m), cc in t_loc:
                            out += cc * p0[b1] * p1[b2] * p2[b3] * pw[m]
                        return out

                    return _f

                coeff, s_inv, n_a, n_x, k_max_t = _fit_triangle_coeff(_make_fn(terms_p, max_deg_t), sub_qs, max_deg_t)
                sub_tris.append((p, coeff, s_inv, n_a, n_x, k_max_t))

        return {"A_inv": A_inv, "B_inv": B_inv, "c_box_mp": c_box_mp, "sub_tris": sub_tris}

    def evaluate(
        self,
        m_ir: float,
        M_pv: float = 20.0,
        pv_order: int = 5,
        aux_masses: tuple[float, float, float] | None = None,
    ) -> dict[str, Any]:
        t0 = time.monotonic()
        if aux_masses is None:
            aux_masses = (1.25 * self.scale_kin, 1.55 * self.scale_kin, 1.85 * self.scale_kin)
        pv = pv_parameters(M_pv, pv_order, m_ir=m_ir)
        Ms_full, cs_full = pv["Ms"], pv["cs"]

        use_ir_stage = (m_ir < 0.75 * self.scale_kin) and self.build_ir_opp
        if use_ir_stage:
            M_aux = np.array(aux_masses, dtype=np.float64)
            A_aux = np.array([[M ** (2 * p) for M in M_aux] for p in range(3)], dtype=np.float64)
            b_aux = np.array([-(m_ir ** (2 * p)) for p in range(3)], dtype=np.float64)
            d_aux = np.linalg.solve(A_aux, b_aux)
            Ms_ir = np.concatenate([[m_ir], M_aux])
            cs_ir = np.concatenate([[1.0], d_aux])
            Ms_uv = np.concatenate([Ms_full[1:], M_aux])
            cs_uv = np.concatenate([cs_full[1:], -d_aux])
        else:
            Ms_ir, cs_ir = np.array([]), np.array([])
            Ms_uv, cs_uv = Ms_full, cs_full

        ir_val = 0j
        if use_ir_stage:
            for wt, c2m_t in self.ir_tadpoles:
                t_acc = 0j
                for m in range(len(c2m_t)):
                    pv_sum = sum(c * (M ** (2 * (m + 1))) * math.log(M * M) for c, M in zip(cs_ir, Ms_ir) if M > 0)
                    t_acc += c2m_t[m] * ((-1) ** m) * pv_sum
                ir_val += wt * 1j * INV16PI2 * t_acc
            for wt, s_inv, n_fit, k_max_b, poly_c in self.ir_bubbles:
                b_acc = 0j
                if abs(s_inv) < 1e-12:
                    x_int = np.array([1.0 / (p + 1) for p in range(n_fit)])
                    for m in range(k_max_b + 1):
                        pv_sum = sum(c * (M ** (2 * m)) * math.log(M * M) for c, M in zip(cs_ir, Ms_ir) if M > 0)
                        b_acc += complex(np.dot(x_int, poly_c[:, m])) * (-(m + 1) * ((-1) ** m)) * pv_sum
                else:
                    for c, M in zip(cs_ir, Ms_ir):
                        xs, ws = _graded_01_with_roots(s_inv, float(M), n_sub=12)
                        D_arr = complex(M * M, -1e-24 * max(1.0, abs(s_inv))) - s_inv * xs * (1.0 - xs)
                        c_on_xs = np.vander(xs, N=n_fit, increasing=True) @ poly_c
                        b_acc += c * sum(complex(np.sum(ws * c_on_xs[:, m] * _J_km_fin_single(2, m, D_arr))) for m in range(k_max_b + 1))
                ir_val += wt * 1j * INV16PI2 * b_acc
            for wt, coeff, s_inv, n_a, n_x, k_max_t in self.ir_triangles:
                ir_val += wt * sum(c * _eval_triangle_from_coeff(coeff, s_inv, float(M), n_a, n_x, k_max_t) for c, M in zip(cs_ir, Ms_ir))
            for bf in self.ir_boxes:
                wt = bf["weight"]
                b_acc = 0j
                c_box_mp = bf["c_box_mp"]
                for c, M in zip(cs_ir, Ms_ir):
                    M2 = M * M
                    c_bM = sum(c_box_mp[p] * (M2**p) for p in range(len(c_box_mp)))
                    b_acc += c * 1j * INV16PI2 * c_bM * D0_scalar(bf["A_inv"], bf["B_inv"], float(M))
                for p, coeff, s_inv, n_a, n_x, k_max_t in bf["sub_tris"]:
                    for c, M in zip(cs_ir, Ms_ir):
                        b_acc += c * ((M * M) ** p) * _eval_triangle_from_coeff(coeff, s_inv, float(M), n_a, n_x, k_max_t)
                ir_val += wt * b_acc

        uv_rest = 0j
        uv_s4_coeff = 0j
        S4_uv = math.fsum(float(c) * (float(M) ** 4) * math.log(float(M) * float(M)) for c, M in zip(cs_uv, Ms_uv) if M > 0)
        for k, wt, fact_k, W_s, c2m, D0_all in self.uv_items:
            acc = np.zeros_like(D0_all, dtype=np.complex128)
            acc_s4 = np.zeros_like(D0_all, dtype=np.complex128)
            for m in range(k + 1):
                val_m, s4_m = _J_km_pv_heavy_stable(k, m, D0_all, Ms_uv, cs_uv, return_s4_split=True)
                acc += c2m[m] * val_m
                if m == k:
                    acc_s4 += c2m[m] * s4_m
            pref_k = wt * 1j * INV16PI2 * fact_k
            uv_rest += pref_k * complex(np.sum(W_s * acc))
            uv_s4_coeff += pref_k * complex(np.sum(W_s * acc_s4))

        if self.species == "scalar":
            n_dof, a1_val = 1.0, 1.0 / 6.0
        elif self.species == "spin1":
            n_dof, a1_val = 4.0, 5.0 / 3.0
        elif self.species == "spin2":
            n_dof, a1_val = 10.0, -13.0 / 3.0
        else:
            n_dof = 10.0 if self.flags.drop_ghost else 2.0
            a1_val = (-13.0 / 3.0) if self.flags.drop_ghost else (-23.0 / 3.0)

        S4_full = math.fsum(float(c) * (float(M) ** 4) * math.log(float(M) * float(M)) for c, M in zip(cs_full, Ms_full) if M > 0)
        S4_ir = S4_full - S4_uv
        dLam_1dof = (INV16PI2 * 0.25) * S4_full
        dLam = 0.0 if self.flags.drop_dlam_cc else (n_dof * dLam_1dof)
        cc_s4_coeff = 0j if self.flags.drop_dlam_cc else (1j * (INV16PI2 * 0.25 * n_dof) * self.smg15)
        cc_ct = cc_s4_coeff * S4_full
        uv_val = uv_rest + uv_s4_coeff * S4_uv

        sum_M2lnM2 = math.fsum(float(c) * (float(M) ** 2) * math.log(float(M) * float(M)) for c, M in zip(cs_full, Ms_full) if M > 0)
        eh_ct = 0j if self.flags.drop_eh_renorm else (1j * (INV16PI2 * 0.5) * a1_val * sum_M2lnM2 * (0.5 * self.S_eh_4))

        total_bare = ir_val + uv_rest + (uv_s4_coeff + cc_s4_coeff) * S4_uv + cc_s4_coeff * S4_ir
        total_ren = total_bare - eh_ct
        return {
            "total_bare": total_bare,
            "total_ren": total_ren,
            "ir_val": ir_val,
            "uv_val": uv_val,
            "cc_ct": cc_ct,
            "eh_ct": eh_ct,
            "dLam_cc": float(dLam),
            "tree_iM": 1j * self.S_eh_4,
            "quad_cut_boxes": self.quad_cut_boxes,
            "diag_info": self.diag_info,
            "elapsed_seconds": round(time.monotonic() - t0, 4),
        }


def eval_4pt_oneloop_gravitational(
    p4: list[np.ndarray],
    H1_list: list[np.ndarray],
    m_ir: float,
    M_pv: float = 20.0,
    pv_order: int = 5,
    flags: OperatorTamperFlags | None = None,
    aux_masses: tuple[float, float, float] | None = None,
    species: str = "gravity",
) -> dict[str, Any]:
    """Convenience wrapper building Gravitational4PtCache and evaluating at (m_ir, M_pv, pv_order)."""
    s_b, t_b, u_b = mandelstam_stu(p4)
    scale_kin = math.sqrt(max(abs(s_b), abs(t_b), abs(u_b), 1.0))
    need_ir = m_ir < 0.75 * scale_kin
    cache = Gravitational4PtCache(p4, H1_list, flags=flags, species=species, build_ir_opp=need_ir)
    return cache.evaluate(m_ir=m_ir, M_pv=M_pv, pv_order=pv_order, aux_masses=aux_masses)


def eval_1pt_and_2pt_self_energy(
    k_up: np.ndarray,
    H1: np.ndarray,
    H2: np.ndarray,
    M_pv: float = 10.0,
    pv_order: int = 5,
    m_ir: float = 0.05,
    flags: OperatorTamperFlags | None = None,
) -> dict[str, Any]:
    """Exact continuum (Lambda_spec = inf) 1-point tadpole and 2-point graviton self-energy
    Pi^{(1)}[H1, H2](k) directly from Delta^{(2)}[bar_g] - 2 Delta^{(1)}[bar_g] + delta_Lambda_cc sqrt(-bar_g)."""
    if flags is None:
        flags = OperatorTamperFlags()
    k_cov = ETA @ k_up
    p_cov = np.array([np.zeros(4), k_cov, -k_cov, np.zeros(4)], dtype=np.complex128)
    g_jet = np.zeros((4, 4, 4), dtype=np.complex128)
    g_jet[0] = ETA
    g_jet[1] = H1
    g_jet[2] = H2
    ops = build_background_operators(g_jet, p_cov, order=2, flags=flags)

    pv = pv_parameters(M_pv, pv_order, m_ir=m_ir)
    Ms, cs = pv["Ms"], pv["cs"]
    eye10 = np.eye(10, dtype=np.complex128)
    eye4 = np.eye(4, dtype=np.complex128)
    ghost_w = 0.0 if flags.drop_ghost else 1.0

    def eval_V(mask: int, l_cov: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        a_sc = np.einsum("ab,pa,pb->p", ops["A_dg"][mask], l_cov, l_cov)
        V2 = a_sc[:, None, None] * eye10[None, :, :] + np.einsum("aIJ,pa->pIJ", ops["B2"][mask], l_cov) + ops["C2"][mask][None, :, :]
        V1 = a_sc[:, None, None] * eye4[None, :, :] + np.einsum("aIJ,pa->pIJ", ops["B1"][mask], l_cov) + ops["C1"][mask][None, :, :]
        return V2, V1

    def fn_tad1(l: np.ndarray) -> np.ndarray:
        V2, V1 = eval_V(1, l)
        return -0.5 * np.trace(V2, axis1=-2, axis2=-1) + ghost_w * np.trace(V1, axis1=-2, axis2=-1)

    def fn_tad3(l: np.ndarray) -> np.ndarray:
        V2, V1 = eval_V(3, l)
        return -0.5 * np.trace(V2, axis1=-2, axis2=-1) + ghost_w * np.trace(V1, axis1=-2, axis2=-1)

    def fn_bub(l: np.ndarray) -> np.ndarray:
        V2_a, V1_a = eval_V(1, l - k_cov[None, :])
        V2_b, V1_b = eval_V(2, l)
        return -0.5 * np.einsum("pij,pji->p", V2_a, V2_b) + ghost_w * np.einsum("pij,pji->p", V1_a, V1_b)

    iG1_det = _eval_tadpole_multi_M(fn_tad1, Ms, cs, deg_max=2)
    iG2_tad = _eval_tadpole_multi_M(fn_tad3, Ms, cs, deg_max=2)
    iG2_bub = -1.0 * _eval_bubble_multi_M(fn_bub, np.zeros(4, dtype=np.complex128), -k_cov, Ms, cs, deg_max=4)
    iG2_det = iG2_tad + iG2_bub

    n_dof = 10.0 if flags.drop_ghost else 2.0
    dLam_exact = (INV16PI2 * 0.25 * n_dof) * sum(c * (M**4) * math.log(M * M) for c, M in zip(cs, Ms) if M > 0)
    dLam = 0.0 if flags.drop_dlam_cc else dLam_exact
    iG1_ren = iG1_det + 1j * dLam * ops["sqrt_mg"][1]
    iG2_ren = iG2_det + 1j * dLam * ops["sqrt_mg"][3]
    return {
        "iG1_det": iG1_det,
        "iG1_ren": iG1_ren,
        "iG2_det": iG2_det,
        "iG2_ren": iG2_ren,
        "dLam_exact": float(dLam_exact),
        "dLam_from_1pt": complex(-iG1_det / (1j * ops["sqrt_mg"][1])) if abs(ops["sqrt_mg"][1]) > 1e-12 else 0j,
    }


# =============================================================================
# 4. Zero-Cancellation Unshifted 4D SO(4) Finite-Rank Spectral Projection P_R
# =============================================================================
def pv_prop_product_exact(
    u_arr: np.ndarray, deltas_list: list[np.ndarray], Ms: np.ndarray, n_exp: int = 12
) -> np.ndarray:
    """Zero-cancellation positive-term evaluation of sum_r c_r / prod_j (u + delta_j + M_r^2)
    at large Euclidean radius u = |l_E|^2 >> |delta_j| using the exact recurrence
    P_p(u) = (1/(p-1)) sum_{j=1}^{p-1} P_{p-j}(u) S_j(u), P_1(u) = prod_{r>=1}(M_r^2-M_0^2)/prod_{r>=0}(u+M_r^2)."""
    k = len(deltas_list)
    p_max = k + n_exp
    M2 = Ms * Ms
    K1 = float(np.prod(M2[1:] - M2[0]))
    inv_uM = [1.0 / (u_arr + m2) for m2 in M2]
    P_tab: list[np.ndarray] = [np.zeros_like(u_arr, dtype=np.complex128)] * (p_max + 1)
    p1 = np.full_like(u_arr, K1, dtype=np.complex128)
    for inv_v in inv_uM:
        p1 = p1 * inv_v
    P_tab[1] = p1
    S_tab = [np.zeros_like(u_arr, dtype=np.complex128)] + [sum(inv_v**j for inv_v in inv_uM) for j in range(1, p_max)]
    for p in range(2, p_max + 1):
        acc = np.zeros_like(u_arr, dtype=np.complex128)
        for j in range(1, p):
            acc += P_tab[p - j] * S_tab[j]
        P_tab[p] = acc / (p - 1)

    c_h = [np.ones_like(u_arr, dtype=np.complex128)] + [np.zeros_like(u_arr, dtype=np.complex128) for _ in range(n_exp)]
    for d_j in deltas_list:
        for n in range(1, n_exp + 1):
            c_h[n] = c_h[n] - d_j * c_h[n - 1]
    out = np.zeros_like(u_arr, dtype=np.complex128)
    for n in range(n_exp + 1):
        out += c_h[n] * P_tab[k + n]
    return out


def eval_2pt_spectral_uv_tail(
    k_up: np.ndarray,
    H1: np.ndarray,
    H2: np.ndarray,
    Lambda_spec: float,
    Ms: np.ndarray,
    cs: np.ndarray,
    n_rad: int = 20,
) -> dict[str, complex | float]:
    """Exact 4D Euclidean exterior UV tail |l_E| >= Lambda_spec for the 2-point graviton
    self-energy Pi^{(1)}[H1, H2](k) + 1-pt vacuum counterterm tail. Measures the exact
    finite-rank radial truncation symmetry residuals Pi^{(1)}_{P_R}(0) and 2-pt Ward_{P_R}."""
    k_cov = ETA @ k_up
    p_cov = np.array([np.zeros(4), k_cov, -k_cov, np.zeros(4)], dtype=np.complex128)
    g_jet = np.zeros((4, 4, 4), dtype=np.complex128)
    g_jet[0] = ETA
    g_jet[1] = H1
    g_jet[2] = H2
    ops = build_background_operators(g_jet, p_cov, order=2)

    xg, wg = np.polynomial.legendre.leggauss(n_rad)
    ts = 0.5 * (xg + 1.0)
    wts = 0.5 * wg
    rs = Lambda_spec / ts
    w_r = (Lambda_spec**4 / (ts**5)) * wts / (8.0 * math.pi**2)
    du_w = 2.0 * (Lambda_spec**2 / (ts**3)) * wts

    eye10 = np.eye(10, dtype=np.complex128)
    eye4 = np.eye(4, dtype=np.complex128)
    tail_det = 0j
    for rv, wr in zip(rs, w_r):
        l_pts = rv * N120_COV
        u_arr = np.einsum("pa,ab,pb->p", l_pts, ETA, l_pts)

        a3 = np.einsum("ab,pa,pb->p", ops["A_dg"][3], l_pts, l_pts)
        V2_3 = a3[:, None, None] * eye10[None] + np.einsum("aIJ,pa->pIJ", ops["B2"][3], l_pts) + ops["C2"][3][None]
        V1_3 = a3[:, None, None] * eye4[None] + np.einsum("aIJ,pa->pIJ", ops["B1"][3], l_pts) + ops["C1"][3][None]
        num_tad = -0.5 * np.trace(V2_3, axis1=-2, axis2=-1) + np.trace(V1_3, axis1=-2, axis2=-1)
        p_tad = pv_prop_product_exact(u_arr, [np.zeros_like(u_arr)], Ms, n_exp=12)

        l_sh = l_pts - k_cov[None, :]
        L2_sh = np.einsum("pa,ab,pb->p", l_sh, ETA, l_sh)
        a1 = np.einsum("ab,pa,pb->p", ops["A_dg"][1], l_sh, l_sh)
        V2_1 = a1[:, None, None] * eye10[None] + np.einsum("aIJ,pa->pIJ", ops["B2"][1], l_sh) + ops["C2"][1][None]
        V1_1 = a1[:, None, None] * eye4[None] + np.einsum("aIJ,pa->pIJ", ops["B1"][1], l_sh) + ops["C1"][1][None]
        a2 = np.einsum("ab,pa,pb->p", ops["A_dg"][2], l_pts, l_pts)
        V2_2 = a2[:, None, None] * eye10[None] + np.einsum("aIJ,pa->pIJ", ops["B2"][2], l_pts) + ops["C2"][2][None]
        V1_2 = a2[:, None, None] * eye4[None] + np.einsum("aIJ,pa->pIJ", ops["B1"][2], l_pts) + ops["C1"][2][None]
        num_bub = -0.5 * np.einsum("pij,pji->p", V2_1, V2_2) + np.einsum("pij,pji->p", V1_1, V1_2)
        p_bub = pv_prop_product_exact(u_arr, [np.zeros_like(u_arr), L2_sh - u_arr], Ms, n_exp=12)

        tail_det += 1j * wr * complex(np.mean(num_tad * p_tad - num_bub * p_bub))

    u_vals = rs * rs
    K1 = float(np.prod((Ms[1:] ** 2) - (Ms[0] ** 2)))
    P1_u = K1 / np.prod([u_vals + M * M for M in Ms], axis=0)
    dLam_tail = -float(np.sum(du_w * (u_vals**2) * P1_u)) / (32.0 * math.pi**2)
    tail_ren = tail_det + 1j * dLam_tail * ops["sqrt_mg"][3]
    return {"tail_det": tail_det, "tail_ren": tail_ren, "dLam_tail": dLam_tail}


def eval_unshifted_4d_grav_integrand_pv(
    ops: dict[str, np.ndarray],
    p_cov: np.ndarray,
    l_cov_pts: np.ndarray,
    Ms: np.ndarray,
    cs: np.ndarray,
    use_zero_cancel: bool = True,
) -> np.ndarray:
    """Evaluate exact unshifted 4D Euclidean gravitational 1-loop integrand
    sum_r c_r [ -(1/2) I^{(2)}(l; M_r) + I^{(1)}(l; M_r) ] directly on 4-momenta l_cov_pts."""
    P = l_cov_pts.shape[0]
    u_arr = np.einsum("pa,ab,pb->p", l_cov_pts, ETA, l_cov_pts)
    eye10 = np.eye(10, dtype=np.complex128)
    eye4 = np.eye(4, dtype=np.complex128)
    tot = np.zeros(P, dtype=np.complex128)
    for k in (1, 2, 3, 4):
        sign_k = (-1) ** (k - 1)
        for blk, mult in _cyclic_partitions_undirected(k):
            qs = [np.zeros(4, dtype=np.complex128)]
            for j in range(1, k):
                qs.append(qs[-1] + p_cov[blk[k - j]])
            b_ids = [blk[k - 1 - j] for j in range(k)]
            p2 = None
            p1 = None
            L2s = []
            deltas = []
            for j in range(k):
                lj = l_cov_pts + qs[j][None, :]
                L2 = np.einsum("pa,ab,pb->p", lj, ETA, lj)
                L2s.append(L2)
                deltas.append(L2 - u_arr)
                b = b_ids[j]
                a_sc = np.einsum("ab,pa,pb->p", ops["A_dg"][b], lj, lj)
                V2 = a_sc[:, None, None] * eye10[None, :, :] + np.einsum("aIJ,pa->pIJ", ops["B2"][b], lj) + ops["C2"][b][None, :, :]
                V1 = a_sc[:, None, None] * eye4[None, :, :] + np.einsum("aIJ,pa->pIJ", ops["B1"][b], lj) + ops["C1"][b][None, :, :]
                p2 = V2 if p2 is None else np.matmul(V2, p2)
                p1 = V1 if p1 is None else np.matmul(V1, p1)
            num = -0.5 * np.trace(p2, axis1=-2, axis2=-1) + 1.0 * np.trace(p1, axis1=-2, axis2=-1)
            if use_zero_cancel:
                prop_sum = pv_prop_product_exact(u_arr, deltas, Ms, n_exp=12)
            else:
                prop_sum = np.zeros(P, dtype=np.complex128)
                for c, M in zip(cs, Ms):
                    den = np.ones(P, dtype=np.complex128)
                    for L2 in L2s:
                        den = den * (L2 + M * M)
                    prop_sum += c / den
            tot += mult * sign_k * num * prop_sum
    return tot


def eval_4d_spectral_uv_tail(
    ops: dict[str, np.ndarray],
    p_cov: np.ndarray,
    Lambda_spec: float,
    Ms: np.ndarray,
    cs: np.ndarray,
    envelope: str = "sharp_ball",
    n_rad: int = 20,
    supergauss_p: int = 8,
) -> dict[str, Any]:
    """Exact 4D SO(4) spectral tail error delta_Gamma(Lambda_spec) = Gamma(inf) - Gamma(P_R)
    directly on the actual unshifted spin-2 minus 2x spin-1 gravitational integrand + 1-pt cc tail.

    Supports:
      - envelope='sharp_ball': W_R(r) = Theta(Lambda_spec - r), integrating [Lambda_spec, inf).
      - envelope='smooth_supergauss': W_R(r) = exp(-(r / Lambda_spec)^p) (p = supergauss_p, e.g. 8 or 12),
        integrating cleanly across the FULL radial range [0, inf) split into three physical panels:
        [0, M_max], [M_max, 0.5 * Lambda_spec], and [0.5 * Lambda_spec, inf) (no lower-cutoff truncation).
    """
    K1 = float(np.prod((Ms[1:] ** 2) - (Ms[0] ** 2)))
    smg15 = ops["sqrt_mg"][15]

    def _eval_nodes(rs: np.ndarray, dr: np.ndarray, miss_w: np.ndarray, use_zc: bool) -> tuple[complex, float, complex]:
        w_r = (rs**3) * dr * miss_w / (8.0 * math.pi**2)
        du_w = 2.0 * rs * dr * miss_w
        det = 0j
        for r_val, wr in zip(rs, w_r):
            avg_s3 = np.mean(
                eval_unshifted_4d_grav_integrand_pv(ops, p_cov, r_val * N120_COV, Ms, cs, use_zero_cancel=use_zc)
            )
            det += 1j * wr * avg_s3
        u_vals = rs * rs
        P1_u = K1 / np.prod([u_vals + M * M for M in Ms], axis=0)
        dlam = -float(np.sum(du_w * (u_vals**2) * P1_u)) / (32.0 * math.pi**2)
        return det, dlam, det + 1j * dlam * smg15

    xg, wg = np.polynomial.legendre.leggauss(n_rad)
    ts = 0.5 * (xg + 1.0)
    wts = 0.5 * wg

    if envelope == "sharp_ball":
        rs = Lambda_spec / ts
        dr = (Lambda_spec / (ts**2)) * wts
        miss_w = np.ones_like(rs)
        tail_det, dLam_tail, tail_ren = _eval_nodes(rs, dr, miss_w, use_zc=True)
        return {
            "tail_det": tail_det,
            "dLam_tail": dLam_tail,
            "tail_ren": tail_ren,
            "envelope": envelope,
            "supergauss_p": None,
        }

    if envelope == "smooth_supergauss":
        # Full radial domain [0, inf) split cleanly into [0, M_max], [M_max, 0.5*Lambda_spec], [0.5*Lambda_spec, inf).
        # Inside [0, M_max], switch from direct PV sum (use_zero_cancel=False) below r_sw to zero-cancellation
        # P_p(u) recurrence above r_sw so neither small-r Taylor expansion nor large-r PV cancellation can occur.
        M_max = float(np.max(Ms))
        kin_scale = max(1.0, float(np.max(np.abs(p_cov))))
        r_mid = 0.5 * Lambda_spec
        r_cap = min(M_max, r_mid) if M_max > 0.0 else min(20.0, r_mid)
        r_sw = min(r_cap, max(18.0, 6.0 * kin_scale))

        xg_lo, wg_lo = np.polynomial.legendre.leggauss(max(12, n_rad // 2))
        ts_lo, wts_lo = 0.5 * (xg_lo + 1.0), 0.5 * wg_lo

        # Panel 1: [0, r_cap] (= [0, M_max] when M_max <= 0.5*Lambda_spec)
        rs_1a = r_sw * ts_lo
        dr_1a = r_sw * wts_lo
        miss_1a = -np.expm1(-((rs_1a / Lambda_spec) ** supergauss_p))
        det_1a, dlam_1a, ren_1a = _eval_nodes(rs_1a, dr_1a, miss_1a, use_zc=False)

        det_1b, dlam_1b, ren_1b = 0j, 0.0, 0j
        if r_cap > r_sw * (1.0 + 1e-12):
            lr_1b = math.log(r_cap / r_sw)
            rs_1b = r_sw * np.exp(lr_1b * ts)
            dr_1b = rs_1b * lr_1b * wts
            miss_1b = -np.expm1(-((rs_1b / Lambda_spec) ** supergauss_p))
            det_1b, dlam_1b, ren_1b = _eval_nodes(rs_1b, dr_1b, miss_1b, use_zc=True)

        det_p1, dlam_p1, ren_p1 = det_1a + det_1b, dlam_1a + dlam_1b, ren_1a + ren_1b

        # Panel 2: [M_max, 0.5*Lambda_spec] (log-spaced: resolves dr/(r*Lambda^8) plateau to machine precision)
        det_p2, dlam_p2, ren_p2 = 0j, 0.0, 0j
        if r_mid > r_cap * (1.0 + 1e-12):
            lr_2 = math.log(r_mid / r_cap)
            rs_2 = r_cap * np.exp(lr_2 * ts)
            dr_2 = rs_2 * lr_2 * wts
            miss_2 = -np.expm1(-((rs_2 / Lambda_spec) ** supergauss_p))
            det_p2, dlam_p2, ren_p2 = _eval_nodes(rs_2, dr_2, miss_2, use_zc=True)

        # Panel 3: [0.5*Lambda_spec, inf) via inverse-t mapping r = r_mid / t
        xg_hi, wg_hi = np.polynomial.legendre.leggauss(max(24, n_rad))
        ts_hi, wts_hi = 0.5 * (xg_hi + 1.0), 0.5 * wg_hi
        rs_3 = r_mid / ts_hi
        dr_3 = (r_mid / (ts_hi**2)) * wts_hi
        miss_3 = -np.expm1(-((rs_3 / Lambda_spec) ** supergauss_p))
        det_p3, dlam_p3, ren_p3 = _eval_nodes(rs_3, dr_3, miss_3, use_zc=True)

        tail_det = det_p1 + det_p2 + det_p3
        dLam_tail = dlam_p1 + dlam_p2 + dlam_p3
        tail_ren = ren_p1 + ren_p2 + ren_p3
        return {
            "tail_det": tail_det,
            "dLam_tail": dLam_tail,
            "tail_ren": tail_ren,
            "envelope": envelope,
            "supergauss_p": int(supergauss_p),
            "panel_breakdown": {
                "r_0_to_Mmax_abs": float(abs(ren_p1)),
                "r_Mmax_to_halfLambda_abs": float(abs(ren_p2)),
                "r_halfLambda_to_inf_abs": float(abs(ren_p3)),
                "r_0_to_Mmax_complex": [float(ren_p1.real), float(ren_p1.imag)],
                "r_Mmax_to_halfLambda_complex": [float(ren_p2.real), float(ren_p2.imag)],
                "r_halfLambda_to_inf_complex": [float(ren_p3.real), float(ren_p3.imag)],
            },
        }

    raise ValueError(f"Unknown spectral envelope {envelope}")


# =============================================================================
# 5. Part Runners (Parts 1 through 6)
# =============================================================================
def run_part1_operators_and_tree_equivalence() -> dict[str, Any]:
    """Part 1: Exact SymPy background-field operators + H^{(2)} classical completion + tree equivalence
    against Paper II's reduced-TT ADM (origin/main), Bondi-Sachs (origin/main), and KLT across all 5 helicities."""
    t0 = time.monotonic()
    sym = derive_background_field_operators_sympy()

    mod_adm = _load_origin_main_module("paper2/verification/unified_20261129/oneloop_4pt_amplitude.py", "_p2_adm")
    mod_bs = _load_origin_main_module("paper2/verification/bondi_sachs_4pt_scattering.py", "_p2_bs")
    bs_compiler = mod_bs.PolynomialVertexCompiler(F0=0.0)

    p4 = make_4pt_kinematics(1.0, 1.5, 0.4, euler=(0.3, 1.2, 0.7), boost=(0.08, 0.06, -0.05))

    rng = np.random.default_rng(2026)
    p_rand = [rng.normal(size=4) for _ in range(3)]
    p_rand.append(-sum(p_rand))
    p_cov_r = np.zeros((16, 4), dtype=np.complex128)
    for m in range(1, 16):
        p_cov_r[m] = ETA @ sum((p_rand[i] for i in range(4) if (m >> i) & 1), np.zeros(4))
    g_rand = np.zeros((16, 4, 4), dtype=np.complex128)
    g_rand[0] = ETA
    for m in (1, 2, 4, 8, 3, 5, 6, 9, 10, 12):
        M_r = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        g_rand[m] = 0.5 * (M_r + M_r.T)
    ops_r = build_background_operators(g_rand, p_cov_r, order=4)
    ell_r = rng.normal(size=4) + 0.3j * rng.normal(size=4)
    max_sa2, max_sa1 = 0.0, 0.0
    for m in range(1, 16):
        def _eV(A, B, C, lc, N):
            return np.einsum("ab,a,b->", A, lc, lc) * np.eye(N) + np.einsum("aIJ,a->IJ", B, lc) + C

        V2f = _eV(ops_r["A_dg"][m], ops_r["B2"][m], ops_r["C2"][m], ell_r, 10)
        V2b = _eV(ops_r["A_dg"][m], ops_r["B2"][m], ops_r["C2"][m], -ell_r - p_cov_r[m], 10)
        max_sa2 = max(max_sa2, float(np.linalg.norm(G0_10 @ V2f - (G0_10 @ V2b).T) / max(1.0, np.linalg.norm(G0_10 @ V2f))))
        V1f = _eV(ops_r["A_dg"][m], ops_r["B1"][m], ops_r["C1"][m], ell_r, 4)
        V1b = _eV(ops_r["A_dg"][m], ops_r["B1"][m], ops_r["C1"][m], -ell_r - p_cov_r[m], 4)
        max_sa1 = max(max_sa1, float(np.linalg.norm(ETA @ V1f - (ETA @ V1b).T) / max(1.0, np.linalg.norm(ETA @ V1f))))

    helicity_cases = [
        ("--++", (-2, -2, +2, +2), (0, 1)),
        ("-+-+", (-2, +2, -2, +2), (0, 2)),
        ("-++-", (-2, +2, +2, -2), (0, 3)),
        ("++++", (+2, +2, +2, +2), None),
        ("-+++", (-2, +2, +2, +2), None),
    ]
    tree_rows = []
    max_err_adm, max_err_bs, max_err_klt = 0.0, 0.0, 0.0
    for label, hels, neg_pair in helicity_cases:
        H1s = [cov_pol_tensor(p, h) for p, h in zip(p4, hels)]
        ops, _, dinfo = build_4pt_background_jet(p4, H1s)
        amp_bg = 1j * complex(ops["S_eh_full"][15])
        amp_adm = complex(mod_adm.eval_adm_tree_4pt(p4, hels, device="cpu")["total"])
        bs_res = mod_bs.compute_m4_bondi_sachs(bs_compiler, p4, hels)
        amp_bs = complex(bs_res["total"])
        amp_klt = klt_einstein_m4_mhv(p4, neg_pair) if neg_pair is not None else 0j

        if neg_pair is not None:
            e_adm = abs(amp_bg - amp_adm) / abs(amp_adm)
            e_bs = abs(amp_bg - amp_bs) / abs(amp_bs)
            e_klt = abs(amp_bg - amp_klt) / abs(amp_klt)
        else:
            e_adm = abs(amp_bg - amp_adm)
            e_bs = abs(amp_bg - amp_bs)
            e_klt = abs(amp_bg)
        max_err_adm = max(max_err_adm, e_adm)
        max_err_bs = max(max_err_bs, e_bs)
        max_err_klt = max(max_err_klt, e_klt)
        tree_rows.append(
            {
                "helicity": label,
                "amp_bg_field": [float(amp_bg.real), float(amp_bg.imag)],
                "amp_adm": [float(amp_adm.real), float(amp_adm.imag)],
                "amp_bondi_sachs": [float(amp_bs.real), float(amp_bs.imag)],
                "amp_klt": [float(amp_klt.real), float(amp_klt.imag)],
                "err_vs_adm": float(e_adm),
                "err_vs_bondi_sachs": float(e_bs),
                "err_vs_klt": float(e_klt),
                "max_bianchi_div_G2": dinfo["max_bianchi_div_G2"],
                "max_ricci_through_O2": dinfo["max_ricci_through_O2"],
            }
        )

    return {
        "sympy_derivation": sym,
        "offshell_self_adjointness_spin2": max_sa2,
        "offshell_self_adjointness_spin1": max_sa1,
        "tree_4pt_equivalence": tree_rows,
        "max_tree_err_vs_adm": max_err_adm,
        "max_tree_err_vs_bondi_sachs": max_err_bs,
        "max_tree_err_vs_klt": max_err_klt,
        "pass_all": bool(
            sym["spin2_symbolic_residual_nonzero_entries"] == 0
            and sym["spin1_symbolic_residual_nonzero_entries"] == 0
            and max_sa2 < 1e-13
            and max_sa1 < 1e-13
            and max_err_adm < 1e-13
            and max_err_bs < 1e-13
            and max_err_klt < 1e-13
        ),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
    }


def run_part2_symmetries_and_ward() -> dict[str, Any]:
    """Part 2: Explicitly separated symmetry audit:
      (A) Continuum PV (Lambda_spec = inf): exact 1-pt tadpole / delta_Lambda_cc, zero graviton
          mass shift Pi^{(1)}(0) = 0, off-shell 2-pt & on-shell 4-pt Ward identities, and 4D Lorentz
          boost invariance across CM, Boost1, Boost2, and ExtremeBoost (|beta| = 0.6015).
      (B) Finite-Rank Radial Truncation P_R (|l_E| <= Lambda_spec): direct computation of all four
          symmetry residuals (Pi^{(1)}_{P_R}(0), 2-pt Ward, 4-pt Ward, CM-vs-boosted Lorentz) across
          Lambda_spec / M_max in {8, 12, 16} for 3-ghost PV (broken 9%-371%) vs 6-ghost PV
          (Lambda_spec^{-8} suppression down to 1.2e-8..3.7e-8 at ratio 12 and 1.2e-9..3.7e-9 at 16).
      (C) N_4D = 10 (120-vertex 600-cell 11-design) scope audit: exact on Feynman-shifted degree <= 11
          polynomials and UV tails (<= 2.14e-10 vs refined S^3), NOT an unshifted IR angular projector
          (where unshifted IR 2-pt Ward degrades ~867x).
    """
    t0 = time.monotonic()
    M_pv, pv_order, m_ir = 10.0, 5, 0.05

    # (A) CONTINUUM PV (Lambda_spec = inf) EXACT SYMMETRIES
    Pi_k0_ren = np.zeros((10, 10), dtype=np.complex128)
    Pi_k0_bare = np.zeros((10, 10), dtype=np.complex128)
    dlam_rel_err = 0.0
    for i in range(10):
        for j in range(i, 10):
            r = eval_1pt_and_2pt_self_energy(np.zeros(4), B10[i], B10[j], M_pv=M_pv, pv_order=pv_order, m_ir=m_ir)
            Pi_k0_ren[i, j] = Pi_k0_ren[j, i] = r["iG2_ren"]
            Pi_k0_bare[i, j] = Pi_k0_bare[j, i] = r["iG2_det"]
            if i == j and abs(r["dLam_from_1pt"]) > 1e-6:
                dlam_rel_err = max(dlam_rel_err, abs(r["dLam_from_1pt"] - r["dLam_exact"]) / abs(r["dLam_exact"]))

    p_null = np.array([1.2, 0.3, -0.7, math.sqrt(1.2**2 - 0.3**2 - 0.7**2)], dtype=np.complex128)
    E_tt_p = cov_pol_tensor(p_null, +2)
    E_tt_m = cov_pol_tensor(p_null, -2)
    r_onshell_tt = eval_1pt_and_2pt_self_energy(p_null, E_tt_p, E_tt_m, M_pv=M_pv, pv_order=pv_order, m_ir=m_ir)

    ward_2pt_cases = []
    for k_label, k_vec in [
        ("spacelike_k2_pos", np.array([0.7, 1.3, -0.9, 0.5])),
        ("timelike_k2_neg", np.array([1.8, 0.5, -0.4, 0.3])),
    ]:
        k_cov = ETA @ k_vec
        max_ward_abs = 0.0
        r_ref = eval_1pt_and_2pt_self_energy(k_vec, B10[0], B10[5], M_pv=M_pv, pv_order=pv_order, m_ir=m_ir)
        ref_scale = max(abs(r_ref["iG2_ren"]), 1e-12)
        for nu in range(4):
            xi = np.zeros(4, dtype=np.complex128)
            xi[nu] = 1.0
            H_diff = np.outer(k_cov, xi) + np.outer(xi, k_cov)
            j_list = range(10) if k_label == "spacelike_k2_pos" else (0, 2, 5, 9)
            for j in j_list:
                rw = eval_1pt_and_2pt_self_energy(k_vec, H_diff, B10[j], M_pv=M_pv, pv_order=pv_order, m_ir=m_ir)
                max_ward_abs = max(max_ward_abs, abs(rw["iG2_ren"]))
        ward_2pt_cases.append(
            {
                "case": k_label,
                "k2": float(np.real(k_vec @ ETA @ k_vec)),
                "ref_scale": float(ref_scale),
                "max_ward_abs": float(max_ward_abs),
                "max_ward_rel": float(max_ward_abs / ref_scale),
            }
        )

    p4_bench = make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.31, -0.47, 0.22), boost=(0.18, -0.12, 0.21))
    H_phys = [cov_pol_tensor(p, h) for p, h in zip(p4_bench, (-2, -2, +2, +2))]
    p1_cov = ETA @ p4_bench[0]
    xi_4 = np.array([0.0, 0.3, -0.5, 0.4], dtype=np.complex128)
    xi_4 = xi_4 - (complex(xi_4 @ p4_bench[0]) / complex(p4_bench[1] @ p4_bench[0])) * (ETA @ p4_bench[1])
    H_pure_diff_1 = np.outer(p1_cov, xi_4) + np.outer(xi_4, p1_cov)

    cache_b1_mmpp = Gravitational4PtCache(p4_bench, H_phys, species="gravity", build_ir_opp=True)
    res_4pt_phys = cache_b1_mmpp.evaluate(m_ir=0.05, M_pv=15.0, pv_order=5)
    res_4pt_ward = eval_4pt_oneloop_gravitational(
        p4_bench, [H_pure_diff_1, H_phys[1], H_phys[2], H_phys[3]], m_ir=0.05, M_pv=15.0, pv_order=5
    )
    ward_4pt_rel = abs(res_4pt_ward["total_bare"]) / abs(res_4pt_phys["total_bare"])

    boost_specs = [
        ("CM_frame", (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
        ("Boost1_bench", (0.31, -0.47, 0.22), (0.18, -0.12, 0.21)),
        ("Boost2_generic", (-0.52, 0.29, -0.41), (-0.25, 0.31, -0.14)),
        ("ExtremeBoost_beta0p60", (-0.41, 0.52, -0.28), (0.35, -0.32, 0.37)),
    ]
    l_base_up = np.array([0.8, 3.2, -2.1, 4.5], dtype=np.complex128)
    pv_probe = pv_parameters(15.0, 5, m_ir=0.05)
    boost_rows = []
    for name, eu, bv in boost_specs:
        p4_f = make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=eu, boost=bv)
        tree_f = klt_einstein_m4_mhv(p4_f, (0, 1))
        a, b, c = eu
        Rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
        Ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
        Rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
        R = Rz @ Ry @ Rx
        l_rot = l_base_up.copy()
        l_rot[1:] = R @ l_base_up[1:]
        l_f_up = boost_4vec(l_rot, bv)
        l_f_cov = (ETA @ l_f_up)[None, :]

        q0_ref = np.array([1.0, 1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0)], dtype=np.complex128) / math.sqrt(2.0)
        q_rot = q0_ref.copy()
        q_rot[1:] = R @ q0_ref[1:]
        q_f = boost_4vec(q_rot, bv)

        def _cov_pol_boosted(p_v: np.ndarray, hel: int) -> np.ndarray:
            lp, ltp = spinor_helicity(p_v)
            lq, ltq = spinor_helicity(q_f)
            V = np.outer(lq, ltp) / (math.sqrt(2.0) * ang_br(lq, lp)) if hel == +2 else -np.outer(lp, ltq) / (math.sqrt(2.0) * sq_br(ltq, ltp))
            eu_v = np.array([V[0, 0] + V[1, 1], V[0, 1] + V[1, 0], 1j * (V[0, 1] - V[1, 0]), V[0, 0] - V[1, 1]], dtype=np.complex128)
            ed = ETA @ eu_v
            return np.outer(ed, ed)

        H_cov_f = [_cov_pol_boosted(p, h) for p, h in zip(p4_f, (-2, -2, +2, +2))]
        ops_f, p_cov_f, _ = build_4pt_background_jet(p4_f, H_cov_f)
        int_val = complex(
            eval_unshifted_4d_grav_integrand_pv(ops_f, p_cov_f, l_f_cov, pv_probe["Ms"], pv_probe["cs"], use_zero_cancel=False)[0]
        ) / tree_f

        H_rad_f = [cov_pol_tensor(p, h) for p, h in zip(p4_f, (-2, -2, +2, +2))]
        res_f = res_4pt_phys if name == "Boost1_bench" else eval_4pt_oneloop_gravitational(p4_f, H_rad_f, m_ir=0.05, M_pv=15.0, pv_order=5)
        amp_ratio = res_f["total_ren"] / tree_f
        beta_mag = math.sqrt(sum(x * x for x in bv))
        boost_rows.append(
            {
                "frame": name,
                "boost": list(bv),
                "beta_mag": float(beta_mag),
                "gamma": float(1.0 / math.sqrt(1.0 - beta_mag * beta_mag)),
                "integrand_over_tree": [float(int_val.real), float(int_val.imag)],
                "amplitude_ren_over_tree": [float(amp_ratio.real), float(amp_ratio.imag)],
            }
        )

    base_int = complex(*boost_rows[0]["integrand_over_tree"])
    base_amp = complex(*boost_rows[0]["amplitude_ren_over_tree"])
    max_int_boost_diff_3f = max(abs(complex(*r["integrand_over_tree"]) - base_int) / abs(base_int) for r in boost_rows[1:3])
    max_amp_boost_diff_3f = max(abs(complex(*r["amplitude_ren_over_tree"]) - base_amp) / abs(base_amp) for r in boost_rows[1:3])
    extreme_boost_int_diff = float(abs(complex(*boost_rows[3]["integrand_over_tree"]) - base_int) / abs(base_int))
    extreme_boost_amp_diff = float(abs(complex(*boost_rows[3]["amplitude_ren_over_tree"]) - base_amp) / abs(base_amp))

    mass_shift_tensor_max = float(np.max(np.abs(Pi_k0_ren)))
    mass_shift_bare_max = float(np.max(np.abs(Pi_k0_bare)))
    onshell_tt_abs = float(abs(r_onshell_tt["iG2_ren"]))

    continuum_section = {
        "regime": "continuum_pv_Lambda_spec_infinite",
        "dLam_cc_1pt_vs_analytic_rel_err": float(dlam_rel_err),
        "graviton_mass_shift_Pi_k0_bare_max": mass_shift_bare_max,
        "graviton_mass_shift_Pi_k0_ren_max": mass_shift_tensor_max,
        "graviton_mass_shift_onshell_TT_abs": onshell_tt_abs,
        "ward_2pt_offshell": ward_2pt_cases,
        "ward_4pt_onshell_abs": float(abs(res_4pt_ward["total_bare"])),
        "ward_4pt_onshell_rel": float(ward_4pt_rel),
        "lorentz_boost_invariance": boost_rows,
        "max_integrand_boost_rel_diff_3frame": float(max_int_boost_diff_3f),
        "max_amplitude_boost_rel_diff_3frame": float(max_amp_boost_diff_3f),
        "extreme_boost_integrand_rel_diff": extreme_boost_int_diff,
        "extreme_boost_amplitude_rel_diff": extreme_boost_amp_diff,
        "pass_continuum": bool(
            mass_shift_tensor_max < 1e-12
            and onshell_tt_abs < 1e-12
            and all(c["max_ward_rel"] < 1e-11 for c in ward_2pt_cases)
            and ward_4pt_rel < 1e-11
            and max_int_boost_diff_3f < 1e-11
            and max_amp_boost_diff_3f < 1e-11
            and extreme_boost_int_diff < 1e-11
            and extreme_boost_amp_diff < 1e-10
        ),
    }

    # (B) FINITE-RANK RADIAL TRUNCATION P_R (|l_E| <= Lambda_spec) SYMMETRY RESIDUALS
    k_sp = np.array([0.7, 1.3, -0.9, 0.5])
    kc_sp = ETA @ k_sp
    xi_w = np.array([0.4, -0.7, 1.1, 0.3], dtype=np.complex128)
    H_diff_2 = np.outer(kc_sp, xi_w) + np.outer(xi_w, kc_sp)
    ref_2pt_scale = float(abs(eval_1pt_and_2pt_self_energy(k_sp, B10[0], B10[5], M_pv=15.0, pv_order=6, m_ir=0.05)["iG2_ren"]))

    p4_cm = make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
    H_cm = [cov_pol_tensor(p, h) for p, h in zip(p4_cm, (-2, -2, +2, +2))]
    tr_cm = klt_einstein_m4_mhv(p4_cm, (0, 1))
    tr_bo = klt_einstein_m4_mhv(p4_bench, (0, 1))
    ops_cm, pc_cm, _ = build_4pt_background_jet(p4_cm, H_cm)
    ops_bo, pc_bo, _ = build_4pt_background_jet(p4_bench, H_phys)
    ops_w4, pc_w4, _ = build_4pt_background_jet(p4_bench, [H_pure_diff_1, H_phys[1], H_phys[2], H_phys[3]])

    res_4pt_ref6 = cache_b1_mmpp.evaluate(m_ir=0.05, M_pv=15.0, pv_order=6)
    ref_4pt_amp = float(abs(res_4pt_ref6["total_ren"]))
    ref_4pt_rat = float(abs(res_4pt_ref6["total_ren"] / tr_bo))

    pr_rows = []
    for R_pv in (3, 6):
        pv_r = pv_parameters(15.0, R_pv, m_ir=0.05)
        for L_rat in (8.0, 12.0, 16.0):
            L_spec = L_rat * pv_r["M_max"]
            pi0 = eval_2pt_spectral_uv_tail(np.zeros(4), B10[0], B10[0], L_spec, pv_r["Ms"], pv_r["cs"], n_rad=20)
            w2 = eval_2pt_spectral_uv_tail(k_sp, H_diff_2, B10[5], L_spec, pv_r["Ms"], pv_r["cs"], n_rad=20)
            w4 = eval_4d_spectral_uv_tail(ops_w4, pc_w4, L_spec, pv_r["Ms"], pv_r["cs"], envelope="sharp_ball", n_rad=18)
            t_cm = eval_4d_spectral_uv_tail(ops_cm, pc_cm, L_spec, pv_r["Ms"], pv_r["cs"], envelope="sharp_ball", n_rad=18)
            t_bo = eval_4d_spectral_uv_tail(ops_bo, pc_bo, L_spec, pv_r["Ms"], pv_r["cs"], envelope="sharp_ball", n_rad=18)
            lor_rel = float(abs(t_cm["tail_ren"] / tr_cm - t_bo["tail_ren"] / tr_bo) / ref_4pt_rat)
            pr_rows.append(
                {
                    "pv_order": R_pv,
                    "M_pv": 15.0,
                    "m_ir": 0.05,
                    "Lambda_over_Mmax": L_rat,
                    "Lambda_spec": float(L_spec),
                    "Pi_PR_k0_tadpole_matched": float(abs(pi0["tail_ren"])),
                    "Pi_PR_k0_fixed_dLam_inf": float(abs(pi0["tail_det"])),
                    "Ward_2pt_PR_rel": float(abs(w2["tail_ren"]) / ref_2pt_scale),
                    "Ward_4pt_PR_rel": float(abs(w4["tail_ren"]) / ref_4pt_amp),
                    "Lorentz_CM_vs_Boost_PR_rel": lor_rel,
                }
            )

    r3_12 = next(r for r in pr_rows if r["pv_order"] == 3 and r["Lambda_over_Mmax"] == 12.0)
    r6_12 = next(r for r in pr_rows if r["pv_order"] == 6 and r["Lambda_over_Mmax"] == 12.0)
    r6_16 = next(r for r in pr_rows if r["pv_order"] == 6 and r["Lambda_over_Mmax"] == 16.0)
    decay_ratios_6g_12_to_16 = {
        "Pi_PR_k0_tadpole_matched": float(r6_12["Pi_PR_k0_tadpole_matched"] / r6_16["Pi_PR_k0_tadpole_matched"]),
        "Pi_PR_k0_fixed_dLam_inf": float(r6_12["Pi_PR_k0_fixed_dLam_inf"] / r6_16["Pi_PR_k0_fixed_dLam_inf"]),
        "Ward_2pt_PR_rel": float(r6_12["Ward_2pt_PR_rel"] / r6_16["Ward_2pt_PR_rel"]),
        "Ward_4pt_PR_rel": float(r6_12["Ward_4pt_PR_rel"] / r6_16["Ward_4pt_PR_rel"]),
        "Lorentz_CM_vs_Boost_PR_rel": float(r6_12["Lorentz_CM_vs_Boost_PR_rel"] / r6_16["Lorentz_CM_vs_Boost_PR_rel"]),
        "exact_Lambda_inv8_prediction": float((16.0 / 12.0) ** 8),
    }

    finite_rank_section = {
        "regime": "finite_rank_radial_truncation_P_R_ball_le_Lambda_spec",
        "M_pv": 15.0,
        "m_ir": 0.05,
        "rows": pr_rows,
        "six_ghost_L12_to_L16_decay_ratios": decay_ratios_6g_12_to_16,
        "pass_finite_rank_PR": bool(
            r3_12["Pi_PR_k0_tadpole_matched"] > 0.5
            and r3_12["Ward_2pt_PR_rel"] > 0.2
            and r3_12["Ward_4pt_PR_rel"] > 1.0
            and r3_12["Lorentz_CM_vs_Boost_PR_rel"] > 0.1
            and r6_12["Pi_PR_k0_tadpole_matched"] < 1e-7
            and r6_12["Ward_2pt_PR_rel"] < 1e-7
            and r6_12["Ward_4pt_PR_rel"] < 1e-7
            and r6_12["Lorentz_CM_vs_Boost_PR_rel"] < 1e-7
            and r6_16["Pi_PR_k0_tadpole_matched"] < 1e-8
            and r6_16["Ward_2pt_PR_rel"] < 1e-8
            and r6_16["Ward_4pt_PR_rel"] < 1e-8
            and r6_16["Lorentz_CM_vs_Boost_PR_rel"] < 1e-8
            and all(
                9.0 <= decay_ratios_6g_12_to_16[k] <= 11.0
                for k in ("Pi_PR_k0_tadpole_matched", "Ward_2pt_PR_rel", "Ward_4pt_PR_rel", "Lorentz_CM_vs_Boost_PR_rel")
            )
        ),
    }

    # (C) N_4D = 10 (120-VERTEX 600-CELL 11-DESIGN) ANGULAR SCOPE AUDIT
    H_p = [cov_pol_tensor(p, +2) for p in p4_bench]
    ops_p, pc_p, _ = build_4pt_background_jet(p4_bench, H_p)
    pv6_20 = pv_parameters(20.0, 6, m_ir=0.0)
    _, n_ref, w_ref = build_s3_product_cubature(12, 12, 24)
    uv_tail_angular = []
    for r_val in (720.0, 1440.0):
        a600 = complex(np.mean(eval_unshifted_4d_grav_integrand_pv(ops_p, pc_p, r_val * N120_COV, pv6_20["Ms"], pv6_20["cs"], use_zero_cancel=True)))
        aref = complex(np.sum(w_ref * eval_unshifted_4d_grav_integrand_pv(ops_p, pc_p, r_val * n_ref, pv6_20["Ms"], pv6_20["cs"], use_zero_cancel=True)))
        uv_tail_angular.append({"radius_r": r_val, "rel_diff_600cell_vs_S3_3456": float(abs(a600 - aref) / abs(aref))})

    k_euc = np.array([0.0, 1.3, -0.9, 0.5])
    kc_euc = ETA @ k_euc
    H_diff_euc = np.outer(kc_euc, xi_w) + np.outer(xi_w, kc_euc)
    p_cov_e2 = np.array([np.zeros(4), kc_euc, -kc_euc, np.zeros(4)], dtype=np.complex128)
    g_e2 = np.zeros((4, 4, 4), dtype=np.complex128)
    g_e2[0] = ETA
    g_e2[1] = H_diff_euc
    g_e2[2] = B10[5]
    ops_e2 = build_background_operators(g_e2, p_cov_e2, order=2)
    pv6_e2 = pv_parameters(15.0, 6, m_ir=0.5)
    Ms_e2, cs_e2 = pv6_e2["Ms"], pv6_e2["cs"]
    K1_e2 = float(np.prod(Ms_e2[1:] ** 2 - Ms_e2[0] ** 2))
    _, n_ref_hi, w_ref_hi = build_s3_product_cubature(14, 14, 28)
    eye10 = np.eye(10, dtype=np.complex128)
    eye4 = np.eye(4, dtype=np.complex128)

    def _eval_2pt_ball_euc(use_refined_interior: bool) -> float:
        edges = [0.0, 1.0, 2.5, 6.0, 15.0, 60.0, 240.0, 720.0]
        xg16, wg16 = np.polynomial.legendre.leggauss(16)
        in_det = 0j
        dlam_in = 0.0
        for a_e, b_e in zip(edges[:-1], edges[1:]):
            rs = 0.5 * (b_e - a_e) * xg16 + 0.5 * (b_e + a_e)
            dr = 0.5 * (b_e - a_e) * wg16
            wr = (rs**3) * dr / (8.0 * math.pi**2)
            du = 2.0 * rs * dr
            n_u, w_u = (n_ref_hi, w_ref_hi) if (use_refined_interior and b_e <= 15.0) else (N120_COV, np.full(120, 1.0 / 120.0))
            for rv, wv in zip(rs, wr):
                l_pts = rv * n_u
                u_arr = np.einsum("pa,ab,pb->p", l_pts, ETA, l_pts)
                a3 = np.einsum("ab,pa,pb->p", ops_e2["A_dg"][3], l_pts, l_pts)
                V2_3 = a3[:, None, None] * eye10[None] + np.einsum("aIJ,pa->pIJ", ops_e2["B2"][3], l_pts) + ops_e2["C2"][3][None]
                V1_3 = a3[:, None, None] * eye4[None] + np.einsum("aIJ,pa->pIJ", ops_e2["B1"][3], l_pts) + ops_e2["C1"][3][None]
                num_tad = -0.5 * np.trace(V2_3, axis1=-2, axis2=-1) + np.trace(V1_3, axis1=-2, axis2=-1)
                l_sh = l_pts - kc_euc[None, :]
                L2_sh = np.einsum("pa,ab,pb->p", l_sh, ETA, l_sh)
                a1 = np.einsum("ab,pa,pb->p", ops_e2["A_dg"][1], l_sh, l_sh)
                V2_1 = a1[:, None, None] * eye10[None] + np.einsum("aIJ,pa->pIJ", ops_e2["B2"][1], l_sh) + ops_e2["C2"][1][None]
                V1_1 = a1[:, None, None] * eye4[None] + np.einsum("aIJ,pa->pIJ", ops_e2["B1"][1], l_sh) + ops_e2["C1"][1][None]
                a2 = np.einsum("ab,pa,pb->p", ops_e2["A_dg"][2], l_pts, l_pts)
                V2_2 = a2[:, None, None] * eye10[None] + np.einsum("aIJ,pa->pIJ", ops_e2["B2"][2], l_pts) + ops_e2["C2"][2][None]
                V1_2 = a2[:, None, None] * eye4[None] + np.einsum("aIJ,pa->pIJ", ops_e2["B1"][2], l_pts) + ops_e2["C1"][2][None]
                num_bub = -0.5 * np.einsum("pij,pji->p", V2_1, V2_2) + np.einsum("pij,pji->p", V1_1, V1_2)
                if rv > 20.0:
                    p_tad = pv_prop_product_exact(u_arr, [np.zeros_like(u_arr)], Ms_e2, n_exp=12)
                    p_bub = pv_prop_product_exact(u_arr, [np.zeros_like(u_arr), L2_sh - u_arr], Ms_e2, n_exp=12)
                else:
                    p_tad = sum(c / (u_arr + M * M) for c, M in zip(cs_e2, Ms_e2))
                    p_bub = sum(c / ((u_arr + M * M) * (L2_sh + M * M)) for c, M in zip(cs_e2, Ms_e2))
                in_det += 1j * wv * complex(np.sum(w_u * (num_tad * p_tad - num_bub * p_bub)))
            uv = rs * rs
            dlam_in += -float(np.sum(du * (uv**2) * (K1_e2 / np.prod([uv + M * M for M in Ms_e2], axis=0)))) / (32.0 * math.pi**2)
        return float(abs(in_det + 1j * dlam_in * ops_e2["sqrt_mg"][3]))

    w2_ball_600 = _eval_2pt_ball_euc(use_refined_interior=False)
    w2_ball_ref = _eval_2pt_ball_euc(use_refined_interior=True)
    angular_scope = {
        "scope_statement": (
            "The 120-vertex 600-cell (N_4D = 10 spherical 11-design) is exact on Feynman-shifted degree <= 11 "
            "polynomials and asymptotic UV tails (<= 2.14e-10 vs refined S^3 at r=720), NOT an unshifted IR "
            "angular projector: applying N_4D = 10 inside the unshifted IR ball inflates 2-pt Ward residuals by ~867x."
        ),
        "uv_tail_600cell_vs_refined_S3_3456": uv_tail_angular,
        "unshifted_ir_ball_2pt_ward_test": {
            "k_euclidean": k_euc.tolist(),
            "m_ir": 0.5,
            "Lambda_spec": 720.0,
            "pv_order": 6,
            "ward_abs_600cell_everywhere": w2_ball_600,
            "ward_abs_refined_S3_interior": w2_ball_ref,
            "angular_truncation_inflation_factor": float(w2_ball_600 / w2_ball_ref),
        },
        "pass_scope_audit": bool(
            uv_tail_angular[0]["rel_diff_600cell_vs_S3_3456"] < 1e-9
            and (w2_ball_600 / w2_ball_ref) > 500.0
        ),
    }

    return {
        "continuum_pv_Lambda_inf": continuum_section,
        "finite_rank_PR_radial_truncation": finite_rank_section,
        "angular_600cell_scope_audit": angular_scope,
        "pass_all": bool(
            continuum_section["pass_continuum"]
            and finite_rank_section["pass_finite_rank_PR"]
            and angular_scope["pass_scope_audit"]
        ),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
    }


def run_part3_noncircular_all_plus() -> dict[str, Any]:
    """Part 3: Non-circular gravitational derivation of all-plus (++++) rational amplitude directly
    from spin-2 (Delta^{(2)} + M_r^2) minus 2x spin-1 ghost (Delta^{(1)} + M_r^2) vertices
    (all 75 1PI + 1PR H^{(2)} diagrams + delta_Lambda_cc), proving N_eff = 10 - 8 = 2 across
    multiple kinematic points and O(s/M_PV^2) convergence to Paper II's one_loop_all_plus.py."""
    t0 = time.monotonic()
    src_ap = _read_origin_main_source("paper2/verification/quantum_bridge/one_loop_all_plus.py")
    ns_ap: dict[str, Any] = {}
    lines_clean = [ln for ln in src_ap.splitlines() if not ln.startswith("from run import")]
    exec(compile("\n".join(lines_clean), "origin/main:one_loop_all_plus.py", "exec"), ns_ap)

    def p2_all_plus_ref(p4_list: list[np.ndarray]) -> tuple[complex, complex]:
        p4_t = [tuple(float(np.real(x)) for x in p) for p in p4_list]
        pairs = [ns_ap["spinor_pair"](p) for p in p4_t]
        amp_p2 = complex(ns_ap["published_benchmark"](p4_t, pairs, kappa=1.0))
        ph_p2 = (
            ns_ap["square"](pairs, 0, 1)
            * ns_ap["square"](pairs, 2, 3)
            / (ns_ap["angle"](pairs, 0, 1) * ns_ap["angle"](pairs, 2, 3))
        ) ** 2
        return amp_p2, amp_p2 / ph_p2

    def our_phase_sq(p4_list: list[np.ndarray]) -> complex:
        lams, lamts = zip(*(spinor_helicity(p) for p in p4_list))
        return (
            sq_br(lamts[0], lamts[1])
            * sq_br(lamts[2], lamts[3])
            / (ang_br(lams[0], lams[1]) * ang_br(lams[2], lams[3]))
        ) ** 2

    kin_points = [
        ("bench_E1p2_th60", 1.2, math.pi / 3.0, 0.40, (0.31, -0.47, 0.22), (0.18, -0.12, 0.21)),
        ("sym_E1p0_th90", 1.0, math.pi / 2.0, 0.25, (0.12, -0.33, 0.19), (-0.14, 0.20, -0.09)),
        ("fwd_E1p5_th41", 1.5, 0.72, -0.55, (-0.21, 0.44, 0.15), (0.10, 0.16, -0.18)),
    ]
    species_rows = []
    for kname, E, th, ph, eu, bv in kin_points:
        p4 = make_4pt_kinematics(E, th, ph, eu, bv)
        H1s = [cov_pol_tensor(p, +2) for p in p4]
        ref_p2, inv_p2 = p2_all_plus_ref(p4)
        ref_ours = continuum_all_plus_reference(p4)
        inv_ours = ref_ours / our_phase_sq(p4)
        assert abs(inv_p2 - inv_ours) / abs(inv_p2) < 1e-14
        r_s0 = eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="scalar")
        r_s1 = eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="spin1")
        r_s2 = eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="spin2")
        r_gr = eval_4pt_oneloop_gravitational(p4, H1s, m_ir=6.0, M_pv=10.0, pv_order=5, species="gravity")
        a0, a1, a2, agr = r_s0["total_bare"], r_s1["total_bare"], r_s2["total_bare"], r_gr["total_bare"]
        species_rows.append(
            {
                "kinematics": kname,
                "s_t_u": list(mandelstam_stu(p4)),
                "continuum_ref_p2_invariant": [float(inv_p2.real), float(inv_p2.imag)],
                "continuum_ref_ours": [float(ref_ours.real), float(ref_ours.imag)],
                "ratio_spin1_over_scalar": [float((a1 / a0).real), float((a1 / a0).imag)],
                "ratio_spin2_over_scalar": [float((a2 / a0).real), float((a2 / a0).imag)],
                "ratio_gravity_over_scalar": [float((agr / a0).real), float((agr / a0).imag)],
                "err_spin1_vs_4": float(abs(a1 / a0 - 4.0)),
                "err_spin2_vs_10": float(abs(a2 / a0 - 10.0)),
                "err_gravity_vs_2": float(abs(agr / a0 - 2.0)),
                "identity_s2_minus_2s1_err": float(abs(agr - (a2 - 2.0 * a1)) / abs(agr)),
            }
        )

    p4_b = make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.31, -0.47, 0.22), boost=(0.18, -0.12, 0.21))
    H1_b = [cov_pol_tensor(p, +2) for p in p4_b]
    ref_p2_b, inv_p2_b = p2_all_plus_ref(p4_b)
    ref_b = continuum_all_plus_reference(p4_b)
    ph_sq_b = our_phase_sq(p4_b)
    assert abs(ref_b / ph_sq_b - inv_p2_b) / abs(inv_p2_b) < 1e-14
    assert abs(abs(ref_b) - abs(ref_p2_b)) / abs(ref_p2_b) < 1e-14

    cache_pppp_b = Gravitational4PtCache(p4_b, H1_b, species="gravity", build_ir_opp=True)
    r0_vanish_rows = []
    for m0 in (0.10, 0.03, 0.01):
        rm = cache_pppp_b.evaluate(m_ir=m0, M_pv=20.0, pv_order=5)
        r0_vanish_rows.append(
            {
                "m_ir": m0,
                "amp_total": [float(rm["total_bare"].real), float(rm["total_bare"].imag)],
                "rel_err_vs_cont": float(abs(rm["total_bare"] - ref_b) / abs(ref_b)),
            }
        )

    s_b, t_b, u_b = mandelstam_stu(p4_b)
    analytic_coeff_invM2 = analytic_all_plus_pv_O_invM2_coeff(s_b, t_b, u_b, pv_order=5)

    mpv_scan = []
    for M_pv in (10.0, 20.0, 40.0, 80.0):
        r_m = cache_pppp_b.evaluate(m_ir=0.002, M_pv=M_pv, pv_order=5)
        amp = r_m["total_bare"]
        rel_err = abs(amp - ref_b) / abs(ref_b)
        mpv_scan.append(
            {
                "M_pv": M_pv,
                "amp_gravitational": [float(amp.real), float(amp.imag)],
                "rel_err_vs_one_loop_all_plus": float(rel_err),
                "analytic_O_invM2_pred": float(analytic_coeff_invM2 / (M_pv**2)),
                "ratio_measured_over_analytic": float(rel_err / (analytic_coeff_invM2 / (M_pv**2))),
                "elapsed_seconds": r_m["elapsed_seconds"],
            }
        )

    return {
        "benchmark_ref_one_loop_all_plus": [float(ref_b.real), float(ref_b.imag)],
        "multi_kinematic_state_count_10_minus_8_eq_2": species_rows,
        "massless_r0_vanishing_scan": r0_vanish_rows,
        "analytic_5ghost_O_invM2_coeff": float(analytic_coeff_invM2),
        "M_pv_convergence_scan": mpv_scan,
        "pass_all": bool(
            all(r["err_spin2_vs_10"] < 1e-4 and r["err_spin1_vs_4"] < 1e-4 and r["err_gravity_vs_2"] < 1e-4 for r in species_rows)
            and mpv_scan[-1]["rel_err_vs_one_loop_all_plus"] < 1e-4
        ),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
    }


def run_part4_finite_rank_spectral() -> dict[str, Any]:
    """Part 4: Finite-rank 4D SO(4) spectral truncation comparing 3-ghost vs 5-ghost vs 6-ghost PV:
      - Sharp 4D ball |l_E| <= Lambda_spec (exact BDDK kernel + actual unshifted 4D gravity),
      - Full-range [0, inf) smooth super-Gaussian envelopes for BOTH p=8 (honest dr/(r Lambda^8)
        logarithmic plateau: ~1.50% at ratio 12, ~0.176% at ratio 16 for 6-ghost PV) AND p=12
        (removes the plateau, restoring ~0.294% at ratio 12 and ~0.0300% at ratio 16),
      - Exact double-scaling 6-ghost trajectory at Lambda_spec = 14.0 * M_max comparing Part 3's
        exact simplex-moment analytic O(s/M_PV^2) coefficient (~0.4720 / M_PV^2) against live
        6-ghost ++++ evaluation at M_PV in {10, 20, 40}, plus wrong-limit-order divergence.
    """
    t0 = time.monotonic()
    p4_b = make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.31, -0.47, 0.22), boost=(0.18, -0.12, 0.21))
    s_b, t_b, u_b = mandelstam_stu(p4_b)
    ref_b = continuum_all_plus_reference(p4_b)
    target_box = -(s_b**2 + t_b**2 + u_b**2) / 240.0
    H1_b = [cov_pol_tensor(p, +2) for p in p4_b]
    ops_b, p_cov_b, _ = build_4pt_background_jet(p4_b, H1_b)

    def _uv_shell_spectral_basis_count(N_4d: int, K_4d: int) -> int:
        # 4D hyperspherical harmonics on S^3: sum_{n=0}^{N_4d} (n+1)^2 = (N+1)(N+2)(2N+3)/6 = 506 for N_4D=10.
        d_ang = (N_4d + 1) * (N_4d + 2) * (2 * N_4d + 3) // 6
        return int(K_4d * d_ang)

    pv_specs = {R: pv_parameters(1.0, R, m_ir=0.0) for R in (3, 5, 6)}
    grid_rows = []
    for R_pv in (3, 5, 6):
        ratios = np.arange(1, R_pv + 1, dtype=np.float64)
        cs_unit = pv_specs[R_pv]["cs"]
        for M_pv in (10.0, 20.0, 40.0, 80.0):
            Ms = np.concatenate([[0.0], M_pv * ratios])
            M_max = float(Ms[-1])
            row_ratios = []
            for L_rat in (4.0, 6.0, 8.0, 12.0, 16.0):
                L_spec = L_rat * M_max
                bddk_tail = -3.0 * sum(
                    c * (M**8) * (3.0 * L_spec**2 + M * M) / ((L_spec**2 + M * M) ** 3)
                    for c, M in zip(cs_unit[1:], Ms[1:])
                ) / 6.0
                bddk_rel = abs(bddk_tail / target_box)

                grav_rel = None
                grav_smooth_p8_rel = None
                grav_smooth_p12_rel = None
                smooth_p8_panels = None
                smooth_p12_panels = None
                if M_pv == 20.0 or L_rat == 12.0:
                    gt = eval_4d_spectral_uv_tail(ops_b, p_cov_b, L_spec, Ms, cs_unit, envelope="sharp_ball", n_rad=18)
                    grav_rel = float(abs(gt["tail_ren"]) / abs(ref_b))
                if M_pv == 20.0 and L_rat in (6.0, 12.0, 16.0):
                    gs8 = eval_4d_spectral_uv_tail(
                        ops_b, p_cov_b, L_spec, Ms, cs_unit, envelope="smooth_supergauss", n_rad=20, supergauss_p=8
                    )
                    gs12 = eval_4d_spectral_uv_tail(
                        ops_b, p_cov_b, L_spec, Ms, cs_unit, envelope="smooth_supergauss", n_rad=20, supergauss_p=12
                    )
                    grav_smooth_p8_rel = float(abs(gs8["tail_ren"]) / abs(ref_b))
                    grav_smooth_p12_rel = float(abs(gs12["tail_ren"]) / abs(ref_b))
                    smooth_p8_panels = {
                        "r_0_to_Mmax_rel": float(gs8["panel_breakdown"]["r_0_to_Mmax_abs"] / abs(ref_b)),
                        "r_Mmax_to_halfLambda_rel": float(gs8["panel_breakdown"]["r_Mmax_to_halfLambda_abs"] / abs(ref_b)),
                        "r_halfLambda_to_inf_rel": float(gs8["panel_breakdown"]["r_halfLambda_to_inf_abs"] / abs(ref_b)),
                    }
                    smooth_p12_panels = {
                        "r_0_to_Mmax_rel": float(gs12["panel_breakdown"]["r_0_to_Mmax_abs"] / abs(ref_b)),
                        "r_Mmax_to_halfLambda_rel": float(gs12["panel_breakdown"]["r_Mmax_to_halfLambda_abs"] / abs(ref_b)),
                        "r_halfLambda_to_inf_rel": float(gs12["panel_breakdown"]["r_halfLambda_to_inf_abs"] / abs(ref_b)),
                    }
                K_4d = max(16, int(round(L_spec / 8.0)))
                row_ratios.append(
                    {
                        "Lambda_over_Mmax": L_rat,
                        "Lambda_over_Mpv": float(L_spec / M_pv),
                        "Lambda_spec": L_spec,
                        "N_4D": 10,
                        "K_4D": K_4d,
                        "uv_shell_spectral_basis_count_R": _uv_shell_spectral_basis_count(10, K_4d),
                        "bddk_boundary_rel_err": float(bddk_rel),
                        "grav_sharp_ball_rel_err": grav_rel,
                        "grav_smooth_p8_rel_err": grav_smooth_p8_rel,
                        "grav_smooth_p12_rel_err": grav_smooth_p12_rel,
                        "grav_smooth_p8_panel_rel": smooth_p8_panels,
                        "grav_smooth_p12_panel_rel": smooth_p12_panels,
                    }
                )
            grid_rows.append(
                {
                    "pv_order": R_pv,
                    "M_pv": M_pv,
                    "M_max": M_max,
                    "sum_c_ghosts": pv_specs[R_pv]["sum_c_ghosts"],
                    "moments_exact": pv_specs[R_pv]["moments_exact"],
                    "scan": row_ratios,
                }
            )

    # Wrong limit order: M_PV -> inf at fixed Lambda_spec = 40
    wrong_order_rows = []
    L_fixed = 40.0
    cs6 = pv_specs[6]["cs"]
    for M_pv in (5.0, 10.0, 20.0, 40.0, 80.0, 160.0):
        Ms6 = np.concatenate([[0.0], M_pv * np.arange(1, 7, dtype=np.float64)])
        bddk_in = 3.0 * sum(
            c * (M**8) * (
                1.0 / (6.0 * M**4) - (3.0 * L_fixed**2 + M * M) / (6.0 * (L_fixed**2 + M * M) ** 3)
            )
            for c, M in zip(cs6[1:], Ms6[1:])
        )
        gt = eval_4d_spectral_uv_tail(ops_b, p_cov_b, L_fixed, Ms6, cs6, envelope="sharp_ball", n_rad=18)
        wrong_order_rows.append(
            {
                "Lambda_spec_fixed": L_fixed,
                "M_pv": M_pv,
                "M_pv_over_Lambda": float(M_pv / L_fixed),
                "bddk_inside_rel_err": float(abs(bddk_in - target_box) / abs(target_box)),
                "grav_tail_rel_err": float(abs(gt["tail_ren"]) / abs(ref_b)),
            }
        )

    # Double-scaling trajectory for 6-ghost PV at Lambda_spec = 14.0 * M_max(M_PV), M_PV in {10, 20, 40}.
    # Uses exact Part 3 simplex-moment coefficient (~0.4720 / M_PV^2) verified against live 6-ghost ++++ evaluation.
    analytic_coeff_6g = analytic_all_plus_pv_O_invM2_coeff(s_b, t_b, u_b, pv_order=6)
    cache_pppp_6g = Gravitational4PtCache(p4_b, H1_b, species="gravity", build_ir_opp=True)
    double_scaling_rows = []
    ds_ratio = 14.0
    for M_pv in (10.0, 20.0, 40.0):
        Ms6 = np.concatenate([[0.0], M_pv * np.arange(1, 7, dtype=np.float64)])
        L_spec = ds_ratio * float(Ms6[-1])
        gt = eval_4d_spectral_uv_tail(ops_b, p_cov_b, L_spec, Ms6, cs6, envelope="sharp_ball", n_rad=18)
        amp6 = cache_pppp_6g.evaluate(m_ir=0.002, M_pv=M_pv, pv_order=6)["total_bare"]
        actual_6g_err = float(abs(amp6 - ref_b) / abs(ref_b))
        pv_err_analytic = float(analytic_coeff_6g / (M_pv**2))
        K_4d = int(round(L_spec / 8.0))
        double_scaling_rows.append(
            {
                "M_pv": M_pv,
                "Lambda_over_Mmax": ds_ratio,
                "Lambda_spec": float(L_spec),
                "uv_shell_spectral_basis_count_R": _uv_shell_spectral_basis_count(10, K_4d),
                "grav_boundary_rel_err": float(abs(gt["tail_ren"]) / abs(ref_b)),
                "pv_O_invM2_analytic": pv_err_analytic,
                "actual_6ghost_grav_rel_err": actual_6g_err,
                "ratio_actual_over_analytic": float(actual_6g_err / pv_err_analytic),
            }
        )

    g3_20_12 = next(
        s for r in grid_rows if r["pv_order"] == 3 and r["M_pv"] == 20.0 for s in r["scan"] if s["Lambda_over_Mmax"] == 12.0
    )
    g5_20_12 = next(
        s for r in grid_rows if r["pv_order"] == 5 and r["M_pv"] == 20.0 for s in r["scan"] if s["Lambda_over_Mmax"] == 12.0
    )
    g6_20_12 = next(
        s for r in grid_rows if r["pv_order"] == 6 and r["M_pv"] == 20.0 for s in r["scan"] if s["Lambda_over_Mmax"] == 12.0
    )
    g6_20_16 = next(
        s for r in grid_rows if r["pv_order"] == 6 and r["M_pv"] == 20.0 for s in r["scan"] if s["Lambda_over_Mmax"] == 16.0
    )

    return {
        "spectral_projection_definition": {
            "angular_basis": "4D hyperspherical harmonics Y_{n,l,m}(n_hat) on S^3, 0 <= n <= N_4D, dim=(N+1)(N+2)(2N+3)/6 = 506 for N_4D=10",
            "angular_exact_cubature": (
                "120-vertex 600-cell exact SO(4) spherical 11-design: exact on Feynman-shifted degree <= 11 "
                "polynomials and UV tails (<= 2.14e-10 vs refined S^3 at r=720), NOT an unshifted IR angular projector."
            ),
            "uv_shell_spectral_basis_count_R_note": (
                "uv_shell_spectral_basis_count_R = 506 * K_4D is the descriptive spectral basis count of the UV shell "
                "truncation (with K_4D = max(16, round(Lambda_spec / 8))), not an instantiated dense matrix projector."
            ),
            "radial_envelopes": [
                "sharp_ball: Theta(Lambda_spec - |l_E|)",
                "smooth_supergauss_p8: exp(-(|l_E|/Lambda_spec)^8) over full [0, inf) (exhibits dr/(r*Lambda^8) log plateau for 6-ghost PV)",
                "smooth_supergauss_p12: exp(-(|l_E|/Lambda_spec)^12) over full [0, inf) (eliminates log plateau and restores <0.3% smooth convergence at ratio 12)",
            ],
        },
        "pv_moment_identities": {str(R): pv_specs[R]["moments_exact"] for R in (3, 5, 6)},
        "grid_comparison": grid_rows,
        "summary_M20_L12": {
            "3ghost_bddk_rel_err": g3_20_12["bddk_boundary_rel_err"],
            "3ghost_grav_rel_err": g3_20_12["grav_sharp_ball_rel_err"],
            "5ghost_bddk_rel_err": g5_20_12["bddk_boundary_rel_err"],
            "5ghost_grav_rel_err": g5_20_12["grav_sharp_ball_rel_err"],
            "6ghost_bddk_rel_err": g6_20_12["bddk_boundary_rel_err"],
            "6ghost_grav_rel_err": g6_20_12["grav_sharp_ball_rel_err"],
            "6ghost_L16_grav_rel_err": g6_20_16["grav_sharp_ball_rel_err"],
            "6ghost_L12_smooth_p8_rel_err": g6_20_12["grav_smooth_p8_rel_err"],
            "6ghost_L16_smooth_p8_rel_err": g6_20_16["grav_smooth_p8_rel_err"],
            "6ghost_L12_smooth_p12_rel_err": g6_20_12["grav_smooth_p12_rel_err"],
            "6ghost_L16_smooth_p12_rel_err": g6_20_16["grav_smooth_p12_rel_err"],
            "reduction_factor_6ghost_vs_3ghost_bddk": float(g3_20_12["bddk_boundary_rel_err"] / g6_20_12["bddk_boundary_rel_err"]),
            "reduction_factor_6ghost_vs_3ghost_grav": float(g3_20_12["grav_sharp_ball_rel_err"] / g6_20_12["grav_sharp_ball_rel_err"]),
        },
        "wrong_limit_order_fixed_Lambda40": wrong_order_rows,
        "analytic_6ghost_O_invM2_coeff": float(analytic_coeff_6g),
        "double_scaling_6ghost_trajectory": double_scaling_rows,
        "pass_all": bool(
            abs(g3_20_12["bddk_boundary_rel_err"] - 313.75) / 313.75 < 0.01
            and g6_20_12["grav_sharp_ball_rel_err"] < 0.005
            and g6_20_16["grav_sharp_ball_rel_err"] < 5e-4
            and 0.013 < g6_20_12["grav_smooth_p8_rel_err"] < 0.017
            and 0.0015 < g6_20_16["grav_smooth_p8_rel_err"] < 0.0020
            and g6_20_12["grav_smooth_p12_rel_err"] < 0.005
            and g6_20_16["grav_smooth_p12_rel_err"] < 5e-4
            and all(0.95 <= r["ratio_actual_over_analytic"] <= 1.05 for r in double_scaling_rows)
            and wrong_order_rows[-1]["grav_tail_rel_err"] > 100.0
        ),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
    }


def run_part5_mhv_ir_and_eft() -> dict[str, Any]:
    """Part 5: Covariant 4D IR (M_0 = m_IR) resolution of --++ Weinberg Real & Imaginary IR logs,
    complete absence of CM Coulomb pinch & O(m_IR^2 Lambda^4) UV-IR mixing, exact massive-graviton
    optical theorem (<= 1e-10 with c_box(m^2)/c_box(0) polynomial), full continuum Dunbar-Norridge
    Eq. (5.8) real-part verification across 5 angles with zero fitted constant + scale invariance,
    extreme boost |beta| ~ 0.60 check, crossed t-channel, s-channel, and Donoghue small-angle EFT."""
    t0 = time.monotonic()
    E_b, th_b, ph_b = 1.2, math.pi / 3.0, 0.4
    p4_boost = make_4pt_kinematics(E_b, th_b, ph_b, euler=(0.31, -0.47, 0.22), boost=(0.18, -0.12, 0.21))
    p4_cm = make_4pt_kinematics(E_b, th_b, ph_b, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
    s_b, t_b, u_b = mandelstam_stu(p4_boost)
    tree_boost = klt_einstein_m4_mhv(p4_boost, (0, 1))
    tree_cm = klt_einstein_m4_mhv(p4_cm, (0, 1))
    H_boost = [cov_pol_tensor(p, h) for p, h in zip(p4_boost, (-2, -2, +2, +2))]
    H_cm = [cov_pol_tensor(p, h) for p, h in zip(p4_cm, (-2, -2, +2, +2))]

    # (A) m_IR scan in BOTH CM and Boosted frames + exact massive-graviton box polynomial dissection (Table 7.1)
    cache_cm = Gravitational4PtCache(p4_cm, H_cm, species="gravity", build_ir_opp=True)
    cache_bo = Gravitational4PtCache(p4_boost, H_boost, species="gravity", build_ir_opp=True)

    st_box = next(bf for bf in cache_cm.ir_boxes if abs(bf["A_inv"] - s_b) < 1e-6 and abs(bf["B_inv"] - t_b) < 1e-6)
    c0_st = complex(1j * st_box["weight"] * st_box["c_box_mp"][0] / tree_cm)
    c_poly_ratios = [
        float(np.real(complex(1j * st_box["weight"] * st_box["c_box_mp"][p] / tree_cm) / c0_st) * (s_b**p))
        for p in range(len(st_box["c_box_mp"]))
    ]
    exact_poly_expected = [1.0, -8.0, 20.0, -16.0, 2.0]
    poly_max_err = float(max(abs(a - b) for a, b in zip(c_poly_ratios, exact_poly_expected)))

    m_vals = [0.10, 0.05, 0.02, 0.01, 0.005]
    ir_rows = []
    max_cm_vs_boost = 0.0
    max_true_massive_optical_err = 0.0
    for m in m_vals:
        r_cm = cache_cm.evaluate(m_ir=m, M_pv=20.0, pv_order=5)
        rat_cm = r_cm["total_ren"] / tree_cm
        r_bo = cache_bo.evaluate(m_ir=m, M_pv=20.0, pv_order=5)
        rat_bo = r_bo["total_ren"] / tree_boost
        cm_bo_diff = float(abs(rat_cm - rat_bo) / abs(rat_cm))
        max_cm_vs_boost = max(max_cm_vs_boost, cm_bo_diff)
        dn = continuum_mhv_dunbar_norridge_nonanalytic(s_b, t_b, u_b, m_ir=m)
        im_ml_num_ref = dn["im_ratio_massless_num_massive_box"]
        im_true_opt_ref = dn["im_ratio_true_massive_graviton_optical"]
        im_ml_num_err = float(abs(rat_cm.imag - im_ml_num_ref) / abs(im_ml_num_ref))
        im_true_opt_err = float(abs(rat_cm.imag - im_true_opt_ref) / abs(im_true_opt_ref))
        max_true_massive_optical_err = max(max_true_massive_optical_err, im_true_opt_err)
        im_dn_err = float(abs(rat_cm.imag - dn["ratio_nonanalytic_total"].imag) / abs(dn["ratio_nonanalytic_total"].imag))

        M2 = m * m
        im_box_tot = 0.0
        for bf in cache_cm.ir_boxes:
            c_bM = sum(bf["c_box_mp"][p] * (M2**p) for p in range(len(bf["c_box_mp"])))
            im_box_tot += (bf["weight"] * 1j * INV16PI2 * c_bM * D0_scalar(bf["A_inv"], bf["B_inv"], m) / tree_cm).imag
        subtri_tri_bub_im_cancel = float(abs(rat_cm.imag - im_box_tot))

        ir_rows.append(
            {
                "m_ir": m,
                "cm_ren_over_tree": [float(rat_cm.real), float(rat_cm.imag)],
                "boost_ren_over_tree": [float(rat_bo.real), float(rat_bo.imag)],
                "cm_vs_boost_rel_diff": cm_bo_diff,
                "dn_nonanalytic_total": [float(dn["ratio_nonanalytic_total"].real), float(dn["ratio_nonanalytic_total"].imag)],
                "re_minus_dn_nonanalytic": float(rat_cm.real - dn["ratio_nonanalytic_total"].real),
                "massive_box_numerator_poly_factor": dn["massive_box_numerator_poly_factor"],
                "analytic_poly_shift_abs": float(abs(dn["massive_box_numerator_poly_factor"] - 1.0)),
                "im_massless_num_massive_box": im_ml_num_ref,
                "im_true_massive_graviton_optical": im_true_opt_ref,
                "im_rel_err_vs_massless_num_massive_box": im_ml_num_err,
                "im_rel_err_vs_true_massive_optical": im_true_opt_err,
                "subtri_tri_bub_im_cancellation_abs": subtri_tri_bub_im_cancel,
                "im_rel_err_vs_asymptotic_dn": im_dn_err,
            }
        )

    L_all = np.array([math.log(1.0 / (m * m)) for m in m_vals])
    m2L_all = np.array([(m * m) * math.log(1.0 / (m * m)) for m in m_vals])
    re_all = np.array([r["cm_ren_over_tree"][0] for r in ir_rows])
    im_all = np.array([r["cm_ren_over_tree"][1] for r in ir_rows])
    dn0 = continuum_mhv_dunbar_norridge_nonanalytic(s_b, t_b, u_b, m_ir=0.01)
    wein_re_ex = dn0["weinberg_re_slope_exact"]
    wein_im_ex = dn0["weinberg_im_slope_exact"]

    A_3p = np.column_stack([L_all, np.ones_like(L_all), m2L_all])
    sol_re_3p = np.linalg.lstsq(A_3p, re_all, rcond=None)[0]
    sol_im_3p = np.linalg.lstsq(A_3p, im_all, rcond=None)[0]
    A_sm_lin = np.column_stack([L_all[2:], np.ones(3)])
    sol_re_sm = np.linalg.lstsq(A_sm_lin, re_all[2:], rcond=None)[0]
    sol_im_sm = np.linalg.lstsq(A_sm_lin, im_all[2:], rcond=None)[0]
    A_sm_quad = np.column_stack([L_all[2:] ** 2, L_all[2:], np.ones(3)])
    sol_re_q = np.linalg.lstsq(A_sm_quad, re_all[2:], rcond=None)[0]
    sol_im_q = np.linalg.lstsq(A_sm_quad, im_all[2:], rcond=None)[0]

    weinberg_multi_angle = []
    cached_by_theta: dict[float, tuple[Gravitational4PtCache, list[np.ndarray], complex]] = {
        math.pi / 3.0: (cache_cm, p4_cm, tree_cm)
    }
    for th_a in (0.65, math.pi / 2.0):
        p4_a = make_4pt_kinematics(E_b, th_a, ph_b, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
        sa, ta, ua = mandelstam_stu(p4_a)
        tr_a = klt_einstein_m4_mhv(p4_a, (0, 1))
        Ha = [cov_pol_tensor(p, h) for p, h in zip(p4_a, (-2, -2, +2, +2))]
        c_a = Gravitational4PtCache(p4_a, Ha, species="gravity", build_ir_opp=True)
        cached_by_theta[th_a] = (c_a, p4_a, tr_a)
        r1 = c_a.evaluate(m_ir=0.01, M_pv=20.0, pv_order=5)["total_ren"] / tr_a
        r2 = c_a.evaluate(m_ir=0.004, M_pv=20.0, pv_order=5)["total_ren"] / tr_a
        dL = math.log(1.0 / 0.004**2) - math.log(1.0 / 0.01**2)
        sl_re = float((r2.real - r1.real) / dL)
        sl_im = float((r2.imag - r1.imag) / dL)
        dna = continuum_mhv_dunbar_norridge_nonanalytic(sa, ta, ua, m_ir=0.01)
        weinberg_multi_angle.append(
            {
                "theta": float(th_a),
                "s_t_u": [sa, ta, ua],
                "re_slope_measured": sl_re,
                "re_slope_exact": dna["weinberg_re_slope_exact"],
                "re_slope_rel_err": float(abs(sl_re - dna["weinberg_re_slope_exact"]) / abs(dna["weinberg_re_slope_exact"])),
                "im_slope_measured": sl_im,
                "im_slope_exact": dna["weinberg_im_slope_exact"],
                "im_slope_rel_err": float(abs(sl_im - dna["weinberg_im_slope_exact"]) / abs(dna["weinberg_im_slope_exact"])),
            }
        )

    # (A2) FULL CONTINUUM DUNBAR-NORRIDGE Eq. (5.8) REAL PART CHECK ACROSS 5 ANGLES (ZERO FITTED CONSTANT)
    dn_real_angles = [0.35, 0.55, 0.80, math.pi / 3.0, math.pi / 2.0]
    dn_real_rows = []
    for th_r in dn_real_angles:
        if th_r in cached_by_theta:
            c_r, p4_r, tr_r = cached_by_theta[th_r]
            sr, tr_v, ur = mandelstam_stu(p4_r)
            res_r = c_r.evaluate(m_ir=1e-4, M_pv=80.0, pv_order=5)
        else:
            p4_r = make_4pt_kinematics(E_b, th_r, ph_b, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
            sr, tr_v, ur = mandelstam_stu(p4_r)
            tr_r = klt_einstein_m4_mhv(p4_r, (0, 1))
            Hr = [cov_pol_tensor(p, h) for p, h in zip(p4_r, (-2, -2, +2, +2))]
            res_r = eval_4pt_oneloop_gravitational(p4_r, Hr, m_ir=1e-4, M_pv=80.0, pv_order=5)
        rat_r = res_r["total_ren"] / tr_r
        dn_r = continuum_mhv_dunbar_norridge_nonanalytic(sr, tr_v, ur, m_ir=1e-4)
        pref_r = dn_r["prefactor"]
        full_dn_real_ex = float(dn_r["ratio_full_dn_total"].real)
        rem_meas_over_s = float((rat_r.real - dn_r["ratio_nonanalytic_total"].real) / (pref_r * sr))
        rem_ex_over_s = float(dn_r["R_dn_rational"] / sr)
        dn_real_rows.append(
            {
                "theta": float(th_r),
                "x_tu_over_s2": float(tr_v * ur / (sr**2)),
                "measured_total_real": float(rat_r.real),
                "exact_full_dn_real_zero_free_const": full_dn_real_ex,
                "total_real_rel_err": float(abs(rat_r.real - full_dn_real_ex) / abs(full_dn_real_ex)),
                "rational_rem_measured_over_s": rem_meas_over_s,
                "rational_rem_exact_DN_over_s": rem_ex_over_s,
                "rational_rem_rel_err": float(abs(rem_meas_over_s - rem_ex_over_s) / abs(rem_ex_over_s)),
            }
        )

    p4_e24 = make_4pt_kinematics(2.4, math.pi / 2.0, ph_b, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
    s24, t24, u24 = mandelstam_stu(p4_e24)
    tr_e24 = klt_einstein_m4_mhv(p4_e24, (0, 1))
    H_e24 = [cov_pol_tensor(p, h) for p, h in zip(p4_e24, (-2, -2, +2, +2))]
    res_e24 = eval_4pt_oneloop_gravitational(p4_e24, H_e24, m_ir=1e-4, M_pv=80.0, pv_order=5)
    dn_e24 = continuum_mhv_dunbar_norridge_nonanalytic(s24, t24, u24, m_ir=1e-4)
    rem_e24_over_s = float(((res_e24["total_ren"] / tr_e24).real - dn_e24["ratio_nonanalytic_total"].real) / (dn_e24["prefactor"] * s24))
    rem_e12_over_s = dn_real_rows[-1]["rational_rem_measured_over_s"]
    scale_inv_rel_diff = float(abs(rem_e12_over_s - rem_e24_over_s) / abs(rem_e12_over_s))
    max_dn_full_real_err = float(max(r["total_real_rel_err"] for r in dn_real_rows))
    max_dn_rat_rem_err = float(max(r["rational_rem_rel_err"] for r in dn_real_rows))

    # (A3) EXTREME BOOST (|beta| = 0.6015, gamma = 1.2518) CM vs Boosted --++ CHECK
    bv_ext = (0.35, -0.32, 0.37)
    beta_mag = math.sqrt(sum(x * x for x in bv_ext))
    p4_ext = make_4pt_kinematics(E_b, th_b, ph_b, euler=(-0.41, 0.52, -0.28), boost=bv_ext)
    H_ext = [cov_pol_tensor(p, h) for p, h in zip(p4_ext, (-2, -2, +2, +2))]
    tr_ext = klt_einstein_m4_mhv(p4_ext, (0, 1))
    r_cm_01 = complex(*next(r["cm_ren_over_tree"] for r in ir_rows if abs(r["m_ir"] - 0.01) < 1e-12))
    r_ext_01 = eval_4pt_oneloop_gravitational(p4_ext, H_ext, m_ir=0.01, M_pv=20.0, pv_order=5)["total_ren"] / tr_ext
    extreme_boost_rel_diff = float(abs(r_cm_01 - r_ext_01) / abs(r_cm_01))

    # (B) Absence of O(m_IR^2 Lambda^4) UV-IR mixing
    ops_bo, p_cov_bo, _ = build_4pt_background_jet(p4_boost, H_boost)
    uv_ir_rows = []
    xg_u, wg_u = np.polynomial.legendre.leggauss(12)
    tu, wtu = 0.5 * (xg_u + 1.0), 0.5 * wg_u
    dm2 = 0.10**2 - 0.015**2
    shell_specs = [
        ("intermediate_below_Mpv", 4.0, 16.0, False),
        ("intermediate_below_Mpv", 4.0, 24.0, False),
        ("asymptotic_uv_above_Mmax", 200.0, 400.0, True),
        ("asymptotic_uv_above_Mmax", 400.0, 800.0, True),
    ]
    for regime, L_lo, L_hi, use_zc in shell_specs:
        lr = math.log(L_hi / L_lo)
        rs = L_lo * np.exp(lr * tu)
        w_r = (rs**4) * lr * wtu / (8.0 * math.pi**2)
        shell_vals = {}
        for mv in (0.10, 0.015):
            pv_m = pv_parameters(20.0, 5, m_ir=mv)
            acc = 0j
            for r_v, wr in zip(rs, w_r):
                avg_s3 = np.mean(
                    eval_unshifted_4d_grav_integrand_pv(
                        ops_bo, p_cov_bo, r_v * N120_COV, pv_m["Ms"], pv_m["cs"], use_zero_cancel=use_zc
                    )
                )
                acc += 1j * wr * avg_s3
            shell_vals[mv] = acc / tree_boost
        dRe = float((shell_vals[0.10] - shell_vals[0.015]).real)
        uv_ir_rows.append(
            {
                "regime": regime,
                "uv_shell": [L_lo, L_hi],
                "dRe_m0p10_minus_m0p015": dRe,
                "dRe_over_dm2": float(dRe / dm2),
                "dRe_over_dm2_Lambda4": float(dRe / (dm2 * L_hi**4)),
                "paper2_3d_adm_reference_shell_4_16": 0.0898 if (L_lo == 4.0 and L_hi == 16.0) else None,
            }
        )

    # (C) Crossed t-channel (-+-+) and s-channel (--++) Dunbar-Norridge EFT + small-angle Donoghue limit
    t_channel_angles = [0.50, 0.90, 1.35, 1.85, 2.35]
    t_ch_rows = []
    m_tc = 0.005
    for th_tc in t_channel_angles:
        p4_tc = make_4pt_kinematics(E_b, th_tc, ph_b, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
        s_tc, t_tc, u_tc = mandelstam_stu(p4_tc)
        tr_tc = klt_einstein_m4_mhv(p4_tc, (0, 2))
        H_tc = [cov_pol_tensor(p, h) for p, h in zip(p4_tc, (-2, +2, -2, +2))]
        r_tc = eval_4pt_oneloop_gravitational(p4_tc, H_tc, m_ir=m_tc, M_pv=20.0, pv_order=5)
        rat_tc = r_tc["total_ren"] / tr_tc
        dn_tc = continuum_mhv_dunbar_norridge_nonanalytic(u_tc, s_tc, t_tc, m_ir=m_tc)
        im_meas = float(rat_tc.imag)
        im_full_dn = float(dn_tc["ratio_nonanalytic_total"].imag)
        im_box_only = float((dn_tc["ratio_ir_only"] + dn_tc["ratio_box_only"]).imag)
        st_key = tuple(sorted((round(s_tc, 6), round(t_tc, 6))))
        c_box_st = complex(1j * r_tc["quad_cut_boxes"].get(st_key, 0j) / tr_tc)
        c_box_st_exact = 0.25 * s_tc * t_tc * (u_tc - dn_tc["A2_ln2_tu"])
        t_ch_rows.append(
            {
                "theta": th_tc,
                "s_over_abs_u": float(s_tc / abs(u_tc)),
                "im_measured": im_meas,
                "im_exact_full_dn": im_full_dn,
                "im_box_only": im_box_only,
                "rel_err_vs_full_dn": float(abs(im_meas - im_full_dn) / abs(im_full_dn)),
                "rel_err_vs_box_only": float(abs(im_meas - im_box_only) / abs(im_full_dn)),
                "A2_exact": dn_tc["A2_ln2_tu"],
                "A1_exact": dn_tc["A1_ln_tu"],
                "quad_cut_box_st_rel_err": float(abs(c_box_st - c_box_st_exact) / abs(c_box_st_exact)),
            }
        )

    s_ch_angles = [0.45, 0.70, math.pi / 3.0, math.pi / 2.0, 2.0 * math.pi / 3.0]
    s_ch_rows = []
    for th_s in s_ch_angles:
        if th_s in cached_by_theta:
            c_s, p4_s, tr_s = cached_by_theta[th_s]
            ss, ts, us = mandelstam_stu(p4_s)
            rs = c_s.evaluate(m_ir=0.005, M_pv=20.0, pv_order=5)
        else:
            p4_s = make_4pt_kinematics(E_b, th_s, ph_b, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
            ss, ts, us = mandelstam_stu(p4_s)
            tr_s = klt_einstein_m4_mhv(p4_s, (0, 1))
            Hs = [cov_pol_tensor(p, h) for p, h in zip(p4_s, (-2, -2, +2, +2))]
            rs = eval_4pt_oneloop_gravitational(p4_s, Hs, m_ir=0.005, M_pv=20.0, pv_order=5)
        rat_s = rs["total_ren"] / tr_s
        dn_s = continuum_mhv_dunbar_norridge_nonanalytic(ss, ts, us, m_ir=0.005)
        tu_key = tuple(sorted((round(ts, 6), round(us, 6))))
        c_box_tu = complex(1j * rs["quad_cut_boxes"].get(tu_key, 0j) / tr_s)
        c_box_tu_ex = 0.25 * ts * us * (ss - dn_s["A2_ln2_tu"])
        st_key = tuple(sorted((round(ss, 6), round(ts, 6))))
        c_box_st = complex(1j * rs["quad_cut_boxes"].get(st_key, 0j) / tr_s)
        deg_st = 2.0 if abs(ts - us) < 1e-6 else 1.0
        c_box_st_ex = deg_st * 0.25 * ss * ts * us
        s_ch_rows.append(
            {
                "theta": float(th_s),
                "s_t_u": [ss, ts, us],
                "ren_over_tree": [float(rat_s.real), float(rat_s.imag)],
                "dn_nonanalytic": [float(dn_s["ratio_nonanalytic_total"].real), float(dn_s["ratio_nonanalytic_total"].imag)],
                "im_rel_err_vs_dn": float(abs(rat_s.imag - dn_s["ratio_nonanalytic_total"].imag) / abs(dn_s["ratio_nonanalytic_total"].imag)),
                "re_minus_dn_nonanalytic": float(rat_s.real - dn_s["ratio_nonanalytic_total"].real),
                "quad_cut_tu_rel_err": float(abs(c_box_tu - c_box_tu_ex) / abs(c_box_tu_ex)),
                "quad_cut_st_rel_err": float(abs(c_box_st - c_box_st_ex) / abs(c_box_st_ex)),
            }
        )

    m_don = 0.001
    p4_don = make_4pt_kinematics(E_b, 2.92, ph_b, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
    sd, td, ud = mandelstam_stu(p4_don)
    tr_d = klt_einstein_m4_mhv(p4_don, (0, 1))
    Hd = [cov_pol_tensor(p, h) for p, h in zip(p4_don, (-2, -2, +2, +2))]
    rd = eval_4pt_oneloop_gravitational(p4_don, Hd, m_ir=m_don, M_pv=20.0, pv_order=5)
    tu_k_d = tuple(sorted((round(td, 6), round(ud, 6))))
    c_box_tu_d = complex(1j * rd["quad_cut_boxes"][tu_k_d] / tr_d)
    A2_extracted = sd - c_box_tu_d / (0.25 * td * ud)
    dn_d = continuum_mhv_dunbar_norridge_nonanalytic(sd, td, ud, m_ir=m_don)
    tr_d_tc = klt_einstein_m4_mhv(p4_don, (0, 2))
    Hd_tc = [cov_pol_tensor(p, h) for p, h in zip(p4_don, (-2, +2, -2, +2))]
    rd_tc = eval_4pt_oneloop_gravitational(p4_don, Hd_tc, m_ir=m_don, M_pv=20.0, pv_order=5)
    rat_d_tc = rd_tc["total_ren"] / tr_d_tc
    dn_d_tc = continuum_mhv_dunbar_norridge_nonanalytic(ud, sd, td, m_ir=m_don)
    im_nonbox_meas = float(rat_d_tc.imag - (dn_d_tc["ratio_ir_only"] + dn_d_tc["ratio_box_only"]).imag)
    A1_extracted_from_im = -(im_nonbox_meas / (dn_d_tc["prefactor"] * math.pi)) - 2.0 * dn_d_tc["A2_ln2_tu"] * math.log(sd / (-td))
    donoghue_A1_over_t_meas = float(-A1_extracted_from_im / td)
    donoghue_A2_over_t_meas = float(np.real(A2_extracted / td))
    donoghue_A2_rel_err = float(abs(donoghue_A2_over_t_meas - dn_d["A2_ln2_tu"] / td) / abs(dn_d["A2_ln2_tu"] / td))
    donoghue_A1_rel_err = float(abs(donoghue_A1_over_t_meas - (-dn_d_tc["A1_ln_tu"] / td)) / abs(dn_d_tc["A1_ln_tu"] / td))

    re_slope_3p_err = float(abs(sol_re_3p[0] - wein_re_ex) / abs(wein_re_ex))
    im_slope_3p_err = float(abs(sol_im_3p[0] - wein_im_ex) / abs(wein_im_ex))
    re_slope_sm_err = float(abs(sol_re_sm[0] - wein_re_ex) / abs(wein_re_ex))
    im_slope_sm_err = float(abs(sol_im_sm[0] - wein_im_ex) / abs(wein_im_ex))

    asymp_uv_rows = [r for r in uv_ir_rows if r["regime"] == "asymptotic_uv_above_Mmax"]
    inter_uv_rows = [r for r in uv_ir_rows if r["regime"] == "intermediate_below_Mpv"]

    return {
        "optical_massive_graviton_poly_check": {
            "formula": "c_box(m^2)/c_box(0) = 1 - 8(m^2/s) + 20(m^4/s^2) - 16(m^6/s^3) + 2(m^8/s^4)",
            "extracted_st_box_M2_poly_coeffs": c_poly_ratios,
            "exact_expected_poly_coeffs": exact_poly_expected,
            "poly_max_err": poly_max_err,
            "max_err_vs_true_massive_optical": float(max_true_massive_optical_err),
        },
        "m_ir_scan_cm_and_boost": ir_rows,
        "max_cm_vs_boost_rel_diff": float(max_cm_vs_boost),
        "extreme_boost_lorentz_check": {
            "m_ir": 0.01,
            "M_pv": 20.0,
            "pv_order": 5,
            "boost_vec": list(bv_ext),
            "beta_mag": float(beta_mag),
            "gamma": float(1.0 / math.sqrt(1.0 - beta_mag * beta_mag)),
            "cm_ratio": [float(r_cm_01.real), float(r_cm_01.imag)],
            "extreme_boost_ratio": [float(r_ext_01.real), float(r_ext_01.imag)],
            "rel_diff": extreme_boost_rel_diff,
        },
        "full_dunbar_norridge_real_part_check": {
            "m_ir": 1e-4,
            "M_pv": 80.0,
            "pv_order": 5,
            "zero_extra_fitted_constant": True,
            "rational_formula": "(t u / (180 s^5)) * (1682 (t^4 + u^4) + 5303 (t^3 u + t u^3) + 7422 t^2 u^2)",
            "angles": dn_real_rows,
            "max_total_real_rel_err": max_dn_full_real_err,
            "max_rational_rem_rel_err": max_dn_rat_rem_err,
            "scale_invariance_E1p2_vs_E2p4_th90": {
                "rem_over_s_E1p2": rem_e12_over_s,
                "rem_over_s_E2p4": rem_e24_over_s,
                "abs_diff": float(abs(rem_e12_over_s - rem_e24_over_s)),
                "rel_diff": scale_inv_rel_diff,
            },
        },
        "weinberg_benchmark_fits": {
            "weinberg_re_exact": float(wein_re_ex),
            "weinberg_im_exact": float(wein_im_ex),
            "re_slope_3param_fit": float(sol_re_3p[0]),
            "re_slope_3param_rel_err": re_slope_3p_err,
            "im_slope_3param_fit": float(sol_im_3p[0]),
            "im_slope_3param_rel_err": im_slope_3p_err,
            "re_slope_small_m_linear": float(sol_re_sm[0]),
            "re_slope_small_m_rel_err": re_slope_sm_err,
            "im_slope_small_m_linear": float(sol_im_sm[0]),
            "im_slope_small_m_rel_err": im_slope_sm_err,
            "re_quad_ln2_coeff_small_m": float(sol_re_q[0]),
            "im_quad_ln2_coeff_small_m": float(sol_im_q[0]),
        },
        "weinberg_multi_angle": weinberg_multi_angle,
        "uv_ir_mixing_shell_audit": uv_ir_rows,
        "crossed_t_channel_dunbar_norridge": t_ch_rows,
        "s_channel_dunbar_norridge": s_ch_rows,
        "donoghue_small_angle_extraction": {
            "theta": 2.92,
            "m_ir": m_don,
            "abs_t_over_s": float(abs(td) / sd),
            "A2_over_t_measured": donoghue_A2_over_t_meas,
            "A2_over_t_exact_at_angle": float(dn_d["A2_ln2_tu"] / td),
            "A2_over_t_donoghue_limit": -4.0,
            "A1_over_t_measured": donoghue_A1_over_t_meas,
            "A1_over_t_exact_at_angle": float(-dn_d_tc["A1_ln_tu"] / td),
            "A1_over_t_donoghue_limit": -87.0 / 10.0,
            "A2_rel_err_vs_exact": donoghue_A2_rel_err,
            "A1_rel_err_vs_exact": donoghue_A1_rel_err,
        },
        "pass_all": bool(
            poly_max_err < 1e-12
            and max_true_massive_optical_err <= 1e-10
            and max_cm_vs_boost < 1e-10
            and extreme_boost_rel_diff < 1e-10
            and max_dn_full_real_err <= 5e-6
            and scale_inv_rel_diff < 5e-6
            and re_slope_3p_err < 0.01
            and im_slope_3p_err < 0.01
            and all(r["re_slope_rel_err"] < 0.01 and r["im_slope_rel_err"] < 0.01 for r in weinberg_multi_angle)
            and all(abs(r["dRe_m0p10_minus_m0p015"]) < 0.01 for r in inter_uv_rows)
            and all(abs(r["dRe_m0p10_minus_m0p015"]) < 1e-6 for r in asymp_uv_rows)
            and abs(asymp_uv_rows[1]["dRe_m0p10_minus_m0p015"]) < 0.05 * abs(asymp_uv_rows[0]["dRe_m0p10_minus_m0p015"])
            and all(r["rel_err_vs_full_dn"] < 0.01 for r in t_ch_rows)
            and all(
                r["im_rel_err_vs_dn"] < 0.01 and r["quad_cut_tu_rel_err"] < 1e-10 and r["quad_cut_st_rel_err"] < 1e-10
                for r in s_ch_rows
            )
            and donoghue_A2_rel_err < 1e-8
            and donoghue_A1_rel_err < 0.01
        ),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
    }


def run_part6_adversarial_tampers() -> dict[str, Any]:
    """Part 6: 6 decisive negative controls (T1-T5 internal structural tampers of the 4D
    covariant background-field engine; T6 side-by-side Paper II v0.3 3D ADM baseline
    reproduction control)."""
    t0 = time.monotonic()
    p4_b = make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.31, -0.47, 0.22), boost=(0.18, -0.12, 0.21))
    s_b, t_b, u_b = mandelstam_stu(p4_b)
    ref_pppp = continuum_all_plus_reference(p4_b)
    tree_mmpp = klt_einstein_m4_mhv(p4_b, (0, 1))
    H_pppp = [cov_pol_tensor(p, +2) for p in p4_b]
    H_mmpp = [cov_pol_tensor(p, h) for p, h in zip(p4_b, (-2, -2, +2, +2))]

    k_off = np.array([0.7, 1.3, -0.9, 0.5])
    k_cov = ETA @ k_off
    xi_w = np.array([0.4, -0.7, 1.1, 0.3], dtype=np.complex128)
    H_diff = np.outer(k_cov, xi_w) + np.outer(xi_w, k_cov)
    r_2pt_ref = eval_1pt_and_2pt_self_energy(k_off, B10[0], B10[5], M_pv=10.0, pv_order=5, m_ir=0.05)["iG2_ren"]

    # T1: Drop spin-1 Faddeev-Popov ghost Delta^{(1)} (strict apples-to-apples crossed -+-+ ratios!)
    f_t1 = OperatorTamperFlags(drop_ghost=True)
    t1_ward = eval_1pt_and_2pt_self_energy(k_off, H_diff, B10[5], M_pv=10.0, pv_order=5, m_ir=0.05, flags=f_t1)["iG2_ren"]
    t1_2pt_off = eval_1pt_and_2pt_self_energy(k_off, B10[0], B10[5], M_pv=10.0, pv_order=5, m_ir=0.05, flags=f_t1)["iG2_ren"]
    t1_pppp = eval_4pt_oneloop_gravitational(p4_b, H_pppp, m_ir=0.005, M_pv=20.0, pv_order=5, flags=f_t1)["total_bare"]

    p4_t1 = make_4pt_kinematics(1.2, 1.35, phi=0.4, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
    s1_t, t1_t, u1_t = mandelstam_stu(p4_t1)
    tr_t1 = klt_einstein_m4_mhv(p4_t1, (0, 2))
    H_t1 = [cov_pol_tensor(p, h) for p, h in zip(p4_t1, (-2, +2, -2, +2))]
    c_t1_clean = Gravitational4PtCache(p4_t1, H_t1, species="gravity", build_ir_opp=True)
    c_t1_noghost = Gravitational4PtCache(p4_t1, H_t1, flags=f_t1, species="gravity", build_ir_opp=True)

    t1_apples_rows = []
    for m_ir_t1, M_pv_t1 in ((0.01, 15.0), (0.005, 20.0)):
        r_cl = c_t1_clean.evaluate(m_ir=m_ir_t1, M_pv=M_pv_t1, pv_order=5)["total_ren"] / tr_t1
        r_ng = c_t1_noghost.evaluate(m_ir=m_ir_t1, M_pv=M_pv_t1, pv_order=5)["total_ren"] / tr_t1
        dn_t1 = continuum_mhv_dunbar_norridge_nonanalytic(u1_t, s1_t, t1_t, m_ir=m_ir_t1)
        im_full = float(dn_t1["ratio_nonanalytic_total"].imag)
        im_nb = float(im_full - (dn_t1["ratio_ir_only"] + dn_t1["ratio_box_only"]).imag)
        e_cl_full = float(abs(r_cl.imag - im_full) / abs(im_full))
        e_ng_full = float(abs(r_ng.imag - im_full) / abs(im_full))
        e_cl_nb = float(abs(r_cl.imag - im_full) / abs(im_nb))
        e_ng_nb = float(abs(r_ng.imag - im_full) / abs(im_nb))
        t1_apples_rows.append(
            {
                "m_ir": m_ir_t1,
                "M_pv": M_pv_t1,
                "clean_err_vs_im_full": e_cl_full,
                "noghost_err_vs_im_full": e_ng_full,
                "clean_err_vs_im_nb": e_cl_nb,
                "noghost_err_vs_im_nb": e_ng_nb,
                "apples_to_apples_degradation_factor": float(e_ng_full / e_cl_full),
            }
        )

    t1_2pt_rel_err = float(abs(t1_2pt_off - r_2pt_ref) / abs(r_2pt_ref))
    t1_pppp_rel_err = float(abs(t1_pppp - ref_pppp) / abs(ref_pppp))
    deg_01 = t1_apples_rows[0]["apples_to_apples_degradation_factor"]
    deg_005 = t1_apples_rows[1]["apples_to_apples_degradation_factor"]
    dn_05 = continuum_mhv_dunbar_norridge_nonanalytic(s_b, t_b, u_b, m_ir=0.05)
    T1 = {
        "name": "T1_drop_spin1_ghost",
        "control_type": "internal_engine_flag_tamper",
        "pppp_rel_err_vs_cont": t1_pppp_rel_err,
        "offshell_2pt_self_energy_rel_err": t1_2pt_rel_err,
        "a1_newton_coeff_without_ghost": "-13/3 (vs exact -23/3; 43.5% error)",
        "a2_R2_thooft_veltman_without_ghost": "7/24 (vs exact 1/120; 3400% error)",
        "crossed_t_ch_apples_to_apples": t1_apples_rows,
        "crossed_t_ch_degradation_m0p01_M15": float(deg_01),
        "crossed_t_ch_degradation_m0p005_M20": float(deg_005),
        "ward_2pt_background_rel": float(abs(t1_ward) / abs(r_2pt_ref)),
        "note": (
            "Background-field Delta^{(2)}[bar_g] is individually background-diff-invariant (ward_2pt_background_rel ~ 1e-12), "
            "but dropping the spin-1 Faddeev-Popov ghost breaks the physical state count (++++) by 400.6% (10 vs 2 states), "
            "corrupts the off-shell 2-pt self-energy by 48.8% (R^2 UV beta jumps 3400%), and degrades the crossed -+-+ "
            f"unitarity cut apples-to-apples by {deg_01:.1f}x at (m_IR=0.01, M_PV=15) and {deg_005:.1f}x at (m_IR=0.005, M_PV=20)."
        ),
        "fails_decisively": bool(
            t1_pppp_rel_err > 3.0
            and t1_2pt_rel_err > 0.30
            and deg_01 > 25.0
            and deg_005 > 90.0
        ),
    }

    # T2: Drop H^{(2)} 1PR background completion
    f_t2 = OperatorTamperFlags(drop_H2=True)
    p1_cov = ETA @ p4_b[0]
    xi_4 = np.array([0.0, 0.3, -0.5, 0.4], dtype=np.complex128)
    xi_4 = xi_4 - (complex(xi_4 @ p4_b[0]) / complex(p4_b[1] @ p4_b[0])) * (ETA @ p4_b[1])
    H_pd1 = np.outer(p1_cov, xi_4) + np.outer(xi_4, p1_cov)
    t2_ward4 = eval_4pt_oneloop_gravitational(p4_b, [H_pd1, H_mmpp[1], H_mmpp[2], H_mmpp[3]], m_ir=0.05, M_pv=15.0, pv_order=5, flags=f_t2)["total_bare"]
    t2_pppp = eval_4pt_oneloop_gravitational(p4_b, H_pppp, m_ir=0.005, M_pv=20.0, pv_order=5, flags=f_t2)["total_bare"]
    T2 = {
        "name": "T2_drop_H2_1pr_completion",
        "control_type": "internal_engine_flag_tamper",
        "ward_4pt_abs_violation": float(abs(t2_ward4)),
        "pppp_rel_err_vs_cont": float(abs(t2_pppp - ref_pppp) / abs(ref_pppp)),
        "fails_decisively": bool(abs(t2_ward4) > 0.1 and abs(t2_pppp - ref_pppp) / abs(ref_pppp) > 1.0),
    }

    # T3: Drop spin-2 Riemann endomorphism -2 R_{mu rho nu sigma}
    f_t3 = OperatorTamperFlags(drop_riemann_endo=True)
    t3_mmpp_res = eval_4pt_oneloop_gravitational(p4_b, H_mmpp, m_ir=0.05, M_pv=15.0, pv_order=5, flags=f_t3)
    t3_mmpp = t3_mmpp_res["total_ren"] / tree_mmpp
    tu_k = tuple(sorted((round(t_b, 6), round(u_b, 6))))
    c_tu_t3 = complex(1j * t3_mmpp_res["quad_cut_boxes"][tu_k] / tree_mmpp)
    c_tu_ex = 0.25 * t_b * u_b * (s_b - dn_05["A2_ln2_tu"])
    t3_pppp = eval_4pt_oneloop_gravitational(p4_b, H_pppp, m_ir=0.005, M_pv=20.0, pv_order=5, flags=f_t3)["total_bare"]
    im_opt_05 = dn_05["im_ratio_true_massive_graviton_optical"]
    T3 = {
        "name": "T3_drop_spin2_riemann_endomorphism",
        "control_type": "internal_engine_flag_tamper",
        "mmpp_im_measured": float(t3_mmpp.imag),
        "mmpp_im_rel_err_vs_true_massive_optical": float(abs(t3_mmpp.imag - im_opt_05) / abs(im_opt_05)),
        "mmpp_quad_cut_tu_rel_err": float(abs(c_tu_t3 - c_tu_ex) / abs(c_tu_ex)),
        "pppp_rel_err_vs_cont": float(abs(t3_pppp - ref_pppp) / abs(ref_pppp)),
        "fails_decisively": bool(abs(c_tu_t3 - c_tu_ex) / abs(c_tu_ex) > 0.5 and abs(t3_mmpp.imag - im_opt_05) / abs(im_opt_05) > 0.5),
    }

    # T4: Drop delta_Lambda_cc counterterm
    f_t4 = OperatorTamperFlags(drop_dlam_cc=True)
    t4_k0 = eval_1pt_and_2pt_self_energy(np.zeros(4), B10[0], B10[0], M_pv=10.0, pv_order=5, m_ir=0.05, flags=f_t4)
    t4_ward = eval_1pt_and_2pt_self_energy(k_off, H_diff, B10[5], M_pv=10.0, pv_order=5, m_ir=0.05, flags=f_t4)["iG2_ren"]
    T4 = {
        "name": "T4_drop_delta_Lambda_cc",
        "control_type": "internal_engine_flag_tamper",
        "tadpole_1pt_abs": float(abs(t4_k0["iG1_ren"])),
        "mass_shift_Pi_k0_abs": float(abs(t4_k0["iG2_ren"])),
        "ward_2pt_rel_violation": float(abs(t4_ward) / abs(r_2pt_ref)),
        "fails_decisively": bool(abs(t4_k0["iG1_ren"]) > 10.0 and abs(t4_k0["iG2_ren"]) > 10.0 and abs(t4_ward) / abs(r_2pt_ref) > 1.0),
    }

    # T5: Revert to 3-ghost PV at fixed Lambda_spec / M_max = 12 (M_PV = 20)
    pv3 = pv_parameters(20.0, 3, m_ir=0.0)
    L_t5 = 12.0 * pv3["M_max"]
    ops_p, p_cov_p, _ = build_4pt_background_jet(p4_b, H_pppp)
    t5_gt = eval_4d_spectral_uv_tail(ops_p, p_cov_p, L_t5, pv3["Ms"], pv3["cs"], envelope="sharp_ball", n_rad=18)
    target_box = -(s_b**2 + t_b**2 + u_b**2) / 240.0
    t5_bddk = -3.0 * sum(
        c * (M**8) * (3.0 * L_t5**2 + M * M) / ((L_t5**2 + M * M) ** 3) for c, M in zip(pv3["cs"][1:], pv3["Ms"][1:])
    ) / 6.0
    T5 = {
        "name": "T5_revert_3ghost_pv_finite_Lambda12",
        "control_type": "internal_engine_pv_order_tamper",
        "Lambda_spec": float(L_t5),
        "bddk_boundary_rel_err": float(abs(t5_bddk / target_box)),
        "grav_boundary_rel_err": float(abs(t5_gt["tail_ren"]) / abs(ref_pppp)),
        "note": "In addition to the 31,375% BDDK and 24,079x grav UV tail blow-ups, Part 2 proves 3-ghost PV breaks finite-rank P_R symmetries by 9%-371%.",
        "fails_decisively": bool(abs(t5_bddk / target_box) > 100.0 and abs(t5_gt["tail_ren"]) / abs(ref_pppp) > 1000.0),
    }

    # T6: Side-by-side Paper II v0.3 3D ADM baseline reproduction control (invokes origin/main ADMOneLoop4PtEvaluator)
    mod_adm = _load_origin_main_module("paper2/verification/unified_20261129/oneloop_4pt_amplitude.py", "_p2_adm_t6")
    import torch

    p4_cm = make_4pt_kinematics(1.2, math.pi / 3.0, phi=0.4, euler=(0.0, 0.0, 0.0), boost=(0.0, 0.0, 0.0))
    tree_cm = klt_einstein_m4_mhv(p4_cm, (0, 1))
    k1_vec = np.real(p4_cm[0][1:])
    q_center = -k1_vec
    zg, wz = np.polynomial.legendre.leggauss(8)
    phis = (np.arange(16) + 0.5) * (2.0 * math.pi / 16)
    Z, PH = np.meshgrid(zg, phis, indexing="ij")
    W_ang = np.broadcast_to(wz[:, None] * (2.0 * math.pi / 16), Z.shape).reshape(-1)
    ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
    n_hat = np.stack([(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1)
    xr, wr = np.polynomial.legendre.leggauss(18)
    tr, wtr = 0.5 * (xr + 1.0), 0.5 * wr

    t6_scan = []
    for mv in (0.06, 0.03, 0.015):
        lr = math.log(0.30 / 1e-4)
        rn = 1e-4 * np.exp(lr * tr)
        dr = rn * lr * wtr
        w3d = (dr[None, :] * (rn[None, :] ** 2) * W_ang[:, None] / ((2.0 * math.pi) ** 3)).reshape(-1)
        l_pts = (q_center[None, None, :] + rn[None, :, None] * n_hat[:, None, :]).reshape(-1, 3)
        ev_adm = mod_adm.ADMOneLoop4PtEvaluator(p4_cm, (-2, -2, +2, +2), m_ir=mv, device="cpu")
        with torch.no_grad():
            out = ev_adm.eval_integrand_batch(torch.tensor(l_pts, dtype=torch.float64), reg_type="modal_ball", cutoff=8.0, eps=0.0)
        re_corner = float(np.real(complex((torch.tensor(w3d, dtype=torch.complex128) * out["total_h3_h4"]).sum().item()) / tree_cm))
        t6_scan.append({"m_ir": mv, "cm_3d_yukawa_corner_Re": re_corner, "m_ir_times_Re": float(mv * re_corner)})

    inv_m = np.array([1.0 / r["m_ir"] for r in t6_scan])
    re_c = np.array([r["cm_3d_yukawa_corner_Re"] for r in t6_scan])
    c_pinch = float(np.linalg.lstsq(np.column_stack([inv_m, np.ones_like(inv_m)]), re_c, rcond=None)[0][0])
    T6 = {
        "name": "T6_3d_yukawa_cm_pinch_recreation",
        "control_type": "side_by_side_paper2_v03_3d_adm_baseline_reproduction",
        "scope_note": (
            "Side-by-side Paper II v0.3 3D ADM baseline reproduction control invoking origin/main "
            "oneloop_4pt_amplitude.py (ADMOneLoop4PtEvaluator), not an internal flag of the 4D covariant "
            "background-field engine. Reproduces the single-corner (-k1) CM double Coulomb-gauge pinch "
            "(+0.001594/m_IR, projecting 4x = +0.00638/m_IR vs v0.3's 4-corner +0.00668/m_IR)."
        ),
        "cm_corner_scan": t6_scan,
        "fitted_single_corner_1_over_mIR_coeff": c_pinch,
        "projected_4corner_1_over_mIR_coeff": float(4.0 * c_pinch),
        "paper2_v03_full_4corner_reference": 0.00668,
        "jump_m0p06_to_m0p015": float(t6_scan[-1]["cm_3d_yukawa_corner_Re"] - t6_scan[0]["cm_3d_yukawa_corner_Re"]),
        "fails_decisively": bool(c_pinch > 0.001 and (t6_scan[-1]["cm_3d_yukawa_corner_Re"] - t6_scan[0]["cm_3d_yukawa_corner_Re"]) > 0.05),
    }

    tampers = [T1, T2, T3, T4, T5, T6]
    return {
        "tampers": tampers,
        "all_6_tampers_failed_decisively": all(t["fails_decisively"] for t in tampers),
        "elapsed_seconds": round(time.monotonic() - t0, 4),
    }


def run_all_parts(out_json_path: Path | None = None) -> dict[str, Any]:
    t0 = time.monotonic()
    print("[Part 1/6] Running exact SymPy operators & 5-helicity tree equivalence vs ADM + Bondi-Sachs...", flush=True)
    p1 = run_part1_operators_and_tree_equivalence()
    print(f"  Part 1 PASS={p1['pass_all']} ({p1['elapsed_seconds']}s) | max_err ADM={p1['max_tree_err_vs_adm']:.2e}, BS={p1['max_tree_err_vs_bondi_sachs']:.2e}", flush=True)

    print("[Part 2/6] Running continuum PV (Lambda=inf) symmetries, finite-rank P_R residuals & 600-cell scope audit...", flush=True)
    p2 = run_part2_symmetries_and_ward()
    c2 = p2["continuum_pv_Lambda_inf"]
    f2_6_12 = next(r for r in p2["finite_rank_PR_radial_truncation"]["rows"] if r["pv_order"] == 6 and r["Lambda_over_Mmax"] == 12.0)
    print(
        f"  Part 2 PASS={p2['pass_all']} ({p2['elapsed_seconds']}s) | Cont Pi(0)={c2['graviton_mass_shift_Pi_k0_ren_max']:.2e}, "
        f"Ward4={c2['ward_4pt_onshell_rel']:.2e}, ExtBoost={c2['extreme_boost_amplitude_rel_diff']:.2e} | "
        f"P_R(6g,12) Ward4={f2_6_12['Ward_4pt_PR_rel']:.2e}",
        flush=True,
    )

    print("[Part 3/6] Running non-circular ++++ gravitational derivation (Delta^(2) - 2 Delta^(1))...", flush=True)
    p3 = run_part3_noncircular_all_plus()
    print(f"  Part 3 PASS={p3['pass_all']} ({p3['elapsed_seconds']}s) | M_PV=80 rel_err={p3['M_pv_convergence_scan'][-1]['rel_err_vs_one_loop_all_plus']:.2e}", flush=True)

    print("[Part 4/6] Running finite-rank 4D SO(4) spectral truncation (sharp, p=8 & p=12 smooth, 6g double-scaling)...", flush=True)
    p4 = run_part4_finite_rank_spectral()
    s4 = p4["summary_M20_L12"]
    print(
        f"  Part 4 PASS={p4['pass_all']} ({p4['elapsed_seconds']}s) | 6g sharp={s4['6ghost_grav_rel_err']:.2e}, "
        f"p8={s4['6ghost_L12_smooth_p8_rel_err']:.2e}, p12={s4['6ghost_L12_smooth_p12_rel_err']:.2e}",
        flush=True,
    )

    print("[Part 5/6] Running covariant 4D IR --++ massive optical, full DN Eq.(5.8) Re, Weinberg, UV-IR & EFT...", flush=True)
    p5 = run_part5_mhv_ir_and_eft()
    w5 = p5["weinberg_benchmark_fits"]
    dn5 = p5["full_dunbar_norridge_real_part_check"]
    opt5 = p5["optical_massive_graviton_poly_check"]
    print(
        f"  Part 5 PASS={p5['pass_all']} ({p5['elapsed_seconds']}s) | TrueMassOpt={opt5['max_err_vs_true_massive_optical']:.2e}, "
        f"FullDN_Re={dn5['max_total_real_rel_err']:.2e}, ReSlope={w5['re_slope_3param_rel_err']:.3e}",
        flush=True,
    )

    print("[Part 6/6] Running 6 negative controls (T1-T5 engine tampers + T6 v0.3 3D ADM baseline control)...", flush=True)
    p6 = run_part6_adversarial_tampers()
    print(f"  Part 6 ALL_FAIL_DECISIVELY={p6['all_6_tampers_failed_decisively']} ({p6['elapsed_seconds']}s)", flush=True)

    results = {
        "meta": {
            "title": "Curated Covariant Background-Field Higher-Order Pauli-Villars + Finite-Rank 4D Spectral 1-Loop Regulator (Paper II v0.4)",
            "origin_main_commit": _get_origin_main_commit(),
            "compute_backend": "local_cpu_only",
            "gpu_or_modal_launched": False,
            "paper1_paper2_regulator_distinction": PAPER1_PAPER2_REGULATOR_DISTINCTION,
            "curated_redteam_fixes_applied": [
                "Fix 1 (C11): Portable dynamic discover_repo_root() and dead legacy function removal",
                "Fix 2 (C6): Full-range [0, inf) 3-panel smooth_supergauss reporting both p=8 and p=12",
                "Fix 3 (C3/C7): Separate continuum PV (Lambda_spec=inf) vs finite-rank P_R symmetry residuals, N_4D=10 scope audit, UV-shell basis count label",
                "Fix 4 (C7): Exact Part 3 simplex-moment 6-ghost O(s/M_PV^2) coefficient verified live + aligned 14*M_max ratio",
                "Fix 5 (C8/C9): Exact massive-graviton box polynomial in Table 7.1, full DN Eq.(5.8) real part + scale invariance, extreme boost |beta|~0.60",
                "Fix 6 (C10): Apples-to-apples T1 crossed -+-+ ratios (~31.7x / ~107.3x) and explicit T6 v0.3 3D ADM baseline reproduction label",
                "Fix 7: Verbatim epistemic boundary & zero-circularity AST guarantee",
            ],
            "total_wall_seconds": round(time.monotonic() - t0, 4),
        },
        "part1_operators_and_tree": p1,
        "part2_symmetries_and_ward": p2,
        "part3_noncircular_all_plus": p3,
        "part4_finite_rank_spectral": p4,
        "part5_mhv_ir_and_eft": p5,
        "part6_adversarial_tampers": p6,
        "overall_pass": bool(
            p1["pass_all"]
            and p2["pass_all"]
            and p3["pass_all"]
            and p4["pass_all"]
            and p5["pass_all"]
            and p6["all_6_tampers_failed_decisively"]
        ),
    }
    if out_json_path is not None:
        out_json_path.parent.mkdir(parents=True, exist_ok=True)
        out_json_path.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    return results


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Curated covariant background-field higher-order PV + finite-rank 4D spectral 1-loop engine (Paper II v0.4)."
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT_JSON)
    args = parser.parse_args()
    res = run_all_parts(args.output)
    print(f"\nOVERALL_PASS = {res['overall_pass']} | wall = {res['meta']['total_wall_seconds']}s | wrote {args.output}")
    if not res["overall_pass"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
