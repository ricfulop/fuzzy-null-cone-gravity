#!/usr/bin/env python3
"""Module 3b: Exact N=2 SU(2) 12D->3D quadrature, det(M)=0 Stokes/pole audit, and 3D Lefschetz thimble flows."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import torch

REPO_ROOT = Path(__file__).resolve().parents[2]
WAVE9_DIR = REPO_ROOT / "exploratory" / "wave9_wall2_fermionic_worldline_clm"
WAVE9_CAL_JSON = WAVE9_DIR / "wave9_wall2_calibration_results.json"
OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "module3b_results.json"

sys.path.insert(0, str(WAVE9_DIR))
import wave9_wall2_clm_sweep as w9  # noqa: E402


def contour_params(eps: float, contour: str = "nt") -> Tuple[complex, complex, complex]:
    """Return (c0, ph_s, ph_t) matching Wave 9 conventions."""
    ph_s = 1j * np.exp(-1j * eps)
    ph_t = -1j * np.exp(1j * eps)
    c0 = (1j * np.exp(1j * eps)) if contour == "nt" else (-1.0 + 0j)
    return c0, ph_s, ph_t


def exact_y_integrated_terms_np(
    s1: np.ndarray,
    s2: np.ndarray,
    s3: np.ndarray,
    eps: float,
    mf: float,
    contour: str = "nt",
    g: float = 1.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Closed-form Gaussian X_0 integral over det(M_F(y, s)) for SU(2) in D=4."""
    c0, ph_s, ph_t = contour_params(eps, contour)
    mf_eff = (mf + 0j) if contour == "nt" else (-1j * mf)

    w1 = 1.0 + 4.0 * g * g * ph_t * (s2 * s2 + s3 * s3)
    w2 = 1.0 + 4.0 * g * g * ph_t * (s1 * s1 + s3 * s3)
    w3 = 1.0 + 4.0 * g * g * ph_t * (s1 * s1 + s2 * s2)
    inv1, inv2, inv3 = 1.0 / w1, 1.0 / w2, 1.0 / w3
    W1 = inv1 + inv2 + inv3
    W2 = inv1 * inv1 + inv2 * inv2 + inv3 * inv3
    W3 = inv1**3 + inv2**3 + inv3**3

    S2 = s1 * s1 + s2 * s2 + s3 * s3
    sb_s = 0.5 * S2 + 2.0 * g * g * ph_s * (s1 * s1 * s2 * s2 + s2 * s2 * s3 * s3 + s1 * s1 * s3 * s3)
    # Product of individual square roots prevents branch-cut jumps across -pi
    zy = ((2.0 * np.pi) ** 1.5) / (np.sqrt(w1) * np.sqrt(w2) * np.sqrt(w3))

    gs1, gs2, gs3 = g * s1, g * s2, g * s3
    gS2 = gs1 * gs1 + gs2 * gs2 + gs3 * gs3
    gc0 = g * c0
    q_coef = -4.0 * (gc0**4) * (mf_eff**2)
    E_U2 = W1 * W1 + 2.0 * W2
    E_U4_shift = 4.0 * W1 * W2 + 8.0 * W3

    e_det_sum = np.zeros_like(s1, dtype=np.complex128)
    e_udet_sum = np.zeros_like(s1, dtype=np.complex128)
    for sg3 in (1.0, -1.0):
        P3 = gs1 * gs2 * (sg3 * gs3)
        D0 = (
            -(mf_eff**6)
            - 4.0 * (mf_eff**4) * gS2
            - 4.0 * (mf_eff**2) * gS2 * gS2
            + 8j * np.sqrt(2.0) * (mf_eff**3) * P3
            + 16j * np.sqrt(2.0) * mf_eff * gS2 * P3
            + 32.0 * gs1 * gs1 * gs2 * gs2 * gs3 * gs3
        )
        A1 = 4.0 * gc0 * gc0 * (mf_eff**4 + 2.0 * mf_eff**2 * (gS2 - 2.0 * gs1 * gs1) + 4j * np.sqrt(2.0) * mf_eff * P3 + 8.0 * gs2 * gs2 * gs3 * gs3)
        A2 = 4.0 * gc0 * gc0 * (mf_eff**4 + 2.0 * mf_eff**2 * (gS2 - 2.0 * gs2 * gs2) + 4j * np.sqrt(2.0) * mf_eff * P3 + 8.0 * gs1 * gs1 * gs3 * gs3)
        A3 = 4.0 * gc0 * gc0 * (mf_eff**4 + 2.0 * mf_eff**2 * (gS2 - 2.0 * gs3 * gs3) + 4j * np.sqrt(2.0) * mf_eff * P3 + 8.0 * gs1 * gs1 * gs2 * gs2)
        e_det = D0 + A1 * inv1 + A2 * inv2 + A3 * inv3 + q_coef * E_U2
        e_udet = W1 * e_det + 2.0 * (A1 * inv1 * inv1 + A2 * inv2 * inv2 + A3 * inv3 * inv3) + q_coef * E_U4_shift
        e_det_sum += e_det
        e_udet_sum += e_udet

    return sb_s, zy, e_det_sum, e_udet_sum


def exact_quadrature_n2(
    eps: float,
    mf: float,
    contour: str = "nt",
    g: float = 1.0,
    theta_rot: float = 0.20,
) -> Dict[str, Any]:
    """Evaluate exact 12+ digit observables on rotated Weyl-simplex composite Gauss-Legendre grid."""
    segs = ((0.0, 0.5, 24), (0.5, 1.3, 24), (1.3, 3.0, 24), (3.0, 6.5, 20), (6.5, 13.0, 16))
    r_pts, r_wts = [], []
    for a, b, n in segs:
        u, w = np.polynomial.legendre.leggauss(n)
        r_pts.append(0.5 * (b - a) * u + 0.5 * (a + b))
        r_wts.append(0.5 * (b - a) * w)
    r1 = np.concatenate(r_pts)
    wt1 = np.concatenate(r_wts)

    u2, w2g = np.polynomial.legendre.leggauss(18)
    u3, w3g = np.polynomial.legendre.leggauss(18)
    a2 = 0.5 * (u2 + 1.0)
    wt2 = 0.5 * w2g
    a3 = 0.5 * (u3 + 1.0)
    wt3 = 0.5 * w3g

    R1, A2, A3 = np.meshgrid(r1, a2, a3, indexing="ij")
    rot = np.exp(-1j * theta_rot)
    s1 = R1 * rot
    s2 = s1 * A2
    s3 = s2 * A3
    jac = (s1**2) * A2 * rot
    van = (s1**2 - s2**2) * (s2**2 - s3**2) * (s1**2 - s3**2)
    wg = wt1[:, None, None] * wt2[None, :, None] * wt3[None, None, :] * jac * van

    sb_s, zy, e_det_sum, e_udet_sum = exact_y_integrated_terms_np(s1, s2, s3, eps, mf, contour=contour, g=g)
    S2 = s1**2 + s2**2 + s3**2
    wt = wg * np.exp(-sb_s) * zy
    Z = np.sum(wt * e_det_sum)
    N0 = np.sum(wt * e_udet_sum)
    Ns = np.sum(wt * e_det_sum * S2)
    t0 = 0.5 * N0 / Z
    ts = Ns / (6.0 * Z)
    avg_ph_contour = float(np.abs(Z) / np.sum(np.abs(wt * e_det_sum)))
    return {
        "eps": float(eps),
        "mf": float(mf),
        "contour": contour,
        "g": float(g),
        "theta_rot": float(theta_rot),
        "t0_re": float(t0.real),
        "t0_im": float(t0.imag),
        "ts_re": float(ts.real),
        "ts_im": float(ts.imag),
        "avg_phase_contour": avg_ph_contour,
    }


def eval_12d_mc_phase(eps: float, mf: float, contour: str = "nt", n_samples: int = 24000, seed: int = 1234) -> float:
    """Measure raw 12D reweighting average phase |<exp(-i Im S)>| from real bosonic Gaussian ensemble."""
    torch.manual_seed(seed)
    ft = w9.make_fermion_tensors(4, 2, eps, contour, torch.device("cpu"))
    T = ft["T_t"]
    coords = torch.randn((n_samples, 4, 3), dtype=torch.float64)
    X = torch.einsum("bma,aij->bmij", coords.to(torch.complex128), T)
    with torch.no_grad():
        sb = w9.eval_0d_bosonic_action(X, 2, eps, 0.5, 0.5)
        M = w9.build_holomorphic_fermion_matrix(X, ft, mf)
        detM = torch.linalg.det(M)
        # Reweight vs Gaussian p0(x) = exp(-0.5 * sum coords^2)
        log_gauss = -0.5 * torch.sum(coords * coords, dim=(1, 2))
        w = torch.exp(-(sb - log_gauss.to(torch.complex128))) * detM
        return float((torch.abs(torch.mean(w)) / torch.mean(torch.abs(w))).item())


def eval_terms_torch(z: torch.Tensor, eps: float, mf: float, sg3: float = 1.0) -> Tuple[torch.Tensor, ...]:
    """Vectorized PyTorch evaluator of reduced 3D SU(2) terms for Wirtinger gradient flow."""
    s1, s2, s3 = z[:, 0], z[:, 1], z[:, 2]
    c0, ph_s, ph_t = contour_params(eps, "nt")
    w1 = 1.0 + 4.0 * ph_t * (s2 * s2 + s3 * s3)
    w2 = 1.0 + 4.0 * ph_t * (s1 * s1 + s3 * s3)
    w3 = 1.0 + 4.0 * ph_t * (s1 * s1 + s2 * s2)
    inv1, inv2, inv3 = 1.0 / w1, 1.0 / w2, 1.0 / w3
    W1 = inv1 + inv2 + inv3
    W2 = inv1 * inv1 + inv2 * inv2 + inv3 * inv3
    W3 = inv1**3 + inv2**3 + inv3**3
    S2 = s1 * s1 + s2 * s2 + s3 * s3
    sb_s = 0.5 * S2 + 2.0 * ph_s * (s1 * s1 * s2 * s2 + s2 * s2 * s3 * s3 + s1 * s1 * s3 * s3)
    zy = ((2.0 * np.pi) ** 1.5) / (torch.sqrt(w1) * torch.sqrt(w2) * torch.sqrt(w3))

    P3 = s1 * s2 * (sg3 * s3)
    D0 = (
        -(mf**6)
        - 4.0 * (mf**4) * S2
        - 4.0 * (mf**2) * S2 * S2
        + 8j * np.sqrt(2.0) * (mf**3) * P3
        + 16j * np.sqrt(2.0) * mf * S2 * P3
        + 32.0 * s1 * s1 * s2 * s2 * s3 * s3
    )
    A1 = 4.0 * c0 * c0 * (mf**4 + 2.0 * mf**2 * (S2 - 2.0 * s1 * s1) + 4j * np.sqrt(2.0) * mf * P3 + 8.0 * s2 * s2 * s3 * s3)
    A2 = 4.0 * c0 * c0 * (mf**4 + 2.0 * mf**2 * (S2 - 2.0 * s2 * s2) + 4j * np.sqrt(2.0) * mf * P3 + 8.0 * s1 * s1 * s3 * s3)
    A3 = 4.0 * c0 * c0 * (mf**4 + 2.0 * mf**2 * (S2 - 2.0 * s3 * s3) + 4j * np.sqrt(2.0) * mf * P3 + 8.0 * s1 * s1 * s2 * s2)
    q_coef = -4.0 * (c0**4) * (mf**2)
    E_U2 = W1 * W1 + 2.0 * W2
    e_det = D0 + A1 * inv1 + A2 * inv2 + A3 * inv3 + q_coef * E_U2
    e_udet = W1 * e_det + 2.0 * (A1 * inv1 * inv1 + A2 * inv2 * inv2 + A3 * inv3 * inv3) + q_coef * (4.0 * W1 * W2 + 8.0 * W3)
    van = (s1 * s1 - s2 * s2) * (s2 * s2 - s3 * s3) * (s1 * s1 - s3 * s3)
    return sb_s, zy, e_det, e_udet, van, S2, w1, w2, w3


def setup_3d_flow_grid(n1: int = 44, n2: int = 16, n3: int = 16, rmax: float = 10.0) -> Tuple[torch.Tensor, torch.Tensor]:
    """Open Gauss-Legendre mesh on ordered positive Weyl simplex t1 > t2 > t3 > 0."""
    u1, w1g = np.polynomial.legendre.leggauss(n1)
    u2, w2g = np.polynomial.legendre.leggauss(n2)
    u3, w3g = np.polynomial.legendre.leggauss(n3)
    xi1 = 0.5 * (u1 + 1.0)
    r1 = rmax * (xi1**1.5)
    wt1 = 0.5 * w1g * rmax * 1.5 * (xi1**0.5)
    a2 = 0.5 * (u2 + 1.0)
    wt2 = 0.5 * w2g
    a3 = 0.5 * (u3 + 1.0)
    wt3 = 0.5 * w3g
    R1, A2, A3 = np.meshgrid(r1, a2, a3, indexing="ij")
    t1 = R1
    t2 = t1 * A2
    t3 = t2 * A3
    w_t = (wt1[:, None, None] * wt2[None, :, None] * wt3[None, None, :] * (t1**2) * A2).reshape(-1)
    t_pts = np.stack([t1, t2, t3], axis=-1).reshape(-1, 3)
    return torch.tensor(t_pts, dtype=torch.float64), torch.tensor(w_t, dtype=torch.complex128)


def flow_velocity(z: torch.Tensor, eps: float, mf: float, mode: str, vmax: float = 3.5) -> torch.Tensor:
    """Smooth C^infty speed-normalized holomorphic gradient flow velocity conj(dS/dz)."""
    sb_s, _, e_det_p, *_ = eval_terms_torch(z, eps, mf, sg3=1.0)
    S = sb_s if mode == "bos" else (sb_s - torch.log(e_det_p))
    g = torch.autograd.grad(S.real.sum(), z, create_graph=True)[0]
    nm2 = (g.real**2 + g.imag**2).sum(dim=-1, keepdim=True)
    return g / torch.sqrt(1.0 + nm2 / (vmax * vmax))


def run_3d_thimble_flow(
    t_pts_in: torch.Tensor,
    w_t: torch.Tensor,
    eps: float,
    mf: float,
    mode: str,
    T: float = 0.13,
    n_steps: int = 14,
    vmax: float = 3.5,
) -> Dict[str, Any]:
    """Integrate 3D holomorphic flow with exact autograd manifold Jacobian det(dz/dt)."""
    t_real = t_pts_in.clone().detach().requires_grad_(True)
    z = t_real.to(torch.complex128)
    dt = T / n_steps if T > 0.0 else 0.0
    for _ in range(n_steps):
        if T <= 0.0:
            break
        k1 = flow_velocity(z, eps, mf, mode, vmax=vmax)
        k2 = flow_velocity(z + 0.5 * dt * k1, eps, mf, mode, vmax=vmax)
        z = z + dt * k2

    cols = []
    for i in range(3):
        gr = torch.autograd.grad(z[:, i].real.sum(), t_real, retain_graph=True)[0]
        gi = torch.autograd.grad(z[:, i].imag.sum(), t_real, retain_graph=(i < 2))[0]
        cols.append(torch.complex(gr, gi))
    J = torch.stack(cols, dim=1)

    with torch.no_grad():
        detJ = torch.linalg.det(J)
        z_det = z.detach()
        Z = 0j
        Z_abs = 0.0
        N0 = 0j
        Ns = 0j
        n_total = z_det.shape[0]
        n_nonfinite = int((~torch.isfinite(detJ.real)).sum().item())
        branch_cut_crossings = 0

        for sg3 in (1.0, -1.0):
            sb_s, zy, e_det, e_udet, van, S2, w1, w2, w3 = eval_terms_torch(z_det, eps, mf, sg3=sg3)
            ok = torch.isfinite(detJ.real) & torch.isfinite(e_det.real) & torch.isfinite(sb_s.real) & torch.isfinite(zy.real)
            if sg3 > 0:
                n_nonfinite = max(n_nonfinite, int((~ok).sum().item()))
                for wa in (w1, w2, w3):
                    branch_cut_crossings += int(((wa.real < 0) & (wa.imag > 0)).sum().item())
            wt = w_t[ok] * detJ[ok] * van[ok] * torch.exp(-sb_s[ok]) * zy[ok]
            integrand = wt * e_det[ok]
            Z += complex(torch.sum(integrand).item())
            Z_abs += float(torch.sum(torch.abs(integrand)).item())
            N0 += complex(torch.sum(wt * e_udet[ok]).item())
            Ns += complex(torch.sum(integrand * S2[ok]).item())

        avg_ph = float(abs(Z) / max(Z_abs, 1e-30))
        t0 = 0.5 * N0 / Z if abs(Z) > 1e-30 else (0j)
        ts = Ns / (6.0 * Z) if abs(Z) > 1e-30 else (0j)

    return {
        "mode": mode,
        "T": float(T),
        "t0_re": float(np.real(t0)),
        "t0_im": float(np.imag(t0)),
        "ts_re": float(np.real(ts)),
        "ts_im": float(np.imag(ts)),
        "avg_phase": avg_ph,
        "nonfinite_trajectories": n_nonfinite,
        "total_trajectories": int(n_total),
        "branch_cut_crossings": branch_cut_crossings,
    }


def isotropic_1d_slice_diagnostics(eps: float, mf: float) -> Dict[str, Any]:
    """Locate y=0 exact fermion roots, y-integrated D_bar=0 poles, critical saddles, and Stokes contours."""
    ft = w9.make_fermion_tensors(4, 2, eps, "nt", torch.device("cpu"))
    T = ft["T_t"]

    # 1. Verify exact y=0 6x6 matrix determinant zeros at s = +i mf/(2*sqrt2) and -i mf/sqrt2
    s_plus = 1j * mf / (2.0 * np.sqrt(2.0))
    s_minus = -1j * mf / np.sqrt(2.0)
    y0_roots: List[Dict[str, Any]] = []
    for label, s_val, expected_mult in (
        ("plus_i_mf_over_2sqrt2", s_plus, 2),
        ("minus_i_mf_over_sqrt2", s_minus, 4),
    ):
        X = torch.zeros((1, 4, 2, 2), dtype=torch.complex128)
        for a in range(3):
            X[0, a + 1] = s_val * T[a]
        M = w9.build_holomorphic_fermion_matrix(X, ft, mf)[0].numpy()
        ev = np.linalg.eigvals(M)
        y0_roots.append(
            {
                "label": label,
                "s_re": float(s_val.real),
                "s_im": float(s_val.imag),
                "min_abs_eig": float(np.min(np.abs(ev))),
                "zero_eig_multiplicity": int(np.sum(np.abs(ev) < 1e-12)),
                "expected_multiplicity": expected_mult,
            }
        )

    # 2. Full y-integrated 1D slice s1=s2=s3=s effective action S_eff(s) and poles/saddles
    def seff_1d_np(s_arr: np.ndarray, include_ferm: bool = True) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        sb, zy, edet, _ = exact_y_integrated_terms_np(s_arr, s_arr, s_arr, eps, mf, contour="nt", g=1.0)
        # Note w = 1 + 8 ph_t s^2; factor 0.5*3*log(w) from Gaussian y integral
        _, _, ph_t = contour_params(eps, "nt")
        w = 1.0 + 8.0 * ph_t * s_arr * s_arr
        s_bos = sb + 1.5 * np.log(w)
        s_eff = s_bos - (np.log(edet) if include_ferm else 0.0)
        return s_eff, sb, edet

    # Locate roots of D_bar(s,s,s) = 0 cleanly using complex grid + secant/Newton refinement
    def eval_edet(s: complex) -> complex:
        _, _, ed, _ = exact_y_integrated_terms_np(np.array([s]), np.array([s]), np.array([s]), eps, mf, contour="nt", g=1.0)
        return complex(ed[0])

    gx = np.linspace(-1.4, 1.4, 29)
    gy = np.linspace(-1.2, 1.2, 25)
    GX, GY = np.meshgrid(gx, gy)
    seeds = (GX + 1j * GY).ravel()
    roots_found: List[complex] = []
    for s0 in seeds:
        s = complex(s0)
        h = 1e-6
        for _ in range(18):
            f = eval_edet(s)
            if abs(f) < 1e-13:
                break
            df = (eval_edet(s + h) - eval_edet(s - h)) / (2.0 * h)
            if abs(df) < 1e-14:
                break
            step = f / df
            if abs(step) > 0.3:
                step = 0.3 * step / abs(step)
            s -= step
        if abs(eval_edet(s)) < 1e-10 and abs(s) < 3.0:
            if not any(abs(s - r) < 1e-4 for r in roots_found):
                roots_found.append(s)
    roots_found.sort(key=lambda z: (round(z.imag, 4), round(z.real, 4)))

    # Trace 1D Lefschetz thimble from Gaussian saddle s=0 under S_bos_y vs S_eff (checking Im(S) conservation)
    def dseff_ds_np(s: complex, include_ferm: bool = True) -> complex:
        h = 1e-6
        sp, _, _ = seff_1d_np(np.array([s + h, s - h]), include_ferm=include_ferm)
        return complex((sp[0] - sp[1]) / (2.0 * h))

    # Critical saddle points nearby (starting from s=0 and complex trial seeds)
    saddles_bos: List[complex] = []
    for s0 in (0.0 + 0j, 0.5 + 0.5j, -0.5 - 0.5j, 0.5 - 0.5j, -0.5 + 0.5j):
        s = complex(s0)
        h = 1e-6
        for _ in range(25):
            g = dseff_ds_np(s, include_ferm=False)
            if abs(g) < 1e-13:
                break
            dg = (dseff_ds_np(s + h, include_ferm=False) - dseff_ds_np(s - h, include_ferm=False)) / (2.0 * h)
            if abs(dg) < 1e-14:
                break
            step = g / dg
            if abs(step) > 0.3:
                step = 0.3 * step / abs(step)
            s -= step
        if abs(dseff_ds_np(s, include_ferm=False)) < 1e-10 and abs(s) < 3.0:
            if not any(abs(s - r) < 1e-4 for r in saddles_bos):
                saddles_bos.append(s)
    saddles_bos.sort(key=lambda z: abs(z))

    # Integrate steepest-ascent thimble J_0 from small offset along positive-curvature direction of s=0
    # At s=0, S_eff''(0) = c_2; tangent direction exp(-0.5j * arg(c_2)) gives steepest ascent (Re S increases, Im S = const)
    h = 1e-5
    c2_full = (dseff_ds_np(h, True) - dseff_ds_np(-h, True)) / (2.0 * h)
    c2_bos = (dseff_ds_np(h, False) - dseff_ds_np(-h, False)) / (2.0 * h)

    def trace_1d_thimble(s_init: complex, include_ferm: bool, dt: float = 0.01, n_steps: int = 120) -> Dict[str, Any]:
        pts = [s_init]
        s = s_init
        im0 = float(np.imag(seff_1d_np(np.array([s]), include_ferm)[0][0]))
        max_im_drift = 0.0
        for _ in range(n_steps):
            def rhs(z: complex) -> complex:
                v = np.conj(dseff_ds_np(z, include_ferm))
                nv = abs(v)
                return v / float(np.hypot(1.0, nv / 3.0))
            k1 = rhs(s)
            k2 = rhs(s + 0.5 * dt * k1)
            k3 = rhs(s + 0.5 * dt * k2)
            k4 = rhs(s + dt * k3)
            s_next = s + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if abs(s_next) > 2.2 or not np.isfinite(s_next.real):
                break
            s = s_next
            pts.append(s)
            im_now = float(np.imag(seff_1d_np(np.array([s]), include_ferm)[0][0]))
            max_im_drift = max(max_im_drift, abs(im_now - im0))
        return {
            "path_re": [float(p.real) for p in pts],
            "path_im": [float(p.imag) for p in pts],
            "im_action_at_start": im0,
            "max_im_action_drift": max_im_drift,
        }

    dir_bos = np.exp(-0.5j * np.angle(c2_bos))
    dir_full = np.exp(-0.5j * np.angle(c2_full))
    thimble_bos_p = trace_1d_thimble(0.03 * dir_bos, include_ferm=False, dt=0.005, n_steps=420)
    thimble_bos_m = trace_1d_thimble(-0.03 * dir_bos, include_ferm=False, dt=0.005, n_steps=420)
    thimble_full_p = trace_1d_thimble(0.03 * dir_full, include_ferm=True, dt=0.005, n_steps=420)
    thimble_full_m = trace_1d_thimble(-0.03 * dir_full, include_ferm=True, dt=0.005, n_steps=420)

    # Grid values for Stokes-line contour plot in [-1.2, 1.2] x [-1.0, 1.0]
    cx = np.linspace(-1.2, 1.2, 61)
    cy = np.linspace(-1.0, 1.0, 51)
    CX, CY = np.meshgrid(cx, cy)
    Zgrid = CX + 1j * CY
    s_eff_grid, _, edet_grid = seff_1d_np(Zgrid, include_ferm=True)
    im_s0 = float(np.imag(seff_1d_np(np.array([0.0 + 0j]), include_ferm=True)[0][0]))

    return {
        "eps": float(eps),
        "mf": float(mf),
        "y0_exact_fermion_zeros": y0_roots,
        "y_integrated_detM_zeros": [{"s_re": float(r.real), "s_im": float(r.imag)} for r in roots_found],
        "bosonic_critical_points": [{"s_re": float(s.real), "s_im": float(s.imag)} for s in saddles_bos],
        "thimble_1d_bos_pos": thimble_bos_p,
        "thimble_1d_bos_neg": thimble_bos_m,
        "thimble_1d_full_pos": thimble_full_p,
        "thimble_1d_full_neg": thimble_full_m,
        "stokes_grid": {
            "x": cx.tolist(),
            "y": cy.tolist(),
            "im_seff_minus_im0": (np.imag(s_eff_grid) - im_s0).tolist(),
            "log10_abs_edet": np.log10(np.maximum(np.abs(edet_grid), 1e-12)).tolist(),
        },
    }


def reconcile_wave9_calibrations(exact_cache: Dict[Tuple[str, float, float], Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Compare all 12 Wave 9 D=4 N=2 HMC and CLM runs against exact quadrature."""
    raw = json.loads(WAVE9_CAL_JSON.read_text())
    clm_by_key = {
        (r["config"]["ferm_contour"], round(r["config"]["eps"], 4), round(r["config"]["m_f"], 4)): r
        for r in raw["prong1_fermion_clm_calibrations"]
        if r["config"]["D"] == 4 and r["config"]["N"] == 2
    }
    rows: List[Dict[str, Any]] = []
    for hmc in raw["prong1_fermion_rw_hmc"]:
        cfg = hmc["config"]
        if cfg["D"] != 4 or cfg["N"] != 2:
            continue
        key = (cfg["ferm_contour"], round(cfg["eps"], 4), round(cfg["m_f"], 4))
        ex = exact_cache.get(key)
        if ex is None:
            ex = exact_quadrature_n2(cfg["eps"], cfg["m_f"], contour=cfg["ferm_contour"])
            exact_cache[key] = ex
        z_hmc_t0_re = (hmc["t0"]["re_mean"] - ex["t0_re"]) / hmc["t0"]["re_se"]
        z_hmc_t0_im = (hmc["t0"]["im_mean"] - ex["t0_im"]) / hmc["t0"]["im_se"]
        z_hmc_ts_re = (hmc["ts"]["re_mean"] - ex["ts_re"]) / hmc["ts"]["re_se"]
        z_hmc_ts_im = (hmc["ts"]["im_mean"] - ex["ts_im"]) / hmc["ts"]["im_se"]

        clm = clm_by_key.get(key)
        clm_entry: Dict[str, Any] = {}
        if clm is not None:
            hm = clm["holomorphic_moments"]
            clm_entry = {
                "clm_tag": clm["tag"],
                "clm_status": clm["CLM_STATUS"],
                "clm_trusted": bool(clm["CLM_TRUSTED"]),
                "clm_t0_re": hm["t0"]["re_mean"],
                "clm_t0_im": hm["t0"]["im_mean"],
                "clm_ts_re": hm["ts"]["re_mean"],
                "clm_ts_im": hm["ts"]["im_mean"],
                "clm_z_t0_im": float((hm["t0"]["im_mean"] - ex["t0_im"]) / max(hm["t0"]["im_se"], 1e-12)),
                "clm_z_ts_re": float((hm["ts"]["re_mean"] - ex["ts_re"]) / max(hm["ts"]["re_se"], 1e-12)),
            }

        rows.append(
            {
                "hmc_tag": hmc["tag"],
                "contour": cfg["ferm_contour"],
                "eps": float(cfg["eps"]),
                "mf": float(cfg["m_f"]),
                "exact": ex,
                "hmc_avg_phase": float(hmc["avg_phase"]),
                "hmc_t0_re": float(hmc["t0"]["re_mean"]),
                "hmc_t0_im": float(hmc["t0"]["im_mean"]),
                "hmc_ts_re": float(hmc["ts"]["re_mean"]),
                "hmc_ts_im": float(hmc["ts"]["im_mean"]),
                "hmc_max_abs_z": float(max(abs(z_hmc_t0_re), abs(z_hmc_t0_im), abs(z_hmc_ts_re), abs(z_hmc_ts_im))),
                **clm_entry,
            }
        )
    return rows


def main() -> None:
    t0 = time.perf_counter()

    # 1. Exact g=0 Gaussian control
    g0_ctrl = exact_quadrature_n2(0.60, 0.50, contour="nt", g=0.0, theta_rot=0.0)
    g0_ctrl["abs_err_vs_1p5"] = float(
        max(
            abs(g0_ctrl["t0_re"] - 1.5),
            abs(g0_ctrl["t0_im"]),
            abs(g0_ctrl["ts_re"] - 1.5),
            abs(g0_ctrl["ts_im"]),
        )
    )

    # 2. Exact NT-rotated quadrature grid eps in {0.1, 0.2, 0.4, 0.6, 1.0} x mf in {0.05, 0.2, 0.5, 1.0}
    eps_list = [0.1, 0.2, 0.4, 0.6, 1.0]
    mf_list = [0.05, 0.2, 0.5, 1.0]
    exact_grid: List[Dict[str, Any]] = []
    exact_cache: Dict[Tuple[str, float, float], Dict[str, Any]] = {}

    for eps in eps_list:
        for mf in mf_list:
            ex_a = exact_quadrature_n2(eps, mf, contour="nt", theta_rot=0.20)
            ex_b = exact_quadrature_n2(eps, mf, contour="nt", theta_rot=0.16)
            ex_a["cauchy_contour_diff"] = float(
                max(
                    abs(ex_a["t0_re"] - ex_b["t0_re"]),
                    abs(ex_a["t0_im"] - ex_b["t0_im"]),
                    abs(ex_a["ts_re"] - ex_b["ts_re"]),
                    abs(ex_a["ts_im"] - ex_b["ts_im"]),
                )
            )
            exact_grid.append(ex_a)
            exact_cache[("nt", round(eps, 4), round(mf, 4))] = ex_a

    # 3. Reconcile all 12 Wave 9 D=4 N=2 calibration runs
    wave9_recon = reconcile_wave9_calibrations(exact_cache)

    # 4. 3D Holomorphic Gradient Flow comparison at mf = 0.5 across eps in {1.0, 0.6, 0.4, 0.2, 0.1}
    t_pts, w_t = setup_3d_flow_grid(n1=48, n2=16, n3=16, rmax=10.0)
    flow_records: List[Dict[str, Any]] = []
    for i, eps in enumerate((1.0, 0.6, 0.4, 0.2, 0.1)):
        ex = exact_cache[("nt", round(eps, 4), 0.5)]
        raw_12d_ph = eval_12d_mc_phase(eps, 0.50, contour="nt", n_samples=24000, seed=100 + i)
        res_raw3d = run_3d_thimble_flow(t_pts, w_t, eps, 0.50, mode="bos", T=0.0, n_steps=1)
        res_bos = run_3d_thimble_flow(t_pts, w_t, eps, 0.50, mode="bos", T=0.11, n_steps=14, vmax=3.5)
        res_full = run_3d_thimble_flow(t_pts, w_t, eps, 0.50, mode="full", T=0.11, n_steps=14, vmax=3.5)

        def obs_err(r: Dict[str, Any]) -> float:
            return float(
                max(
                    abs((r["t0_re"] + 1j * r["t0_im"]) - (ex["t0_re"] + 1j * ex["t0_im"])),
                    abs((r["ts_re"] + 1j * r["ts_im"]) - (ex["ts_re"] + 1j * ex["ts_im"])),
                )
            )

        res_bos["err_vs_exact"] = obs_err(res_bos)
        res_full["err_vs_exact"] = obs_err(res_full)
        flow_records.append(
            {
                "eps": float(eps),
                "mf": 0.5,
                "exact": ex,
                "raw_12d_mc_avg_phase": raw_12d_ph,
                "raw_3d_avg_phase": res_raw3d["avg_phase"],
                "bos_flow": res_bos,
                "full_flow": res_full,
                "phase_boost_vs_raw3d": float(res_bos["avg_phase"] / max(res_raw3d["avg_phase"], 1e-12)),
                "phase_boost_vs_raw12d": float(res_bos["avg_phase"] / max(raw_12d_ph, 1e-12)),
            }
        )

    # 5. 1D Stokes lines, critical saddles, and det M = 0 pole locations
    stokes_slices = [
        isotropic_1d_slice_diagnostics(0.60, 0.50),
        isotropic_1d_slice_diagnostics(0.10, 0.50),
        isotropic_1d_slice_diagnostics(0.40, 0.05),
    ]

    elapsed = time.perf_counter() - t0
    out = {
        "module": "module3b_lefschetz_thimble_flow",
        "elapsed_seconds": elapsed,
        "g0_control": g0_ctrl,
        "exact_nt_grid": exact_grid,
        "wave9_calibration_reconciliation": wave9_recon,
        "thimble_flow_comparison_mf0p5": flow_records,
        "stokes_and_singular_poles_1d": stokes_slices,
        "honest_thimble_limits": {
            "finite_n_scaling_bottleneck": "The closed-form 12D->3D Weyl reduction applies strictly to N=2 SU(2) (3 singular values + 3 Cartan/off-diagonal temporal modes); general SU(N) has 3*(N^2-1) variables where holomorphic flow Jacobian det(dz/dt) costs O(d^3) = O(N^6) per step.",
            "fermion_zero_obstruction": "Including -log det(M_F) in the flow Hamiltonian introduces complex codimension-2 singular poles (det M_F = 0) and branch cuts that break single-thimble Cauchy accuracy (err ~ 0.5-1.4), mirroring Wave 9 CLM singular-drift bias; bosonic-only holomorphic flow avoids fermion poles cleanly while leaving a residual fermion phase.",
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"module3b finished in {elapsed:.2f}s -> {OUT_JSON}")
    print("g=0 err:", g0_ctrl["abs_err_vs_1p5"])
    print("max exact Cauchy diff across 20 (eps,mf) points:", max(r["cauchy_contour_diff"] for r in exact_grid))
    print("max Wave9 HMC |z|:", max(r["hmc_max_abs_z"] for r in wave9_recon))
    for fr in flow_records:
        print(
            f"eps={fr['eps']:.1f} raw12d={fr['raw_12d_mc_avg_phase']:.4f} raw3d={fr['raw_3d_avg_phase']:.4f} "
            f"-> bos={fr['bos_flow']['avg_phase']:.4f} (err={fr['bos_flow']['err_vs_exact']:.4f}) "
            f"| full={fr['full_flow']['avg_phase']:.4f} (err={fr['full_flow']['err_vs_exact']:.4f})"
        )


if __name__ == "__main__":
    main()
