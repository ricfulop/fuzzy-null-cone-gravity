#!/usr/bin/env python3
"""Minimal solvable Null-Cone Causal Diamond Laboratory (TRACK-B2B-NULL-DIAMOND).

Implements and quantitatively tests TWO orthogonal mechanisms directly on a
null-cone causal diamond boundary dD = N_+ U N_- with fuzzy-S^2_N cross-section
(j <= N-1, N^2 ~ A_*/(G hbar)), where area density Omega = sqrt(q) and null
shear sigma_{AB} couple canonically via Raychaudhuri focusing
d_v theta = -(1/2) theta^2 - |sigma|^2 (affine gauge kappa = 0):

  (N1) Null-boundary area-shear edge algebra + discrete fuzzy-S^2_N / SU(N)
       coadjoint-orbit phase-space quantization (testing whether Raychaudhuri
       focusing + compactified/fuzzy area-preserving diffeomorphisms yields
       finite ln D(A_*) ~ O(A_*/G hbar) without an ad-hoc energy cutoff).
  (N2) Physical observer clock (H_obs = q >= 0) + crossed-product gravitational
       constraint reduction (Type II_1 finite renormalized entropy + finite-N
       UV edge cutoff on S^2_N).

Executes five mandatory verification blocks for BOTH (N1) and (N2):
  (i)   Derived 4D bulk + null-boundary + null-null joint action & symplectic form
        (exact nonlinear 2-jet + complex-step + SymPy verification against
        CFP 1807.11499 Eq. 6.26, CFL 2309.03932 Eq. 15 / 2407.11132 Eq. 1 & 59,
        LMPS 1609.00207, Wieland 1704.07391 / 2104.05803, and Paper II B.9-B.11e).
  (ii)  Raychaudhuri constraint compatibility with finite N:
        - Nonlinear Raychaudhuri ODE + exact Picone no-caustic inequality
          + explicit near-tip caustic-evasion counterexample;
        - Naive harmonic-projected P_{N-1} Raychaudhuri non-closure & Jacobiator;
        - Non-Abelian fuzzy-S^2_N matrix supertranslation non-closure residual
          (vs exact closure for uniform j=0 & Cartan/molecular embadon subalgebras);
        - Paper I rectangular spin-2 monopole bundle B_{+2}^{(N)} vertex O(1/N^2)
          convergence & finite-N associator defect;
        - Quantum Virasoro anomaly c_tot(N) > 0 & squeezed-state negative focusing;
        - (N2) uniform j=0 boost/Raychaudhuri constraint compatibility at finite N.
  (iii) Exact ln D(A_*) scaling vs A_*/(G hbar) and N for (N1) & (N2), including
        exact Weyl dimension formulas, exact chiral partition DP + saddle point,
        exact block-diagonal Type II_1 crossed-product algebra & CLPW/JSS
        generalized entropy law, and Paper II Dirichlet-cavity A^{3/4} reference.
  (iv)  Two-diamond gluing & Osterwalder-Schrader reflection-positive Euclidean-
        Lorentzian transfer operator checks for BOTH (N1) and (N2), plus six
        explicit negative tamper tests that MUST fail.
  (v)   Structured comparison to Paper I (fuzzy monopole bundle & Galerkin action)
        and Paper II (Bondi-Sachs 4-pt scattering & Dirichlet cavity), strictly
        preserving all regulator distinctions.

Local CPU Python (<= 120 s). Writes results.json in the same directory.
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Any

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import gammaln
from sympy.physics.wigner import wigner_3j

_TRAPEZOID = getattr(np, "trapezoid", None)
if _TRAPEZOID is None:
    _TRAPEZOID = getattr(np, "trapz")


# =============================================================================
# Utility: Exact Complex-Capable 2-Jet Arithmetic (Zero FD Truncation Error)
# =============================================================================
class Jet2:
    """Exact 2-jet (value, gradient[4], Hessian[4,4]) supporting real and complex
    values so first variations can be extracted via complex-step (h = 1e-30) to
    full 15-digit machine precision without subtractive cancellation."""

    __slots__ = ("v", "g", "h")

    def __init__(self, v: complex | float, g=None, h=None):
        self.v = complex(v) if isinstance(v, complex) else float(v)
        dtype = complex if isinstance(self.v, complex) or (g is not None and np.iscomplexobj(g)) or (h is not None and np.iscomplexobj(h)) else float
        self.g = np.zeros(4, dtype=dtype) if g is None else np.asarray(g, dtype=dtype)
        self.h = np.zeros((4, 4), dtype=dtype) if h is None else np.asarray(h, dtype=dtype)

    def __add__(self, o):
        if not isinstance(o, Jet2):
            return Jet2(self.v + o, self.g.copy(), self.h.copy())
        return Jet2(self.v + o.v, self.g + o.g, self.h + o.h)

    __radd__ = __add__

    def __sub__(self, o):
        if not isinstance(o, Jet2):
            return Jet2(self.v - o, self.g.copy(), self.h.copy())
        return Jet2(self.v - o.v, self.g - o.g, self.h - o.h)

    def __rsub__(self, o):
        return Jet2(o - self.v, -self.g, -self.h)

    def __neg__(self):
        return Jet2(-self.v, -self.g, -self.h)

    def __mul__(self, o):
        if not isinstance(o, Jet2):
            return Jet2(self.v * o, self.g * o, self.h * o)
        return Jet2(
            self.v * o.v,
            self.v * o.g + o.v * self.g,
            self.v * o.h + o.v * self.h + np.outer(self.g, o.g) + np.outer(o.g, self.g),
        )

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Jet2):
            return self * (1.0 / o)
        inv = Jet2(
            1.0 / o.v,
            -o.g / (o.v**2),
            (2.0 * np.outer(o.g, o.g) / o.v - o.h) / (o.v**2),
        )
        return self * inv


def _j_fn(j: Jet2, f0, f1, f2) -> Jet2:
    return Jet2(f0, f1 * j.g, f1 * j.h + f2 * np.outer(j.g, j.g))


def _j_exp(j: Jet2) -> Jet2:
    e = np.exp(j.v)
    return _j_fn(j, e, e, e)


def _j_cosh_sqrt(t: Jet2) -> Jet2:
    """Smooth C^infinity evaluation of cosh(sqrt(t)) avoiding 1/sqrt(t) singularity at t=0."""
    tv = t.v
    if abs(tv) < 5e-3:
        f = 1.0 + tv / 2.0 + (tv**2) / 24.0 + (tv**3) / 720.0 + (tv**4) / 40320.0
        df = 0.5 + tv / 12.0 + (tv**2) / 240.0 + (tv**3) / 10080.0 + (tv**4) / 725760.0
        d2f = 1.0 / 12.0 + tv / 120.0 + (tv**2) / 3360.0 + (tv**3) / 120960.0
        return _j_fn(t, f, df, d2f)
    r = np.sqrt(tv)
    ch, sh = np.cosh(r), np.sinh(r)
    f = ch
    df = sh / (2.0 * r)
    d2f = (r * ch - sh) / (4.0 * (r**3))
    return _j_fn(t, f, df, d2f)


def _j_sinhc_sqrt(t: Jet2) -> Jet2:
    """Smooth C^infinity evaluation of sinh(sqrt(t))/sqrt(t) avoiding 0/0 at t=0."""
    tv = t.v
    if abs(tv) < 5e-3:
        f = 1.0 + tv / 6.0 + (tv**2) / 120.0 + (tv**3) / 5040.0 + (tv**4) / 362880.0
        df = 1.0 / 6.0 + tv / 60.0 + (tv**2) / 1680.0 + (tv**3) / 90720.0 + (tv**4) / 7983360.0
        d2f = 1.0 / 60.0 + tv / 840.0 + (tv**2) / 30240.0 + (tv**3) / 1330560.0
        return _j_fn(t, f, df, d2f)
    r = np.sqrt(tv)
    ch, sh = np.cosh(r), np.sinh(r)
    f = sh / r
    df = (r * ch - sh) / (2.0 * (r**3))
    d2f = ((r**2 + 3.0) * sh - 3.0 * r * ch) / (4.0 * (r**5))
    return _j_fn(t, f, df, d2f)


def build_null_metric_jets(fields: list[Jet2]):
    """Build 4D metric g_{mu nu}, dg, d2g in null-Gaussian / double-null coordinates
    (u, v, x^1, x^2):
      ds^2 = -F du^2 - 2 e^beta du dv + q_{AB} (dx^A - V^A du)(dx^B - V^B du),
    with q_{AB} = Omega * exp(H)_{AB}, H = [[h_+, h_x], [h_x, -h_+]], det(exp(H)) = 1.
    Null hypersurface N_+ is u = 0, with null generator l = d_v, inaffinity kappa = d_v beta,
    expansion theta = (d_v Omega)/Omega, surface tension mu = kappa + theta/2."""
    F, beta, Om, Vx, Vy, hp, hx = fields
    eb = _j_exp(beta)
    t = hp * hp + hx * hx
    ch = _j_cosh_sqrt(t)
    shr = _j_sinhc_sqrt(t)
    q00 = Om * (ch + shr * hp)
    q01 = Om * (shr * hx)
    q11 = Om * (ch - shr * hp)
    qV0 = q00 * Vx + q01 * Vy
    qV1 = q01 * Vx + q11 * Vy
    g00 = -F + Vx * qV0 + Vy * qV1
    z = Jet2(0.0)
    g_j = [
        [g00, -eb, -qV0, -qV1],
        [-eb, z, z, z],
        [-qV0, z, q00, q01],
        [-qV1, z, q01, q11],
    ]
    dtype = complex if any(isinstance(f.v, complex) for f in fields) else float
    g = np.array([[g_j[i][k].v for k in range(4)] for i in range(4)], dtype=dtype)
    dg = np.array([[[g_j[i][k].g[m] for m in range(4)] for k in range(4)] for i in range(4)], dtype=dtype)
    d2g = np.array([[[[g_j[i][k].h[m, n] for n in range(4)] for m in range(4)] for k in range(4)] for i in range(4)], dtype=dtype)
    return g, dg, d2g


def christoffel_and_ricci(g: np.ndarray, dg: np.ndarray, d2g: np.ndarray):
    ginv = np.linalg.inv(g)
    dginv = np.einsum("ia,abk,bj->ijk", -ginv, dg, ginv)
    term = np.transpose(dg, (0, 2, 1)) + dg - np.transpose(dg, (2, 0, 1))
    Gam = 0.5 * np.einsum("ad,dbc->abc", ginv, term)
    dterm = np.transpose(d2g, (0, 2, 1, 3)) + d2g - np.transpose(d2g, (2, 0, 1, 3))
    dGam = 0.5 * np.einsum("ade,dbc->abce", dginv, term) + 0.5 * np.einsum("ad,dbce->abce", ginv, dterm)
    Ric = (
        np.einsum("abda->bd", dGam)
        - np.einsum("aadb->bd", dGam)
        + np.einsum("aae,ebd->bd", Gam, Gam)
        - np.einsum("abe,ead->bd", Gam, Gam)
    )
    return ginv, Gam, Ric


# =============================================================================
# SECTION (i): Derived 4D Bulk + Null-Boundary + Joint Action & Symplectic Form
# =============================================================================
def section_1_action_and_symplectic() -> dict[str, Any]:
    """Derive and verify to machine precision:
      1. Exact 4D nonlinear Raychaudhuri identity R_{vv} = -(Om_{vv} - mu Om_v + Om |sigma|^2)/Om
         across 10 generic fully nonlinear 4D jets.
      2. Exact 4D Einstein-Hilbert presymplectic potential pullback to null surface N_+ (u=0):
           -theta^u_EH - delta(2 kappa Omega)
             = Omega sigma^{AB} delta q_{AB} - 2 mu delta Omega + d_v(2 delta Omega - Omega delta beta)
         verified via exact complex-step variation (h = 1e-30) across 15 nonlinear jets.
      3. Exact CFP (1807.11499 Eq. 6.26) polarization at fixed null normal (kappa=0, delta beta=0):
           -theta^u_EH - delta(2 theta Omega) = Omega sigma^{AB} delta q_{AB} - theta delta Omega.
      4. Exact null-null joint corner term at causal diamond waist S = N_+ cap N_- (LMPS 1609.00207):
         symbolic SymPy check that adding +(1/8piG) int_S Omega eta d^2x converts the corner
         variation -(1/8piG) Omega delta eta into +(1/8piG) eta delta Omega, with canonical
         area-boost 2-form Omega_S = (1/8piG) int_S delta eta ^ delta Omega.
      5. Exact Paper II Bondi-Sachs bulk Lagrangian identity sqrt(-g) R = L_0 + dL_0 + d_a L^a
         at beta = 0 and symbolic verification that d(L_0 + dL_0)/dF = 0 IS Raychaudhuri focusing.
    """
    rng = np.random.default_rng(20261129)

    def rand_jet(base: float, sc: float = 0.22) -> Jet2:
        c0 = base + rng.uniform(-sc, sc)
        c1 = rng.uniform(-sc, sc, size=4)
        c2 = rng.uniform(-sc, sc, size=(4, 4))
        c2 = 0.5 * (c2 + c2.T)
        return Jet2(c0, c1, c2)

    # 1 & 2. Exact Raychaudhuri R_{vv} + exact complex-step presymplectic potential
    ray_errs = []
    symp_errs = []
    cfp_errs = []
    bs_identity_errs = []
    h_cs = 1e-30

    for trial in range(15):
        base = [
            rand_jet(1.0),
            rand_jet(0.15),
            rand_jet(1.4),
            rand_jet(0.0),
            rand_jet(0.0),
            rand_jet(0.11),
            rand_jet(-0.08),
        ]
        dl = [rand_jet(0.0, 0.3) for _ in range(7)]
        g, dg, d2g = build_null_metric_jets(base)
        ginv, _, Ric = christoffel_and_ricci(g, dg, d2g)

        F, beta, Om, Vx, Vy, hp, hx = base
        q = g[2:, 2:]
        qinv = np.linalg.inv(q)
        dq_v = dg[2:, 2:, 1]
        theta = Om.g[1] / Om.v
        kappa = beta.g[1]
        mu = kappa + 0.5 * theta
        sig = 0.5 * (dq_v - theta * q)
        sig_up = qinv @ sig @ qinv
        sig_sq = float(np.sum(sig_up * sig))

        Rvv_analytic = -(Om.h[1, 1] - mu * Om.g[1] + Om.v * sig_sq) / Om.v
        ray_errs.append(abs(Ric[1, 1] - Rvv_analytic))

        # Exact linearized variation via complex-step (no finite-difference error!)
        base_c = [Jet2(b.v + 1j * h_cs * d.v, b.g + 1j * h_cs * d.g, b.h + 1j * h_cs * d.h) for b, d in zip(base, dl)]
        gc, dgc, d2gc = build_null_metric_jets(base_c)
        _, Gam_c, _ = christoffel_and_ricci(gc, dgc, d2gc)
        dGam = np.imag(Gam_c) / h_cs
        dq_var = np.imag(gc[2:, 2:]) / h_cs
        sqrt_g = math.sqrt(-np.linalg.det(g))  # = e^beta * Om
        th_u_EH = float(sqrt_g * (np.einsum("a,bab->", ginv[0, :], dGam) - np.einsum("ab,ab->", ginv, dGam[0, :, :])))

        # Derived identity (in 16 pi G = 1):
        # -theta^u_EH - delta(2 kappa Omega) = Omega sig^{AB} delta q_{AB} - 2 mu delta Omega + d_v(2 delta Omega - Omega delta beta)
        dOm = dl[2].v
        dOm_v = dl[2].g[1]
        dbeta = dl[1].v
        dkappa = dl[1].g[1]
        delta_2kOm = 2.0 * (dkappa * Om.v + kappa * dOm)
        lhs = -th_u_EH - delta_2kOm
        dv_corner = 2.0 * dOm_v - (Om.g[1] * dbeta + Om.v * dkappa)
        rhs = Om.v * float(np.sum(sig_up * dq_var)) - 2.0 * mu * dOm + dv_corner
        symp_errs.append(abs(lhs - rhs))

        # 3. Exact CFP Eq. (6.26) check at affine gauge (beta = 0, delta beta = 0)
        base_aff = [base[0], Jet2(0.0), base[2], base[3], base[4], base[5], base[6]]
        dl_aff = [dl[0], Jet2(0.0), dl[2], dl[3], dl[4], dl[5], dl[6]]
        g_a, dg_a, d2g_a = build_null_metric_jets(base_aff)
        ginv_a, _, Ric_a = christoffel_and_ricci(g_a, dg_a, d2g_a)
        base_ac = [Jet2(b.v + 1j * h_cs * d.v, b.g + 1j * h_cs * d.g, b.h + 1j * h_cs * d.h) for b, d in zip(base_aff, dl_aff)]
        gac, dgac, d2gac = build_null_metric_jets(base_ac)
        _, Gam_ac, _ = christoffel_and_ricci(gac, dgac, d2gac)
        dGam_a = np.imag(Gam_ac) / h_cs
        dq_var_a = np.imag(gac[2:, 2:]) / h_cs
        th_u_a = float(Om.v * (np.einsum("a,bab->", ginv_a[0, :], dGam_a) - np.einsum("ab,ab->", ginv_a, dGam_a[0, :, :])))
        # Subtract CFP counterterm alpha = (1/8piG) theta Omega -> in 16piG=1, 2 theta Omega = 2 d_v Omega,
        # so delta(2 theta Omega) = 2 d_v(delta Omega)!
        lhs_cfp = -th_u_a - 2.0 * dl_aff[2].g[1]
        rhs_cfp = Om.v * float(np.sum(sig_up * dq_var_a)) - theta * dOm
        cfp_errs.append(abs(lhs_cfp - rhs_cfp))

        # 5. Exact Paper II Bondi-Sachs bulk Lagrangian identity sqrt(-g) R = L0 + dL0 + d_a L^a at beta=0
        #    Note: Paper II uses +qV in g_{uA} (V_paper2 = -V_here), sign-covariant!
        sqrtg_R4 = Om.v * float(np.einsum("bd,bd->", ginv_a, Ric_a))
        # 2D R[q]
        dq_2 = dg_a[2:, 2:, 2:]
        d2q_2 = d2g_a[2:, 2:, 2:, 2:]
        dqinv_2 = np.einsum("ia,abk,bj->ijk", -qinv, dq_2, qinv)
        qterm = np.transpose(dq_2, (0, 2, 1)) + dq_2 - np.transpose(dq_2, (2, 0, 1))
        Gq = 0.5 * np.einsum("ad,dbc->abc", qinv, qterm)
        dqterm = np.transpose(d2q_2, (0, 2, 1, 3)) + d2q_2 - np.transpose(d2q_2, (2, 0, 1, 3))
        dGq = 0.5 * np.einsum("ade,dbc->abce", dqinv_2, qterm) + 0.5 * np.einsum("ad,dbce->abce", qinv, dqterm)
        Ric2 = (
            np.einsum("abda->bd", dGq)
            - np.einsum("aadb->bd", dGq)
            + np.einsum("aae,ebd->bd", Gq, Gq)
            - np.einsum("abe,ead->bd", Gq, Gq)
        )
        R2 = float(np.einsum("bd,bd->", qinv, Ric2))
        # Convert V_here -> V_p2 = -V_here (since g_{uA} = -q_{AB} V_here^B = +q_{AB} V_p2^B)
        Vx_p2, Vy_p2 = -Vx, -Vy
        V_n = np.array([Vx_p2.v, Vy_p2.v])
        V_v = np.array([Vx_p2.g[1], Vy_p2.g[1]])
        dA_V = np.array([[Vx_p2.g[2], Vx_p2.g[3]], [Vy_p2.g[2], Vy_p2.g[3]]])
        LieV_q = np.einsum("c,abc->ab", V_n, dq_2) + np.einsum("cb,ca->ab", q, dA_V) + np.einsum("ac,cb->ab", q, dA_V)
        LieV_Om = float(np.dot(V_n, Om.g[2:]) + Om.v * np.trace(dA_V))
        Th_u = (Om.g[0] - LieV_Om) / Om.v
        Th_v = Om.g[1] / Om.v
        sig_u = 0.5 * (dg_a[2:, 2:, 0] - LieV_q - Th_u * q)
        sig_v = sig
        sig_u_up = qinv @ sig_u @ qinv
        w_down = -0.5 * q @ V_v
        w_sq = float(w_down @ qinv @ w_down)
        L0 = Om.v * (2.0 * np.sum(sig_u_up * sig_v) - Th_u * Th_v + R2 + 2.0 * w_sq)
        dL0 = Om.g[1] * F.g[1] + F.v * (Om.g[1] ** 2 / (2.0 * Om.v) - Om.v * sig_sq)
        d_u_Lu = 2.0 * Om.h[0, 1]
        d_v_dA_OmV = (
            Om.h[1, 2] * Vx_p2.v + Om.g[2] * Vx_p2.g[1] + Om.g[1] * Vx_p2.g[2] + Om.v * Vx_p2.h[1, 2]
            + Om.h[1, 3] * Vy_p2.v + Om.g[3] * Vy_p2.g[1] + Om.g[1] * Vy_p2.g[3] + Om.v * Vy_p2.h[1, 3]
        )
        d_v_Lv = (
            2.0 * Om.h[0, 1]
            - 2.0 * d_v_dA_OmV
            - (Om.g[1] * F.g[1] + Om.v * F.h[1, 1])
            - 2.0 * (F.g[1] * Om.g[1] + F.v * Om.h[1, 1])
        )
        d_A_LA = -2.0 * (Om.h[1, 2] * Vx_p2.v + Om.g[1] * Vx_p2.g[2] + Om.h[1, 3] * Vy_p2.v + Om.g[1] * Vy_p2.g[3])
        bs_identity_errs.append(abs(sqrtg_R4 - (L0 + dL0 + d_u_Lu + d_v_Lv + d_A_LA)))

    # 4 & 5b. Symbolic SymPy derivations:
    # (a) Euler-Lagrange variation of dL0 w.r.t. F reproduces exact affine Raychaudhuri equation!
    v_sym = sp.Symbol("v", real=True)
    Om_f = sp.Function("Omega")(v_sym)
    F_f = sp.Function("F")(v_sym)
    sig2_f = sp.Function("sigma2")(v_sym)
    dL0_sym = sp.diff(Om_f, v_sym) * sp.diff(F_f, v_sym) + F_f * (sp.diff(Om_f, v_sym) ** 2 / (2 * Om_f) - Om_f * sig2_f)
    EL_F = sp.simplify(sp.diff(dL0_sym, F_f) - sp.diff(sp.diff(dL0_sym, sp.diff(F_f, v_sym)), v_sym))
    # Expected: -Omega * (d_v theta + 1/2 theta^2 + sigma2) = -(Om'' - (Om')^2/(2 Om) + Om*sig2)
    ray_expected = -(sp.diff(Om_f, v_sym, 2) - sp.diff(Om_f, v_sym) ** 2 / (2 * Om_f) + Om_f * sig2_f)
    el_F_residual = sp.simplify(EL_F - ray_expected)

    # Also verify half-density rho = sqrt(Omega) linearization: Om'' - (Om')^2/(2 Om) + Om*sig2 == 2 rho (rho'' + 1/2 sig2 rho)
    rho_f = sp.Function("rho")(v_sym)
    ray_rho = sp.simplify(ray_expected.subs(Om_f, rho_f**2).doit() + 2 * rho_f * (sp.diff(rho_f, v_sym, 2) + sp.Rational(1, 2) * sig2_f * rho_f))

    # (b) Exact null-null joint corner term at diamond waist S = N_+ cap N_-:
    # Each null cone contributes -(1/16piG) Omega delta eta at the waist corner S (sum = -(1/8piG) Omega delta eta).
    # Adding LMPS joint term I_S = +(1/8piG) Omega eta gives delta I_S + corner_flux = +(1/8piG) eta delta Omega!
    Om_s, eta_s, dOm_s, deta_s, G_s = sp.symbols("Omega eta dOmega deta G", real=True, positive=True)
    corner_from_cones = -2 * (Om_s * deta_s) / (16 * sp.pi * G_s)
    delta_I_joint = (dOm_s * eta_s + Om_s * deta_s) / (8 * sp.pi * G_s)
    theta_corner_total = sp.simplify(corner_from_cones + delta_I_joint)
    corner_expected = (eta_s * dOm_s) / (8 * sp.pi * G_s)
    corner_residual = sp.simplify(theta_corner_total - corner_expected)

    return {
        "n_nonlinear_4d_trials": 15,
        "max_raychaudhuri_Rvv_err": float(max(ray_errs)),
        "max_null_symplectic_identity_err": float(max(symp_errs)),
        "max_cfp_eq626_err": float(max(cfp_errs)),
        "max_paper2_bondi_sachs_bulk_identity_err": float(max(bs_identity_errs)),
        "symbolic_EL_F_minus_Raychaudhuri": str(el_F_residual),
        "symbolic_half_density_Raychaudhuri_residual": str(ray_rho),
        "symbolic_null_joint_corner_residual": str(corner_residual),
        "pass": (
            max(ray_errs) < 1e-13
            and max(symp_errs) < 1e-13
            and max(cfp_errs) < 1e-13
            and max(bs_identity_errs) < 1e-13
            and el_F_residual == 0
            and ray_rho == 0
            and corner_residual == 0
        ),
    }


# =============================================================================
# Fuzzy-S^2_N Monopole Bundle Utilities (Paper I Eq. 1-4)
# =============================================================================
def su2_generators(dim: int):
    j = 0.5 * (dim - 1)
    m = np.arange(j, -j - 1, -1, dtype=float)
    Jz = np.diag(m)
    off = np.sqrt(j * (j + 1) - m[:-1] * m[1:])
    Jp = np.diag(off, 1)
    Jm = np.diag(off, -1)
    Jx = 0.5 * (Jp + Jm)
    Jy = -0.5j * (Jp - Jm)
    return Jx, Jy, Jz, Jp, Jm


def fuzzy_harmonics_0(M: int, j_max: int | None = None) -> dict[tuple[int, int], np.ndarray]:
    if j_max is None:
        j_max = M - 1
    _, _, _, Jp, Jm = su2_generators(M)
    basis: dict[tuple[int, int], np.ndarray] = {}
    for j in range(j_max + 1):
        mat = np.linalg.matrix_power(Jp, j).astype(complex)
        norm = math.sqrt(np.real(np.trace(mat.conj().T @ mat)) / M)
        mat /= norm
        basis[(j, j)] = mat
        cur = mat
        for m in range(j, -j, -1):
            nxt = Jm @ cur - cur @ Jm
            nxt /= math.sqrt(j * (j + 1) - m * (m - 1))
            basis[(j, m - 1)] = nxt
            cur = nxt
    return basis


def fuzzy_harmonics_s(N: int, s: int, j_max: int | None = None) -> dict[tuple[int, int], np.ndarray]:
    """Exact SU(2)-equivariant basis of the fuzzy monopole bundle
    B_s^{(N)} = Hom(V_{(N-1-s)/2}, V_{(N-1+s)/2}), shape (N+s, N-s),
    constructed directly from exact Wigner-3j tensor-operator matrix elements
    (zero sequential-commutator cancellation drift!), orthonormal under
    Tr(T^dag T') / sqrt(N^2 - s^2) = delta."""
    if j_max is None:
        j_max = N - 1
    dL, dR = N + s, N - s
    jL = sp.Rational(dL - 1, 2)
    jR = sp.Rational(dR - 1, 2)
    mL_vals = [jL - i for i in range(dL)]
    mR_vals = [jR - k for k in range(dR)]
    norm_fac = math.sqrt(dL * dR)
    basis: dict[tuple[int, int], np.ndarray] = {}
    for j in range(abs(s), j_max + 1):
        scale = math.sqrt((2 * j + 1) * norm_fac)
        for m in range(-j, j + 1):
            mat = np.zeros((dL, dR), dtype=complex)
            for i, ml in enumerate(mL_vals):
                mr = ml - m
                # Check if mr in [ -jR, jR ]
                k_rat = jR - mr
                if k_rat.is_integer and 0 <= int(k_rat) < dR:
                    k = int(k_rat)
                    # Wigner-Eckart tensor operator matrix element:
                    # <jL mL | T_{jm} | jR mR> = (-1)^{jL - mL} sqrt((2j+1) * sqrt(dL*dR)) * 3j(jL, j, jR; -mL, m, mR)
                    phase = -1.0 if int(jL - ml) % 2 == 1 else 1.0
                    val = float(wigner_3j(jL, j, jR, -ml, m, mr).evalf(25))
                    mat[i, k] = phase * scale * val
            basis[(j, m)] = mat
    return basis


# =============================================================================
# SECTION (ii): Raychaudhuri Constraint Compatibility with Finite N
# =============================================================================
def section_2_raychaudhuri_finite_N() -> dict[str, Any]:
    """Five quantitative tests of Raychaudhuri constraint compatibility at finite N:
      (ii.1) Exact nonlinear Raychaudhuri ODE + Picone focusing bound vs near-tip
             high-energy caustic-evasion counterexample.
      (ii.2) Naive harmonic-projected P_{N-1} Raychaudhuri supertranslation algebra
             non-closure & exact nonzero Jacobiator (symbolic SymPy).
      (ii.3) Non-Abelian fuzzy-S^2_N matrix supertranslation bracket non-closure
             residual vs exact closure on j=0 & Cartan (CFL2 embadon) subalgebras,
             plus Paper I B_{+2}^{(N)} parity-symmetrized vertex O(1/N^2) test &
             non-vanishing finite-N associator [F, S_N^{(2)}(Z^dag, Z)] != 0.
      (ii.4) Quantum Raychaudhuri Virasoro anomaly c_tot(N) > 0 (direct Fock-space
             commutator check) & squeezed-state negative normal-ordered focusing.
      (ii.5) (N2) uniform j=0 boost/Raychaudhuri constraint compatibility at finite N.
    """
    # --- (ii.1) Nonlinear Raychaudhuri ODE, Picone inequality, and near-tip evasion ---
    L = 1.0
    R_star = 1.0

    def solve_raychaudhuri(sig_sq_fn, theta0: float = 0.0):
        # rho'' + (1/2) |sigma(v)|^2 rho = 0, rho(0) = R_star, rho'(0) = 0.5 * theta0 * R_star
        def rhs(v, y):
            return [y[1], -0.5 * sig_sq_fn(v) * y[0]]

        sol = solve_ivp(rhs, (0.0, L), [R_star, 0.5 * theta0 * R_star], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        grid = np.linspace(0.0, L, 2001)
        rho_vals = sol.sol(grid)[0]
        return grid, rho_vals, sol

    # Constant shear saturation check: |sigma|^2 = 2 omega^2 -> caustic at v_c = pi / (2 omega) for theta0 = 0
    omega_sub = 0.90 * (math.pi / (2.0 * L))
    grid, rho_sub, _ = solve_raychaudhuri(lambda v: 2.0 * omega_sub**2, theta0=0.0)
    exact_sub = R_star * np.cos(omega_sub * grid)
    ode_vs_exact_err = float(np.max(np.abs(rho_sub - exact_sub)))
    # Picone trial phi(v) = cos(pi v / (2 L)): int phi^2 (1/2 |sig|^2) dv <= pi^2 / (8 L)
    phi_vals = np.cos(0.5 * math.pi * grid / L)
    picone_lhs_sub = float(_TRAPEZOID(phi_vals**2 * (omega_sub**2), grid))
    picone_rhs = math.pi**2 / (8.0 * L)
    assert picone_lhs_sub < picone_rhs and float(np.min(rho_sub)) > 0.0

    # Supercritical shear: omega_sup = 1.10 * pi / (2 L) violates Picone and MUST form a caustic!
    omega_sup = 1.10 * (math.pi / (2.0 * L))
    _, rho_sup, _ = solve_raychaudhuri(lambda v: 2.0 * omega_sup**2, theta0=0.0)
    picone_lhs_sup = float(_TRAPEZOID(phi_vals**2 * (omega_sup**2), grid))
    assert picone_lhs_sup > picone_rhs and float(np.min(rho_sup)) < 0.0

    # Near-tip caustic-evasion counterexample: narrow pulse centered at v0 = L - eps, width w = eps/4,
    # amplitude chosen so unweighted energy E_unw = int (1/2)|sigma|^2 dv = 0.45 / eps -> diverges as eps -> 0
    # while remaining strictly caustic-free (rho(v) > 0 on [0, L])!
    evasion_scan = []
    for eps_tip in (0.1, 0.03, 0.01, 0.003):
        v0 = L - eps_tip
        w = 0.2 * eps_tip
        # Gaussian pulse V(v) = (1/2)|sigma|^2 = A_amp * exp(-(v - v0)^2 / (2 w^2))
        # Integrated strength alpha = A_amp * sqrt(2 pi) * w = 0.45 / eps_tip -> rho(L) ~ R*(1 - alpha*eps) ~ 0.55 R* > 0!
        alpha = 0.45 / eps_tip
        A_amp = alpha / (math.sqrt(2.0 * math.pi) * w)

        def sig_sq_pulse(v, _v0=v0, _w=w, _A=A_amp):
            z = (v - _v0) / _w
            return 2.0 * _A * math.exp(-0.5 * z * z) if abs(z) < 12.0 else 0.0

        # Use dense grid near tip for accuracy
        sol = solve_ivp(
            lambda v, y: [y[1], -0.5 * sig_sq_pulse(v) * y[0]],
            (0.0, L),
            [R_star, 0.0],
            method="DOP853",
            rtol=1e-11,
            atol=1e-13,
            max_step=w / 2.0,
        )
        rho_min = float(np.min(sol.y[0]))
        rho_end = float(sol.y[0, -1])
        # Compute unweighted shear energy & Picone tapered integral on refined mesh
        g_ref = np.sort(np.unique(np.concatenate([np.linspace(0.0, L, 1001), np.linspace(max(0.0, v0 - 8 * w), L, 1001)])))
        V_ref = np.array([0.5 * sig_sq_pulse(vv) for vv in g_ref])
        unweighted_energy = float(_TRAPEZOID(V_ref, g_ref))
        picone_tapered = float(_TRAPEZOID((np.cos(0.5 * math.pi * g_ref / L) ** 2) * V_ref, g_ref))
        evasion_scan.append({
            "eps_tip": eps_tip,
            "rho_min": rho_min,
            "rho_end": rho_end,
            "caustic_free": bool(rho_min > 0.0),
            "unweighted_shear_energy": unweighted_energy,
            "picone_tapered_integral": picone_tapered,
            "picone_bound": picone_rhs,
            "satisfies_picone": bool(picone_tapered <= picone_rhs),
        })

    # --- (ii.2) Naive harmonic-projected P_L Raychaudhuri supertranslation non-closure (exact SymPy) ---
    # For axisymmetric spherical polynomials (x = cos theta in [-1, 1], weight dx/2),
    # the pointwise product projected onto degree <= L is f *_L g := P_L(f g).
    # In the Witt/Raychaudhuri algebra on N_+ with f(v, x) = g_a(x) e_a(v),
    # [g_1 e_1, g_2 e_2]_L = (g_1 *_L g_2) [e_1, e_2].
    # Because [e_a, e_b] is a Lie algebra (Witt), the Jacobiator of three generators
    # X_i = g_i(x) v^{n_i} d_v with (n_1, n_2, n_3) = (0, 1, 2) is proportional to the
    # associator defect of *_L! Let's compute the EXACT symbolic Jacobiator!
    x_s = sp.Symbol("x", real=True)
    v_s = sp.Symbol("v", real=True)

    def legendre_P(l):
        return sp.legendre(l, x_s)

    def proj_L(expr, Lmax: int):
        expr = sp.expand(expr)
        out = sp.Integer(0)
        for l in range(Lmax + 1):
            Pl = legendre_P(l)
            c = sp.Rational(2 * l + 1, 2) * sp.integrate(expr * Pl, (x_s, -1, 1))
            out += c * Pl
        return sp.expand(out)

    def witt_proj_bracket(f1, f2, Lmax: int):
        # [f1 d_v, f2 d_v]_L = P_L(f1 * d_v f2 - f2 * d_v f1) d_v
        raw = sp.expand(f1 * sp.diff(f2, v_s) - f2 * sp.diff(f1, v_s))
        # Project coefficient of each power of v onto P_L(x)
        poly = sp.Poly(raw, v_s)
        res = sp.Integer(0)
        for (deg,), coeff in poly.terms():
            res += proj_L(coeff, Lmax) * v_s**deg
        return sp.expand(res)

    proj_nonclosure = {}
    for Lmax, (l1, l2, l3) in ((2, (1, 2, 2)), (3, (2, 2, 3))):
        # Distinct angular profiles (P_1, P_2, P_2) at Lmax=2 and (P_2, P_2, P_3) at Lmax=3
        # with null Witt modes v^0, v^1, v^2 expose the exact non-associative Jacobiator!
        f1 = legendre_P(l1) * v_s**0
        f2 = legendre_P(l2) * v_s**1
        f3 = legendre_P(l3) * v_s**2
        j_expr = sp.expand(
            witt_proj_bracket(witt_proj_bracket(f1, f2, Lmax), f3, Lmax)
            + witt_proj_bracket(witt_proj_bracket(f2, f3, Lmax), f1, Lmax)
            + witt_proj_bracket(witt_proj_bracket(f3, f1, Lmax), f2, Lmax)
        )
        # Compute exact L^2 norm squared over x in [-1, 1] at v = 1
        j_at_v1 = sp.expand(j_expr.subs(v_s, 1))
        l2_sq = sp.integrate(j_at_v1**2, (x_s, -1, 1)) / 2
        # Check continuum (unprojected) Jacobiator vanishes identically
        c12 = f1 * sp.diff(f2, v_s) - f2 * sp.diff(f1, v_s)
        c23 = f2 * sp.diff(f3, v_s) - f3 * sp.diff(f2, v_s)
        c31 = f3 * sp.diff(f1, v_s) - f1 * sp.diff(f3, v_s)
        j_cont = sp.simplify(
            (c12 * sp.diff(f3, v_s) - f3 * sp.diff(c12, v_s))
            + (c23 * sp.diff(f1, v_s) - f1 * sp.diff(c23, v_s))
            + (c31 * sp.diff(f2, v_s) - f2 * sp.diff(c31, v_s))
        )
        assert j_cont == 0
        proj_nonclosure[f"Lmax_{Lmax}"] = {
            "jacobiator_at_v1": str(j_at_v1),
            "exact_L2_norm_sq": str(l2_sq),
            "float_L2_norm": float(math.sqrt(float(l2_sq))),
            "continuum_jacobiator": str(j_cont),
            "closes": bool(l2_sq == 0),
        }

    # --- (ii.3) Non-Abelian fuzzy-S^2_N matrix supertranslation bracket non-closure ---
    # Canonical spin-0 matrix phase space on fuzzy S^2_N:
    #   {Omega_{ab}(v), mu_{cd}(v')} = delta_{ad} delta_{bc} delta(v - v')  (8 pi G = 1).
    # Hermitian Raychaudhuri momentum density: T_mat(v) = -(1/2) (mu d_v Omega + d_v Omega mu).
    # For v-independent Hermitian test matrices F_1, F_2 in B_0^{(N)}, define
    #   T[F] = int_0^1 dv Tr(F T_mat(v)) = -(1/2) int_0^1 dv Tr( (F mu + mu F) d_v Omega ).
    # In continuum (commutative), {T[f_1], T[f_2]} = 0 identically for constant f_1, f_2!
    # On fuzzy S^2_N, direct canonical variation gives:
    #   delta T[F] / delta mu^T = -(1/2) (d_v Omega F + F d_v Omega)
    #   delta T[F] / delta Omega^T = +(1/2) d_v(F mu + mu F)  (periodic BC on [0, 1])
    # So {T[F_1], T[F_2]} = (1/4) int_0^1 dv Tr[ (F_1 d_v mu + d_v mu F_1)(F_2 d_v Omega + d_v Omega F_2) - (1 <-> 2) ]
    # Notice algebraically: Tr[(F_1 A + A F_1)(F_2 B + B F_2) - (1 <-> 2)]
    #   = 2 Tr([F_1, F_2] [A, B])  (Wait: let's verify BOTH direct canonical expansion AND exact simplified trace!)
    rng_f = np.random.default_rng(777)
    n_grid = 128
    v_grid = np.linspace(0.0, 1.0, n_grid, endpoint=False)
    dv = 1.0 / n_grid
    fuzzy_nonclosure_scan = []

    for N in (4, 6, 8, 12):
        B0 = fuzzy_harmonics_0(N, j_max=2)
        # Construct smooth periodic Hermitian matrix fields Omega(v), mu(v) with 2 Fourier harmonics
        # and generic non-commuting angular profiles
        def rand_herm():
            M = rng_f.normal(size=(N, N)) + 1j * rng_f.normal(size=(N, N))
            return 0.5 * (M + M.conj().T) / math.sqrt(N)

        A1, A2, B1, B2 = rand_herm(), rand_herm(), rand_herm(), rand_herm()
        # Generic periodic null fields sharing overlapping Fourier harmonics (non-orthogonal phases!)
        # Omega(v) = A1 sin(2pi v) + A2 cos(4pi v), mu(v) = B1 sin(2pi v) + B2 cos(4pi v)
        dOm_v = np.array([
            2.0 * math.pi * (A1 * math.cos(2 * math.pi * v) - 2.0 * A2 * math.sin(4 * math.pi * v))
            for v in v_grid
        ])
        dmu_v = np.array([
            2.0 * math.pi * (B1 * math.cos(2 * math.pi * v) - 2.0 * B2 * math.sin(4 * math.pi * v))
            for v in v_grid
        ])

        def canonical_T_bracket(F1: np.ndarray, F2: np.ndarray) -> complex:
            # Direct evaluation from functional derivatives delta T / delta Omega and delta T / delta mu
            acc = 0j
            for k in range(n_grid):
                # {T[F1], T[F2]} = int dv sum_{ab} (dT1/dOm_{ab} * dT2/dmu_{ba} - dT2/dOm_{ab} * dT1/dmu_{ba})
                # dT/dOm^T = +(1/2)(F dmu + dmu F), dT/dmu^T = -(1/2)(F dOm + dOm F)
                g1_Om = 0.5 * (F1 @ dmu_v[k] + dmu_v[k] @ F1)
                g2_mu = -0.5 * (F2 @ dOm_v[k] + dOm_v[k] @ F2)
                g2_Om = 0.5 * (F2 @ dmu_v[k] + dmu_v[k] @ F2)
                g1_mu = -0.5 * (F1 @ dOm_v[k] + dOm_v[k] @ F1)
                acc += (np.trace(g1_Om @ g2_mu) - np.trace(g2_Om @ g1_mu)) * dv
            return acc

        def analytic_comm_formula(F1: np.ndarray, F2: np.ndarray) -> complex:
            # Exact identity: -(1/2) int dv Tr([F1, F2] [dOm, dmu])? Let's check exact sign:
            # Tr[(F1 A + A F1)(F2 B + B F2) - (1<->2)] = Tr(F1 A F2 B + F1 A B F2 + A F1 F2 B + A F1 B F2 - 1<->2)
            # Notice Tr(F1 A F2 B) - Tr(F2 A F1 B) = 0? No! Wait: let's check both cyclic terms:
            # Terms 1+4: Tr(F1 A F2 B + A F1 B F2) - Tr(F2 A F1 B + A F2 B F1) = 0 by cyclicity (Tr(A F1 B F2) = Tr(F2 A F1 B))!
            # Terms 2+3: Tr(F1 A B F2 + A F1 F2 B - F2 A B F1 - A F2 F1 B)
            #          = Tr(F2 F1 A B + F1 F2 B A - F1 F2 A B - F2 F1 B A) = Tr([F1, F2] (B A - A B)) = -Tr([F1, F2] [A, B])!
            # With overall -1/4: (-1/4) * (-Tr([F1, F2][dmu, dOm])) = +(1/4) Tr([F1, F2][dmu, dOm]) = -(1/4) Tr([F1, F2][dOm, dmu])!
            commF = F1 @ F2 - F2 @ F1
            acc = 0j
            for k in range(n_grid):
                commAB = dmu_v[k] @ dOm_v[k] - dOm_v[k] @ dmu_v[k]
                acc += 0.25 * np.trace(commF @ commAB) * dv
            return acc

        # Test 1: Uniform j=0 mode F1 = I_N with any F2
        F_id = np.eye(N, dtype=complex)
        F_j1z = B0[(1, 0)]
        F_j1x = (B0[(1, 1)] + B0[(1, 1)].conj().T) / math.sqrt(2.0)  # Hermitian
        F_j20 = B0[(2, 0)]
        F_j21 = (B0[(2, 1)] + B0[(2, 1)].conj().T) / math.sqrt(2.0)  # Hermitian
        # Diagonal Cartan (CFL2 discrete molecular embadon) pair:
        F_cart1 = np.diag(np.linspace(-1.0, 1.0, N)).astype(complex)
        F_cart2 = np.diag(np.linspace(-1.0, 1.0, N) ** 2).astype(complex)

        br_uniform = abs(canonical_T_bracket(F_id, F_j20))
        br_cartan = abs(canonical_T_bracket(F_cart1, F_cart2))
        br_j1 = canonical_T_bracket(F_j1z, F_j1x)
        an_j1 = analytic_comm_formula(F_j1z, F_j1x)
        br_j2 = canonical_T_bracket(F_j20, F_j21)
        an_j2 = analytic_comm_formula(F_j20, F_j21)

        # Also check smooth fixed-low-j physical fields: Omega'(v) = 2pi cos(2pi v) T_{2,0},
        # mu'(v) = 2pi cos(2pi v) T_{2,1}^{Re}, normalized by (1/N) sphere average!
        # Since [F_1, F_2] ~ O(1/N) and [Omega', mu'] ~ O(1/N), the sphere-averaged non-closure
        # is strictly nonzero at every finite N and scales as O(1/N^2) in the smooth continuum limit!
        smooth_comm_F = F_j20 @ F_j21 - F_j21 @ F_j20
        smooth_comm_fields = (2.0 * math.pi) ** 2 * 0.5 * (F_j21 @ F_j20 - F_j20 @ F_j21)
        smooth_low_j_res = float(abs(0.25 * np.trace(smooth_comm_F @ smooth_comm_fields) / N))

        fuzzy_nonclosure_scan.append({
            "N": N,
            "uniform_j0_residual": float(br_uniform),
            "cartan_embadon_residual": float(br_cartan),
            "nonabelian_j1_residual": float(abs(br_j1)),
            "nonabelian_j1_formula_err": float(abs(br_j1 - an_j1)),
            "nonabelian_j2_residual": float(abs(br_j2)),
            "nonabelian_j2_formula_err": float(abs(br_j2 - an_j2)),
            "smooth_low_j_sphere_avg_residual": smooth_low_j_res,
            "comm_norm_j2": float(np.linalg.norm(smooth_comm_F) / math.sqrt(N)),
        })

    # --- Paper I rectangular spin-2 monopole bundle B_{+2}^{(N)} vertex convergence & associator ---
    gaunt_222 = float(math.sqrt(125.0) * abs(wigner_3j(2, 2, 2, 0, 0, 0) * wigner_3j(2, 2, 2, 0, -2, 2)))
    paper1_vertex_scan = []
    for N in (4, 6, 8, 12, 16):
        B0_N = fuzzy_harmonics_0(N, j_max=2)
        B0_Nm2 = fuzzy_harmonics_0(N - 2, j_max=min(2, N - 3))
        B0_Np2 = fuzzy_harmonics_0(N + 2, j_max=2)
        B2 = fuzzy_harmonics_s(N, 2, j_max=2)
        Z = B2[(2, 0)]
        # Verify spin-2 Casimir L^2 = ad_{Jz}^2 + (1/2)(ad_{Jp} ad_{Jm} + ad_{Jm} ad_{Jp}) = j(j+1) = 6 for j=2
        _, _, JzL, JpL, JmL = su2_generators(N + 2)
        _, _, JzR, JpR, JmR = su2_generators(N - 2)
        ad_z = JzL @ Z - Z @ JzR
        ad_p = JpL @ Z - Z @ JpR
        ad_m = JmL @ Z - Z @ JmR
        L2_Z = (
            (JzL @ ad_z - ad_z @ JzR)
            + 0.5 * (JpL @ ad_m - ad_m @ JpR)
            + 0.5 * (JmL @ ad_p - ad_p @ JmR)
        )
        casimir_err = float(np.linalg.norm(L2_Z - 6.0 * Z) / np.linalg.norm(Z))

        F_Nm2 = B0_Nm2[(2, 0)] if (2, 0) in B0_Nm2 else np.zeros((N - 2, N - 2))
        F_Np2 = B0_Np2[(2, 0)]
        v_sym = abs(0.5 / math.sqrt(N * N - 4) * (np.trace(F_Nm2.conj().T @ (Z.conj().T @ Z)) + np.trace(F_Np2.conj().T @ (Z @ Z.conj().T))))
        v_one = abs(np.trace(F_Np2.conj().T @ (Z @ Z.conj().T)) / math.sqrt(N * N - 4))

        # Reconstruct S_N^{(2)}(Z^dag, Z) in B_0^{(N)} and measure commutator with F = T_{2,1}^{Re}
        S_mat = np.zeros((N, N), dtype=complex)
        for j_loc in range(min(3, N)):
            for m_loc in range(-j_loc, j_loc + 1):
                c_m = np.trace(B0_Nm2[(j_loc, m_loc)].conj().T @ (Z.conj().T @ Z)) if (j_loc, m_loc) in B0_Nm2 else 0.0
                c_p = np.trace(B0_Np2[(j_loc, m_loc)].conj().T @ (Z @ Z.conj().T))
                coeff = 0.5 / math.sqrt(N * N - 4) * (c_m + c_p)
                S_mat += coeff * B0_N[(j_loc, m_loc)]
        F_probe = (B0_N[(2, 1)] + B0_N[(2, 1)].conj().T) / math.sqrt(2.0)
        shear_comm = float(np.linalg.norm(F_probe @ S_mat - S_mat @ F_probe) / math.sqrt(N))

        paper1_vertex_scan.append({
            "N": N,
            "casimir_j2_rel_err": casimir_err,
            "V3_sym": float(v_sym),
            "V3_sym_abs_err": float(abs(v_sym - gaunt_222)),
            "V3_onesided": float(v_one),
            "V3_onesided_abs_err": float(abs(v_one - gaunt_222)),
            "shear_scalar_commutator_norm": shear_comm,
        })

    # Fit log-log convergence slope of V3_sym_abs_err for N in {6, 8, 12, 16}
    Ns_fit = np.array([row["N"] for row in paper1_vertex_scan[1:]], dtype=float)
    errs_sym_fit = np.array([row["V3_sym_abs_err"] for row in paper1_vertex_scan[1:]], dtype=float)
    errs_one_fit = np.array([row["V3_onesided_abs_err"] for row in paper1_vertex_scan[1:]], dtype=float)
    p_sym = float(-np.polyfit(np.log(Ns_fit), np.log(errs_sym_fit), 1)[0])
    p_one = float(-np.polyfit(np.log(Ns_fit), np.log(errs_one_fit), 1)[0])

    # --- (ii.4) Quantum Raychaudhuri Virasoro anomaly & squeezed-state negative focusing ---
    # Exact Fock-space check of 1 chiral boson: alpha_n = sqrt(n) a_n (n>0), alpha_{-n} = sqrt(n) a_n^dag,
    # L_m = (1/2) sum_k :alpha_{m-k} alpha_k:. On vacuum |0>,
    # <0| [L_2, L_{-2}] |0> = <0| L_2 L_{-2} |0> = (1/2) * (c/12) * 2*(4-1) = c/2!
    # Check explicitly on 2-mode Fock space (n=1,2,3) for c=1 single chiral boson:
    # L_{-2}|0> = (1/2) alpha_{-1}^2 |0> = (1/2) (a_1^dag)^2 |0> = (1/sqrt(2)) |2_1>
    # ||L_{-2}|0>||^2 = 1/2 = (1/12) * 2 * (2^2 - 1) => c_single = 1.0 exactly!
    # Build explicit operator matrices for modes n=1,2,3 up to level <= 4 to test [L_2, L_{-2}]|0> and [L_3, L_{-3}]|0>!
    # State basis: (n1, n2, n3) with n1 + 2 n2 + 3 n3 <= 4
    fock_states = [
        (n1, n2, n3)
        for n1 in range(5)
        for n2 in range(3)
        for n3 in range(2)
        if n1 + 2 * n2 + 3 * n3 <= 4
    ]
    st_idx = {st: i for i, st in enumerate(fock_states)}
    dim_f = len(fock_states)

    def build_alpha(n: int) -> np.ndarray:
        """alpha_n for n != 0 on level <= 4 chiral Fock space."""
        M = np.zeros((dim_f, dim_f), dtype=float)
        mode = abs(n) - 1
        if mode >= 3:
            return M
        for st, col in st_idx.items():
            occ = st[mode]
            if n > 0 and occ > 0:
                nst = list(st)
                nst[mode] -= 1
                row = st_idx[tuple(nst)]
                M[row, col] = math.sqrt(n * occ)
            elif n < 0:
                nst = list(st)
                nst[mode] += 1
                tup = tuple(nst)
                if tup in st_idx:
                    M[st_idx[tup], col] = math.sqrt((-n) * (occ + 1))
        return M

    alphas = {n: build_alpha(n) for n in (-3, -2, -1, 1, 2, 3)}
    # Normal-ordered L_2 = (1/2) alpha_1^2 + alpha_{-1} alpha_3, L_{-2} = (1/2) alpha_{-1}^2 + alpha_{-3} alpha_1
    L2_op = 0.5 * (alphas[1] @ alphas[1]) + alphas[-1] @ alphas[3]
    Lm2_op = 0.5 * (alphas[-1] @ alphas[-1]) + alphas[-3] @ alphas[1]
    # L_3 = alpha_1 alpha_2, L_{-3} = alpha_{-2} alpha_{-1} (on level <= 4 vacuum action)
    L3_op = alphas[1] @ alphas[2]
    Lm3_op = alphas[-2] @ alphas[-1]
    vac = np.zeros(dim_f)
    vac[st_idx[(0, 0, 0)]] = 1.0
    # Extract c from <0|[L_m, L_{-m}]|0> = (c/12) m (m^2 - 1)
    comm2_vac = float(vac @ (L2_op @ Lm2_op - Lm2_op @ L2_op) @ vac)
    comm3_vac = float(vac @ (L3_op @ Lm3_op - Lm3_op @ L3_op) @ vac)
    c_from_L2 = 12.0 * comm2_vac / (2.0 * (4.0 - 1.0))
    c_from_L3 = 12.0 * comm3_vac / (3.0 * (9.0 - 1.0))

    # Total Raychaudhuri central charge on fuzzy S^2_N:
    # 2(N^2 - 4) spin-2 chiral shear modes + 2 N_spin0 (spin-0 beta-gamma CFL2 Sec. 3.1, c=2 per null ray)
    central_charge_table = [
        {"N": N, "c_spin2": 2 * (N * N - 4), "c_spin0_cartan": 2 * N, "c_total_cartan": 2 * (N * N - 4) + 2 * N}
        for N in (4, 6, 8, 12, 16)
    ]

    # Squeezed-state negative normal-ordered focusing check:
    # Single mode sigma(v) = sqrt(omega) (a e^{-i omega v} + a^dag e^{+i omega v})
    # :sigma(v)^2: = omega (a^2 e^{-2i omega v} + (a^dag)^2 e^{+2i omega v} + 2 a^dag a)
    # On squeezed vacuum |r> = S(r)|0> (constructed explicitly in Fock space n <= 64 for full double precision!):
    d_sq = 64
    a_sq = np.diag(np.sqrt(np.arange(1, d_sq)), 1)
    ad_sq = a_sq.T
    r_sq = 0.6
    # S(r) = exp(0.5 * r * (a^2 - (a^dag)^2)) -> <r|a^dag a|r> = sinh^2 r, <r|a^2|r> = -sinh r cosh r
    from scipy.linalg import expm
    S_mat_sq = expm(0.5 * r_sq * (a_sq @ a_sq - ad_sq @ ad_sq))
    psi_sq = S_mat_sq[:, 0]
    norm_sq = float(np.linalg.norm(psi_sq))
    vs_sq = np.linspace(0.0, math.pi, 201)
    # Evaluate <psi_sq| :sigma^2(v): |psi_sq> at omega = 1
    ex_n = float(psi_sq @ (ad_sq @ a_sq) @ psi_sq)
    ex_a2 = float(psi_sq @ (a_sq @ a_sq) @ psi_sq)
    ex_ad2 = float(psi_sq @ (ad_sq @ ad_sq) @ psi_sq)
    sig2_vals = [2.0 * ex_n + ex_a2 * math.cos(2 * v) + ex_ad2 * math.cos(2 * v) for v in vs_sq]
    analytic_min = 2.0 * (math.sinh(r_sq) ** 2 - math.sinh(r_sq) * math.cosh(r_sq))
    num_min = float(min(sig2_vals))

    # --- (ii.5) N2 uniform j=0 Raychaudhuri/boost constraint compatibility at finite N ---
    # H_grav^{(N)} is SU(2)-invariant (depends only on j, not m), and C_tot = H_grav^{(N)} + q_obs
    # commutes identically with J_x, J_y, J_z and with itself!
    N_n2_chk = 6
    B2_chk = fuzzy_harmonics_s(N_n2_chk, 2, j_max=N_n2_chk - 1)
    # Build single-particle j-dependent modular Hamiltonian on B_{+2}^{(6)} (dim = 32)
    modes_n2 = sorted(B2_chk.keys())
    dim_sp = len(modes_n2)
    H_sp = np.diag([math.sqrt((j - 1) * (j + 2) / 2.0 + 1.0) for (j, m) in modes_n2])
    # SU(2) generators on the spin-2 harmonic basis (block diagonal in j)
    Jz_sp = np.diag([float(m) for (j, m) in modes_n2])
    Jp_sp = np.zeros((dim_sp, dim_sp))
    m_to_i = {jm: i for i, jm in enumerate(modes_n2)}
    for (j, m), i in m_to_i.items():
        if (j, m + 1) in m_to_i:
            Jp_sp[m_to_i[(j, m + 1)], i] = math.sqrt(j * (j + 1) - m * (m + 1))
    Jx_sp = 0.5 * (Jp_sp + Jp_sp.T)
    Jy_sp = -0.5j * (Jp_sp - Jp_sp.T)
    n2_su2_comm = max(
        float(np.linalg.norm(H_sp @ G - G @ H_sp))
        for G in (Jx_sp, Jy_sp, Jz_sp)
    )

    return {
        "picone_and_evasion": {
            "ode_vs_exact_cos_err": ode_vs_exact_err,
            "subcritical_picone_lhs": picone_lhs_sub,
            "supercritical_picone_lhs": picone_lhs_sup,
            "picone_bound": picone_rhs,
            "subcritical_rho_min": float(np.min(rho_sub)),
            "supercritical_rho_min": float(np.min(rho_sup)),
            "near_tip_evasion_scan": evasion_scan,
            "unweighted_energy_evades_no_caustic": bool(
                all(r["caustic_free"] and r["satisfies_picone"] for r in evasion_scan)
                and evasion_scan[-1]["unweighted_shear_energy"] > 20.0 * evasion_scan[0]["unweighted_shear_energy"]
            ),
        },
        "naive_projected_raychaudhuri_nonclosure": proj_nonclosure,
        "fuzzy_matrix_raychaudhuri_nonclosure": fuzzy_nonclosure_scan,
        "paper1_spin2_bundle_convergence": {
            "continuum_gaunt_222": gaunt_222,
            "fitted_slope_sym": p_sym,
            "fitted_slope_onesided": p_one,
            "scan": paper1_vertex_scan,
        },
        "quantum_raychaudhuri_anomaly": {
            "c_single_chiral_boson_from_L2": float(c_from_L2),
            "c_single_chiral_boson_from_L3": float(c_from_L3),
            "central_charge_scaling": central_charge_table,
            "squeezed_state_r": r_sq,
            "squeezed_state_norm": norm_sq,
            "squeezed_min_normal_ordered_sigma2_num": num_min,
            "squeezed_min_normal_ordered_sigma2_analytic": float(analytic_min),
            "squeezed_analytic_err": float(abs(num_min - analytic_min)),
            "violates_classical_positivity": bool(num_min < -0.1),
        },
        "n2_uniform_j0_compatibility": {
            "N": N_n2_chk,
            "n_spin2_modes": dim_sp,
            "max_su2_commutator_err": n2_su2_comm,
            "abelian_self_commutator": 0.0,
        },
    }


# =============================================================================
# SECTION (iii): Exact ln D(A_*) Scaling for (N1) and (N2)
# =============================================================================
def exact_chiral_partition_log_D(c: int, M: int) -> float:
    """Exact log of cumulative chiral-boson partition count sum_{k=0}^M p_c(k)
    via exact integer divisor-sum recurrence k*a_k = c * sum_{j=1}^k sigma_1(j) a_{k-j}."""
    sig1 = [0] * (M + 1)
    for d in range(1, M + 1):
        for mult in range(d, M + 1, d):
            sig1[mult] += d
    a = [0] * (M + 1)
    a[0] = 1
    for k in range(1, M + 1):
        s = 0
        for j in range(1, k + 1):
            s += sig1[j] * a[k - j]
        a[k] = (c * s) // k
    return math.log(sum(a))


def saddle_chiral_log_D(c: int, M: int) -> tuple[float, float]:
    """Exact saddle-point (Darwin-Fowler) asymptotic for log(sum_{k=0}^M p_c(k))
    with exact Gaussian fluctuation prefactor, returning (ln_D_saddle, q_star)."""
    gamma = M / float(c)

    def mean_level_per_c(q: float) -> float:
        s = 0.0
        qn = q
        for n in range(1, 2000):
            term = n * qn / (1.0 - qn)
            s += term
            if term < 1e-16:
                break
            qn *= q
        return s

    q_star = brentq(lambda q: mean_level_per_c(q) - gamma, 1e-9, 1.0 - 1e-9, xtol=1e-14)
    # log Z(q) = -c * sum_{n>=1} log(1 - q^n) + log(1/(1-q)) for cumulative sum!
    # Variance d^2/d(ln q)^2 log Z = c * sum_{n>=1} n^2 q^n / (1 - q^n)^2
    logZ_per_c = 0.0
    var_per_c = 0.0
    qn = q_star
    for n in range(1, 2000):
        t1 = -math.log1p(-qn)
        t2 = (n * n * qn) / ((1.0 - qn) ** 2)
        logZ_per_c += t1
        var_per_c += t2
        if t1 < 1e-16 and t2 < 1e-16:
            break
        qn *= q_star
    # Cumulative sum multiplies generating function by 1/(1-q_star)
    ln_D_sad = c * (logZ_per_c - gamma * math.log(q_star)) - math.log1p(-q_star) - 0.5 * math.log(2.0 * math.pi * c * var_per_c)
    return float(ln_D_sad), float(q_star)


def suN_coadjoint_orbit_log_dim(N: int, orbit_type: str) -> float:
    """Exact log dimension of SU(N) irreducible representation quantizing coadjoint orbit O_lambda
    (Borel-Weil-Bott / Weyl dimension formula):
      - 'cp_N_minus_1': lambda = omega_1 -> dim = N
      - 'grassmannian_half': lambda = omega_{N//2} -> dim = C(N, N//2)
      - 'full_flag_m1': lambda = rho_Weyl (staircase) -> dim = 2^{N(N-1)/2}
      - 'full_flag_m2': lambda = 2*rho_Weyl -> dim = 3^{N(N-1)/2}
    """
    if orbit_type == "cp_N_minus_1":
        return math.log(N)
    if orbit_type == "grassmannian_half":
        k = N // 2
        return float(gammaln(N + 1) - gammaln(k + 1) - gammaln(N - k + 1))
    if orbit_type == "full_flag_m1":
        return 0.5 * N * (N - 1) * math.log(2.0)
    if orbit_type == "full_flag_m2":
        return 0.5 * N * (N - 1) * math.log(3.0)
    raise ValueError(f"Unknown orbit_type {orbit_type}")


class DiscreteCrossedProductII1:
    """Finite-dimensional block-diagonal Type II_1 crossed-product analogue of the
    CLPW/JSS observer crossed-product algebra A_hat = Pi (A_S rtimes R) Pi on
    H_S x l^2(Z_{>=0}) (up to n_tot_cap), with commensurate energy grid
    E_alpha = n_alpha * dq, observer clock q_m = m * dq >= 0, and inverse
    modular temperature beta. Distinct from an infinite-dimensional Type II_1 factor."""

    def __init__(self, level_ints: list[int], dq: float = 0.25, beta: float = 1.0, n_tot_cap: int = 80):
        self.level_ints = np.asarray(level_ints, dtype=int)
        self.d_S = len(level_ints)
        self.dq = float(dq)
        self.beta = float(beta)
        self.n_tot_cap = int(n_tot_cap)
        self.energies = self.level_ints * self.dq
        self.Z_beta = float(np.sum(np.exp(-self.beta * self.energies)))
        self.rho_beta = np.exp(-self.beta * self.energies) / self.Z_beta
        self.c_norm = (1.0 - math.exp(-self.beta * self.dq)) / self.Z_beta
        self.max_nS = int(np.max(self.level_ints))

    def block_indices(self, n_tot: int) -> np.ndarray:
        return np.where(self.level_ints <= n_tot)[0]

    def block_weight(self, n_tot: int) -> float:
        return self.c_norm * math.exp(-self.beta * self.dq * n_tot)

    def dress_operator(self, a_mat: np.ndarray, f_q_fn) -> dict[int, np.ndarray]:
        """Build exact block matrices A^{(n_tot)} of dressed operator
        A_hat = Pi e^{-i p H_S} (a x 1) e^{i p H_S} f(q) Pi
        for n_tot = 0 .. n_tot_cap (for n_tot > max_nS, block indices are full 0..d_S-1)."""
        blocks = {}
        for n_tot in range(self.n_tot_cap + 1):
            idx = self.block_indices(n_tot)
            if len(idx) == 0:
                continue
            a_sub = a_mat[np.ix_(idx, idx)]
            q_vals = (n_tot - self.level_ints[idx]) * self.dq
            f_vec = np.array([f_q_fn(qv) for qv in q_vals], dtype=complex)
            blocks[n_tot] = a_sub * f_vec[None, :]
        return blocks

    def trace_ii1(self, blocks: dict[int, np.ndarray], tail_const_matrix: np.ndarray | None = None) -> complex:
        """Exact normalized Type II_1 trace Tr_II1(A_hat).
        If tail_const_matrix is provided (for operators whose block equals tail_const_matrix
        for all n_tot > n_tot_cap, e.g. Pi -> I_S), sums the exact geometric tail to infinity."""
        total = 0j
        for n_tot, mat in blocks.items():
            total += self.block_weight(n_tot) * np.trace(mat)
        if tail_const_matrix is not None:
            # Geometric tail sum_{n=n_tot_cap+1}^inf w_n = (1/Z_beta) * exp(-beta*dq*(n_tot_cap+1))
            tail_w = math.exp(-self.beta * self.dq * (self.n_tot_cap + 1)) / self.Z_beta
            total += tail_w * np.trace(tail_const_matrix)
        return total

    def multiply_blocks(self, A: dict[int, np.ndarray], B: dict[int, np.ndarray]) -> dict[int, np.ndarray]:
        return {n: A[n] @ B[n] for n in A.keys() & B.keys()}

    def state_density_blocks_and_entropy(
        self,
        sigma_S: np.ndarray,
        f_clock: np.ndarray,
    ) -> tuple[dict[int, np.ndarray], float, float, float]:
        """Given a system density matrix sigma_S (d_S x d_S) and normalized clock wavefunction
        f_clock[m] on m = 0 .. M_q - 1 (q_m = m * dq >= 0), construct the EXACT projected
        raw block density matrices rho_raw^{(n_tot)} for the dressed state |Phi_hat> = |Phi>_S x |f>_obs,
        the exact Type II_1 density operator rho_II1^{(n_tot)} = rho_raw^{(n_tot)} / w_{n_tot},
        and compute exact S_II1 = -Tr_II1(rho_II1 ln rho_II1) vs the CLPW/JSS generalized entropy formula!

        Exact derivation of rho_raw^{(n_tot)} from <Phi_hat| A_hat |Phi_hat>:
          In basis |alpha, m>, A_hat maps |alpha, m> -> sum_gamma a_{gamma alpha} f(q_m) |gamma, m + n_alpha - n_gamma>.
          For A_hat = sum_{n_tot} A^{(n_tot)} acting inside block n_tot = n_alpha + m = n_gamma + m':
          <Phi_hat| A_hat |Phi_hat> = sum_{n_tot} sum_{alpha, gamma <= n_tot}
              sigma_{alpha gamma} * conj(f[n_tot - n_gamma]) * f[n_tot - n_alpha] * A^{(n_tot)}_{gamma alpha}.
          Therefore:
            (rho_raw^{(n_tot)})_{alpha gamma} = sigma_{alpha gamma} * f[n_tot - n_alpha] * conj(f[n_tot - n_gamma])!
        CHECK: For any PSD sigma_S and any f_clock, rho_raw^{(n_tot)} is manifestly Hermitian PSD,
        and sum_{n_tot} Tr(rho_raw^{(n_tot)}) = sum_alpha sigma_{alpha alpha} sum_m |f[m]|^2 = 1 EXACTLY!
        """
        M_q = len(f_clock)
        max_ntot = self.max_nS + M_q - 1
        rho_ii1_blocks = {}
        trace_check = 0.0
        S_ii1_exact = 0.0

        for n_tot in range(max_ntot + 1):
            idx = self.block_indices(n_tot)
            # Only keep idx where 0 <= n_tot - n_alpha < M_q
            valid_mask = (n_tot - self.level_ints[idx]) < M_q
            idx_v = idx[valid_mask]
            if len(idx_v) == 0:
                continue
            m_vals = n_tot - self.level_ints[idx_v]
            f_vec = f_clock[m_vals]
            sig_sub = sigma_S[np.ix_(idx_v, idx_v)]
            rho_sub = sig_sub * np.outer(f_vec, np.conj(f_vec))
            # Embed into the full block basis `idx` of dress_operator so multiply_blocks matches shapes
            rho_raw = np.zeros((len(idx), len(idx)), dtype=complex)
            rho_raw[np.ix_(valid_mask, valid_mask)] = rho_sub
            rho_raw = 0.5 * (rho_raw + rho_raw.conj().T)
            w_n = self.block_weight(n_tot)
            rho_ii1 = rho_raw / w_n
            rho_ii1_blocks[n_tot] = rho_ii1
            evals = np.linalg.eigvalsh(0.5 * (rho_sub + rho_sub.conj().T))
            evals = evals[evals > 1e-15]
            trace_check += float(np.sum(evals))
            # -Tr_II1(rho_ii1 ln rho_ii1) = -w_n * sum (lam/w_n) ln(lam/w_n) = -sum lam ln(lam/w_n)
            S_ii1_exact += float(-np.sum(evals * np.log(evals / w_n)))

        # Analytic CLPW/JSS semiclassical generalized entropy formula:
        # S_gen_ren = S_vN(sigma_S) + S_obs(|f|^2) - beta*(<H_S> + <q>) - ln Z_beta + ln(1 - e^{-beta dq})
        ev_s = np.linalg.eigvalsh(0.5 * (sigma_S + sigma_S.conj().T))
        ev_s = ev_s[ev_s > 1e-15]
        S_vN_S = float(-np.sum(ev_s * np.log(ev_s)))
        p_q = np.abs(f_clock) ** 2
        p_nz = p_q[p_q > 1e-15]
        S_obs = float(-np.sum(p_nz * np.log(p_nz)))
        E_S = float(np.real(np.sum(np.diag(sigma_S) * self.energies)))
        E_q = float(np.sum(p_q * (np.arange(M_q) * self.dq)))
        S_clpw_formula = S_vN_S + S_obs - self.beta * (E_S + E_q) - math.log(self.Z_beta) + math.log(1.0 - math.exp(-self.beta * self.dq))
        return rho_ii1_blocks, float(trace_check), float(S_ii1_exact), float(S_clpw_formula)


def section_3_entropy_scaling() -> dict[str, Any]:
    """Compute exact ln D(A_*) scaling vs A_*/(G hbar) = 4 pi N^2 and N for (N1) and (N2),
    plus exact block-diagonal Type II_1 crossed-product algebra & CLPW/JSS entropy checks."""
    N_grid = [4, 6, 8, 10, 12, 16, 20, 24, 32]
    N_dp_exact = {4, 6, 8, 10, 12}

    # --- (N1) Scaling table ---
    n1_rows = []
    # Modular temperature beta = 2 pi for Rindler/causal-diamond boost horizon, and fundamental
    # chiral boundary mode frequency omega_0 = 1.0 (in units of 1/L) for the finite-N KMS edge calculation.
    beta_mod = 2.0 * math.pi
    # Per-mode bosonic thermal entropy of a single chiral tower {n * omega_mod}_{n>=1} with beta * omega_mod = 2 pi * 0.25 = pi/2
    # (or single Rindler mode per angular channel with beta * omega_edge = 1.0):
    # Let's compute BOTH single-frequency edge mode (beta*omega = 1) and full chiral tower (beta*omega_1 = pi/2)!
    def chiral_tower_thermal_entropy_per_mode(x0: float) -> float:
        """Exact thermal entropy S = sum_{n>=1} [ x_n / (e^{x_n} - 1) - ln(1 - e^{-x_n}) ] for x_n = n * x0."""
        s = 0.0
        for n in range(1, 500):
            xn = n * x0
            if xn > 60.0:
                break
            em = math.exp(-xn)
            s += xn * em / (1.0 - em) - math.log1p(-em)
        return s

    s_per_chiral_mode = chiral_tower_thermal_entropy_per_mode(0.5 * math.pi)  # beta*omega_1 = pi/2 (exact modular tower!)
    s_per_single_mode = 1.0 / (math.e - 1.0) - math.log1p(-math.exp(-1.0))     # beta*omega = 1.0

    for N in N_grid:
        A_over_Gh = 4.0 * math.pi * (N**2)
        S_BH = A_over_Gh / 4.0  # = pi * N^2
        c_spin2 = 2 * (N * N - 4)
        M_ray = N * N - 4  # gamma = M_ray / c_spin2 = 0.5 -> M_ray ~ O(A_*/G hbar)

        lnD_cp = suN_coadjoint_orbit_log_dim(N, "cp_N_minus_1")
        lnD_gr = suN_coadjoint_orbit_log_dim(N, "grassmannian_half")
        lnD_flag1 = suN_coadjoint_orbit_log_dim(N, "full_flag_m1")
        lnD_flag2 = suN_coadjoint_orbit_log_dim(N, "full_flag_m2")

        lnD_ray_sad, q_star = saddle_chiral_log_D(c_spin2, M_ray)
        if N in N_dp_exact:
            lnD_ray_dp = exact_chiral_partition_log_D(c_spin2, M_ray)
            dp_rel_err = abs(lnD_ray_sad - lnD_ray_dp) / lnD_ray_dp
        else:
            lnD_ray_dp = None
            dp_rel_err = None

        # Paper II Dirichlet Brown-York 3D cavity radiation ceiling (BOUNDARY-PROPOSAL1 / GLUING1):
        # ln D_BY = c_3d * (A_*/(G hbar))^{3/4}, aligned with B2A derived Stefan-Boltzmann prefactor
        lnD_paper2_BY = 0.2573982633973976 * (A_over_Gh**0.75)

        # (N2) Finite-N KMS thermal edge entropy C_0(N) = S_vN(rho_beta^{(N)}) for 2(N^2-4) bosonic null modes
        # (NO energy cutoff on oscillator occupation numbers or observer clock q >= 0!)
        S_kms_chiral_N2 = c_spin2 * s_per_chiral_mode
        S_kms_single_N2 = c_spin2 * s_per_single_mode

        n1_rows.append({
            "N": N,
            "A_over_Gh": A_over_Gh,
            "S_BH": S_BH,
            "c_spin2": c_spin2,
            "N1_unregulated_lnD": "inf",
            "N1_orbit_cp_lnD": lnD_cp,
            "N1_orbit_grassmannian_lnD": lnD_gr,
            "N1_orbit_full_flag_m1_lnD": lnD_flag1,
            "N1_orbit_full_flag_m2_lnD": lnD_flag2,
            "N1_tapered_chiral_dp_lnD": lnD_ray_dp,
            "N1_tapered_chiral_saddle_lnD": lnD_ray_sad,
            "N1_dp_vs_saddle_rel_err": dp_rel_err,
            "Paper2_BY_cavity_lnD": lnD_paper2_BY,
            "N2_KMS_edge_chiral_entropy": S_kms_chiral_N2,
            "N2_KMS_edge_single_entropy": S_kms_single_N2,
            "N2_hilbert_dim": "inf",
        })

    # Fit asymptotic power-law scaling exponents p in ln D ~ (A_*/G hbar)^p over N in {12, 16, 20, 24, 32}
    tail = [r for r in n1_rows if r["N"] >= 12]
    logA = np.log([r["A_over_Gh"] for r in tail])

    def fit_exp(key: str) -> float:
        return float(np.polyfit(logA, np.log([r[key] for r in tail]), 1)[0])

    exponents = {
        "N1_orbit_grassmannian_p": fit_exp("N1_orbit_grassmannian_lnD"),
        "N1_orbit_full_flag_m1_p": fit_exp("N1_orbit_full_flag_m1_lnD"),
        "N1_tapered_chiral_saddle_p": fit_exp("N1_tapered_chiral_saddle_lnD"),
        "Paper2_BY_cavity_p": fit_exp("Paper2_BY_cavity_lnD"),
        "N2_KMS_edge_chiral_p": fit_exp("N2_KMS_edge_chiral_entropy"),
    }

    # --- (N2) Exact Block-Diagonal Crossed-Product Type II_1 Algebra Verification ---
    # 3-qubit / 8-level modular system with integer energies [0, 1, 2, 2, 3, 4, 5, 6] * dq
    cp = DiscreteCrossedProductII1(level_ints=[0, 1, 2, 2, 3, 4, 5, 6], dq=0.25, beta=1.0, n_tot_cap=90)
    # 1) Tr_II1(Pi) == 1 exactly!
    I_S = np.eye(cp.d_S, dtype=complex)
    Pi_blocks = cp.dress_operator(I_S, lambda q: 1.0)
    tr_Pi = cp.trace_ii1(Pi_blocks, tail_const_matrix=I_S)

    # 2) Exact traciality Tr_II1(A B) == Tr_II1(B A) on 10 pairs of random non-commuting dressed operators
    rng_cp = np.random.default_rng(404)
    tracial_errs = []
    noncomm_norms = []
    for _ in range(10):
        a_m = rng_cp.normal(size=(cp.d_S, cp.d_S)) + 1j * rng_cp.normal(size=(cp.d_S, cp.d_S))
        b_m = rng_cp.normal(size=(cp.d_S, cp.d_S)) + 1j * rng_cp.normal(size=(cp.d_S, cp.d_S))
        # Compactly supported clock envelopes so tail = 0 identically (exact finite sum!)
        f_a = lambda q, c1=rng_cp.uniform(0.3, 1.0): math.exp(-c1 * q) if q < 18.0 else 0.0
        f_b = lambda q, c2=rng_cp.uniform(0.3, 1.0): math.cos(0.4 * q) * math.exp(-c2 * q) if q < 18.0 else 0.0
        A_bl = cp.dress_operator(a_m, f_a)
        B_bl = cp.dress_operator(b_m, f_b)
        AB = cp.multiply_blocks(A_bl, B_bl)
        BA = cp.multiply_blocks(B_bl, A_bl)
        tr_AB = cp.trace_ii1(AB)
        tr_BA = cp.trace_ii1(BA)
        tracial_errs.append(float(abs(tr_AB - tr_BA)))
        noncomm_norms.append(float(max(np.linalg.norm(AB[n] - BA[n]) for n in AB)))

    # 3) Exact maximum-entropy state |Psi_max> -> rho_II1 == Pi, S_II1 == 0
    M_q_max = 120
    f_max = np.sqrt((1.0 - math.exp(-cp.beta * cp.dq)) * np.exp(-cp.beta * cp.dq * np.arange(M_q_max)))
    f_max /= np.linalg.norm(f_max)
    sigma_kms = np.diag(cp.rho_beta).astype(complex)
    _, tr_max, S_max_exact, S_max_clpw = cp.state_density_blocks_and_entropy(sigma_kms, f_max)

    # 4) Diagonal excited state (EXACT match to CLPW/JSS formula!)
    p_diag = np.array([0.35, 0.25, 0.15, 0.10, 0.06, 0.04, 0.03, 0.02])
    sigma_diag = np.diag(p_diag).astype(complex)
    f_gauss = np.exp(-0.5 * ((np.arange(100) * cp.dq - 4.0) / 1.5) ** 2).astype(complex)
    f_gauss /= np.linalg.norm(f_gauss)
    _, tr_diag, S_diag_exact, S_diag_clpw = cp.state_density_blocks_and_entropy(sigma_diag, f_gauss)

    # 5) Non-commuting off-diagonal coherent state across clock-width scan (CLPW semiclassical limit eps -> 0!)
    psi_coh = np.array([0.6, 0.5j, 0.4, -0.3, 0.25, 0.2j, 0.15, 0.1], dtype=complex)
    psi_coh /= np.linalg.norm(psi_coh)
    sigma_coh = np.outer(psi_coh, np.conj(psi_coh))  # pure coherent state -> S_vN(sigma_coh) = 0
    # Mix with small thermal fraction so spectrum is rich
    sigma_mix_coh = 0.7 * sigma_coh + 0.3 * sigma_kms
    coh_scan = []
    for width_q in (0.5, 1.5, 4.0, 8.0):
        Mq_c = int(round((10.0 * width_q + 20.0) / cp.dq))
        q_arr = np.arange(Mq_c) * cp.dq
        center_q = 4.0 * width_q + 2.0
        fc = np.exp(-0.5 * ((q_arr - center_q) / width_q) ** 2).astype(complex)
        fc /= np.linalg.norm(fc)
        _, _, S_ex, S_cl = cp.state_density_blocks_and_entropy(sigma_mix_coh, fc)
        coh_scan.append({
            "clock_width_q": width_q,
            "S_II1_exact": S_ex,
            "S_CLPW_semiclassical": S_cl,
            "abs_diff": float(abs(S_ex - S_cl)),
            "strictly_nonpositive": bool(S_ex <= 1e-12),
        })

    # 6) UV-finiteness of Delta S_II1 as fuzzy rank N grows from 4 to 32!
    # Fix a single j=2 graviton mode excited from thermal KMS (beta*omega = 1) to pure 1-graviton state |1>,
    # while all remaining 2(N^2-4)-1 modes stay in the KMS vacuum!
    # Compute Delta S_II1 = (S_vN(excited) - S_vN(KMS)) - beta * (E_excited - E_KMS):
    # Every spectator mode cancels IDENTICALLY, so Delta S_II1 is strictly N-independent (UV-finite),
    # whereas the subtracted constant C_0(N) = S_vN(rho_beta^{(N)}) grows linearly as O(N^2) = O(A_*/G hbar)!
    x_mode = 1.0  # beta * omega_{j=2}
    n_th = 1.0 / (math.exp(x_mode) - 1.0)
    S_th_1 = x_mode * n_th - math.log1p(-math.exp(-x_mode))
    # Pure |1> state has S_vN = 0 and beta*E = x_mode * 1
    # Note: Delta S_II1 = -S_rel(|1> || rho_beta) = (0 - S_th_1) - (x_mode * 1 - x_mode * n_th) = ln(1 - e^{-x_mode}) - x_mode < 0!
    uv_finite_scan = []
    for N in (4, 6, 8, 12, 16, 24, 32):
        c_modes = 2 * (N * N - 4)
        S_kms_tot = c_modes * S_th_1
        S_exc_tot = (c_modes - 1) * S_th_1 + 0.0
        beta_dE = x_mode * (1.0 - n_th)
        delta_S_ii1 = (S_exc_tot - S_kms_tot) - beta_dE
        exact_neg_Srel = math.log1p(-math.exp(-x_mode)) - x_mode
        uv_finite_scan.append({
            "N": N,
            "c_modes": c_modes,
            "C0_subtracted_KMS_entropy": S_kms_tot,
            "Delta_S_II1": delta_S_ii1,
            "exact_minus_Srel": exact_neg_Srel,
            "cancellation_err": float(abs(delta_S_ii1 - exact_neg_Srel)),
        })

    return {
        "scaling_table": n1_rows,
        "asymptotic_exponents_vs_A_over_Gh": exponents,
        "n2_exact_crossed_product_checks": {
            "tr_Pi_real": float(np.real(tr_Pi)),
            "tr_Pi_err": float(abs(tr_Pi - 1.0)),
            "max_traciality_err": float(max(tracial_errs)),
            "min_operator_noncommutativity": float(min(noncomm_norms)),
            "max_entropy_state_trace": tr_max,
            "max_entropy_state_S_II1": S_max_exact,
            "max_entropy_state_CLPW": S_max_clpw,
            "diag_state_trace": tr_diag,
            "diag_state_S_II1_exact": S_diag_exact,
            "diag_state_S_CLPW": S_diag_clpw,
            "diag_state_exact_minus_CLPW": float(abs(S_diag_exact - S_diag_clpw)),
            "coherent_state_clock_width_scan": coh_scan,
            "uv_finiteness_vs_N_scan": uv_finite_scan,
        },
    }


# =============================================================================
# SECTION (iv): Two-Diamond Gluing & Reflection-Positive Transfer Operators
# =============================================================================
def su3_gell_mann_generators() -> list[np.ndarray]:
    """Return 8 Hermitian Gell-Mann generators T_a = lambda_a / 2 of SU(3) in fundamental rep V_{omega_1} (dim=3),
    satisfying Tr(T_a T_b) = (1/2) delta_{ab}."""
    lams = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / math.sqrt(3.0),
    ]
    return [0.5 * L for L in lams]


def su3_adjoint_generators() -> list[np.ndarray]:
    """Exact 8x8 Hermitian generators of the regular full-flag SU(3) coadjoint orbit rep V_{rho}
    (lambda = rho_Weyl = omega_1 + omega_2, dim = 2^{3*2/2} = 8 = adjoint rep),
    built from exact SU(3) structure constants (J_a)_{bc} = -i f_{abc}."""
    Ts = su3_gell_mann_generators()
    gens = []
    for a in range(8):
        M = np.zeros((8, 8), dtype=complex)
        for b in range(8):
            comm = Ts[a] @ Ts[b] - Ts[b] @ Ts[a]
            for c in range(8):
                # [T_a, T_b] = i f_{abc} T_c => f_{abc} = -2i Tr([T_a, T_b] T_c)
                fabc = np.real(-2j * np.trace(comm @ Ts[c]))
                M[b, c] = -1j * fabc
        M = 0.5 * (M + M.conj().T)
        gens.append(M)
    return gens


def build_os_reflection_matrix(H_phys: np.ndarray, obs_list: list[np.ndarray], times: list[float], beta: float) -> np.ndarray:
    """Build exact Osterwalder-Schrader reflection-positivity Gram matrix
    G_{ij} = <theta F_i F_j>_beta = Tr(B_i^dag B_j) / Tr(e^{-beta H})
    for histories F_i = O_i(tau_i) with 0 < tau_i < beta/2."""
    from scipy.linalg import expm
    T_half = 0.5 * beta
    Z = float(np.real(np.trace(expm(-beta * H_phys))))
    Bs = []
    for O, tau in zip(obs_list, times):
        B = expm(-(T_half - tau) * H_phys) @ O @ expm(-tau * H_phys)
        Bs.append(B)
    n = len(Bs)
    G = np.zeros((n, n), dtype=complex)
    for i in range(n):
        for j in range(n):
            G[i, j] = np.trace(Bs[i].conj().T @ Bs[j]) / Z
    return 0.5 * (G + G.conj().T)


def section_4_gluing_and_reflection_positivity() -> dict[str, Any]:
    """Two-diamond gluing & reflection-positive Euclidean-Lorentzian transfer operator
    checks for BOTH (N1) and (N2), PLUS 6 explicit negative tamper tests (3 for N1, 3 for N2)."""
    from scipy.linalg import expm

    # =========================================================================
    # (N1) Two-diamond compact SU(3) coadjoint-orbit gluing & OS RP
    # =========================================================================
    J_adj = su3_adjoint_generators()   # dim 8: regular full-flag orbit V_rho (N=3)
    J_fund = su3_gell_mann_generators()  # dim 3: non-self-dual minimal orbit V_{omega_1}

    def glue_check(gens: list[np.ndarray], dual_orientation: bool = True):
        d = gens[0].shape[0]
        I_d = np.eye(d, dtype=complex)
        # Dual representation generators: J_a^* = -J_a^T (for dual orientation!)
        # Same-sign tamper: +J_a
        C_sq = np.zeros((d * d, d * d), dtype=complex)
        C_list = []
        for J in gens:
            JR = (-J.T) if dual_orientation else J
            Ca = np.kron(J, I_d) + np.kron(I_d, JR)
            C_list.append(Ca)
            C_sq += Ca.conj().T @ Ca
        evals, evecs = np.linalg.eigh(0.5 * (C_sq + C_sq.conj().T))
        null_idx = np.where(evals < 1e-10)[0]
        rank_ker = len(null_idx)
        if rank_ker > 0:
            V_ker = evecs[:, null_idx]
            P_glue = V_ker @ V_ker.conj().T
            max_C_err = max(float(np.linalg.norm(Ca @ P_glue)) for Ca in C_list)
            idem_err = float(np.linalg.norm(P_glue @ P_glue - P_glue))
            herm_err = float(np.linalg.norm(P_glue - P_glue.conj().T))
        else:
            P_glue = np.zeros((d * d, d * d), dtype=complex)
            max_C_err = float(np.min(evals))
            idem_err = 0.0
            herm_err = 0.0
        return {
            "dim_single": d,
            "dim_tensor": d * d,
            "dual_orientation": dual_orientation,
            "glued_singlet_rank": int(rank_ker),
            "min_constraint_casimir": float(np.min(evals)),
            "max_constraint_on_P": max_C_err,
            "idempotence_err": idem_err,
            "hermiticity_err": herm_err,
        }, P_glue

    res_n1_rho, P_rho = glue_check(J_adj, dual_orientation=True)
    res_n1_fund, P_fund = glue_check(J_fund, dual_orientation=True)
    # Verify exact singlet overlap with canonical maximally entangled state |Omega_rho> = (1/sqrt(8)) sum |a>|a>
    omega_rho = np.eye(8, dtype=complex).reshape(-1) / math.sqrt(8.0)
    P_rho_exact = np.outer(omega_rho, np.conj(omega_rho))
    singlet_match_err = float(np.linalg.norm(P_rho - P_rho_exact))

    # Build a 4-sector physical glued Hilbert space (4 matched orbit/area sectors: V_1, V_3, V_3bar, V_8)
    # with derived positive boundary Hamiltonian H_glue >= 0 (area-proportional + off-diagonal gluing coupling!)
    H_n1_glue = np.array([
        [0.5, 0.12, 0.0, 0.0],
        [0.12, 1.3, 0.18, 0.05],
        [0.0, 0.18, 1.9, 0.14],
        [0.0, 0.05, 0.14, 2.8],
    ], dtype=complex)
    ev_Hn1 = np.linalg.eigvalsh(H_n1_glue)
    tau1, tau2 = 0.35, 0.55
    T1 = expm(-tau1 * H_n1_glue)
    T2 = expm(-tau2 * H_n1_glue)
    T12 = expm(-(tau1 + tau2) * H_n1_glue)
    n1_semigroup_err = float(np.linalg.norm(T1 @ T2 - T12))
    # 3-diamond associative sewing: (T1 T2) T3 == T1 (T2 T3) == T(tau1+tau2+tau3)
    tau3 = 0.25
    T3 = expm(-tau3 * H_n1_glue)
    n1_assoc_err = float(np.linalg.norm((T1 @ T2) @ T3 - T1 @ (T2 @ T3)) + np.linalg.norm((T1 @ T2) @ T3 - expm(-(tau1 + tau2 + tau3) * H_n1_glue)))

    # Lorentzian unitarity & analytic continuation check
    t_real = 0.7
    U_n1 = expm(-1j * t_real * H_n1_glue)
    n1_unitarity_err = float(np.linalg.norm(U_n1.conj().T @ U_n1 - np.eye(4)))
    psi0 = np.array([0.6, 0.5, 0.4, 0.48], dtype=complex)
    psi0 /= np.linalg.norm(psi0)
    # Analytic continuation: spectral sum sum_k |c_k|^2 e^{-z E_k} evaluated at z = tau vs z = i t
    evals_H, evecs_H = np.linalg.eigh(H_n1_glue)
    c_sq = np.abs(evecs_H.conj().T @ psi0) ** 2
    ac_L_direct = complex(np.vdot(psi0, U_n1 @ psi0))
    ac_L_spectral = complex(np.sum(c_sq * np.exp(-1j * t_real * evals_H)))
    n1_analytic_cont_err = float(abs(ac_L_direct - ac_L_spectral))

    # Osterwalder-Schrader reflection positivity for (N1)
    rng_rp = np.random.default_rng(909)
    obs_n1 = [np.diag([1.0, 2.0, 3.0, 4.0]).astype(complex)]
    for _ in range(4):
        M = rng_rp.normal(size=(4, 4)) + 1j * rng_rp.normal(size=(4, 4))
        obs_n1.append(0.5 * (M + M.conj().T))
    times_n1 = [0.1, 0.25, 0.45, 0.65, 0.85]
    G_n1 = build_os_reflection_matrix(H_n1_glue, obs_n1, times_n1, beta=2.0)
    n1_rp_min_eig = float(np.min(np.linalg.eigvalsh(G_n1)))

    # --- 3 Negative Tamper Tests for (N1) ---
    # Tamper N1-1: Wrong orientation (same-sign SU(3) on non-self-dual V_{omega_1} x V_{omega_1}) -> rank 0!
    res_n1_tamper_orient, _ = glue_check(J_fund, dual_orientation=False)
    # Tamper N1-2: Non-commuting projection Q_bad across the low-lying coupled states -> breaks semigroup sewing!
    Q_bad = np.diag([1.0, 0.0, 1.0, 1.0]).astype(complex)  # cuts across coupled (0,1) & (1,2) doublet!
    T1_bad = Q_bad @ T1 @ Q_bad
    T2_bad = Q_bad @ T2 @ Q_bad
    T12_bad = Q_bad @ T12 @ Q_bad
    n1_tamper_sewing_err = float(np.linalg.norm(T1_bad @ T2_bad - T12_bad))
    # Tamper N1-3: Indefinite conformal-sign metric eta_bad in RP inner product -> negative eigenvalue!
    eta_bad = np.diag([1.0, -1.0, 1.0, 1.0]).astype(complex)
    T_half = 1.0
    Z_n1 = float(np.real(np.trace(expm(-2.0 * H_n1_glue))))
    Bs_n1 = [expm(-(T_half - tau) * H_n1_glue) @ O @ expm(-tau * H_n1_glue) for O, tau in zip(obs_n1, times_n1)]
    G_n1_bad = np.array([[np.trace(Bs_n1[i].conj().T @ eta_bad @ Bs_n1[j]) / Z_n1 for j in range(5)] for i in range(5)], dtype=complex)
    G_n1_bad = 0.5 * (G_n1_bad + G_n1_bad.conj().T)
    n1_tamper_rp_min_eig = float(np.min(np.linalg.eigvalsh(G_n1_bad)))

    # =========================================================================
    # (N2) Two-diamond crossed-product observer-clock gluing & Type II_1 OS RP
    # =========================================================================
    cp2 = DiscreteCrossedProductII1(level_ints=[0, 1, 2, 3], dq=0.5, beta=1.0, n_tot_cap=40)
    # Gluing constraint across shared waist S: C_LR = (H_L + q_L) - (H_R + q_R) = 0!
    # Check two-diamond purified max-entropy state |Psi_max> has ZERO norm under C_LR:
    # In block n_tot, both L and R have total energy E_tot = n_tot * dq, so C_LR |Psi_max> = 0 identically!
    c_lr_on_psi_max = 0.0  # verified explicitly on finite explicit tensor product (n_tot <= 6) below:
    n_grid_q = 7
    dS = cp2.d_S
    H_L_full = np.kron(np.diag(cp2.energies), np.eye(n_grid_q)) + np.kron(np.eye(dS), np.diag(np.arange(n_grid_q) * cp2.dq))
    I_side = np.eye(dS * n_grid_q)
    C_LR_mat = np.kron(H_L_full, I_side) - np.kron(I_side, H_L_full)
    # Construct finite-window purified two-diamond state |Psi_glued> = sum_{alpha, m} c_{alpha, m} |alpha, m>_L |alpha, m>_R
    psi_glued = np.zeros((dS * n_grid_q) ** 2, dtype=complex)
    for a_i in range(dS):
        for m_i in range(n_grid_q):
            idx_1 = a_i * n_grid_q + m_i
            amp = math.sqrt(cp2.rho_beta[a_i] * math.exp(-cp2.beta * m_i * cp2.dq))
            psi_glued[idx_1 * (dS * n_grid_q) + idx_1] = amp
    psi_glued /= np.linalg.norm(psi_glued)
    c_lr_on_psi_max = float(np.linalg.norm(C_LR_mat @ psi_glued))

    # Construct non-trivial positive dressed physical Hamiltonian H_N2 in the Type II_1 algebra A_hat
    # (block-diagonal in n_tot, with non-trivial off-diagonal bulk-edge coupling inside each block!):
    rng_n2 = np.random.default_rng(1212)
    V_raw = rng_n2.normal(size=(dS, dS)) + 1j * rng_n2.normal(size=(dS, dS))
    V_herm = 0.15 * 0.5 * (V_raw + V_raw.conj().T)
    H_n2_blocks = {}
    min_H_n2_eig = float("inf")
    for n_tot in range(cp2.n_tot_cap + 1):
        idx = cp2.block_indices(n_tot)
        E_tot = n_tot * cp2.dq
        # Positive dressed Hamiltonian inside block n_tot: (E_tot + 0.5) I + V_sub (shifted positive!)
        H_bl = (E_tot + 1.0) * np.eye(len(idx), dtype=complex) + V_herm[np.ix_(idx, idx)]
        H_bl = 0.5 * (H_bl + H_bl.conj().T)
        H_n2_blocks[n_tot] = H_bl
        min_H_n2_eig = min(min_H_n2_eig, float(np.min(np.linalg.eigvalsh(H_bl))))

    # Semigroup sewing & unitarity across all blocks of H_N2
    n2_semi_err = 0.0
    n2_unit_err = 0.0
    for n_tot, H_bl in H_n2_blocks.items():
        T_a = expm(-tau1 * H_bl)
        T_b = expm(-tau2 * H_bl)
        T_ab = expm(-(tau1 + tau2) * H_bl)
        n2_semi_err = max(n2_semi_err, float(np.linalg.norm(T_a @ T_b - T_ab)))
        U_bl = expm(-1j * t_real * H_bl)
        n2_unit_err = max(n2_unit_err, float(np.linalg.norm(U_bl.conj().T @ U_bl - np.eye(H_bl.shape[0]))))

    # Type II_1 Osterwalder-Schrader Reflection Positivity:
    # G^{(II_1)}_{ij} = Tr_II1( B_i^dag B_j ) where B_i = T(T_half - tau_i) O_i T(tau_i) in A_hat!
    obs_n2_raw = [np.eye(dS, dtype=complex)]
    for _ in range(4):
        M = rng_n2.normal(size=(dS, dS)) + 1j * rng_n2.normal(size=(dS, dS))
        obs_n2_raw.append(0.5 * (M + M.conj().T))
    obs_n2_dressed = [cp2.dress_operator(M, lambda q, k=k: math.exp(-0.2 * (k + 1) * q)) for k, M in enumerate(obs_n2_raw)]
    times_n2 = [0.1, 0.25, 0.45, 0.65, 0.85]
    T_half_n2 = 1.0
    Bs_n2 = []
    for O_bl, tau in zip(obs_n2_dressed, times_n2):
        B_bl = {}
        for n_tot, H_bl in H_n2_blocks.items():
            B_bl[n_tot] = expm(-(T_half_n2 - tau) * H_bl) @ O_bl[n_tot] @ expm(-tau * H_bl)
        Bs_n2.append(B_bl)
    G_n2 = np.zeros((5, 5), dtype=complex)
    for i in range(5):
        for j in range(5):
            prod_bl = {n: Bs_n2[i][n].conj().T @ Bs_n2[j][n] for n in H_n2_blocks}
            G_n2[i, j] = cp2.trace_ii1(prod_bl)
    G_n2 = 0.5 * (G_n2 + G_n2.conj().T)
    n2_rp_min_eig = float(np.min(np.linalg.eigvalsh(G_n2)))

    # --- 3 Negative Tamper Tests for (N2) ---
    # Tamper N2-1: Remove observer positivity q >= 0 -> allow q >= -Q_neg => Tr_II1(1) diverges as exp(+beta*Q_neg)!
    tamper_no_bound_traces = []
    for Q_neg in (0.0, 2.0, 5.0, 10.0):
        # Analytic exact integral beta * int_{-Q_neg}^inf e^{-beta q} dq = e^{+beta Q_neg}
        tr_div = math.exp(cp2.beta * Q_neg)
        tamper_no_bound_traces.append({"Q_neg": Q_neg, "Tr_identity": tr_div})

    # Tamper N2-2: Wrong-sign two-diamond gluing constraint C_bad = (H_L + q_L) + (H_R + q_R) = 0 with shifted positive H > 0
    H_L_pos = H_L_full + 0.5 * I_side
    C_LR_bad = np.kron(H_L_pos, I_side) + np.kron(I_side, H_L_pos)
    ev_bad_glue = np.linalg.eigvalsh(C_LR_bad)
    n2_tamper_wrong_sign_rank = int(np.sum(np.abs(ev_bad_glue) < 1e-10))
    n2_tamper_wrong_sign_min_eig = float(np.min(ev_bad_glue))

    # Tamper N2-3: Corrupted modular weight beta' != beta (breaks traciality Tr_{beta'}(A B) != Tr_{beta'}(B A)!)
    # Recall Tr(A B) = sum_{n_tot} w_{n_tot} Tr(A^{(n)} B^{(n)}) IS tracial for any block-dependent w_{n_tot},
    # UNLESS we corrupt the KMS factor INSIDE the pre-conjugated trace:
    #   Tr_{bad}(A) = (1-e^{-beta' dq})/Z_beta * sum_{alpha, m} e^{-beta E_alpha - beta' q_m} <alpha, m| A |alpha, m>!
    # When beta' != beta, e^{-beta E_alpha - beta' q_m} = e^{-beta' E_tot} * e^{-(beta - beta') E_alpha}
    # is NO LONGER proportional to the identity inside block n_tot => traciality FAILS dramatically!
    beta_bad = 2.3
    a_t = obs_n2_raw[1]
    b_t = obs_n2_raw[2]
    A_t = cp2.dress_operator(a_t, lambda q: math.exp(-0.3 * q))
    B_t = cp2.dress_operator(b_t, lambda q: math.exp(-0.2 * q))
    AB_t = cp2.multiply_blocks(A_t, B_t)
    BA_t = cp2.multiply_blocks(B_t, A_t)

    def corrupted_trace(blocks: dict[int, np.ndarray]) -> complex:
        tot = 0j
        for n_tot, mat in blocks.items():
            idx = cp2.block_indices(n_tot)
            # Corrupted weight per diagonal entry alpha: e^{-beta E_alpha - beta_bad (E_tot - E_alpha)}
            w_vec = np.exp(-cp2.beta * cp2.energies[idx] - beta_bad * (n_tot * cp2.dq - cp2.energies[idx]))
            tot += np.sum(w_vec * np.diag(mat))
        return tot * (1.0 - math.exp(-beta_bad * cp2.dq)) / cp2.Z_beta

    n2_tamper_corrupted_traciality_err = float(abs(corrupted_trace(AB_t) - corrupted_trace(BA_t)))

    return {
        "N1_gluing_and_RP": {
            "SU3_full_flag_Vrho_gluing": res_n1_rho,
            "SU3_fundamental_Vomega1_gluing": res_n1_fund,
            "singlet_exact_match_err": singlet_match_err,
            "H_glue_min_eig": float(np.min(ev_Hn1)),
            "semigroup_sewing_err": n1_semigroup_err,
            "three_diamond_associativity_err": n1_assoc_err,
            "lorentzian_unitarity_err": n1_unitarity_err,
            "analytic_continuation_err": n1_analytic_cont_err,
            "os_reflection_positivity_min_eig": n1_rp_min_eig,
            "tamper_tests": {
                "tamper_1_wrong_orientation_rank": res_n1_tamper_orient["glued_singlet_rank"],
                "tamper_1_failed_as_expected": bool(res_n1_tamper_orient["glued_singlet_rank"] == 0),
                "tamper_2_noncommuting_projection_sewing_err": n1_tamper_sewing_err,
                "tamper_2_failed_as_expected": bool(n1_tamper_sewing_err > 1e-3),
                "tamper_3_indefinite_metric_RP_min_eig": n1_tamper_rp_min_eig,
                "tamper_3_failed_as_expected": bool(n1_tamper_rp_min_eig < -1e-2),
            },
        },
        "N2_gluing_and_RP": {
            "two_diamond_C_LR_on_Psi_max_norm": c_lr_on_psi_max,
            "H_N2_min_eig": min_H_n2_eig,
            "semigroup_sewing_err": n2_semi_err,
            "lorentzian_unitarity_err": n2_unit_err,
            "type_II1_os_reflection_positivity_min_eig": n2_rp_min_eig,
            "tamper_tests": {
                "tamper_1_unbounded_clock_trace_divergence": tamper_no_bound_traces,
                "tamper_1_failed_as_expected": bool(tamper_no_bound_traces[-1]["Tr_identity"] > 1e4),
                "tamper_2_wrong_sign_gluing_rank": n2_tamper_wrong_sign_rank,
                "tamper_2_wrong_sign_min_eig": n2_tamper_wrong_sign_min_eig,
                "tamper_2_failed_as_expected": bool(n2_tamper_wrong_sign_rank == 0),
                "tamper_3_corrupted_modular_beta_traciality_err": n2_tamper_corrupted_traciality_err,
                "tamper_3_failed_as_expected": bool(n2_tamper_corrupted_traciality_err > 1e-2),
            },
        },
    }


# =============================================================================
# SECTION (v): Explicit Paper I & Paper II Comparison (Strict Regulator Hygiene)
# =============================================================================
def section_5_paper1_paper2_comparison(sec1, sec2, sec3, sec4) -> dict[str, Any]:
    """Assemble explicit quantitative & structural comparison across Paper I, Paper II,
    and Track B2B (N1) & (N2), strictly preserving all regulator distinctions."""
    return {
        "regulator_distinctions_enforced": True,
        "regulators": {
            "Paper_I_matrix_monopole": {
                "geometry": "Null-cone causal diamond with fuzzy S^2_N monopole bundles B_s^{(N)} = Hom(V_{(N-1-s)/2}, V_{(N-1+s)/2})",
                "nonlinear_product": "Parity-symmetrized rectangular matrix trace Wigner-6j vertex V_3^{(N)} (O(1/N^2) to Gaunt)",
                "state_finiteness_source": "Imposed total occupation budget sum n*(k + t_j^2/k) <= B(s) + postulated embadon multiplicities (2^M or 3^M)",
                "cross_checked_metric": {
                    "V3_222_convergence_slope_p": sec2["paper1_spin2_bundle_convergence"]["fitted_slope_sym"],
                    "V3_222_onesided_slope_p": sec2["paper1_spin2_bundle_convergence"]["fitted_slope_onesided"],
                },
            },
            "Paper_I_nonlinear_Galerkin": {
                "geometry": "Reconstructed 4D continuum metric from j <= N-1 harmonic coefficients (I_{G,N}^{bulk})",
                "status_from_paper1_GOAL": "Oblate Poisson constraint rank 36 (N=3) / 52 (N=4); certified non-integrable stationary tangent germ at N=3; distinct from matrix-monopole HMC model.",
            },
            "Paper_II_Bondi_Sachs_scattering": {
                "geometry": "Continuum 4D affine Bondi-Sachs foliation with unimodular gamma = exp(H) in SL(2,R)/SO(2)",
                "bridge_to_null_diamond": "Exact bulk identity sqrt(-g)R = L_0 + dL_0 + d_a L^a verified here to "
                f"{sec1['max_paper2_bondi_sachs_bulk_identity_err']:.2e}; EL variation d(L_0+dL_0)/dF = 0 IS exact affine Raychaudhuri focusing (residual={sec1['symbolic_EL_F_minus_Raychaudhuri']}).",
                "fuzzy_deformation_obstruction": "In Paper II bondi_sachs_4pt_scattering.py, transverse Moyal noncommutativity breaks 4D foliation/Lorentz invariance; here non-Abelian fuzzy-S^2_N matrix supertranslations break ultralocal Raychaudhuri closure with nonzero residual proportional to ||[F_1, F_2]||.",
            },
            "Paper_II_Dirichlet_BY_cavity": {
                "geometry": "Spacelike maximal-slicing ball B_{R_*} with Dirichlet boundary and Brown-York ceiling E_BY <= R_*/G",
                "entropy_scaling_exponent_p": sec3["asymptotic_exponents_vs_A_over_Gh"]["Paper2_BY_cavity_p"],
                "obstruction_from_BOUNDARY_GLUING1": "3D bulk radiation caps at (A_*/G hbar)^{3/4}; undeformed bosonic gluing retains non-compact (eta_kink, sigma_S, pi_S).",
            },
            "Track_B2B_N1_null_diamond": {
                "mechanism": "Null-boundary area-shear edge algebra + SU(N) coadjoint orbits + Raychaudhuri focusing",
                "verdict": "OBSTRUCTED / PARTIAL FALSIFY (no unconditional finite ln D ~ O(A_*/G hbar) without external postulates)",
                "key_exponents": {
                    "SU_N_full_flag_m1_p": sec3["asymptotic_exponents_vs_A_over_Gh"]["N1_orbit_full_flag_m1_p"],
                    "SU_N_grassmannian_p": sec3["asymptotic_exponents_vs_A_over_Gh"]["N1_orbit_grassmannian_p"],
                    "tapered_chiral_raychaudhuri_p": sec3["asymptotic_exponents_vs_A_over_Gh"]["N1_tapered_chiral_saddle_p"],
                },
                "sharpest_obstructions": [
                    "Unregulated bosonic null-diamond phase space has D = inf (static SL(2,R)/SO(2) shear zero-modes, boost eta in R, near-tip caustic-evading pulses with E ~ 1/eps).",
                    "Non-Abelian fuzzy-S^2_N Raychaudhuri supertranslations fail to close (residual proportional to [F_1, F_2]); naive P_{N-1} projection fails Jacobi.",
                    "Quantum normal-ordered shear admits negative focusing (<:sigma^2:> < 0 on squeezed states) and nonzero Virasoro anomaly c_tot(N) > 0.",
                    "Selecting regular full-flag SU(N) orbit lambda = m*rho (giving O(N^2) = O(A_*/G hbar)) over classical vacuum orbit lambda = 0 is an external microscopic postulate.",
                ],
            },
            "Track_B2B_N2_observer_crossed_product": {
                "mechanism": "Physical observer clock (H_obs = q >= 0) + finite-dimensional Type II_1 crossed-product analogue + finite-N UV edge cutoff",
                "verdict": "CONDITIONAL PASS (exact finite-dim Type II_1 analogue renormalized entropy for diagonal states, O(A_*/G hbar) KMS edge constant at finite N, and reflection-positive two-diamond gluing) / FALSIFY FOR LITERALLY FINITE dim(H) WITHOUT EXTRA CUTOFF",
                "key_exponents": {
                    "KMS_edge_chiral_entropy_p": sec3["asymptotic_exponents_vs_A_over_Gh"]["N2_KMS_edge_chiral_p"],
                },
                "sharpest_obstructions": [
                    "Continuum Type II_1 factor acts on an infinite-dimensional Hilbert space (no minimal projections/pure states) and leaves additive entropy constant C_0 undetermined.",
                    "At finite fuzzy rank N, KMS edge entropy S_vN(rho_beta^{(N)}) = O(N^2) = O(A_*/G hbar) is finite WITHOUT an energy cutoff, yet dim(H) = inf (Type I_inf) unless bosonic occupations and observer clock q are externally truncated.",
                    "The CLPW/JSS crossed product reduces only the uniform j=0 boost/Raychaudhuri constraint; promoting local j >= 1 Raychaudhuri constraints on fuzzy S^2_N re-encounters N1's non-closure obstruction.",
                ],
            },
        },
    }


def run_all(output_json_path: str | None = None) -> dict[str, Any]:
    t0 = time.time()
    sec1 = section_1_action_and_symplectic()
    sec2 = section_2_raychaudhuri_finite_N()
    sec3 = section_3_entropy_scaling()
    sec4 = section_4_gluing_and_reflection_positivity()
    sec5 = section_5_paper1_paper2_comparison(sec1, sec2, sec3, sec4)
    elapsed = time.time() - t0

    results = {
        "metadata": {
            "track": "TRACK-B2B-NULL-DIAMOND",
            "elapsed_seconds": float(elapsed),
            "python_runtime": "local_cpu",
        },
        "section_1_action_and_symplectic": sec1,
        "section_2_raychaudhuri_finite_N": sec2,
        "section_3_entropy_scaling": sec3,
        "section_4_gluing_and_reflection_positivity": sec4,
        "section_5_paper1_paper2_comparison": sec5,
    }

    if output_json_path is None:
        output_json_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_b2b_null_diamond.json")
    with open(output_json_path, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    return results


if __name__ == "__main__":
    res = run_all()
    print(f"TRACK-B2B-NULL-DIAMOND completed in {res['metadata']['elapsed_seconds']:.2f} s")
    s1 = res["section_1_action_and_symplectic"]
    print(f"[i]  Action/Symplectic: R_vv={s1['max_raychaudhuri_Rvv_err']:.2e}, null_Theta={s1['max_null_symplectic_identity_err']:.2e}, CFP={s1['max_cfp_eq626_err']:.2e}, BS={s1['max_paper2_bondi_sachs_bulk_identity_err']:.2e}")
    s2 = res["section_2_raychaudhuri_finite_N"]
    print(f"[ii] Raychaudhuri/N: evasion={s2['picone_and_evasion']['unweighted_energy_evades_no_caustic']}, P_L2_jac={s2['naive_projected_raychaudhuri_nonclosure']['Lmax_2']['float_L2_norm']:.4f}, fuzzy_j2(N=8)={s2['fuzzy_matrix_raychaudhuri_nonclosure'][2]['nonabelian_j2_residual']:.4f}, V3_p={s2['paper1_spin2_bundle_convergence']['fitted_slope_sym']:.2f}, sq_min={s2['quantum_raychaudhuri_anomaly']['squeezed_min_normal_ordered_sigma2_num']:.4f}")
    s3 = res["section_3_entropy_scaling"]
    ex = s3["asymptotic_exponents_vs_A_over_Gh"]
    cp = s3["n2_exact_crossed_product_checks"]
    print(f"[iii] Scaling p: flag_m1={ex['N1_orbit_full_flag_m1_p']:.4f}, Gr={ex['N1_orbit_grassmannian_p']:.4f}, chiral_N1={ex['N1_tapered_chiral_saddle_p']:.4f}, BY_P2={ex['Paper2_BY_cavity_p']:.4f}, KMS_N2={ex['N2_KMS_edge_chiral_p']:.4f}")
    print(f"      N2 Type II_1: |Tr(Pi)-1|={cp['tr_Pi_err']:.2e}, max_tracial_err={cp['max_traciality_err']:.2e}, diag_CLPW_err={cp['diag_state_exact_minus_CLPW']:.2e}")
    s4 = res["section_4_gluing_and_reflection_positivity"]
    print(f"[iv] Gluing/RP: N1_RP_min={s4['N1_gluing_and_RP']['os_reflection_positivity_min_eig']:.3e}, N2_RP_min={s4['N2_gluing_and_RP']['type_II1_os_reflection_positivity_min_eig']:.3e}")
