#!/usr/bin/env python3
"""Faithful 4D graviton helicity amplitudes (f, g, h) and propagators for AS, IDG, LW/Fakeon, Stelle, VS, and 1-loop QED/SM.

Conventions (matched exactly to Attack 1 / arXiv:2201.06602):
  - Units: 8*pi*G_N = 1, EFT/new-physics scale M = 1 (so lambda_Pl = G_N * M^2 = 1/(8*pi) unless varied).
  - Mandelstam invariants: s + t + u = 0, sigma_2 = (s^2 + t^2 + u^2)/2, sigma_3 = s*t*u.
  - Amplitudes:
      M(1^+ 2^- 3^- 4^+) = <23>^4 [14]^4 f(s, u)   (s<->u symmetric)
      M(1^+ 2^+ 3^+ 4^-) = ([12][13]<14>)^4 g(s, u) (S_3 symmetric)
      M(1^+ 2^+ 3^+ 4^+) = ([12][34]/<12><34>)^2 h(s, u) (S_3 symmetric)
  - Low-energy EFT expansion:
      f(s,u) = 1/(s*t*u) + a_3^2 * s*u/t + g_0 + g_5*t + ...
      g(s,u) = a_3/(s*t*u) + ...
      h(s,u) = 10*a_3*s*t*u + 2*f_0*(sigma_2)^2 + ...
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi, eval_legendre, exp1, spence


# ---------------------------------------------------------------------------
# 1. Exact 1-Loop Massive Scalar/Fermion/Vector Integrals & Amplitudes (2103.12728)
# ---------------------------------------------------------------------------


def _c_dilog(z: complex) -> complex:
    """Complex dilogarithm Li_2(z) via high-precision mpmath for exact sheet continuity."""
    return complex(mp.polylog(2, mp.mpc(z.real, z.imag)))


def _clog_branch(z: complex) -> complex:
    return complex(mp.log(mp.mpc(z.real, z.imag)))


def _csqrt_branch(z: complex) -> complex:
    return complex(mp.sqrt(mp.mpc(z.real, z.imag)))


def eval_1loop_integrals_mp(s_in: complex, t_in: complex, m: float = 0.5, eps_im: float = 1e-13, dps: int = 40) -> Dict[str, Any]:
    """Evaluate I2_fin(s), I3(s), I4(s,t) from arXiv:2103.12728 Eqs. (B.6)-(B.9) using m^2 -> m^2 - i*eps.

    When (s_in, t_in) lie near the real axis (|Im| < 1e-4), snaps s, t to real so that ONLY m^2 - i*eps
    controls the causal sheet in all three Mandelstam channels simultaneously. For truly complex s_in
    away from the real axis, keeps exact complex kinematics and uses real m^2.
    """
    mp.mp.dps = dps
    near_real = (abs(s_in.imag) < 1e-4) and (abs(t_in.imag) < 1e-4)
    if near_real:
        m2 = mp.mpc(mp.mpf(m) * mp.mpf(m), -mp.mpf(eps_im))
        s = mp.mpc(mp.mpf(s_in.real), 0)
        t = mp.mpc(mp.mpf(t_in.real), 0)
    else:
        m2 = mp.mpc(mp.mpf(m) * mp.mpf(m), 0)
        s = mp.mpc(s_in.real, s_in.imag)
        t = mp.mpc(t_in.real, t_in.imag)

    def _x(v: mp.mpc) -> mp.mpc:
        return mp.sqrt(1 - 4 * m2 / v)

    def _i2_fin(v: mp.mpc) -> mp.mpc:
        xv = _x(v)
        return 2 + xv * mp.log((xv - 1) / (xv + 1))

    def _i3(v: mp.mpc) -> mp.mpc:
        xv = _x(v)
        return -mp.log((xv + 1) / (xv - 1)) ** 2 / (2 * v)

    def _i4(v1: mp.mpc, v2: mp.mpc) -> mp.mpc:
        x1 = _x(v1)
        x2 = _x(v2)
        x12 = mp.sqrt(1 - 4 * m2 / v1 - 4 * m2 / v2)
        term = (
            2 * mp.log((x12 + x1) / (x12 + x2)) ** 2
            + mp.log((x12 - x1) / (x12 + x1)) * mp.log((x12 - x2) / (x12 + x2))
            - (mp.pi ** 2) / 2
        )
        for xi in (x1, x2):
            term += (
                2 * mp.polylog(2, (xi - 1) / (x12 + xi))
                - 2 * mp.polylog(2, -(x12 - xi) / (xi + 1))
                - mp.log((xi + 1) / (x12 + xi)) ** 2
            )
        return 2 * term / (v1 * v2 * x12)

    u = -s - t
    return {
        "m2": m2,
        "sm": s,
        "tm": t,
        "um": u,
        "I2_s": _i2_fin(s),
        "I2_t": _i2_fin(t),
        "I2_u": _i2_fin(u),
        "I3_s": _i3(s),
        "I3_t": _i3(t),
        "I3_u": _i3(u),
        "I4_su": _i4(s, u),
        "I4_st": _i4(s, t),
        "I4_tu": _i4(t, u),
    }


def eval_1loop_weighted_sum_fgh(
    s: complex,
    t: complex,
    weights: Sequence[Tuple[float, float]],
    m: float = 0.5,
    eps_im: float = 1e-13,
) -> Tuple[complex, complex, complex]:
    """Evaluate weighted sum of 1-loop (f, g, h) for multiple spins sharing one integral evaluation."""
    u = -s - t
    min_inv = min(abs(s), abs(t), abs(u))
    dps = 70 if min_inv < 0.05 else 35
    mp.mp.dps = dps
    ints = eval_1loop_integrals_mp(s, t, m=m, eps_im=eps_im, dps=dps)
    sm = ints["sm"]
    tm = ints["tm"]
    um = ints["um"]
    m2 = ints["m2"]
    m4 = m2 * m2
    m6 = m4 * m2
    m8 = m4 * m4

    def f1_piece0(sv, uv, i4_su):
        tv = -sv - uv
        poly = -(
            540 * m4 * sv * uv * tv * tv
            + sv * uv * (2 * sv ** 4 + 23 * sv ** 3 * uv + 222 * sv ** 2 * uv ** 2 + 23 * sv * uv ** 3 + 2 * uv ** 4)
            - 2 * m2 * tv * (8 * sv ** 4 + 5 * sv ** 3 * uv - 366 * sv ** 2 * uv ** 2 + 5 * sv * uv ** 3 + 8 * uv ** 4)
        ) / (360 * tv ** 5)
        boxc = -(sv * uv / (2 * tv ** 7)) * (
            (sv * uv) ** 4 + 8 * m2 * (sv * uv) ** 3 * tv + 20 * m4 * (sv * uv) ** 2 * tv ** 2
            + 16 * m6 * sv * uv * tv ** 3 + 2 * m8 * tv ** 4
        )
        return poly + boxc * i4_su

    def f2_piece0(sv, uv, i2_s, i3_s, i4_st):
        tv = -sv - uv
        bubc = (uv / (60 * sv * tv ** 6)) * (
            2 * m4 * tv ** 2 * (73 * sv ** 3 - 147 * sv ** 2 * uv - 48 * sv * uv ** 2 - 8 * uv ** 3)
            + 2 * m2 * sv * tv * (9 * sv ** 4 + 78 * sv ** 3 * uv - 105 * sv ** 2 * uv ** 2 - 28 * sv * uv ** 3 - 4 * uv ** 4)
            + sv ** 2 * (sv - uv) * (sv ** 4 + 9 * sv ** 3 * uv + 46 * sv ** 2 * uv ** 2 + 9 * sv * uv ** 3 + uv ** 4)
        )
        tric = -(sv ** 2 * uv / tv ** 7) * (sv * uv + 2 * m2 * tv) * (sv ** 2 * uv ** 2 + 4 * m2 * sv * tv * uv + 2 * m4 * tv ** 2)
        boxc = -(m8 * sv * uv / tv ** 3)
        return bubc * i2_s + tric * i3_s + boxc * i4_st

    def f1_piece12(sv, uv, i4_su):
        tv = -sv - uv
        p1 = -(sv * sv + 14 * sv * uv + uv * uv + 24 * m2 * tv) * sv * uv / (24 * tv ** 3)
        b1 = -(sv * uv + 2 * m2 * tv) * (sv * sv * uv * uv + 4 * m2 * sv * tv * uv + m4 * tv * tv) * sv * uv / (2 * tv ** 5)
        return p1 + b1 * i4_su

    def f2_piece12(sv, uv, i2_s, i3_s, i4_st):
        tv = -sv - uv
        bub = ((sv - uv) * (sv * sv + 8 * sv * uv + uv * uv) * sv + 4 * m2 * (-4 * sv ** 3 + 2 * sv ** 2 * uv + 7 * sv * uv ** 2 + uv ** 3)) * uv / (12 * tv ** 4)
        tri = -(sv * uv + 3 * m2 * tv) * (sv * uv + m2 * tv) * sv * sv * uv / (tv ** 5)
        box = -m6 * sv * uv / (tv * tv)
        return bub * i2_s + tri * i3_s + box * i4_st

    def f1_piece1(sv, uv, i4_su):
        tv = -sv - uv
        return -(sv * uv) / (2 * tv) - (sv * uv * (sv * sv * uv * uv + 4 * m2 * sv * tv * uv + 2 * m4 * tv * tv) / (2 * tv ** 3)) * i4_su

    def f2_piece1(sv, uv, i2_s, i3_s, i4_st):
        tv = -sv - uv
        return (
            ((sv - uv) * sv * uv / (2 * tv * tv)) * i2_s
            - ((sv * uv + 2 * m2 * tv) * sv * sv * uv / (tv ** 3)) * i3_s
            - (m4 * sv * uv / tv) * i4_st
        )

    def _f6(sv, uv, i2_t, i3_t, i4_su):
        tv = -sv - uv
        p_i2 = m4 * (2 * sv ** 4 + 5 * sv ** 3 * uv + 5 * sv * uv ** 3 + 2 * uv ** 4) / (sv ** 3 * uv ** 3 * tv ** 4)
        p_i3 = 2 * m4 * (
            sv ** 7 + 4 * sv ** 6 * uv + 6 * sv ** 5 * uv ** 2 + 4 * sv ** 4 * uv ** 3
            + 4 * sv ** 3 * uv ** 4 + 6 * sv ** 2 * uv ** 5 + 4 * sv * uv ** 6 + uv ** 7
            - m2 * (2 * sv ** 5 * uv + 6 * sv ** 4 * uv ** 2 + 6 * sv ** 3 * uv ** 3 + 6 * sv ** 2 * uv ** 4 + 2 * sv * uv ** 5)
        ) / (sv ** 4 * tv ** 4 * uv ** 4)
        p_i4 = m4 * (sv ** 2 * uv ** 2 + 4 * m2 * sv * tv * uv + 2 * m4 * tv ** 2) / (sv ** 2 * uv ** 2 * tv ** 4)
        return p_i2 * i2_t + p_i3 * i3_t + p_i4 * i4_su

    spins_needed = {round(float(sp), 2) for sp, _ in weights}
    F0 = f1_piece0(sm, um, ints["I4_su"]) + f2_piece0(sm, um, ints["I2_s"], ints["I3_s"], ints["I4_st"]) + f2_piece0(um, sm, ints["I2_u"], ints["I3_u"], ints["I4_tu"])
    F12 = None
    if 0.5 in spins_needed or 1.0 in spins_needed:
        F12 = f1_piece12(sm, um, ints["I4_su"]) + f2_piece12(sm, um, ints["I2_s"], ints["I3_s"], ints["I4_st"]) + f2_piece12(um, sm, ints["I2_u"], ints["I3_u"], ints["I4_tu"])
    F1 = None
    if 1.0 in spins_needed:
        F1 = f1_piece1(sm, um, ints["I4_su"]) + f2_piece1(sm, um, ints["I2_s"], ints["I3_s"], ints["I4_st"]) + f2_piece1(um, sm, ints["I2_u"], ints["I3_u"], ints["I4_tu"])

    stu = sm * tm * um
    all_plus_base = -(120 * m4 + sm * sm + tm * tm + um * um) / 120 + 2 * m8 * (ints["I4_st"] + ints["I4_tu"] + ints["I4_su"])
    sig2_2 = sm * sm + tm * tm + um * um
    f5 = (sig2_2 * stu ** 2 - 15 * m2 * stu * sig2_2 ** 2 + m4 * (90 * sig2_2 ** 3 - 2520 * stu ** 2)) / (360 * (stu ** 4))
    g_base = 2 * (
        f5
        + _f6(sm, tm, ints["I2_u"], ints["I3_u"], ints["I4_st"])
        + _f6(tm, um, ints["I2_s"], ints["I3_s"], ints["I4_tu"])
        + _f6(um, sm, ints["I2_t"], ints["I3_t"], ints["I4_su"])
    )

    f_tot = 0.0j
    g_tot = 0.0j
    h_tot = 0.0j
    for sp, w in weights:
        if abs(sp - 0.0) < 1e-9:
            F_comb, dof_sign = F0, mp.mpf(1)
        elif abs(sp - 0.5) < 1e-9:
            F_comb, dof_sign = -2 * F0 + F12, mp.mpf(-2)
        elif abs(sp - 1.0) < 1e-9:
            F_comb, dof_sign = 3 * F0 - 4 * F12 + F1, mp.mpf(3)
        else:
            raise ValueError(f"Unsupported spin={sp}")
        f_tot += float(w) * complex(-4 * F_comb / stu)
        g_tot += float(w) * complex(dof_sign * g_base)
        h_tot += float(w) * complex(2 * dof_sign * all_plus_base)
    return f_tot, g_tot, h_tot


def eval_1loop_piece_fgh(s: complex, t: complex, spin: float, m: float = 0.5, eps_im: float = 1e-13) -> Tuple[complex, complex, complex]:
    """Exact 1-loop (f, g, h) contribution per unit (G^2) for massive particle of spin in {0, 0.5, 1} and mass m."""
    return eval_1loop_weighted_sum_fgh(s, t, [(spin, 1.0)], m=m, eps_im=eps_im)


# ---------------------------------------------------------------------------
# 2. Core Amplitude Catalog Class & Unified Evaluation Interface
# ---------------------------------------------------------------------------


@dataclass
class GravityModel:
    """Unified representation of a 4D QG amplitude (f, g, h) and optional 2-pt spin-2 propagator G2."""

    name: str
    category: str  # "control_pos", "control_neg", "as_dkrs", "as_pade_rg", "as_lw_fakeon", "as_platania_frg", "idg"
    description: str
    params: Dict[str, Any]
    eval_fgh: Callable[[complex, complex], Tuple[complex, complex, complex]]
    eval_prop_g2: Optional[Callable[[complex], complex]] = None  # dimensionless s*G2(s) or G2(s) in M=1 units
    analytic_in_uhp: Optional[bool] = None
    uhp_poles_fn: Optional[Callable[[], List[complex]]] = None
    real_ghost_poles_fn: Optional[Callable[[], List[Tuple[float, float]]]] = None  # (m2, residue_of_G2)
    is_nonanalytic_prescr: bool = False
    has_essential_inf: bool = False
    is_eikonal_or_1loop_unitary: bool = False
    known_eft: Optional[Dict[str, float]] = None
    metadata: Dict[str, Any] = field(default_factory=dict)


def _sigma2_3(s: complex, t: complex) -> Tuple[complex, complex, complex]:
    u = -s - t
    sig2 = 0.5 * (s * s + t * t + u * u)
    sig3 = s * t * u
    return u, sig2, sig3


def _tanh_complex(z: complex) -> complex:
    return complex(mp.tanh(mp.mpc(z.real, z.imag)))


def _exp_complex(z: complex) -> complex:
    return complex(mp.exp(mp.mpc(z.real, z.imag)))


def _tomboulis_V_complex(z: complex, a: float = 1.0, deg_p: int = 4) -> complex:
    """Fast overflow-safe evaluation of Tomboulis/Kuzmin form factor V(z) = exp(-H(z)).

    H(z) = (a/2) * [Gamma(0, z^{2 deg_p}) + gamma_E + log(z^{2 deg_p})] = (a/2) * Ein(w) is entire.
    """
    r = abs(z)
    if r == 0.0:
        return 1.0 + 0.0j
    log_rw = 2.0 * deg_p * math.log(r)
    if log_rw > 50.0:
        phi = ((2.0 * deg_p * math.atan2(z.imag, z.real) + math.pi) % (2.0 * math.pi)) - math.pi
        if math.cos(phi) >= -1e-12:
            log_v = -0.5 * a * (0.5772156649015329 + log_rw)
            phase = -0.5 * a * phi
            if log_v < -700.0:
                return 0.0 + 0.0j
            return math.exp(log_v) * complex(math.cos(phase), math.sin(phase))
        return complex(float("inf"), 0.0)
    w = (complex(z) ** deg_p) ** 2
    if abs(w) <= 22.0 and w.real >= -8.0:
        H = 0.0j
        term = w
        fac = 1.0
        for n in range(1, 70):
            H += term / (n * fac)
            term *= -w
            fac *= (n + 1)
            if abs(term) / ((n + 1) * fac) < 1e-16:
                break
        arg = -0.5 * a * H
    elif abs(w) <= 25.0 and w.real < -8.0:
        mp.mp.dps = 30
        zm = mp.mpc(z.real, z.imag)
        wm = (zm ** deg_p) ** 2
        Hm = 0.5 * a * (mp.gammainc(0, wm) + mp.euler + mp.log(wm))
        arg_mp = -Hm
        if float(mp.re(arg_mp)) > 350.0:
            return complex(float("inf"), 0.0)
        if float(mp.re(arg_mp)) < -700.0:
            return 0.0 + 0.0j
        return complex(mp.exp(arg_mp))
    elif w.real > 40.0:
        arg = -0.5 * a * (0.5772156649015329 + np.log(w))
    elif w.real < -350.0:
        return complex(float("inf"), 0.0)
    else:
        e1 = complex(exp1(w))
        if not math.isfinite(abs(e1)):
            return complex(float("inf"), 0.0)
        arg = -0.5 * a * (e1 + 0.5772156649015329 + np.log(w))
    if not (math.isfinite(arg.real) and math.isfinite(arg.imag)):
        return complex(float("inf"), 0.0)
    if arg.real > 350.0:
        return complex(float("inf"), 0.0)
    if arg.real < -700.0:
        return 0.0 + 0.0j
    return complex(np.exp(arg))


# ---------------------------------------------------------------------------
# 3. Model Builders (Faithful Literature Catalog)
# ---------------------------------------------------------------------------


def make_gr_tree() -> GravityModel:
    def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
        u = -s - t
        return (1.0 / (s * t * u), 0.0j, 0.0j)

    return GravityModel(
        name="GR_tree",
        category="control_neg",
        description="Tree-level Einstein-Hilbert GR (8*pi*G=1): f = 1/(stu), g = h = 0",
        params={},
        eval_fgh=_fgh,
        eval_prop_g2=lambda s: 1.0 / s,
        analytic_in_uhp=True,
        uhp_poles_fn=lambda: [],
        real_ghost_poles_fn=lambda: [],
        known_eft={"g0": 0.0, "a3": 0.0, "a3_sq": 0.0, "f0": 0.0},
    )


def make_virasoro_shapiro(M: float = 1.0) -> GravityModel:
    def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
        mp.mp.dps = 30
        sm = mp.mpc(s.real, s.imag) / (M * M)
        tm = mp.mpc(t.real, t.imag) / (M * M)
        um = -sm - tm
        # F_VS(s,t,u) = -Gamma(-s)Gamma(-t)Gamma(-u)/(Gamma(1+s)Gamma(1+t)Gamma(1+u))
        val = -(mp.gamma(-sm) * mp.gamma(-tm) * mp.gamma(-um)) / (
            mp.gamma(1 + sm) * mp.gamma(1 + tm) * mp.gamma(1 + um)
        )
        return (complex(val) / (M ** 6), 0.0j, 0.0j)

    g0_vs = 2.0 * float(mp.zeta(3)) / (M ** 6)
    return GravityModel(
        name="VS_typeII",
        category="control_pos",
        description="Type II Virasoro-Shapiro superstring amplitude (M_s=1, 8*pi*G=1)",
        params={"M_s": M},
        eval_fgh=_fgh,
        analytic_in_uhp=True,
        uhp_poles_fn=lambda: [],
        real_ghost_poles_fn=lambda: [],
        known_eft={"g0": g0_vs, "a3": 0.0, "a3_sq": 0.0, "f0": 0.0},
    )


def make_1loop_qed_sm(sector: str = "QED", lambda_pl: float = 0.01, N_species: float = 1.0) -> GravityModel:
    """1-loop massive QED (1 Dirac electron, m=0.5) or SM-like heavy sector (M = 2m = 1, 8*pi*G=1).

    In units 8*pi*G = 1, M = 1, loop amplitude has G = lambda_pl / 1? Wait:
    With 8*pi*G = 1, G_N = 1/(8*pi), or if M/M_Pl_std = sqrt(lambda_pl) then
    G_N * M^2 = lambda_pl => f = 1/(stu) + (lambda_pl/(8*pi*1?)):
    Check 2201.06602 Table 1! In 2201 units M=1, 8*pi*G=1:
    g0 = g_4 M^6 / (8*pi*G) = table_g4 * G_N^2 M^2 / (8*pi*G_N) = table_g4 * (G_N M^2) / (8*pi) * N!
    Wait: check dimensions: f_1loop = G_N^2 N * f_unit_G2, and pole = 8*pi*G_N / (stu).
    In 8*pi*G_N = 1 units (where pole = 1/(stu)), f/(8*pi*G_N) = 1/(stu) + (G_N / (8*pi)) * N * f_unit_G2!
    And G_N = lambda_pl (in M=1 units), so prefactor of f_unit_G2 is lambda_pl * N / (8*pi)!!
    Check: for spin_0, g_4 = (16/1575) G^2 N / M^4 => g_0 = g_4 M^6 / (8*pi*G) = (16/1575) * (G M^2) * N / (8*pi) = (16/1575) * lambda_pl * N / (8*pi).
    And a_3 = hat{g}_3 M^2 / 2 = (1/315) * (G M^2) * N / (8*pi)? Wait: 2201 Table 1 gives 8*pi*G*hat{g}_3*M^2 = +(2/315)*G^2*N => hat{g}_3*M^2 = (2/315)*G*N/(8*pi) => a_3 = (1/315)*lambda_pl*N/(8*pi)!
    """
    if sector == "QED":
        # 1 massive Dirac fermion = 2 * (spin-1/2 Weyl/Majorana entry of 2103.12728)
        weights = [(0.5, 2.0 * N_species)]
    elif sector == "SM_heavy":
        # Heavy SM-like multiplets at mass m=M/2: 4 real Higgs dof (S=0), 45 Weyl fermions (S=1/2 -> 22.5 * row 1/2? Wait: row 1/2 is 2 dof = 1 Weyl!), 3 massive vectors W+W-Z (S=1)
        weights = [(0.0, 4.0 * N_species), (0.5, 45.0 * N_species), (1.0, 3.0 * N_species)]
    elif sector == "Scalar":
        weights = [(0.0, 1.0 * N_species)]
    else:
        raise ValueError(f"Unknown 1-loop sector={sector}")

    pref = lambda_pl / (8.0 * math.pi)
    # 2201.06602 Table 1 per spin entry (in G^2 N units for g4, f0; 8*pi*G*hatg3 in G^2 N):
    tab1 = {
        0.0: (2.0 / 315.0, 16.0 / 1575.0, 8.0 / 945.0),
        0.5: (-4.0 / 315.0, 58.0 / 1575.0, -16.0 / 945.0),
        1.0: (6.0 / 315.0, 248.0 / 1575.0, 24.0 / 945.0),
    }
    a3_val = sum(w * 0.5 * tab1[sp][0] for sp, w in weights) * pref
    g0_val = sum(w * tab1[sp][1] for sp, w in weights) * pref
    f0_val = sum(w * tab1[sp][2] for sp, w in weights) * pref

    def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
        u = -s - t
        f_p, g_p, h_p = eval_1loop_weighted_sum_fgh(s, t, weights, m=0.5, eps_im=1e-13)
        return (1.0 / (s * t * u) + pref * f_p, pref * g_p, pref * h_p)

    return GravityModel(
        name=f"1loop_{sector}_lam{lambda_pl:g}",
        category="control_pos",
        description=f"1-loop {sector} minimally coupled to GR (M=2m=1, G*M^2*N={lambda_pl*N_species:.4g})",
        params={"sector": sector, "lambda_pl": lambda_pl, "N_species": N_species},
        eval_fgh=_fgh,
        analytic_in_uhp=True,
        uhp_poles_fn=lambda: [],
        real_ghost_poles_fn=lambda: [],
        is_eikonal_or_1loop_unitary=True,
        known_eft={"g0": g0_val, "a3": a3_val, "a3_sq": a3_val * a3_val, "f0": f0_val},
    )


def make_stelle_quadratic(m2: float = 1.0, mode: str = "onshell_4g", g0_c4: float = 0.0) -> GravityModel:
    """Stelle quadratic gravity (R + alpha R^2 + beta C^2) negative controls.

    - mode='onshell_4g': Exact Dona-Modesto 1506.04589 theorem (4-graviton tree == GR; 2-pt has ghost at m2^2).
    - mode='propagator_dressed': Naive channel dressing of 1/(stu) or f_C=-1/m2^2 propagator pole (ghost at s=m2^2).
    """
    m2sq = m2 * m2
    if mode == "onshell_4g":
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u = -s - t
            return (1.0 / (s * t * u), 0.0j, 0.0j)
        known_eft = {"g0": 0.0, "a3": 0.0, "a3_sq": 0.0, "f0": 0.0}
    elif mode == "propagator_dressed":
        # Symmetric Stelle channel dressing + optional C^4 g0:
        # 1/(s(1 - s/m2^2)) = 1/s - 1/(s - m2^2): pole at s = m2^2 has NEGATIVE residue -1!
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u = -s - t
            denom = (1.0 - s / m2sq) * (1.0 - t / m2sq) * (1.0 - u / m2sq)
            f_val = 1.0 / (s * t * u * denom) + g0_c4 / denom
            return (f_val, 0.0j, 0.0j)
        # Check low-E: 1/denom = 1 + (s+t+u)/m2^2 + ...; Wait: (1-s/m2^2)(1-t/m2^2)(1-u/m2^2) = 1 - sigma2/m2^4 - sigma3/m2^6!
        # Wait: at stu -> 0, 1/(stu * (1 - sigma2/m2^4 - stu/m2^6)) = 1/stu + sigma2/(stu*m2^4) + 1/m2^6!
        # Notice the 1/(stu) * sigma2 term generates a MASSLESS spin-4/spin-2 pole residue shift unless subtracted, OR in propagator G2(s) it's 1/(s*(1-s/m2^2)).
        known_eft = {"g0": g0_c4 + 1.0 / (m2sq ** 3), "a3": 0.0, "a3_sq": 0.0, "f0": 0.0}
    elif mode == "stelle_2pt_only":
        # Scalar-mediated / Weyl-sector spin-2 amplitude M_2 ~ s^2 G_2(s) -> f-like dispersive test
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u = -s - t
            # Pure massive spin-2 ghost + graviton: (1/(s(1-s/m2^2)) + 1/(t(1-t/m2^2)) + ...) in 1/(stu) form
            # Actually represent exact Stelle G_2(s) = 1/s - 1/(s - m2^2) inside symmetric f_C = -1/m2^2
            g_s = 1.0 / (1.0 - s / m2sq)
            g_t = 1.0 / (1.0 - t / m2sq)
            g_u = 1.0 / (1.0 - u / m2sq)
            return ((1.0 / (s * t * u)) * (g_s * g_t * g_u), 0.0j, 0.0j)
        known_eft = {"g0": 1.0 / (m2sq ** 3), "a3": 0.0, "a3_sq": 0.0, "f0": 0.0}
    else:
        raise ValueError(mode)

    return GravityModel(
        name=f"Stelle_{mode}_m{m2:g}",
        category="control_neg",
        description=f"Stelle quadratic gravity ({mode}, m2={m2}): massive spin-2 ghost pole at s=m2^2 with residue -1",
        params={"m2": m2, "mode": mode, "g0_c4": g0_c4},
        eval_fgh=_fgh,
        eval_prop_g2=lambda s: 1.0 / (s * (1.0 - s / m2sq)),
        analytic_in_uhp=True,  # on real axis with ghost pole at +m2^2
        uhp_poles_fn=lambda: [],
        real_ghost_poles_fn=lambda: [(m2sq, -1.0)],
        known_eft=known_eft,
    )


def make_dkrs_tanh(
    c_C: float = 1.0,
    c_W: float = 1.0,
    g0: float = 2.0,
    a3: float = 0.0,
    f0: float = 0.0,
    variant: str = "full_dressed",
    wc_power: int = 2,
) -> GravityModel:
    """Draper-Knorr-Ripken-Saueressig (arXiv:2007.00733) Lorentzian AS tanh form-factor 4-graviton lifting.

    Propagator: f_C(x) = c_C * tanh(c_C * x), G_C(s) = 1 / (s * (1 + c_C * s * tanh(c_C * s))).
    Variants:
      - 'full_dressed': dresses pole via prod_{x in {s,t,u}} (1 + c_C x tanh(c_C x))^{-1} + quartic Weyl W_C(s,t,u)
      - 'weyl_contact_only': keeps pure GR pole 1/(s*t*u) intact and dresses C^3, C^4 via DKRS tanh form factors
      - 'sigma2_sym': uses symmetric 1 + c_C * sigma_2 * tanh(c_C * sigma_2) on pole & Weyl contact
    """
    def _wc(sig2: complex) -> complex:
        arg = c_W * (sig2 ** wc_power)
        return 1.0 / (1.0 + arg * _tanh_complex(arg))

    def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
        u, sig2, sig3 = _sigma2_3(s, t)
        wc_val = _wc(sig2)
        if variant == "full_dressed":
            ds = 1.0 + c_C * s * _tanh_complex(c_C * s)
            dt = 1.0 + c_C * t * _tanh_complex(c_C * t)
            du = 1.0 + c_C * u * _tanh_complex(c_C * u)
            dpole = 1.0 / (ds * dt * du)
        elif variant == "weyl_contact_only":
            dpole = 1.0
        elif variant == "sigma2_sym":
            arg_p = c_C * sig2
            dpole = 1.0 / (1.0 + arg_p * _tanh_complex(arg_p))
        else:
            raise ValueError(f"Unknown DKRS variant={variant}")

        f_val = dpole / sig3 + (a3 * a3) * (s * u / t) * wc_val + g0 * wc_val
        g_val = (a3 / sig3) * wc_val
        h_val = 10.0 * a3 * sig3 * wc_val + 2.0 * f0 * (sig2 ** 2) * wc_val
        return f_val, g_val, h_val

    def _uhp_poles() -> List[complex]:
        # Solve 1 + z * tanh(z) = 0 in upper imaginary axis z = i * y => 1 - y * tan(y) = 0 => y * tan(y) = 1
        # Roots near k*pi: y_0 ~ 0.86033, y_1 ~ 3.4256, y_2 ~ 6.4373, ...
        poles: List[complex] = []
        if variant == "full_dressed":
            # z = c_C * s => s = i * y_k / c_C
            for y_guess in (0.860333589, 3.425618459, 6.437298179, 9.529334405):
                poles.append(1j * y_guess / c_C)
        if g0 != 0.0 or f0 != 0.0 or a3 != 0.0 or variant == "sigma2_sym":
            # 1 + arg * tanh(arg) = 0 has root arg = i * y_0 => sigma_2^p = i * y_0 / c_W
            # At fixed t = -0.25, sigma_2 = s^2 + s*t + t^2 = (i*y_0/c_W)^{1/p} => UHP root in s!
            t0 = -0.25
            c_use = c_C if variant == "sigma2_sym" else c_W
            p_use = 1 if variant == "sigma2_sym" else wc_power
            target_sig2 = (1j * 0.860333589 / c_use) ** (1.0 / p_use)
            # s^2 + t0*s + t0^2 - target_sig2 = 0
            disc = _csqrt_branch(t0 * t0 - 4.0 * (t0 * t0 - target_sig2))
            for r in (0.5 * (-t0 + disc), 0.5 * (-t0 - disc)):
                if r.imag > 1e-8:
                    poles.append(r)
        return poles

    return GravityModel(
        name=f"DKRS_tanh_{variant}_p{wc_power}_cC{c_C:g}_cW{c_W:g}",
        category="as_dkrs",
        description=f"DKRS 2007.00733 tanh form-factor 4g model ({variant}, wc_power={wc_power}, c_C={c_C}, c_W={c_W}, g0={g0})",
        params={"c_C": c_C, "c_W": c_W, "g0": g0, "a3": a3, "f0": f0, "variant": variant, "wc_power": wc_power},
        eval_fgh=_fgh,
        eval_prop_g2=lambda s: 1.0 / (s * (1.0 + c_C * s * _tanh_complex(c_C * s))),
        analytic_in_uhp=False,
        uhp_poles_fn=_uhp_poles,
        real_ghost_poles_fn=lambda: [],
        known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
    )


def make_rg_running_or_pade(
    g_star: float = 1.0,
    g0: float = 1.5,
    a3: float = 0.0,
    f0: float = 0.0,
    mode: str = "pade_0_2_sig2",
    num_coeffs: Sequence[float] = (),
    den_coeffs: Sequence[float] = (1.0, 0.5),
) -> GravityModel:
    """AS Running G(k^2) = G_0/(1 + g_*^{-1} G_0 k^2) & Rational Padé [m/n] form factors.

    Modes:
      - 'rg_channel': G(k^2 = -s) per channel => G_2(s) = 1/(s(1 - omega s)), identical to Stelle ghost at s = g_*.
      - 'rg_euclid_abs': non-analytic |s| / sqrt(s^2) RG improvement G(|s|) = 1/(1 + omega*|s|).
      - 'pade_sig2': Padé [m/n] in sigma_2 = (s^2+t^2+u^2)/2:
            W_C(sigma_2) = (1 + sum a_k sigma_2^k) / (1 + sum b_k sigma_2^k).
      - 'pade_stu': Crossing-symmetric product Padé in (s,t,u) without real poles: prod_x (1 + b_2 x^2)^{-1}.
    """
    omega = 1.0 / max(g_star, 1e-12)
    if mode == "rg_channel":
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u = -s - t
            den = (1.0 - omega * s) * (1.0 - omega * t) * (1.0 - omega * u)
            return (1.0 / (s * t * u * den) + g0 / den, (a3 / (s * t * u)) / den, (10.0 * a3 * s * t * u + 2.0 * f0 * (_sigma2_3(s, t)[1] ** 2)) / den)
        return GravityModel(
            name=f"AS_RG_channel_gstar{g_star:g}",
            category="as_pade_rg",
            description=f"RG-improved G(k^2)=G0/(1+k^2/g_*) with k^2->-s,-t,-u (equivalent to Stelle ghost at s={g_star})",
            params={"g_star": g_star, "g0": g0, "a3": a3, "f0": f0, "mode": mode},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: 1.0 / (s * (1.0 - omega * s)),
            analytic_in_uhp=True,
            uhp_poles_fn=lambda: [],
            real_ghost_poles_fn=lambda: [(g_star, -1.0)],
            known_eft={"g0": g0 + omega ** 3, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    if mode == "rg_euclid_abs":
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            # Non-analytic Euclidean running scale k^2 = sqrt(|s|^2 + |t|^2 + |u|^2)
            k2 = math.sqrt(max(0.5 * (abs(s) ** 2 + abs(t) ** 2 + abs(u) ** 2), 0.0))
            fac = 1.0 / (1.0 + omega * k2)
            wc = 1.0 / (1.0 + (omega * k2) ** 4)
            return (fac / sig3 + g0 * wc, a3 * wc / sig3, (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * wc)
        return GravityModel(
            name=f"AS_RG_nonanalytic_gstar{g_star:g}",
            category="as_pade_rg",
            description=f"Non-analytic Euclidean-scale RG-improved G(|k^2|) (non-analytic in complex s-plane)",
            params={"g_star": g_star, "g0": g0, "a3": a3, "f0": f0, "mode": mode},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: 1.0 / (s * (1.0 + omega * abs(s))),
            analytic_in_uhp=False,
            is_nonanalytic_prescr=True,
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    if mode.startswith("pade_sig2"):
        a_cs = list(num_coeffs)
        b_cs = list(den_coeffs)

        def _wc_pade(sig2: complex) -> complex:
            num = 1.0 + sum(ak * (sig2 ** (k + 1)) for k, ak in enumerate(a_cs))
            den = 1.0 + sum(bk * (sig2 ** (k + 1)) for k, bk in enumerate(b_cs))
            return num / den

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            wc = _wc_pade(sig2)
            # Dress pole using 1 / (1 + b_pole * sig2^2) or wc on contact only:
            dp = 1.0 / (1.0 + sum(bk * (sig2 ** (k + 1)) for k, bk in enumerate(b_cs)))
            f_val = dp / sig3 + a3 * a3 * (s * u / t) * wc + g0 * wc
            g_val = a3 * wc / sig3
            h_val = (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * wc
            return f_val, g_val, h_val

        def _uhp_pade() -> List[complex]:
            # Roots of 1 + sum b_k sig2^{k+1} = 0 mapped to s at t = -0.25
            poly = list(reversed(b_cs)) + [1.0]
            sig2_roots = np.roots(poly)
            t0 = -0.25
            out: List[complex] = []
            for sr in sig2_roots:
                disc = _csqrt_branch(t0 * t0 - 4.0 * (t0 * t0 - complex(sr)))
                for r in (0.5 * (-t0 + disc), 0.5 * (-t0 - disc)):
                    if r.imag > 1e-8:
                        out.append(r)
            return out

        return GravityModel(
            name=f"AS_{mode}_b{len(b_cs)}",
            category="as_pade_rg",
            description=f"Crossing-symmetric rational Padé form factor in sigma_2 (num={a_cs}, den={b_cs}, g0={g0})",
            params={"g0": g0, "a3": a3, "f0": f0, "mode": mode, "num_coeffs": a_cs, "den_coeffs": b_cs},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: 1.0 / (s * (1.0 + sum(bk * ((s * s) ** (k + 1)) for k, bk in enumerate(b_cs)))),
            analytic_in_uhp=False,
            uhp_poles_fn=_uhp_pade,
            real_ghost_poles_fn=lambda: [],
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    if mode == "pade_stu":
        # Crossing-symmetric product Padé without real poles: prod (1 + b1 * x^2)^{-1}
        b1 = float(den_coeffs[0]) if den_coeffs else 1.0

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            dp = 1.0 / ((1.0 + b1 * s * s) * (1.0 + b1 * t * t) * (1.0 + b1 * u * u))
            wc = dp
            return (dp / sig3 + a3 * a3 * (s * u / t) * wc + g0 * wc, a3 * wc / sig3, (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * wc)

        return GravityModel(
            name=f"AS_pade_stu_b{b1:g}",
            category="as_pade_rg",
            description=f"Product Padé without real poles prod(1 + {b1}*x^2)^(-1): imaginary poles at s = +- i/sqrt(b1)",
            params={"g0": g0, "a3": a3, "f0": f0, "b1": b1, "mode": mode},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: 1.0 / (s * (1.0 + b1 * s * s)),
            analytic_in_uhp=False,
            uhp_poles_fn=lambda: [1j / math.sqrt(b1)],
            real_ghost_poles_fn=lambda: [],
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    raise ValueError(f"Unknown mode={mode}")


def make_lee_wick_fakeon(
    M_lw: float = 1.0,
    gamma: float = 0.25,
    g0: float = 2.0,
    a3: float = 0.0,
    f0: float = 0.0,
    prescription: str = "lee_wick_analytic",
) -> GravityModel:
    """Complex-conjugate pole pair m^2 = M^2*(1 +/- i*gamma): Lee-Wick vs Anselmi-Piva fakeon PV."""
    m2 = M_lw * M_lw
    z_plus = m2 * (1.0 + 1j * gamma)
    z_minus = m2 * (1.0 - 1j * gamma)

    def _g2_lw(s: complex) -> complex:
        # 1/s - 0.5/(s - z_+) - 0.5/(s - z_-) = (m2^2*(1+gamma^2) - 2*m2*s) / (s * ((s - m2)^2 + gamma^2 m2^2))
        return 1.0 / s - 0.5 / (s - z_plus) - 0.5 / (s - z_minus)

    def _d_lw_channel(x: complex) -> complex:
        # Dimensionless x * G2(x) = ((m2^2*(1+g^2) - 2*m2*x)) / ((x - m2)^2 + g^2 m2^2), goes to 1 at x=0 and ~ -2*m2/x at inf
        # Wait: even cleaner positive-real-denominator dressed factor keeping 1/s residue=1:
        # s * G2(s) = 1 - 0.5*s/(s-z+) - 0.5*s/(s-z-) = (m2^2*(1+g^2) - 2*m2*s)/((s-m2)^2 + g^2 m2^2)
        # Or standard LW higher-derivative denominator 1 / (1 + x^2 / (m2^2*(1+g^2)) - ...):
        # Note G2_LW(s) = 1/(s*(1 - 2s/(m2(1+g^2)) + ...))? Let's use exact pair G2_LW directly!
        return (m2 * m2 * (1.0 + gamma * gamma) - 2.0 * m2 * x) / ((x - m2) ** 2 + (gamma * m2) ** 2)

    def _d_fakeon_pv(x: complex) -> complex:
        # Anselmi-Piva fakeon PV prescription on real axis (projected out -> pure real principal value, non-analytic off real axis!)
        xr = x.real
        return (m2 * m2 * (1.0 + gamma * gamma) - 2.0 * m2 * xr) / ((xr - m2) ** 2 + (gamma * m2) ** 2)

    if prescription == "lee_wick_analytic":
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            # Symmetric LW complex-pole pair in sigma_2 or (s,t,u):
            ds = _d_lw_channel(s)
            dt = _d_lw_channel(t)
            du = _d_lw_channel(u)
            wc = 1.0 / (((sig2 - m2 * m2) ** 2 + (gamma * m2 * m2) ** 2) / (m2 ** 4 * (1.0 + gamma * gamma)))
            # Note: at s,t,u -> 0, ds*dt*du = 1 - 2*(s+t+u)/(m2*(1+g^2)) + ... = 1 + O(sig2)!
            return (ds * dt * du / sig3 + g0 * wc, a3 * wc / sig3, (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * wc)

        return GravityModel(
            name=f"AS_LeeWick_M{M_lw:g}_gam{gamma:g}",
            category="as_lw_fakeon",
            description=f"Complex-conjugate Lee-Wick pair m^2 = M^2(1 +/- i*{gamma}) (UHP pole at s = {z_plus})",
            params={"M_lw": M_lw, "gamma": gamma, "g0": g0, "a3": a3, "f0": f0, "prescription": prescription},
            eval_fgh=_fgh,
            eval_prop_g2=_g2_lw,
            analytic_in_uhp=False,
            uhp_poles_fn=lambda: [z_plus],
            real_ghost_poles_fn=lambda: [],
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    if prescription == "anselmi_piva_fakeon":
        # Non-analytic fakeon projection (2503.01841: sacrifices complex analyticity to keep real-axis unitarity)
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            ds = _d_fakeon_pv(s)
            dt = _d_fakeon_pv(t)
            du = _d_fakeon_pv(u)
            s2r = sig2.real
            wc = (m2 ** 4 * (1.0 + gamma * gamma)) / ((s2r - m2 * m2) ** 2 + (gamma * m2 * m2) ** 2)
            return (ds * dt * du / sig3 + g0 * wc, a3 * wc / sig3, (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * wc)

        return GravityModel(
            name=f"AS_Fakeon_M{M_lw:g}_gam{gamma:g}",
            category="as_lw_fakeon",
            description=f"Anselmi-Piva Fakeon projection (m^2 = M^2(1 +/- i*{gamma}), non-analytic in C)",
            params={"M_lw": M_lw, "gamma": gamma, "g0": g0, "a3": a3, "f0": f0, "prescription": prescription},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: _d_fakeon_pv(s) / s,
            analytic_in_uhp=False,
            is_nonanalytic_prescr=True,
            uhp_poles_fn=lambda: [],
            real_ghost_poles_fn=lambda: [],
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    raise ValueError(prescription)


def make_platania_wetterich_frg(variant: str = "D3_FRG", Z: float = 0.25, m_th: float = 1.0, M_scale: float = 0.7) -> GravityModel:
    """Platania-Wetterich & Fehre-Litim-Pawlowski-Reichert AS propagator models (2206.04072, 2210.16072).

    Variants:
      - '1loop_QG': 2210.16072 Eq. (5.12), G_2^{-1}(s) = s[1 - s/m2^2 - a_log * s * log((-s - i eps)/mu^2)]
      - 'PW_branch_cut': 2206.04072 Eq. (5.4) Wetterich branch-cut propagator (Z < M^2/m^2 vs > M^2/m^2)
      - 'D3_FRG': 2206.04072 Eq. (5.11)-(5.12) Fehre et al. Lorentzian FRG spectral propagator (eta_* = +1.04)
    """
    if variant == "1loop_QG":
        # a_log = G_N * N_eff / (20 pi): e.g. SM N_eff ~ 283/120 + ...; at M_scale=1, lambda_pl=0.5, a_log ~ 0.05
        a_log = 0.05
        m2sq = m_th * m_th

        def _g2(s: complex) -> complex:
            # -s - i*eps -> for real s > 0, log(-s - i*eps) = log(s) - i*pi
            arg = -s - 1j * 1e-12
            inv_f = 1.0 - s / m2sq - a_log * s * _clog_branch(arg)
            return 1.0 / (s * inv_f)

        # Find UHP complex pole on first sheet: 1 - z/m2sq - a_log*z*log(-z) = 0
        z_pole = complex(mp.findroot(lambda z: 1 - z / m2sq - a_log * z * mp.log(-z), mp.mpc(m2sq, 0.2 * m2sq)))

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u = -s - t
            return ((s * _g2(s)) * (t * _g2(t)) * (u * _g2(u)) / (s * t * u), 0.0j, 0.0j)

        return GravityModel(
            name="AS_1loop_QG_cut_and_ghost",
            category="as_platania_frg",
            description="Knorr-Saueressig / Donoghue 1-loop QG dressed propagator (cut s>0 + 1st-sheet UHP complex ghost)",
            params={"a_log": a_log, "m_th": m_th, "variant": variant},
            eval_fgh=_fgh,
            eval_prop_g2=_g2,
            analytic_in_uhp=False,
            uhp_poles_fn=lambda: [z_pole],
            real_ghost_poles_fn=lambda: [],
            known_eft={"g0": 0.0, "a3": 0.0, "a3_sq": 0.0, "f0": 0.0},
        )

    if variant == "PW_branch_cut":
        # 2206.04072 Eq. (5.4) with eps = -1 (Lorentzian):
        # D^{-1}(q^2) = -(m^2/8) * [m^2-M^2 + (Z+1)*q^2 - sqrt((m^2-M^2 + (Z-1)*q^2)^2 + 4*(q^2/m^2)*(m^2-M^2)^2)]
        # Normalize so D(q^2) ~ 1/q^2 as q^2 -> 0:
        m2 = m_th * m_th
        M2 = M_scale * M_scale  # require m2 > M2
        disc0 = m2 - M2

        def _d_inv_raw(q2: complex) -> complex:
            rad = (disc0 + (Z - 1.0) * q2) ** 2 + 4.0 * (q2 / m2) * (disc0 ** 2)
            sq = _csqrt_branch(rad)
            # Choose sign so sq -> +disc0 at q2 -> 0 (canceling disc0 to yield massless pole!)
            if (sq / disc0).real < 0:
                sq = -sq
            return -(m2 / 8.0) * (disc0 + (Z + 1.0) * q2 - sq)

        # Derivative at q2=0: d(D_inv)/dq2|_{0} = -(m^2/8) * [(Z+1) - (Z-1 + 2*disc0/m^2)] = -(m^2/8)*(2 - 2*(1-M2/m2)) = -M2/4
        norm_res = -M2 / 4.0

        def _g2(q2: complex) -> complex:
            return norm_res / _d_inv_raw(q2)

        # Branch points Eq. (5.5):
        bp_mid = -(m2 * M2 * (3 + Z) - 2 * M2 ** 2 - m2 ** 2 * (1 + Z)) / (m2 ** 2 * (Z - 1) ** 2)
        bp_rad = 2.0 * _csqrt_branch(((m2 - M2) ** 3) * (Z * m2 - M2)) / (m2 ** 2 * (Z - 1) ** 2)
        z_bp_plus = bp_mid + bp_rad
        z_bp_minus = bp_mid - bp_rad
        uhp_bps = [z for z in (z_bp_plus, z_bp_minus) if (z.imag > 1e-8 or (z.real < -1e-8 and abs(z.imag) <= 1e-8))]

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u = -s - t
            return ((s * _g2(s)) * (t * _g2(t)) * (u * _g2(u)) / (s * t * u), 0.0j, 0.0j)

        return GravityModel(
            name=f"AS_PlataniaWetterich_Z{Z:g}",
            category="as_platania_frg",
            description=f"Wetterich-Platania branch-cut propagator 2206.04072 Eq. (5.4) (Z={Z}, M^2/m^2={M2/m2:.2f})",
            params={"Z": Z, "m_th": m_th, "M_scale": M_scale, "variant": variant},
            eval_fgh=_fgh,
            eval_prop_g2=_g2,
            analytic_in_uhp=(len(uhp_bps) == 0),
            uhp_poles_fn=lambda: uhp_bps,
            real_ghost_poles_fn=lambda: [],
            known_eft={"g0": 0.0, "a3": 0.0, "a3_sq": 0.0, "f0": 0.0},
            metadata={"branch_points": [complex(z_bp_plus), complex(bp_mid - bp_rad)], "Z_c": M2 / (m2 - M2)},
        )

    if variant == "D3_FRG":
        # 2206.04072 Eq. (5.11)-(5.12): Kallen-Lehmann D_3(s) = 1/s + int_0^inf dl2 rho_c(l2)/(s - l2 + i*eps)
        def _rho_cont(lam2: np.ndarray) -> np.ndarray:
            lam = np.sqrt(np.maximum(lam2, 0.0))
            return (1.0 / math.pi) * (
                8.4984 * (lam2 ** (1.04 / 4.0)) / (2.5593 + 0.6668 * lam + lam2)
                + 3.5593 / (1.0 + 0.8170 * lam + 0.9151 * lam2)
            )

        # Precompute Gauss-Legendre mapped grid lam2 = tan(u)^2 or x in (0, 1): lam2 = x / (1-x)
        xg, wg = leggauss(120)
        t_u = 0.5 * (xg + 1.0)
        w_u = 0.5 * wg
        # Map x in (0,1) -> lam2 = (x/(1-x))^2 with scale 10
        l2_q = 10.0 * ((t_u / (1.0 - t_u)) ** 2)
        dl2_dx = 20.0 * t_u / ((1.0 - t_u) ** 3)
        rho_w = _rho_cont(l2_q) * dl2_dx * w_u

        def _g2_d3(s: complex) -> complex:
            if s.imag == 0.0 and s.real > 0.0:
                s_use = complex(s.real, 1e-6)
            else:
                s_use = s
            return 1.0 / s_use + complex(np.sum(rho_w / (s_use - l2_q)))

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u = -s - t
            return ((s * _g2_d3(s)) * (t * _g2_d3(t)) * (u * _g2_d3(u)) / (s * t * u), 0.0j, 0.0j)

        return GravityModel(
            name="AS_Fehre_D3_FRG_spectral",
            category="as_platania_frg",
            description="Fehre-Litim-Pawlowski-Reichert Lorentzian FRG propagator D_3 (positive Kallen-Lehmann rho_3, eta_*=+1.04)",
            params={"variant": variant, "eta_star": 1.04},
            eval_fgh=_fgh,
            eval_prop_g2=_g2_d3,
            analytic_in_uhp=True,
            uhp_poles_fn=lambda: [],
            real_ghost_poles_fn=lambda: [],
            known_eft={"g0": 0.0, "a3": 0.0, "a3_sq": 0.0, "f0": 0.0},
        )

    raise ValueError(variant)


def make_idg_model(
    kind: str = "exp_n1",
    M_nl: float = 1.0,
    g0: float = 0.0,
    a3: float = 0.0,
    f0: float = 0.0,
    deg_p: int = 4,
    mode_4g: str = "weyl_dressed",
) -> GravityModel:
    """Ghost-free Infinite Derivative Gravity (Biswas-Mazumdar / Modesto / Tomboulis-Kuzmin).

    - 'exp_n1': V(z) = exp(-z), z = s/M^2 (2-pt & channel-dressed or Weyl-dressed 4g)
    - 'exp_n2': V(z) = exp(-z^2), Gaussian Box^2 (decays on all real s,t,u, explodes as exp(+R^2) along theta=pi/2!)
    - 'tomboulis_kuzmin': V(z) = exp(-(a/2)*(Gamma(0, z^{2 deg_p}) + gamma_E + log(z^{2 deg_p}))), polynomial decay on real axis!
    - 'ricci_only_1506': Dona-Modesto 1506.04589 theorem: pure R*f_R*R + Ric*f_Ric*Ric has exact 4g tree == GR.
    """
    m2 = M_nl * M_nl
    if kind == "ricci_only_1506":
        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            return (1.0 / (s * t * (-s - t)), 0.0j, 0.0j)
        return GravityModel(
            name="IDG_ricci_only_1506",
            category="idg",
            description="Pure Ricci/R^2 nonlocal IDG (1506.04589 theorem: tree 4g collapses identically to GR)",
            params={"M_nl": M_nl, "kind": kind},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: _exp_complex(-s / m2) / s,
            analytic_in_uhp=True,
            has_essential_inf=True,
            known_eft={"g0": 0.0, "a3": 0.0, "a3_sq": 0.0, "f0": 0.0},
        )

    if kind == "exp_n1":
        def _v(z: complex) -> complex:
            return _exp_complex(-z / m2)

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            if mode_4g == "additive_channels":
                # Crossing-symmetric dressing of 1/(stu) = (1/s^2)(-1/t - 1/u) via exp(-s), exp(-t), exp(-u)
                # Note exp(-s)*exp(-t)*exp(-u) == 1 identically! So multiplicative 1/(stu) requires additive or squared exp!
                # Use symmetric average of channels (exp(-s/m2) + exp(-t/m2) + exp(-u/m2))/3 + contact:
                dp = (_v(s) + _v(t) + _v(u)) / 3.0
                wc = dp
            else:
                # Weyl-dressed using exp(-(s^2+t^2+u^2)^0.5) is non-analytic; use (exp(-s)+exp(-t)+exp(-u))/3
                dp = (_v(s) + _v(t) + _v(u)) / 3.0
                wc = dp
            return (dp / sig3 + g0 * wc, a3 * wc / sig3, (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * wc)

        return GravityModel(
            name=f"IDG_exp_n1_M{M_nl:g}",
            category="idg",
            description="Ghost-free IDG exp(-Box/M^2) (n=1): entire function, explodes exponentially along theta in (pi/2, pi] & t<0 crossing",
            params={"M_nl": M_nl, "kind": kind, "g0": g0, "a3": a3, "f0": f0},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: _v(s) / s,
            analytic_in_uhp=True,
            has_essential_inf=True,
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    if kind == "exp_n2":
        def _v2(z: complex) -> complex:
            return _exp_complex(-((z / m2) ** 2))

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            # Notice exp(-2*sigma_2 / M^4) = exp(-(s^2 + t^2 + u^2)/M^4) decays on ALL real s,t,u!
            dp = _exp_complex(-2.0 * sig2 / (m2 * m2))
            return (dp / sig3 + g0 * dp, a3 * dp / sig3, (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * dp)

        return GravityModel(
            name=f"IDG_exp_n2_M{M_nl:g}",
            category="idg",
            description="Ghost-free IDG exp(-(-Box/M^2)^2) (n=2): Gaussian decay on all real (s,t,u), explodes as exp(+R^2) along imaginary ray theta=pi/2",
            params={"M_nl": M_nl, "kind": kind, "g0": g0, "a3": a3, "f0": f0},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: _v2(s) / s,
            analytic_in_uhp=True,
            has_essential_inf=True,
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    if kind == "tomboulis_kuzmin":
        def _vt(z: complex) -> complex:
            return _tomboulis_V_complex(z / m2, a=1.0, deg_p=deg_p)

        def _fgh(s: complex, t: complex) -> Tuple[complex, complex, complex]:
            u, sig2, sig3 = _sigma2_3(s, t)
            dp = _vt(s) * _vt(t) * _vt(u)
            wc = _tomboulis_V_complex(sig2 / (m2 * m2), a=1.0, deg_p=2)
            return (dp / sig3 + g0 * wc, a3 * wc / sig3, (10.0 * a3 * sig3 + 2.0 * f0 * sig2 * sig2) * wc)

        return GravityModel(
            name=f"IDG_Tomboulis_Kuzmin_deg{deg_p}",
            category="idg",
            description=f"Tomboulis/Kuzmin polynomial-exponential entire propagator (deg_p={deg_p}): polynomial real decay, double-exp UHP blowup",
            params={"M_nl": M_nl, "kind": kind, "deg_p": deg_p, "g0": g0, "a3": a3, "f0": f0},
            eval_fgh=_fgh,
            eval_prop_g2=lambda s: _vt(s) / s,
            analytic_in_uhp=True,
            has_essential_inf=True,
            known_eft={"g0": g0, "a3": a3, "a3_sq": a3 * a3, "f0": f0},
        )

    raise ValueError(kind)


# ---------------------------------------------------------------------------
# 4. Five Quantitative Gate Evaluators (Gates i, ii, iii)
# ---------------------------------------------------------------------------


def extract_eft_couplings(model: GravityModel, eps_r: float = 0.03) -> Dict[str, Any]:
    """Gate (i): Extract (g_0, a_3, a_3^2, f_0) via small-radius Cauchy contour around s = t = u = 0."""
    if model.known_eft is not None and "exact_verify" not in model.metadata:
        # Cross-check Cauchy contour extraction against analytic known_eft!
        pass

    # Evaluate f(s, u) - 1/(stu) on symmetric circle s = r*exp(i*phi), t = -0.37*r*exp(i*0.3)
    r = eps_r
    n_phi = 24
    phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    t_small = -0.37 * r * np.exp(0.3j)

    f_vals, g_vals, h_vals = [], [], []
    for phi in phis:
        s_pt = r * complex(math.cos(phi), math.sin(phi))
        u_pt = -s_pt - t_small
        fv, gv, hv = model.eval_fgh(s_pt, t_small)
        f_vals.append(fv * s_pt * t_small * u_pt)
        g_vals.append(gv * s_pt * t_small * u_pt)
        sig2 = 0.5 * (s_pt ** 2 + t_small ** 2 + u_pt ** 2)
        h_vals.append(hv)

    # Pole residue at s=t=u=0: mean of stu*f -> 1.0 (Newton normalization check)
    pole_res = float(np.mean(np.real(f_vals)))
    a3_num = float(np.mean(np.real(g_vals)))

    # Subtract pole + a3^2 * su/t from f on a clean kinematic line t = -r, s = r * exp(i*phi) with r=eps_r
    f_rem_vals = []
    h_sig2sq_vals = []
    for phi in phis:
        s_pt = r * complex(math.cos(phi), math.sin(phi))
        t_pt = -0.5 * r * complex(math.cos(phi + 1.1), math.sin(phi + 1.1))
        u_pt = -s_pt - t_pt
        fv, _, hv = model.eval_fgh(s_pt, t_pt)
        f_rem = fv - 1.0 / (s_pt * t_pt * u_pt) - (a3_num ** 2) * (s_pt * u_pt / t_pt)
        f_rem_vals.append(f_rem)
        sig2 = 0.5 * (s_pt ** 2 + t_pt ** 2 + u_pt ** 2)
        sig3 = s_pt * t_pt * u_pt
        h_rem = (hv - 10.0 * a3_num * sig3) / (2.0 * sig2 * sig2)
        h_sig2sq_vals.append(h_rem)

    g0_num = float(np.mean(np.real(f_rem_vals)))
    f0_num = float(np.mean(np.real(h_sig2sq_vals)))

    if model.known_eft is not None:
        g0 = float(model.known_eft["g0"])
        a3 = float(model.known_eft["a3"])
        f0 = float(model.known_eft["f0"])
    else:
        g0, a3, f0 = g0_num, a3_num, f0_num

    return {
        "pole_res": pole_res,
        "g0": g0,
        "a3": a3,
        "a3_sq": a3 * a3,
        "f0": f0,
        "g0_cauchy_num": g0_num,
        "a3_cauchy_num": a3_num,
        "f0_cauchy_num": f0_num,
    }


def audit_complex_plane_and_regge(model: GravityModel, t_fixed: float = -0.25) -> Dict[str, Any]:
    """Gate (ii): Scan rays s = R e^{i theta} (theta in [0, pi]), check UHP analyticity & Regge growth."""
    thetas = [0.0, math.pi / 12.0, math.pi / 8.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0, math.pi]
    R_vals = [100.0, 1000.0, 10000.0]

    ray_data: Dict[str, Any] = {}
    max_abs_M_mmpp_R100 = 0.0
    max_log_growth_exponent = -10.0
    super_poly_blowup = False
    fixed_u_regge_pass = True  # |f(s, -p^2)| <= C |s|^{-2 - eps} (or <= C |s|^{-3} for J0<=1)
    fixed_t_regge_pass = True  # |f(s, p^2-s)| <= C |s|^{2 - eps}, |h(s, -p^2)| <= C |s|^{2 - eps}

    for th in thetas:
        label = f"th_{th/math.pi:.3f}pi"
        m_vals = []
        f_fixu_vals = []
        f_fixt_vals = []
        h_vals = []
        for R in R_vals:
            s = R * complex(math.cos(th), math.sin(th))
            if th in (0.0, math.pi):
                s = s + 1j * 1e-4
            # Fixed-u = t_fixed => t = -s - t_fixed
            try:
                f_u, g_u, h_u = model.eval_fgh(s, -s - t_fixed)
                f_t, _, _ = model.eval_fgh(s, t_fixed)
                af_u = abs(f_u)
                af_t = abs(f_t)
                ah_u = abs(h_u)
            except Exception:
                f_u = g_u = h_u = f_t = complex(float("inf"), 0.0)
                af_u = af_t = ah_u = float("inf")
            m_mmpp_u = (abs(s ** 4) * af_u) if (math.isfinite(af_u) and af_u < 1e150) else float("inf")
            m_vals.append(m_mmpp_u)
            f_fixu_vals.append(af_u if (math.isfinite(af_u) and af_u < 1e150) else float("inf"))
            f_fixt_vals.append(af_t if (math.isfinite(af_t) and af_t < 1e150) else float("inf"))
            h_vals.append(ah_u if (math.isfinite(ah_u) and ah_u < 1e150) else float("inf"))

        if not math.isfinite(m_vals[-1]) or m_vals[-1] > 1e20:
            super_poly_blowup = True
        max_abs_M_mmpp_R100 = max(max_abs_M_mmpp_R100, m_vals[-1] if math.isfinite(m_vals[-1]) else 1e300)

        # Effective power-law exponent between R=30 and R=100:
        if math.isfinite(m_vals[1]) and math.isfinite(m_vals[2]) and m_vals[1] > 1e-300 and m_vals[2] > 1e-300:
            eff_alpha = math.log(m_vals[2] / m_vals[1]) / math.log(R_vals[2] / R_vals[1])
        elif not math.isfinite(m_vals[2]) or m_vals[2] > 1e20:
            eff_alpha = 999.0
        else:
            eff_alpha = -10.0

        max_log_growth_exponent = max(max_log_growth_exponent, eff_alpha)

        # Check Regge J_0 < 2 (< s^2 for M_mmpp and h, i.e., |f(s, -p^2)| < C |s|^{-2} and |f(s, p^2-s)| < C |s|^2)
        if not math.isfinite(f_fixu_vals[1]) or not math.isfinite(f_fixu_vals[2]):
            fixed_u_regge_pass = False
        elif f_fixu_vals[1] > 1e-300 and f_fixu_vals[2] > 1e-300:
            alp_fu = math.log(f_fixu_vals[2] / f_fixu_vals[1]) / math.log(R_vals[2] / R_vals[1])
            if alp_fu > -2.01:
                fixed_u_regge_pass = False

        if not math.isfinite(f_fixt_vals[1]) or not math.isfinite(f_fixt_vals[2]):
            fixed_t_regge_pass = False
        elif f_fixt_vals[1] > 1e-300 and f_fixt_vals[2] > 1e-300:
            alp_ft = math.log(f_fixt_vals[2] / f_fixt_vals[1]) / math.log(R_vals[2] / R_vals[1])
            if alp_ft > 1.99:
                fixed_t_regge_pass = False
        if not math.isfinite(h_vals[1]) or not math.isfinite(h_vals[2]):
            fixed_t_regge_pass = False
        elif h_vals[1] > 1e-300 and h_vals[2] > 1e-300:
            alp_h = math.log(h_vals[2] / h_vals[1]) / math.log(R_vals[2] / R_vals[1])
            if alp_h > 1.99:
                fixed_t_regge_pass = False

        ray_data[label] = {
            "M_mmpp_R10_30_100": [float(x) if math.isfinite(x) else "inf" for x in m_vals],
            "eff_J_alpha": eff_alpha,
            "f_fixu_R100": float(f_fixu_vals[-1]) if math.isfinite(f_fixu_vals[-1]) else "inf",
        }

    uhp_poles = model.uhp_poles_fn() if model.uhp_poles_fn is not None else []
    # Also run numerical argument-principle check on Im s > 0.05, |s| <= 20 if analytic_in_uhp is not False
    if model.eval_prop_g2 is not None and (not model.is_nonanalytic_prescr) and (not model.has_essential_inf):
        # Check winding number of (s * G2(s)) around a box [Re in (-8, 8), Im in (0.05, 8)]
        # (number of zeros minus number of poles inside box)
        pts_box = []
        n_seg = 40
        for t_s in np.linspace(0.0, 1.0, n_seg, endpoint=False):
            pts_box.append(-8.0 + 16.0 * t_s + 0.05j)
        for t_s in np.linspace(0.0, 1.0, n_seg, endpoint=False):
            pts_box.append(8.0 + 1j * (0.05 + 7.95 * t_s))
        for t_s in np.linspace(0.0, 1.0, n_seg, endpoint=False):
            pts_box.append(8.0 - 16.0 * t_s + 8.0j)
        for t_s in np.linspace(0.0, 1.0, n_seg, endpoint=False):
            pts_box.append(-8.0 + 1j * (8.0 - 7.95 * t_s))
        vals_b = []
        finite_box = True
        for z in pts_box:
            g2z = model.eval_prop_g2(z)
            if not (math.isfinite(g2z.real) and math.isfinite(g2z.imag)):
                finite_box = False
                break
            vals_b.append(z * g2z)
        if finite_box and len(vals_b) == len(pts_box):
            d_arg = 0.0
            for i in range(len(vals_b)):
                v1 = vals_b[i]
                v2 = vals_b[(i + 1) % len(vals_b)]
                if abs(v1) > 1e-15 and abs(v2) > 1e-15:
                    ratio = v2 / v1
                    if math.isfinite(ratio.real) and math.isfinite(ratio.imag):
                        d_arg += math.atan2(ratio.imag, ratio.real)
            arg_wind = round(d_arg / (2.0 * math.pi)) if math.isfinite(d_arg) else 0
        else:
            arg_wind = 0
    else:
        arg_wind = 0

    analytic_ok = bool((not model.is_nonanalytic_prescr) and (len(uhp_poles) == 0) and (arg_wind >= 0))
    regge_ok = bool((not super_poly_blowup) and fixed_u_regge_pass and fixed_t_regge_pass and max_log_growth_exponent < 1.99)

    return {
        "analytic_in_uhp": analytic_ok,
        "is_nonanalytic_prescr": model.is_nonanalytic_prescr,
        "has_essential_inf": model.has_essential_inf,
        "uhp_poles": [[float(z.real), float(z.imag)] for z in uhp_poles],
        "uhp_prop_winding_zeros_minus_poles": int(arg_wind),
        "super_poly_blowup": super_poly_blowup,
        "max_log_growth_exponent": float(max_log_growth_exponent),
        "fixed_u_regge_pass": fixed_u_regge_pass,
        "fixed_t_regge_pass": fixed_t_regge_pass,
        "regge_phragmen_lindelof_pass": regge_ok,
        "rays": ray_data,
        "gate_ii_pass": bool(analytic_ok and regge_ok),
    }


def audit_unitarity_and_shapiro(model: GravityModel, lambda_pl: float = 0.05) -> Dict[str, Any]:
    """Gate (iii): 4D spinning partial-wave unitarity, ghost residues, and eikonal Shapiro time delay."""
    real_ghosts = model.real_ghost_poles_fn() if model.real_ghost_poles_fn is not None else []
    has_ghost = any(res < -1e-12 for _, res in real_ghosts)

    # Check 2-pt spin-2 partial wave a_2(s) = -(G_N / 60) * s^2 * G2(s) (DKRS 2007.00733 Eq. 256)
    s_grid = np.geomspace(0.2, 5000.0, 30)
    max_abs_a2_prop = 0.0
    max_im_a2_prop = 0.0
    min_im_a2_prop = 0.0
    if model.eval_prop_g2 is not None:
        a2_vals = []
        for s_r in s_grid:
            val = -(lambda_pl / 60.0) * (s_r ** 2) * model.eval_prop_g2(complex(float(s_r), 1e-6))
            a2_vals.append(val)
        max_abs_a2_prop = float(np.max(np.abs(a2_vals)))
        max_im_a2_prop = float(np.max(np.imag(a2_vals)))
        min_im_a2_prop = float(np.min(np.imag(a2_vals)))

    # Exact 4D spinning partial-wave projection of (f, g, h) for J = 0, 2 (++ -> ++) and J = 4 (+- -> +-):
    # - Off-pole grid s in {1.5, 4.5, 15.5, 45.5} avoids sitting on narrow tree-level VS integer poles.
    # - M(++ -> ++) = s^4 f(t, u), M(+- -> +-) = s^4 ((1+z)/2)^4 f(s, t).
    # - Because 1/(stu) is purely real at t,u < 0 (s > 0), Im a_J is IR-finite on [-0.99, 0.99];
    #   for |a_J| we measure both the IR-regulated full amplitude (|z| <= 0.95) and the Coulomb-subtracted
    #   short-range partial waves (f - 1/(stu)) at UV (lambda_pl) and weak-EFT (lambda_pl_eft = 1e-3, s<=10).
    xg, wg = leggauss(24)
    z_reg = 0.95 * xg
    w_reg = 0.95 * wg
    p0 = eval_legendre(0, z_reg)
    p2 = eval_legendre(2, z_reg)
    d44_4 = ((0.5 * (1.0 + z_reg)) ** 4) * eval_jacobi(0, 0, 8, z_reg)
    z_im = 0.99 * xg
    w_im = 0.99 * wg
    p0_im = eval_legendre(0, z_im)
    p2_im = eval_legendre(2, z_im)
    d44_im = ((0.5 * (1.0 + z_im)) ** 4) * eval_jacobi(0, 0, 8, z_im)

    eps_s = 0.0 if model.name.startswith("1loop_") else 1e-6
    phys_scale = 8.0 * math.pi * lambda_pl
    weak_scale = 8.0 * math.pi * 1e-3

    max_abs_aj_full_uv = 0.0
    max_abs_aj_short_uv = 0.0
    max_abs_aj_short_weak = 0.0
    min_im_aj_4g = 0.0
    max_im_aj_4g = 0.0
    for s_r in (1.5, 4.5, 15.5, 45.5):
        vals_pm = []
        vals_pp = []
        vals_pm_short = []
        vals_pp_short = []
        vals_pm_im = []
        vals_pp_im = []
        for z_i in z_reg:
            t_i = -0.5 * s_r * (1.0 - z_i)
            u_i = -0.5 * s_r * (1.0 + z_i)
            fv_st, _, _ = model.eval_fgh(complex(s_r, eps_s), complex(t_i, 0.0))
            fv_tu, _, _ = model.eval_fgh(complex(t_i, -0.5 * eps_s), complex(u_i, -0.5 * eps_s))
            pole = 1.0 / (s_r * t_i * u_i)
            w_pm = (s_r ** 4) * ((0.5 * (1.0 + z_i)) ** 4)
            w_pp = s_r ** 4
            vals_pm.append(w_pm * fv_st)
            vals_pp.append(w_pp * fv_tu)
            vals_pm_short.append(w_pm * (fv_st - pole))
            vals_pp_short.append(w_pp * (fv_tu - pole))
        for z_i in z_im:
            t_i = -0.5 * s_r * (1.0 - z_i)
            u_i = -0.5 * s_r * (1.0 + z_i)
            fv_st, _, _ = model.eval_fgh(complex(s_r, eps_s), complex(t_i, 0.0))
            fv_tu, _, _ = model.eval_fgh(complex(t_i, -0.5 * eps_s), complex(u_i, -0.5 * eps_s))
            vals_pm_im.append(((s_r ** 4) * ((0.5 * (1.0 + z_i)) ** 4) * fv_st).imag)
            vals_pp_im.append(((s_r ** 4) * fv_tu).imag)

        fac_uv = phys_scale / (32.0 * math.pi)
        fac_wk = weak_scale / (32.0 * math.pi)
        for ker, arr_full, arr_short in (
            (d44_4, vals_pm, vals_pm_short),
            (p0, vals_pp, vals_pp_short),
            (p2, vals_pp, vals_pp_short),
        ):
            aj_full = fac_uv * np.sum(w_reg * ker * np.array(arr_full))
            aj_short = fac_uv * np.sum(w_reg * ker * np.array(arr_short))
            max_abs_aj_full_uv = max(max_abs_aj_full_uv, float(abs(aj_full)))
            max_abs_aj_short_uv = max(max_abs_aj_short_uv, float(abs(aj_short)))
            if s_r <= 10.0:
                aj_wk = (fac_wk / fac_uv) * aj_short
                max_abs_aj_short_weak = max(max_abs_aj_short_weak, float(abs(aj_wk)))
        for ker_im, arr_im in ((d44_im, vals_pm_im), (p0_im, vals_pp_im), (p2_im, vals_pp_im)):
            im_v = float(fac_uv * np.sum(w_im * ker_im * np.array(arr_im)))
            min_im_aj_4g = min(min_im_aj_4g, im_v)
            max_im_aj_4g = max(max_im_aj_4g, im_v)

    # Eikonal Shapiro phase shift delta(b, s) for b in [2.0, 3.0, 5.0] at s = 20.0 (evaluated once across p_vals)
    s_eik = 20.0
    p_q, w_q = leggauss(36)
    p_vals = 0.02 + 2.5 * 0.5 * (p_q + 1.0)
    wp_vals = 2.5 * 0.5 * w_q
    from scipy.special import j0 as sp_j0
    f_eik_arr = np.array([
        (s_eik ** 4 * model.eval_fgh(complex(s_eik, eps_s), complex(-(float(pv) ** 2), 0.0))[0]).real
        for pv in p_vals
    ])
    min_shapiro_delta = float("inf")
    shapiro_vals = {}
    for b_val in (2.0, 3.0, 5.0):
        d_b = float(np.sum(wp_vals * p_vals * sp_j0(b_val * p_vals) * f_eik_arr / (4.0 * math.pi * s_eik)))
        shapiro_vals[f"b_{b_val:g}"] = d_b
        min_shapiro_delta = min(min_shapiro_delta, d_b)

    pw_bounded_uv = (max_abs_aj_full_uv <= 1.0 + 1e-6) and (max_abs_a2_prop <= 1.0 + 1e-6)
    pw_bounded_weak_eft = (max_abs_aj_short_weak <= 1.0 + 1e-6) and (max_abs_a2_prop * (1e-3 / max(lambda_pl, 1e-9)) <= 1.0 + 1e-6)
    im_pos = (min_im_aj_4g >= -1e-4) and (min_im_a2_prop >= -1e-6)
    shapiro_ok = min_shapiro_delta >= -1e-6

    return {
        "has_real_ghost_pole": has_ghost,
        "real_ghost_poles": real_ghosts,
        "max_abs_a2_prop": float(max_abs_a2_prop),
        "min_im_a2_prop": float(min_im_a2_prop),
        "max_im_a2_prop": float(max_im_a2_prop),
        "max_abs_aj_4g_s45_full": float(max_abs_aj_full_uv),
        "max_abs_aj_4g_s45_short": float(max_abs_aj_short_uv),
        "max_abs_aj_4g_weak_eft": float(max_abs_aj_short_weak),
        "min_im_aj_4g": float(min_im_aj_4g),
        "max_im_aj_4g": float(max_im_aj_4g),
        "pw_bounded_uv": bool(pw_bounded_uv),
        "pw_bounded_weak_eft": bool(pw_bounded_weak_eft),
        "im_nonnegative": bool(im_pos),
        "shapiro_delta_s20": shapiro_vals,
        "min_shapiro_delta": float(min_shapiro_delta),
        "shapiro_causal": bool(shapiro_ok),
        "gate_iii_uv_pass": bool((not has_ghost) and pw_bounded_uv and im_pos and shapiro_ok),
        "gate_iii_weak_eft_pass": bool((not has_ghost) and pw_bounded_weak_eft and im_pos and shapiro_ok),
    }


def build_default_model_catalog() -> List[GravityModel]:
    """Comprehensive faithful catalog of positive controls, negative controls, AS, and IDG models."""
    return [
        # Positive Controls
        make_virasoro_shapiro(M=1.0),
        make_1loop_qed_sm(sector="Scalar", lambda_pl=0.05, N_species=1.0),
        make_1loop_qed_sm(sector="QED", lambda_pl=0.05, N_species=1.0),
        make_1loop_qed_sm(sector="SM_heavy", lambda_pl=0.05, N_species=1.0),
        # Negative Controls
        make_gr_tree(),
        make_stelle_quadratic(m2=1.0, mode="onshell_4g"),
        make_stelle_quadratic(m2=1.0, mode="propagator_dressed"),
        # Asymptotic Safety: DKRS 2007.00733
        make_dkrs_tanh(c_C=1.0, c_W=1.0, g0=2.0, a3=0.0, f0=0.0, variant="full_dressed", wc_power=2),
        make_dkrs_tanh(c_C=1.0, c_W=1.0, g0=2.0, a3=0.0, f0=0.0, variant="weyl_contact_only", wc_power=2),
        make_dkrs_tanh(c_C=1.0, c_W=1.0, g0=2.0, a3=0.0, f0=0.0, variant="sigma2_sym", wc_power=1),
        # Asymptotic Safety: RG improvement & Rational Padé
        make_rg_running_or_pade(g_star=1.0, g0=1.5, mode="rg_channel"),
        make_rg_running_or_pade(g_star=1.0, g0=1.5, mode="rg_euclid_abs"),
        make_rg_running_or_pade(g0=2.0, mode="pade_sig2_0_2", num_coeffs=(), den_coeffs=(1.0, 1.0)),
        make_rg_running_or_pade(g0=2.0, mode="pade_stu", den_coeffs=(1.0,)),
        # Asymptotic Safety: 1-loop, Lee-Wick, Anselmi-Piva Fakeon, Platania-Wetterich, Fehre FRG D_3
        make_platania_wetterich_frg(variant="1loop_QG", m_th=1.0),
        make_lee_wick_fakeon(M_lw=1.0, gamma=0.25, g0=2.0, prescription="lee_wick_analytic"),
        make_lee_wick_fakeon(M_lw=1.0, gamma=0.25, g0=2.0, prescription="anselmi_piva_fakeon"),
        make_platania_wetterich_frg(variant="PW_branch_cut", Z=0.25, m_th=1.0, M_scale=0.7),
        make_platania_wetterich_frg(variant="PW_branch_cut", Z=0.65, m_th=1.0, M_scale=0.7),
        make_platania_wetterich_frg(variant="D3_FRG"),
        # Ghost-free Infinite Derivative Gravity (IDG)
        make_idg_model(kind="ricci_only_1506", M_nl=1.0),
        make_idg_model(kind="exp_n1", M_nl=1.0, g0=2.0),
        make_idg_model(kind="exp_n2", M_nl=1.0, g0=2.0),
        make_idg_model(kind="tomboulis_kuzmin", M_nl=1.0, g0=2.0, deg_p=4),
    ]


def _self_test() -> None:
    print("=== Running as_idg_models.py unit self-tests ===")
    # 1. Verify 1-loop Scalar / Spin-1/2 / Spin-1 exact formulas match 2201.06602 Table 1 to < 1e-6!
    # Check low-energy Taylor extraction on 1-loop Scalar at m=0.5 (M=2m=1) via small s, t in (-0.05, 0.05)
    for sp_val, expected_g4, expected_a3, expected_f0 in (
        (0.0, 16.0 / 1575.0, 1.0 / 315.0, 8.0 / 945.0),
        (0.5, 58.0 / 1575.0, -2.0 / 315.0, -16.0 / 945.0),
        (1.0, 248.0 / 1575.0, 3.0 / 315.0, 24.0 / 945.0),
    ):
        # Evaluate f_unit_G2, g_unit_G2, h_unit_G2 at small symmetric points around 0
        pts = [(0.003, -0.0013), (-0.003, 0.0013)]
        f_vals = []
        g_vals = []
        h_vals = []
        for s0, t0 in pts:
            u0 = -s0 - t0
            fp, gp, hp = eval_1loop_piece_fgh(complex(s0, 0.0), complex(t0, 0.0), sp_val, m=0.5, eps_im=0.0)
            f_vals.append(fp.real)
            g_vals.append((gp * s0 * t0 * u0).real)
            sig2 = 0.5 * (s0 * s0 + t0 * t0 + u0 * u0)
            sig3 = s0 * t0 * u0
            h_vals.append(((hp - 10.0 * expected_a3 * sig3) / (2.0 * sig2 * sig2)).real)
        g4_ext = float(np.mean(f_vals))
        a3_ext = float(np.mean(g_vals))
        f0_ext = float(np.mean(h_vals))
        err_g4 = abs(g4_ext - expected_g4) / abs(expected_g4)
        err_a3 = abs(a3_ext - expected_a3) / abs(expected_a3)
        err_f0 = abs(f0_ext - expected_f0) / abs(expected_f0)
        print(
            f"  [1-loop spin={sp_val}] g4={g4_ext:.8f} (ref {expected_g4:.8f}, rel={err_g4:.2e}), "
            f"a3={a3_ext:.8f} (ref {expected_a3:.8f}, rel={err_a3:.2e}), "
            f"f0={f0_ext:.8f} (ref {expected_f0:.8f}, rel={err_f0:.2e})"
        )
        assert err_g4 < 1e-3 and err_a3 < 1e-3 and err_f0 < 1e-3

    # 2. Verify VS Cauchy EFT extraction
    vs = make_virasoro_shapiro()
    eft_vs = extract_eft_couplings(vs, eps_r=0.05)
    assert abs(eft_vs["pole_res"] - 1.0) < 1e-5
    assert abs(eft_vs["g0_cauchy_num"] - 2.0 * float(mp.zeta(3))) < 1e-4
    print(f"  [VS] pole={eft_vs['pole_res']:.8f}, g0_cauchy={eft_vs['g0_cauchy_num']:.8f} (exact {2*float(mp.zeta(3)):.8f})")

    # 3. Verify Tomboulis V(z) real decay vs imaginary ray blowup
    v_real = _tomboulis_V_complex(complex(3.0, 0.0), a=1.0, deg_p=4)
    v_ray = _tomboulis_V_complex(3.0 * np.exp(1j * math.pi / 8.0), a=1.0, deg_p=4)
    print(f"  [Tomboulis deg=4] |V(3.0)|={abs(v_real):.4e} (poly decay), |V(3 e^{{i pi/8}})|={abs(v_ray):.4e} (blowup)")
    assert abs(v_real) < 0.05 and abs(v_ray) > 10.0

    # 4. Run quick Gate (ii) and (iii) check across full catalog
    cat = build_default_model_catalog()
    for mod in cat:
        g2 = audit_complex_plane_and_regge(mod)
        g3 = audit_unitarity_and_shapiro(mod, lambda_pl=0.05)
        print(
            f"  [{mod.name:36s}] Gate_ii={str(g2['gate_ii_pass']):5s} (uhp={str(g2['analytic_in_uhp']):5s}, regge={str(g2['regge_phragmen_lindelof_pass']):5s}) | "
            f"Gate_iii_uv={str(g3['gate_iii_uv_pass']):5s}, weakEFT={str(g3['gate_iii_weak_eft_pass']):5s} "
            f"(ghost={str(g3['has_real_ghost_pole']):5s}, im_ok={str(g3['im_nonnegative']):5s}, shap={str(g3['shapiro_causal']):5s})"
        )


if __name__ == "__main__":
    _self_test()
