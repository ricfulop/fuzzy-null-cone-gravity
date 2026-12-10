"""Probe C of the Wave 51 Track 10 audit: independent two-fluid reheating, stress grid and wall audit.

Everything physical in this file is rebuilt here from first principles. Nothing from the audited lane
(exploratory/wave51_unified_desert_cosmo_r4, "R4" below) is imported. R4 files are read only as data:
its parameter card (the model under test), the two vector-like masses its gauge-unification shoot
fixed (M_D, M_Q), and its archived numbers, which are used only as comparators.

Model under test (taken from the R4 card and report, re-derived and re-implemented here):
  * singlet S with V = -m0^2 S^2/2 + mu_3 S^3/6 + lambda_S S^4/4 + (lambda_HS S^2/2 + mu_HS S)|H|^2,
    lambda_HS = sqrt(4 lambda_S delta_lambda_H), broken vacuum v < 0 with M_S^2 = V''(v);
  * leading high-T corrections Delta V_T = (T^2/24) sum_bosons m_i^2(S): thermal mass
    m_T^2 = (lambda_S/4 + lambda_HS/6) T^2 and thermal tadpole t_T = (mu_3 + 4 mu_HS) T^2/24;
  * two fluids in e-folds N = ln a: d ln(rho_S a^4)/dN = 1 - 3 w_S - Gamma/H and
    d ln(rho_R a^4)/dN = (Gamma/H) rho_S/rho_R, started at S = M_P/xi_S with a radiation seed;
  * bath temperature T = (30 rho_R / (pi^2 g*))^(1/4) with g* held at the self-consistent g*_rho(T_reh)
    and the SM couplings held at mu = T_reh (the audited fixed-point convention), iterated to convergence;
  * dissipation channels: thermally blocked 1->2, zero-crossing preheating, coherent and broken-phase
    Breit-Wigner Landau damping with a finite thermal Higgs width, bulk damping and 2<->2 S S <-> H H.

Outputs: results/parts/c_reheat.json and results/parts/subs_F2_reheat.json (repo-relative to this lane).
Run from the repository root:  python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/reheat_audit.py
"""
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.integrate import BDF, LSODA, quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import gamma as gamma_fn
from scipy.special import kv, roots_jacobi, zeta

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
AUDITED = REPO / "exploratory" / "wave51_unified_desert_cosmo_r4"
AUDITED_REL = "exploratory/wave51_unified_desert_cosmo_r4"
PARTS = LANE / "results" / "parts"
BASELINE = "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
PRODUCER = "reheat_audit.py"

PI = math.pi
L16 = 16.0 * PI * PI

# ---------------------------------------------------------------------------------------------------
# Inputs (data, not code): the audited parameter card and the two vector-like masses of its RGE shoot.
# ---------------------------------------------------------------------------------------------------
CARD = json.loads((AUDITED / "parameters.json").read_text())
EVID = json.loads((AUDITED / "results" / "evidence.json").read_text())

MPL = 2.43536e18          # reduced Planck mass in GeV (the audited lane's stated convention)
HBAR_GEV_S = 6.582119569e-25
LAM_S = float(CARD["lambda_S"])
M_S = float(CARD["M_S"])
MU3 = float(CARD["mu_3"])
MUHS = float(CARD["mu_HS"])
DLH = float(CARD["delta_lambda_H_reference"])
XI_S = float(CARD["xi_S"])
M_PHI1 = float(CARD["M_Phi1"])
M_PHI2 = float(CARD["M_Phi2"])
M_PQR = math.sqrt(2.0 * float(CARD["lambda_PQ"])) * float(CARD["f_a"])
M_D = float(EVID["rge"]["M_D"])
M_Q = float(EVID["rge"]["M_Q"])
LAM_HS = math.sqrt(4.0 * LAM_S * DLH)

# Broken singlet vacuum: V'(v) = 0 and V''(v) = M_S^2 give 2 lambda v^2 + mu_3 v/2 = M_S^2 (v < 0 branch).
V_VAC = (-0.5 * MU3 - math.sqrt(0.25 * MU3 * MU3 + 8.0 * LAM_S * M_S * M_S)) / (4.0 * LAM_S)
M0SQ = LAM_S * V_VAC * V_VAC + 0.5 * MU3 * V_VAC
KAPPA_H = LAM_HS * V_VAC + MUHS          # S-H-H trilinear in the vacuum
THERM_S = LAM_S / 4.0 + LAM_HS / 6.0     # m_T^2 / T^2
T_C = math.sqrt(M0SQ / THERM_S)

# Quartic oscillator: omega = c_q sqrt(lambda) A with c_q = pi / (2 sqrt 2 K), K = int_0^1 dx/sqrt(1-x^4).
K_QUARTIC = gamma_fn(0.25) * gamma_fn(0.5) / (4.0 * gamma_fn(0.75))
C_Q = PI / (2.0 * math.sqrt(2.0) * K_QUARTIC)

# ---------------------------------------------------------------------------------------------------
# Independent SM + C1a-N1 two-loop running of (g1, g2, g3, yt, yb, ytau, lambda_H)
# ---------------------------------------------------------------------------------------------------
MZ = 91.1876
MT = 172.57
MH = 125.20
ALPHA_S = 0.1180
ALPHA_EM_INV_MZ = 127.95
SIN2W_MZ = 0.23122


def _mt_inputs() -> dict[str, float]:
    """MS-bar inputs at mu = m_t from the Buttazzo et al. (arXiv:1307.3536) fits (same physical inputs)."""
    das = (ALPHA_S - 0.1184) / 0.0007
    return {
        "yt": 0.93690 + 0.00556 * (MT - 173.34) - 0.00042 * das,
        "g3": 1.1666 + 0.00314 * das - 0.00046 * (MT - 173.34),
        "lam": 0.12604 + 0.00206 * (MH - 125.15) - 0.00004 * (MT - 173.34),
        "yb": 0.0156,
        "ytau": 0.0100,
    }


# Weyl fermions and complex scalars as (dim3, dim2, Y, copies); Y in the Q = T3 + Y convention.
SM_WEYL = [(3, 2, 1 / 6, 3), (3, 1, -2 / 3, 3), (3, 1, 1 / 3, 3), (1, 2, -1 / 2, 3), (1, 1, 1.0, 3)]
SM_SCAL = [(1, 2, 1 / 2, 1)]
NEW_STATES = {
    "PHI1": {"mass": M_PHI1, "weyl": [], "scal": [(1, 2, 1 / 2, 1)]},
    "D": {"mass": M_D, "weyl": [(3, 1, -1 / 3, 4)], "scal": []},        # two Dirac D = four Weyl
    "PHI2": {"mass": M_PHI2, "weyl": [], "scal": [(1, 2, 1 / 2, 1)]},
    "Q": {"mass": M_Q, "weyl": [(3, 2, 1 / 6, 4)], "scal": []},         # two Dirac Q = four Weyl
    "PQ": {"mass": M_PQR, "weyl": [], "scal": []},                      # gauge singlet
}
CG = (0.0, 2.0, 3.0)


def _casimirs(d3: int, d2: int, y: float) -> tuple[list[float], list[float]]:
    c = [0.6 * y * y, 0.75 if d2 == 2 else 0.0, 4.0 / 3.0 if d3 == 3 else 0.0]
    s = [0.6 * y * y * d3 * d2, (0.5 if d2 == 2 else 0.0) * d3, (0.5 if d3 == 3 else 0.0) * d2]
    return c, s


def gauge_tables(weyl, scal) -> tuple[np.ndarray, np.ndarray]:
    """One- and two-loop gauge coefficients (GUT-normalised g1) from Machacek-Vaughn group theory."""
    b = np.array([-11.0 / 3.0 * cg for cg in CG])
    bij = np.diag([-34.0 / 3.0 * cg * cg for cg in CG])
    for d3, d2, y, n in weyl:
        c, s = _casimirs(d3, d2, y)
        for i in range(3):
            b[i] += n * 2.0 / 3.0 * s[i]
            bij[i, i] += n * 10.0 / 3.0 * CG[i] * s[i]
            for j in range(3):
                bij[i, j] += n * 2.0 * s[i] * c[j]
    for d3, d2, y, n in scal:
        c, s = _casimirs(d3, d2, y)
        for i in range(3):
            b[i] += n * 1.0 / 3.0 * s[i]
            bij[i, i] += n * 2.0 / 3.0 * CG[i] * s[i]
            for j in range(3):
                bij[i, j] += n * 4.0 * s[i] * c[j]
    return b, bij


B_SM, BIJ_SM = gauge_tables(SM_WEYL, SM_SCAL)
C_YT1 = np.array([17.0 / 20.0, 9.0 / 4.0, 8.0])


class Couplings:
    """Piecewise two-loop running with step thresholds at M_S, M_Phi1, M_D, M_Phi2, M_Q and M_PQ."""

    def __init__(self, rtol: float = 1e-11) -> None:
        self.rtol = rtol
        x_mt = self._match_mt()
        self.segments = []
        order = sorted([(M_S, "S")] + [(v["mass"], k) for k, v in NEW_STATES.items()])
        t = math.log(MT)
        x = x_mt.copy()
        active: list[str] = []
        for mass, name in order + [(MPL, "END")]:
            t1 = math.log(mass)
            sol = solve_ivp(self._rhs_factory(tuple(active)), (t, t1), x, method="DOP853",
                            rtol=rtol, atol=rtol * 1e-3, dense_output=True)
            if not sol.success:
                raise RuntimeError("coupling flow failed")
            self.segments.append((t, t1, sol))
            x = sol.y[:, -1].copy()
            if name == "S":
                x[6] += KAPPA_H * KAPPA_H / (2.0 * M_S * M_S)   # tree-level singlet threshold
            if name != "END":
                active.append(name)
            t = t1
        self.lam_jump = KAPPA_H * KAPPA_H / (2.0 * M_S * M_S)

    @staticmethod
    def _rhs_factory(active: tuple):
        weyl = list(SM_WEYL)
        scal = list(SM_SCAL)
        dbf = np.zeros(3)
        dbs = np.zeros(3)
        for name in active:
            if name == "S":
                continue
            st = NEW_STATES[name]
            weyl += st["weyl"]
            scal += st["scal"]
            bf, _ = gauge_tables(st["weyl"], [])
            bs, _ = gauge_tables([], st["scal"])
            dbf += bf - np.array([-11.0 / 3.0 * cg for cg in CG])
            dbs += bs - np.array([-11.0 / 3.0 * cg for cg in CG])
        b, bij = gauge_tables(weyl, scal)
        yt4_new = (5.0 / 6.0) * dbf + (11.0 / 6.0) * dbs
        has_s = "S" in active
        y_u2 = float(CARD["y_u_Phi"][1]) if "PHI2" in active else 0.0
        y_n2 = float(CARD["y_nu_Phi"][1]) if "PHI2" in active else 0.0
        y_u1 = float(CARD["y_u_Phi"][0]) if "PHI1" in active else 0.0
        c_up = np.array([1.7, 1.5, 2.0])
        c_nu = np.array([0.3, 0.5, 0.0])
        c_b = np.array([0.5, 1.5, 2.0])
        c_tau = np.array([1.5, 0.5, 0.0])

        def rhs(_t, x):
            g = x[:3]
            yt, yb, yta, lam = x[3], x[4], x[5], x[6]
            g2sq = g * g
            ytr = c_up * (yt * yt + y_u2 * y_u2 + y_u1 * y_u1) + c_nu * y_n2 * y_n2 + c_b * yb * yb + c_tau * yta * yta
            beta_g = g ** 3 * b / L16 + g ** 3 * (bij @ g2sq - ytr) / (L16 * L16)
            g1s, g2s, g3s = g2sq
            gps = 0.6 * g1s
            y2 = 3.0 * yt * yt + 3.0 * yb * yb + yta * yta
            b_yt1 = yt * (1.5 * (yt * yt - yb * yb) + y2 - 17.0 / 20.0 * g1s - 2.25 * g2s - 8.0 * g3s)
            b_yt2 = yt * (
                -12.0 * yt ** 4
                + yt * yt * (393.0 / 80.0 * g1s + 225.0 / 16.0 * g2s + 36.0 * g3s - 12.0 * lam)
                + 6.0 * lam * lam
                + 1187.0 / 600.0 * g1s * g1s - 9.0 / 20.0 * g1s * g2s + 19.0 / 15.0 * g1s * g3s
                - 23.0 / 4.0 * g2s * g2s + 9.0 * g2s * g3s - 108.0 * g3s * g3s
                + float(np.dot(yt4_new * C_YT1, g2sq * g2sq))
            )
            b_yb = yb * (1.5 * (yb * yb - yt * yt) + y2 - 0.25 * g1s - 2.25 * g2s - 8.0 * g3s)
            b_yta = yta * (1.5 * yta * yta + y2 - 2.25 * g1s - 2.25 * g2s)
            b_l1 = (
                24.0 * lam * lam + 4.0 * lam * y2 - 6.0 * yt ** 4 - 6.0 * yb ** 4 - 2.0 * yta ** 4
                - 3.0 * lam * (3.0 * g2s + gps) + 0.375 * (2.0 * g2s * g2s + (g2s + gps) ** 2)
            )
            if has_s:
                b_l1 += 0.5 * LAM_HS * LAM_HS
            b_l2 = (
                -312.0 * lam ** 3 - 144.0 * lam * lam * yt * yt - 3.0 * lam * yt ** 4 + 30.0 * yt ** 6
                - 32.0 * g3s * yt ** 4 + 80.0 * g3s * lam * yt * yt
                + 36.0 * lam * lam * (3.0 * g2s + gps)
                + lam * yt * yt * (45.0 / 2.0 * g2s + 85.0 / 6.0 * gps)
                - 8.0 / 3.0 * gps * yt ** 4
                - lam * (73.0 / 8.0 * g2s * g2s - 39.0 / 4.0 * g2s * gps - 629.0 / 24.0 * gps * gps)
                + yt * yt * (-9.0 / 4.0 * g2s * g2s + 21.0 / 2.0 * g2s * gps - 19.0 / 4.0 * gps * gps)
                + 305.0 / 16.0 * g2s ** 3 - 289.0 / 48.0 * g2s * g2s * gps
                - 559.0 / 48.0 * g2s * gps * gps - 379.0 / 48.0 * gps ** 3
            )
            out = np.empty(7)
            out[:3] = beta_g
            out[3] = b_yt1 / L16 + b_yt2 / (L16 * L16)
            out[4] = b_yb / L16
            out[5] = b_yta / L16
            out[6] = b_l1 / L16 + b_l2 / (L16 * L16)
            return out

        return rhs

    def _match_mt(self) -> np.ndarray:
        inp = _mt_inputs()
        e2 = 4.0 * PI / ALPHA_EM_INV_MZ
        target = np.array([math.sqrt(5.0 / 3.0 * e2 / (1.0 - SIN2W_MZ)), math.sqrt(e2 / SIN2W_MZ)])
        rhs = self._rhs_factory(())

        def x0(g12):
            return np.array([g12[0], g12[1], inp["g3"], inp["yt"], inp["yb"], inp["ytau"], inp["lam"]])

        def down(g12):
            s = solve_ivp(rhs, (math.log(MT), math.log(MZ)), x0(g12), method="DOP853",
                          rtol=self.rtol, atol=self.rtol * 1e-3)
            return s.y[:2, -1]

        g = target.copy()
        for _ in range(40):
            r = down(g) - target
            if np.max(np.abs(r)) < 1e-14:
                break
            jac = np.zeros((2, 2))
            for k in range(2):
                dg = np.zeros(2)
                dg[k] = 1e-7
                jac[:, k] = (down(g + dg) - down(g - dg)) / 2e-7
            g = g - np.linalg.solve(jac, r)
        return x0(g)

    def at(self, mu: float) -> dict[str, float]:
        t = min(max(math.log(max(mu, MT)), math.log(MT)), math.log(MPL))
        for t0, t1, sol in self.segments:
            if t <= t1 + 1e-12:
                x = sol.sol(t)
                break
        else:
            x = self.segments[-1][2].sol(math.log(MPL))
        return {"g1": float(x[0]), "g2": float(x[1]), "g3": float(x[2]), "yt": float(x[3]),
                "lam": float(x[6]), "gY": math.sqrt(0.6) * float(x[0])}


def thermal_higgs(cp: dict[str, float]) -> dict[str, float]:
    """Leading-order thermal Higgs mass and damping width per unit T from couplings at mu = T."""
    g2, gy, yt, lam = cp["g2"], cp["gY"], cp["yt"], max(0.0, cp["lam"])
    gauge = (3.0 * g2 * g2 + gy * gy) / 16.0
    return {
        "c_gauge": math.sqrt(gauge),
        "c_full": math.sqrt(gauge + 0.25 * yt * yt + 0.5 * lam),
        "gam_over_T": (3.0 * g2 * g2 + gy * gy) / (16.0 * PI) * math.log(1.0 / g2) + 3.0 * yt * yt / (32.0 * PI),
        "g2": g2,
        "yt": yt,
    }


# ---------------------------------------------------------------------------------------------------
# Independent massive-gas g*(T) of the equilibrated bath (Bessel-series thermodynamics)
# ---------------------------------------------------------------------------------------------------
G_LIGHT = 106.75 + 1.0   # SM plus the massless axion; Dirac right-handed neutrinos are not in the bath
BATH_BOSONS = [(M_S, 1.0), (M_PQR, 1.0), (M_PHI1, 4.0), (M_PHI2, 4.0)]
BATH_FERMIONS = [(M_D, 24.0), (M_Q, 48.0)]
_N = np.arange(1, 40001, dtype=float)


def _species(z: float, fermion: bool) -> tuple[float, float]:
    """(rho, p) / T^4 per internal degree of freedom for mass/T = z."""
    if z < 1e-7:
        r = PI * PI / 30.0
        return (r * (7.0 / 8.0), r * (7.0 / 24.0)) if fermion else (r, r / 3.0)
    if z > 200.0:
        return 0.0, 0.0
    nmax = int(min(_N[-1], max(50.0, 120.0 / z)))
    n = _N[:nmax]
    sgn = np.where(n % 2 == 1, 1.0, -1.0) if fermion else 1.0
    y = n * z
    k2 = kv(2, y)
    k1 = kv(1, y)
    p = float(np.sum(sgn * z * z * k2 / (n * n))) / (2.0 * PI * PI)
    rho = float(np.sum(sgn * (3.0 * z * z * k2 / (n * n) + z ** 3 * k1 / n))) / (2.0 * PI * PI)
    return rho, p


def gstar(temperature: float) -> tuple[float, float]:
    rho = G_LIGHT * PI * PI / 30.0
    s = G_LIGHT * 2.0 * PI * PI / 45.0
    for mass, dof in BATH_BOSONS:
        r, p = _species(mass / temperature, False)
        rho += dof * r
        s += dof * (r + p)
    for mass, dof in BATH_FERMIONS:
        r, p = _species(mass / temperature, True)
        rho += dof * r
        s += dof * (r + p)
    return 30.0 * rho / (PI * PI), 45.0 * s / (2.0 * PI * PI)


# ---------------------------------------------------------------------------------------------------
# Thermal integral I(a) = int_0^inf dx x^2/E^2 f(1+f), E = sqrt(x^2 + a^2), f Bose (own spline table)
# ---------------------------------------------------------------------------------------------------
def _ithermal_exact(a: float) -> float:
    def f(x):
        e = math.hypot(x, a)
        if e > 700.0:
            return 0.0
        em = math.expm1(e)
        return (x * x / (e * e)) * (em + 1.0) / (em * em)

    pts = [0.0, max(2.0 * a, 1.0), 10.0 + a, 60.0 + a, 750.0]
    tot = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        tot += quad(f, lo, hi, epsabs=0.0, epsrel=1e-12, limit=200)[0]
    return tot


_LA = np.linspace(math.log(0.02), math.log(120.0), 900)
_LI = np.array([math.log(max(_ithermal_exact(math.exp(v)), 1e-300)) for v in _LA])
_ISPL = CubicSpline(_LA, _LI)


def ithermal(a):
    a = np.asarray(a, dtype=float)
    out = np.exp(_ISPL(np.log(np.clip(a, 0.02, 120.0))))
    return np.where(a > 120.0, 0.0, out)


# Oscillation average with weight sqrt(1 - u^4) on [0, 1] (the audited convention), Gauss-Jacobi exact
# for the (1-u)^(1/2) endpoint factor.
_xj, _wj = roots_jacobi(40, 0.5, 0.0)
U_NODES = 0.5 * (_xj + 1.0)
_wu = _wj * np.sqrt((1.0 + U_NODES) * (1.0 + U_NODES ** 2))
U_WEIGHTS = _wu / np.sum(_wu)

# Diagnostic-only coarse rules, used to attribute residual differences to quadrature choices: a 16-node
# Gauss-Legendre rule with the endpoint factor folded into renormalised weights, and a piecewise-linear
# table of I(a) on a 5 % geometric grid. Neither enters any measurement.
_xg, _wg = np.polynomial.legendre.leggauss(16)
U_NODES_COARSE = 0.5 * (_xg + 1.0)
_wc = 0.5 * _wg * np.sqrt(np.maximum(0.0, 1.0 - U_NODES_COARSE ** 4))
U_WEIGHTS_COARSE = _wc / np.sum(_wc)
_A_LIN = np.geomspace(1e-3, 40.0, 220)
_I_LIN = np.array([_ithermal_exact(float(v)) for v in _A_LIN])


def ithermal_linear(a):
    a = np.asarray(a, dtype=float)
    return np.where(a >= 40.0, 0.0, np.interp(a, _A_LIN, _I_LIN))


# ---------------------------------------------------------------------------------------------------
# Two-fluid model
# ---------------------------------------------------------------------------------------------------
DEFAULT_OPTS = {
    "coherent": True, "preheat": True, "width_factor": 1.0, "ld_coh_factor": 1.0, "spectral": False,
    "scale_all": 1.0, "g22_norm": 1.0, "g22_ps": "none", "g22_stat": "bose", "switch_width": 0.05,
}


def mb_over_bose(a: float) -> float:
    """n_MB / n_BE for a boson of mass a T (my reading of the Maxwell-Boltzmann statistics variant)."""
    n_be = quad(lambda x: x * x / math.expm1(math.hypot(x, a)) if math.hypot(x, a) < 700 else 0.0,
                0.0, 750.0, epsrel=1e-12, limit=200)[0]
    n_mb = a * a * kv(2, a) if a > 0 else 2.0
    return n_mb / n_be


class TwoFluid:
    def __init__(self, gs: float, th: dict[str, float], opts: dict, rho_s0: float):
        self.gs = gs
        self.c_h = th["c_full"]
        self.c_hg = th["c_gauge"]
        self.gam_t = th["gam_over_T"] * opts["width_factor"]
        self.g2 = th["g2"]
        self.yt = th["yt"]
        self.o = opts
        self.rho_s0 = rho_s0
        self.stat = mb_over_bose(self.c_h) if opts["g22_stat"] == "maxwell_boltzmann" else 1.0
        self.sq = math.sqrt(0.5 * LAM_HS)

    def temp(self, rho_r: float) -> float:
        return (30.0 * rho_r / (PI * PI * self.gs)) ** 0.25 if rho_r > 0.0 else 0.0

    def state(self, rho_s: float, rho_r: float, coherent: bool) -> dict[str, float]:
        o = self.o
        tb = self.temp(rho_r)
        hub = math.sqrt((rho_s + rho_r) / 3.0) / MPL
        mh = self.c_h * tb
        gam = self.gam_t * tb
        mt2 = THERM_S * tb * tb
        if mt2 >= M0SQ:
            mu2 = mt2 - M0SQ
            a2 = 4.0 * rho_s / (math.sqrt(mu2 * mu2 + 4.0 * LAM_S * rho_s) + mu2)
            amp = math.sqrt(max(a2, 0.0))
            qfrac = 0.25 * LAM_S * a2 * a2 / rho_s if rho_s > 0 else 0.0
            w = qfrac / 3.0
            om = math.sqrt(mu2 + C_Q * C_Q * LAM_S * a2)
            bw = 0.0
            mb = 0.0
            kap = 0.0
        else:
            mneg = M0SQ - mt2
            vbar = mneg * mneg / (4.0 * LAM_S)
            arg = (rho_s / vbar - 1.0) / o["switch_width"]
            bw = 0.0 if o.get("no_switch") else 0.5 * (1.0 - math.tanh(arg))
            mb = math.sqrt(2.0 * mneg)
            vt = math.sqrt(mneg / LAM_S)
            aq = math.sqrt(max(0.0, (mneg + math.sqrt(mneg * mneg + 4.0 * LAM_S * max(0.0, rho_s - vbar))) / LAM_S))
            ab = math.sqrt(2.0 * rho_s) / mb
            amp = (1.0 - bw) * aq + bw * ab
            w = (1.0 - bw) / 3.0
            om = (1.0 - bw) * C_Q * math.sqrt(LAM_S) * aq + bw * mb
            kap = bw * LAM_HS * vt
        # (a) on-shell 1 -> 2 with thermal blocking and Bose enhancement of the two final Higgs quanta
        g12 = 0.0
        if bw > 1e-6 and mb > 2.0 * mh and mb > 0.0:
            xb = mb / (2.0 * tb) if tb > 0 else 1e9
            enh = 1.0 + 2.0 / math.expm1(xb) if xb < 500.0 else 1.0
            g12 = bw * kap * kap / (8.0 * PI * mb) * math.sqrt(1.0 - (2.0 * mh / mb) ** 2) * enh
        # (b1) non-adiabatic preheating at zero crossings
        gpre = 0.0
        if coherent and o["preheat"] and bw < 0.999 and amp > 0.0:
            sdot = math.sqrt(2.0 * rho_s)
            kst2 = self.sq * sdot
            ex = PI * mh * mh / kst2
            if ex < 500.0:
                nh = 4.0 * kst2 ** 1.5 / (8.0 * PI ** 3) * math.exp(-ex)
                e_inst = math.sqrt((8.0 * PI / (3.0 * self.yt * self.yt)) * self.sq * sdot)
                edec = min(self.sq * amp, e_inst)
                gpre = (1.0 - bw) * (om / PI) * nh * edec / rho_s
        # (b2) Breit-Wigner Landau damping, broken phase and coherent condensate; bulk damping
        gldb = 0.0
        gldc = 0.0
        gbulk = 0.0
        if tb > 0.0 and gam > 0.0:
            if bw > 1e-6 and mb > 0.0:
                xw = mb / tb
                bf = -math.expm1(-xw) / mb if xw > 1e-6 else 1.0 / tb
                ith = ithermal_linear if o.get("ib_rule") == "linear" else ithermal
                gldb = bw * kap * kap / (PI * PI) * bf * tb * float(ith(mh / tb)) * gam / (mb * mb + 4.0 * gam * gam)
            if coherent and (1.0 - bw) > 1e-6:
                om_eff = max(om, self.sq * amp / tb * om)
                fr = om_eff if o["spectral"] else om
                xw = fr / tb
                bf = -math.expm1(-xw) / fr if xw > 1e-6 else 1.0 / tb
                un, uw = (U_NODES_COARSE, U_WEIGHTS_COARSE) if o.get("u_rule") == "gl16" else (U_NODES, U_WEIGHTS)
                ith = ithermal_linear if o.get("ib_rule") == "linear" else ithermal
                mu_u = np.hypot(mh, self.sq * amp * un)
                ku2 = (LAM_HS * amp * un) ** 2
                avg = float(np.dot(uw, ku2 * ith(mu_u / tb)))
                gldc = o["ld_coh_factor"] * (1.0 - bw) * (1.0 + w) * avg / (PI * PI) * bf * tb * gam / (om_eff * om_eff + 4.0 * gam * gam)
                if self.sq * amp > tb:
                    al2 = self.g2 * self.g2 / (4.0 * PI)
                    gbulk = (1.0 - bw) * (1.0 / (48.0 * PI * PI)) ** 2 * (12.0 * PI * al2) ** 2 / math.log(1.0 / al2) * tb ** 3 / (amp * amp)
        # (b3) 2 <-> 2 S S <-> H H with the stress-grid options
        g22 = 0.0
        if tb > 0.0:
            ps = 1.0
            if o["g22_ps"] != "none":
                x = 1.0 - (mh / om) ** 2 if om > 0 else -1.0
                ps = 0.0 if x <= 0.0 else (math.sqrt(x) if o["g22_ps"] == "sqrt_one_minus_mH_over_ES_squared" else x)
            g22 = o["g22_norm"] * self.stat * ps * LAM_HS * LAM_HS / (64.0 * PI ** 3) * tb
        sc = o["scale_all"]
        g12 *= sc
        gpre *= sc
        gldb *= sc
        gldc *= sc
        gbulk *= sc
        g22 *= sc
        return {
            "T": tb, "H": hub, "w": w, "S0": amp, "omega": om, "m_H": mh, "b": bw, "m_b": mb,
            "G_12": g12, "G_pre": gpre, "G_LD_coherent": gldc, "G_LD_broken": gldb, "G_bulk": gbulk, "G_22": g22,
            "G_tot": g12 + gpre + gldc + gldb + gbulk + g22, "rho_S": rho_s, "rho_R": rho_r,
        }

    # log variables: u = ln(rho_S a^4 / rho_s0), v = ln(rho_R a^4 / rho_s0)
    def rhs(self, n: float, y: np.ndarray, coherent: bool) -> np.ndarray:
        rs, rr = self.unpack(n, y)
        st = self.state(rs, rr, coherent)
        gh = st["G_tot"] / st["H"]
        return np.array([1.0 - 3.0 * st["w"] - gh, gh * math.exp(min(700.0, float(y[0] - y[1])))])

    def unpack(self, n: float, y) -> tuple[float, float]:
        base = math.log(self.rho_s0) - 4.0 * n
        return (math.exp(min(700.0, max(-740.0, base + float(y[0])))),
                math.exp(min(700.0, max(-740.0, base + float(y[1])))))


def integrate(model: TwoFluid, pieces, y0, *, method: str = "BDF", rtol: float = 1e-10, atol: float = 1e-11,
              stop_at_equality: bool = True, extra_stop=None):
    """Step a stiff solver piece by piece; locate equality (u = v, falling) and the maximum of
    ln T = (v - 4N)/4 by bracketing on each accepted step and root-finding on the step interpolant."""
    solver_cls = {"BDF": BDF, "LSODA": LSODA}[method]
    y = np.array(y0, dtype=float)
    tmax = (None, -math.inf)
    record = []
    for (n0, n1, coherent) in pieces:
        fun = (lambda c: (lambda n, yy: model.rhs(n, yy, c)))(coherent)
        sol = solver_cls(fun, n0, y, n1, rtol=rtol, atol=atol, max_step=0.25)
        n_prev, y_prev = n0, y.copy()
        d_prev = y_prev[0] - y_prev[1]
        g_prev = fun(n0, y_prev)[1] - 4.0
        if not record:
            phi0 = y_prev[1] - 4.0 * n0
            tmax = (n0, phi0)
        while sol.status == "running":
            msg = sol.step()
            if sol.status == "failed":
                return {"ok": False, "reason": str(msg)}
            n_new, y_new = sol.t, sol.y.copy()
            dense = sol.dense_output()
            d_new = y_new[0] - y_new[1]
            g_new = fun(n_new, y_new)[1] - 4.0
            phi_new = y_new[1] - 4.0 * n_new
            if phi_new > tmax[1]:
                tmax = (n_new, phi_new)
            if g_prev > 0.0 >= g_new:
                try:
                    nm = brentq(lambda s: fun(s, dense(s))[1] - 4.0, n_prev, n_new, xtol=1e-14, rtol=1e-14)
                    phim = dense(nm)[1] - 4.0 * nm
                    if phim > tmax[1]:
                        tmax = (nm, phim)
                except ValueError:
                    pass
            record.append((n_new, coherent))
            if stop_at_equality and d_prev > 0.0 >= d_new:
                ne = brentq(lambda s: dense(s)[0] - dense(s)[1], n_prev, n_new, xtol=1e-15, rtol=1e-15)
                ye = dense(ne)
                return {"ok": True, "equality": True, "N_eq": ne, "y_eq": ye, "coherent": coherent,
                        "tmax_N": tmax[0], "tmax_phi": tmax[1], "steps": len(record)}
            if extra_stop is not None:
                hit = extra_stop(n_prev, y_prev, n_new, y_new, dense, coherent)
                if hit is not None:
                    return {"ok": True, "equality": False, "stop": hit, "steps": len(record),
                            "tmax_N": tmax[0], "tmax_phi": tmax[1]}
            n_prev, y_prev, d_prev, g_prev = n_new, y_new, d_new, g_new
        y = y_prev
    return {"ok": True, "equality": False, "y_end": y, "N_end": n_prev, "steps": len(record),
            "tmax_N": tmax[0], "tmax_phi": tmax[1]}


REGIMES = {
    "coupled_oscillating_condensate": {"mode": "coupled_oscillating_condensate"},
    "perturbative_coherent_only": {"mode": "perturbative_coherent_only", "preheat": False},
    "coherent_cutoff_N2": {"mode": "coupled_oscillating_condensate", "cutoff": 2.0},
    "coherent_cutoff_N4": {"mode": "coupled_oscillating_condensate", "cutoff": 4.0},
    "incoherent_fragmented": {"mode": "incoherent_fragmented", "preheat": False, "cutoff": 0.0},
    "half_gamma_H": {"mode": "coupled_oscillating_condensate", "width_factor": 0.5},
    "double_gamma_H": {"mode": "coupled_oscillating_condensate", "width_factor": 2.0},
    "half_coherent_prefactor": {"mode": "coupled_oscillating_condensate", "ld_coh_factor": 0.5},
    "detailed_balance_omega_eff": {"mode": "coupled_oscillating_condensate", "spectral": True},
}


def regime_opts(name: str, **over) -> tuple[dict, float | None, str]:
    spec = dict(REGIMES[name])
    mode = spec.pop("mode")
    cutoff = spec.pop("cutoff", None)
    opts = dict(DEFAULT_OPTS)
    opts.update(spec)
    opts.update(over)
    return opts, cutoff, mode


def solve_once(cpl: Couplings, opts: dict, cutoff, gs: float, mu: float, *, seed: float = 1e-12,
               s_start: float | None = None, n_end: float = 32.0, method: str = "BDF", rtol: float = 1e-10) -> dict:
    th = thermal_higgs(cpl.at(mu))
    s0 = MPL / XI_S if s_start is None else s_start
    rho_s0 = 0.25 * LAM_S * s0 ** 4
    model = TwoFluid(gs, th, opts, rho_s0)
    if cutoff is None:
        pieces = [(0.0, n_end, True)]
    elif cutoff <= 0.0:
        pieces = [(0.0, n_end, False)]
    else:
        pieces = [(0.0, cutoff, True), (cutoff, n_end, False)]
    res = integrate(model, pieces, [0.0, math.log(seed)], method=method, rtol=rtol, atol=rtol * 0.1)
    res["model"] = model
    res["th"] = th
    res["rho_s0"] = rho_s0
    res["pieces"] = pieces
    res["y0"] = [0.0, math.log(seed)]
    return res


def regime_record(res: dict, gs_final: tuple[float, float], mode: str) -> dict:
    model = res["model"]
    th = res["th"]
    rs, rr = model.unpack(res["N_eq"], res["y_eq"])
    st = model.state(rs, rr, res["coherent"])
    t_reh = st["T"]
    t_max = (30.0 * res["rho_s0"] * math.exp(res["tmax_phi"]) / (PI * PI * model.gs)) ** 0.25
    blocked = bool(2.0 * st["m_H"] >= M_S or st["b"] <= 0.5)
    return {
        "mode": mode,
        "N_eq_efolds": float(res["N_eq"]),
        "T_reh_GeV": t_reh,
        "T_max_GeV": max(t_max, t_reh),
        "z_reheat": M_PHI1 / t_reh,
        "T_c_Z2_GeV": T_C,
        "T_unblock_1to2_GeV": t_unblock(th["c_full"]),
        "rho_S_eq_GeV4": st["rho_S"],
        "rho_R_eq_GeV4": st["rho_R"],
        "H_eq_GeV": st["H"],
        "w_S_at_Treh": st["w"],
        "S0_at_Treh_GeV": st["S0"],
        "omega_S_at_Treh_GeV": st["omega"],
        "m_H_thermal_at_Treh_GeV": st["m_H"],
        "m_H_gauge_only_at_Treh_GeV": th["c_gauge"] * t_reh,
        "gamma_H_thermal_at_Treh_GeV": model.gam_t * t_reh,
        "two_mH_over_MS_at_Treh": 2.0 * st["m_H"] / M_S,
        "on_shell_1to2_blocked_at_Treh": blocked,
        "G_12_eq_GeV": st["G_12"],
        "G_pre_eq_GeV": st["G_pre"],
        "G_LD_coherent_eq_GeV": st["G_LD_coherent"],
        "G_LD_broken_eq_GeV": st["G_LD_broken"],
        "G_bulk_eq_GeV": st["G_bulk"],
        "G_22_eq_GeV": st["G_22"],
        "Gamma_total_eq_GeV": st["G_tot"],
        "gstar_rho_at_Treh": gs_final[0],
        "gstar_s_at_Treh": gs_final[1],
    }


def t_unblock(c_h: float) -> float:
    """Temperature where the broken-phase mass sqrt(2 (m0^2 - m_T^2)) equals 2 m_H(T) = 2 c_H T."""
    return brentq(lambda t: 2.0 * (M0SQ - THERM_S * t * t) - 4.0 * c_h * c_h * t * t, 1.0, T_C, xtol=1e-6, rtol=1e-15)


def self_consistent(cpl: Couplings, name: str, *, t_guess: float = 1e10, tol: float = 1e-11, max_iter: int = 12,
                    method: str = "BDF", rtol: float = 1e-10, fixed_gs: float | None = None, **over) -> dict:
    """Fixed point T -> (g*_rho(T), couplings at mu = T) -> solve -> T, iterated to |dT/T| < tol."""
    opts, cutoff, mode = regime_opts(name, **over)
    t_est = t_guess
    hist = []
    res = None
    for it in range(max_iter):
        gs = gstar(t_est)[0] if fixed_gs is None else fixed_gs
        res = solve_once(cpl, opts, cutoff, gs, t_est, method=method, rtol=rtol,
                         seed=opts.get("seed", 1e-12), s_start=opts.get("s_start"), n_end=opts.get("n_end", 32.0))
        if not res.get("equality"):
            return {"ok": False, "name": name, "iterations": it + 1, "history": hist}
        rs, rr = res["model"].unpack(res["N_eq"], res["y_eq"])
        t_new = res["model"].temp(rr)
        hist.append(t_new)
        done = abs(t_new / t_est - 1.0) < tol
        t_est = t_new
        if done and it > 0:
            break
    gfin = gstar(t_est) if fixed_gs is None else (fixed_gs, fixed_gs)
    rec = regime_record(res, (res["model"].gs, gfin[1]), mode)
    return {"ok": True, "name": name, "record": rec, "iterations": len(hist), "history": hist, "res": res}


# ---------------------------------------------------------------------------------------------------
# Domain walls (leading high-T potential; Saikawa arXiv:1703.02576 scaling with the audited conventions)
# ---------------------------------------------------------------------------------------------------
A_AREA = 0.8      # scaling area parameter for Z2 walls (convention adopted from the audited lane)
C_ANN = 2.0       # annihilation coefficient in t_ann = C_ann A sigma / Delta V (convention adopted)
G_WALL_CONV = 107.75


def wall_potential(temperature: float):
    m2 = THERM_S * temperature ** 2 - M0SQ
    tad = (MU3 + 4.0 * MUHS) * temperature ** 2 / 24.0

    def v(s):
        return 0.5 * m2 * s * s + MU3 * s ** 3 / 6.0 + 0.25 * LAM_S * s ** 4 + tad * s

    def dv(s):
        return LAM_S * s ** 3 + 0.5 * MU3 * s * s + m2 * s + tad

    def d2v(s):
        return 3.0 * LAM_S * s * s + MU3 * s + m2

    return m2, tad, v, dv, d2v


def wall_state(temperature: float) -> dict:
    m2, tad, v, dv, d2v = wall_potential(temperature)
    if m2 >= 0.0:
        raise ValueError("symmetric phase: no pair of minima")
    vt = math.sqrt(-m2 / LAM_S)
    mins = []
    for guess in (-vt, vt):
        s = guess
        for _ in range(100):
            ds = dv(s) / d2v(s)
            s -= ds
            if abs(ds) < 1e-15 * abs(s):
                break
        mins.append(s)
    lo, hi = sorted(mins)
    # exact factored difference V(hi) - V(lo), free of cancellation
    diff = (hi - lo) * (0.5 * m2 * (hi + lo) + MU3 * (hi * hi + hi * lo + lo * lo) / 6.0
                        + 0.25 * LAM_S * (hi + lo) * (hi * hi + lo * lo) + tad)
    sigma = 2.0 * math.sqrt(2.0) / 3.0 * math.sqrt(LAM_S) * vt ** 3
    return {"minima": [lo, hi], "Delta_V": abs(diff), "sigma": sigma,
            "Delta_V_leading": abs(MU3 * vt ** 3 / 3.0 + 2.0 * tad * vt)}


def hubble_rad(temperature: float, g: float) -> float:
    return math.sqrt(PI * PI * g / 90.0) * temperature ** 2 / MPL


def wall_audit(t_form: dict[str, float], c_ann: float = C_ANN, area: float = A_AREA, g_mode: str = "convention") -> dict:
    def g_of(t):
        return G_WALL_CONV if g_mode == "convention" else gstar(t)[0]

    f = lambda t: wall_state(t)["Delta_V"] / (2.0 * c_ann * area * wall_state(t)["sigma"]) - hubble_rad(t, g_of(t))
    t_ann = brentq(f, 1e3, 0.9 * T_C, xtol=1e-6, rtol=1e-14)
    s0 = wall_state(0.0)
    h_dom = 2.0 * area * s0["sigma"] / (3.0 * MPL * MPL)
    g_dom = G_WALL_CONV if g_mode == "convention" else None
    if g_dom is None:
        t_d = 2e5
        for _ in range(20):
            t_d = math.sqrt(h_dom * MPL / math.sqrt(PI * PI * gstar(t_d)[0] / 90.0))
        g_dom = gstar(t_d)[0]
    t_dom = math.sqrt(h_dom * MPL / math.sqrt(PI * PI * g_dom / 90.0))
    sa = wall_state(t_ann)
    out = {"T_ann_GeV": t_ann, "T_dom_GeV": t_dom, "T_ann_over_T_dom": t_ann / t_dom,
           "sigma_at_ann_GeV3": sa["sigma"], "Delta_V_at_ann_GeV4": sa["Delta_V"],
           "minima_at_ann_GeV": sa["minima"], "sigma_vacuum_GeV3": s0["sigma"], "Delta_V_vacuum_GeV4": s0["Delta_V"],
           "Delta_V_vacuum_leading_GeV4": s0["Delta_V_leading"], "g_at_ann": g_of(t_ann), "g_at_dom": g_dom,
           "C_ann": c_ann, "A_area": area, "g_mode": g_mode}
    hist = {}
    for name, tf in t_form.items():
        hist[name] = {"T_form_GeV": tf, "forms_before_annihilation": bool(tf > t_ann), "T_form_over_T_ann": tf / t_ann}
    out["histories"] = hist
    return out


# ---------------------------------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------------------------------
LANE_GATE = json.loads((LANE / "design_gate.json").read_text())
KIN_MAP = {"coh": "coupled_oscillating_condensate", "frag": "incoherent_fragmented"}
GAMMA_VAC = KAPPA_H * KAPPA_H / (8.0 * PI * M_S)   # vacuum S -> H H^dag width, four real Higgs components


def r4_regimes() -> dict:
    return EVID["cosmology"]["reheating"]["regimes"]


def located_switch(res: dict) -> dict | None:
    """First crossing of rho_S = V_bar(T) (switch weight 1/2) on the solution held in res."""
    model = res["model"]

    def r_minus_1(n, y):
        rs, rr = model.unpack(n, y)
        t = model.temp(rr)
        mneg = M0SQ - THERM_S * t * t
        return 1.0 if mneg <= 0.0 else rs / (mneg * mneg / (4.0 * LAM_S)) - 1.0

    def stop(n0, y0, n1, y1, dense, coherent):
        if r_minus_1(n0, y0) > 0.0 >= r_minus_1(n1, y1):
            ns = brentq(lambda s: r_minus_1(s, dense(s)), n0, n1, xtol=1e-14)
            rs, rr = model.unpack(ns, dense(ns))
            t = model.temp(rr)
            mneg = M0SQ - THERM_S * t * t
            return {"N": ns, "T_GeV": t, "rho_S_GeV4": rs, "rho_R_GeV4": rr, "V_bar_GeV4": mneg * mneg / (4.0 * LAM_S)}
        return None

    return integrate(model, res["pieces"], res["y0"], stop_at_equality=False, extra_stop=stop).get("stop")


def post_equality(res: dict, t_target: float) -> dict:
    """Continue the same history past equality until the bath reaches t_target (radiation-era check)."""
    model = res["model"]
    pieces = [(a, max(b, 45.0), c) for (a, b, c) in res["pieces"]]

    def stop(n0, y0, n1, y1, dense, coherent):
        t1 = model.temp(model.unpack(n1, y1)[1])
        if (t1 <= t_target and n1 > res["N_eq"]) or (y1[0] - y1[1]) < -60.0:
            return {"N": n1, "T_GeV": t1, "ln_rho_S_over_rho_R": float(y1[0] - y1[1])}
        return None

    out = integrate(model, pieces, res["y0"], stop_at_equality=False, extra_stop=stop)
    return out.get("stop") or {"reached": False}


def rel(a: float, b: float):
    return None if b == 0.0 else a / b - 1.0


def verdict_line_refs() -> dict:
    text = (AUDITED / "verdict.py").read_text().splitlines()
    refs = {}
    for key, pat in (("strict_positive_g22", r"g22 > 0\.0"), ("g22_formula_isclose", r"G_22_eq inconsistent"),
                     ("reduce_catches_valueerror", r"except \(TypeError, ValueError"),
                     ("coh_regime_binding", r'regimes"\]\["coupled_oscillating_condensate"\]\["T_reh_GeV"\]'),
                     ("frag_regime_binding", r'regimes"\]\["incoherent_fragmented"\]\["T_reh_GeV"\]')):
        for i, line in enumerate(text, start=1):
            if re.search(pat, line):
                refs[key] = {"file": AUDITED_REL + "/verdict.py", "line": i, "text": line.strip()}
                break
    return refs


def run_all() -> tuple[dict, dict, dict]:
    cpl = Couplings()
    r4 = r4_regimes()
    meas: dict = {}
    diag: dict = {
        "kinetics_regime_mapping": dict(KIN_MAP),
        "readings": {
            "C_reheat_max_rel_err_T": "max over the nine regimes of |T_mine/T_R4 - 1|, T_mine from this lane's exact-quadrature solver at its own converged g*_rho(T_reh) and couplings at mu = T_reh",
            "E_S": "the S-quantum energy is the two-fluid oscillation frequency omega_S at that instant (mixture of quartic and broken-phase frequencies across the switch)",
            "statistics_2to2": "Bose = the audited rate as written; Maxwell-Boltzmann multiplies it by n_MB/n_BE of a Higgs of mass m_H(T) = c_H T (thermal-density reading of the 'Bose weighting'); constant within a solve because m_H/T is fixed",
            "phase_space_2to2": "evaluated at every right-hand-side call; a non-positive argument closes the channel (rate 0)",
            "walls": "per history, T_form is T_c when the post-equality bath restores Z2 (T_eq > T_c), otherwise the bath temperature at the broken-phase switch rho_S = V_bar; C_walls_min takes the minimum over both histories and over the convention (g = 107.75 at the wall epoch) and physical g*(T) treatments; C_walls_rel_err uses the convention treatment",
        },
    }

    # ---- coupling cross-checks against archived R4 RGE states (comparators only)
    arch = EVID["rge"]
    chk: dict = {}
    for label, recd, mu in (
        ("phi1_state", arch["phi1_state"], float(arch["phi1_state"]["scale_GeV"])),
        ("rotated_D_threshold_state", arch["decay"]["rotated_D_threshold_state"], M_D),
        ("rotated_Q_threshold_state", arch["decay"]["rotated_Q_threshold_state"], M_Q),
    ):
        mine = cpl.at(mu * (1.0 - 1e-9))
        chk[label] = {k: {"mine": mine[k], "R4": float(recd[k]), "rel": rel(mine[k], float(recd[k]))}
                      for k in ("g1", "g2", "g3", "yt") if k in recd}
        chk[label]["lambda_H_abs_diff"] = mine["lam"] - float(recd["lH"])
    sm_knots = [abs(cpl.at(float(r["mu_GeV"]) * (1 - 1e-9))["lam"] - float(r["diag5"][0]))
                for r in arch["central_5field_trajectory"] if float(r["mu_GeV"]) < 0.999 * M_S]
    hi_knots = [abs(cpl.at(float(r["mu_GeV"]) * (1 - 1e-9))["lam"] - float(r["diag5"][0]))
                for r in arch["central_5field_trajectory"] if float(r["mu_GeV"]) > 1.001 * M_S]
    chk["lambda_H_knots_below_MS_max_abs_diff"] = max(sm_knots)
    chk["lambda_H_knots_above_MS_max_abs_diff"] = max(hi_knots)
    chk["singlet_threshold_jump_tree"] = cpl.lam_jump
    chk["note"] = ("tree-level singlet threshold only; R4 adds a 1-loop matching shift of about 6.4e-5 to lambda_H "
                   "at M_S (its finite_threshold_matching record), which this lane does not re-derive")
    diag["couplings_vs_R4_archived_states"] = chk

    # ---- nine regimes, fixed point
    sols = {}
    for name in REGIMES:
        guess = 6e8 if "cutoff" in REGIMES[name] else 1e12
        sols[name] = self_consistent(cpl, name, t_guess=guess, tol=1e-10, max_iter=16)
    solved = [n for n, o in sols.items() if o["ok"]]
    meas["I_regimes_solved"] = len(solved)
    errs = {}
    diag["regimes"] = {}
    for n in REGIMES:
        if n not in solved:
            diag["regimes"][n] = {"solved": False}
            continue
        recd = sols[n]["record"]
        errs[n] = recd["T_reh_GeV"] / float(r4[n]["T_reh_GeV"]) - 1.0
        cmp = {}
        for k, v in recd.items():
            if isinstance(v, (bool, str)):
                cmp[k] = {"mine": v, "R4": r4[n].get(k), "equal": v == r4[n].get(k)}
            elif k in r4[n]:
                cmp[k] = {"mine": v, "R4": float(r4[n][k]), "rel": rel(v, float(r4[n][k]))}
        rt = float(r4[n]["T_reh_GeV"])
        th = sols[n]["res"]["th"]
        d = dict(recd)
        d["solved"] = True
        d["fixed_point_iterations"] = sols[n]["iterations"]
        d["comparison_with_R4"] = cmp
        d["thermal_higgs_per_T_vs_R4"] = {
            "c_H_full": {"mine": th["c_full"], "R4": float(r4[n]["m_H_thermal_at_Treh_GeV"]) / rt},
            "c_H_gauge": {"mine": th["c_gauge"], "R4": float(r4[n]["m_H_gauge_only_at_Treh_GeV"]) / rt},
            "gamma_H_over_T": {"mine": sols[n]["res"]["model"].gam_t, "R4": float(r4[n]["gamma_H_thermal_at_Treh_GeV"]) / rt},
        }
        diag["regimes"][n] = d
    meas["C_reheat_max_rel_err_T"] = max(abs(v) for v in errs.values()) if errs else 1.0
    meas["C_reheat_min_T_over_MPhi1"] = min(sols[n]["record"]["T_reh_GeV"] / M_PHI1 for n in solved) if solved else 0.0
    diag["T_rel_err_vs_R4"] = errs
    diag["T_over_MPhi1"] = {n: sols[n]["record"]["T_reh_GeV"] / M_PHI1 for n in solved}

    # ---- attribution of the residual: R4's numerical choices replayed inside this lane's solver
    attr = {}
    for n in REGIMES:
        g = sols[n]["record"]["gstar_rho_at_Treh"] if n in solved else None
        if g is None:
            continue
        opts, cutoff, _ = regime_opts(n, u_rule="gl16", ib_rule="linear")
        rr = solve_once(cpl, opts, cutoff, float(r4[n]["gstar_rho_at_Treh"]), float(r4[n]["T_reh_GeV"]))
        t_coarse = rr["model"].temp(rr["model"].unpack(rr["N_eq"], rr["y_eq"])[1])
        opts2, _, _ = regime_opts(n)
        re_ = solve_once(cpl, opts2, cutoff, float(r4[n]["gstar_rho_at_Treh"]), float(r4[n]["T_reh_GeV"]))
        t_exact = re_["model"].temp(re_["model"].unpack(re_["N_eq"], re_["y_eq"])[1])
        attr[n] = {"T_rel_err_exact_quadrature_at_R4_gstar_and_mu": t_exact / float(r4[n]["T_reh_GeV"]) - 1.0,
                   "T_rel_err_with_R4_quadrature_choices_at_R4_gstar_and_mu": t_coarse / float(r4[n]["T_reh_GeV"]) - 1.0}
    a_grid = np.geomspace(0.3, 5.0, 300)
    exact = np.array([_ithermal_exact(float(v)) for v in a_grid])
    lin_err = ithermal_linear(a_grid) / exact - 1.0
    diag["quadrature_attribution"] = {
        "per_regime": attr,
        "linear_5pct_geometric_table_rel_err_on_a_0p3_to_5": {"max": float(np.max(lin_err)), "mean": float(np.mean(lin_err))},
        "spline_table_max_rel_err_on_a_0p3_to_5": float(np.max(np.abs(ithermal(a_grid) / exact - 1.0))),
        "statement": ("The audited solver interpolates the Bose integral I(m/T) linearly on a 220-point geometric "
                      "table; linear interpolation of this convex function overestimates it (mean +0.14 %, up to +0.8 % "
                      "on 0.3 < a < 5), which raises the coherent Landau-damping rate and T_reh by 0.07-0.13 %. "
                      "Replaying that table and a 16-node Gauss-Legendre oscillation average inside this lane's solver "
                      "brings every regime to within about 5e-5 of R4."),
    }

    prim = sols["coupled_oscillating_condensate"]
    frag = sols["incoherent_fragmented"]
    t_coh = prim["record"]["T_reh_GeV"]
    t_frag = frag["record"]["T_reh_GeV"]
    g_coh = prim["record"]["gstar_rho_at_Treh"]

    # ---- integrator and tolerance cross-checks
    xchk = {}
    for n in ("coupled_oscillating_condensate", "incoherent_fragmented", "perturbative_coherent_only"):
        recd = sols[n]["record"]
        opts, cutoff, _ = regime_opts(n)
        base_t = recd["T_reh_GeV"]
        alt = {}
        for lab, kw in (("LSODA_rtol1e-10", {"method": "LSODA"}), ("LSODA_rtol1e-9", {"method": "LSODA", "rtol": 1e-9}),
                        ("BDF_rtol1e-9", {"rtol": 1e-9})):
            r = solve_once(cpl, opts, cutoff, recd["gstar_rho_at_Treh"], base_t, **kw)
            alt[lab] = (r["model"].temp(r["model"].unpack(r["N_eq"], r["y_eq"])[1]) / base_t - 1.0
                        if r.get("equality") else "no equality: " + str(r.get("reason")))
        xchk[n] = alt
    diag["integrator_cross_checks_T_rel_diff"] = xchk
    diag["integrator_note"] = ("primary: scipy BDF stepped manually, rtol 1e-10 on the log variables, equality and T_max "
                               "located by brentq on each step interpolant; BDF below rtol 1e-10 stalls on the "
                               "fragmented switch kink, so the cross-checks use LSODA and a looser BDF")

    # ---- seed independence (audited definition: coherent regime, rho_R0 1e-12 vs 1e-18 at fixed g*, mu)
    opts_c, _, _ = regime_opts("coupled_oscillating_condensate")
    r_lo = solve_once(cpl, opts_c, None, g_coh, t_coh, seed=1e-18)
    t_lo = r_lo["model"].temp(r_lo["model"].unpack(r_lo["N_eq"], r_lo["y_eq"])[1])
    seed_rel = abs(t_coh - t_lo) / t_coh
    opts_f, _, _ = regime_opts("incoherent_fragmented")
    r_fx = solve_once(cpl, opts_f, 0.0, g_coh, t_frag)
    t_frag_fixed = r_fx["model"].temp(r_fx["model"].unpack(r_fx["N_eq"], r_fx["y_eq"])[1])

    # ---- stress grid on the fragmented regime
    sg = LANE_GATE["stress_grid_fragmented"]
    rows = []
    for norm in sg["rate_normalization_2to2"]:
        for ps in sg["phase_space_2to2"]:
            for stat in sg["statistics_2to2"]:
                out = self_consistent(cpl, "incoherent_fragmented", t_guess=t_frag, tol=1e-9, max_iter=16,
                                      g22_norm=float(norm), g22_ps=ps, g22_stat=stat)
                row = {"rate_normalization": norm, "phase_space": ps, "statistics": stat, "solved": out["ok"]}
                if out["ok"]:
                    rr = out["record"]
                    row.update({"T_frag_GeV": rr["T_reh_GeV"], "T_over_MPhi1": rr["T_reh_GeV"] / M_PHI1,
                                "N_eq": rr["N_eq_efolds"], "T_max_GeV": rr["T_max_GeV"], "G_22_eq_GeV": rr["G_22_eq_GeV"],
                                "rel_to_baseline": rr["T_reh_GeV"] / t_frag - 1.0,
                                "stat_factor": out["res"]["model"].stat})
                rows.append(row)
    ok_rows = [r for r in rows if r["solved"]]
    meas["I_stress_variants_solved"] = len(ok_rows)
    meas["C_stress_min_T_frag_over_MPhi1"] = min(r["T_over_MPhi1"] for r in ok_rows) if ok_rows else 0.0
    diag["stress_grid"] = {"rows": rows, "count": len(rows),
                           "T_over_MPhi1_min": meas["C_stress_min_T_frag_over_MPhi1"],
                           "T_over_MPhi1_max": max(r["T_over_MPhi1"] for r in ok_rows) if ok_rows else 0.0}

    # ---- report-only margin scan: every open channel of the fragmented regime times 10^-k
    def frag_scaled(log10s: float) -> dict:
        return self_consistent(cpl, "incoherent_fragmented", t_guess=t_frag, tol=1e-9, max_iter=20,
                               scale_all=10.0 ** log10s, n_end=90.0)

    scan = []
    for k in range(0, 9):
        out = frag_scaled(-float(k))
        scan.append({"scale": 10.0 ** (-k), "solved": out["ok"],
                     "T_eq_GeV": out["record"]["T_reh_GeV"] if out["ok"] else None,
                     "T_over_MPhi1": out["record"]["T_reh_GeV"] / M_PHI1 if out["ok"] else None,
                     "N_eq": out["record"]["N_eq_efolds"] if out["ok"] else None,
                     "dominant_channel_at_eq": (max(("G_12", "G_LD_broken", "G_22"), key=lambda c: out["record"][c + "_eq_GeV"])
                                                if out["ok"] else None)})
    crossing = None
    for lo, hi in zip(scan[:-1], scan[1:]):
        if lo["solved"] and hi["solved"] and lo["T_over_MPhi1"] > 1.0 >= hi["T_over_MPhi1"]:
            x_hi = math.log10(lo["scale"])
            x_lo = math.log10(hi["scale"])
            f = lambda x: frag_scaled(x)["record"]["T_reh_GeV"] / M_PHI1 - 1.0
            crossing = 10.0 ** brentq(f, x_lo, x_hi, xtol=2e-3)
            break
    diag["margin_scan"] = {"rows": scan, "crossing_scale_T_eq_equals_MPhi1": crossing,
                           "note": "report-only; scale multiplies G_12, G_LD_broken, G_22 (all channels open in the fragmented regime); N window extended to 90"}

    # ---- seed and initial-amplitude sensitivity, T_max provenance
    seeds = []
    for sd in (1e-18, 1e-15, 1e-12, 1e-9, 1e-6):
        out = self_consistent(cpl, "incoherent_fragmented", t_guess=t_frag, tol=1e-9, seed=sd)
        seeds.append({"rho_R0_over_rho_S0": sd, "solved": out["ok"],
                      "T_frag_GeV": out["record"]["T_reh_GeV"] if out["ok"] else None,
                      "T_max_GeV": out["record"]["T_max_GeV"] if out["ok"] else None,
                      "rel_to_baseline": (out["record"]["T_reh_GeV"] / t_frag - 1.0) if out["ok"] else None})
    amps = []
    s_end = float(EVID["cosmology"]["reheating"]["inflation_end"]["s_end_MP"]) * MPL
    for lab, s0 in (("half_MP_over_xi", 0.5 * MPL / XI_S), ("MP_over_xi", MPL / XI_S),
                    ("two_MP_over_xi", 2.0 * MPL / XI_S), ("R4_inflation_end_s_end", s_end)):
        out = self_consistent(cpl, "incoherent_fragmented", t_guess=t_frag, tol=1e-9, s_start=s0, n_end=40.0)
        amps.append({"start": lab, "s_start_GeV": s0, "solved": out["ok"],
                     "T_frag_GeV": out["record"]["T_reh_GeV"] if out["ok"] else None,
                     "T_max_GeV": out["record"]["T_max_GeV"] if out["ok"] else None,
                     "N_eq": out["record"]["N_eq_efolds"] if out["ok"] else None})
    no22 = self_consistent(cpl, "incoherent_fragmented", t_guess=t_frag, tol=1e-9, g22_norm=0.0)
    rho_s0 = 0.25 * LAM_S * (MPL / XI_S) ** 4
    t_seed0 = (30.0 * 1e-12 * rho_s0 / (PI * PI * frag["record"]["gstar_rho_at_Treh"])) ** 0.25
    diag["seed_and_initial_condition_sensitivity"] = {
        "seeds": seeds, "initial_amplitude": amps,
        "T_max_provenance": {
            "T_max_baseline_GeV": frag["record"]["T_max_GeV"],
            "T_at_N0_from_seed_GeV": t_seed0,
            "T_max_without_2to2_GeV": no22["record"]["T_max_GeV"] if no22["ok"] else None,
            "T_frag_without_2to2_GeV": no22["record"]["T_reh_GeV"] if no22["ok"] else None,
            "statement": "T_max of the fragmented history is built by the 2<->2 channel acting on the quartic-phase condensate; without it the maximum is the seed temperature at N = 0, while T_frag barely moves",
        },
        "seed_independence_rel_diff_1e12_vs_1e18_coherent": seed_rel,
    }

    # ---- is T_frag set by the broken-phase switch?
    sw = located_switch(frag["res"])
    widths = []
    for wdt in (0.01, 0.025, 0.05, 0.1, 0.2):
        out = self_consistent(cpl, "incoherent_fragmented", t_guess=t_frag, tol=1e-9, switch_width=wdt)
        widths.append({"switch_width": wdt, "T_frag_GeV": out["record"]["T_reh_GeV"] if out["ok"] else None,
                       "rel_to_baseline": (out["record"]["T_reh_GeV"] / t_frag - 1.0) if out["ok"] else None})
    nosw = self_consistent(cpl, "incoherent_fragmented", t_guess=1e8, tol=1e-9, no_switch=True, n_end=90.0)
    gfr = frag["record"]["gstar_rho_at_Treh"]
    vbar_eq = (M0SQ - THERM_S * t_frag ** 2) ** 2 / (4.0 * LAM_S)
    vbar0 = M_S ** 4 / (16.0 * LAM_S)
    t_half = (30.0 * 0.5 * sw["V_bar_GeV4"] / (PI * PI * gfr)) ** 0.25 if sw else None
    norms = [r for r in ok_rows if r["phase_space"] == "none" and r["statistics"] == "bose"]
    diag["switch_hypothesis"] = {
        "V_bar_vacuum_MS4_over_16lambdaS_GeV4": vbar0,
        "V_bar_at_T_frag_GeV4": vbar_eq,
        "switch_point": sw,
        "rho_S_eq_over_V_bar_at_T_frag": frag["record"]["rho_S_eq_GeV4"] / vbar_eq,
        "N_switch_quartic_redshift_estimate": 0.25 * math.log(rho_s0 / vbar0),
        "N_eq_solver": frag["record"]["N_eq_efolds"],
        "T_analytic_half_V_bar_GeV": t_half,
        "T_frag_over_T_analytic_half_V_bar": (t_frag / t_half) if t_half else None,
        "T_frag_vs_2to2_normalisation": {str(r["rate_normalization"]): r["T_frag_GeV"] for r in norms},
        "T_frag_spread_over_normalisations_rel": (max(r["T_frag_GeV"] for r in norms) / min(r["T_frag_GeV"] for r in norms) - 1.0) if norms else None,
        "switch_width_sensitivity": widths,
        "no_switch_counterfactual": {"solved": nosw["ok"], "T_eq_GeV": nosw["record"]["T_reh_GeV"] if nosw["ok"] else None,
                                     "T_over_MPhi1": nosw["record"]["T_reh_GeV"] / M_PHI1 if nosw["ok"] else None,
                                     "N_eq": nosw["record"]["N_eq_efolds"] if nosw["ok"] else None},
        "conclusion": ("T_frag is fixed by the broken-phase switch: equality occurs within a fraction of an e-fold of "
                       "rho_S falling to V_bar = (m0^2 - m_T^2)^2/(4 lambda_S) ~ M_S^4/(16 lambda_S), where the "
                       "broken-phase Landau damping (Gamma/H ~ 2e5) dumps the singlet energy into the bath; the "
                       "2<->2 normalisation moves T_frag only through the small pre-switch radiation"),
    }

    # ---- kinematics of S S -> H H at T_frag, and what the audited reducer does with a zero rate
    fr = frag["record"]
    m_b_frag = math.sqrt(2.0 * (M0SQ - THERM_S * t_frag ** 2))
    diag["kinematics_at_T_frag"] = {
        "m_H_GeV": fr["m_H_thermal_at_Treh_GeV"], "E_S_omega_S_GeV": fr["omega_S_at_Treh_GeV"],
        "m_H_over_E_S": fr["m_H_thermal_at_Treh_GeV"] / fr["omega_S_at_Treh_GeV"],
        "SS_to_HH_open": bool(fr["m_H_thermal_at_Treh_GeV"] < fr["omega_S_at_Treh_GeV"]),
        "m_b_GeV": m_b_frag, "two_m_H_over_m_b": 2.0 * fr["m_H_thermal_at_Treh_GeV"] / m_b_frag,
        "statement": "S S -> H H needs E_S > m_H(T); at T_frag m_H(T) is about 2.6 E_S, so the channel is kinematically closed there; the audited rate lambda_HS^2 T/(64 pi^3) has no threshold",
    }
    diag["audited_reducer_zero_2to2_rate"] = {
        "refs": verdict_line_refs(),
        "behaviour": ("_verify_single_reheating_regime requires G_22_eq > 0 strictly and equal to lambda_HS^2 T_reh/(64 pi^3) "
                      "within 1e-3; a zero (kinematically closed) or threshold-suppressed rate raises ValueError, which reduce() "
                      "maps to INVALID_FAIL_CLOSED, so the reducer cannot accept a physically closed channel"),
    }

    # ---- domain walls in both histories
    t_form = {}
    form_kind = {}
    for hist, n in (("coherent", "coupled_oscillating_condensate"), ("fragmented", "incoherent_fragmented")):
        teq = sols[n]["record"]["T_reh_GeV"]
        if teq > T_C:
            t_form[hist] = T_C
            form_kind[hist] = "thermal at T_c (post-equality bath restores Z2)"
        else:
            swh = located_switch(sols[n]["res"])
            t_form[hist] = swh["T_GeV"] if swh else 0.0
            form_kind[hist] = "non-thermal at the broken-phase switch rho_S = V_bar (bath never restores Z2 after equality)"
    w_conv = wall_audit(t_form, g_mode="convention")
    w_phys = wall_audit(t_form, g_mode="physical")
    w_c5 = wall_audit(t_form, c_ann=5.0, g_mode="convention")
    rad = {hist: post_equality(sols[n]["res"], w_conv["T_ann_GeV"])
           for hist, n in (("coherent", "coupled_oscillating_condensate"), ("fragmented", "incoherent_fragmented"))}
    r4_ratio = float(EVID["cosmology"]["wall"]["T_ann_over_T_dom"])
    per_hist = {}
    for hist in ("coherent", "fragmented"):
        per_hist[hist] = {
            "T_form_GeV": t_form[hist], "formation": form_kind[hist],
            "T_ann_over_T_dom_convention": w_conv["T_ann_over_T_dom"],
            "T_ann_over_T_dom_physical_gstar": w_phys["T_ann_over_T_dom"],
            "forms_before_annihilation": bool(t_form[hist] > max(w_conv["T_ann_GeV"], w_phys["T_ann_GeV"])),
            "radiation_era_check_down_to_T_ann": rad[hist],
        }
    per_hist["coherent"]["condensate_decayed_before_T_c"] = post_equality(prim["res"], T_C)
    per_hist["coherent"]["note"] = ("thermal formation at T_c presumes the singlet is a thermal field there, not a "
                                    "homogeneous condensate (which would fall into one vacuum and make no walls); the "
                                    "solver gives rho_S/rho_R = exp(ln_rho_S_over_rho_R) at T_c (about exp(-16.5)) and below exp(-60) by "
                                    "T = 8.2e9 GeV, while V_bar(T) is still far below the bath energy, so the residual "
                                    "condensate cannot select one vacuum")
    meas["C_walls_min_Tann_over_Tdom"] = min(min(v["T_ann_over_T_dom_convention"], v["T_ann_over_T_dom_physical_gstar"])
                                             for v in per_hist.values())
    meas["C_walls_formation_precedes_annihilation"] = bool(all(v["forms_before_annihilation"] for v in per_hist.values()))
    meas["C_walls_rel_err_Tann_over_Tdom"] = abs(w_conv["T_ann_over_T_dom"] / r4_ratio - 1.0)
    diag["walls"] = {
        "formulae": {
            "potential": "V(S,T) = (m_T^2 - m0^2) S^2/2 + mu_3 S^3/6 + lambda_S S^4/4 + t_T S, m_T^2 = (lambda_S/4 + lambda_HS/6) T^2, t_T = (mu_3 + 4 mu_HS) T^2/24",
            "tension": "sigma = (2 sqrt 2/3) sqrt(lambda_S) v_T^3, v_T^2 = (m0^2 - m_T^2)/lambda_S",
            "bias": "Delta V = |V(S_+) - V(S_-)| at the two minima (leading order mu_3 v^3/3 + 2 t_T v)",
            "annihilation": "t_ann = C_ann A sigma / Delta V with H = 1/(2t): Delta V = 2 C_ann A sigma H(T_ann) (Saikawa arXiv:1703.02576)",
            "domination": "rho_wall = A sigma / t = 2 A sigma H equals 3 M_P^2 H^2: H_dom = 2 A sigma_0 / (3 M_P^2)",
            "temperature": "H = sqrt(pi^2 g/90) T^2 / M_P",
        },
        "constants": {"A": A_AREA, "C_ann": C_ANN, "g_wall_convention": G_WALL_CONV, "M_P_GeV": MPL},
        "T_c_Z2_GeV": T_C,
        "convention": w_conv, "physical_gstar": w_phys, "C_ann_5_sensitivity": w_c5,
        "R4": {k: EVID["cosmology"]["wall"][k] for k in ("T_ann", "T_dom", "T_ann_over_T_dom", "T_c_unbiased", "Delta_V", "tension_at_ann_GeV3")},
        "histories": per_hist,
        "rel_err_T_ann_vs_R4": rel(w_conv["T_ann_GeV"], float(EVID["cosmology"]["wall"]["T_ann"])),
        "rel_err_T_dom_vs_R4": rel(w_conv["T_dom_GeV"], float(EVID["cosmology"]["wall"]["T_dom"])),
    }

    extras = {"sols": sols, "t_frag_fixed": t_frag_fixed, "seed_rel": seed_rel, "w_conv": w_conv, "cpl": cpl}
    return meas, diag, extras


def build_subs(meas: dict, diag: dict, extras: dict) -> dict:
    sols = extras["sols"]
    w = extras["w_conv"]
    edits = []

    def put(path, value):
        edits.append({"file": "results/evidence.json", "path": path, "value": value})

    for n in REGIMES:
        for k, v in sols[n]["record"].items():
            put(["cosmology", "reheating", "regimes", n, k], v)
    prim = sols["coupled_oscillating_condensate"]["record"]
    frag = sols["incoherent_fragmented"]["record"]
    allr = [sols[n]["record"] for n in REGIMES]
    top = {
        "T_reh_GeV": prim["T_reh_GeV"], "T_frag_GeV": frag["T_reh_GeV"],
        "T_frag_fixed_gstar181_GeV": extras["t_frag_fixed"],
        "T_reh_min_across_all_regimes_GeV": min(r["T_reh_GeV"] for r in allr),
        "z_reheat_max_across_all_regimes": max(r["z_reheat"] for r in allr),
        "T_max_GeV": prim["T_max_GeV"], "T_c_Z2_GeV": prim["T_c_Z2_GeV"], "T_unblock_1to2_GeV": prim["T_unblock_1to2_GeV"],
        "T_reh_naive_vacuum_1to2_GeV": math.sqrt(GAMMA_VAC * MPL / math.sqrt(PI * PI * prim["gstar_rho_at_Treh"] / 90.0)),
        "N_eq_efolds_after_MP_over_xi": prim["N_eq_efolds"], "w_S_during_reheating": prim["w_S_at_Treh"],
        "H_at_Treh_GeV": prim["H_eq_GeV"], "rho_R_eq_GeV4": prim["rho_R_eq_GeV4"], "rho_S_eq_GeV4": prim["rho_S_eq_GeV4"],
        "S0_at_Treh_GeV": prim["S0_at_Treh_GeV"], "omega_S_at_Treh_GeV": prim["omega_S_at_Treh_GeV"],
        "m_H_thermal_at_Treh_GeV": prim["m_H_thermal_at_Treh_GeV"], "m_H_gauge_only_at_Treh_GeV": prim["m_H_gauge_only_at_Treh_GeV"],
        "gamma_H_thermal_at_Treh_GeV": prim["gamma_H_thermal_at_Treh_GeV"], "two_mH_over_MS_at_Treh": prim["two_mH_over_MS_at_Treh"],
        "on_shell_1to2_blocked_at_Treh": prim["on_shell_1to2_blocked_at_Treh"],
        "on_shell_1to2_rate_at_Treh_GeV": prim["G_12_eq_GeV"],
        "landau_damping_rate_at_Treh_GeV": prim["G_LD_coherent_eq_GeV"] + prim["G_LD_broken_eq_GeV"] + prim["G_bulk_eq_GeV"],
        "preheating_rate_at_Treh_GeV": prim["G_pre_eq_GeV"], "scattering_2to2_rate_at_Treh_GeV": prim["G_22_eq_GeV"],
        "Gamma_total_eq_GeV": prim["Gamma_total_eq_GeV"],
        "gstar_rho_at_Treh": prim["gstar_rho_at_Treh"], "gstar_s_at_Treh": prim["gstar_s_at_Treh"],
        "gstar_rho_at_Tfrag": frag["gstar_rho_at_Treh"], "gstar_s_at_Tfrag": frag["gstar_s_at_Treh"],
        "seed_independence_rel_diff_1e12_vs_1e18": extras["seed_rel"],
    }
    for k, v in top.items():
        put(["cosmology", "reheating", k], v)
    s_ann = wall_state(w["T_ann_GeV"])
    wall = {
        "T_reh": prim["T_reh_GeV"], "T_frag_GeV": frag["T_reh_GeV"],
        "gstar_reheat_rho": prim["gstar_rho_at_Treh"], "gstar_reheat_s": prim["gstar_s_at_Treh"],
        "thermal_Phi1_ratio_Tcoh_over_MPhi1": prim["T_reh_GeV"] / M_PHI1,
        "thermal_Phi1_ratio_Tfrag_over_MPhi1": frag["T_reh_GeV"] / M_PHI1,
        "T_ann": w["T_ann_GeV"], "T_dom": w["T_dom_GeV"], "T_ann_over_T_dom": w["T_ann_over_T_dom"],
        "T_c_unbiased": T_C, "Delta_V": w["Delta_V_vacuum_GeV4"], "Delta_V_at_ann": w["Delta_V_at_ann_GeV4"],
        "tension_at_ann_GeV3": w["sigma_at_ann_GeV3"], "minima_at_ann_GeV": s_ann["minima"],
        "vacuum_width_GeV": GAMMA_VAC, "tau_S": HBAR_GEV_S / GAMMA_VAC,
        "wall_fraction_at_ann": 2.0 * A_AREA * w["sigma_at_ann_GeV3"] / (3.0 * MPL ** 2 * hubble_rad(w["T_ann_GeV"], G_WALL_CONV)),
    }
    for k, v in wall.items():
        put(["cosmology", "wall", k], v)
    return {"schema": 1, "baseline": BASELINE, "set": "F2", "producer": PRODUCER, "edits": edits, "rehash": []}


def dump(obj) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def main() -> None:
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()
    meas, diag, extras = run_all()
    part = {"schema": 1, "baseline": BASELINE, "producer": PRODUCER, "measurements": meas, "diagnostics": diag}
    subs = build_subs(meas, diag, extras)
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / "c_reheat.json").write_text(dump(part))
    (PARTS / "subs_F2_reheat.json").write_text(dump(subs))
    print(dump(meas))


if __name__ == "__main__":
    main()
