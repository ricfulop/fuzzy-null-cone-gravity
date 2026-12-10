#!/usr/bin/env python3
"""Probe C (kinetic sector): independent rebuild of the R4 Dirac-leptogenesis kinetics.

Wave 51 Track 10 audit of the merged R4 lane (exploratory/wave51_unified_desert_cosmo_r4).
Everything below is rebuilt from first principles in this file; R4 files are READ only for
the model definition (parameter card, the embedded Phi_1 state, the heavy spectrum M_D and M_Q)
and for the archived numbers that are compared.  No R4 module is imported.

Pieces (each derived in the docstring of the function that implements it):
  * exact massive ideal-gas g*_rho(T), g*_s(T) and d g*_s / d ln T (independent quadrature,
    the derivative from the thermodynamic identity ds/dT = (drho/dT)/T, no spline derivative);
  * the Phi_1 Phi_1bar -> SM gauge-annihilation reduced cross section and its exact thermal
    reaction density (own closed forms, own quadrature in sqrt(s)/T);
  * the coupled (Phi_1, Delta L, nu_R) Boltzmann system in z = M_Phi1 / T with the entropy factor
    1 + (1/3) d ln g*_s / d ln T, solved by two independent integrators: scipy Radau with ln z as
    the independent variable, and this file's own fixed-step 3-stage Lobatto IIIC (order 4, L-stable)
    with full Newton iterations;
  * the Phi_1 gauge relaxation rate over H_rad and H_total at the two equality points;
  * Delta N_eff of Dirac nu_R, including the nu_R decoupling temperature derived from the Phi_1- and
    Phi_2-mediated nu_R-SM rates (contact 2<->2 below the doublet masses, inverse decays above).

Outputs: results/parts/c_kinetic.json and results/parts/subs_F2_kinetic.json.
Regenerate from the repository root:
    python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/kinetic_audit.py
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy import integrate, interpolate, optimize, special

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
R4_REL = "exploratory/wave51_unified_desert_cosmo_r4"
R4 = REPO / R4_REL
LANE_REL = "exploratory/wave51_audit_x_unified_desert_cosmo_r4"
BASELINE = "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
PRODUCER = "kinetic_audit.py"
REHEAT_PART_REL = "results/parts/c_reheat.json"
OUT_PART = LANE / "results" / "parts" / "c_kinetic.json"
OUT_SUBS = LANE / "results" / "parts" / "subs_F2_kinetic.json"

PI = math.pi
ZETA3 = float(special.zeta(3.0, 1.0))

# ---------------------------------------------------------------------------------------------
# Model inputs (R4 card, read-only) and the frozen audit gate (read-only)
# ---------------------------------------------------------------------------------------------
P = json.loads((R4 / "parameters.json").read_text())
EVIDENCE = json.loads((R4 / "results" / "evidence.json").read_text())
KIN_R4 = EVIDENCE["kinetics"]
GATE_AUDIT = json.loads((LANE / "design_gate.json").read_text())
ANCHORS = GATE_AUDIT["observational_anchors"]

ETA_TARGET = float(ANCHORS["eta_B_planck"][0])          # 6.12e-10
ETA_SIGMA = float(ANCHORS["eta_B_planck"][1])           # 0.04e-10
SIN_DELTA_AUDITED = float(KIN_R4["canonical_sin_delta"])  # 0.46894565554521855

PHI = dict(KIN_R4["phi1_state"])   # couplings at mu = M_Phi1 (R4's embedded state, model input)
M1 = float(PHI["m1"])
M2 = float(PHI["m2"])
Y_NU1, Y_NU2 = float(PHI["y_nu1"]), float(PHI["y_nu2"])
Y_U1, Y_U2 = float(PHI["y_u1"]), float(PHI["y_u2"])
G2, GY = float(PHI["g2"]), float(PHI["gY"])
M_D = float(EVIDENCE["rge"]["M_D"])
M_Q = float(EVIDENCE["rge"]["M_Q"])
M_S = float(P["M_S"])
M_PQ_RADIAL = math.sqrt(2.0 * float(P["lambda_PQ"])) * float(P["f_a"])

# Reduced Planck mass in R4's stated convention (the standard value 2.435e18 GeV).
MP_RED = 2.43536e18
N_C = 3

# ---------------------------------------------------------------------------------------------
# Field content (counted here, not copied): SM, axion, heavy spectrum
# ---------------------------------------------------------------------------------------------
# SM bosons: 8 gluons x2 + W x3x2 + B x2 + complex Higgs doublet 4 = 28
SM_BOSON_DOF = 8 * 2 + 3 * 2 + 1 * 2 + 4
# SM Weyl fermions per generation: Q 6, u_R 3, d_R 3, L 2, e_R 1 = 15; particle+antiparticle x2; 3 gens
SM_FERMION_DOF = 3 * 2 * (6 + 3 + 3 + 2 + 1)
G_SM = SM_BOSON_DOF + 7.0 / 8.0 * SM_FERMION_DOF          # 106.75
G_AXION = 1.0
G_LIGHT = G_SM + G_AXION                                   # 107.75, R4's asymptotic bath (nu_R excluded)
G_NUR_3GEN = 7.0 / 8.0 * 2 * 3                             # 5.25 (diagnostic only)
GS_SM_NU_DEC = 2 + 7.0 / 8.0 * (4 + 6)                     # 10.75 at SM neutrino decoupling
GS0 = 3.9091                                               # today's g*_s (R4's stated conversion)

HEAVY = (
    # name, mass, internal dof, +1 boson / -1 fermion
    ("S", M_S, 1.0, +1),
    ("PQ_radial", M_PQ_RADIAL, 1.0, +1),
    ("Phi1", M1, 4.0, +1),
    ("Phi2", M2, 4.0, +1),
    ("D_vectorlike", M_D, 2 * 3 * 4.0, -1),    # 2 Dirac colour triplets
    ("Q_vectorlike", M_Q, 2 * 3 * 2 * 4.0, -1),  # 2 Dirac colour-triplet doublets
)

Y_W0 = 45.0 / (2.0 * PI ** 4 * G_LIGHT)   # MB equilibrium yield of one dof at the asymptotic bath
S0_OVER_NGAMMA = PI ** 4 * GS0 / (45.0 * ZETA3)
YIELD_TO_ETA = (28.0 / 79.0) * S0_OVER_NGAMMA   # R4's stated conversion eta_B = (28/79) Y_{B-L} s0/n_gamma
EPS_SCALE = 1.0e-6
Z_END = 35.0


def canonical_json(obj) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# =============================================================================================
# 1. Exact massive ideal-gas thermodynamics
# =============================================================================================
def species_thermo(z: float, stat: int) -> tuple[float, float, float]:
    """Per internal dof: (rho/T^4, P/T^4, (d rho/dT)/T^3) for mass m = z T, zero chemical potential.

    rho = 1/(2 pi^2) Int p^2 E f,  P = 1/(2 pi^2) Int p^4/(3E) f,  f = 1/(e^{E/T} - stat).
    d rho/dT = 1/(2 pi^2) Int p^2 E (E/T^2) e^{E/T} f^2   (differentiate f at fixed p).
    Integrated in x = p/T with scipy QUADPACK (QAG) on finite panels, after factoring e^{-z} out of
    the occupation numbers so the integrands stay O(1); the range ends where E - m = 100 T
    (relative truncation e^{-100}).
    """
    if z == 0.0:
        base = PI * PI / 30.0
        fac = 1.0 if stat > 0 else 7.0 / 8.0
        return fac * base, fac * base / 3.0, fac * 4.0 * base
    if z > 600.0:
        return 0.0, 0.0, 0.0
    ez = math.exp(-z)

    def occ(e: float) -> tuple[float, float]:
        # e^{z} f and e^{z} e^{E} f^2 with f = 1/(e^E - stat); w = e^{-(E-z)}
        w = math.exp(-(e - z))
        denom = 1.0 - stat * ez * w
        return w / denom, w / (denom * denom)

    def i_rho(x: float) -> float:
        e = math.hypot(x, z)
        return x * x * e * occ(e)[0]

    def i_p(x: float) -> float:
        e = math.hypot(x, z)
        return x ** 4 / (3.0 * e) * occ(e)[0]

    def i_c(x: float) -> float:
        e = math.hypot(x, z)
        return x * x * e * e * occ(e)[1]

    x_max = math.sqrt((z + 100.0) ** 2 - z * z)
    root = math.sqrt(max(z, 1.0))
    pts = sorted({0.0, min(x_max, 1.0), min(x_max, 2.0 * root), min(x_max, 6.0 * root),
                  min(x_max, 14.0 * root), min(x_max, 30.0 + 2.0 * root), x_max})
    out = []
    for fn in (i_rho, i_p, i_c):
        val = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b > a:
                val += integrate.quad(fn, a, b, epsabs=0.0, epsrel=1e-12, limit=200)[0]
        out.append(ez * val / (2.0 * PI * PI))
    return out[0], out[1], out[2]


def gstar_exact(temperature: float, *, include_nu_r: bool = False) -> dict:
    """(g*_rho, g*_s, d g*_s / d ln T) of the equilibrated bath at T (R4's spectrum convention).

    g*_rho = 30 rho/(pi^2 T^4), g*_s = 45 (rho+P)/(2 pi^2 T^4),
    d g*_s/d ln T = 45/(2 pi^2) [ (d rho/dT)/T^3 - 3 (rho+P)/T^4 ]   (from ds/dT = (d rho/dT)/T).
    The light bath is SM (106.75) + massless axion (1); nu_R are excluded as in R4 unless asked.
    """
    g_r = G_LIGHT + (G_NUR_3GEN if include_nu_r else 0.0)
    g_s = g_r
    dgs = 0.0
    for _name, mass, dof, stat in HEAVY:
        rho, pres, crho = species_thermo(mass / temperature, stat)
        g_r += dof * 30.0 * rho / (PI * PI)
        g_s += dof * 45.0 * (rho + pres) / (2.0 * PI * PI)
        dgs += dof * 45.0 * (crho - 3.0 * (rho + pres)) / (2.0 * PI * PI)
    return {"g_rho": g_r, "g_s": g_s, "dgs_dlnT": dgs}


class UniformCubic:
    """Fast evaluation of a not-a-knot cubic spline on a uniform grid (coefficients from scipy)."""

    def __init__(self, x: np.ndarray, y: np.ndarray):
        spl = interpolate.CubicSpline(x, y)
        self.x0 = float(x[0])
        self.h = float(x[1] - x[0])
        self.n = len(x) - 1
        self.c = [list(map(float, spl.c[k])) for k in range(4)]

    def __call__(self, xv: float) -> float:
        i = int((xv - self.x0) / self.h)
        i = 0 if i < 0 else (self.n - 1 if i > self.n - 1 else i)
        t = xv - (self.x0 + i * self.h)
        c = self.c
        return ((c[0][i] * t + c[1][i]) * t + c[2][i]) * t + c[3][i]


class GstarTable:
    LN_T_LO = math.log(1.0e5)
    LN_T_HI = math.log(1.0e14)
    N = 721

    def __init__(self, n: int | None = None):
        lts = np.linspace(self.LN_T_LO, self.LN_T_HI, n or self.N)
        rows = [gstar_exact(math.exp(float(lt))) for lt in lts]
        self.g_rho = UniformCubic(lts, np.array([r["g_rho"] for r in rows]))
        self.g_s = UniformCubic(lts, np.array([r["g_s"] for r in rows]))
        self.dgs = UniformCubic(lts, np.array([r["dgs_dlnT"] for r in rows]))

    def __call__(self, ln_t: float) -> tuple[float, float, float]:
        return self.g_rho(ln_t), self.g_s(ln_t), self.dgs(ln_t)


# =============================================================================================
# 2. Gauge annihilation Phi Phibar -> SM of an SU(2) doublet with Y = 1/2 (own derivation)
# =============================================================================================
# Vector-boson pairs.  Write the amplitude for phi_i phibar_j -> V^a V^b as
#   M = g_a g_b [ ({T^a,T^b}/2)_{ji} A_sQED + ([T^a,T^b]/2)_{ji} A_anti ],
# with A_sQED the scalar-QED amplitude (t, u exchange + seagull, e -> 1).  Summed over physical
# polarisations |A_sQED|^2 = 8 B and |A_anti|^2 = 8 B (t-u)^2/s^2, where in the CM frame
#   B(c) = 1 - 2 w/q + 2 w^2/q^2,  w = 1 - beta^2,  q = 1 - beta^2 c^2
# (threshold check: the seagull alone gives |M|^2 = 4 e^4 sum|eps1.eps2|^2 = 8 e^4, B -> 1).
# Group sums over initial and final internal indices:
#   sum_ab Tr({T^a,T^b}^2)/4 = 3/8 (WW),  sum_ab Tr([T^a,T^b][T^a,T^b]^dag)/4 = 3/4 (WW),
#   Y^4 Tr(1) = 1/8 (BB),  sum_a Tr(T^a T^a) Y^2 = 3/8 (WB, no commutator part).
# Identical final bosons (WW summed over ordered a,b; BB) carry a factor 1/2.
# sigma_hat(s) = (1/(8 pi s)) Int dt sum|M|^2 = (beta/(16 pi)) Int_{-1}^{1} dc sum|M|^2.
# Fermion / scalar pairs through s-channel W, B: per Weyl fermion sum|M|^2 = g^4 G beta^2 (1-c^2),
# per complex scalar g^4 G beta^2 c^2, giving sigma_hat = beta^3 g^4 G_eff / (12 pi) with
#   G_eff = (3/4) g2^4 N_D + (1/2) gY^4 sum Y^2 ;  Tr_Phi(T^aT^b) = delta/2, Tr_Phi(Y^2) = 1/2.
# Final-state content: R4's stated bath (SM + Higgs + 2 Dirac Q doublets + 2 Dirac D singlets),
# all treated as massless final states (R4 model choice, see diagnostics for the SM-only variant).
FINAL_STATES_R4 = (
    # name, SU(2) dim, colour, hypercharge Y, count of Weyl multiplets, weight (fermion 1, complex scalar 1/2)
    ("Q_L", 2, 3, 1.0 / 6.0, 3, 1.0),
    ("u_R", 1, 3, 2.0 / 3.0, 3, 1.0),
    ("d_R", 1, 3, -1.0 / 3.0, 3, 1.0),
    ("L_L", 2, 1, -1.0 / 2.0, 3, 1.0),
    ("e_R", 1, 1, -1.0, 3, 1.0),
    ("H", 2, 1, 1.0 / 2.0, 1, 0.5),
    ("Q_VL", 2, 3, 1.0 / 6.0, 4, 1.0),     # 2 Dirac = 4 Weyl doublets
    ("D_VL", 1, 3, -1.0 / 3.0, 4, 1.0),    # 2 Dirac = 4 Weyl singlets
)
FINAL_STATES_SM = tuple(r for r in FINAL_STATES_R4 if r[0] not in ("Q_VL", "D_VL"))


def final_state_sums(content) -> tuple[float, float]:
    n_d = sum(col * cnt * wt for (_n, dim, col, _y, cnt, wt) in content if dim == 2)
    sum_y2 = sum(dim * col * y * y * cnt * wt for (_n, dim, col, y, cnt, wt) in content)
    return n_d, sum_y2


_GL_C, _GL_W = np.polynomial.legendre.leggauss(48)


def b_moments(beta: float) -> tuple[float, float]:
    """I0 = Int_{-1}^{1} B dc and I2 = Int c^2 B dc.

    Closed forms (own reduction with q = 1 - beta^2 c^2, L = ln((1+beta)/(1-beta))):
      Int dc/q = L/beta, Int dc/q^2 = 1/w + L/(2 beta),
      I0 = 2 - 2 w L/beta + 2 w^2 (1/w + L/(2 beta)),
      I2 = 2/3 + [6 w - w L (2 + w)/beta] / beta^2.
    Below beta = 0.3 the integrand is smooth and Gauss-Legendre (48 nodes) is used instead.
    """
    w = 1.0 - beta * beta
    if beta < 0.3:
        c = _GL_C
        q = 1.0 - beta * beta * c * c
        bb = 1.0 - 2.0 * w / q + 2.0 * w * w / (q * q)
        return float(bb @ _GL_W), float((bb * c * c) @ _GL_W)
    lg = math.log((1.0 + beta) / (1.0 - beta)) if beta < 1.0 else 0.0
    i0 = 2.0 - 2.0 * w * lg / beta + 2.0 * w * w * (1.0 / w + lg / (2.0 * beta)) if w > 0 else 2.0
    i2 = 2.0 / 3.0 + (6.0 * w - w * lg * (2.0 + w) / beta) / (beta * beta)
    return i0, i2


def sigma_hat(x: float, content=FINAL_STATES_R4, g2: float = G2, gy: float = GY) -> float:
    """Reduced cross section sigma_hat(s), x = s/M^2 (dimensionless), summed over all dof."""
    if x <= 4.0:
        return 0.0
    beta = math.sqrt(1.0 - 4.0 / x)
    i0, i2 = b_moments(beta)
    g24, gy4, mix = g2 ** 4, gy ** 4, g2 * g2 * gy * gy
    ww = 0.5 * g24 * (3.0 / 8.0 * i0 + 3.0 / 4.0 * beta * beta * i2)
    bbos = 0.5 * gy4 * (1.0 / 8.0) * i0
    wb = mix * (3.0 / 8.0) * i0
    s_vv = beta / (16.0 * PI) * 8.0 * (ww + bbos + wb)
    n_d, sum_y2 = final_state_sums(content)
    s_ff = beta ** 3 * (0.75 * g24 * n_d + 0.5 * gy4 * sum_y2) / (12.0 * PI)
    return s_vv + s_ff


def gamma_ann_scaled(z: float, content=FINAL_STATES_R4) -> float:
    """ln[gamma_A / M^4] + 2 z, with gamma_A = (T/(64 pi^4)) Int ds sigma_hat(s) sqrt(s) K1(sqrt(s)/T).

    In u = sqrt(s)/T:  gamma_A/M^4 = (2/(64 pi^4 z^4)) Int_{2z}^{inf} du u^2 sigma_hat(u^2/z^2) K1(u),
    integrated with QUADPACK after factoring e^{-2z} (K1(u) = kve(1,u) e^{-u}).
    """
    def f(u: float) -> float:
        return u * u * sigma_hat(u * u / (z * z), content) * float(special.kve(1, u)) * math.exp(-(u - 2.0 * z))

    lo = 2.0 * z
    pts = [lo, lo * 1.0005, lo * 1.01, lo * 1.25, lo * 2.0 + 1e-300, lo + 1.0, lo + 6.0, lo + 25.0, lo + 80.0]
    pts = sorted(set(pts))
    total = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        if b <= a:
            continue
        val, _ = integrate.quad(f, a, b, epsabs=0.0, epsrel=1e-11, limit=200)
        total += val
    pref = 2.0 / (64.0 * PI ** 4 * z ** 4)
    return math.log(pref * total)


class GammaTable:
    LN_Z_LO = math.log(1.0e-5)
    LN_Z_HI = math.log(60.0)
    N = 1201

    def __init__(self, content=FINAL_STATES_R4, n: int | None = None):
        lzs = np.linspace(self.LN_Z_LO, self.LN_Z_HI, n or self.N)
        vals = np.array([gamma_ann_scaled(math.exp(float(lz)), content) for lz in lzs])
        self.spl = UniformCubic(lzs, vals)

    def gamma_over_m4(self, z: float) -> float:
        return math.exp(self.spl(math.log(z)) - 2.0 * z)


class LinearLogGamma:
    """Diagnostic only: this lane's gamma_A on 500 geometric nodes in [0.005, 60], linear in (ln z, ln gamma)."""

    def __init__(self, content=FINAL_STATES_R4):
        zg = np.geomspace(0.005, 60.0, 500)
        self.lz = np.log(zg)
        self.lg = np.array([gamma_ann_scaled(float(z), content) - 2.0 * float(z) for z in zg])

    def gamma_over_m4(self, z: float) -> float:
        return math.exp(float(np.interp(math.log(max(z, 0.005)), self.lz, self.lg)))


def relaxation_over_h(z: float, mass: float, g_rho: float, content=FINAL_STATES_R4) -> float:
    """Linearised pair relaxation rate 4 gamma_A / n_eq over H_rad(T), n_eq = 4 M^2 T K2(z)/(2 pi^2)."""
    temp = mass / z
    gam = math.exp(gamma_ann_scaled(z, content) - 2.0 * z) * mass ** 4
    n_eq = 4.0 * mass * mass * temp * float(special.kve(2, z)) * math.exp(-z) / (2.0 * PI * PI)
    hub = math.sqrt(PI * PI * g_rho / 90.0) * temp * temp / MP_RED
    return 4.0 * gam / (n_eq * hub)


# =============================================================================================
# 3. Boltzmann system (Phi_1 total abundance, lepton-doublet asymmetry, nu_R abundance)
# =============================================================================================
def decay_constants(sin_delta: float) -> dict:
    """Tree width, nu branching ratio and CP asymmetry from the Phi_1-Phi_2 self-energy.

    Gamma(phi -> f fbar') = y^2 M/(16 pi) per Weyl pair; colour 3 for the up-type channel.
    The u-loop mixes Phi_1 into Phi_2 with absorptive part N_c y_u1 y_u2^* s/(16 pi); interfering
    with the tree nu-channel gives Gamma - Gammabar over Gamma + Gammabar =
      eps = N_c Im(y_nu1^* y_nu2 y_u1 y_u2^*) M1^2 / (8 pi (y_nu1^2 + N_c y_u1^2)(M2^2 - M1^2)).
    """
    weight = Y_NU1 ** 2 + N_C * Y_U1 ** 2
    width = M1 * weight / (16.0 * PI)
    branch = Y_NU1 ** 2 / weight
    eps = N_C * Y_NU1 * Y_NU2 * Y_U1 * Y_U2 * sin_delta * M1 * M1 / (8.0 * PI * weight * (M2 * M2 - M1 * M1))
    return {"width": width, "branch": branch, "epsilon": eps}


class Kinetics:
    """Right-hand side in x = ln z.  Units: abundances Y / Y_W0, asymmetry Y_DeltaL / (Y_W0 1e-6).

    dY_Sigma/dz = -D (Y - Y_eq) - 2 A [(Y/Y_eq)^2 - 1]
        D = J <Gamma>/(H z) with <Gamma> = Gamma K1/K2;  A = J gamma_A/(s H z)  (each annihilation
        removes two Phi; gamma_A summed over all initial dof).
    dY_DL/dz = eps D (Y - Y_eq) - W Y_DL,  W = J [ (3/4) gamma_D^nu + (3/2) gamma_S ] / (s H z Y_1)
        from linearised detailed balance with MB chemical potentials mu_x/T = Y_Dx/(2 g_x Y_1),
        g_L = 2 (doublet), g_nuR = 1 and Y_DnuR = -Y_DL (Dirac: total lepton number vanishes):
        mu_nu - mu_L = -(3/4) Y_DL / Y_1.
    dY_nu/dz = B D (Y - Y_eq Y_nu/Y_nu^eq) + 2 S (1 - Y_nu/Y_nu^eq),  Y_nu^eq = 2 n_gen Y_1.
    J = 1 + (1/3) d ln g*_s/d ln T converts dt into dz when g*_s changes (entropy conservation).
    gamma_S: Phi_1-mediated nu_R-number-changing 2<->2.  Contact limit derived here:
        operator (y_nu y_u/M^2)(nubar_R l_a)(qbar_a u_R), 2 SU(2) x 3 colour channels, with
        |M|^2 = G^2 s^2 (s-type) or G^2 t^2, G^2 u^2; MB reaction densities 3/2 and 1/2 G^2 T^8/pi^5,
        so gamma_S = 6 (3/2 + 1/2 + 1/2) G^2 T^8/pi^5 = 15 G^2 T^8/pi^5.  The high-T regulator
        1/(1 + (15 64/9) z^-4) is the R4 model's interpolation (adopted; its effect is measured).
    """

    def __init__(self, gtab: GstarTable, gam: GammaTable, sin_delta: float, *, n_gen: int = 1,
                 phi2_washout: bool = False, scattering: bool = True, phi2_scale: float = 1.0):
        self.gtab = gtab
        self.gam = gam
        dc = decay_constants(sin_delta)
        self.width = dc["width"]
        self.branch = dc["branch"]
        self.eps = dc["epsilon"]
        self.n_gen = n_gen
        self.phi2 = phi2_washout
        self.phi2_scale = phi2_scale
        self.scat = scattering
        self.contact = 15.0 * (Y_NU1 * Y_U1) ** 2 / (PI ** 5 * M1 ** 4)
        self.contact2 = 15.0 * (Y_NU2 * Y_U2) ** 2 / (PI ** 5 * M2 ** 4)
        self.width2_nu = Y_NU2 ** 2 * M2 / (16.0 * PI)

    def rates(self, z: float):
        t = M1 / z
        g_r, g_s, dgs = self.gtab(math.log(t))
        jac = 1.0 + dgs / (3.0 * g_s)
        hub = math.sqrt(PI * PI * g_r / 90.0) * t * t / MP_RED
        ent = 2.0 * PI * PI / 45.0 * g_s * t ** 3
        grat = G_LIGHT / g_s
        k2e = float(special.kve(2, z))
        k1e = float(special.kve(1, z))
        shape = 0.5 * z * z * k2e * math.exp(-z)
        neq = 4.0 * shape * grat
        d = jac * self.width * (k1e / k2e) / (hub * z)
        norm = ent * hub * z * Y_W0
        a = jac * self.gam.gamma_over_m4(z) * M1 ** 4 / norm
        if self.scat:
            gam_s = self.contact * t ** 8 / (1.0 + (15.0 * 64.0 / 9.0) * z ** -4)
            s = jac * gam_s / norm
        else:
            s = 0.0
        nu_eq = 2.0 * self.n_gen * grat
        wash = (0.75 * self.branch * d * neq + 1.5 * s) / grat
        if self.phi2:
            z2 = M2 / t
            gam_id2 = 4.0 * M2 * M2 * t * float(special.kve(1, z2)) * math.exp(-z2) / (2.0 * PI * PI) * self.width2_nu
            gam_s2 = self.contact2 * t ** 8 / (1.0 + (15.0 * 64.0 / 9.0) * z2 ** -4)
            wash += self.phi2_scale * jac * (0.75 * gam_id2 + 1.5 * gam_s2) / (norm * grat)
        return neq, d, a, s, wash, nu_eq

    def f(self, z: float, y) -> list:
        n, asym, nu = float(y[0]), float(y[1]), float(y[2])
        neq, d, a, s, w, nu_eq = self.rates(z)
        return [
            -d * (n - neq) - 2.0 * a * ((n / neq) ** 2 - 1.0),
            (self.eps / EPS_SCALE) * d * (n - neq) - w * asym,
            self.branch * d * (n - neq * nu / nu_eq) + 2.0 * s * (1.0 - nu / nu_eq),
        ]

    def jac(self, z: float, y) -> np.ndarray:
        neq, d, a, s, w, nu_eq = self.rates(z)
        return np.array([
            [-d - 4.0 * a * float(y[0]) / (neq * neq), 0.0, 0.0],
            [(self.eps / EPS_SCALE) * d, -w, 0.0],
            [self.branch * d, 0.0, -(self.branch * d * neq + 2.0 * s) / nu_eq],
        ])

    # x = ln z versions
    def fx(self, x: float, y) -> np.ndarray:
        z = math.exp(x)
        return z * np.asarray(self.f(z, y))

    def jx(self, x: float, y) -> np.ndarray:
        z = math.exp(x)
        return z * self.jac(z, y)

    def initial_state(self, z0: float, fraction: float) -> np.ndarray:
        g_r, g_s, _ = self.gtab(math.log(M1 / z0))
        shape = 0.5 * z0 * z0 * float(special.kve(2, z0)) * math.exp(-z0)
        return np.array([fraction * 4.0 * shape * G_LIGHT / g_s, 0.0, 0.0])


def integrate_radau(kin: Kinetics, z0: float, fraction: float) -> dict:
    """Integrator 1: scipy Radau (adaptive, order 5) with ln z as the independent variable."""
    y0 = kin.initial_state(z0, fraction)
    sol = integrate.solve_ivp(kin.fx, (math.log(z0), math.log(Z_END)), y0, method="Radau", jac=kin.jx,
                              rtol=1e-11, atol=[1e-17, 1e-15, 1e-15])
    return {"ok": bool(sol.success), "y": [float(v) for v in sol.y[:, -1]], "nfev": int(sol.nfev),
            "message": str(sol.message)}


# 3-stage Lobatto IIIC: c = (0, 1/2, 1), stiffly accurate, L-stable, order 4
_LOB_C = np.array([0.0, 0.5, 1.0])
_LOB_A = np.array([[1.0 / 6.0, -1.0 / 3.0, 1.0 / 6.0],
                   [1.0 / 6.0, 5.0 / 12.0, -1.0 / 12.0],
                   [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0]])


def _lobatto_step(kin: Kinetics, x: float, y: np.ndarray, h: float) -> tuple[np.ndarray, int, bool]:
    m = len(y)
    stages = np.tile(y, (3, 1))
    xs = x + _LOB_C * h
    nfev = 0
    prev = math.inf
    floor = np.array([1e-30, 1e-20, 1e-20])
    for _it in range(25):
        fs = np.array([kin.fx(xs[i], stages[i]) for i in range(3)])
        js = [kin.jx(xs[i], stages[i]) for i in range(3)]
        nfev += 3
        res = (stages - y - h * (_LOB_A @ fs)).reshape(-1)
        big = np.eye(3 * m)
        for i in range(3):
            for j in range(3):
                big[i * m:(i + 1) * m, j * m:(j + 1) * m] -= h * _LOB_A[i, j] * js[j]
        delta = np.linalg.solve(big, -res).reshape(3, m)
        stages = stages + delta
        size = float(np.max(np.abs(delta) / (np.abs(stages) + floor)))
        # converged: Newton correction at the 1e-13 level, or stalled at round-off below 1e-11
        if size <= 1e-13 or (size <= 1e-11 and size >= 0.5 * prev):
            return stages[2].copy(), nfev, True
        prev = size
    return stages[2].copy(), nfev, False


def integrate_lobatto(kin: Kinetics, z0: float, fraction: float, h_target: float = 2.0e-3) -> dict:
    """Integrator 2 (this file): fixed-step 3-stage Lobatto IIIC in ln z with full Newton.

    The grid starts at h = 1e-8 and grows geometrically (x1.15) to h_target, so the fast initial
    relaxation of Phi_1 (empty or equilibrium start) is resolved; it is uniform afterwards.
    A step whose Newton iteration fails to converge is retried as two half steps (recursively).
    """
    x0, x1 = math.log(z0), math.log(Z_END)
    grid = [x0]
    h_k = 1.0e-8
    while grid[-1] + h_k < x1 and h_k < h_target:
        grid.append(grid[-1] + h_k)
        h_k *= 1.15
    base = grid[-1]
    rest = x1 - base
    n_uni = max(1, int(math.ceil(rest / h_target)))
    grid.extend([base + rest * (k + 1) / n_uni for k in range(n_uni)])
    grid[-1] = x1
    nsteps = len(grid) - 1
    y = kin.initial_state(z0, fraction)
    nfev = 0
    ok = True

    def advance(xa: float, ya: np.ndarray, hh: float, depth: int) -> tuple[np.ndarray, int, bool]:
        yn, nf, conv = _lobatto_step(kin, xa, ya, hh)
        if conv or depth > 12:
            return yn, nf, conv
        y_half, nf1, c1 = advance(xa, ya, 0.5 * hh, depth + 1)
        y_full, nf2, c2 = advance(xa + 0.5 * hh, y_half, 0.5 * hh, depth + 1)
        return y_full, nf + nf1 + nf2, c1 and c2

    for k in range(nsteps):
        y, nf, conv = advance(grid[k], y, grid[k + 1] - grid[k], 0)
        nfev += nf
        ok = ok and conv and bool(np.all(np.isfinite(y)))
    return {"ok": ok, "y": [float(v) for v in y], "nfev": int(nfev), "steps": nsteps}


def observables(y: list) -> dict:
    eta = YIELD_TO_ETA * Y_W0 * EPS_SCALE * y[1]
    dneff = (y[2] / 2.0) * (GS_SM_NU_DEC / G_LIGHT) ** (4.0 / 3.0)
    return {"eta_B": float(eta), "Delta_N_eff": float(dneff)}


def solve_history(gtab, gam, sin_delta, z0, fraction, *, n_gen=1, phi2_washout=False, scattering=True,
                  h_target=2.0e-3) -> dict:
    kin = Kinetics(gtab, gam, sin_delta, n_gen=n_gen, phi2_washout=phi2_washout, scattering=scattering)
    r1 = integrate_radau(kin, z0, fraction)
    r2 = integrate_lobatto(kin, z0, fraction, h_target=h_target)
    o1, o2 = observables(r1["y"]), observables(r2["y"])
    rel_eta = abs(o1["eta_B"] / o2["eta_B"] - 1.0) if o2["eta_B"] != 0.0 else float("inf")
    rel_neff = abs(o1["Delta_N_eff"] / o2["Delta_N_eff"] - 1.0) if o2["Delta_N_eff"] != 0.0 else float("inf")
    return {
        "z_initial": float(z0), "initial_doublet_fraction": float(fraction), "n_gen_nu": int(n_gen),
        "sin_delta": float(sin_delta),
        "radau_ln_z": {**o1, "ok": r1["ok"], "nfev": r1["nfev"]},
        "lobatto_iiic": {**o2, "ok": r2["ok"], "nfev": r2["nfev"], "steps": r2["steps"]},
        "rel_eta_between_integrators": float(rel_eta),
        "rel_neff_between_integrators": float(rel_neff),
        "solved": bool(r1["ok"] and r2["ok"] and rel_eta <= 1e-6 and rel_neff <= 1e-6),
    }


# =============================================================================================
# 4. nu_R decoupling and Delta N_eff
# =============================================================================================
def nu_r_rate_per_particle(temp: float, *, include_elastic: bool = True) -> dict:
    """Total nu_R-SM interaction rate per nu_R (MB) from Phi_1 and Phi_2 exchange.

    Contact limit (T << M): operators (y_nu y_u/M^2)(nubar l)(qbar u) give the nu_R-number-changing
    reaction density 15 G^2 T^8/pi^5 (G = y_nu y_u / M^2); (y_nu^2/M^2)(nubar l)(lbar nu) gives
    nu nubar -> l lbar (t-type, 1/2 x 2), nu l -> nu l (1/2 x 2) and nu lbar -> nu lbar (3/2 x 2):
    5 G_nn^2 T^8/pi^5 with G_nn = y_nu^2/M^2.  Rate per nu_R = gamma / n_nu^eq with n^eq = T^3/pi^2.
    On-shell piece: inverse decays nu_R lbar_a -> phi_a, gamma = 2 n_1^eq(M) Gamma_nu K1/K2,
    rate per nu_R = z^2 K1(z) Gamma_nu with Gamma_nu = y_nu^2 M/(16 pi) per component.
    Phi_1-Phi_2 interference is dropped (|G1/G2| ~ 2e-4).
    """
    n_eq = temp ** 3 / PI ** 2
    out = {"contact": 0.0, "inverse_decay": 0.0, "contact_Phi1": 0.0, "contact_Phi2": 0.0}
    for label, mass, ynu, yu in (("Phi1", M1, Y_NU1, Y_U1), ("Phi2", M2, Y_NU2, Y_U2)):
        g_nu = ynu * yu / mass ** 2
        g_nn = ynu * ynu / mass ** 2
        coef = 15.0 * g_nu ** 2 + (5.0 * g_nn ** 2 if include_elastic else 0.0)
        gam = coef * temp ** 8 / PI ** 5
        out["contact"] += gam / n_eq
        out["contact_" + label] = gam / n_eq
        z = mass / temp
        gamma_nu = ynu * ynu * mass / (16.0 * PI)
        out["inverse_decay"] += z * z * float(special.kve(1, z)) * math.exp(-z) * gamma_nu
    out["total"] = out["contact"] + out["inverse_decay"]
    return out


def hubble_rad(temp: float, *, include_nu_r: bool) -> float:
    g = gstar_exact(temp, include_nu_r=include_nu_r)["g_rho"]
    return math.sqrt(PI * PI * g / 90.0) * temp * temp / MP_RED


def decoupling_temperature(*, include_elastic: bool = True, include_nu_r_in_h: bool = True) -> float:
    def fn(lt: float) -> float:
        temp = math.exp(lt)
        return math.log(nu_r_rate_per_particle(temp, include_elastic=include_elastic)["total"]
                        / hubble_rad(temp, include_nu_r=include_nu_r_in_h))
    lo, hi = math.log(1.0e3), math.log(M1)
    return math.exp(optimize.brentq(fn, lo, hi, xtol=1e-12, rtol=1e-12))


def dneff_3gen_fd(temp: float | None) -> float:
    """Three thermalised Dirac nu_R decoupling at T: 3 (10.75 / g*_s,bath(T))^(4/3) (nu_R excluded)."""
    g_s = G_LIGHT if temp is None else gstar_exact(temp)["g_s"]
    return 3.0 * (GS_SM_NU_DEC / g_s) ** (4.0 / 3.0)


# =============================================================================================
# 5. Reheating-temperature source (automatic switch, recorded)
# =============================================================================================
def reheating_temperatures() -> dict:
    part = LANE / REHEAT_PART_REL
    r4 = {"T_coh_GeV": float(KIN_R4["T_coh_GeV"]), "T_frag_GeV": float(KIN_R4["T_frag_GeV"])}
    if not part.exists():
        return {**r4, "source": R4_REL + "/results/evidence.json kinetics (T_coh_GeV, T_frag_GeV)",
                "source_sha256": sha256_file(R4 / "results" / "evidence.json"), "from_reheat_part": False}
    data = json.loads(part.read_text())
    regs = data["diagnostics"]["regimes"]

    def pick(name: str) -> float:
        entry = regs[name]
        if isinstance(entry, (int, float)) and not isinstance(entry, bool):
            return float(entry)
        for key in ("T_reh_GeV", "T_reh", "T_eq_GeV"):
            if key in entry:
                return float(entry[key])
        raise KeyError(f"no T_reh field for regime {name} in {REHEAT_PART_REL}")

    return {"T_coh_GeV": pick("coupled_oscillating_condensate"), "T_frag_GeV": pick("incoherent_fragmented"),
            "source": LANE_REL + "/" + REHEAT_PART_REL + " diagnostics.regimes",
            "source_sha256": sha256_file(part), "from_reheat_part": True}


# =============================================================================================
# 6. Driver
# =============================================================================================
HISTORIES = (
    ("coherent_equilibrium_Phi1", "coh", 1.0),
    ("coherent_empty_Phi1", "coh", 0.0),
    ("fragmented_equilibrium_Phi1", "frag", 1.0),
    ("fragmented_empty_Phi1", "frag", 0.0),
)
GSTAR_FIELDS = (
    ("gstar_rho_coh", "coh", "g_rho"), ("gstar_s_coh", "coh", "g_s"),
    ("gstar_rho_frag", "frag", "g_rho"), ("gstar_s_frag", "frag", "g_s"),
    ("gstar_rho_at_MPhi1", "m1", "g_rho"), ("gstar_s_at_MPhi1", "m1", "g_s"),
)


def run_histories(gtab, gam, sin_delta, temps: dict, **kw) -> dict:
    zs = {"coh": M1 / temps["T_coh_GeV"], "frag": M1 / temps["T_frag_GeV"]}
    return {name: solve_history(gtab, gam, sin_delta, zs[h], fr, **kw) for name, h, fr in HISTORIES}


def r4_schema_block(res: dict, k_decay: float, dc: dict) -> dict:
    """One scenario block in R4's kinetics schema (slot 'Radau' <- this lane's scipy Radau in ln z,
    slot 'LSODA' <- this lane's Lobatto IIIC; the slot names are R4's schema keys)."""
    ra, lo = res["radau_ln_z"], res["lobatto_iiic"]
    return {
        "z_initial": res["z_initial"],
        "initial_doublet_fraction": res["initial_doublet_fraction"],
        "sin_delta": res["sin_delta"],
        "n_gen_nu": res["n_gen_nu"],
        "Radau": {"eta_B": ra["eta_B"], "Delta_N_eff": ra["Delta_N_eff"], "rhs_calls": ra["nfev"]},
        "LSODA": {"eta_B": lo["eta_B"], "Delta_N_eff": lo["Delta_N_eff"], "rhs_calls": lo["nfev"]},
        "k_decay": k_decay,
        "b_nu": dc["branch"],
        "epsilon_at_sin_delta": dc["epsilon"],
        "relative_eta_diff": abs(ra["eta_B"] - lo["eta_B"]) / ETA_TARGET,
        "relative_neff_diff": abs(ra["Delta_N_eff"] - lo["Delta_N_eff"]) / ra["Delta_N_eff"],
        "planck_sigma_offset_Radau": abs(ra["eta_B"] - ETA_TARGET) / ETA_SIGMA,
        "planck_sigma_offset_LSODA": abs(lo["eta_B"] - ETA_TARGET) / ETA_SIGMA,
    }


def flatten_edits(prefix: list, obj) -> list:
    out = []
    if isinstance(obj, dict):
        for k in sorted(obj):
            out.extend(flatten_edits(prefix + [k], obj[k]))
    else:
        out.append({"file": "results/evidence.json", "path": prefix, "value": obj})
    return out


def main() -> dict:
    temps = reheating_temperatures()
    temps_r4 = {"T_coh_GeV": float(KIN_R4["T_coh_GeV"]), "T_frag_GeV": float(KIN_R4["T_frag_GeV"])}
    gtab = GstarTable()
    gam = GammaTable()

    # ---- 1. four histories at the single audited phase ----
    hist = run_histories(gtab, gam, SIN_DELTA_AUDITED, temps)
    etas = {k: v["radau_ln_z"]["eta_B"] for k, v in hist.items()}
    solved = sum(1 for v in hist.values() if v["solved"])
    mean_eta = sum(etas.values()) / len(etas)
    sigma_off = max(abs(e - ETA_TARGET) / ETA_SIGMA for e in etas.values())
    spread = max(abs(e / mean_eta - 1.0) for e in etas.values())
    rel_err_eta = max(abs(etas[k] / float(KIN_R4[k]["Radau"]["eta_B"]) - 1.0) for k in etas)
    if temps["from_reheat_part"]:
        hist_r4t = run_histories(gtab, gam, SIN_DELTA_AUDITED, temps_r4)
    else:
        hist_r4t = hist
    rel_err_eta_r4t = max(abs(hist_r4t[k]["radau_ln_z"]["eta_B"] / float(KIN_R4[k]["Radau"]["eta_B"]) - 1.0)
                          for k in etas)
    rel_err_neff_1gen = max(abs(hist_r4t[k]["radau_ln_z"]["Delta_N_eff"] / float(KIN_R4[k]["Radau"]["Delta_N_eff"]) - 1.0)
                            for k in etas)

    # ---- 2. g* at R4's three benchmarks (like for like) ----
    t_bench_r4 = {"coh": temps_r4["T_coh_GeV"], "frag": temps_r4["T_frag_GeV"], "m1": M1}
    g_r4t = {k: gstar_exact(t) for k, t in t_bench_r4.items()}
    gstar_cmp = {}
    for field, key, comp in GSTAR_FIELDS:
        mine = g_r4t[key][comp]
        gstar_cmp[field] = {"this_lane": mine, "R4": float(KIN_R4[field]),
                            "rel_diff": abs(mine / float(KIN_R4[field]) - 1.0)}
    gstar_max_rel = max(v["rel_diff"] for v in gstar_cmp.values())

    # ---- 3. gauge relaxation at the equality points ----
    def gauge_at(t_coh: float, t_frag: float) -> dict:
        out = {}
        for tag, temp in (("coh", t_coh), ("frag", t_frag)):
            g = gstar_exact(temp)
            rad = relaxation_over_h(M1 / temp, M1, g["g_rho"])
            out[tag] = {"T_GeV": temp, "g_rho": g["g_rho"], "over_H_rad": rad, "over_H_total": rad / math.sqrt(2.0)}
        return out

    gauge_r4t = gauge_at(temps_r4["T_coh_GeV"], temps_r4["T_frag_GeV"])
    gauge_src = gauge_at(temps["T_coh_GeV"], temps["T_frag_GeV"]) if temps["from_reheat_part"] else gauge_r4t
    gauge_cmp = {
        "phi1_gauge_relaxation_over_H_rad_coh": gauge_r4t["coh"]["over_H_rad"],
        "phi1_gauge_relaxation_over_H_total_coh": gauge_r4t["coh"]["over_H_total"],
        "phi1_gauge_relaxation_over_H_rad_frag": gauge_r4t["frag"]["over_H_rad"],
        "phi1_gauge_relaxation_over_H_total_frag": gauge_r4t["frag"]["over_H_total"],
    }
    gauge_rel = {k: abs(v / float(KIN_R4[k]) - 1.0) for k, v in gauge_cmp.items()}
    gauge_min_total = min(gauge_src["coh"]["over_H_total"], gauge_src["frag"]["over_H_total"])
    # R4's own convention (g*_s in H) reproduced for attribution of the residual
    gauge_gs_convention = {}
    for tag, temp in (("coh", temps_r4["T_coh_GeV"]), ("frag", temps_r4["T_frag_GeV"])):
        g = gstar_exact(temp)
        gauge_gs_convention[tag] = relaxation_over_h(M1 / temp, M1, g["g_s"])

    # ---- 4. Delta N_eff and the nu_R decoupling temperature ----
    t_dec = decoupling_temperature()
    t_dec_variants = {
        "all_processes_nuR_in_H": t_dec,
        "all_processes_nuR_not_in_H": decoupling_temperature(include_nu_r_in_h=False),
        "number_changing_only_nuR_in_H": decoupling_temperature(include_elastic=False),
    }
    rate_at_dec = nu_r_rate_per_particle(t_dec)
    g_dec = gstar_exact(t_dec)
    neff_bench = {
        "T_coh_R4": dneff_3gen_fd(temps_r4["T_coh_GeV"]),
        "T_frag_R4": dneff_3gen_fd(temps_r4["T_frag_GeV"]),
        "T_coh_source": dneff_3gen_fd(temps["T_coh_GeV"]),
        "T_frag_source": dneff_3gen_fd(temps["T_frag_GeV"]),
        "M_Phi1": dneff_3gen_fd(M1),
        "T_dec_derived": dneff_3gen_fd(t_dec),
        "SM_plus_axion": dneff_3gen_fd(None),
    }
    neff_worst = max(neff_bench.values())
    neff_gated_r4 = float(KIN_R4["Delta_N_eff_3gen_full_FD_frag"])
    neff_rel_tfrag = abs(neff_bench["T_frag_R4"] / neff_gated_r4 - 1.0)
    neff_gated_over_phys = neff_gated_r4 / neff_bench["T_dec_derived"]
    neff_1gen_dec = neff_bench["T_dec_derived"] / 3.0
    n_eff_total = float(ANCHORS["Neff_SM"]) + neff_bench["T_dec_derived"]
    planck_mu, planck_sig = ANCHORS["planck2018_bao_Neff_68"]

    # ---- 5. F2: refit the single phase on coherent-equilibrium, apply to all four ----
    eta_ce = hist["coherent_equilibrium_Phi1"]["radau_ln_z"]["eta_B"]
    sin_f2 = SIN_DELTA_AUDITED * ETA_TARGET / eta_ce
    hist_f2 = run_histories(gtab, gam, sin_f2, temps)
    zs_src = {"coh": M1 / temps["T_coh_GeV"], "frag": M1 / temps["T_frag_GeV"]}
    hist3_f2 = {
        "coherent_equilibrium_Phi1": solve_history(gtab, gam, sin_f2, zs_src["coh"], 1.0, n_gen=3),
        "fragmented_equilibrium_Phi1": solve_history(gtab, gam, sin_f2, zs_src["frag"], 1.0, n_gen=3),
        "fragmented_empty_Phi1": solve_history(gtab, gam, sin_f2, zs_src["frag"], 0.0, n_gen=3),
    }
    dc_f2 = decay_constants(sin_f2)
    g_m1 = g_r4t["m1"]
    k_decay = dc_f2["width"] / (math.sqrt(PI * PI * g_m1["g_rho"] / 90.0) * M1 * M1 / MP_RED)
    blocks = {k: r4_schema_block(v, k_decay, dc_f2) for k, v in hist_f2.items()}
    blocks3 = {k: r4_schema_block(v, k_decay, dc_f2) for k, v in hist3_f2.items()}
    all8 = [blk[s]["eta_B"] for blk in blocks.values() for s in ("Radau", "LSODA")]
    g_src = {"coh": gstar_exact(temps["T_coh_GeV"]), "frag": gstar_exact(temps["T_frag_GeV"])}
    g_frag_src = g_src["frag"]
    phi2_frag = relaxation_over_h(M2 / temps["T_frag_GeV"], M2, g_frag_src["g_rho"])
    kin_vals = {
        "canonical_sin_delta": sin_f2,
        "T_coh_GeV": temps["T_coh_GeV"],
        "T_frag_GeV": temps["T_frag_GeV"],
        "z_coh": zs_src["coh"],
        "z_frag": zs_src["frag"],
        "gstar_rho_coh": g_src["coh"]["g_rho"],
        "gstar_s_coh": g_src["coh"]["g_s"],
        "gstar_rho_frag": g_src["frag"]["g_rho"],
        "gstar_s_frag": g_src["frag"]["g_s"],
        "gstar_rho_at_MPhi1": g_m1["g_rho"],
        "gstar_s_at_MPhi1": g_m1["g_s"],
        "max_4way_eta_rel_spread": (max(all8) - min(all8)) / ETA_TARGET,
        "max_4way_planck_sigma_offset": max(abs(e - ETA_TARGET) / ETA_SIGMA for e in all8),
        "phi1_gauge_relaxation_over_H_rad_coh": gauge_src["coh"]["over_H_rad"],
        "phi1_gauge_relaxation_over_H_total_coh": gauge_src["coh"]["over_H_total"],
        "phi1_gauge_relaxation_over_H_rad_frag": gauge_src["frag"]["over_H_rad"],
        "phi1_gauge_relaxation_over_H_total_frag": gauge_src["frag"]["over_H_total"],
        "phi1_gauge_relaxation_over_H_at_MPhi1": relaxation_over_h(1.0, M1, g_m1["g_rho"]),
        "phi2_gauge_relaxation_over_H_rad_frag": phi2_frag,
        "phi2_gauge_relaxation_over_H_total_frag": phi2_frag / math.sqrt(2.0),
        "Delta_N_eff_1gen_coh": max(blocks["coherent_equilibrium_Phi1"]["Radau"]["Delta_N_eff"],
                                    blocks["coherent_empty_Phi1"]["Radau"]["Delta_N_eff"]),
        "Delta_N_eff_1gen_frag": max(blocks["fragmented_equilibrium_Phi1"]["Radau"]["Delta_N_eff"],
                                     blocks["fragmented_empty_Phi1"]["Radau"]["Delta_N_eff"]),
        "Delta_N_eff_3gen_distributed_coh": blocks3["coherent_equilibrium_Phi1"]["Radau"]["Delta_N_eff"],
        "Delta_N_eff_3gen_distributed_frag": max(blocks3["fragmented_equilibrium_Phi1"]["Radau"]["Delta_N_eff"],
                                                 blocks3["fragmented_empty_Phi1"]["Radau"]["Delta_N_eff"]),
        # audited decoupling convention: decoupling at each benchmark temperature
        "Delta_N_eff_3gen_full_FD_coh": dneff_3gen_fd(temps["T_coh_GeV"]),
        "Delta_N_eff_3gen_full_FD_frag": dneff_3gen_fd(temps["T_frag_GeV"]),
        "Delta_N_eff_3gen_full_FD_MPhi1": dneff_3gen_fd(M1),
        "Delta_N_eff_3gen_full_FD_SM_axion": dneff_3gen_fd(None),
    }
    edits = []
    for k in sorted(kin_vals):
        edits.append({"file": "results/evidence.json", "path": ["kinetics", k], "value": kin_vals[k]})
    for name in sorted(blocks):
        edits.extend(flatten_edits(["kinetics", name], blocks[name]))
    for name in sorted(blocks3):
        edits.extend(flatten_edits(["kinetics", "scenarios_3gen_distributed", name], blocks3[name]))
    subs = {"schema": 1, "baseline": BASELINE, "set": "F2", "producer": PRODUCER, "edits": edits, "rehash": []}

    # ---- 6. diagnostics: physics variants the gated measurements do not use ----
    z_ce = zs_src["coh"]
    base_ce = hist["coherent_equilibrium_Phi1"]["radau_ln_z"]["eta_B"]
    kin_ce = Kinetics(gtab, gam, SIN_DELTA_AUDITED)
    var_phi2 = integrate_radau(Kinetics(gtab, gam, SIN_DELTA_AUDITED, phi2_washout=True), z_ce, 1.0)
    eta_phi2 = observables(var_phi2["y"])["eta_B"]
    var_phi2_frag = integrate_radau(Kinetics(gtab, gam, SIN_DELTA_AUDITED, phi2_washout=True), zs_src["frag"], 1.0)
    eta_phi2_frag = observables(var_phi2_frag["y"])["eta_B"]
    phi2_scan = {}
    for mult in (0.1, 0.25, 0.5, 2.0):
        run = integrate_radau(Kinetics(gtab, gam, SIN_DELTA_AUDITED, phi2_washout=True, phi2_scale=mult), z_ce, 1.0)
        e_m = observables(run["y"])["eta_B"]
        phi2_scan[f"x{mult}"] = {"eta_B": e_m, "sin_delta_needed": SIN_DELTA_AUDITED * ETA_TARGET / e_m}
    gam_sm = GammaTable(FINAL_STATES_SM)
    var_sm = integrate_radau(Kinetics(gtab, gam_sm, SIN_DELTA_AUDITED), z_ce, 1.0)
    eta_sm = observables(var_sm["y"])["eta_B"]
    var_noscat = integrate_radau(Kinetics(gtab, gam, SIN_DELTA_AUDITED, scattering=False), z_ce, 1.0)
    lin = LinearLogGamma()
    z_fe = zs_src["frag"]
    eta_lin = observables(integrate_radau(Kinetics(gtab, lin, SIN_DELTA_AUDITED), z_fe, 1.0)["y"])["eta_B"]
    eta_fe = hist["fragmented_equilibrium_Phi1"]["radau_ln_z"]["eta_B"]
    eta_noscat = observables(var_noscat["y"])["eta_B"]
    conv = integrate_lobatto(kin_ce, z_ce, 1.0, h_target=1.0e-3)
    eta_conv = observables(conv["y"])["eta_B"]
    dc_aud = decay_constants(SIN_DELTA_AUDITED)

    measurements = {
        "I_lepto_scenarios_solved": int(solved),
        "C_lepto_max_sigma_offset": float(sigma_off),
        "C_lepto_max_rel_spread": float(spread),
        "C_lepto_max_rel_err_eta": float(rel_err_eta),
        "C_gstar_max_rel_err": float(gstar_max_rel),
        "C_gauge_min_rate_over_H_total": float(gauge_min_total),
        "C_gauge_max_rel_err": float(max(gauge_rel.values())),
        "C_neff_3gen_worst_case": float(neff_worst),
        "C_neff_max_rel_err_tfrag": float(neff_rel_tfrag),
        "C_neff_gated_over_physical": float(neff_gated_over_phys),
    }
    diagnostics = {
        "independence": (
            "Every number in measurements is computed by this file from first principles; R4 supplies only "
            "model inputs (parameters.json, kinetics.phi1_state, rge.M_D, rge.M_Q) and the archived values "
            "that are compared. No R4 module is imported."
        ),
        "T_initial_source": temps["source"],
        "T_initial_source_sha256": temps["source_sha256"],
        "T_initial_from_reheat_part": temps["from_reheat_part"],
        "T_coh_GeV_used": temps["T_coh_GeV"],
        "T_frag_GeV_used": temps["T_frag_GeV"],
        "T_coh_GeV_R4": temps_r4["T_coh_GeV"],
        "T_frag_GeV_R4": temps_r4["T_frag_GeV"],
        "readings": {
            "I_lepto_scenarios_solved": "a history counts when scipy Radau (ln z) and the Lobatto IIIC integrator "
                                        "both finish and agree to 1e-6 relative on BOTH eta_B and Delta_N_eff",
            "C_lepto": "eta_B per history from the scipy Radau (ln z) integrator at sin(delta) = "
                       "0.46894565554521855 with z_initial = M_Phi1 / T_initial from the recorded source; "
                       "C_lepto_max_rel_err_eta compares with R4's archived Radau eta_B of the same history",
            "C_gstar_max_rel_err": "this lane's exact g* at R4's T_coh, T_frag and M_Phi1 versus R4's six fields",
            "C_gauge": "rate = 4 gamma_A / n_eq (linearised Phi Phibar pair relaxation, R4's quantity) over "
                       "H_rad = sqrt(pi^2 g*_rho/90) T^2/M_P; H_total = sqrt(2) H_rad at radiation-singlet equality; "
                       "max_rel_err at R4's temperatures, min over H_total at the recorded source temperatures",
            "C_neff": "3 (10.75/g*_s,bath(T))^(4/3) with nu_R excluded from the bath (R4's convention); worst case "
                      "over R4's and the source's T_coh and T_frag, M_Phi1, the derived T_dec and the asymptotic "
                      "SM + axion bath",
        },
        "lepto_histories_audited_phase": hist,
        "lepto_mean_eta": mean_eta,
        "lepto_like_for_like_R4_temperatures": {
            "max_rel_err_eta_vs_R4": rel_err_eta_r4t,
            "max_rel_err_1gen_Delta_N_eff_vs_R4": rel_err_neff_1gen,
        },
        "decay_constants_audited_phase": {
            **dc_aud, "R4_epsilon_at_sin_delta": float(KIN_R4["coherent_equilibrium_Phi1"]["epsilon_at_sin_delta"]),
            "R4_b_nu": float(KIN_R4["coherent_equilibrium_Phi1"]["b_nu"]),
            "k_decay_this_lane": k_decay, "R4_k_decay": float(KIN_R4["coherent_equilibrium_Phi1"]["k_decay"]),
        },
        "lobatto_step_halving_check": {
            "eta_h_2e-3": hist["coherent_equilibrium_Phi1"]["lobatto_iiic"]["eta_B"],
            "eta_h_1e-3": eta_conv,
            "rel_diff": abs(eta_conv / hist["coherent_equilibrium_Phi1"]["lobatto_iiic"]["eta_B"] - 1.0),
        },
        "gstar_comparison_R4_temperatures": gstar_cmp,
        "gstar_at_source_temperatures": {k: g_src[k] for k in g_src},
        "gauge_rates_R4_temperatures": gauge_r4t,
        "gauge_rates_source_temperatures": gauge_src,
        "gauge_rel_err_per_field": gauge_rel,
        "gauge_rates_with_R4_gstar_s_in_H": {
            "coh_over_H_rad": gauge_gs_convention["coh"], "frag_over_H_rad": gauge_gs_convention["frag"],
            "rel_vs_R4_coh": abs(gauge_gs_convention["coh"] / float(KIN_R4["phi1_gauge_relaxation_over_H_rad_coh"]) - 1.0),
            "rel_vs_R4_frag": abs(gauge_gs_convention["frag"] / float(KIN_R4["phi1_gauge_relaxation_over_H_rad_frag"]) - 1.0),
            "note": "R4 evaluates H with g*_s instead of g*_rho (reference/boltzmann.py _hubble_M1 called with "
                    "g_s in kinetic.py lines 255-266); the residual of C_gauge_max_rel_err is that convention",
        },
        "nu_R_decoupling": {
            "T_dec_GeV": t_dec,
            "T_dec_variants_GeV": t_dec_variants,
            "z_Phi2_at_T_dec": M2 / t_dec,
            "z_Phi1_at_T_dec": M1 / t_dec,
            "rates_per_nuR_at_T_dec_GeV": rate_at_dec,
            "contact_validity_9T2_over_MPhi2_sq": 9.0 * t_dec ** 2 / M2 ** 2,
            "gstar_at_T_dec": g_dec,
            "Delta_N_eff_1gen_full_FD_at_T_dec": neff_1gen_dec,
            "note": "Phi_2 exchange (y_nu2 = y_u2 = 0.1) dominates; nu_R stay coupled far below M_Phi1, so the "
                    "physical decoupling bath is essentially SM + axion (+ a Boltzmann tail of S)",
        },
        "Delta_N_eff_3gen_full_FD_benchmarks": neff_bench,
        "Delta_N_eff_R4_gated_frag": neff_gated_r4,
        "planck2018_bao_comparison": {
            "reference": ANCHORS["reference"],
            "N_eff_with_physical_Delta": n_eff_total,
            "pull_sigma_vs_2p99_pm_0p17": (n_eff_total - planck_mu) / planck_sig,
            "below_95_upper_Delta_0p28": bool(neff_bench["T_dec_derived"] < float(ANCHORS["Delta_Neff_95_upper"])),
        },
        "model_variants_eta_coherent_equilibrium_audited_phase": {
            "baseline_eta_B": base_ce,
            "with_Phi2_inverse_decay_and_contact_washout": eta_phi2,
            "with_Phi2_washout_fragmented_equilibrium": eta_phi2_frag,
            "sin_delta_needed_with_Phi2_washout": SIN_DELTA_AUDITED * ETA_TARGET / eta_phi2,
            "Phi2_washout_coefficient_scan": phi2_scan,
            "SM_only_annihilation_final_states": eta_sm,
            "rel_shift_SM_only_final_states": eta_sm / base_ce - 1.0,
            "without_Phi1_contact_scattering": eta_noscat,
            "rel_shift_without_scattering": eta_noscat / base_ce - 1.0,
            "attribution_of_offset_vs_R4": {
                "history": "fragmented_equilibrium_Phi1",
                "eta_B_exact_gamma": eta_fe,
                "eta_B_with_linear_loglog_500pt_gamma": eta_lin,
                "rel_vs_R4_exact_gamma": eta_fe / float(KIN_R4["fragmented_equilibrium_Phi1"]["Radau"]["eta_B"]) - 1.0,
                "rel_vs_R4_linear_loglog_gamma": eta_lin / float(KIN_R4["fragmented_equilibrium_Phi1"]["Radau"]["eta_B"]) - 1.0,
                "note": "this lane's own gamma_A values interpolated linearly in (ln z, ln gamma) on 500 geometric "
                        "nodes over [0.005, 60] with z clamped below 0.005 (R4's interpolation scheme, "
                        "reference/boltzmann.py annihilation_table); the residual offset vs R4 is that interpolation",
            },
            "note": (
                "Diagnostics only. R4's washout contains only Phi_1 inverse decays and Phi_1-mediated 2<->2, "
                "but Phi_2 couples the same L and nu_R with y_nu2 = 0.1 (needed for the CP asymmetry), so Phi_2 "
                "inverse decays and Phi_2-mediated L <-> nu_R conversion also wash out Delta L = -Delta nu_R. "
                "R4 also treats the vector-like Q and D (M_Q = 2.75e9 GeV, M_D = 2.29e8 GeV > M_Phi1) as massless "
                "annihilation final states."
            ),
        },
        "F2": {
            "sin_delta_refit": sin_f2,
            "refit_rule": "sin(delta) scaled so the coherent-equilibrium Radau (ln z) eta_B = 6.12e-10; eta_B is "
                          "linear in sin(delta) in this system; all four histories then re-solved at that phase",
            "histories": hist_f2,
            "histories_3gen_distributed": hist3_f2,
            "slot_mapping": "R4 schema slot Radau <- scipy Radau in ln z; slot LSODA <- Lobatto IIIC (this file)",
            "phi1_state_edited": False,
        },
        "constants": {
            "M_P_reduced_GeV": MP_RED, "g_light": G_LIGHT, "Y_W0": Y_W0, "yield_to_eta": YIELD_TO_ETA,
            "M_D_GeV": M_D, "M_Q_GeV": M_Q, "M_PQ_radial_GeV": M_PQ_RADIAL,
        },
    }
    part = {"schema": 1, "baseline": BASELINE, "producer": PRODUCER, "measurements": measurements,
            "diagnostics": diagnostics}
    return {"part": part, "subs": subs}


def write_outputs(result: dict) -> None:
    OUT_PART.parent.mkdir(parents=True, exist_ok=True)
    OUT_PART.write_text(canonical_json(result["part"]))
    OUT_SUBS.write_text(canonical_json(result["subs"]))


if __name__ == "__main__":
    res = main()
    write_outputs(res)
    for key, val in sorted(res["part"]["measurements"].items()):
        print(f"{key} = {val!r}")
