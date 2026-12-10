"""Probe D of the W51-XUNIFIED-DESERT-COSMO-R4 audit: independent seven-channel Wilson recomputation.

Scope: finite-IR EFT positivity of one-loop heavy-field threshold shifts, scored with the pinned AMD-01
gate exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py.  Nothing here claims or refutes
nonperturbative four-dimensional quantum-gravity consistency.

Independence ledger (what is derived here and what is taken from the audited lane R4):
  * derived here: Euler-Heisenberg a1, a2 from Bernoulli series of the proper-time kernels; the a1 +/- a2
    helicity structure and the factor 8 of the g_2/f_2 map from explicit four-photon amplitudes; the
    vacuum-polarisation s^2 moment for c_4psi by two routes (Feynman parameter and spectral moment) and the
    factor 2 of the chiral current; tree-level kernels for h gamma -> X Xbar (own QED amplitudes times the
    gravity factor) and for h t -> S t, h t -> H Psi (own graviton Feynman rules with a Ward check);
    the heavy-field content, charges, multiplicities and signed degrees of freedom; the top-probe Yukawa
    channel counting; the H-S mixing angle, the PQ radial mass, alpha_EM from g1 and g2; rung assembly;
  * literature constants (not rederived): the R F F coefficient beta (Drummond-Hathrell for Dirac,
    Bastianelli-Davila-Schubert for a complex scalar) and the per-signed-dof gravitational g_3 constant
    1/(8! pi^2); the overall normalisation of the c_R2F2 and c_hpsi moments (the crossing-averaged gate
    convention, one constant per channel, fixed on the complex scalar and on the heavy scalar);
  * R4 inputs (object under test): running g1, g2, yt, d12, yQ from R4's flow at each threshold, the
    archived central point (M_D, M_Q, M_U), parameters.json, R4's rung-anchor convention for the UV
    boundary and its archived payloads, matching and controls (compared, never reused);
  * pinned instrument: the AMD-01 gate, called exactly as R4 calls it.
"""
from __future__ import annotations

import hashlib
import importlib.util
import itertools
import json
import math
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

LANE = Path(__file__).resolve().parent
REPO = LANE.parents[1]
R4_REL = "exploratory/wave51_unified_desert_cosmo_r4"
R4 = REPO / R4_REL
AMD_REL = "exploratory/wave43_w26_1r2_uv_gate_patch"
AMD = REPO / AMD_REL
W47_REL = "exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/results/eft.json"
W49_REL = "exploratory/wave49_cinf_eikonal_3pm_bridge/results/eft.json"
BASELINE = "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
PRODUCER = "eft_audit.py"
PARTS = LANE / "results" / "parts"

GATE = json.loads((LANE / "design_gate.json").read_text())
PIN = GATE["audited_pins"]["amd01_gate"]
RUNGS = list(GATE["rungs"])
CHANNELS = list(GATE["wilson_channels"])
BASES = ["W49-CINF", "W47-mech_b_r2"]
UNITS = ["dimensionless_M", "physical_GeV"]
COEFF_KEYS = CHANNELS + ["c_hh", "c_R2"]
FIELD_ORDER = ["S", "Phi1", "D", "Phi2", "Q", "PQ_radial"]
NATIVE_TO_STATUS = {"REJECT_SINGLE_CHANNEL": "EXCLUDED", "REJECT_COUPLED_SDP": "EXCLUDED",
                    "FAIL_CLOSED_INVALID": "INVALID", "ADMISSIBLE": "ADMISSIBLE"}

MP = Fr(2435360000000000000)  # reduced Planck mass, the gate default 2.43536e18 GeV
V_EW = Fr("246.22")
PI = Fr("3.14159265358979323846264338327950288419716939937510582097494")
Q_TOP = Fr(2, 3)
SUB_S_SCALE = Fr(50000000)


# ---------------------------------------------------------------------------------------------
# small exact helpers
# ---------------------------------------------------------------------------------------------
def dec37(q: Fr) -> str:
    """37-significant-digit decimal text of an exact rational (the gate parses it exactly)."""
    if q == 0:
        return "0"
    with localcontext() as ctx:
        ctx.prec = 37
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def ffloat(x: float) -> Fr:
    """Shortest round-trip decimal of a float, as an exact rational."""
    return Fr(repr(float(x)))


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(obj) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def r12(obj):
    """Round quadrature-derived floats to 12 significant digits so replays stay byte-identical."""
    if isinstance(obj, float):
        return float(f"{obj:.12g}")
    if isinstance(obj, dict):
        return {k: r12(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [r12(v) for v in obj]
    return obj


# ---------------------------------------------------------------------------------------------
# 1. Euler-Heisenberg from Bernoulli series of the proper-time kernels
# ---------------------------------------------------------------------------------------------
def bernoulli(n: int) -> list[Fr]:
    """B_0..B_n by the Akiyama-Tanigawa algorithm (B_1 = +1/2; only even indices are used)."""
    out, a = [], [Fr(0)] * (n + 1)
    for m in range(n + 1):
        a[m] = Fr(1, m + 1)
        for j in range(m, 0, -1):
            a[j - 1] = j * (a[j - 1] - a[j])
        out.append(a[0])
    return out


def kernel_series(order: int = 3) -> dict[str, list[Fr]]:
    """Taylor coefficients in t^(2k) of x coth x, y cot y, x/sinh x, y/sin y."""
    b = bernoulli(2 * order)
    fac = math.factorial
    return {
        "xcothx": [Fr(4 ** k) * b[2 * k] / fac(2 * k) for k in range(order)],
        "ycoty": [(-1) ** k * Fr(4 ** k) * b[2 * k] / fac(2 * k) for k in range(order)],
        "x_over_sinhx": [-(Fr(4 ** k) - 2) * b[2 * k] / fac(2 * k) for k in range(order)],
        "y_over_siny": [(-1) ** (k + 1) * (Fr(4 ** k) - 2) * b[2 * k] / fac(2 * k) for k in range(order)],
    }


def euler_heisenberg() -> dict[str, dict[str, Fr]]:
    """a1 (F_mn F^mn)^2 + a2 (F_mn Ftilde^mn)^2 in units alpha^2/m^4 per unit N_c Q^4.

    One-loop constant-field actions (Heaviside-Lorentz):
      Dirac:          -(1/8 pi^2) int ds s^-3 e^{-m^2 s} [x coth x * y cot y - ...],
      complex scalar: +(1/16 pi^2) int ds s^-3 e^{-m^2 s} [(x/sinh x)(y/sin y) - ...],
    x = e s a, y = e s b, a^2 - b^2 = B^2 - E^2 = F_mn F^mn / 2, a b = E.B = -F Ftilde / 4.
    The quartic term c40 x^4 + c22 x^2 y^2 + c04 y^4 with c40 = c04 = c equals
    c (a^2-b^2)^2 + (c22 + 2c)(ab)^2 times (es)^4; int ds s e^{-m^2 s} = 1/m^4 and e^4 = 16 pi^2 alpha^2.
    """
    ser = kernel_series()
    out = {}
    for spin, (p, q, pref) in {"dirac": (ser["xcothx"], ser["ycoty"], Fr(-2)),
                               "complex_scalar": (ser["x_over_sinhx"], ser["y_over_siny"], Fr(1))}.items():
        c40, c04, c22 = p[2], q[2], p[1] * q[1]
        if c40 != c04:
            raise ArithmeticError("proper-time quartic is not symmetric")
        a1 = pref * c40 / 4
        a2 = pref * (c22 + 2 * c40) / 16
        out[spin] = {"a1": a1, "a2": a2, "g_2": 8 * (a1 + a2), "f_2": 8 * (a1 - a2)}
    return out


# ---------------------------------------------------------------------------------------------
# numerical Lorentz / Dirac algebra (metric diag(1,-1,-1,-1), Weyl representation)
# ---------------------------------------------------------------------------------------------
ETA = np.array([1.0, -1.0, -1.0, -1.0])
_S = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex),
      np.array([[1, 0], [0, -1]], complex)]
_I2, _Z2 = np.eye(2, dtype=complex), np.zeros((2, 2), complex)
GAM = np.array([np.block([[_Z2, _I2], [_I2, _Z2]])] +
               [np.block([[_Z2, s], [-s, _Z2]]) for s in _S])  # gamma^mu, upper index
G5 = np.diag([-1, -1, 1, 1]).astype(complex)
PL = (np.eye(4) - G5) / 2
PR = (np.eye(4) + G5) / 2
ONE4 = np.eye(4, dtype=complex)


def mdot(a, b):
    """Minkowski product along the last axis (no complex conjugation)."""
    return np.einsum("...m,m,...m->...", a, ETA, b)


def slash(p):
    return np.einsum("...m,m,mij->...ij", p, ETA, GAM)


def bar(m):
    return GAM[0] @ np.conj(np.swapaxes(m, -1, -2)) @ GAM[0]


def btr(m):
    return np.einsum("...ii->...", m)


def helicity_vector(theta: float, phi: float, lam: int) -> np.ndarray:
    """Polarisation vector of helicity lam for a massless momentum along (theta, phi), up to a phase."""
    et = np.array([math.cos(theta) * math.cos(phi), math.cos(theta) * math.sin(phi), -math.sin(theta)])
    ep = np.array([-math.sin(phi), math.cos(phi), 0.0])
    v = -lam * (et + 1j * lam * ep) / math.sqrt(2.0)
    return np.concatenate([[0.0], v]).astype(complex)


def _levi():
    eps = np.zeros((4, 4, 4, 4))
    for perm in itertools.permutations(range(4)):
        inversions = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        eps[perm] = -1.0 if inversions % 2 else 1.0
    return eps


LEVI = _levi()


def eh_helicity_map_check() -> dict:
    """Four-photon contact amplitudes of a1 (F.F)^2 + a2 (F.Ftilde)^2 with explicit polarisations.

    Physical (1+ 2+ -> 3+ 4+) is the all-incoming MHV configuration, |M| = |c_MHV| s^2;
    physical (1+ 2+ -> 3- 4-) is all-incoming all-plus, |M| = |c_AP| (s^2 + t^2 + u^2).
    Returns c_MHV / (a1 + a2) and c_AP / (a1 - a2) at two scattering angles.
    """
    def fs(k, e, incoming):
        sgn = -1j if incoming else 1j
        e = e if incoming else np.conj(e)
        kl, el = k * ETA, e * ETA
        return sgn * (np.outer(kl, el) - np.outer(el, kl))  # lower indices F_mn

    def contract(f1, f2):
        return np.einsum("mn,mn,m,n->", f1, f2, ETA, ETA)

    def dual(f):  # Ftilde^{mn} = (1/2) eps^{mnrs} F_rs, returned with lower indices
        up = 0.5 * np.einsum("mnrs,rs->mn", LEVI, f)
        return up * ETA[:, None] * ETA[None, :]

    def amp(a1, a2, theta, outs):
        e = 0.5
        k = [np.array([e, 0, 0, e]), np.array([e, 0, 0, -e]),
             np.array([e, e * math.sin(theta), 0, e * math.cos(theta)]),
             np.array([e, -e * math.sin(theta), 0, -e * math.cos(theta)])]
        pol = [helicity_vector(0.0, 0.0, 1), helicity_vector(math.pi, 0.0, 1),
               helicity_vector(theta, 0.0, outs[0]), helicity_vector(math.pi - theta, math.pi, outs[1])]
        f = [fs(k[i], pol[i], i < 2) for i in range(4)]
        ft = [dual(x) for x in f]
        pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
        m = sum(8 * a1 * contract(f[i], f[j]) * contract(f[k_], f[l]) +
                8 * a2 * contract(f[i], ft[j]) * contract(f[k_], ft[l]) for (i, j), (k_, l) in pairs)
        return float(abs(m))

    out = []
    for theta in (0.7, 1.9):
        s, t, u = 1.0, -0.5 * (1 - math.cos(theta)), -0.5 * (1 + math.cos(theta))
        n_ap = s * s + t * t + u * u
        row = {"theta": theta}
        for tag, (a1, a2) in {"a1_only": (1.0, 0.0), "a2_only": (0.0, 1.0)}.items():
            row[tag] = {"mhv_over_s2": amp(a1, a2, theta, (1, 1)) / s ** 2,
                        "allplus_over_s2t2u2": amp(a1, a2, theta, (-1, -1)) / n_ap}
        row["c_MHV_per_unit_a1_plus_a2"] = amp(0.5, 0.5, theta, (1, 1)) / s ** 2
        row["c_AP_per_unit_a1_minus_a2"] = amp(0.5, -0.5, theta, (-1, -1)) / n_ap
        row["mhv_when_a1_plus_a2_is_zero"] = amp(0.5, -0.5, theta, (1, 1)) / s ** 2
        row["allplus_when_a1_minus_a2_is_zero"] = amp(0.5, 0.5, theta, (-1, -1)) / n_ap
        out.append(row)
    return {"rows": out,
            "reading": "c_MHV = 8 (a1 + a2) and c_AP = 8 |a1 - a2| with unit polarisations and |<ij>|^2 = |s_ij|, "
                       "so the map g_2 = 8 (a1 + a2) (helicity-preserving, positive) and f_2 = 8 (a1 - a2) holds"}


# ---------------------------------------------------------------------------------------------
# 2. c_4psi: vacuum polarisation s^2 moment and the chiral current factor
# ---------------------------------------------------------------------------------------------
def poly_int01(coeffs: list[Fr]) -> Fr:
    return sum((c / (i + 1) for i, c in enumerate(coeffs)), Fr(0))


def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += Fr(x) * Fr(y)
    return out


def vacuum_polarisation() -> dict[str, dict[str, Fr]]:
    """s^2 coefficient Pi_2 of the subtracted photon self-energy, in units alpha/(pi m^4) per unit N_c Q^2.

    Route F (Feynman parameter): Dirac (2 alpha/pi) int x(1-x) [-log(1 - x(1-x) s/m^2)] gives
    (alpha/pi) int x^3(1-x)^3 at s^2; complex scalar (alpha/4pi) int (1-2x)^2 [-log(...)] gives
    (alpha/8pi) int (1-2x)^2 x^2(1-x)^2.
    Route D (dispersion): Pi_2 = (1/pi) int ds Im Pi(s)/s^3 with Im Pi = (alpha/3) R(beta),
    R_Dirac = beta(3-beta^2)/2, R_scalar = beta^3/4, s = 4m^2/(1-beta^2):
    Pi_2 = (alpha/(24 pi m^4)) int_0^1 R(beta) beta (1-beta^2) dbeta.
    c_4psi = 2 e^2 Q_t^2 Pi_2 (forward helicity amplitude; |J.J*| = 2 s for the chiral current),
    i.e. 8 pi Pi_2 per unit alpha^2 Q_t^2 N_c Q^2 / m^4.
    """
    x1 = [Fr(0), Fr(1), Fr(-1)]  # x(1-x)
    x3 = pmul(pmul(x1, x1), x1)
    one_m_2x_sq = [Fr(1), Fr(-4), Fr(4)]
    f_dirac = poly_int01(x3)
    f_scalar = poly_int01(pmul(one_m_2x_sq, pmul(x1, x1))) / 8
    # dispersion route, polynomials in beta
    b_1mb2 = [Fr(0), Fr(1), Fr(0), Fr(-1)]  # beta (1 - beta^2)
    r_dirac = [Fr(0), Fr(3, 2), Fr(0), Fr(-1, 2)]
    r_scalar = [Fr(0), Fr(0), Fr(0), Fr(1, 4)]
    d_dirac = poly_int01(pmul(r_dirac, b_1mb2)) / 24
    d_scalar = poly_int01(pmul(r_scalar, b_1mb2)) / 24
    out = {}
    for spin, (f, d) in {"dirac": (f_dirac, d_dirac), "complex_scalar": (f_scalar, d_scalar)}.items():
        if f != d:
            raise ArithmeticError(f"vacuum polarisation routes disagree for {spin}: {f} vs {d}")
        out[spin] = {"Pi2_alpha_over_pi": f, "c_4psi": 8 * f}
    return out


def chiral_current_factor() -> float:
    """|sum_spins J.J*| / s for J^mu = vbar(p2) gamma^mu P_L u(p1), massless, s = 2 p1.p2."""
    p1 = np.array([0.5, 0.0, 0.0, 0.5])
    p2 = np.array([0.5, 0.0, 0.0, -0.5])
    val = 0.0 + 0.0j
    for mu in range(4):
        val += ETA[mu] * btr(slash(p2) @ GAM[mu] @ PL @ slash(p1) @ PR @ GAM[mu])
    return float(abs(val) / (2 * mdot(p1, p2)))


# ---------------------------------------------------------------------------------------------
# 3. tree-level kernels for the mixed graviton channels
# ---------------------------------------------------------------------------------------------
def gl(n: int, a: float, b: float):
    z, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * z + 0.5 * (b + a), 0.5 * (b - a) * w


def hgamma_kernels(b, c, spin: str):
    """|gravity factor|^2 x sum_spins |M_QED(gamma+ gamma_lam -> X Xbar)|^2 at s = 1, e = 1.

    Gravity factor G = [(e1.p3)(k1.p4) - (e1.p4)(k1.p3)] / (k1.k2) (tree-level factorisation of the
    graviton-photon amplitude into a QED amplitude for minimally coupled spin 0 and 1/2).
    Returns (K_J3, K_J1): photon 2 helicity opposite / equal to photon 1 in QED language,
    i.e. J_z = 3 and 1 for the graviton (h++) - photon system.
    """
    b, c = np.broadcast_arrays(np.asarray(b, float), np.asarray(c, float))
    n = b.size
    b, c = b.ravel(), c.ravel()
    e = 0.5
    sn = np.sqrt(np.clip(1 - c * c, 0, None))
    m2 = e * e * (1 - b * b)
    k1 = np.tile([e, 0, 0, e], (n, 1)).astype(complex)
    k2 = np.tile([e, 0, 0, -e], (n, 1)).astype(complex)
    p3 = np.stack([np.full(n, e), e * b * sn, np.zeros(n), e * b * c], -1).astype(complex)
    p4 = np.stack([np.full(n, e), -e * b * sn, np.zeros(n), -e * b * c], -1).astype(complex)
    e1 = np.tile(helicity_vector(0.0, 0.0, 1), (n, 1))
    g = (mdot(e1, p3) * mdot(k1, p4) - mdot(e1, p4) * mdot(k1, p3)) / mdot(k1, k2)
    out = []
    for lam in (-1, 1):  # photon 2 along -z: helicity -1 gives J_z = 3, +1 gives J_z = 1
        e2 = np.tile(helicity_vector(math.pi, 0.0, lam), (n, 1))
        if spin == "complex_scalar":
            amp = 2 * (mdot(e1, e2) - mdot(e1, p3) * mdot(e2, p4) / mdot(k1, p3)
                       - mdot(e2, p3) * mdot(e1, p4) / mdot(k2, p3))
            qed = np.abs(amp) ** 2
        else:
            m = np.sqrt(m2)[:, None, None] * ONE4
            t_den = (mdot(p3 - k1, p3 - k1) - m2)[:, None, None]
            u_den = (mdot(p3 - k2, p3 - k2) - m2)[:, None, None]
            gam = (slash(e1) @ (slash(p3 - k1) + m) @ slash(e2) / t_den
                   + slash(e2) @ (slash(p3 - k2) + m) @ slash(e1) / u_den)
            qed = btr((slash(p3) + m) @ gam @ (slash(p4) - m) @ bar(gam)).real
        out.append((np.abs(g) ** 2 * qed).reshape(-1))
    return out[0], out[1]


def qed_gauge_residual() -> float:
    """Ward check of the QED pieces: replacing e1 by k1 must give zero."""
    e = 0.5
    b, c = 0.6, 0.3
    sn = math.sqrt(1 - c * c)
    m2 = e * e * (1 - b * b)
    k1, k2 = np.array([e, 0, 0, e], complex), np.array([e, 0, 0, -e], complex)
    p3 = np.array([e, e * b * sn, 0, e * b * c], complex)
    p4 = np.array([e, -e * b * sn, 0, -e * b * c], complex)
    e2 = helicity_vector(math.pi, 0.0, 1)
    sc = 2 * (mdot(k1, e2) - mdot(k1, p3) * mdot(e2, p4) / mdot(k1, p3) - mdot(e2, p3) * mdot(k1, p4) / mdot(k2, p3))
    m = math.sqrt(m2) * ONE4
    gam = (slash(k1) @ (slash(p3 - k1) + m) @ slash(e2) / (mdot(p3 - k1, p3 - k1) - m2)
           + slash(e2) @ (slash(p3 - k2) + m) @ slash(k1) / (mdot(p3 - k2, p3 - k2) - m2))
    di = btr((slash(p3) + m) @ gam @ (slash(p4) - m) @ bar(gam)).real
    return float(max(abs(sc), abs(di)))


def htop_kernels(x, c, process: str, chir: str, ward: bool = False):
    """sum_spins |M|^2 / (kappa^2 y^2 s) at s = 1 for h(++) t -> S t ('scalar') or h t -> H Psi ('vl').

    Own Feynman rules (traceless graviton polarisation E_mn = sym(a, b); kappa = y = 1):
      h-fermion-fermion: -(i/4) E_mn gamma^m (p + p')^n,   h-scalar-scalar: -i E_mn p^m p'^n,
      Yukawa: -i P_chir (P_chir projects the incoming top chirality), traceless E kills every contact.
    'scalar': heavy scalar S (mass^2 = x) outgoing at p3, massless top outgoing at p4.
    'vl': massless scalar H outgoing at p3, heavy Dirac Psi (mass^2 = x) outgoing at p4.
    c is the cosine of the heavy particle's angle to the graviton.  ward=True replaces E by
    sym(k1, zeta) with zeta.k1 = 0 and returns the summed |M|^2 (must vanish).
    """
    x, c = np.broadcast_arrays(np.asarray(x, float), np.asarray(c, float))
    n = x.size
    x, c = x.ravel(), c.ravel()
    e = 0.5
    sn = np.sqrt(np.clip(1 - c * c, 0, None))
    ph = (1 - x) / 2  # heavy momentum magnitude at s = 1
    eh = (1 + x) / 2
    heavy = np.stack([eh, ph * sn, np.zeros(n), ph * c], -1).astype(complex)
    light = np.stack([ph, -ph * sn, np.zeros(n), -ph * c], -1).astype(complex)
    k1 = np.tile([e, 0, 0, e], (n, 1)).astype(complex)
    k2 = np.tile([e, 0, 0, -e], (n, 1)).astype(complex)
    if ward:
        a = k1
        bvec = np.tile(np.array([0.3, 1.1, -0.7, 0.3], complex), (n, 1))  # zeta.k1 = 0
    else:
        a = bvec = np.tile(helicity_vector(0.0, 0.0, 1), (n, 1))
    proj = PL if chir == "L" else PR
    msq = x[:, None, None]

    def v_f(p, q):  # fermion graviton vertex, E = (a b + b a)/2
        tot = p + q
        return (-0.125j) * (slash(a) * mdot(bvec, tot)[:, None, None] + slash(bvec) * mdot(a, tot)[:, None, None])

    def v_s(p, q):
        return (-0.5j) * (mdot(a, p) * mdot(bvec, q) + mdot(bvec, p) * mdot(a, q))

    yuk = -1j * proj
    if process == "scalar":
        p3, p4 = heavy, light
        qs = k1 + k2
        ms = yuk @ (1j * slash(qs) / mdot(qs, qs)[:, None, None]) @ v_f(k2, qs)
        qu = k2 - p3
        mu = v_f(qu, p4) @ (1j * slash(qu) / mdot(qu, qu)[:, None, None]) @ yuk
        qt = k2 - p4
        mt = yuk * (1j / (mdot(qt, qt) - x))[:, None, None] * v_s(qt, p3)[:, None, None]
        spin_out = slash(p4)
    else:
        p3, p4 = light, heavy
        qs = k1 + k2
        ms = yuk @ (1j * slash(qs) / mdot(qs, qs)[:, None, None]) @ v_f(k2, qs)
        qu = k2 - p3
        mu = v_f(qu, p4) @ (1j * (slash(qu) + np.sqrt(msq) * ONE4) / (mdot(qu, qu)[:, None, None] - msq)) @ yuk
        qt = k2 - p4
        mt = yuk * (1j / mdot(qt, qt))[:, None, None] * v_s(qt, p3)[:, None, None]
        spin_out = slash(p4) + np.sqrt(msq) * ONE4
    gam = ms + mu + mt
    val = btr(spin_out @ gam @ slash(k2) @ bar(gam)).real
    return val.reshape(-1)


def r4_stated_kernels(u, c, family: str):
    """R4's printed closed forms (object under test, R4/eft.py verify_exact_ward_and_moments), compared only."""
    if family in ("complex_scalar", "dirac"):
        b = u
        den = (1 - b * b * c * c) ** 2
        if family == "complex_scalar":
            return 0.5 * b ** 6 * (1 - c * c) ** 3 / den, 0.5 * b * b * (1 - b * b) ** 2 * (1 - c * c) / den
        return (b ** 4 * (1 - c * c) ** 2 * (2 - b * b + b * b * c * c) / den,
                b * b * (1 - b * b) * (1 + b * b) * (1 - c * c) / den)
    x = u
    den = (1 + x - (1 - x) * c) ** 2
    if family == "scalar":
        return 0.5 * (1 - c) ** 3 * (1 - x) ** 3 / den, 2 * x * x * (1 - c) * (1 - x) / den
    return 0.5 * (1 - c) ** 2 * (1 - x) ** 2 * (1 + x + (1 - x) * c) / den, 2 * x * (1 - c) * (1 - x) ** 2 / den


def rational(value: float, max_den: int = 10 ** 6, tol: float = 1e-10) -> Fr:
    q = Fr(value).limit_denominator(max_den)
    if q == 0 or abs(float(q) / value - 1) > tol:
        raise ArithmeticError(f"no small rational for {value!r} (best {q})")
    return q


def mixed_channel_moments(n: int = 160) -> dict:
    """Dispersion moments of the own kernels and their comparison with R4's printed closed forms.

    s^4 moment weights: h gamma, s = 4 m^2/(1-b^2): b^2 (1-b^2)^2; h t, s = M^2/x: x^2 (1-x).
    Only ratios are kept from these numbers: the overall constants are fixed by convention below.
    """
    bb, wb = gl(n, 0.0, 1.0)
    cc, wc = gl(n, -1.0, 1.0)
    B, C = np.meshgrid(bb, cc, indexing="ij")
    W = np.outer(wb, wc)
    res = {"hgamma": {}, "htop": {}, "pointwise_ratio_to_r4": {}}
    for spin in ("complex_scalar", "dirac"):
        k3, k1_ = hgamma_kernels(B, C, spin)
        weight = (B * B * (1 - B * B) ** 2).ravel() * W.ravel()
        res["hgamma"][spin] = {"J3": float(weight @ k3), "J1": float(weight @ k1_)}
        r3, r1 = r4_stated_kernels(B.ravel(), C.ravel(), spin)
        mask = (r3 > 1e-6) & (r1 > 1e-6)
        res["pointwise_ratio_to_r4"][f"hgamma_{spin}"] = {
            "J3": [float(np.min(k3[mask] / r3[mask])), float(np.max(k3[mask] / r3[mask]))],
            "J1": [float(np.min(k1_[mask] / r1[mask])), float(np.max(k1_[mask] / r1[mask]))]}
    for proc in ("scalar", "vl"):
        kl = htop_kernels(B, C, proc, "L")
        kr = htop_kernels(B, C, proc, "R")
        weight = (B * B * (1 - B)).ravel() * W.ravel()
        res["htop"][proc] = {"L": float(weight @ kl), "R": float(weight @ kr)}
        ra, rb = r4_stated_kernels(B.ravel(), C.ravel(), proc)
        mask = (ra > 1e-6) & (rb > 1e-6)
        res["pointwise_ratio_to_r4"][f"htop_{proc}"] = {
            "L_over_R4_pl": [float(np.min(kl[mask] / ra[mask])), float(np.max(kl[mask] / ra[mask]))],
            "R_over_R4_pr": [float(np.min(kr[mask] / rb[mask])), float(np.max(kr[mask] / rb[mask]))]}
    hg_s = res["hgamma"]["complex_scalar"]["J3"] + res["hgamma"]["complex_scalar"]["J1"]
    hg_d = res["hgamma"]["dirac"]["J3"] + res["hgamma"]["dirac"]["J1"]
    s_sum = res["htop"]["scalar"]["L"] + res["htop"]["scalar"]["R"]
    res["ratios"] = {
        "R2F2_dirac_over_scalar": hg_d / hg_s,
        "hpsi_vl_L_over_scalar_sum": res["htop"]["vl"]["L"] / s_sum,
        "hpsi_vl_R_over_scalar_sum": res["htop"]["vl"]["R"] / s_sum,
        "hpsi_scalar_L_over_scalar_sum": res["htop"]["scalar"]["L"] / s_sum,
    }
    res["ratios_rational"] = {k: str(rational(v)) for k, v in res["ratios"].items()}
    res["ward_residual_htop"] = float(max(np.max(np.abs(htop_kernels(B[:3, :3], C[:3, :3], p, ch, ward=True)))
                                          for p in ("scalar", "vl") for ch in ("L", "R")))
    res["ward_residual_qed"] = qed_gauge_residual()
    res["quadrature_nodes"] = n
    return res


def wilson_coefficients(moments: dict) -> dict:
    """Per-spin coefficient table used in the assembly (1x = crossing-averaged gate convention)."""
    eh = euler_heisenberg()
    vp = vacuum_polarisation()
    rat = {k: Fr(v) for k, v in moments["ratios_rational"].items()}
    r2f2_scalar = Fr(1, 50400)  # convention constant (crossing-averaged complex-scalar value)
    hpsi_scalar = Fr(1, 3200)   # convention constant (crossing-averaged heavy scalar, both chiralities)
    return {
        "g_2": {"complex_scalar": eh["complex_scalar"]["g_2"], "dirac": eh["dirac"]["g_2"]},
        "f_2": {"complex_scalar": eh["complex_scalar"]["f_2"], "dirac": eh["dirac"]["f_2"]},
        "beta": {"complex_scalar": Fr(-1, 720), "dirac": Fr(1, 360)},
        "g_3_per_signed_dof": Fr(1, 40320),
        "c_4psi": {"complex_scalar": vp["complex_scalar"]["c_4psi"], "dirac": vp["dirac"]["c_4psi"]},
        "c_R2F2": {"complex_scalar": r2f2_scalar, "dirac": r2f2_scalar * rat["R2F2_dirac_over_scalar"]},
        "c_hpsi": {"heavy_scalar_per_chirality": {"L": hpsi_scalar * rat["hpsi_scalar_L_over_scalar_sum"],
                                                  "R": hpsi_scalar * (1 - rat["hpsi_scalar_L_over_scalar_sum"])},
                   "heavy_vl_per_chirality": {"L": hpsi_scalar * rat["hpsi_vl_L_over_scalar_sum"],
                                              "R": hpsi_scalar * rat["hpsi_vl_R_over_scalar_sum"]}},
        "provenance": {
            "g_2,f_2": "derived: Bernoulli proper-time series; map g_2 = 8(a1+a2), f_2 = 8(a1-a2) checked by amplitudes",
            "c_4psi": "derived: Pi_2 by Feynman parameter and dispersion; factor 2 from the chiral current",
            "beta": "literature: Drummond-Hathrell (Dirac +1/360), Bastianelli-Davila-Schubert (scalar -1/720), "
                    "alpha/(pi m^2) per N_c Q^2, MTW signature; not rederived here",
            "g_3": "literature: n_signed / (8! pi^2 m^2 M_P^2); not rederived here",
            "c_R2F2": "convention constant 1/50400 (complex scalar); Dirac/scalar ratio derived from own kernels",
            "c_hpsi": "convention constant 1/3200 (heavy scalar, both chiralities); per-chirality split and "
                      "VL/scalar ratios derived from own kernels",
        },
    }


# ---------------------------------------------------------------------------------------------
# 4. field content, couplings and per-field shifts
# ---------------------------------------------------------------------------------------------
def field_table(params: dict, central: dict) -> list[dict]:
    """Heavy content of C1a-N1 as read from R4's model description (UV content and Yukawa texture)."""
    def doublet(y):
        return [Fr(1, 2) + y, Fr(-1, 2) + y]
    m_pq = math.sqrt(2.0 * float(params["lambda_PQ"])) * float(params["f_a"])
    return [
        {"field": "S", "mass_GeV": float(params["M_S"]), "spin": "real_scalar", "charges": [Fr(0)],
         "copies_x_colour": 1, "signed_dof": 1, "hpsi": "scalar"},
        {"field": "Phi1", "mass_GeV": float(params["M_Phi1"]), "spin": "complex_scalar",
         "charges": doublet(Fr(1, 2)), "copies_x_colour": 1, "signed_dof": 4, "hpsi": "scalar"},
        {"field": "D", "mass_GeV": float(central["M_D"]), "spin": "dirac", "charges": [Fr(-1, 3)],
         "copies_x_colour": 2 * 3, "signed_dof": -4 * 2 * 3, "hpsi": "vl"},
        {"field": "Phi2", "mass_GeV": float(params["M_Phi2"]), "spin": "complex_scalar",
         "charges": doublet(Fr(1, 2)), "copies_x_colour": 1, "signed_dof": 4, "hpsi": "scalar"},
        {"field": "Q", "mass_GeV": float(central["M_Q"]), "spin": "dirac", "charges": doublet(Fr(1, 6)),
         "copies_x_colour": 2 * 3, "signed_dof": -4 * 2 * 3 * 2, "hpsi": "vl"},
        {"field": "PQ_radial", "mass_GeV": m_pq, "spin": "real_scalar", "charges": [Fr(0)],
         "copies_x_colour": 1, "signed_dof": 1, "hpsi": "none"},
    ]


# Yukawa texture of R4's model (tensor_rge.py Y_ext assembly): (scalar, left field, right field, coupling name,
# number of scalar components linking the top to the partner).  Only entries touching t_L (in qL3) or
# t_R (uc3) can feed the top probe.
TEXTURE = [
    ("H", "qL3", "uc3", "yt"), ("H", "qL3", "dc3", "d11"), ("H", "lL3", "ec3", "ytau"),
    ("H", "qL3", "D1Rc", "d12"), ("H", "Qrot", "uc3", "yQ"), ("H", "Qrot", "dc3", "d21"),
    ("H", "Qrot", "D1Rc", "d22"), ("P", "D1L", "D1Rc", "yPQ"), ("P", "D1L", "dc3", "yPQd"),
    ("Phi1", "qL2", "uc2", "yu1"), ("Phi1", "lL2", "nuc2", "yn1"),
    ("Phi2", "qL2", "uc2", "yu2"), ("Phi2", "lL2", "nuc2", "yn2"),
]


def phi_top_couplings() -> dict[str, int]:
    """Number of Yukawa entries linking Phi1 or Phi2 to a top state (t_L in qL3 or t_R = uc3)."""
    top_fields = {"qL3", "uc3"}
    return {phi: sum(1 for s, l, r, _ in TEXTURE if s == phi and (l in top_fields or r in top_fields))
            for phi in ("Phi1", "Phi2")}


def flavour_symmetry_check() -> bool:
    """A U(1) under which Phi1, Phi2 carry +1, qL2 +1, uc2 -2, lL2 +1, nuc2 -2 and everything else 0
    leaves every Yukawa of R4's texture invariant, so no RGE generates a Phi-top entry."""
    charge = {"Phi1": 1, "Phi2": 1, "qL2": 1, "uc2": -2, "lL2": 1, "nuc2": -2}
    return all(charge.get(s, 0) + charge.get(l, 0) + charge.get(r, 0) == 0 for s, l, r, _ in TEXTURE)


def mixing_angle(params: dict) -> Fr:
    """H-S mixing: V = -m0^2 S^2/2 + lS S^4/4 + mu3 S^3/6 + (lHS S^2/2 + muHS S) H^dag H.

    Stationarity and S mass M_S at v_S fix 2 lS v^2 + mu3 v/2 = M_S^2; the deeper root (S < 0 for mu3 > 0)
    is the vacuum.  Off-diagonal mass^2 (lHS v_S + muHS) v_EW gives sin(theta) ~ -(lHS v_S + muHS) v_EW / M_S^2
    (m_h^2/M_S^2 ~ 1e-12 neglected).  lHS = sqrt(4 lS delta_lambda_H).
    """
    ls, ms, mu3, muhs = (float(params[k]) for k in ("lambda_S", "M_S", "mu_3", "mu_HS"))
    roots = [(-mu3 / 2 + sgn * math.sqrt((mu3 / 2) ** 2 + 8 * ls * ms * ms)) / (4 * ls) for sgn in (1, -1)]

    def pot(v):
        m0sq = ls * v * v + mu3 * v / 2
        return -m0sq * v * v / 2 + ls * v ** 4 / 4 + mu3 * v ** 3 / 6

    v_s = min(roots, key=pot)
    lhs = math.sqrt(4 * ls * float(params["delta_lambda_H_reference"]))
    return -ffloat(lhs * v_s + muhs) * V_EW / ffloat(ms) ** 2


def alpha_em(g1: float, g2: float) -> Fr:
    """e^2/(4 pi) with g' = sqrt(3/5) g1 (GUT-normalised g1), e^2 = g'^2 g^2/(g'^2 + g^2)."""
    gy2 = Fr(3, 5) * Fr(g1) ** 2
    gw2 = Fr(g2) ** 2
    return gy2 * gw2 / ((gy2 + gw2) * 4 * PI)


def top_probe_channels(field: dict, couplings: dict, sin_theta: Fr) -> dict[str, Fr]:
    """Squared Yukawa of each top-chirality channel (fixed h++ helicity, summed over top helicity)."""
    name = field["field"]
    if name == "S":
        y2 = (Fr(couplings["yt_at_MS"]) * sin_theta) ** 2 / 2  # real S couples to tbar t with yt sin(theta)/sqrt(2)
        return {"L": y2, "R": y2}
    if name == "D":
        # two D copies couple: qbar_L3 H D_iR -> t_L with H^+ (one component each).  D1 sits in the d12 slot;
        # D2's y_mix is folded into the d11 slot at the D threshold (R4 flow.py:225, d11 = hypot(d11, y_mix)),
        # and R4's mass matrix gives both D_R columns y_mix (decay.py:18-21).  Same reading as decision D11.
        return {"L": 2 * Fr(couplings["d12_at_MD"]) ** 2, "R": Fr(0)}
    if name == "Q":
        # the rotated doublet couples to t_R through Htilde: U_rot H^0* and D_rot H^- (two components)
        return {"L": Fr(0), "R": 2 * Fr(couplings["yQ_at_MQ"]) ** 2}
    if name in ("Phi1", "Phi2"):
        n = phi_top_couplings()[name]
        if n:
            raise ArithmeticError("texture gives a direct Phi-top coupling")
        return {"L": Fr(0), "R": Fr(0)}
    return {"L": Fr(0), "R": Fr(0)}  # PQ radial: no top entry in the texture


def field_shifts(field: dict, couplings: dict, coeff: dict, sin_theta: Fr, factor_2x: int) -> dict:
    m = ffloat(field["mass_GeV"])
    alpha = alpha_em(*couplings["gauge"][field["field"]])
    nc = field["copies_x_colour"]
    q2 = nc * sum(q * q for q in field["charges"])
    q4 = nc * sum(q ** 4 for q in field["charges"])
    spin = field["spin"]
    charged = spin in ("complex_scalar", "dirac") and q2 != 0
    m2, m4, m6, mp2 = m ** 2, m ** 4, m ** 6, MP ** 2
    sh = {}
    sh["g_2"] = coeff["g_2"][spin] * q4 * alpha ** 2 / m4 if charged else Fr(0)
    sh["f_2"] = coeff["f_2"][spin] * q4 * alpha ** 2 / m4 if charged else Fr(0)
    sh["beta"] = coeff["beta"][spin] * q2 * alpha / (PI * m2) if charged else Fr(0)
    sh["g_3"] = coeff["g_3_per_signed_dof"] * field["signed_dof"] / (PI ** 2 * m2 * mp2)
    sh["c_R2F2"] = factor_2x * coeff["c_R2F2"][spin] * q2 * alpha / (PI * m6 * mp2) if charged else Fr(0)
    sh["c_4psi"] = coeff["c_4psi"][spin] * q2 * Q_TOP ** 2 * alpha ** 2 / m4 if charged else Fr(0)
    chan = top_probe_channels(field, couplings, sin_theta)
    if field["hpsi"] == "none":
        sh["c_hpsi"] = Fr(0)
    else:
        table = coeff["c_hpsi"]["heavy_scalar_per_chirality" if field["hpsi"] == "scalar" else "heavy_vl_per_chirality"]
        sh["c_hpsi"] = factor_2x * sum(chan[k] * table[k] for k in ("L", "R")) / (PI ** 2 * m6 * mp2)
    return {"shifts": sh, "alpha_EM": alpha, "top_channels": chan}


# ---------------------------------------------------------------------------------------------
# 5. R4 inputs: archived files and the flow (object under test), boundaries from their upstream lanes
# ---------------------------------------------------------------------------------------------
CHILD = r"""
import json, math, sys
sys.path.insert(0, sys.argv[1])
import flow
req = json.loads(sys.argv[2])
fl = flow.run_flow_at_md((0, 0, 0), req["M_D"], include_relevant=True, rtol=1e-10, samples=48,
                         checkpoint_t=math.log(1.0e17), compute_diag=True)
out = {"gauge": {}, "M_U": math.exp(flow._find_crossing(fl)[1])}
for name, mass in req["masses"].items():
    st = flow.active_state(fl, mass)
    out["gauge"][name] = [st["g1"], st["g2"]]
out["yt_at_MS"] = flow.active_state(fl, req["masses"]["S"])["yt"]
out["d12_at_MD"] = flow.active_state(fl, req["masses"]["D"])["d12"]
out["yQ_at_MQ"] = flow.active_state(fl, req["masses"]["Q"])["yQ"]
st1 = flow.active_state(fl, req["masses"]["Phi1"])
out["yu1_at_MPhi1"] = [st1["yu1_r"], st1["yu1_i"]]
print(json.dumps(out))
"""


def r4_flow_inputs(fields: list[dict], central: dict) -> dict:
    req = {"M_D": float(central["M_D"]), "masses": {f["field"]: f["mass_GeV"] for f in fields}}
    res = subprocess.run([sys.executable, "-I", "-c", CHILD, str(R4), json.dumps(req)], cwd=str(REPO),
                         capture_output=True, text=True, check=True, timeout=1200)
    out = json.loads(res.stdout.strip().splitlines()[-1])
    out["gauge"] = {k: tuple(v) for k, v in out["gauge"].items()}
    return out


def load_boundaries() -> tuple[dict, dict]:
    """UV boundaries (dimensionless) read from the upstream lanes and checked against R4's reference copies."""
    w49 = json.loads((REPO / W49_REL).read_text())
    row = next(r for r in w49["admissible_rungs"] if r["label"] == "M_SMG")
    raw = row["units"]["dimensionless_M"]["parameters"]
    cinf = {k: Fr(raw[k]) for k in COEFF_KEYS}
    w47 = json.loads((REPO / W47_REL).read_text())
    dc = w47["mechanisms"]["mech_b_r2"]["live"]["rungs"]["3290000000000000"]["dimensionless_M"]["dimensionless_couplings"]
    names = {"g2_M2_MP2": "g_2", "f2_M2_MP2": "f_2", "g3_M4": "g_3", "beta_M2": "beta",
             "c_R2F2_M6_MP2": "c_R2F2", "c_4psi_M2_MP2": "c_4psi", "c_hpsi_M6_MP2": "c_hpsi",
             "c_hh_M2_MP2": "c_hh", "c_R2": "c_R2"}
    w47b = {names[k]: ffloat(v) for k, v in dc.items() if k in names}
    ref_c = json.loads((R4 / "reference" / "cinf_eft.json").read_text())
    ref_row = next(r for r in ref_c["admissible_rungs"] if r["label"] == "M_SMG")
    ref_w = json.loads((R4 / "reference" / "w47_mech_b_r2.json").read_text())
    custody = {
        "w47_source_sha256": sha256_file(REPO / W47_REL),
        "w47_source_sha256_matches_r4_reference": sha256_file(REPO / W47_REL) == ref_w["source_sha256"],
        "w49_row_equals_r4_reference": ref_row["units"]["dimensionless_M"]["parameters"] == raw,
        "w47_payload_equals_r4_reference": all(ffloat(ref_w["payload"][k]) == w47b[v] for k, v in names.items()),
        "w49_bounds_sha256": w49["sha256"],
    }
    return {"W49-CINF": cinf, "W47-mech_b_r2": w47b}, custody


# ---------------------------------------------------------------------------------------------
# 6. payloads and live scoring
# ---------------------------------------------------------------------------------------------
def factors(m: Fr) -> dict[str, Fr]:
    low = m * m * MP * MP
    return {"g_2": low, "f_2": low, "beta": m * m, "g_3": m ** 4, "c_R2F2": m ** 4 * low, "c_4psi": low,
            "c_hpsi": m ** 4 * low, "c_hh": low, "c_R2": Fr(1)}


def make_payload(scale: Fr, physical: dict[str, Fr], unit: str) -> dict[str, str]:
    fac = factors(scale)
    body = {k: dec37(v * fac[k] if unit == "dimensionless_M" else v) for k, v in physical.items()}
    return body | {"M_s": dec37(scale), "M_KK": dec37(scale), "M_P_GeV": str(MP.numerator),
                   "m_IR_over_M": "1/1000000", "units": unit}


def load_gate():
    gate_py = AMD / "uv_eft_gate.py"
    bounds_file = AMD / "results" / "gate_bounds.json"
    spec = importlib.util.spec_from_file_location("pinned_amd01_probe_d", gate_py)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    bounds = mod.load_certified_bounds(AMD)
    custody = {
        "uv_eft_gate_py_sha256": sha256_file(gate_py),
        "gate_bounds_json_sha256": sha256_file(bounds_file),
        "module_BOUNDS_SHA256": mod.BOUNDS_SHA256,
        "loaded_bounds_sha256": bounds["sha256"],
    }
    custody["pins_match"] = (custody["uv_eft_gate_py_sha256"] == PIN["uv_eft_gate_py_sha256"]
                             and custody["gate_bounds_json_sha256"] == PIN["BOUNDS_SHA256"]
                             and custody["module_BOUNDS_SHA256"] == PIN["BOUNDS_SHA256"]
                             and custody["loaded_bounds_sha256"] == PIN["BOUNDS_SHA256"])
    if not custody["pins_match"]:
        raise RuntimeError(f"AMD-01 custody failure: {custody}")
    return mod, bounds, custody


def rung_scales(params: dict, central: dict, fields: list[dict]) -> dict[str, Fr]:
    mass = {f["field"]: ffloat(f["mass_GeV"]) for f in fields}
    return {"sub_S": SUB_S_SCALE, "S": mass["S"], "Phi1": mass["Phi1"], "2D": mass["D"], "Phi2": mass["Phi2"],
            "2Q": mass["Q"], "PQ_radial": mass["PQ_radial"], "SMG": ffloat(params["SMG"]),
            "MU": ffloat(central["M_U"])}


def build_rows(gate, bounds, boundaries, records, scales, anchor_rule: str, m_u: Fr) -> list[dict]:
    rows = []
    for rung in RUNGS:
        scale = scales[rung]
        if anchor_rule == "r4":
            anchor = scale if rung in ("SMG", "MU") else m_u
        elif anchor_rule == "uniform_MU":
            anchor = m_u
        else:  # "dimensionless_constant": boundary held dimensionless at every rung
            anchor = scale
        norm = factors(anchor)
        for base in BASES:
            coeffs = {k: v / norm[k] for k, v in boundaries[base].items()}
            integrated = []
            for rec in records:
                if ffloat(rec["mass_GeV"]) > scale:
                    integrated.append({"field": rec["field"], "mass_GeV": rec["mass_GeV"]})
                    for ch in CHANNELS:
                        coeffs[ch] += rec["shifts"][ch]
            for unit in UNITS:
                payload = make_payload(scale, coeffs, unit)
                live = gate.evaluate_uv_vacuum(payload, bounds=bounds)
                rows.append({
                    "rung": rung, "scale_GeV": float(scale), "baseline": base, "unit": unit,
                    "status": NATIVE_TO_STATUS[live["status"]], "native_status": live["status"],
                    "coupled_margin": live.get("min_coupled_margin"),
                    "single_channel_margin": live.get("min_single_channel_margin"),
                    "coefficient_payload": payload, "integrated_masses": integrated,
                })
    return rows


def designed_native(bounds_doc: dict) -> dict[str, str]:
    """Native status each R4 control is built to give, read off the gate's bound structure."""
    sc_terms = {t for v in bounds_doc["single_channel"].values() for t in v["terms"]}
    cm_terms = {t for v in bounds_doc["coupled_multichannel"].values() for t in v["margin"]["terms"]}
    out = {}
    for ctl, term in (("g_3", "abs_g3"), ("coupled_wall", "abs_c_hpsi")):
        out[ctl] = "REJECT_COUPLED_SDP" if term not in sc_terms and term in cm_terms else "REJECT_SINGLE_CHANNEL"
    out["M_eff"] = "FAIL_CLOSED_INVALID"            # M_s = M_KK = M_P/2 violates the weak-coupling scope
    out["missing_coefficient"] = "FAIL_CLOSED_INVALID"  # a required key (g_2) is absent
    return out


def own_controls(gate, bounds, boundaries, smg: Fr) -> list[dict]:
    good = boundaries["W47-mech_b_r2"]
    rows = []
    for unit in UNITS:
        for name, variant in (("g_3", good | {"g_3": Fr(10 ** 7)}), ("coupled_wall", good | {"c_hpsi": Fr(25000000)}),
                              ("M_eff", good), ("missing_coefficient", {k: v for k, v in good.items() if k != "g_2"})):
            m = MP / 2 if name == "M_eff" else smg
            norm = factors(m)
            payload = make_payload(m, {k: v / norm[k] for k, v in variant.items()}, unit)
            live = gate.evaluate_uv_vacuum(payload, bounds=bounds)
            rows.append({"control": name, "unit": unit, "native_status": live["status"]})
    return rows


# ---------------------------------------------------------------------------------------------
# 7. comparison with R4
# ---------------------------------------------------------------------------------------------
def rel_err(mine: Fr, r4: Fr) -> float:
    if r4 == 0:
        return 0.0 if mine == 0 else 1.0
    return float(abs(mine - r4) / abs(r4))


def compare(records_1x, records_2x, rows_1x, rows_2x, eft) -> dict:
    worst, per_kind = (0.0, None), {}

    def note(kind, label, err):
        nonlocal worst
        per_kind.setdefault(kind, [0.0, None])
        if err > per_kind[kind][0] or per_kind[kind][1] is None:
            per_kind[kind] = [max(err, per_kind[kind][0]), label if err >= per_kind[kind][0] else per_kind[kind][1]]
        if err > worst[0] or worst[1] is None:
            worst = (max(err, worst[0]), label if err >= worst[0] else worst[1])

    by_field = {r["field"]: r for r in records_1x}
    by_field2 = {r["field"]: r for r in records_2x}
    mass_term_errs = {}
    for ch in CHANNELS:
        m = eft["matching"][ch]
        for item in m["mass_terms"]:
            e = rel_err(by_field[item["field"]]["shifts"][ch], ffloat(item["shift"]))
            mass_term_errs[f"{ch}:{item['field']}"] = e
            note("mass_terms", f"{ch}:{item['field']}", e)
        total = sum((r["shifts"][ch] for r in records_1x), Fr(0))
        note("channel_shifts", f"{ch}:1x", rel_err(total, Fr(m["exact_shift_rational_decimal"])))
        total2 = sum((r["shifts"][ch] for r in records_2x), Fr(0))
        note("channel_shifts", f"{ch}:2x", rel_err(total2, ffloat(m["unaveraged_2x_shift"])))
    payload_errs = {}
    for tag, mine_rows, r4_rows in (("1x", rows_1x, eft["live_scores"]), ("2x", rows_2x, eft["live_scores_2x"])):
        r4_by = {(r["rung"], r["baseline"], r["unit"]): r for r in r4_rows}
        for row in mine_rows:
            key = (row["rung"], row["baseline"], row["unit"])
            ref = r4_by[key]["coefficient_payload"]
            for k in COEFF_KEYS + ["M_s"]:
                e = rel_err(Fr(row["coefficient_payload"][k]), Fr(ref[k]))
                payload_errs[f"{tag}:{key[0]}:{key[1]}:{key[2]}:{k}"] = e
                note("payload_coefficients", f"{tag}:{key[0]}:{key[1]}:{key[2]}:{k}", e)
    top = sorted(((v, k) for k, v in (mass_term_errs | payload_errs).items() if v > 1e-6), reverse=True)
    return {"max": worst[0], "argmax": worst[1], "per_kind": per_kind,
            "mass_term_rel_err": {k: v for k, v in sorted(mass_term_errs.items())},
            "entries_above_1e-6": len(top), "largest_entries": [[k, v] for v, k in top[:12]],
            "zero_rule": "an R4 entry that is exactly 0 counts as agreement only when this lane's value is exactly 0; "
                         "otherwise its relative error is set to 1.0"}


def c_hpsi_counting_audit(records, couplings, coeff, eft) -> dict:
    """Attribute the c_hpsi disagreement: rebuild the D and Q terms with R4's channel counting
    (R4/eft.py _top_probe_yukawa_sq: 2 y_mix^2 for D, 4 y_mix^2 for Q, each times the sum of both chirality
    kernels) from this lane's per-chirality coefficients, and compare with R4's archived mass terms."""
    vl = coeff["c_hpsi"]["heavy_vl_per_chirality"]
    both = vl["L"] + vl["R"]
    y_mix = Fr(couplings["d12_at_MD"])
    r4_terms = {t["field"]: ffloat(t["shift"]) for t in eft["matching"]["c_hpsi"]["mass_terms"]}
    out = {}
    for name, r4_count, own in (("D", 2 * y_mix ** 2, {"L": 2 * y_mix ** 2, "R": Fr(0)}),
                                ("Q", 4 * y_mix ** 2, {"L": Fr(0), "R": 2 * Fr(couplings["yQ_at_MQ"]) ** 2})):
        rec = next(r for r in records if r["field"] == name)
        m = ffloat(rec["mass_GeV"])
        denom = PI ** 2 * m ** 6 * MP ** 2
        r4_style = r4_count * both / denom
        own_val = rec["shifts"]["c_hpsi"]
        graviton_avg = sum(own[k] * both / 2 for k in ("L", "R")) / denom  # average over h++ and h--
        out[name] = {
            "r4_archived": float(r4_terms[name]),
            "rebuilt_with_r4_counting": float(r4_style),
            "rel_err_rebuilt_vs_r4": rel_err(r4_style, r4_terms[name]),
            "own_fixed_hpp": float(own_val),
            "own_over_r4_fixed_hpp": float(own_val / r4_terms[name]),
            "own_over_r4_graviton_helicity_averaged": float(graviton_avg / r4_terms[name]),
        }
    out["reading"] = ("R4's D and Q c_hpsi terms are reproduced exactly when its counting is used, so the "
                      "disagreement is the counting alone.  The copy counts agree (two D copies feed t_L: D1 in the "
                      "d12 slot and D2 folded into d11 at flow.py:225, both D_R columns carry y_mix in decay.py:18-21; "
                      "the rotated Q doublet carries yQ = sqrt(2) y_mix through two Higgs components); R4 applies both "
                      "top-chirality kernels to each vector-like field although D feeds only t_L and Q only t_R.")
    return out


# ---------------------------------------------------------------------------------------------
# 8. main
# ---------------------------------------------------------------------------------------------
def main() -> dict:
    gate, bounds, gate_custody = load_gate()
    bounds_doc = json.loads((AMD / "results" / "gate_bounds.json").read_text())
    evidence = json.loads((R4 / "results" / "evidence.json").read_text())
    params = json.loads((R4 / "parameters.json").read_text())
    central = evidence["rge"]["central_point"]
    eft = evidence["eft"]

    fields = field_table(params, central)
    couplings = r4_flow_inputs(fields, central)
    moments = mixed_channel_moments()
    coeff = wilson_coefficients(moments)
    sin_theta = mixing_angle(params)
    boundaries, boundary_custody = load_boundaries()

    records = {}
    for tag, fac in (("1x", 1), ("2x", 2)):
        recs = []
        for f in fields:
            out = field_shifts(f, couplings, coeff, sin_theta, fac)
            recs.append({"field": f["field"], "mass_GeV": f["mass_GeV"], "shifts": out["shifts"],
                         "alpha_EM": out["alpha_EM"], "top_channels": out["top_channels"]})
        records[tag] = recs
    scales = rung_scales(params, central, fields)
    m_u = ffloat(central["M_U"])
    rows_1x = build_rows(gate, bounds, boundaries, records["1x"], scales, "r4", m_u)
    rows_2x = build_rows(gate, bounds, boundaries, records["2x"], scales, "r4", m_u)

    # R4's archived payloads and controls, re-scored live
    r4_live = [gate.evaluate_uv_vacuum(r["coefficient_payload"], bounds=bounds)
               for r in eft["live_scores"] + eft["live_scores_2x"]]
    designed = designed_native(bounds_doc)
    ctl_live = [(c, gate.evaluate_uv_vacuum(c["coefficient_payload"], bounds=bounds)) for c in eft["controls"]]
    ctl_match = sum(1 for c, live in ctl_live if live["status"] == designed[c["control"]])
    mine_ctl = own_controls(gate, bounds, boundaries, ffloat(params["SMG"]))
    mine_ctl_match = sum(1 for c in mine_ctl if c["native_status"] == designed[c["control"]])

    # flavour-exact top probe
    phi_top = [float(r["shifts"]["c_hpsi"]) for tag in ("1x", "2x") for r in records[tag]
               if r["field"] in ("Phi1", "Phi2")]
    flavor_max = max(abs(v) for v in phi_top)

    cmp = compare(records["1x"], records["2x"], rows_1x, rows_2x, eft)
    cmp["max_rel_err_excluding_c_hpsi"] = max(
        [v for k, v in cmp["mass_term_rel_err"].items() if not k.startswith("c_hpsi")]
        + [rel_err(Fr(a["coefficient_payload"][k]), Fr(b["coefficient_payload"][k]))
           for mine, ref in ((rows_1x, eft["live_scores"]), (rows_2x, eft["live_scores_2x"]))
           for a, b in zip(mine, ref, strict=True) for k in COEFF_KEYS + ["M_s"] if k != "c_hpsi"])
    cmp["c_hpsi_counting_audit"] = c_hpsi_counting_audit(records["1x"], couplings, coeff, eft)

    mine_all = rows_1x + rows_2x
    r4_all = eft["live_scores"] + eft["live_scores_2x"]
    mine_min = min(r["coupled_margin"] for r in mine_all if r["coupled_margin"] is not None)
    r4_min = min(r["coupled_margin"] for r in r4_all)
    mine_sub = min(r["coupled_margin"] for r in mine_all if r["rung"] == "sub_S")
    r4_sub = min(r["coupled_margin"] for r in r4_all if r["rung"] == "sub_S")

    # alternative boundary anchors (diagnostic)
    alt = {}
    for rule in ("uniform_MU", "dimensionless_constant"):
        rr = build_rows(gate, bounds, boundaries, records["1x"], scales, rule, m_u)
        alt[rule] = {"admissible": sum(r["native_status"] == "ADMISSIBLE" for r in rr), "rows": len(rr),
                     "min_coupled_margin": min(r["coupled_margin"] for r in rr if r["coupled_margin"] is not None)}

    # 2x versus 1x structure, in R4's archive and here
    def ratio_table(r1, r2):
        out = {}
        for a, b in zip(r1, r2, strict=True):
            if a["rung"] != "sub_S" or a["unit"] != "dimensionless_M" or a["baseline"] != "W49-CINF":
                continue
            for k in CHANNELS:
                x, y = Fr(a["coefficient_payload"][k]), Fr(b["coefficient_payload"][k])
                out[k] = "undefined (1x is 0)" if x == 0 else float(y / x)
        return out

    sub_rows = [r for r in rows_1x if r["rung"] == "sub_S"]
    measurements = {
        "I_wilson_rungs": len({r["rung"] for r in rows_1x} & set(RUNGS)),
        "I_wilson_channels": len([ch for ch in CHANNELS if all(ch in r["shifts"] for r in records["1x"])]),
        "I_amd_payloads_scored": len(rows_1x) + len(rows_2x),
        "I_amd_controls_scored": len(ctl_live),
        "D_flavor_top_phi_abs_max": float(flavor_max),
        "D_amd_1x_admissible": sum(r["native_status"] == "ADMISSIBLE" for r in rows_1x),
        "D_amd_2x_admissible": sum(r["native_status"] == "ADMISSIBLE" for r in rows_2x),
        "D_amd_controls_native_match": ctl_match,
        "D_wilson_max_rel_err": float(cmp["max"]),
        "D_amd_R4_payloads_admissible": sum(r["status"] == "ADMISSIBLE" for r in r4_live),
        "D_amd_min_margin_rel_err": float(abs(mine_min / r4_min - 1)),
        "D_amd_subS_min_margin_rel_err": float(abs(mine_sub / r4_sub - 1)),
    }

    def fr_map(d):
        return {k: str(v) for k, v in d.items()}

    diagnostics = {
        "amd01_custody": gate_custody,
        "boundary_custody": boundary_custody,
        "inputs_from_r4": {
            "note": "running couplings from R4's flow (object under test) at each threshold; masses from the archived "
                    "central point and parameters.json",
            "couplings": {"gauge_g1_g2": {k: list(v) for k, v in couplings["gauge"].items()},
                          "yt_at_MS": couplings["yt_at_MS"], "d12_at_MD": couplings["d12_at_MD"],
                          "yQ_at_MQ": couplings["yQ_at_MQ"], "yu1_at_MPhi1": couplings["yu1_at_MPhi1"]},
            "flow_M_U_reproduced": couplings["M_U"], "archived_M_U": central["M_U"],
            "sin_theta_HS": float(sin_theta),
        },
        "fields": [{"field": f["field"], "mass_GeV": f["mass_GeV"], "spin": f["spin"],
                    "charges": [str(q) for q in f["charges"]], "copies_x_colour": f["copies_x_colour"],
                    "signed_dof": f["signed_dof"], "hpsi_kind": f["hpsi"]} for f in fields],
        "per_spin_coefficients": {
            "euler_heisenberg": {s: fr_map(v) for s, v in euler_heisenberg().items()},
            "vacuum_polarisation": {s: fr_map(v) for s, v in vacuum_polarisation().items()},
            "chiral_current_factor": r12(chiral_current_factor()),
            "eh_helicity_map_check": r12(eh_helicity_map_check()),
            "table": {k: (fr_map(v) if isinstance(v, dict) and all(isinstance(x, Fr) for x in v.values())
                          else ({kk: fr_map(vv) for kk, vv in v.items()} if isinstance(v, dict) and k == "c_hpsi"
                                else (str(v) if isinstance(v, Fr) else v)))
                      for k, v in coeff.items()},
            "mixed_channel_moments": r12(moments),
        },
        "shifts": {tag: [{"field": r["field"], "mass_GeV": r["mass_GeV"], "alpha_EM": float(r["alpha_EM"]),
                          "top_channels_y2": {k: float(v) for k, v in r["top_channels"].items()},
                          "shifts": {ch: dec37(v) for ch, v in r["shifts"].items()}} for r in records[tag]]
                   for tag in ("1x", "2x")},
        "comparison_with_r4": cmp,
        "flavour": {"phi_top_texture_entries": phi_top_couplings(), "u1_flavour_symmetry_holds": flavour_symmetry_check(),
                    "direct_phi_top_values": phi_top,
                    "reading": "R4's texture couples Phi1, Phi2 only to qL2-uc2 and lL2-nuc2; a U(1) (Phi +1, qL2 +1, uc2 -2, "
                               "lL2 +1, nuc2 -2) leaves every texture entry invariant, so the direct Phi-top vertex is "
                               "exactly zero at every scale of R4's RGE. CKM mixing is outside R4's texture."},
        "controls": {"designed_native": designed,
                     "r4_archived_live": [{"control": c["control"], "unit": c["unit"], "archived": c["native_status"],
                                           "live": live["status"]} for c, live in ctl_live],
                     "own_rebuilt_live": mine_ctl, "own_rebuilt_native_match": mine_ctl_match},
        "margins": {"mine_min": mine_min, "r4_min": r4_min, "mine_sub_S_min": mine_sub, "r4_sub_S_min": r4_sub,
                    "mine_1x_vs_2x_max_margin_diff": max(abs(a["coupled_margin"] - b["coupled_margin"])
                                                          for a, b in zip(rows_1x, rows_2x, strict=True))},
        "hypotheses": {
            "two_x_payload_is_twice_one_x": {
                "r4_sub_S_ratio_2x_over_1x": ratio_table(eft["live_scores"], eft["live_scores_2x"]),
                "this_lane_sub_S_ratio_2x_over_1x": ratio_table(rows_1x, rows_2x),
                "finding": "R4's 2x payloads double only the c_R2F2 and c_hpsi threshold shifts; the UV boundary and "
                           "the other five channels are unchanged, so a 2x payload is not twice the 1x payload",
            },
            "sub_S_integrates_S": {
                "scale_GeV": float(SUB_S_SCALE), "M_S_GeV": float(params["M_S"]),
                "r4_rows_with_S_integrated": sum(1 for r in eft["live_scores"] + eft["live_scores_2x"]
                                                 if r["rung"] == "sub_S" and "S" in {i["field"] for i in r["integrated_masses"]}),
                "own_rows_with_S_integrated": sum(1 for r in rows_1x + rows_2x if r["rung"] == "sub_S" and
                                                  "S" in {i["field"] for i in r["integrated_masses"]}),
                "S_share_of_sub_S_c_hpsi_shift": float(records["1x"][0]["shifts"]["c_hpsi"] /
                                                       sum((r["shifts"]["c_hpsi"] for r in records["1x"]), Fr(0))),
                "finding": "sub_S (5e7 GeV < M_S) integrates out all six heavy fields including S; S supplies the "
                           "dominant c_hpsi term through H-S mixing; at the S rung itself S is not integrated "
                           "(strict mass > scale)",
            },
            "boundary_anchor": {"r4_rule": "UV boundary normalised at M_U below SMG, at the rung scale at SMG and MU",
                                "alternatives_1x": alt},
        },
        "sub_S_rows": [{"baseline": r["baseline"], "unit": r["unit"], "coupled_margin": r["coupled_margin"]}
                       for r in sub_rows],
        "readings": {
            "D_amd_controls_native_match": "R4's eight archived control payloads scored live; designed native status "
                                           "from the gate bound structure (g_3 and c_hpsi enter only coupled witnesses)",
            "D_amd_min_margin_rel_err": "minimum live coupled margin over this lane's 72 payloads against the minimum "
                                        "archived coupled_margin over R4's 72 rows",
            "D_wilson_max_rel_err": "maximum over the 42 per-field mass terms, the 7 one-x and 7 two-x channel totals "
                                    "and the 9 Wilson keys plus M_s of all 72 payloads",
            "c_hpsi_convention": "fixed graviton helicity h++, summed over top helicity; S feeds both chiralities, "
                                 "D (two copies, D1 and D2) feeds t_L, Q feeds t_R",
        },
    }
    part = {"schema": 1, "baseline": BASELINE, "producer": PRODUCER, "measurements": measurements,
            "diagnostics": diagnostics}

    # ----- F3 substitutions in R4's evidence schema
    edits = []
    for ch in CHANNELS:
        terms = [{"field": r["field"], "mass_GeV": r["mass_GeV"], "shift": float(r["shifts"][ch])}
                 for r in records["1x"]]
        edits.append({"file": "results/evidence.json", "path": ["eft", "matching", ch, "mass_terms"], "value": terms})
        edits.append({"file": "results/evidence.json", "path": ["eft", "matching", ch, "shift"],
                      "value": float(sum((r["shifts"][ch] for r in records["1x"]), Fr(0)))})
        edits.append({"file": "results/evidence.json", "path": ["eft", "matching", ch, "exact_shift_rational_decimal"],
                      "value": dec37(sum((r["shifts"][ch] for r in records["1x"]), Fr(0)))})
        edits.append({"file": "results/evidence.json", "path": ["eft", "matching", ch, "unaveraged_2x_shift"],
                      "value": float(sum((r["shifts"][ch] for r in records["2x"]), Fr(0)))})
    edits.append({"file": "results/evidence.json", "path": ["eft", "live_scores"], "value": rows_1x})
    edits.append({"file": "results/evidence.json", "path": ["eft", "live_scores_2x"], "value": rows_2x})
    conv = {"unaveraged_2x_live_gate_all_admissible": all(r["native_status"] == "ADMISSIBLE" for r in rows_2x),
            "unaveraged_2x_min_coupled_margin": min(r["coupled_margin"] for r in rows_2x),
            "max_margin_diff_1x_vs_2x": diagnostics["margins"]["mine_1x_vs_2x_max_margin_diff"]}
    for k, v in conv.items():
        edits.append({"file": "results/evidence.json", "path": ["eft", "crossing_average_convention", k], "value": v})
    subs = {"schema": 1, "baseline": BASELINE, "set": "F3", "producer": PRODUCER, "edits": edits, "rehash": []}

    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / "d_eft.json").write_text(dump(part))
    (PARTS / "subs_F3_eft.json").write_text(dump(subs))
    return part


if __name__ == "__main__":
    result = main()
    print(json.dumps(result["measurements"], indent=2, sort_keys=True))
