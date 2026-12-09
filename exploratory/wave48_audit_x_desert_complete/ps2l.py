"""W48-XDESERT probe P1d: independent two-loop Pati-Salam rebuild of W47 C1-b.

Audit target (read as text only, never imported):
  exploratory/wave47_desert_complete_stability_unification_neutrinos/
    rge_core.py:456-597   (W47 PS engine: ps_gauge_coeffs, ps_full_2loop_rhs)
    pillar_c1.py:444-668  (run_pati_salam_audit, 7 scalar spectra, flags)
    reproduce.py:117-133  (the two C1b reducer flags)
    results.json          (C1 -> C1b_pati_salam -> spectra)
    report.md:53-64       (PS table, "0/7", listed failure modes)

What is rebuilt here, from first principles:
  * Gauge beta coefficients b_i, b_ij of G_422 = SU(4)_C x SU(2)_L x SU(2)_R for
    each declared field content, from Dynkin indices and Casimirs that are
    computed numerically from explicit generator matrices (Machacek-Vaughn
    NPB 222 (1983) 83; Luo-Wang-Xiao hep-ph/0211440 Eq. 30). The same code
    reproduces the textbook SM coefficients in selftest().
  * The third-family Yukawa y_F and the (lambda_Phi, lambda_Delta,
    lambda_PhiDelta) quartic system that W47 declares, with every one-loop
    coefficient obtained by projecting the general MV one-loop tensors
    (Yukawa Y^a, gauge A_abcd, Casimir and Yukawa-box terms) built from
    explicit real generator matrices and Yukawa matrices; the pure-scalar
    two-loop terms come from the general MV tensor formula, normalised once
    against the O(N) result -12(3N+14) lambda^3 and checked against the
    SM + real singlet literature coefficients.
  * The SM two-loop flow from m_t (gauge, y_t, y_b, y_tau, lambda_H), with
    W47's input recipe (rge_core.py:417-446): g1, g2 matched at M_Z from
    alpha_em^-1 = 127.95, sin^2 = 0.23122 by two-loop running down from m_t;
    g3, y_t, lambda_H from the Buttazzo et al. (1307.3536) fits at m_t.

Loop order actually used above M_PS (stated, not hidden):
  gauge couplings: full two loops (including the y_F trace term);
  y_F: complete one loop;
  quartics: complete one loop + two-loop pure-scalar terms; the two-loop
  gauge-scalar and Yukawa-scalar quartic terms are omitted.
This is a limited RGE consistency check of a declared field content, not a
statement about the consistency of gravity.

Runtime: stdlib + numpy + scipy; single-threaded; no file I/O; no printing.
"""
from __future__ import annotations

import itertools
import math
import time
from fractions import Fraction

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

# ---------------------------------------------------------------------------
# Constants (values from W47's declared recipe, rge_core.py:24-44; physics
# formulas below are written independently)
# ---------------------------------------------------------------------------
PI = math.pi
K16 = 16.0 * PI * PI
MZ = 91.1876
M_PLANCK_RED = 2.43536e18          # W47 rge_core.py:25 (MP)
MT0, MT_SIG = 172.57, 0.29         # W47 rge_core.py:27-28
MH0, MH_SIG = 125.20, 0.11         # W47 rge_core.py:29-30
ALPHA_S_MZ = 0.1180                # W47 rge_core.py:31
ALPHA_EM_INV_MZ = 127.95           # W47 rge_core.py:32
SIN2_MZ = 0.23122                  # W47 rge_core.py:33
YB_AT_MT, YTAU_AT_MT = 0.0156, 0.0100   # W47 rge_core.py:428
RTOL = 1e-10

SUPERK_ABS_FLOOR_GEV = 1.11e16     # W47 pillar_c1.py:607
M_PS_MIN_GEV = 1.0e10              # W47 pillar_c1.py:606
SPECIES_BASE_W = 292               # W47 rge_core.py:39
ANCHOR_20P5 = 3.92231443625155e17  # W47 rge_core.py:40 (alpha_max = 20.5)
ANCHOR_100P5 = 4.732563972775e16   # W47 rge_core.py:41 (alpha_max = 100.5)
PS_REL_TOL = 0.25                  # design_gate.json tolerances.pati_salam_rel

# Scalar-quartic grid and default seeds, W47 pillar_c1.py:536 and 589-590
DEFAULT_LDEL0, DEFAULT_LPD0 = 0.02, 0.02
GRID_LDEL0 = (0.01, 0.05)
GRID_LPD0 = (0.0, 0.05)


def _f(x) -> float:
    return float(x)


def _frac(x: float, den: int = 4000) -> str:
    return str(Fraction(float(x)).limit_denominator(den))


def _snap(x: float) -> float:
    """Snap a coefficient that is an exact rational (denominator <= 1e5) to it; removes BLAS round-off."""
    f = Fraction(float(x)).limit_denominator(100000)
    return float(f) if abs(float(f) - float(x)) < 1e-9 * max(1.0, abs(float(x))) else float(x)


def _snap_arr(a) -> np.ndarray:
    arr = np.asarray(a, dtype=float)
    return np.vectorize(_snap, otypes=[float])(arr) if arr.size else arr


# ---------------------------------------------------------------------------
# 1. Group theory from explicit generators
# ---------------------------------------------------------------------------
def _su_n_fundamental(n: int) -> list[np.ndarray]:
    """Generalised Gell-Mann generators T^A = lambda^A / 2, Tr(T^A T^B) = delta/2."""
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), dtype=complex)
            m[i, j] = m[j, i] = 0.5
            gens.append(m)
            m = np.zeros((n, n), dtype=complex)
            m[i, j], m[j, i] = -0.5j, 0.5j
            gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), dtype=complex)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -float(k)
        gens.append(m / math.sqrt(2.0 * k * (k + 1)))
    return gens


def _adjoint(fund: list[np.ndarray]) -> list[np.ndarray]:
    dim = len(fund)
    f = np.zeros((dim, dim, dim))
    for a in range(dim):
        for b in range(dim):
            comm = fund[a] @ fund[b] - fund[b] @ fund[a]
            for c in range(dim):
                f[a, b, c] = float(np.real(-2.0j * np.trace(comm @ fund[c])))
    return [(-1.0j) * f[a] for a in range(dim)]


def _sym2(fund: list[np.ndarray]) -> list[np.ndarray]:
    n = fund[0].shape[0]
    cols = []
    for i in range(n):
        for j in range(i, n):
            v = np.zeros(n * n, dtype=complex)
            if i == j:
                v[i * n + i] = 1.0
            else:
                v[i * n + j] = v[j * n + i] = 1.0 / math.sqrt(2.0)
            cols.append(v)
    p = np.array(cols).T
    eye = np.eye(n)
    return [p.conj().T @ (np.kron(t, eye) + np.kron(eye, t)) @ p for t in fund]


def _su2_spin(two_j: int) -> list[np.ndarray]:
    j = two_j / 2.0
    dim = two_j + 1
    ms = [j - k for k in range(dim)]
    jp = np.zeros((dim, dim), dtype=complex)
    for k in range(1, dim):
        m = ms[k]
        jp[k - 1, k] = math.sqrt(j * (j + 1) - m * (m + 1))
    jm = jp.conj().T
    return [(jp + jm) / 2.0, (jp - jm) / 2.0j, np.diag(ms).astype(complex)]


_IRREP_CACHE: dict = {}


def _irrep(kind: str, label: str) -> list[np.ndarray]:
    """Explicit generators. kind in {SU4, SU3, SU2}; label like '1', '4', '4b', '10', '10b', '15', '2', '3'."""
    key = (kind, label)
    if key in _IRREP_CACHE:
        return _IRREP_CACHE[key]
    n = {"SU4": 4, "SU3": 3, "SU2": 2}[kind]
    bar = label.endswith("b")
    lab = label[:-1] if bar else label
    fund = _su_n_fundamental(n) if kind != "SU2" else _su2_spin(1)
    if lab == "1":
        gens = [np.zeros((1, 1), dtype=complex) for _ in fund]
    elif lab == str(n):
        gens = fund
    elif kind == "SU2" and lab == "3":
        gens = _su2_spin(2)
    elif kind == "SU4" and lab == "10":
        gens = _sym2(fund)
    elif kind == "SU4" and lab == "15":
        gens = _adjoint(fund)
    else:
        raise ValueError(key)
    if bar:
        gens = [-g.conj() for g in gens]
    _IRREP_CACHE[key] = gens
    return gens


def _group_casimir_adjoint(kind: str) -> float:
    if kind == "U1":
        return 0.0
    n = {"SU4": 4, "SU3": 3, "SU2": 2}[kind]
    adj = _adjoint(_su_n_fundamental(n))
    return float(np.real(sum(np.trace(t @ t) for t in adj))) / len(adj)


def _index_casimir(kind: str, label) -> tuple[float, float, int]:
    """(Dynkin index S2, Casimir C2, dim) of one irrep; U(1) label = GUT-normalised charge sqrt(3/5) Y."""
    if kind == "U1":
        q2 = 0.6 * float(label) ** 2
        return q2, q2, 1
    gens = _irrep(kind, label)
    d = gens[0].shape[0]
    s = float(np.real(sum(np.trace(t @ t) for t in gens)))
    return s / len(gens), s / d, d


def gauge_coefficients(groups: list[tuple[str, str]], fields: list[dict]) -> dict:
    """One- and two-loop gauge coefficients (beta_gi = g_i^3/(16pi^2) [b_i + sum_j b_ij g_j^2/(16pi^2)]).

    fields: dicts {"reps": {group_name: label}, "kind": "weyl"|"complex"|"real", "mult": int}.
    MV/LWX: b_i = -11/3 C2(G_i) + 2/3 sum_Weyl S2_i + 1/6 sum_real S2_i;
            b_ij = -34/3 C2(G_i)^2 d_ij + sum_Weyl [10/3 C2(G_i) S2_i d_ij + 2 S2_i C2_j]
                                       + sum_real [1/3 C2(G_i) S2_i d_ij + 2 S2_i C2_j],
    with S2_i the index of the whole multiplet (irrep index x dimension of the other factors).
    """
    ng = len(groups)
    cg = np.array([_group_casimir_adjoint(k) for _, k in groups])
    b1 = -11.0 / 3.0 * cg
    b2 = np.diag(-34.0 / 3.0 * cg * cg)
    n_real = 0
    weyl_count = 0
    for fld in fields:
        data = []
        for gname, kind in groups:
            lab = fld["reps"].get(gname, "1" if kind != "U1" else 0.0)
            data.append(_index_casimir(kind, lab))
        dims = [d for _, _, d in data]
        dtot = int(np.prod(dims))
        s2 = np.array([data[i][0] * dtot / dims[i] for i in range(ng)])
        c2 = np.array([data[i][1] for i in range(ng)])
        mult = fld.get("mult", 1)
        if fld["kind"] == "weyl":
            s2 = s2 * mult
            b1 += 2.0 / 3.0 * s2
            b2 += np.diag(10.0 / 3.0 * cg * s2) + 2.0 * np.outer(s2, c2)
            weyl_count += dtot * mult
        else:
            fac = 2.0 if fld["kind"] == "complex" else 1.0
            s2 = s2 * fac * mult
            b1 += 1.0 / 6.0 * s2
            b2 += np.diag(1.0 / 3.0 * cg * s2) + 2.0 * np.outer(s2, c2)
            n_real += int(round(fac * dtot * mult))
    return {"b1": b1, "b2": b2, "n_real_scalars": n_real, "n_weyl": weyl_count}


# ---------------------------------------------------------------------------
# 2. Field contents
# ---------------------------------------------------------------------------
PS_GROUPS = [("SU4", "SU4"), ("SU2L", "SU2"), ("SU2R", "SU2")]
SM_GROUPS = [("U1Y", "U1"), ("SU2L", "SU2"), ("SU3", "SU3")]

PS_FERMIONS = [
    {"name": "F_L (4,2,1)", "reps": {"SU4": "4", "SU2L": "2"}, "kind": "weyl", "mult": 3},
    {"name": "F_R^c (4b,1,2)", "reps": {"SU4": "4b", "SU2R": "2"}, "kind": "weyl", "mult": 3},
]

SM_FIELDS = [
    {"reps": {"U1Y": 1.0 / 6.0, "SU2L": "2", "SU3": "3"}, "kind": "weyl", "mult": 3},
    {"reps": {"U1Y": -2.0 / 3.0, "SU3": "3b"}, "kind": "weyl", "mult": 3},
    {"reps": {"U1Y": 1.0 / 3.0, "SU3": "3b"}, "kind": "weyl", "mult": 3},
    {"reps": {"U1Y": -0.5, "SU2L": "2"}, "kind": "weyl", "mult": 3},
    {"reps": {"U1Y": 1.0}, "kind": "weyl", "mult": 3},
    {"reps": {"U1Y": 0.5, "SU2L": "2"}, "kind": "complex", "mult": 1},
]

_SCALAR_LIBRARY = {
    "Phi_R(1,2,2)": {"reps": {"SU2L": "2", "SU2R": "2"}, "kind": "real"},
    "Phi_C(1,2,2)": {"reps": {"SU2L": "2", "SU2R": "2"}, "kind": "complex"},
    "Sigma_C(15,2,2)": {"reps": {"SU4": "15", "SU2L": "2", "SU2R": "2"}, "kind": "complex"},
    "Delta_R(10b,1,3)": {"reps": {"SU4": "10b", "SU2R": "3"}, "kind": "complex"},
    "Delta_L(10,3,1)": {"reps": {"SU4": "10", "SU2L": "3"}, "kind": "complex"},
    "chi_R(4,1,2)": {"reps": {"SU4": "4", "SU2R": "2"}, "kind": "complex"},
    "Sigma15_R(15,1,1)": {"reps": {"SU4": "15"}, "kind": "real"},
}


def ps_spectra_constants() -> dict:
    """W47's 7 Pati-Salam spectra (pillar_c1.py:446-528), hard-coded; no W47 file is read.

    For each spectrum: the declared scalar multiplets (my labels), W47's own
    (Casimir, real-index, n_real) triples as printed in its source, the bidoublet
    type, the breaking multiplet that carries lambda_Delta, and W47's declared
    splits_mt_mb literal.
    """
    return {
        # pillar_c1.py:447-458
        "PS1_W46_10R_126C": {
            "description": "(1,2,2)_R + (15,2,2)_C + (10bar,1,3)_C (Wave 46 / SO(10) control)",
            "scalars": ["Phi_R(1,2,2)", "Sigma_C(15,2,2)", "Delta_R(10b,1,3)"],
            "w47_scalar_triples": [[[0.0, 0.75, 0.75], [0.0, 1.0, 1.0], 4],
                                   [[4.0, 0.75, 0.75], [32.0, 30.0, 30.0], 120],
                                   [[4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60]],
            "bidoublet": "Phi_R(1,2,2)", "breaking": "Delta_R(10b,1,3)",
            "n_phi_real": 4, "n_delta_real": 60, "splits_mt_mb": True,
        },
        # pillar_c1.py:459-469
        "PS2a_min_PhiR_DelR": {
            "description": "Minimal (1,2,2)_R + (10bar,1,3)_C (enforces y_t = y_b = y_tau at M_PS)",
            "scalars": ["Phi_R(1,2,2)", "Delta_R(10b,1,3)"],
            "w47_scalar_triples": [[[0.0, 0.75, 0.75], [0.0, 1.0, 1.0], 4],
                                   [[4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60]],
            "bidoublet": "Phi_R(1,2,2)", "breaking": "Delta_R(10b,1,3)",
            "n_phi_real": 4, "n_delta_real": 60, "splits_mt_mb": False,
        },
        # pillar_c1.py:470-480
        "PS2b_PhiC_DelR": {
            "description": "(1,2,2)_C + (10bar,1,3)_C (allows y_t != y_b)",
            "scalars": ["Phi_C(1,2,2)", "Delta_R(10b,1,3)"],
            "w47_scalar_triples": [[[0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8],
                                   [[4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60]],
            "bidoublet": "Phi_C(1,2,2)", "breaking": "Delta_R(10b,1,3)",
            "n_phi_real": 8, "n_delta_real": 60, "splits_mt_mb": True,
        },
        # pillar_c1.py:481-492
        "PS2c_PhiC_DelR_Sig15": {
            "description": "(1,2,2)_C + (10bar,1,3)_C + (15,1,1)_R",
            "scalars": ["Phi_C(1,2,2)", "Delta_R(10b,1,3)", "Sigma15_R(15,1,1)"],
            "w47_scalar_triples": [[[0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8],
                                   [[4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60],
                                   [[4.0, 0.0, 0.0], [4.0, 0.0, 0.0], 15]],
            "bidoublet": "Phi_C(1,2,2)", "breaking": "Delta_R(10b,1,3)",
            "n_phi_real": 8, "n_delta_real": 60, "splits_mt_mb": True,
        },
        # pillar_c1.py:493-504
        "PS2d_LR_PhiC_DelR_DelL": {
            "description": "Left-right symmetric (1,2,2)_C + (10bar,1,3)_C + (10,3,1)_C",
            "scalars": ["Phi_C(1,2,2)", "Delta_R(10b,1,3)", "Delta_L(10,3,1)"],
            "w47_scalar_triples": [[[0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8],
                                   [[4.5, 0.0, 2.0], [18.0, 0.0, 40.0], 60],
                                   [[4.5, 2.0, 0.0], [18.0, 40.0, 0.0], 60]],
            "bidoublet": "Phi_C(1,2,2)", "breaking": "Delta_R(10b,1,3)",
            "n_phi_real": 8, "n_delta_real": 60, "splits_mt_mb": True,
        },
        # pillar_c1.py:505-515
        "PS3_PhiR_ChiR": {
            "description": "(1,2,2)_R + (4,1,2)_C minimal doublet breaking",
            "scalars": ["Phi_R(1,2,2)", "chi_R(4,1,2)"],
            "w47_scalar_triples": [[[0.0, 0.75, 0.75], [0.0, 1.0, 1.0], 4],
                                   [[15.0 / 8.0, 0.0, 0.75], [2.0, 0.0, 4.0], 16]],
            "bidoublet": "Phi_R(1,2,2)", "breaking": "chi_R(4,1,2)",
            "n_phi_real": 4, "n_delta_real": 16, "splits_mt_mb": False,
        },
        # pillar_c1.py:516-527
        "PS3b_PhiC_ChiR_Sig15": {
            "description": "(1,2,2)_C + (4,1,2)_C + (15,1,1)_R",
            "scalars": ["Phi_C(1,2,2)", "chi_R(4,1,2)", "Sigma15_R(15,1,1)"],
            "w47_scalar_triples": [[[0.0, 0.75, 0.75], [0.0, 2.0, 2.0], 8],
                                   [[15.0 / 8.0, 0.0, 0.75], [2.0, 0.0, 4.0], 16],
                                   [[4.0, 0.0, 0.0], [4.0, 0.0, 0.0], 15]],
            "bidoublet": "Phi_C(1,2,2)", "breaking": "chi_R(4,1,2)",
            "n_phi_real": 8, "n_delta_real": 16, "splits_mt_mb": True,
        },
    }


# W47 reference numbers: results.json["C1"]["C1b_pati_salam"]["spectra"][<name>][<key>]
# keys: M_PS_GeV, M_U_GeV, alpha_U, lH_below_MPS_central, lH_below_MPS_plus2sigma, species.W,
# b1_4_L_R, and the per-spectrum flags.
W47_RESULTS = {
    "PS1_W46_10R_126C": {
        "M_PS_GeV": 7993626970.2, "M_U_GeV": 6.7262336526e16, "alpha_U": 0.031644548743,
        "lH_below_MPS_central": 0.0027701311726, "lH_below_MPS_plus2sigma": -0.00059212809652,
        "W": 580, "b1_4_L_R": [-2.3333333333, 1.8333333333, 8.5],
        "flags": {"passes_M_PS_ge_1e10": False, "passes_superk_floor": True, "passes_ceiling_20p5": True,
                  "passes_ceiling_100p5": False, "splits_mt_mb": True, "passes_lH_below_MPS_2sigma": False,
                  "any_scalar_grid_ok_to_MU": True, "full_pati_salam_pass": False},
    },
    "PS2a_min_PhiR_DelR": {
        "M_PS_GeV": 96099888647.0, "M_U_GeV": 1.1201939342e16, "alpha_U": 0.021919425804,
        "lH_below_MPS_central": -0.0017161104297, "lH_below_MPS_plus2sigma": -0.0052528564173,
        "W": 460, "b1_4_L_R": [-7.6666666667, -3.1666666667, 3.5],
        "flags": {"passes_M_PS_ge_1e10": True, "passes_superk_floor": True, "passes_ceiling_20p5": True,
                  "passes_ceiling_100p5": True, "splits_mt_mb": False, "passes_lH_below_MPS_2sigma": False,
                  "any_scalar_grid_ok_to_MU": True, "full_pati_salam_pass": False},
    },
    "PS2b_PhiC_DelR": {
        "M_PS_GeV": 150563940890.0, "M_U_GeV": 7420839467000000.0, "alpha_U": 0.022162650744,
        "lH_below_MPS_central": -0.0023969945848, "lH_below_MPS_plus2sigma": -0.0059600739736,
        "W": 464, "b1_4_L_R": [-7.6666666667, -3.0, 3.6666666667],
        "flags": {"passes_M_PS_ge_1e10": True, "passes_superk_floor": False, "passes_ceiling_20p5": True,
                  "passes_ceiling_100p5": True, "splits_mt_mb": True, "passes_lH_below_MPS_2sigma": False,
                  "any_scalar_grid_ok_to_MU": True, "full_pati_salam_pass": False},
    },
    "PS2c_PhiC_DelR_Sig15": {
        "M_PS_GeV": 10023072350.0, "M_U_GeV": 8.5427032343e16, "alpha_U": 0.021654507363,
        "lH_below_MPS_central": 0.0023074590265, "lH_below_MPS_plus2sigma": -0.0010728019606,
        "W": 479, "b1_4_L_R": [-7.0, -3.0, 3.6666666667],
        "flags": {"passes_M_PS_ge_1e10": True, "passes_superk_floor": True, "passes_ceiling_20p5": True,
                  "passes_ceiling_100p5": False, "splits_mt_mb": True, "passes_lH_below_MPS_2sigma": False,
                  "any_scalar_grid_ok_to_MU": True, "full_pati_salam_pass": False},
    },
    "PS2d_LR_PhiC_DelR_DelL": {
        "M_PS_GeV": 43429059964000.0, "M_U_GeV": 805341186210000.0, "alpha_U": 0.024596927447,
        "lH_below_MPS_central": -0.0083520789888, "lH_below_MPS_plus2sigma": -0.012135042034,
        "W": 524, "b1_4_L_R": [-4.6666666667, 3.6666666667, 3.6666666667],
        "flags": {"passes_M_PS_ge_1e10": True, "passes_superk_floor": False, "passes_ceiling_20p5": True,
                  "passes_ceiling_100p5": True, "splits_mt_mb": True, "passes_lH_below_MPS_2sigma": False,
                  "any_scalar_grid_ok_to_MU": True, "full_pati_salam_pass": False},
    },
    "PS3_PhiR_ChiR": {
        "M_PS_GeV": 36643572173000.0, "M_U_GeV": 1231007482400000.0, "alpha_U": 0.022448811681,
        "lH_below_MPS_central": -0.0082332253589, "lH_below_MPS_plus2sigma": -0.012012227336,
        "W": 416, "b1_4_L_R": [-10.333333333, -3.1666666667, -2.5],
        "flags": {"passes_M_PS_ge_1e10": True, "passes_superk_floor": False, "passes_ceiling_20p5": True,
                  "passes_ceiling_100p5": True, "splits_mt_mb": False, "passes_lH_below_MPS_2sigma": False,
                  "any_scalar_grid_ok_to_MU": True, "full_pati_salam_pass": False},
    },
    "PS3b_PhiC_ChiR_Sig15": {
        "M_PS_GeV": 36113206886000.0, "M_U_GeV": 1640475222200000.0, "alpha_U": 0.022430154713,
        "lH_below_MPS_central": -0.0082228793164, "lH_below_MPS_plus2sigma": -0.012001534748,
        "W": 435, "b1_4_L_R": [-9.6666666667, -3.0, -2.3333333333],
        "flags": {"passes_M_PS_ge_1e10": True, "passes_superk_floor": False, "passes_ceiling_20p5": True,
                  "passes_ceiling_100p5": True, "splits_mt_mb": True, "passes_lH_below_MPS_2sigma": False,
                  "any_scalar_grid_ok_to_MU": True, "full_pati_salam_pass": False},
    },
}

# W47-listed failure modes, report.md:58-64 ("Primary Failure Mode(s)" column).
W47_FAILURE_MODES = {
    "PS1_W46_10R_126C": ["fails_M_PS_ge_1e10", "breaches_tightened_ceiling", "plus2sigma_lH_negative_below_MPS",
                         "DeltaR_landau_pole_for_lDel0_0p05"],
    "PS2a_min_PhiR_DelR": ["central_lH_negative_below_MPS", "real_bidoublet_forces_yt_eq_yb",
                           "aux_S_DeltaR_nonperturbative_below_MP"],
    "PS2b_PhiC_DelR": ["M_U_below_superk_floor", "central_lH_negative_below_MPS"],
    "PS2c_PhiC_DelR_Sig15": ["breaches_tightened_ceiling", "plus2sigma_lH_negative_below_MPS"],
    "PS2d_LR_PhiC_DelR_DelL": ["M_U_below_superk_floor", "central_lH_negative_below_MPS"],
    "PS3_PhiR_ChiR": ["M_U_below_superk_floor", "central_lH_negative_below_MPS", "real_bidoublet_forces_yt_eq_yb"],
    "PS3b_PhiC_ChiR_Sig15": ["M_U_below_superk_floor", "central_lH_negative_below_MPS"],
}


# W47 quartic-sector constants, quoted from rge_core.py for comparison only (not used in the flow).
W47_QUARTIC_CONSTANTS = {
    "yF_one_loop_cubic": {"value": 8.0, "where": "rge_core.py:514 (same for real and complex bidoublet)"},
    "lPhi_gauge_A_aLaR": {"value": 0.75, "where": "rge_core.py:541"},
    "lPhi_yukawa_leg_x4": {"value": 32.0, "where": "rge_core.py:540"},
    "lPhi_yukawa_box": {"value": 16.0, "where": "rge_core.py:540"},
    "lDel_gauge_A_DeltaR": {"value": {"a4a4": 13.5, "a4aR": 18.0, "aRaR": 6.0}, "where": "rge_core.py:562"},
    "lDel_gauge_A_chiR": {"value": {"a4a4": 2.8125, "a4aR": 2.8125, "aRaR": 1.125}, "where": "rge_core.py:565"},
    "lPD_gauge_A_DeltaR": {"value": 4.5, "where": "rge_core.py:563"},
    "lPD_gauge_A_chiR": {"value": 1.125, "where": "rge_core.py:566"},
    "lPD_two_loop_l3cubed": {"value": "-(N_phi + N_del + 6)", "where": "rge_core.py:585"},
    "lPD_two_loop_lDel_l3sq": {"value": "-6 (N_del + 2)", "where": "rge_core.py:584"},
}


def species_weight(n_real_scalars: int, n_weyl: int, n_vectors: int) -> int:
    """W = n_real_scalars + 3 n_Weyl + 12 n_vectors (W47 pillar_c1.py:533 uses n_s + 3*48 + 12*21)."""
    return int(n_real_scalars + 3 * n_weyl + 12 * n_vectors)


def species_ceilings(weight: int) -> tuple[float, float]:
    r = math.sqrt(SPECIES_BASE_W / float(weight))
    return ANCHOR_20P5 * r, ANCHOR_100P5 * r


def superk_floor(alpha_u: float) -> float:
    """1e16 GeV (2.4 (alpha_U/0.04)^2)^(1/4) (W47 rge_core.py:107-109)."""
    return 1e16 * (2.4 * (alpha_u / 0.04) ** 2) ** 0.25


# ---------------------------------------------------------------------------
# 3. Real representations, MV tensor projections
# ---------------------------------------------------------------------------
def _realify(t: np.ndarray) -> np.ndarray:
    """Real antisymmetric form of the action i T on (Re z, Im z)."""
    r, i = t.real, t.imag
    return np.block([[-i, -r], [r, -i]])


def _field_complex_gens(groups, reps: dict, bidoublet_conj_right: bool = True) -> dict:
    """Full complex generators on the product space, ordered (SU4, SU2L, SU2R)."""
    mats = []
    for gname, kind in groups:
        mats.append(_irrep(kind, reps.get(gname, "1")))
    dims = [m[0].shape[0] for m in mats]
    out = {}
    for p, (gname, _) in enumerate(groups):
        lst = []
        for t in mats[p]:
            if bidoublet_conj_right and gname == "SU2R" and reps.get("SU2L") == "2" and reps.get("SU2R") == "2":
                t = -t.T  # Phi -> Phi U_R^dagger
            full = np.array([[1.0 + 0j]])
            for q in range(len(groups)):
                full = np.kron(full, t if q == p else np.eye(dims[q]))
            lst.append(full)
        out[gname] = lst
    return out


def _real_scalar_gens(groups, spec: dict) -> tuple[dict, np.ndarray]:
    """Real generator matrices of a scalar multiplet, and the map real field -> complex components.

    Returns (gens, zmap) with zmap[k] the complex vector carried by unit real field k,
    normalised so that the kinetic term is (1/2) sum (d phi_k)^2 with
    L_kin = |dz|^2 (complex field) or (1/2)|dz|^2 (real field, reality-constrained).
    """
    cg = _field_complex_gens(groups, spec["reps"])
    d = next(iter(cg.values()))[0].shape[0]
    rg = {g: [_realify(t) for t in lst] for g, lst in cg.items()}
    if spec["kind"] == "complex":
        basis = np.eye(2 * d)
        zmap = (basis[:d, :] + 1j * basis[d:, :]).T / math.sqrt(2.0)
    else:
        # reality condition z = C z^*; for the bidoublet C = sigma2 x sigma2 (Phi = s2 Phi^* s2);
        # for an adjoint in a basis with imaginary antisymmetric generators, C = 1 up to sign.
        if spec["reps"].get("SU2L") == "2" and spec["reps"].get("SU2R") == "2":
            s2 = np.array([[0.0, -1.0j], [1.0j, 0.0]])
            cmat = np.kron(s2, s2)
        else:
            raise ValueError("real form only needed for the bidoublet")
        cr, ci = cmat.real, cmat.imag
        jmat = np.block([[cr, ci], [ci, -cr]])
        w, v = np.linalg.eigh(0.5 * (jmat + jmat.T))
        basis = v[:, w > 0.5]
        zmap = (basis[:d, :] + 1j * basis[d:, :]).T
    gens = {g: [basis.T @ t @ basis for t in lst] for g, lst in rg.items()}
    # invariance check of the subspace
    for lst in rg.values():
        for t in lst:
            resid = t @ basis - basis @ (basis.T @ t @ basis)
            if float(np.max(np.abs(resid))) > 1e-10:
                raise RuntimeError("non-invariant real subspace")
    return gens, zmap


def _sym_basis_tensor(n: int, mask: np.ndarray) -> np.ndarray:
    p = np.diag(mask.astype(float))
    return (np.einsum("ij,kl->ijkl", p, p) + np.einsum("ik,jl->ijkl", p, p)
            + np.einsum("il,jk->ijkl", p, p))


def _gauge_quartic_projection(gens: dict, groups) -> dict:
    """O(N)-projected MV gauge term 3 A_abcd for lambda (V = lambda/4 (phi.phi)^2).

    A_abcd = sum_{A,B} [M_ab M_cd + M_ac M_bd + M_ad M_bc], M = {t^A, t^B}; contracting with
    S_abcd gives 3 sum_AB [(Tr M)^2 + 2 Tr M^2]; S.S = 3N(N+2); beta_lambda = (3/2) (A.S)/(S.S).
    Returns coefficients of a_p a_q (p <= q) and the Casimirs C2_p.
    """
    names = [g for g, _ in groups]
    n = next(iter(gens.values()))[0].shape[0]
    ss = 3.0 * n * (n + 2)
    coef = {}
    for ip, p in enumerate(names):
        for q in names[ip:]:
            tot = 0.0
            pairs = [(p, q)] if p == q else [(p, q), (q, p)]
            for pp, qq in pairs:
                for ta in gens[pp]:
                    for tb in gens[qq]:
                        m = ta @ tb + tb @ ta
                        tr = float(np.trace(m))
                        tot += 3.0 * (tr * tr + 2.0 * float(np.sum(m * m)))
            coef[(p, q)] = 1.5 * tot / ss
    cas = {p: -float(np.trace(sum(t @ t for t in gens[p]))) / n for p in names}
    return {"A": coef, "C2": cas, "N": n}


def _gauge_portal_projection(g1: dict, g2: dict, groups) -> dict:
    """beta_lambda3 (V >= lambda3/4 phi^2 chi^2) gauge term: 3 sum_AB Tr M1^AB Tr M2^AB / (N1 N2)."""
    names = [g for g, _ in groups]
    n1 = next(iter(g1.values()))[0].shape[0]
    n2 = next(iter(g2.values()))[0].shape[0]
    coef = {}
    for ip, p in enumerate(names):
        for q in names[ip:]:
            tot = 0.0
            pairs = [(p, q)] if p == q else [(p, q), (q, p)]
            for pp, qq in pairs:
                for ia, (ta1, ta2) in enumerate(zip(g1[pp], g2[pp])):
                    for ib, (tb1, tb2) in enumerate(zip(g1[qq], g2[qq])):
                        tr1 = float(np.trace(ta1 @ tb1 + tb1 @ ta1))
                        tr2 = float(np.trace(ta2 @ tb2 + tb2 @ ta2))
                        tot += tr1 * tr2
            coef[(p, q)] = 3.0 * tot / (n1 * n2)
    return coef


def _yukawa_projections(ymats: list[np.ndarray], fermion_c2: dict, group_dims: dict) -> dict:
    """MV one-loop Yukawa machinery for real scalars phi_a with symmetric Weyl matrices Y^a (coupling 1).

    beta(Y^a) = 1/2 [Y2(F)^* Y^a + Y^a Y2(F)] + 2 Y^b Y^a+ Y^b + Y^b Y2(S)_ba  (gauge part separate),
    Y2(F) = Y^b+ Y^b, Y2(S)_ab = 1/2 Re Tr(Y^a+ Y^b + Y^b+ Y^a).
    Returns the cubic coefficient c (beta_y = c y^3), the residual of the projection, the per-leg
    Y2(S) (times y^2), the projected box H (beta_lambda >= -box y^4), and the two-loop gauge trace
    Tr[C2_p(F) Y Y+]/d(G_p).
    """
    nf = ymats[0].shape[0]
    ns = len(ymats)
    y2f = sum(y.conj().T @ y for y in ymats)
    y2s = np.zeros((ns, ns))
    for a in range(ns):
        for b in range(ns):
            y2s[a, b] = 0.5 * float(np.real(np.trace(ymats[a].conj().T @ ymats[b] + ymats[b].conj().T @ ymats[a])))
    num = 0.0
    den = 0.0
    resid = 0.0
    betas = []
    for a in range(ns):
        ya = ymats[a]
        beta = 0.5 * (y2f.conj() @ ya + ya @ y2f)
        for b in range(ns):
            beta = beta + 2.0 * ymats[b] @ ya.conj().T @ ymats[b] + ymats[b] * y2s[b, a]
        betas.append(beta)
        num += float(np.real(np.trace(ya.conj().T @ beta)))
        den += float(np.real(np.trace(ya.conj().T @ ya)))
    c = num / den
    for a in range(ns):
        resid = max(resid, float(np.max(np.abs(betas[a] - c * ymats[a]))))
    p = sum(y @ y.conj().T for y in ymats)
    hs = float(np.real(np.trace(p @ p)))
    for a in range(ns):
        for b in range(ns):
            hs += float(np.real(np.trace(ymats[a] @ ymats[b].conj().T @ ymats[a] @ ymats[b].conj().T)))
            hs += float(np.real(np.trace(ymats[a] @ ymats[b].conj().T @ ymats[b] @ ymats[a].conj().T)))
    hs *= 6.0
    ss = 3.0 * ns * (ns + 2)
    box = 2.0 * hs / ss  # beta_lambda >= -4 (H.S)/(S.S)/2
    pdiag = np.real(np.diag(sum(y @ y.conj().T for y in ymats)))
    gauge_trace = {}
    for g, c2vec in fermion_c2.items():
        gauge_trace[g] = float(np.dot(c2vec, pdiag)) / group_dims[g]
    return {"c_yuk": c, "proj_resid": resid, "y2s_per_leg": float(np.trace(y2s)) / ns,
            "y2s_offdiag": float(np.max(np.abs(y2s - np.diag(np.diag(y2s))))),
            "box": box, "gauge_trace": gauge_trace, "n_scalar": ns, "n_fermion": nf}


def _ps_yukawa_matrices(zmap: np.ndarray) -> list[np.ndarray]:
    """Third-family y_F F_L^{c alpha} Phi_{alpha betadot} F_R^c_{c betadot}; 16 Weyl components."""
    mats = []
    for zk in zmap:
        y = np.zeros((16, 16), dtype=complex)
        for c in range(4):
            for al in range(2):
                for bd in range(2):
                    i = c * 2 + al
                    j = 8 + c * 2 + bd
                    y[i, j] += zk[al * 2 + bd]
                    y[j, i] += zk[al * 2 + bd]
        mats.append(y)
    return mats


def _ps_fermion_c2() -> tuple[dict, dict]:
    c4 = _index_casimir("SU4", "4")[1]
    c2 = _index_casimir("SU2", "2")[1]
    v4 = np.array([c4] * 16)
    vl = np.array([c2] * 8 + [0.0] * 8)
    vr = np.array([0.0] * 8 + [c2] * 8)
    return {"SU4": v4, "SU2L": vl, "SU2R": vr}, {"SU4": 15, "SU2L": 3, "SU2R": 3}


# ---------------------------------------------------------------------------
# 4. Pure-scalar O(N1) x O(N2) one- and two-loop polynomials from MV tensors
# ---------------------------------------------------------------------------
MONO2 = [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
MONO3 = [(3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1), (1, 2, 0), (0, 2, 1),
         (1, 0, 2), (0, 1, 2), (1, 1, 1)]
_SAMPLE_PTS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1), (1, 2, 0),
               (2, 0, 1), (0, 1, 2), (1, -1, 1), (2, 1, -1), (-1, 2, 3), (3, -2, 1)]


def _quartic_tensor(n1: int, n2: int, lam: tuple[float, float, float]) -> tuple[np.ndarray, list[np.ndarray]]:
    n = n1 + n2
    m1 = np.array([1.0] * n1 + [0.0] * n2)
    m2 = 1.0 - m1
    s1 = _sym_basis_tensor(n, m1)
    s2 = _sym_basis_tensor(n, m2)
    p1, p2 = np.diag(m1), np.diag(m2)
    tm = np.zeros((n, n, n, n))
    for (a, b) in ((p1, p2), (p2, p1)):
        tm += np.einsum("ij,kl->ijkl", a, b) + np.einsum("ik,jl->ijkl", a, b) + np.einsum("il,jk->ijkl", a, b)
    basis = [2.0 * s1, 2.0 * s2, tm]
    return lam[0] * basis[0] + lam[1] * basis[1] + lam[2] * basis[2], basis


def _symmetrize4(t: np.ndarray) -> np.ndarray:
    out = np.zeros_like(t)
    for perm in itertools.permutations(range(4)):
        out += np.transpose(t, perm)
    return out / 24.0


def _beta_tensors(lam: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    one = (np.einsum("abef,efcd->abcd", lam, lam) + np.einsum("acef,efbd->abcd", lam, lam)
           + np.einsum("adef,efbc->abcd", lam, lam))
    sun = _symmetrize4(np.einsum("abef,cegh,dfgh->abcd", lam, lam, lam, optimize=True))
    gam = np.einsum("acde,bcde->ab", lam, lam) / 12.0
    legs = (np.einsum("ae,ebcd->abcd", gam, lam) + np.einsum("be,aecd->abcd", gam, lam)
            + np.einsum("ce,abed->abcd", gam, lam) + np.einsum("de,abce->abcd", gam, lam))
    return one, sun, legs


def _project(t: np.ndarray, basis: list[np.ndarray]) -> np.ndarray:
    nz = [i for i, b in enumerate(basis) if float(np.sum(b * b)) > 0.0]
    a = np.array([[float(np.sum(basis[i] * basis[j])) for j in nz] for i in nz])
    r = np.array([float(np.sum(basis[i] * t)) for i in nz])
    sol = np.linalg.solve(a, r)
    out = np.zeros(3)
    for k, i in enumerate(nz):
        out[i] = sol[k]
    return out


_SUNSET_NORM: dict = {}


def _sunset_normalisation() -> dict:
    """Fix the sunset weight k from O(N): beta2 = k * Sym(sunset) + legs must equal -12(3N+14) lambda^3."""
    if _SUNSET_NORM:
        return _SUNSET_NORM
    ks = []
    for n in (1, 2, 3, 4):
        lam, basis = _quartic_tensor(n, 0, (1.0, 0.0, 0.0))
        _, sun, legs = _beta_tensors(lam)
        u = _project(sun, basis)[0]
        g = _project(legs, basis)[0]
        ks.append((-12.0 * (3 * n + 14) - g) / u)
    _SUNSET_NORM.update({"k": ks[0], "spread": max(ks) - min(ks),
                         "legs_check": [4.0 * (n + 2) for n in (1, 2, 3, 4)]})
    return _SUNSET_NORM


def _scalar_polys_at(n1: int, n2: int) -> tuple[np.ndarray, np.ndarray]:
    """(3 x 6) one-loop and (3 x 10) two-loop pure-scalar coefficient matrices at given (N1, N2)."""
    k = _sunset_normalisation()["k"]
    rows1, rows2 = [], []
    for pt in _SAMPLE_PTS:
        lam, basis = _quartic_tensor(n1, n2, tuple(float(x) for x in pt))
        one, sun, legs = _beta_tensors(lam)
        rows1.append(_project(one, basis))
        rows2.append(_project(k * sun + legs, basis))
    a2 = np.array([[pt[0] ** e[0] * pt[1] ** e[1] * pt[2] ** e[2] for e in MONO2] for pt in _SAMPLE_PTS], float)
    a3 = np.array([[pt[0] ** e[0] * pt[1] ** e[1] * pt[2] ** e[2] for e in MONO3] for pt in _SAMPLE_PTS], float)
    c1 = np.linalg.lstsq(a2, np.array(rows1), rcond=None)[0].T
    c2 = np.linalg.lstsq(a3, np.array(rows2), rcond=None)[0].T
    return c1, c2


_POLY_FIT: dict = {}


def scalar_polynomial_fit() -> dict:
    """Fit each coefficient as alpha + beta N1 + gamma N2 + delta N1 N2 on N1, N2 in {1,2,3}; validate."""
    if _POLY_FIT:
        return _POLY_FIT
    pts = [(a, b) for a in (1, 2, 3) for b in (1, 2, 3)]
    vals1, vals2 = [], []
    for n1, n2 in pts:
        c1, c2 = _scalar_polys_at(n1, n2)
        vals1.append(c1.ravel())
        vals2.append(c2.ravel())
    design = np.array([[1.0, a, b, a * b] for a, b in pts])
    f1 = np.linalg.lstsq(design, np.array(vals1), rcond=None)[0]
    f2 = np.linalg.lstsq(design, np.array(vals2), rcond=None)[0]
    fit_resid = max(float(np.max(np.abs(design @ f1 - np.array(vals1)))),
                    float(np.max(np.abs(design @ f2 - np.array(vals2)))))
    val_err = 0.0
    for n1, n2 in ((4, 1), (1, 4), (4, 2)):
        c1, c2 = _scalar_polys_at(n1, n2)
        row = np.array([1.0, n1, n2, n1 * n2])
        val_err = max(val_err, float(np.max(np.abs(row @ f1 - c1.ravel()))),
                      float(np.max(np.abs(row @ f2 - c2.ravel()))))
    _POLY_FIT.update({"f1": f1, "f2": f2, "fit_resid": fit_resid, "validation_err": val_err})
    return _POLY_FIT


def scalar_polys(n1: int, n2: int) -> tuple[np.ndarray, np.ndarray]:
    fit = scalar_polynomial_fit()
    row = np.array([1.0, n1, n2, n1 * n2])
    return (row @ fit["f1"]).reshape(3, 6), (row @ fit["f2"]).reshape(3, 10)


# ---------------------------------------------------------------------------
# 5. Standard Model two-loop flow (V = lambda |H|^4, GUT-normalised g1)
# ---------------------------------------------------------------------------
_SM_COEF: dict = {}


def sm_gauge_coefficients() -> dict:
    if not _SM_COEF:
        _SM_COEF.update(gauge_coefficients(SM_GROUPS, SM_FIELDS))
    return _SM_COEF


def _sm_rhs_factory():
    gc = sm_gauge_coefficients()
    b1 = [float(x) for x in gc["b1"]]
    b2 = [[float(x) for x in row] for row in gc["b2"]]
    # two-loop Yukawa traces in the gauge betas (MV / Luo-Xiao hep-ph/0207271)
    cyuk = [[17.0 / 10.0, 1.0 / 2.0, 3.0 / 2.0], [3.0 / 2.0, 3.0 / 2.0, 1.0 / 2.0], [2.0, 2.0, 0.0]]

    def rhs(_t, x):
        g1, g2, g3, yt, yb, yta, lam = x
        a, b, c = g1 * g1, g2 * g2, g3 * g3
        u, d, e = yt * yt, yb * yb, yta * yta
        gs = (a, b, c)
        y2 = 3.0 * u + 3.0 * d + e
        hh = 3.0 * u * u + 3.0 * d * d + e * e
        y4 = ((17.0 / 20.0 * a + 9.0 / 4.0 * b + 8.0 * c) * u + (1.0 / 4.0 * a + 9.0 / 4.0 * b + 8.0 * c) * d
              + 0.75 * (a + b) * e)
        chi4 = 2.25 * (3.0 * u * u + 3.0 * d * d + e * e - 2.0 / 3.0 * u * d)
        dg = []
        for i, g in enumerate((g1, g2, g3)):
            two = sum(b2[i][j] * gs[j] for j in range(3)) - (cyuk[i][0] * u + cyuk[i][1] * d + cyuk[i][2] * e)
            dg.append(g * gs[i] * (b1[i] + two / K16) / K16)
        gu = 17.0 / 20.0 * a + 9.0 / 4.0 * b + 8.0 * c
        gd = 1.0 / 4.0 * a + 9.0 / 4.0 * b + 8.0 * c
        ge = 9.0 / 4.0 * (a + b)
        t1 = 1.5 * (u - d) + y2 - gu
        b1y = 1.5 * (d - u) + y2 - gd
        e1 = 1.5 * e + y2 - ge
        common = -chi4 + 6.0 * lam * lam + 2.5 * y4
        t2 = (common + 1.5 * u * u - 1.25 * u * d + 2.75 * d * d + y2 * (1.25 * d - 2.25 * u) - 12.0 * lam * u
              + (223.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * u - (43.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * d
              + 1187.0 / 600.0 * a * a - 9.0 / 20.0 * a * b + 19.0 / 15.0 * a * c - 23.0 / 4.0 * b * b
              + 9.0 * b * c - 108.0 * c * c)
        bb2 = (common + 1.5 * d * d - 1.25 * u * d + 2.75 * u * u + y2 * (1.25 * u - 2.25 * d) - 12.0 * lam * d
               + (187.0 / 80.0 * a + 135.0 / 16.0 * b + 16.0 * c) * d - (79.0 / 80.0 * a - 9.0 / 16.0 * b + 16.0 * c) * u
               - 127.0 / 600.0 * a * a - 27.0 / 20.0 * a * b + 31.0 / 15.0 * a * c - 23.0 / 4.0 * b * b
               + 9.0 * b * c - 108.0 * c * c)
        e2 = (common + 1.5 * e * e - 2.25 * y2 * e - 12.0 * lam * e + (387.0 / 80.0 * a + 135.0 / 16.0 * b) * e
              + 1371.0 / 200.0 * a * a + 27.0 / 20.0 * a * b - 23.0 / 4.0 * b * b)
        # lambda_H: one loop, and two loop in Buttazzo et al. 1307.3536 form (g_Y^2 = 3/5 g1^2),
        # extended to y_b, y_tau through the Luo-Xiao trace structures.
        gy = 0.6 * a
        l1 = (24.0 * lam * lam + lam * (4.0 * y2 - 9.0 / 5.0 * a - 9.0 * b) - 2.0 * hh
              + 27.0 / 200.0 * a * a + 9.0 / 20.0 * a * b + 9.0 / 8.0 * b * b)
        l2 = (-312.0 * lam ** 3 + lam * lam * (36.0 * gy + 108.0 * b - 48.0 * y2)
              + lam * (-73.0 / 8.0 * b * b + 39.0 / 4.0 * b * gy + 629.0 / 24.0 * gy * gy + 10.0 * y4 - hh)
              + 10.0 * (3.0 * u ** 3 + 3.0 * d ** 3 + e ** 3)
              - 32.0 * c * (u * u + d * d) - 0.8 * a * (2.0 * u * u - d * d + 3.0 * e * e) - 0.75 * b * b * y2
              + 0.5 * a * ((63.0 / 5.0 * b - 171.0 / 50.0 * a) * u + (27.0 / 5.0 * b + 9.0 / 10.0 * a) * d
                           + (33.0 / 5.0 * b - 9.0 / 2.0 * a) * e)
              + 305.0 / 16.0 * b ** 3 - 289.0 / 48.0 * b * b * gy - 559.0 / 48.0 * b * gy * gy - 379.0 / 48.0 * gy ** 3)
        return [dg[0], dg[1], dg[2],
                yt * (t1 + t2 / K16) / K16, yb * (b1y + bb2 / K16) / K16, yta * (e1 + e2 / K16) / K16,
                (l1 + l2 / K16) / K16]

    return rhs


_SM_RHS = None


def _sm_rhs():
    global _SM_RHS
    if _SM_RHS is None:
        _SM_RHS = _sm_rhs_factory()
    return _SM_RHS


def sm_inputs_at_mt(top_sigma: float = 0.0, higgs_sigma: float = 0.0) -> tuple[float, list[float]]:
    """W47 recipe (rge_core.py:417-446): Buttazzo fits at m_t; g1, g2 matched at M_Z by 2-loop running."""
    mt = MT0 + MT_SIG * top_sigma
    mh = MH0 + MH_SIG * higgs_sigma
    das = (ALPHA_S_MZ - 0.1184) / 0.0007
    yt = 0.93690 + 0.00556 * (mt - 173.34) - 0.00042 * das
    lam = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mt - 173.34)
    g3 = 1.1666 + 0.00314 * das - 0.00046 * (mt - 173.34)
    e2 = 4.0 * PI / ALPHA_EM_INV_MZ
    target = np.array([math.sqrt(e2 * 5.0 / (3.0 * (1.0 - SIN2_MZ))), math.sqrt(e2 / SIN2_MZ)])
    rhs = _sm_rhs()

    def resid(g12):
        x0 = [float(g12[0]), float(g12[1]), g3, yt, YB_AT_MT, YTAU_AT_MT, lam]
        s = solve_ivp(rhs, (math.log(mt), math.log(MZ)), x0, method="DOP853", rtol=RTOL, atol=RTOL * 1e-2)
        return np.array([s.y[0, -1], s.y[1, -1]]) - target

    fit = root(resid, target, tol=1e-13)
    r = resid(fit.x)
    if float(np.max(np.abs(r))) > 1e-10:
        raise RuntimeError("SM matching failed")
    return mt, [float(fit.x[0]), float(fit.x[1]), g3, yt, YB_AT_MT, YTAU_AT_MT, lam]


_SM_FLOWS: dict = {}


def sm_flow(top_sigma: float = 0.0, higgs_sigma: float = 0.0):
    key = (float(top_sigma), float(higgs_sigma))
    if key not in _SM_FLOWS:
        mt, x0 = sm_inputs_at_mt(top_sigma, higgs_sigma)
        s = solve_ivp(_sm_rhs(), (math.log(mt), math.log(M_PLANCK_RED)), x0, method="DOP853",
                      rtol=RTOL, atol=RTOL * 1e-2, dense_output=True)
        if not s.success:
            raise RuntimeError(s.message)
        _SM_FLOWS[key] = (mt, s)
    return _SM_FLOWS[key]


# ---------------------------------------------------------------------------
# 6. Pati-Salam system per spectrum
# ---------------------------------------------------------------------------
_PS_MODEL_CACHE: dict = {}


def ps_model(name: str) -> dict:
    """Coefficients of the independent G_422 system for one W47 spectrum."""
    if name in _PS_MODEL_CACHE:
        return _PS_MODEL_CACHE[name]
    cfg = ps_spectra_constants()[name]
    fields = list(PS_FERMIONS) + [dict(_SCALAR_LIBRARY[s]) for s in cfg["scalars"]]
    gc = gauge_coefficients(PS_GROUPS, fields)
    gphi, zmap = _real_scalar_gens(PS_GROUPS, _SCALAR_LIBRARY[cfg["bidoublet"]])
    gdel, _ = _real_scalar_gens(PS_GROUPS, _SCALAR_LIBRARY[cfg["breaking"]])
    aphi = _gauge_quartic_projection(gphi, PS_GROUPS)
    adel = _gauge_quartic_projection(gdel, PS_GROUPS)
    apd = _gauge_portal_projection(gphi, gdel, PS_GROUPS)
    fc2, gdims = _ps_fermion_c2()
    yk = _ps_yukawa_matrices(zmap)
    yp = _yukawa_projections(yk, fc2, gdims)
    n1, n2 = aphi["N"], adel["N"]
    p1, p2 = scalar_polys(n1, n2)
    names = [g for g, _ in PS_GROUPS]

    def amat(coef):
        m = np.zeros((3, 3))
        for (p, q), v in coef.items():
            i, j = names.index(p), names.index(q)
            m[i, j] += v
        return m

    yg = np.array([3.0 * (fc2[g][0] + fc2[g][8]) for g in names])  # 3 {C2(F), Y}: C2(F_L) + C2(F_R^c)
    weight = species_weight(gc["n_real_scalars"], gc["n_weyl"], 15 + 3 + 3)
    model = {
        "b1": _snap_arr(gc["b1"]), "b2": _snap_arr(gc["b2"]), "n_real_scalars": gc["n_real_scalars"], "n_weyl": gc["n_weyl"],
        "W": weight, "N1": n1, "N2": n2,
        "cyuk_gauge": _snap_arr([yp["gauge_trace"][g] for g in names]),
        "c_yF": _snap(yp["c_yuk"]), "yF_proj_resid": yp["proj_resid"], "yF_gauge": _snap_arr(yg),
        "y2s_leg": _snap(yp["y2s_per_leg"]), "box": _snap(yp["box"]),
        "C2phi": _snap_arr([aphi["C2"][g] for g in names]), "C2del": _snap_arr([adel["C2"][g] for g in names]),
        "Aphi": _snap_arr(amat(aphi["A"])), "Adel": _snap_arr(amat(adel["A"])), "Apd": _snap_arr(amat(apd)),
        "poly1": _snap_arr(p1), "poly2": _snap_arr(p2), "splits_mt_mb": cfg["splits_mt_mb"],
    }
    _PS_MODEL_CACHE[name] = model
    return model


def _ps_rhs_factory(m: dict):
    b1 = [float(x) for x in m["b1"]]
    b2 = [[float(x) for x in r] for r in m["b2"]]
    cy = [float(x) for x in m["cyuk_gauge"]]
    cyf = float(m["c_yF"])
    yg = [float(x) for x in m["yF_gauge"]]
    y2l = float(m["y2s_leg"])
    box = float(m["box"])
    c2p = [float(x) for x in m["C2phi"]]
    c2d = [float(x) for x in m["C2del"]]
    ap = [[float(x) for x in r] for r in m["Aphi"]]
    ad = [[float(x) for x in r] for r in m["Adel"]]
    apd = [[float(x) for x in r] for r in m["Apd"]]
    p1 = [[float(x) for x in r] for r in m["poly1"]]
    p2 = [[float(x) for x in r] for r in m["poly2"]]

    def quad(mat, a):
        return sum(mat[i][j] * a[i] * a[j] for i in range(3) for j in range(i, 3))

    def rhs(_t, v):
        g4, gl, gr, y, l1, l2, l3 = v
        a = (g4 * g4, gl * gl, gr * gr)
        y2 = y * y
        out = []
        for i, g in enumerate((g4, gl, gr)):
            two = sum(b2[i][j] * a[j] for j in range(3)) - cy[i] * y2
            out.append(g * a[i] * (b1[i] + two / K16) / K16)
        out.append(y * (cyf * y2 - (yg[0] * a[0] + yg[1] * a[1] + yg[2] * a[2])) / K16)
        m2 = (l1 * l1, l2 * l2, l3 * l3, l1 * l2, l1 * l3, l2 * l3)
        m3 = (l1 ** 3, l2 ** 3, l3 ** 3, l1 * l1 * l2, l1 * l1 * l3, l1 * l2 * l2, l2 * l2 * l3,
              l1 * l3 * l3, l2 * l3 * l3, l1 * l2 * l3)
        cp = c2p[0] * a[0] + c2p[1] * a[1] + c2p[2] * a[2]
        cd = c2d[0] * a[0] + c2d[1] * a[1] + c2d[2] * a[2]
        s1 = [sum(p1[k][i] * m2[i] for i in range(6)) for k in range(3)]
        s2 = [sum(p2[k][i] * m3[i] for i in range(10)) for k in range(3)]
        bl1 = s1[0] + 4.0 * y2l * y2 * l1 - box * y2 * y2 - 12.0 * cp * l1 + quad(ap, a)
        bl2 = s1[1] - 12.0 * cd * l2 + quad(ad, a)
        bl3 = s1[2] + l3 * (2.0 * y2l * y2 - 6.0 * (cp + cd)) + quad(apd, a)
        out.append((bl1 + s2[0] / K16) / K16)
        out.append((bl2 + s2[1] / K16) / K16)
        out.append((bl3 + s2[2] / K16) / K16)
        return out

    return rhs


def _ps_initial(sm_sol, t_ps: float, l_del0: float, l_pd0: float, lh_override=None) -> list[float]:
    """Tree matching at M_PS: alpha4 = alpha3, alphaL = alpha2, 1/alpha1 = 3/5/alphaR + 2/5/alpha4."""
    ysm = sm_sol.sol(t_ps)
    inv = [4.0 * PI / (float(ysm[i]) ** 2) for i in range(3)]
    inv_r = (5.0 * inv[0] - 2.0 * inv[2]) / 3.0
    if inv_r <= 0.0:
        raise RuntimeError("alpha_R matching impossible")
    lh = float(ysm[6]) if lh_override is None else float(lh_override)
    # V >= lPhi/4 phi^4 + lDel/4 chi^4 + lPD/4 phi^2 chi^2; tree matching lH = lPhi - lPD^2/(4 lDel)
    lphi = lh + (l_pd0 * l_pd0) / (4.0 * l_del0)
    return [math.sqrt(4.0 * PI / inv[2]), math.sqrt(4.0 * PI / inv[1]), math.sqrt(4.0 * PI / inv_r),
            float(ysm[3]), lphi, l_del0, l_pd0]


def _cutoff(_t, v):
    amax = max(v[0] * v[0], v[1] * v[1], v[2] * v[2]) / (4.0 * PI)
    qmax = max(abs(v[4]), abs(v[5]), abs(v[6]))
    return min(1.0 - amax, 4.0 * PI - qmax)


_cutoff.terminal = True
_cutoff.direction = -1


def _meet(_t, v):
    return 1.0 / (v[1] * v[1]) - 1.0 / (v[0] * v[0])


_meet.terminal = True
_meet.direction = -1


def _run_ps(rhs, x0, t0, t1, meet=False):
    events = [_cutoff, _meet] if meet else [_cutoff]
    return solve_ivp(rhs, (t0, t1), x0, method="DOP853", rtol=RTOL, atol=RTOL * 1e-2, events=events,
                     max_step=1.0)


def _unification_residual(rhs, sm_sol, t_ps):
    """Run from M_PS until alpha4^-1 = alphaL^-1; return (alpha4^-1 - alphaR^-1, t_U, state, cutoff_hit)."""
    x0 = _ps_initial(sm_sol, t_ps, DEFAULT_LDEL0, DEFAULT_LPD0)
    if 1.0 / x0[1] ** 2 - 1.0 / x0[0] ** 2 <= 0.0:
        return None
    s = _run_ps(rhs, x0, t_ps, math.log(M_PLANCK_RED), meet=True)
    if len(s.t_events[1]) == 0:
        return None
    tu = float(s.t_events[1][0])
    st = [float(z) for z in s.y_events[1][0]]
    r = 4.0 * PI * (1.0 / st[0] ** 2 - 1.0 / st[2] ** 2)
    return r, tu, st


def solve_ps_unification(name: str) -> dict:
    """Find all (M_PS, M_U) with alpha4 = alphaL = alphaR at M_U, M_PS in [1e6, 1e17] GeV."""
    m = ps_model(name)
    rhs = _ps_rhs_factory(m)
    _, sm0 = sm_flow(0.0, 0.0)
    lo, hi = math.log(1e6), math.log(1e17)
    nstep = 42
    grid = [lo + (hi - lo) * k / nstep for k in range(nstep + 1)]
    vals = []
    for t in grid:
        res = _unification_residual(rhs, sm0, t)
        vals.append(None if res is None else res[0])
    roots = []
    for k in range(nstep):
        va, vb = vals[k], vals[k + 1]
        if va is None or vb is None:
            continue
        if va == 0.0 or va * vb < 0.0:
            def f(t):
                rr = _unification_residual(rhs, sm0, t)
                if rr is None:
                    raise RuntimeError("lost unification")
                return rr[0]
            troot = brentq(f, grid[k], grid[k + 1], xtol=1e-13, rtol=1e-14, maxiter=200)
            rr = _unification_residual(rhs, sm0, troot)
            roots.append({"t_PS": troot, "t_U": rr[1], "state_U": rr[2], "residual": rr[0]})
    return {"roots": roots, "rhs": rhs}


def _w47_failure_mode_checks(name: str, rec: dict) -> dict:
    out = {}
    for mode in W47_FAILURE_MODES[name]:
        if mode == "fails_M_PS_ge_1e10":
            ok = rec["M_PS_GeV"] < M_PS_MIN_GEV
        elif mode == "breaches_tightened_ceiling":
            ok = rec["M_U_GeV"] >= rec["species"]["ceiling_alpha100p5_GeV"]
        elif mode == "plus2sigma_lH_negative_below_MPS":
            ok = rec["lH_below_MPS_plus2sigma"] <= 0.0
        elif mode == "central_lH_negative_below_MPS":
            ok = rec["lH_below_MPS_central"] <= 0.0
        elif mode == "M_U_below_superk_floor":
            ok = not rec["passes_superk_floor"]
        elif mode == "real_bidoublet_forces_yt_eq_yb":
            ok = not rec["splits_mt_mb"]
        elif mode == "DeltaR_landau_pole_for_lDel0_0p05":
            ok = all(not g["perturbative_to_MU"] for g in rec["scalar_quartic_grid"] if g["lDel0"] == 0.05)
        elif mode == "aux_S_DeltaR_nonperturbative_below_MP":
            aux = rec.get("auxiliary_S_diagnostic") or {}
            ok = bool(aux) and not aux.get("perturbative_to_MP", True)
        else:
            raise KeyError(mode)
        out[mode] = bool(ok)
    return out


def _audit_spectrum(name: str) -> dict:
    cfg = ps_spectra_constants()[name]
    m = ps_model(name)
    sol = solve_ps_unification(name)
    rhs = sol["rhs"]
    roots = [r for r in sol["roots"] if 1e7 < math.exp(r["t_PS"]) < math.exp(r["t_U"]) < M_PLANCK_RED]
    w47 = W47_RESULTS[name]
    rec: dict = {"description": cfg["description"], "n_roots_found": len(sol["roots"]),
                 "all_roots_M_PS_GeV": [math.exp(r["t_PS"]) for r in sol["roots"]]}
    rec["b1_4_L_R"] = [_f(x) for x in m["b1"]]
    rec["b2_4_L_R"] = [[_f(x) for x in r] for r in m["b2"]]
    rec["b1_exact"] = [_frac(x) for x in m["b1"]]
    rec["b2_exact"] = [[_frac(x) for x in r] for r in m["b2"]]
    rec["n_real_scalars"] = int(m["n_real_scalars"])
    c20, c100 = species_ceilings(m["W"])
    rec["species"] = {"W": int(m["W"]), "ceiling_alpha20p5_GeV": c20, "ceiling_alpha100p5_GeV": c100}
    rec["model_coefficients"] = {
        "yF_one_loop_cubic": _f(m["c_yF"]), "yF_projection_residual": _f(m["yF_proj_resid"]),
        "yF_gauge": [_f(x) for x in m["yF_gauge"]],
        "gauge_two_loop_yF_trace": [_f(x) for x in m["cyuk_gauge"]],
        "Y2S_per_leg": _f(m["y2s_leg"]), "yukawa_box": _f(m["box"]),
        "A_phi_upper": [[_f(x) for x in r] for r in m["Aphi"]],
        "A_delta_upper": [[_f(x) for x in r] for r in m["Adel"]],
        "A_portal_upper": [[_f(x) for x in r] for r in m["Apd"]],
        "C2_phi": [_f(x) for x in m["C2phi"]], "C2_delta": [_f(x) for x in m["C2del"]],
        "N_phi_real": int(m["N1"]), "N_delta_real": int(m["N2"]),
        "pure_scalar_one_loop": [[_f(x) for x in r] for r in m["poly1"]],
        "pure_scalar_two_loop": [[_f(x) for x in r] for r in m["poly2"]],
    }
    if not roots:
        rec["executed"] = False
        return rec
    # W47 picks the first converged seed; report the root nearest W47 and list all roots.
    best = min(roots, key=lambda r: abs(r["t_PS"] - math.log(w47["M_PS_GeV"])))
    t_ps, t_u, st = best["t_PS"], best["t_U"], best["state_U"]
    mps, mu = math.exp(t_ps), math.exp(t_u)
    au = st[0] ** 2 / (4.0 * PI)
    sk = superk_floor(au)
    _, sm0 = sm_flow(0.0, 0.0)
    _, smp2 = sm_flow(2.0, 0.0)
    lh0 = float(sm0.sol(t_ps)[6])
    lhp2 = float(smp2.sol(t_ps)[6])
    grid_rows = []
    any_ok = False
    for ld0 in GRID_LDEL0:
        for lpd0 in GRID_LPD0:
            s = _run_ps(rhs, _ps_initial(sm0, t_ps, ld0, lpd0), t_ps, t_u)
            reached = bool(s.status == 0)
            ok = bool(reached and float(np.min(s.y[4])) > 0.0 and float(np.min(s.y[5])) > 0.0
                      and float(np.max(np.abs(s.y[4:]))) < 4.0 * PI)
            any_ok = any_ok or ok
            grid_rows.append({"lDel0": ld0, "lPD0": lpd0, "perturbative_to_MU": reached,
                              "reached_GeV": math.exp(float(s.t[-1])), "lPhi_min": _f(np.min(s.y[4])),
                              "lDel_max": _f(np.max(s.y[5])), "lPD_max": _f(np.max(s.y[6])),
                              "scalar_ok_above_MPS": ok})
    aux = None
    if name == "PS2a_min_PhiR_DelR":
        s = _run_ps(rhs, _ps_initial(sm0, t_ps, 0.05, 0.05, lh_override=0.05), t_ps, math.log(M_PLANCK_RED))
        aux = {"with_aux_S_at_1e7_lH_below_MPS": 0.05, "perturbative_to_MP": bool(s.status == 0),
               "reached_GeV": math.exp(float(s.t[-1])), "lPhi_min_to_end": _f(np.min(s.y[4])),
               "lDel_max_to_end": _f(np.max(s.y[5])), "fails_realistic_mt_mb_splitting": True}
    s_def = _run_ps(rhs, _ps_initial(sm0, t_ps, DEFAULT_LDEL0, DEFAULT_LPD0), t_ps, t_u)
    passes_mps = bool(mps >= M_PS_MIN_GEV)
    passes_sk = bool(mu >= sk and mu >= SUPERK_ABS_FLOOR_GEV)
    passes_c20 = bool(mu < c20)
    passes_c100 = bool(mu < c100)
    passes_lh = bool(lh0 > 0.0 and lhp2 > 0.0)
    split = bool(cfg["splits_mt_mb"])
    full = bool(passes_mps and passes_sk and passes_c20 and passes_c100 and passes_lh and any_ok and split)
    inv_u = [4.0 * PI / st[i] ** 2 for i in range(3)]
    rec.update({
        "executed": True,
        "M_PS_GeV": mps, "M_U_GeV": mu, "alpha_U": au,
        "max_inv_alpha_residual": max(abs(inv_u[0] - inv_u[1]), abs(inv_u[0] - inv_u[2])),
        "superk_M_X_floor_GeV": sk,
        "tau_p_if_MX_eq_MU_yr": 1e34 * (0.04 / au) ** 2 * (mu / 1e16) ** 4,
        "lH_below_MPS_central": lh0, "lH_below_MPS_plus2sigma": lhp2,
        "yF_at_MU": st[3], "lPhi_at_MU_default": _f(s_def.y[4, -1]), "lDel_at_MU_default": _f(s_def.y[5, -1]),
        "lPD_at_MU_default": _f(s_def.y[6, -1]), "default_quartics_reached_MU": bool(s_def.status == 0),
        "scalar_quartic_grid": grid_rows,
        "passes_M_PS_ge_1e10": passes_mps, "passes_superk_floor": passes_sk,
        "passes_ceiling_20p5": passes_c20, "passes_ceiling_100p5": passes_c100,
        "passes_lH_below_MPS_2sigma": passes_lh, "any_scalar_grid_ok_to_MU": bool(any_ok),
        "splits_mt_mb": split, "full_pati_salam_pass": full, "auxiliary_S_diagnostic": aux,
    })
    rec["w47"] = {"M_PS_GeV": w47["M_PS_GeV"], "M_U_GeV": w47["M_U_GeV"], "alpha_U": w47["alpha_U"],
                  "lH_below_MPS_central": w47["lH_below_MPS_central"],
                  "lH_below_MPS_plus2sigma": w47["lH_below_MPS_plus2sigma"], "W": w47["W"]}
    rec["rel_diff_M_PS"] = abs(mps - w47["M_PS_GeV"]) / w47["M_PS_GeV"]
    rec["rel_diff_M_U"] = abs(mu - w47["M_U_GeV"]) / w47["M_U_GeV"]
    rec["rel_diff_alpha_U"] = abs(au - w47["alpha_U"]) / w47["alpha_U"]
    rec["abs_diff_lH_central"] = abs(lh0 - w47["lH_below_MPS_central"])
    rec["abs_diff_lH_plus2sigma"] = abs(lhp2 - w47["lH_below_MPS_plus2sigma"])
    rec["flags_agree_with_w47"] = {k: bool(rec[k] == v) for k, v in w47["flags"].items()}
    rec["b1_matches_w47"] = bool(max(abs(a - b) for a, b in zip(rec["b1_4_L_R"], w47["b1_4_L_R"])) < 1e-8)
    rec["failure_modes_confirmed"] = _w47_failure_mode_checks(name, rec)
    return rec


def ps_audit() -> dict:
    """Run the independent rebuild for all 7 spectra; return JSON-safe records, C1b flags and A11."""
    t0 = time.perf_counter()
    names = list(ps_spectra_constants())
    spectra = {n: _audit_spectrum(n) for n in names}
    executed = all(r.get("executed", False) for r in spectra.values())
    ex = [r for r in spectra.values() if r.get("executed")]
    joint = any(r["passes_M_PS_ge_1e10"] and r["passes_superk_floor"] and r["passes_ceiling_20p5"]
                and r["passes_ceiling_100p5"] and r["splits_mt_mb"] for r in ex)
    stab = any(r["passes_lH_below_MPS_2sigma"] and r["any_scalar_grid_ok_to_MU"] and r["splits_mt_mb"] for r in ex)
    any_all = any(r["full_pati_salam_pass"] for r in ex)
    fm = {n: r.get("failure_modes_confirmed", {}) for n, r in spectra.items()}
    out_tol = {n: bool((not r.get("executed")) or r["rel_diff_M_PS"] > PS_REL_TOL or r["rel_diff_M_U"] > PS_REL_TOL)
               for n, r in spectra.items()}
    none_conf = {n: bool(not any(v.values())) for n, v in fm.items()}
    a11 = {
        "cond_i_M_PS_or_M_U_outside_25pct": {"fires": any(out_tol.values()), "per_spectrum": out_tol},
        "cond_ii_no_listed_failure_mode_confirmed": {"fires": any(none_conf.values()), "per_spectrum": none_conf},
        "cond_iii_some_spectrum_passes_all": {"fires": bool(any_all)},
    }
    a11["A11_fires"] = bool(a11["cond_i_M_PS_or_M_U_outside_25pct"]["fires"]
                            or a11["cond_ii_no_listed_failure_mode_confirmed"]["fires"]
                            or a11["cond_iii_some_spectrum_passes_all"]["fires"])
    sk = _sunset_normalisation()
    fit = scalar_polynomial_fit()
    m_r, m_c = ps_model("PS2a_min_PhiR_DelR"), ps_model("PS3b_PhiC_ChiR_Sig15")
    m_x = ps_model("PS3_PhiR_ChiR")
    i3 = MONO3.index
    compare = {
        "yF_one_loop_cubic": {"w47": 8.0, "w48_real_bidoublet": _f(m_r["c_yF"]), "w48_complex_bidoublet": _f(m_c["c_yF"])},
        "lPhi_gauge_A_aLaR": {"w47": 0.75, "w48_real_bidoublet": _f(m_r["Aphi"][1][2]),
                              "w48_complex_bidoublet_O8_projected": _f(m_c["Aphi"][1][2])},
        "lPhi_yukawa_leg_x4": {"w47": 32.0, "w48_real": _f(4 * m_r["y2s_leg"]), "w48_complex": _f(4 * m_c["y2s_leg"])},
        "lPhi_yukawa_box": {"w47": 16.0, "w48_real": _f(m_r["box"]), "w48_complex_O8_projected": _f(m_c["box"])},
        "lDel_gauge_A_DeltaR_O60_projected": {"w47": [13.5, 18.0, 6.0],
                                              "w48": [_f(m_r["Adel"][0][0]), _f(m_r["Adel"][0][2]), _f(m_r["Adel"][2][2])]},
        "lDel_gauge_A_chiR_O16_projected": {"w47": [2.8125, 2.8125, 1.125],
                                            "w48": [_f(m_x["Adel"][0][0]), _f(m_x["Adel"][0][2]), _f(m_x["Adel"][2][2])]},
        "lPD_gauge_A_DeltaR_exact": {"w47": 4.5, "w48": _f(m_r["Apd"][2][2])},
        "lPD_gauge_A_chiR_exact": {"w47": 1.125, "w48": _f(m_x["Apd"][2][2])},
        "lPD_two_loop_l3cubed_N4_N60": {"w47": -70.0, "w48": _f(m_r["poly2"][2][i3((0, 0, 3))])},
        "lPD_two_loop_lDel_l3sq_N4_N60": {"w47": -372.0, "w48": _f(m_r["poly2"][2][i3((0, 1, 2))])},
        "w47_source": W47_QUARTIC_CONSTANTS,
    }
    return {
        "spectra": spectra,
        "c1b_flags": {"joint_gauge_unification_proton_and_species_safe": bool(joint),
                      "global_2loop_higgs_stability_2sigma_and_perturbative": bool(stab)},
        "pati_salam_2loop_audit_resolved": bool(executed and len(spectra) == 7),
        "executed_all_7": bool(executed and len(spectra) == 7),
        "failure_modes_confirmed": fm,
        "any_spectrum_passes_all": bool(any_all),
        "rel_diff_M_PS": {n: r.get("rel_diff_M_PS") for n, r in spectra.items()},
        "rel_diff_M_U": {n: r.get("rel_diff_M_U") for n, r in spectra.items()},
        "A11": a11,
        "loop_order": {"gauge": "two-loop incl. y_F trace", "yF": "one-loop complete",
                       "quartics": "one-loop complete + two-loop pure scalar",
                       "omitted": "two-loop gauge-scalar and Yukawa-scalar quartic terms; two-loop y_F"},
        "diagnostics": {"sunset_k": _f(sk["k"]), "sunset_k_spread_over_N": _f(sk["spread"]),
                        "scalar_poly_fit_resid": _f(fit["fit_resid"]),
                        "scalar_poly_validation_err": _f(fit["validation_err"])},
        "w47_vs_w48_quartic_sector": compare,
        "runtime_s": time.perf_counter() - t0,
    }


# ---------------------------------------------------------------------------
# 7. Self-test (< 10 s)
# ---------------------------------------------------------------------------
def _sm_top_yukawa_checks() -> dict:
    """SM third family top only: Q (3x2) + u^c (3), H complex doublet (4 real)."""
    mats = []
    # H_beta = (phi_{2beta} + i phi_{2beta+1})/sqrt2 ; L >= y Q^{c alpha} eps_{alpha beta} H^beta u^c_c
    eps = np.array([[0.0, 1.0], [-1.0, 0.0]])
    for k in range(4):
        beta, im = divmod(k, 2)
        coef = (1.0j if im else 1.0) / math.sqrt(2.0)
        y = np.zeros((9, 9), dtype=complex)
        for c in range(3):
            for al in range(2):
                if eps[al, beta] != 0.0:
                    i, j = c * 2 + al, 6 + c
                    y[i, j] += eps[al, beta] * coef
                    y[j, i] += eps[al, beta] * coef
        mats.append(y)
    c3 = np.array([4.0 / 3.0] * 9)
    c2 = np.array([0.75] * 6 + [0.0] * 3)
    return _yukawa_projections(mats, {"SU3": c3, "SU2": c2}, {"SU3": 8, "SU2": 3})


def _sm_higgs_gauge_projection() -> dict:
    """Real generators of H (1/2, 2) under U(1)_Y (GUT-normalised) x SU(2)_L."""
    su2 = [_realify(t) for t in _su2_spin(1)]
    ty = [_realify(math.sqrt(0.6) * 0.5 * np.eye(2, dtype=complex))]
    gens = {"U1": ty, "SU2": su2}
    return _gauge_quartic_projection(gens, [("U1", "U1"), ("SU2", "SU2")])


def selftest() -> dict:
    t0 = time.perf_counter()
    checks = {}
    sm = sm_gauge_coefficients()
    b1_ok = np.allclose(sm["b1"], [41.0 / 10.0, -19.0 / 6.0, -7.0], atol=1e-12)
    b2_ref = [[199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0], [9.0 / 10.0, 35.0 / 6.0, 12.0], [11.0 / 10.0, 9.0 / 2.0, -26.0]]
    checks["sm_gauge_coefficients"] = bool(b1_ok and np.allclose(sm["b2"], b2_ref, atol=1e-10))
    ps1 = gauge_coefficients(PS_GROUPS, list(PS_FERMIONS) + [_SCALAR_LIBRARY[s] for s in
                                                             ("Phi_R(1,2,2)", "Sigma_C(15,2,2)", "Delta_R(10b,1,3)")])
    checks["ps1_b1_equals_hand_value"] = bool(np.allclose(ps1["b1"], [-7.0 / 3.0, 11.0 / 6.0, 17.0 / 2.0], atol=1e-10))
    checks["ps1_counts"] = bool(ps1["n_real_scalars"] == 184 and ps1["n_weyl"] == 48)
    yk = _sm_top_yukawa_checks()
    checks["sm_top_yukawa_9_over_2"] = bool(abs(yk["c_yuk"] - 4.5) < 1e-12 and yk["proj_resid"] < 1e-12)
    checks["sm_top_Y2S_3"] = bool(abs(yk["y2s_per_leg"] - 3.0) < 1e-12)
    checks["sm_top_box_6"] = bool(abs(yk["box"] - 6.0) < 1e-12)
    checks["sm_top_gauge_trace_2_and_3half"] = bool(abs(yk["gauge_trace"]["SU3"] - 2.0) < 1e-12
                                                    and abs(yk["gauge_trace"]["SU2"] - 1.5) < 1e-12)
    hp = _sm_higgs_gauge_projection()
    checks["sm_higgs_gauge_A"] = bool(abs(hp["A"][("U1", "U1")] - 27.0 / 200.0) < 1e-12
                                      and abs(hp["A"][("U1", "SU2")] - 9.0 / 20.0) < 1e-12
                                      and abs(hp["A"][("SU2", "SU2")] - 9.0 / 8.0) < 1e-12
                                      and abs(hp["C2"]["SU2"] - 0.75) < 1e-12)
    su2h = {"SU2": [_realify(t) for t in _su2_spin(1)]}
    portal = _gauge_portal_projection(su2h, su2h, [("SU2", "SU2")])
    checks["two_doublet_portal_9_over_4"] = bool(abs(portal[("SU2", "SU2")] - 2.25) < 1e-12)
    sk = _sunset_normalisation()
    checks["sunset_k_independent_of_N"] = bool(abs(sk["spread"]) < 1e-9)
    c1, c2 = _scalar_polys_at(4, 1)
    i3 = MONO3.index
    i2 = MONO2.index
    lit = [
        abs(c1[0][i2((2, 0, 0))] - 24.0), abs(c1[0][i2((0, 0, 2))] - 0.5), abs(c1[1][i2((0, 2, 0))] - 18.0),
        abs(c1[1][i2((0, 0, 2))] - 2.0), abs(c1[2][i2((1, 0, 1))] - 12.0), abs(c1[2][i2((0, 1, 1))] - 6.0),
        abs(c1[2][i2((0, 0, 2))] - 4.0),
        abs(c2[0][i3((3, 0, 0))] + 312.0), abs(c2[0][i3((1, 0, 2))] + 5.0), abs(c2[0][i3((0, 0, 3))] + 2.0),
        abs(c2[1][i3((0, 3, 0))] + 204.0), abs(c2[1][i3((0, 1, 2))] + 20.0), abs(c2[1][i3((0, 0, 3))] + 8.0),
        abs(c2[2][i3((2, 0, 1))] + 60.0), abs(c2[2][i3((1, 0, 2))] + 72.0), abs(c2[2][i3((0, 0, 3))] + 10.5),
        abs(c2[2][i3((0, 1, 2))] + 36.0), abs(c2[2][i3((0, 2, 1))] + 30.0),
    ]
    checks["sm_plus_real_singlet_literature_coefficients"] = bool(max(lit) < 1e-8)
    fit = scalar_polynomial_fit()
    checks["scalar_poly_fit_exact"] = bool(fit["fit_resid"] < 1e-8 and fit["validation_err"] < 1e-7)
    gphi, zmap = _real_scalar_gens(PS_GROUPS, _SCALAR_LIBRARY["Phi_R(1,2,2)"])
    fc2, gd = _ps_fermion_c2()
    yp = _ps_yukawa_matrices(zmap)
    ypr = _yukawa_projections(yp, fc2, gd)
    checks["real_bidoublet_yF_equals_SM_with_equal_yukawas_8"] = bool(abs(ypr["c_yuk"] - 8.0) < 1e-12
                                                                      and ypr["proj_resid"] < 1e-12)
    mt, x0 = sm_inputs_at_mt(0.0, 0.0)
    checks["sm_matching_runs"] = bool(0.4 < x0[0] < 0.5 and 0.6 < x0[1] < 0.7)
    out = {"checks": checks, "all_pass": bool(all(checks.values())), "runtime_s": time.perf_counter() - t0}
    return out
