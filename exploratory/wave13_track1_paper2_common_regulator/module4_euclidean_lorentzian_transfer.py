#!/usr/bin/env python3
"""Wave 13 Track 1, Module 4: single-Hamiltonian Euclidean-Lorentzian transfer operator
T = exp(-dtau H_E - i dt H_L) for an interacting corner shape mode with the exact
common-regulator (Galerkin-Gaunt) couplings, plus a two-mode Gupta-Bleuler (Krein) toy.

Units hbar = omega = 1. Paper II's uniform corner charge H_C = nu a gives U = exp(-i t nu a)
and T = exp(-tau nu a) from the SAME charge; an area-window projector commutes with H_C, and the
packet psi(a) = sqrt(2 lam) exp(-lam a) has C_E(tau) = 2 lam / (2 lam + nu tau) with a Cauchy
reflection-positivity kernel. This module goes beyond that single uniform mode by adding the
axisymmetric l = 2 corner shape mode u = x P2(cos theta) with the exact cubic / quartic Gaunt
constants c3 = <P2^3> = 2/35, c4 = <P2^4> = 3/35 (complete) or 69/1225 (repeated band
projection at L = 2), on a truncated Fock space:

  H2 = diag(n + 1/2) (exact), H3 = c3 x^3, H4 = c4 x^4 (truncated products of a padded x),
  H_L = H2 + g3 H3 + g4 H4 (Lorentzian / full), H_E = H2 + g4 H4 (Euclidean, cubic dropped).

Sections
  A  single-Hamiltonian holomorphic semigroup T(z) = exp(-z (H_L - E0)), Re z >= 0: semigroup
     law, contraction, unitarity, positivity, reflection positivity, analytic continuation;
     Paper II area-packet positive control (Cauchy determinant, exact Fractions).
  B  two Hamiltonians: Lie-Trotter / Strang vs the joint exponential, log-log slopes 2 and 3,
     exact leading BCH coefficients, and the single-generator control (machine precision).
  C  unitarity and semigroup on constraint (area-window = spectral-window) slices: matched vs
     mismatched window generators; leakage ~ g3^2; quartic-only mismatch leaks at g3 = 0.
  D  ground energy vs Fock truncation: cubic-only and wrong-sign quartic unbounded below,
     complete / projected quartic converged; extended banded scan for the cubic runaway onset.
  E  Krein / Gupta-Bleuler two-mode model: J-self-adjoint positive control and three negative
     controls (constraint-violating frequencies, Hermitian-but-not-J-self-adjoint coupling,
     J-self-adjoint-but-non-Hermitian coupling with a Krein collision), plus the 3x3 Lean
     certificate cross-check (theorem krein3_block).

Scope: finite Fock truncations of a one-mode axisymmetric corner reduction and a two-mode
Gupta-Bleuler toy. Not a proof of reflection positivity, unitarity or constraint closure for
gravity.
"""

from __future__ import annotations

import sys
from pathlib import Path

PKG_DIR = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(PKG_DIR))
import track1_common as tc  # noqa: E402  (sets thread limits and disables bytecode first)

import math  # noqa: E402
import time  # noqa: E402
from fractions import Fraction  # noqa: E402
from typing import Any, Callable, Dict, List, Sequence, Tuple  # noqa: E402

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402
import scipy.sparse as sps  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402

OUT_JSON = PKG_DIR / "module4_results.json"
F = Fraction

# ----------------------------------------------------------------------------------------------
# Exact common-regulator constants
# ----------------------------------------------------------------------------------------------
C3_EXACT = F(2, 35)
C4_COMPLETE_EXACT = F(3, 35)
C4_PROJECTED_EXACT = F(69, 1225)
C4_DEFECT_EXACT = F(36, 1225)
C4_WRONG_SIGN_EXACT = F(-3, 35)

C3 = float(C3_EXACT)
C4_COMPLETE = float(C4_COMPLETE_EXACT)
C4_PROJECTED = float(C4_PROJECTED_EXACT)
C4_WRONG_SIGN = float(C4_WRONG_SIGN_EXACT)

G3_DEFAULT = 0.3
G4_DEFAULT = 1.0
N_FOCK_DEFAULT = 80
N_FOCK_CHECK = 100
N_FOCK_BCH = 20
FOCK_PAD = 8
SEED = 20261202


# ----------------------------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------------------------
class Checks:
    """Named pass/fail records with the tolerance used."""

    def __init__(self) -> None:
        self.items: Dict[str, Dict[str, Any]] = {}

    def le(self, name: str, value: float, tol: float) -> bool:
        ok = bool(float(value) <= tol)
        self.items[name] = {"value": float(value), "relation": "<=", "tol": float(tol), "pass": ok}
        return ok

    def ge(self, name: str, value: float, tol: float) -> bool:
        ok = bool(float(value) >= tol)
        self.items[name] = {"value": float(value), "relation": ">=", "tol": float(tol), "pass": ok}
        return ok

    def near(self, name: str, value: float, target: float, tol: float) -> bool:
        ok = bool(abs(float(value) - target) < tol)
        self.items[name] = {"value": float(value), "relation": "abs(value-target)<tol",
                            "target": float(target), "tol": float(tol), "pass": ok}
        return ok

    def flag(self, name: str, cond: bool, note: str) -> bool:
        ok = bool(cond)
        self.items[name] = {"relation": "boolean", "note": note, "pass": ok}
        return ok

    def all_pass(self) -> bool:
        return all(v["pass"] for v in self.items.values())

    def failed(self) -> List[str]:
        return [k for k, v in self.items.items() if not v["pass"]]


def herm(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


def opnorm(a: np.ndarray) -> float:
    return float(np.linalg.norm(a, 2))


def loglog_slope(x: Sequence[float], y: Sequence[float]) -> float:
    return float(np.polyfit(np.log(np.asarray(x, float)), np.log(np.asarray(y, float)), 1)[0])


def comm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def as_complex_list(z: np.ndarray) -> List[complex]:
    return [complex(v) for v in np.asarray(z).ravel()]


# ----------------------------------------------------------------------------------------------
# One-mode Fock-space model
# ----------------------------------------------------------------------------------------------
def fock_ops(n_fock: int, pad: int = FOCK_PAD) -> Dict[str, Any]:
    """x built on a padded space of size n_fock + pad; x^3, x^4 truncated AFTER the product, so
    their matrix elements inside the kept block are exact. H2 = diag(n + 1/2) exactly."""
    m = n_fock + pad
    a = np.diag(np.sqrt(np.arange(1, m, dtype=float)), 1)
    x = (a + a.T) / math.sqrt(2.0)
    x2 = x @ x
    x3 = herm((x2 @ x)[:n_fock, :n_fock])
    x4 = herm((x2 @ x2)[:n_fock, :n_fock])
    h2 = np.diag(np.arange(n_fock, dtype=float) + 0.5)
    return {"N": n_fock, "H2": h2, "x3": x3, "x4": x4}


def hamiltonians(ops: Dict[str, Any], g3: float = G3_DEFAULT, g4: float = G4_DEFAULT,
                 c4: float = C4_COMPLETE) -> Tuple[np.ndarray, np.ndarray]:
    """Returns (H_E, H_L) with H_E = H2 + g4 c4 x^4 and H_L = H_E + g3 c3 x^3."""
    h_e = herm(ops["H2"] + g4 * c4 * ops["x4"])
    h_l = herm(h_e + g3 * C3 * ops["x3"])
    return h_e, h_l


def x_power_band_diagonals(n_fock: int, k3: float, k4: float) -> np.ndarray:
    """Upper banded storage (bandwidth 4) of H2 + k3 x^3 + k4 x^4 from closed-form matrix
    elements: <n|x^4|n> = (6n^2+6n+3)/4, <n+2|x^4|n> = (4n+6) sqrt((n+1)(n+2))/4,
    <n+4|x^4|n> = sqrt((n+1)..(n+4))/4, <n+1|x^3|n> = 3 (n+1)^(3/2) / 2^(3/2),
    <n+3|x^3|n> = sqrt((n+1)(n+2)(n+3)) / 2^(3/2)."""
    n = np.arange(n_fock, dtype=float)
    ab = np.zeros((5, n_fock))
    ab[4] = n + 0.5 + k4 * 0.25 * (6.0 * n * n + 6.0 * n + 3.0)
    m = n[:-1]
    ab[3, 1:] = k3 * 2.0 ** -1.5 * 3.0 * (m + 1.0) ** 1.5
    m = n[:-2]
    ab[2, 2:] = k4 * 0.25 * (4.0 * m + 6.0) * np.sqrt((m + 1.0) * (m + 2.0))
    m = n[:-3]
    ab[1, 3:] = k3 * 2.0 ** -1.5 * np.sqrt((m + 1.0) * (m + 2.0) * (m + 3.0))
    m = n[:-4]
    ab[0, 4:] = k4 * 0.25 * np.sqrt((m + 1.0) * (m + 2.0) * (m + 3.0) * (m + 4.0))
    return ab


def band_to_dense(ab: np.ndarray) -> np.ndarray:
    n = ab.shape[1]
    out = np.diag(ab[4].copy())
    for k in range(1, 5):
        out += np.diag(ab[4 - k, k:], k) + np.diag(ab[4 - k, k:], -k)
    return out


def lowest_eig_banded_certified(ab: np.ndarray) -> Dict[str, Any]:
    """Lowest eigenvalue of a symmetric banded matrix.

    1. Bracket: banded-Cholesky bisection between the Gershgorin lower bound and H[0,0]
       (H - s is positive definite iff s < E0), to a relative width 1e-6.
    2. Refine: sparse shift-invert Lanczos with the shift just below the certified lower bracket,
       so the returned eigenvalue is the one nearest the shift, i.e. the lowest.
    3. Certify: H - (w - delta) is positive definite and H - (w + delta) is not, with
       delta = max(1e-9 max(1, |w|), 64 eps ||H||_Gershgorin) (Cholesky roundoff floor)."""
    n = ab.shape[1]
    diag = ab[4]
    offs = [ab[4 - k, k:] for k in range(1, 5)]
    rowsum = np.zeros(n)
    for k, o in enumerate(offs, start=1):
        rowsum[:-k] += np.abs(o)
        rowsum[k:] += np.abs(o)
    gersh = float(np.min(diag - rowsum))
    norm_bound = float(np.max(np.abs(diag) + rowsum))

    def is_pd(shift: float) -> bool:
        sh = ab.copy()
        sh[4] = sh[4] - shift
        try:
            sla.cholesky_banded(sh, lower=False, check_finite=False)
            return True
        except np.linalg.LinAlgError:
            return False

    lo, hi = gersh - 1.0, float(diag[0])
    n_bisect = 0
    while hi - lo > 1e-6 * max(1.0, abs(lo)) and n_bisect < 200:
        mid = 0.5 * (lo + hi)
        if is_pd(mid):
            lo = mid
        else:
            hi = mid
        n_bisect += 1
    mat = sps.diags([diag] + offs + offs, [0, 1, 2, 3, 4, -1, -2, -3, -4], format="csc")
    sigma = lo - 1e-3 * max(1.0, abs(lo))
    vals, vecs = spla.eigsh(mat, k=1, sigma=sigma, which="LM", tol=1e-14)
    w = float(vals[0])
    v = vecs[:, 0]
    resid = float(np.linalg.norm(mat @ v - w * v))
    delta = max(1e-9 * max(1.0, abs(w)), 64.0 * np.finfo(float).eps * norm_bound)
    return {"E0": w, "residual": resid, "gershgorin_lower_bound": gersh, "norm_bound": norm_bound,
            "bracket": [lo, hi], "bisection_steps": n_bisect, "delta": delta,
            "in_bracket": bool(lo - 1e-9 * max(1.0, abs(lo)) <= w <= hi + 1e-9 * max(1.0, abs(hi))),
            "certified_lowest": bool(is_pd(w - delta) and not is_pd(w + delta))}


# ----------------------------------------------------------------------------------------------
# Constants
# ----------------------------------------------------------------------------------------------
def section_constants(fast: bool) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    assert C4_PROJECTED_EXACT + C4_DEFECT_EXACT == C4_COMPLETE_EXACT
    missing = C4_DEFECT_EXACT / C4_COMPLETE_EXACT
    assert missing == F(12, 35)
    # Independent recomputation with the shared exact Legendre engine.
    p2 = tc.legendre_poly(2)
    p2sq = tc.poly_mul(p2, p2)
    c3_re = tc.poly_avg(tc.poly_mul(p2sq, p2))
    c4_re = tc.poly_avg(tc.poly_mul(p2sq, p2sq))
    proj = tc.band_project_poly(p2sq, 2)
    c4p_re = tc.poly_avg(tc.poly_mul(proj, proj))
    c3p_re = tc.poly_avg(tc.poly_mul(proj, p2))
    defect_re = tc.poly_avg(tc.poly_mul(tc.band_complement_poly(p2sq, 2),
                                        tc.band_complement_poly(p2sq, 2)))
    ck.flag("fraction_identity_69_plus_36_eq_3_35",
            C4_PROJECTED_EXACT + C4_DEFECT_EXACT == C4_COMPLETE_EXACT, "69/1225 + 36/1225 == 3/35")
    ck.flag("missing_fraction_eq_12_35", missing == F(12, 35), "(36/1225)/(3/35) == 12/35")
    ck.flag("recomputed_c3_complete", c3_re == C3_EXACT, "<P2^3> == 2/35 (exact)")
    ck.flag("recomputed_c3_projected", c3p_re == C3_EXACT, "<P2 P_2[P2^2]> == 2/35 (exact)")
    ck.flag("recomputed_c4_complete", c4_re == C4_COMPLETE_EXACT, "<P2^4> == 3/35 (exact)")
    ck.flag("recomputed_c4_projected", c4p_re == C4_PROJECTED_EXACT,
            "<(P_2[P2^2])^2> == 69/1225 (exact)")
    ck.flag("recomputed_c4_defect", defect_re == C4_DEFECT_EXACT,
            "<(Q_2[P2^2])^2> == 36/1225 (exact)")
    out = {
        "units": "hbar = omega = 1",
        "c3": {"fraction": C3_EXACT, "value": C3, "definition": "<P2^3>; complete and band-projected agree"},
        "c4_complete": {"fraction": C4_COMPLETE_EXACT, "value": C4_COMPLETE, "definition": "<P2^4>"},
        "c4_projected": {"fraction": C4_PROJECTED_EXACT, "value": C4_PROJECTED,
                         "definition": "<(P_2[P2^2])^2>, repeated band projection at L = 2"},
        "c4_defect": {"fraction": C4_DEFECT_EXACT, "value": float(C4_DEFECT_EXACT)},
        "c4_missing_fraction": {"fraction": missing, "value": float(missing)},
        "c4_wrong_sign": {"fraction": C4_WRONG_SIGN_EXACT, "value": C4_WRONG_SIGN,
                          "definition": "negative control"},
        "recomputed_with_exact_legendre_engine": {
            "c3": c3_re, "c3_projected": c3p_re, "c4_complete": c4_re, "c4_projected": c4p_re,
            "c4_defect": defect_re},
        "model": {
            "x": "(a + a^dag)/sqrt(2)", "p": "i (a^dag - a)/sqrt(2)",
            "H2": "diag(n + 1/2), exact", "H3": "c3 x^3", "H4": "c4 x^4",
            "H_L": "H2 + g3 H3 + g4 H4", "H_E": "H2 + g4 H4",
            "x_power_construction": f"x on a padded space of size N_fock + {FOCK_PAD}; product truncated to N_fock",
        },
        "run_config": {"fast": bool(fast), "g3_default": G3_DEFAULT, "g4_default": G4_DEFAULT,
                       "N_fock_default": N_FOCK_DEFAULT, "N_fock_check": N_FOCK_CHECK,
                       "N_fock_bch": N_FOCK_BCH, "seed": SEED},
        "checks": ck.items,
    }
    return out, ck


# ----------------------------------------------------------------------------------------------
# Section A: single-Hamiltonian holomorphic semigroup
# ----------------------------------------------------------------------------------------------
def psi_reflection_state(n_fock: int) -> np.ndarray:
    psi = np.zeros(n_fock, dtype=complex)
    psi[[0, 1, 3]] = 1.0
    return psi / np.linalg.norm(psi)


def section_single_hamiltonian(fast: bool) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    ops = fock_ops(N_FOCK_DEFAULT)
    _, h_l = hamiltonians(ops)
    evals, evecs = sla.eigh(herm(h_l))
    e0 = float(evals[0])
    n = h_l.shape[0]
    hs = h_l - e0 * np.eye(n)
    eye = np.eye(n)

    def t_of(z: complex) -> np.ndarray:
        return sla.expm(-z * hs.astype(complex))

    rng = np.random.default_rng(SEED)
    n_pairs = 8
    pairs = [(complex(rng.uniform(0.0, 1.0), rng.uniform(-1.5, 1.5)),
              complex(rng.uniform(0.0, 1.0), rng.uniform(-1.5, 1.5))) for _ in range(n_pairs)]
    semi = []
    contr = []
    unshift = []
    for z1, z2 in pairs:
        t1, t2, t12 = t_of(z1), t_of(z2), t_of(z1 + z2)
        semi.append(opnorm(t1 @ t2 - t12))
        for z, tz in ((z1, t1), (z2, t2), (z1 + z2, t12)):
            contr.append(abs(opnorm(tz) - 1.0))
            raw = sla.expm(-z * h_l.astype(complex))
            target = math.exp(-z.real * e0)
            unshift.append(abs(opnorm(raw) - target) / target)
    ck.le("semigroup_residual_max", max(semi), 1e-10)
    ck.le("contraction_shifted_norm_minus_1_max", max(contr), 1e-10)
    ck.le("unshifted_norm_vs_exp_minus_Re_z_E0_rel_max", max(unshift), 1e-10)

    t_list = [0.5, 1.0, 2.0, 4.0]
    unit = []
    for t in t_list:
        u = sla.expm(-1j * t * h_l)
        unit.append(opnorm(u.conj().T @ u - eye))
    ck.le("unitarity_defect_max", max(unit), 1e-10)

    tau_pos = [0.05, 0.2, 1.0, 3.0]
    min_eig_pos, herm_def = [], []
    for tau in tau_pos:
        tt = sla.expm(-tau * hs)
        herm_def.append(opnorm(tt - tt.T))
        min_eig_pos.append(float(sla.eigvalsh(herm(tt))[0]))
    ck.ge("positivity_min_eigenvalue_T_tau", min(min_eig_pos), -1e-14)
    ck.le("T_tau_hermiticity_defect_max", max(herm_def), 1e-12)

    psi = psi_reflection_state(n)
    taus_rp = np.linspace(0.0, 3.0, 8)
    g = np.zeros((8, 8), dtype=complex)
    for i in range(8):
        for j in range(i, 8):
            val = psi.conj() @ t_of(complex(taus_rp[i] + taus_rp[j])) @ psi
            g[i, j] = val
            g[j, i] = np.conj(val)
    w_n = np.abs(evecs.T @ psi) ** 2
    ex = evals - e0
    g_spec = np.array([[np.sum(w_n * np.exp(-(a + b) * ex)) for b in taus_rp] for a in taus_rp])
    g_eigs = sla.eigvalsh(herm(g))
    rp_rel = float(g_eigs[0] / g_eigs[-1])
    ck.ge("reflection_positivity_min_eig_over_max_eig", rp_rel, -1e-13)
    ck.le("reflection_gram_expm_vs_spectral_max", float(np.max(np.abs(g - g_spec))), 1e-10)
    ck.le("reflection_gram_imag_max", float(np.max(np.abs(g.imag))), 1e-12)

    tau_grid = [0.0, 0.25, 0.5, 1.0, 2.0]
    t_grid = np.linspace(-4.0, 4.0, 9)
    cz_res, cz_abs = [], []
    c_expm_list = []
    for tau in tau_grid:
        for t in t_grid:
            z = complex(tau, t)
            c_expm = complex(psi.conj() @ t_of(z) @ psi)
            c_spec = complex(np.sum(w_n * np.exp(-z * ex)))
            cz_res.append(abs(c_expm - c_spec))
            cz_abs.append(abs(c_expm))
            c_expm_list.append(c_expm)
    ck.le("analytic_continuation_expm_vs_spectral_max", max(cz_res), 1e-10)
    ck.le("correlation_modulus_max_minus_1", max(cz_abs) - 1.0, 1e-12)

    out = {
        "N_fock": n, "hamiltonian": "H_L = H2 + g3 c3 x^3 + g4 c4_complete x^4",
        "g3": G3_DEFAULT, "g4": G4_DEFAULT, "E0": e0, "lowest_levels": evals[:6],
        "norm_H_L": opnorm(h_l),
        "semigroup_pairs": [{"z1": a, "z2": b} for a, b in pairs],
        "semigroup_residual_per_pair": semi,
        "semigroup_residual_max": max(semi),
        "contraction_shifted_norm_minus_1_max": max(contr),
        "unshifted_norm_rel_residual_max": max(unshift),
        "unitarity_times": t_list, "unitarity_defect": unit,
        "positivity_taus": tau_pos, "positivity_min_eigenvalue": min_eig_pos,
        "T_tau_hermiticity_defect": herm_def,
        "reflection_state": "(|0> + |1> + |3>)/sqrt(3)",
        "reflection_taus": taus_rp, "reflection_gram_eigenvalues": g_eigs,
        "reflection_gram_min_over_max": rp_rel,
        "analytic_continuation_tau_grid": tau_grid, "analytic_continuation_t_grid": t_grid,
        "correlation_C_z_expm": c_expm_list,
        "analytic_continuation_residual_max": max(cz_res),
        "checks": ck.items,
    }
    return out, ck


def exact_det_fraction(mat: List[List[Fraction]]) -> Fraction:
    a = [row[:] for row in mat]
    n = len(a)
    det = F(1)
    for c in range(n):
        piv = next(r for r in range(c, n) if a[r][c] != 0)
        if piv != c:
            a[c], a[piv] = a[piv], a[c]
            det = -det
        det *= a[c][c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            for k in range(c, n):
                a[r][k] -= f * a[c][k]
    return det


def section_area_packet(fast: bool) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    lam, nu = 1.0, 1.0
    a_max, panels, per = 40.0, 40, 20
    xg, wg = np.polynomial.legendre.leggauss(per)
    edges = np.linspace(0.0, a_max, panels + 1)
    nodes = np.concatenate([0.5 * (b - a) * xg + 0.5 * (b + a) for a, b in zip(edges[:-1], edges[1:])])
    weights = np.concatenate([0.5 * (b - a) * wg for a, b in zip(edges[:-1], edges[1:])])
    psi2 = 2.0 * lam * np.exp(-2.0 * lam * nodes)
    norm_res = abs(float(np.sum(weights * psi2)) - 1.0)
    taus = np.linspace(0.0, 5.0, 21)
    ce_num = np.array([np.sum(weights * psi2 * np.exp(-nu * t * nodes)) for t in taus])
    ce_ana = 2.0 * lam / (2.0 * lam + nu * taus)
    ts = np.linspace(-5.0, 5.0, 21)
    cl_num = np.array([np.sum(weights * psi2 * np.exp(-1j * nu * t * nodes)) for t in ts])
    cl_ana = 2.0 * lam / (2.0 * lam + 1j * nu * ts)
    ck.le("packet_normalization_residual", norm_res, 1e-13)
    ck.le("C_E_quadrature_vs_closed_form_max", float(np.max(np.abs(ce_num - ce_ana))), 1e-12)
    ck.le("C_L_quadrature_vs_closed_form_max", float(np.max(np.abs(cl_num - cl_ana))), 1e-12)

    taus_c = [F(0), F(3, 10), F(4, 5), F(3, 2), F(5, 2)]
    lam_f, nu_f = F(1), F(1)
    xs = [lam_f + nu_f * t for t in taus_c]
    n = len(xs)
    kern_exact = [[2 * lam_f / (xi + xj) for xj in xs] for xi in xs]
    det_exact = exact_det_fraction(kern_exact)
    num = (2 * lam_f) ** n
    for i in range(n):
        for j in range(i + 1, n):
            num *= (xs[i] - xs[j]) ** 2
    den = F(1)
    for xi in xs:
        for xj in xs:
            den *= xi + xj
    det_closed = num / den
    assert det_exact == det_closed
    ck.flag("cauchy_det_exact_equals_closed_form", det_exact == det_closed,
            "exact Fraction determinant equals (2lam)^n prod_{i<j}(x_i-x_j)^2 / prod_{i,j}(x_i+x_j)")
    ck.flag("cauchy_det_positive", det_exact > 0, "closed-form determinant > 0")
    tf = np.array([float(t) for t in taus_c])
    kern_num = np.array([[np.sum(weights * psi2 * np.exp(-nu * (a + b) * nodes)) for b in tf] for a in tf])
    sign, logdet = np.linalg.slogdet(kern_num)
    det_num = float(sign * math.exp(logdet))
    det_rel = abs(det_num - float(det_closed)) / float(det_closed)
    kern_eigs = sla.eigvalsh(herm(kern_num))
    ck.le("cauchy_det_quadrature_vs_closed_rel", det_rel, 1e-8)
    ck.ge("cauchy_kernel_quadrature_det_sign", float(sign), 1.0)
    ck.ge("cauchy_kernel_min_eig", float(kern_eigs[0]), 1e-15)

    # Area window commutes with the corner charge (multiplication operators on the grid).
    h_c = np.diag(nu * nodes)
    win = np.diag(((nodes >= 1.0) & (nodes <= 3.0)).astype(float))
    ck.le("area_window_commutator_norm", opnorm(comm(h_c, win)), 0.0)

    out = {
        "lam": lam, "nu": nu, "quadrature": f"composite Gauss-Legendre on [0, {a_max}], {panels} x {per} nodes",
        "tau": taus, "C_E_quadrature": ce_num, "C_E_closed_form": ce_ana,
        "t": ts, "C_L_quadrature": as_complex_list(cl_num), "C_L_closed_form": as_complex_list(cl_ana),
        "cauchy_taus": taus_c, "cauchy_x": xs,
        "cauchy_det_exact": det_exact, "cauchy_det_closed_form": det_closed,
        "cauchy_det_closed_form_float": float(det_closed), "cauchy_det_quadrature": det_num,
        "cauchy_det_rel_residual": det_rel, "cauchy_kernel_eigenvalues": kern_eigs,
        "checks": ck.items,
    }
    return out, ck


# ----------------------------------------------------------------------------------------------
# Section B: two Hamiltonians, exact BCH scaling
# ----------------------------------------------------------------------------------------------
def bch_errors(h_e: np.ndarray, h_l: np.ndarray, ds: np.ndarray) -> Dict[str, np.ndarray]:
    e_lt, e_s, nrm = [], [], []
    for d in ds:
        a = -d * h_e.astype(complex)
        b = -1j * d * h_l
        tj = sla.expm(a + b)
        ea, ea2, eb = sla.expm(a), sla.expm(0.5 * a), sla.expm(b)
        e_lt.append(opnorm(ea @ eb - tj))
        e_s.append(opnorm(ea2 @ eb @ ea2 - tj))
        nrm.append(opnorm(tj))
    return {"lt": np.array(e_lt), "s": np.array(e_s), "norm": np.array(nrm)}


def section_bch(fast: bool) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    ops = fock_ops(N_FOCK_BCH)
    h_e, h_l = hamiltonians(ops)
    h3 = C3 * ops["x3"]
    h4 = C4_COMPLETE * ops["x4"]
    ds = np.logspace(-4.0, -1.0, 13)
    cm = comm(h_e, h_l)
    cm_norm = opnorm(cm)
    cm_formula = G3_DEFAULT * comm(ops["H2"] + G4_DEFAULT * h4, h3)
    ck.le("commutator_formula_rel_residual", opnorm(cm - cm_formula) / cm_norm, 1e-13)
    _, h_l2 = hamiltonians(ops, g3=2.0 * G3_DEFAULT)
    lin = opnorm(comm(h_e, h_l2) - 2.0 * cm) / cm_norm
    ck.le("commutator_linearity_in_g3_rel_residual", lin, 1e-13)
    strang_op = comm(h_l, comm(h_l, h_e)) / 12.0 + 1j * comm(h_e, comm(h_e, h_l)) / 24.0
    strang_norm = opnorm(strang_op)

    errs = bch_errors(h_e, h_l, ds)
    ctrl = bch_errors(h_l, h_l, ds)
    ratio_lt = errs["lt"] / (0.5 * ds ** 2 * cm_norm)
    ratio_s = errs["s"] / (ds ** 3 * strang_norm)
    norm_hl = opnorm(h_l)
    dh = ds * norm_hl
    clean = dh <= 0.06
    n_clean = int(np.sum(clean))
    ck.ge("clean_range_point_count", n_clean, 4)
    s_lt = loglog_slope(ds[clean], errs["lt"][clean])
    s_s = loglog_slope(ds[clean], errs["s"][clean])
    ck.near("slope_lie_trotter", s_lt, 2.0, 0.05)
    ck.near("slope_strang", s_s, 3.0, 0.1)
    ck.near("bch_ratio_lie_trotter_at_smallest_d", float(ratio_lt[0]), 1.0, 1e-2)
    ck.near("bch_ratio_strang_at_smallest_d", float(ratio_s[0]), 1.0, 1e-2)
    s_ratio_def = loglog_slope(ds[clean], np.abs(1.0 - ratio_lt[clean]))
    ck.near("bch_ratio_defect_slope_lie_trotter", s_ratio_def, 1.0, 0.05)
    lin_fit = np.polyfit(ds[clean], ratio_lt[clean], 1)
    ck.near("bch_ratio_lie_trotter_linear_extrapolation_to_d0", float(lin_fit[1]), 1.0, 1e-3)
    rel_ctrl_lt = ctrl["lt"] / ctrl["norm"]
    rel_ctrl_s = ctrl["s"] / ctrl["norm"]
    ck.le("single_H_lie_trotter_rel_max", float(np.max(rel_ctrl_lt)), 1e-12)
    ck.le("single_H_strang_rel_max", float(np.max(rel_ctrl_s)), 1e-12)
    ck.ge("two_H_lie_trotter_over_single_H_at_smallest_d", float(errs["lt"][0] / max(ctrl["lt"][0], 1e-300)), 1e3)

    # Sensitivity of the ratio at the smallest d to the truncation (ratio - 1 ~ d ||H_L||).
    sens = []
    for n_b in ([16, 20, 24, 30, 40] if not fast else [16, 20, 40]):
        o2 = fock_ops(n_b)
        he2, hl2 = hamiltonians(o2)
        cn2 = opnorm(comm(he2, hl2))
        e2 = bch_errors(he2, hl2, ds[:1])
        r2 = float(e2["lt"][0] / (0.5 * ds[0] ** 2 * cn2))
        nh2 = opnorm(hl2)
        sens.append({"N_fock": n_b, "norm_H_L": nh2, "commutator_norm": cn2, "ratio_at_smallest_d": r2,
                     "one_minus_ratio_over_d_norm_H_L": (1.0 - r2) / (ds[0] * nh2)})

    out = {
        "N_fock": N_FOCK_BCH,
        "N_fock_note": ("chosen so that d ||H_L||_2 is about 0.01 at the smallest d; the BCH ratio approaches 1 "
                        "linearly in d ||H_L||, see bch_ratio_sensitivity_to_N_fock"),
        "splitting": "A = -d H_E, B = -i d H_L; T_joint = expm(A+B); T_LT = expm(A) expm(B); "
                     "T_S = expm(A/2) expm(B) expm(A/2)",
        "delta": ds, "err_lie_trotter": errs["lt"], "err_strang": errs["s"],
        "err_single_H_lie_trotter": ctrl["lt"], "err_single_H_strang": ctrl["s"],
        "norm_T_joint": errs["norm"],
        "bch_ratio_lie_trotter": ratio_lt, "bch_ratio_strang": ratio_s,
        "bch_ratio_definitions": {
            "lie_trotter": "||T_LT - T_joint|| / (0.5 d^2 ||[H_E, H_L]||)",
            "strang": "||T_S - T_joint|| / (d^3 ||[H_L,[H_L,H_E]]/12 + i [H_E,[H_E,H_L]]/24||)"},
        "slope_lie_trotter": s_lt, "slope_strang": s_s,
        "slope_fit_range": {"criterion": "d ||H_L||_2 <= 0.06", "n_points": n_clean,
                            "d_max": float(ds[clean].max())},
        "commutator_norm": cm_norm, "commutator_formula": "[H_E, H_L] = g3 [H2 + g4 H4, H3]",
        "strang_bch_operator_norm": strang_norm,
        "norm_H_L": norm_hl, "norm_H_E": opnorm(h_e),
        "d_times_norm_H_L_at_largest_d": float(ds[-1] * norm_hl),
        "d_times_norm_H_L_at_smallest_d": float(ds[0] * norm_hl),
        "bch_ratio_defect_slope": s_ratio_def,
        "bch_ratio_linear_extrapolation_to_d0": float(lin_fit[1]),
        "bch_ratio_sensitivity_to_N_fock": sens,
        "checks": ck.items,
    }
    return out, ck


# ----------------------------------------------------------------------------------------------
# Section C: constraint (area-window) slices
# ----------------------------------------------------------------------------------------------
def leakage_series(evals_l: np.ndarray, evecs_l: np.ndarray, window: np.ndarray, psi: np.ndarray,
                   ts: np.ndarray) -> np.ndarray:
    coeff = evecs_l.conj().T @ psi
    phases = np.exp(-1j * np.outer(evals_l, ts)) * coeff[:, None]
    states = evecs_l @ phases
    inside = window.conj().T @ states
    return 1.0 - np.sum(np.abs(inside) ** 2, axis=0)


def spectral_fn(evals: np.ndarray, evecs: np.ndarray, vals: np.ndarray) -> np.ndarray:
    return (evecs * vals[None, :]) @ evecs.conj().T


def window_of(h_gen: np.ndarray, k: int = 3) -> Tuple[np.ndarray, np.ndarray]:
    _, v = sla.eigh(herm(h_gen))
    w = v[:, :k].astype(complex)
    return w, w[:, 0].copy()


def slice_case_metrics(h_l: np.ndarray, h_gen: np.ndarray, ts: np.ndarray) -> Dict[str, Any]:
    el, vl = sla.eigh(herm(h_l))
    w, psi = window_of(h_gen)
    leak = leakage_series(el, vl, w, psi, ts)
    pi = w @ w.conj().T
    unit = {}
    for t in (1.0, 3.0):
        u = spectral_fn(el, vl, np.exp(-1j * t * el))
        pup = pi @ u @ pi
        unit[str(t)] = opnorm(pup.conj().T @ pup - pi)
    t1, t2 = 0.5, 0.7
    u1, u2, u12 = (spectral_fn(el, vl, np.exp(-1j * s * el)) for s in (t1, t2, t1 + t2))
    semi_l = opnorm(pi @ u1 @ pi @ u2 @ pi - pi @ u12 @ pi)
    e0 = el[0]
    eu1, eu2, eu12 = (spectral_fn(el, vl, np.exp(-s * (el - e0))) for s in (t1, t2, t1 + t2))
    semi_e = opnorm(pi @ eu1 @ pi @ eu2 @ pi - pi @ eu12 @ pi)
    return {"leak": leak, "max_leak": float(np.max(leak)), "min_leak": float(np.min(leak)),
            "slice_unitarity_defect": unit, "slice_semigroup_defect_lorentzian": semi_l,
            "slice_semigroup_defect_euclidean": semi_e,
            "window_commutator_norm": opnorm(comm(h_l, pi))}


def section_constraint_slices(fast: bool, n_fock: int = N_FOCK_DEFAULT) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    ops = fock_ops(n_fock)
    ts = np.linspace(0.0, 10.0, 201)
    h_e, h_l = hamiltonians(ops)
    cases = {"matched": h_l, "mismatched_E": h_e, "mismatched_free": ops["H2"]}
    res = {k: slice_case_metrics(h_l, hg, ts) for k, hg in cases.items()}
    ck.le("matched_max_abs_leakage", max(abs(res["matched"]["max_leak"]), abs(res["matched"]["min_leak"])), 1e-12)
    ck.le("matched_slice_unitarity_defect_max", max(res["matched"]["slice_unitarity_defect"].values()), 1e-12)
    ck.le("matched_slice_semigroup_defect_lorentzian", res["matched"]["slice_semigroup_defect_lorentzian"], 1e-12)
    ck.le("matched_slice_semigroup_defect_euclidean", res["matched"]["slice_semigroup_defect_euclidean"], 1e-12)
    for k in ("mismatched_E", "mismatched_free"):
        ck.ge(f"{k}_max_leakage", res[k]["max_leak"], 1e-6)
        ck.ge(f"{k}_slice_unitarity_defect_at_t3", res[k]["slice_unitarity_defect"]["3.0"], 1e-6)
        ck.ge(f"{k}_slice_semigroup_defect_lorentzian", res[k]["slice_semigroup_defect_lorentzian"], 1e-6)
        ck.ge(f"{k}_slice_semigroup_defect_euclidean", res[k]["slice_semigroup_defect_euclidean"], 1e-8)

    g3s = np.logspace(-3.0, -0.5, 8)
    m_match, m_e, m_free = [], [], []
    w_e, psi_e = window_of(h_e)
    w_f, psi_f = window_of(ops["H2"])
    for g3 in g3s:
        _, hl = hamiltonians(ops, g3=float(g3))
        el, vl = sla.eigh(herm(hl))
        w_m, psi_m = window_of(hl)
        m_match.append(float(np.max(np.abs(leakage_series(el, vl, w_m, psi_m, ts)))))
        m_e.append(float(np.max(leakage_series(el, vl, w_e, psi_e, ts))))
        m_free.append(float(np.max(leakage_series(el, vl, w_f, psi_f, ts))))
    slope_all = loglog_slope(g3s, m_e)
    small = g3s <= 0.1
    slope_small = loglog_slope(g3s[small], np.array(m_e)[small])
    ck.le("g3_scan_matched_max_leakage", max(m_match), 1e-12)
    ck.near("leakage_slope_vs_g3_mismatched_E_small_g3", slope_small, 2.0, 0.05)
    ck.near("leakage_slope_vs_g3_mismatched_E_all_points", slope_all, 2.0, 0.1)
    _, hl0 = hamiltonians(ops, g3=0.0)
    el0, vl0 = sla.eigh(herm(hl0))
    free_at_0 = float(np.max(leakage_series(el0, vl0, w_f, psi_f, ts)))
    e_at_0 = float(np.max(np.abs(leakage_series(el0, vl0, w_e, psi_e, ts))))
    ck.ge("mismatched_free_leakage_at_g3_0", free_at_0, 1e-6)
    ck.le("mismatched_E_leakage_at_g3_0_is_matched", e_at_0, 1e-12)
    ck.ge("H4_H2_commutator_norm", opnorm(comm(ops["H2"], ops["x4"])), 1.0)

    out = {
        "N_fock": n_fock,
        "identification": ("A = A0 + 8 pi G R H_gen (affine), so area windows are spectral windows of H_gen; "
                           "evolution always by H_L"),
        "window": "spectral projector onto the lowest 3 eigenvectors of H_gen; psi = lowest eigenvector of H_gen",
        "cases": {"matched": "H_gen = H_L", "mismatched_E": "H_gen = H_E (no cubic)",
                  "mismatched_free": "H_gen = H2"},
        "g3": G3_DEFAULT,
        "max_leak_default_g3": {k: v["max_leak"] for k, v in res.items()},
        "slice_unitarity_defect": {k: v["slice_unitarity_defect"] for k, v in res.items()},
        "slice_semigroup_defect_lorentzian_t1_0p5_t2_0p7": {k: v["slice_semigroup_defect_lorentzian"] for k, v in res.items()},
        "slice_semigroup_defect_euclidean_t1_0p5_t2_0p7": {k: v["slice_semigroup_defect_euclidean"] for k, v in res.items()},
        "window_commutator_norm_with_H_L": {k: v["window_commutator_norm"] for k, v in res.items()},
        "g3_values": g3s, "max_leak_matched": m_match, "max_leak_mismatched_E": m_e,
        "max_leak_mismatched_free": m_free,
        "leakage_slope_vs_g3_mismatched_E_all": slope_all,
        "leakage_slope_vs_g3_mismatched_E_small_g3": slope_small,
        "mismatched_free_max_leak_at_g3_0": free_at_0,
        "mismatched_E_max_leak_at_g3_0": e_at_0,
        "t": ts, "leak_t_matched": res["matched"]["leak"], "leak_t_mismatched_E": res["mismatched_E"]["leak"],
        "leak_t_mismatched_free": res["mismatched_free"]["leak"],
        "checks": ck.items,
    }
    return out, ck


# ----------------------------------------------------------------------------------------------
# Section D: ground energy vs truncation
# ----------------------------------------------------------------------------------------------
def section_ground_energy(fast: bool) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    n_list = [10, 20, 30, 40, 60, 80, 100, 120, 160]
    g3, g4 = G3_DEFAULT, G4_DEFAULT
    k3 = g3 * C3
    labels = {"E0_cubic_only": 0.0, "E0_complete_quartic": g4 * C4_COMPLETE,
              "E0_projected_quartic": g4 * C4_PROJECTED, "E0_wrong_sign_quartic": g4 * C4_WRONG_SIGN}
    tab: Dict[str, List[float]] = {k: [] for k in labels}
    for n in n_list:
        ops = fock_ops(n)
        for k, k4 in labels.items():
            h = herm(ops["H2"] + k3 * ops["x3"] + k4 * ops["x4"])
            tab[k].append(float(sla.eigvalsh(h)[0]))
    arr = {k: np.array(v) for k, v in tab.items()}
    ns = np.array(n_list, float)

    # Cross-check the closed-form band elements against the padded dense products.
    ops160 = fock_ops(160)
    band_res = max(
        float(np.max(np.abs(band_to_dense(x_power_band_diagonals(160, k3, k4))
                            - herm(ops160["H2"] + k3 * ops160["x3"] + k4 * ops160["x4"]))))
        for k4 in labels.values())
    ck.le("closed_form_band_vs_padded_dense_max", band_res, 1e-9)
    ops_pad = fock_ops(60, pad=16)
    ops_std = fock_ops(60)
    pad_res = max(float(np.max(np.abs(ops_pad["x3"] - ops_std["x3"]))),
                  float(np.max(np.abs(ops_pad["x4"] - ops_std["x4"]))))
    ck.le("padding_8_vs_16_x_power_max", pad_res, 1e-10)

    for k in ("E0_complete_quartic", "E0_projected_quartic"):
        ck.le(f"{k}_converged_160_vs_120", abs(arr[k][-1] - arr[k][-2]), 1e-9)
    e_comp, e_proj = float(arr["E0_complete_quartic"][-1]), float(arr["E0_projected_quartic"][-1])
    ck.ge("complete_minus_projected_E0", e_comp - e_proj, 1e-3)

    ws = arr["E0_wrong_sign_quartic"]
    ck.flag("wrong_sign_strictly_decreasing", bool(np.all(np.diff(ws) < 0)), "E0 decreases at every N_max")
    p_ws = loglog_slope(ns[-4:], -ws[-4:])
    p_ws_edge = loglog_slope(ns[-4:], ns[-4:] - ws[-4:])
    # Spec-grid fit (N_max = 80..160): finite-N edge corrections (largest zero of the truncated x
    # lies below sqrt(2N) by O(N^(-1/6))) bias the local exponent upward; the asymptotic exponent is
    # tested on the extended grid below.
    ck.near("wrong_sign_exponent_last4", p_ws, 2.0, 0.15)

    cub = arr["E0_cubic_only"]
    # Bender-Wu series for x^2/2 + k x^3: E0 = 1/2 - 11/8 k^2 - 465/32 k^4 - 39709/128 k^6 - ...
    bw = 0.5 - 11.0 / 8.0 * k3 ** 2 - 465.0 / 32.0 * k3 ** 4
    bw6 = bw - 39709.0 / 128.0 * k3 ** 6
    plateau_spread = float(np.max(cub[3:]) - np.min(cub[3:]))
    spec_grid_runaway = bool(cub[-1] < cub[3] - 1e-6)
    ck.le("cubic_only_plateau_vs_bender_wu_k6", abs(float(cub[-1]) - bw6), 1e-9)
    ck.le("cubic_only_plateau_vs_bender_wu_k4", abs(float(cub[-1]) - bw), 2e-8)

    # Extended banded scan (cubic runaway onset lies beyond the spec grid).
    n_ext = [160, 320, 640, 1280, 2560, 5120, 10240, 20480, 40960]
    ext: Dict[str, List[Dict[str, Any]]] = {k: [] for k in labels}
    for n in n_ext:
        for k, k4 in labels.items():
            ext[k].append(lowest_eig_banded_certified(x_power_band_diagonals(n, k3, k4)))
    ext_e0 = {k: np.array([r["E0"] for r in v]) for k, v in ext.items()}
    ck.flag("extended_scan_all_certified_lowest",
            all(r["certified_lowest"] for v in ext.values() for r in v),
            "banded Cholesky: H - (E0 - delta) positive definite and H - (E0 + delta) not")
    ck.le("extended_scan_eigsh_residual_max_rel",
          max(r["residual"] / max(1.0, abs(r["E0"])) for v in ext.values() for r in v), 1e-8)
    ck.le("extended_vs_dense_at_160_max",
          max(abs(ext_e0[k][0] - arr[k][-1]) for k in labels), 1e-9)
    for k in ("E0_complete_quartic", "E0_projected_quartic"):
        ck.le(f"{k}_extended_scan_max_deviation_from_N160", float(np.max(np.abs(ext_e0[k] - arr[k][-1]))), 1e-9)
    ne = np.array(n_ext, float)
    ce = ext_e0["E0_cubic_only"]
    onset_idx = int(np.argmax(ce < bw6 - 1e-6))
    after = ce[onset_idx:]
    ck.flag("cubic_only_runaway_on_extended_grid", bool(ce[-1] < -1e3 and np.all(np.diff(after) < 0)),
            "E0 strictly decreasing after onset and below -1e3 at the largest N")
    p_cub_raw = loglog_slope(ne[-4:], -ce[-4:])
    p_cub_edge = loglog_slope(ne[-4:], ne[-4:] - ce[-4:])
    local_raw = np.diff(np.log(-ce[onset_idx + 1:])) / np.diff(np.log(ne[onset_idx + 1:]))
    semiclassical = (k3 * (2.0 * ne) ** 1.5 - ne)
    sc_ratio = float(-ce[-1] / semiclassical[-1])
    ck.near("cubic_only_edge_corrected_exponent_last4", p_cub_edge, 1.5, 0.05)
    ck.flag("cubic_only_raw_local_exponents_decrease_toward_1p5",
            bool(np.all(np.diff(local_raw) < 0) and local_raw[-1] > 1.5),
            "local log-log slopes of -E0 decrease monotonically and stay above 1.5")
    ck.near("cubic_only_semiclassical_edge_ratio_at_largest_N", sc_ratio, 1.0, 0.02)
    we = ext_e0["E0_wrong_sign_quartic"]
    p_ws_ext_edge = loglog_slope(ne[-4:], ne[-4:] - we[-4:])
    p_ws_ext_raw = loglog_slope(ne[-4:], -we[-4:])
    local_ws = np.diff(np.log(-we)) / np.diff(np.log(ne))
    ck.near("wrong_sign_extended_edge_corrected_exponent_last4", p_ws_ext_edge, 2.0, 0.02)
    ck.near("wrong_sign_extended_raw_exponent_last4", p_ws_ext_raw, 2.0, 0.05)

    observations = [
        ("Spec grid N_max <= 160: the cubic-only ground energy does NOT run away for g3 = 0.3 (g3 c3 = "
         f"{k3:.6f}); it sits on the metastable plateau {float(cub[-1]):.12f} (spread over N_max >= 40: "
         f"{plateau_spread:.1e}), matching the Bender-Wu series 1/2 - 11/8 k^2 - 465/32 k^4 - 39709/128 k^6."),
        (f"Extended banded scan: runaway onset between N_max = {n_ext[onset_idx - 1]} and {n_ext[onset_idx]}; "
         "semiclassical edge estimate E0 ~ N - k (2N)^(3/2) (state pushed to the truncation edge x = -sqrt(2N)). "
         f"Raw last-4 exponent of -E0 is {p_cub_raw:.3f} (still approaching 1.5 from above because of the -N "
         f"harmonic edge cost); the edge-corrected exponent of (N - E0) is {p_cub_edge:.4f}."),
        (f"Wrong-sign quartic runs away already on the spec grid (raw last-4 exponent {p_ws:.3f}, biased above 2 by "
         f"finite-N edge corrections); extended grid last-4 exponents: raw {p_ws_ext_raw:.4f}, edge-corrected "
         f"{p_ws_ext_edge:.4f}. Complete and projected quartic stay converged to 1e-9 out to the largest extended N."),
    ]
    out = {
        "g3": g3, "g4": g4, "k3_eff": k3,
        "N_max": n_list,
        "E0_cubic_only": arr["E0_cubic_only"], "E0_complete_quartic": arr["E0_complete_quartic"],
        "E0_projected_quartic": arr["E0_projected_quartic"], "E0_wrong_sign_quartic": arr["E0_wrong_sign_quartic"],
        "E0_complete_converged": e_comp, "E0_projected_converged": e_proj,
        "E0_complete_minus_projected": e_comp - e_proj,
        "complete_160_minus_120": float(arr["E0_complete_quartic"][-1] - arr["E0_complete_quartic"][-2]),
        "projected_160_minus_120": float(arr["E0_projected_quartic"][-1] - arr["E0_projected_quartic"][-2]),
        "wrong_sign_exponent_last4": p_ws,
        "wrong_sign_edge_corrected_exponent_last4_informational": p_ws_edge,
        "wrong_sign_spec_grid_note": ("spec-grid exponents exceed 2 by about 0.1 because the truncated-x edge sits "
                                      "below sqrt(2N) by O(N^(-1/6)); the extended grid gives 2.00 (see extended_scan)"),
        "cubic_only_spec_grid_runaway_visible": spec_grid_runaway,
        "cubic_only_spec_grid_plateau_spread_N_ge_40": plateau_spread,
        "cubic_only_bender_wu_k4": bw, "cubic_only_bender_wu_k6": bw6,
        "extended_scan": {
            "method": "closed-form band elements, sparse shift-invert Lanczos, banded-Cholesky certificate",
            "N_max": n_ext,
            "E0_cubic_only": ext_e0["E0_cubic_only"], "E0_wrong_sign_quartic": ext_e0["E0_wrong_sign_quartic"],
            "E0_complete_quartic": ext_e0["E0_complete_quartic"], "E0_projected_quartic": ext_e0["E0_projected_quartic"],
            "cubic_only_onset_between": [n_ext[onset_idx - 1], n_ext[onset_idx]],
            "cubic_only_raw_exponent_last4": p_cub_raw,
            "cubic_only_edge_corrected_exponent_last4": p_cub_edge,
            "cubic_only_raw_local_exponents": local_raw,
            "cubic_only_semiclassical_ratio_at_largest_N": sc_ratio,
            "wrong_sign_edge_corrected_exponent_last4": p_ws_ext_edge,
            "wrong_sign_raw_exponent_last4": p_ws_ext_raw,
            "wrong_sign_raw_local_exponents": local_ws,
            "certificates": {k: [{"N": n, "certified_lowest": r["certified_lowest"], "residual": r["residual"]}
                                 for n, r in zip(n_ext, v)] for k, v in ext.items()},
        },
        "observations": observations,
        "checks": ck.items,
    }
    return out, ck


# ----------------------------------------------------------------------------------------------
# Section E: Krein / Gupta-Bleuler two-mode model
# ----------------------------------------------------------------------------------------------
def gb_space(n_tot: int) -> Dict[str, Any]:
    states = [(tot - n0, n0) for tot in range(n_tot + 1) for n0 in range(tot + 1)]
    idx = {s: i for i, s in enumerate(states)}
    dim = len(states)
    b_l = np.zeros((dim, dim))
    b_0 = np.zeros((dim, dim))
    for (nl, n0), i in idx.items():
        if nl > 0:
            b_l[idx[(nl - 1, n0)], i] = math.sqrt(nl)
        if n0 > 0:
            b_0[idx[(nl, n0 - 1)], i] = math.sqrt(n0)
    nl_arr = np.array([s[0] for s in states], float)
    n0_arr = np.array([s[1] for s in states], float)
    jm = np.diag((-1.0) ** n0_arr)
    c = b_l - b_0
    cdag = b_l.T + b_0.T
    vecs = [np.zeros(dim)]
    vecs[0][idx[(0, 0)]] = 1.0
    for _ in range(n_tot):
        vecs.append(cdag @ vecs[-1])
    closed = []
    for n in range(n_tot + 1):
        v = np.zeros(dim)
        for k in range(n + 1):
            v[idx[(n - k, k)]] = math.comb(n, k) * math.sqrt(math.factorial(k) * math.factorial(n - k))
        closed.append(v)
    closed_res = max(float(np.max(np.abs(a - b))) / max(1.0, float(np.max(np.abs(b))))
                     for a, b in zip(vecs, closed))
    q = np.column_stack([v / np.linalg.norm(v) for v in vecs])
    return {"states": states, "idx": idx, "dim": dim, "bL": b_l, "b0": b_0,
            "NL": np.diag(nl_arr), "N0": np.diag(n0_arr), "J": jm, "C": c, "phys_raw": vecs,
            "Q": q, "P": q @ q.T, "closed_form_residual": closed_res}


def section_krein(fast: bool) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    n_tot = 12
    sp_ = gb_space(n_tot)
    jm, c, q, p = sp_["J"], sp_["C"], sp_["Q"], sp_["P"]
    b_l, b_0 = sp_["bL"], sp_["b0"]
    dim = sp_["dim"]
    eye = np.eye(dim)
    idx = sp_["idx"]
    i10, i01 = idx[(1, 0)], idx[(0, 1)]
    v1 = sp_["phys_raw"][1].astype(complex)
    omega = 1.0

    def sharp(a: np.ndarray) -> np.ndarray:
        return jm @ a.conj().T @ jm

    def kn(v: np.ndarray) -> float:
        return float(np.real(v.conj() @ jm @ v))

    def expm_c(a: np.ndarray) -> np.ndarray:
        return sla.expm(a.astype(complex))

    ck.le("physical_basis_closed_form_residual", sp_["closed_form_residual"], 1e-12)
    c_phys = max(float(np.linalg.norm(c @ v) / np.linalg.norm(v)) for v in sp_["phys_raw"])
    # Exact statement: the coefficient of |n-1-k, k> in C v_n is
    # binom(n,k) sqrt(k! (n-k)! (n-k)) - binom(n,k+1) sqrt((k+1)! (n-k-1)! (k+1)); both radicands
    # are equal integers, so C v_n = 0 exactly.
    c_exact = all(
        math.comb(n, k) ** 2 * math.factorial(k) * math.factorial(n - k) * (n - k)
        == math.comb(n, k + 1) ** 2 * math.factorial(k + 1) * math.factorial(n - k - 1) * (k + 1)
        for n in range(1, n_tot + 1) for k in range(n))
    ck.flag("constraint_on_physical_basis_exact_integer_identity", c_exact,
            "binom(n,k)^2 k! (n-k)! (n-k) == binom(n,k+1)^2 (k+1)! (n-k-1)! (k+1) for all n <= N_tot")
    ck.le("constraint_on_physical_basis_rel_max", c_phys, 1e-14)
    ck.le("J_squared_minus_1", opnorm(jm @ jm - eye), 0.0)
    krein_gram_phys = q.T @ jm @ q

    # Positive control.
    h_gb = omega * (sp_["NL"] + sp_["N0"])
    pos: Dict[str, Any] = {}
    pos["J_H_J_minus_H"] = opnorm(jm @ h_gb @ jm - h_gb)
    pos["H_minus_H_dag"] = opnorm(h_gb - h_gb.conj().T)
    pos["commutator_H_C_plus_omega_C_rel"] = opnorm(comm(h_gb, c) + omega * c) / opnorm(c)
    zs = [0.5, complex(1.0, 0.7), complex(2.0, -1.3), complex(0.0, 2.5), complex(0.3, 4.0)]
    leak, gram_min, n_nonnull, null_max = [], [], [], []
    for z in zs:
        tz = expm_c(-z * h_gb)
        leak.append(opnorm((eye - p) @ tz @ p))
        tq = tz @ q
        kg = herm(tq.conj().T @ jm @ tq)
        ev = sla.eigvalsh(kg)
        gram_min.append(float(ev[0]))
        n_nonnull.append(int(np.sum(ev > 1e-12)))
        null_max.append(float(np.sort(np.abs(ev))[-2]))
    pos["slice_leakage_complex_z"] = leak
    pos["krein_gram_min_eig"] = gram_min
    pos["krein_gram_nonnull_count"] = n_nonnull
    pos["krein_gram_second_largest_abs_eig"] = null_max
    jun = []
    for t in (1.0, 3.0, 7.0):
        u = expm_c(-1j * t * h_gb)
        jun.append(opnorm(sharp(u) @ u - eye))
    pos["J_unitarity_defect_t_1_3_7"] = jun
    ck.le("pos_J_self_adjoint", pos["J_H_J_minus_H"], 0.0)
    ck.le("pos_hermitian", pos["H_minus_H_dag"], 0.0)
    ck.le("pos_commutator_H_C_eq_minus_omega_C_rel", pos["commutator_H_C_plus_omega_C_rel"], 1e-14)
    ck.le("pos_slice_leakage_max", max(leak), 1e-12)
    ck.ge("pos_krein_gram_min_eig", min(gram_min), -1e-12)
    ck.flag("pos_krein_gram_only_vacuum_nonnull", all(n == 1 for n in n_nonnull),
            "exactly one Krein Gram eigenvalue > 1e-12 (vacuum); all others null")
    ck.le("pos_krein_gram_null_eigs_max", max(null_max), 1e-12)
    ck.le("pos_J_unitarity_defect_max", max(jun), 1e-12)

    taus = np.linspace(0.0, 3.0, 61)
    kn_pos = np.array([kn(expm_c(-tau * h_gb) @ v1) for tau in taus])
    ck.le("pos_krein_norm_T_tau_v1_max_abs", float(np.max(np.abs(kn_pos))), 1e-14)

    # Negative control 1: constraint-violating frequencies.
    om_l, om_0 = 1.3, 1.0
    h1 = om_l * sp_["NL"] + om_0 * sp_["N0"]
    n1: Dict[str, Any] = {"omega_L": om_l, "omega_0": om_0}
    n1["J_H_J_minus_H"] = opnorm(jm @ h1 @ jm - h1)
    n1["commutator_H_C_plus_omega0_C"] = opnorm(comm(h1, c) + om_0 * c)
    kn_viol = np.array([kn(expm_c(-tau * h1) @ v1) for tau in taus])
    kn_viol_ana = np.exp(-2.0 * taus * om_l) - np.exp(-2.0 * taus * om_0)
    gmins, gdiag_res = [], []
    for tau in taus[1:]:
        tq = expm_c(-tau * h1) @ q
        kg = herm(tq.conj().T @ jm @ tq)
        gmins.append(float(sla.eigvalsh(kg)[0]))
        ana = ((np.exp(-2 * tau * om_l) - np.exp(-2 * tau * om_0)) / 2.0) ** np.arange(n_tot + 1)
        gdiag_res.append(float(np.max(np.abs(kg - np.diag(ana)))))
    t_l = np.linspace(0.0, 10.0, 101)
    cu_num, cu_ana, kn_lor, leak1 = [], [], [], []
    for t in t_l:
        u = expm_c(-1j * t * h1)
        w = u @ v1
        cu_num.append(float(np.linalg.norm(c @ w)))
        cu_ana.append(abs(np.exp(-1j * t * om_l) - np.exp(-1j * t * om_0)))
        kn_lor.append(kn(w))
    for t in (1.0, 3.0):
        leak1.append(opnorm((eye - p) @ expm_c(-1j * t * h1) @ p))
    n1.update({
        "krein_norm_T_tau_v1_residual_max": float(np.max(np.abs(kn_viol - kn_viol_ana))),
        "krein_norm_T_tau_v1_min": float(np.min(kn_viol)),
        "krein_gram_min_eig_over_tau": float(min(gmins)),
        "krein_gram_min_eig_at_tau_1": float(gmins[int(np.argmin(np.abs(taus[1:] - 1.0)))]),
        "krein_gram_vs_analytic_diag_residual_max": float(max(gdiag_res)),
        "t": t_l, "constraint_norm_U_t_v1": cu_num, "constraint_norm_U_t_v1_analytic": cu_ana,
        "constraint_norm_residual_max": float(np.max(np.abs(np.array(cu_num) - np.array(cu_ana)))),
        "constraint_norm_max": float(max(cu_num)),
        "krein_norm_U_t_v1_max_abs": float(np.max(np.abs(kn_lor))),
        "slice_leakage_lorentzian_t_1_3": leak1,
    })
    ck.ge("nc1_commutator_violation", n1["commutator_H_C_plus_omega0_C"], 0.1)
    ck.le("nc1_krein_norm_numeric_vs_analytic", n1["krein_norm_T_tau_v1_residual_max"], 1e-14)
    ck.le("nc1_krein_norm_negative", n1["krein_norm_T_tau_v1_min"], -1e-3)
    ck.le("nc1_krein_gram_min_eig_negative", n1["krein_gram_min_eig_over_tau"], -1e-3)
    ck.le("nc1_krein_gram_vs_analytic", n1["krein_gram_vs_analytic_diag_residual_max"], 1e-13)
    ck.le("nc1_constraint_norm_numeric_vs_analytic", n1["constraint_norm_residual_max"], 1e-12)
    ck.ge("nc1_constraint_norm_max", n1["constraint_norm_max"], 1.0)
    ck.le("nc1_lorentzian_krein_norm_stays_zero", n1["krein_norm_U_t_v1_max_abs"], 1e-14)
    ck.ge("nc1_slice_leakage_at_t3", leak1[1], 0.1)

    # Negative control 2: Hermitian, not J-self-adjoint.
    eps = 0.2
    kx = b_l.T @ b_0 + b_0.T @ b_l
    h2c = omega * (sp_["NL"] + sp_["N0"]) + eps * kx
    n2: Dict[str, Any] = {"eps": eps}
    n2["H_sharp_minus_H"] = opnorm(sharp(h2c) - h2c)
    n2["H_sharp_minus_H_analytic"] = 2.0 * eps * n_tot
    n2["H_minus_H_dag"] = opnorm(h2c - h2c.conj().T)
    n2["J_unitarity_defect"] = {}
    for t in (1.0, 3.0):
        u = expm_c(-1j * t * h2c)
        n2["J_unitarity_defect"][str(t)] = opnorm(sharp(u) @ u - eye)
    drift_v1, drift_e10, drift_e10_ana = [], [], []
    e10 = np.zeros(dim, dtype=complex)
    e10[i10] = 1.0
    for t in t_l:
        u = expm_c(-1j * t * h2c)
        drift_v1.append(kn(u @ v1) - kn(v1))
        drift_e10.append(kn(u @ e10))
        drift_e10_ana.append(math.cos(2.0 * eps * t))
    n2.update({
        "krein_norm_drift_v1_max_abs": float(np.max(np.abs(drift_v1))),
        "v1_is_eigenvector_residual": float(np.linalg.norm(h2c @ v1 - (omega + eps) * v1)),
        "krein_norm_U_t_e10": drift_e10, "krein_norm_U_t_e10_analytic": drift_e10_ana,
        "krein_norm_e10_residual_max": float(np.max(np.abs(np.array(drift_e10) - np.array(drift_e10_ana)))),
        "krein_norm_e10_drift_max": float(np.max(np.abs(np.array(drift_e10) - 1.0))),
        "commutator_H_C_plus_omega_minus_eps_C": opnorm(comm(h2c, c) + (omega - eps) * c),
        "slice_leakage_t_3": opnorm((eye - p) @ expm_c(-3j * h2c) @ p),
        "note": ("the physical states (b_L^dag + b_0^dag)^n|0> are eigenvectors of this coupling, so the Krein "
                 "norm of v1 does not drift and the slice is preserved; J-unitarity fails off the slice, e.g. "
                 "the positive-norm state |1,0> has Krein norm cos(2 eps t)"),
    })
    ck.near("nc2_H_sharp_minus_H_vs_2_eps_Ntot", n2["H_sharp_minus_H"], n2["H_sharp_minus_H_analytic"], 1e-10)
    ck.le("nc2_hermitian", n2["H_minus_H_dag"], 0.0)
    ck.ge("nc2_J_unitarity_defect_t1", n2["J_unitarity_defect"]["1.0"], 0.1)
    ck.ge("nc2_J_unitarity_defect_t3", n2["J_unitarity_defect"]["3.0"], 0.1)
    ck.le("nc2_e10_krein_norm_numeric_vs_analytic", n2["krein_norm_e10_residual_max"], 1e-12)
    ck.ge("nc2_e10_krein_norm_drift", n2["krein_norm_e10_drift_max"], 1.0)
    ck.le("nc2_v1_krein_drift_zero_as_eigenvector", n2["krein_norm_drift_v1_max_abs"], 1e-12)

    # Negative control 3: J-self-adjoint, non-Hermitian (Krein collision).
    ka = b_l.T @ b_0 - b_0.T @ b_l
    h3c = omega * (sp_["NL"] + sp_["N0"]) + eps * ka
    n3: Dict[str, Any] = {"eps": eps}
    n3["H_sharp_minus_H"] = opnorm(sharp(h3c) - h3c)
    n3["H_minus_H_dag"] = opnorm(h3c - h3c.conj().T)
    blk = h3c[np.ix_([i10, i01], [i10, i01])]
    ev1 = sla.eigvals(blk)
    ev1 = ev1[np.argsort(ev1.imag)]
    ev1_ana = np.array([omega - 1j * eps, omega + 1j * eps])
    n3["one_particle_block_eigenvalues"] = as_complex_list(ev1)
    n3["one_particle_block_eigenvalue_residual"] = float(np.max(np.abs(ev1 - ev1_ana)))
    t_g = np.linspace(0.0, 5.0, 26)
    nrm_full, nrm_1p = [], []
    for t in t_g:
        u = expm_c(-1j * t * h3c)
        nrm_full.append(opnorm(u))
        nrm_1p.append(opnorm(u[np.ix_([i10, i01], [i10, i01])]))
    rate_1p = float(np.polyfit(t_g, np.log(nrm_1p), 1)[0])
    rate_full = float(np.polyfit(t_g, np.log(nrm_full), 1)[0])
    n3.update({"t": t_g, "norm_U_t_full": nrm_full, "norm_U_t_one_particle": nrm_1p,
               "growth_rate_one_particle": rate_1p, "growth_rate_full_truncated": rate_full,
               "growth_rate_full_expected": eps * n_tot,
               "growth_note": "n-particle block has ||U|| = exp(n eps t) exactly; the untruncated space is unbounded"})
    t1 = expm_c(-1.0 * h3c)
    ev_t1 = sla.eigvals(t1)
    n3["T_tau1_hermiticity_defect"] = opnorm(t1 - t1.conj().T)
    n3["T_tau1_max_abs_imag_eig"] = float(np.max(np.abs(ev_t1.imag)))
    t10 = expm_c(-10.0 * h3c)
    blk10 = math.exp(10.0 * omega) * t10[np.ix_([i10, i01], [i10, i01])]
    n3["T_tau10_one_particle_rescaled_hermitian_part_min_eig"] = float(sla.eigvalsh(herm(blk10))[0])
    n3["T_tau10_one_particle_rescaled_hermitian_part_min_eig_analytic"] = math.cos(10.0 * eps)
    n3["T_tau10_full_hermitian_part_min_eig"] = float(sla.eigvalsh(herm(t10))[0])
    kn3 = np.array([kn(expm_c(-tau * h3c) @ v1) for tau in taus])
    kn3_ana = -2.0 * np.sin(2.0 * taus * eps) * np.exp(-2.0 * taus * omega)
    n3["krein_norm_T_tau_v1"] = kn3
    n3["krein_norm_T_tau_v1_analytic"] = kn3_ana
    n3["krein_norm_T_tau_v1_residual_max"] = float(np.max(np.abs(kn3 - kn3_ana)))
    n3["krein_norm_T_tau_v1_min"] = float(np.min(kn3))
    n3["slice_leakage_T_tau1"] = opnorm((eye - p) @ t1 @ p)
    ck.le("nc3_J_self_adjoint", n3["H_sharp_minus_H"], 1e-14)
    ck.ge("nc3_non_hermitian", n3["H_minus_H_dag"], 0.1)
    ck.le("nc3_one_particle_eigs_omega_pm_i_eps", n3["one_particle_block_eigenvalue_residual"], 1e-14)
    ck.near("nc3_growth_rate_one_particle_eq_eps", rate_1p, eps, 1e-9)
    ck.near("nc3_growth_rate_full_eq_Ntot_eps", rate_full, eps * n_tot, 1e-9)
    ck.ge("nc3_T_not_hermitian", n3["T_tau1_hermiticity_defect"], 1e-2)
    ck.ge("nc3_T_complex_spectrum", n3["T_tau1_max_abs_imag_eig"], 1e-2)
    ck.near("nc3_T_tau10_rescaled_hermitian_part_min_eig_vs_cos2",
            n3["T_tau10_one_particle_rescaled_hermitian_part_min_eig"], math.cos(10.0 * eps), 1e-10)
    ck.le("nc3_T_tau10_full_hermitian_part_negative", n3["T_tau10_full_hermitian_part_min_eig"], -1e-6)
    ck.le("nc3_krein_norm_numeric_vs_analytic", n3["krein_norm_T_tau_v1_residual_max"], 1e-14)
    ck.le("nc3_krein_norm_negative", n3["krein_norm_T_tau_v1_min"], -1e-3)
    ck.ge("nc3_slice_leakage", n3["slice_leakage_T_tau1"], 1e-2)

    # Lean certificate cross-check (theorem krein3_block).
    j3 = np.diag([1, 1, -1]).astype(np.int64)
    h3i = np.array([[2, 0, 0], [0, 3, 1], [0, -1, 3]], dtype=np.int64)
    h3bad = np.array([[2, 0, 0], [0, 3, 1], [0, 1, 3]], dtype=np.int64)
    sa = j3 @ h3i.T @ j3 - h3i
    sa_bad = j3 @ h3bad.T @ j3 - h3bad
    ev3 = sla.eigvals(h3i.astype(float))
    ev3 = ev3[np.lexsort((ev3.imag, ev3.real))]
    ev3_ana = np.array([2.0, 3.0 - 1j, 3.0 + 1j])
    evb = np.sort(sla.eigvals(h3bad.astype(float)).real)

    def block_disc(x: np.ndarray) -> int:
        return int((x[1, 1] + x[2, 2]) ** 2 - 4 * (x[1, 1] * x[2, 2] - x[1, 2] * x[2, 1]))

    lean = {
        "theorem": "krein3_block (wave13_track1_common_regulator_theorems.lean)",
        "H": h3i.tolist(), "J3": [1, 1, -1],
        "J3_HT_J3_minus_H_int_max_abs": int(np.max(np.abs(sa))),
        "J3_HT_J3_minus_H_norm": opnorm(sa.astype(float)),
        "J3_symmetric_check_int_max_abs": int(np.max(np.abs((j3 @ h3i).T - j3 @ h3i))),
        "eigenvalues": as_complex_list(ev3),
        "eigenvalue_residual": float(np.max(np.abs(ev3 - ev3_ana))),
        "block_discriminant": block_disc(h3i),
        "control_H_bad": h3bad.tolist(),
        "control_J3_HT_J3_minus_H_norm": opnorm(sa_bad.astype(float)),
        "control_eigenvalues": evb, "control_block_discriminant": block_disc(h3bad),
    }
    ck.flag("lean_H_is_J3_self_adjoint_exact_int", int(np.max(np.abs(sa))) == 0, "J3 H^T J3 == H (integers)")
    ck.le("lean_eigenvalues_2_and_3_pm_i", lean["eigenvalue_residual"], 1e-12)
    ck.flag("lean_block_discriminants", lean["block_discriminant"] == -4 and lean["control_block_discriminant"] == 4,
            "blockDisc H = -4, blockDisc H_bad = +4")
    ck.ge("lean_control_not_J3_self_adjoint", lean["control_J3_HT_J3_minus_H_norm"], 1.0)

    out = {
        "N_tot": n_tot, "aux_dim": dim,
        "basis": "auxiliary Fock states (n_L, n_0) with n_L + n_0 <= N_tot; all Hamiltonians conserve n_L + n_0",
        "krein_metric": "J = (-1)^N_0", "constraint": "C = b_L - b_0",
        "physical_states": "(b_L^dag + b_0^dag)^n |0>, n = 0..N_tot",
        "constraint_on_physical_basis_max": c_phys,
        "krein_gram_physical_basis_diag": np.diag(krein_gram_phys),
        "positive_control": pos,
        "negative_control_1_constraint_violating_frequencies": n1,
        "negative_control_2_hermitian_not_J_self_adjoint": n2,
        "negative_control_3_J_self_adjoint_non_hermitian": n3,
        "lean_krein3_cross_check": lean,
        "tau": taus,
        "krein_norm_positive_control": kn_pos,
        "krein_norm_constraint_violating": kn_viol,
        "krein_norm_constraint_violating_analytic": kn_viol_ana,
        "checks": ck.items,
    }
    return out, ck


# ----------------------------------------------------------------------------------------------
# Truncation convergence (N_fock = 80 vs 100)
# ----------------------------------------------------------------------------------------------
def key_numbers(n_fock: int) -> Dict[str, np.ndarray]:
    ops = fock_ops(n_fock)
    h_e, h_l = hamiltonians(ops)
    el, vl = sla.eigh(herm(h_l))
    ee = sla.eigvalsh(herm(h_e))
    psi = psi_reflection_state(n_fock)
    w_n = np.abs(vl.T @ psi) ** 2
    ex = el - el[0]
    taus = np.linspace(0.0, 3.0, 8)
    gram = np.array([[np.sum(w_n * np.exp(-(a + b) * ex)) for b in taus] for a in taus])
    zs = [complex(tau, t) for tau in (0.0, 0.25, 0.5, 1.0, 2.0) for t in np.linspace(-4.0, 4.0, 9)]
    cz = np.array([np.sum(w_n * np.exp(-z * ex)) for z in zs])
    ts = np.linspace(0.0, 10.0, 201)
    leaks = []
    for hg in (h_e, ops["H2"]):
        w, ps = window_of(hg)
        leaks.append(float(np.max(leakage_series(el, vl, w, ps, ts))))
    return {"E_L_low3": el[:3], "E_E_low3": ee[:3], "reflection_gram": gram.ravel(),
            "C_z_grid_re": cz.real, "C_z_grid_im": cz.imag, "max_leak_mismatched_E_free": np.array(leaks)}


def section_truncation(fast: bool) -> Tuple[Dict[str, Any], Checks]:
    ck = Checks()
    a = key_numbers(N_FOCK_DEFAULT)
    b = key_numbers(N_FOCK_CHECK)
    changes = {k: float(np.max(np.abs(a[k] - b[k]))) for k in a}
    mx = max(changes.values())
    cz_a = (a["C_z_grid_re"] + 1j * a["C_z_grid_im"]).reshape(5, 9)
    cz_b = (b["C_z_grid_re"] + 1j * b["C_z_grid_im"]).reshape(5, 9)
    per_tau = np.max(np.abs(cz_a - cz_b), axis=1)
    non_lor = max(v for k, v in changes.items() if not k.startswith("C_z_grid"))
    ck.le("max_abs_change_N80_vs_N100_all", mx, 1e-8)
    ck.le("max_abs_change_N80_vs_N100_euclidean_C_z_tau_ge_0p25", float(np.max(per_tau[1:])), 1e-12)
    ck.le("max_abs_change_N80_vs_N100_levels_gram_leakage", non_lor, 1e-11)
    out = {"N_fock": N_FOCK_DEFAULT, "N_fock_check": N_FOCK_CHECK,
           "key_numbers_N80": {k: v for k, v in a.items() if k in ("E_L_low3", "E_E_low3", "max_leak_mismatched_E_free")},
           "key_numbers_N100": {k: v for k, v in b.items() if k in ("E_L_low3", "E_E_low3", "max_leak_mismatched_E_free")},
           "max_abs_change_per_quantity": changes, "max_abs_change": mx,
           "C_z_change_per_tau": {"tau": [0.0, 0.25, 0.5, 1.0, 2.0], "max_abs_change": per_tau},
           "note": ("the largest change sits in the purely Lorentzian correlation C(i t), |t| <= 4, where weights "
                    "of order 1e-9 on unconverged high levels (n about 30-40) carry phases; any Euclidean damping "
                    "tau >= 0.25 suppresses it below 1e-13"),
           "checks": ck.items}
    return out, ck


# ----------------------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------------------
SCOPE_NOTE = (
    "Finite Fock truncations of a one-mode axisymmetric (l = 2) corner reduction with the exact common-regulator "
    "Gaunt couplings, and a two-mode Gupta-Bleuler toy with an indefinite Krein metric. The module checks algebraic "
    "consequences of using a single generator for Euclidean and Lorentzian evolution (holomorphic semigroup, "
    "reflection positivity, slice unitarity) and shows how two generators or constraint-violating terms break them. "
    "It is NOT a proof of reflection positivity, unitarity or constraint closure for gravity."
)


def run_module4(write_outputs: bool = True, log_decision: bool = False, fast: bool = False) -> Dict[str, Any]:
    t0 = time.time()
    sections: List[Tuple[str, Callable[[bool], Tuple[Dict[str, Any], Checks]]]] = [
        ("constants", section_constants),
        ("single_hamiltonian_semigroup", section_single_hamiltonian),
        ("paper2_area_packet_control", section_area_packet),
        ("two_hamiltonian_bch", section_bch),
        ("constraint_slices", section_constraint_slices),
        ("ground_energy_scan", section_ground_energy),
        ("krein_gupta_bleuler", section_krein),
        ("truncation_convergence", section_truncation),
    ]
    results: Dict[str, Any] = {}
    all_ok = True
    for name, fn in sections:
        out, ck = fn(fast)
        out["section_pass"] = ck.all_pass()
        out["failed_checks"] = ck.failed()
        results[name] = out
        all_ok = all_ok and ck.all_pass()
    payload: Dict[str, Any] = {
        "module": "module4_euclidean_lorentzian_transfer",
        "constants": results["constants"],
        "single_hamiltonian_semigroup": results["single_hamiltonian_semigroup"],
        "two_hamiltonian_bch": results["two_hamiltonian_bch"],
        "constraint_slices": results["constraint_slices"],
        "ground_energy_scan": results["ground_energy_scan"],
        "krein_gupta_bleuler": results["krein_gupta_bleuler"],
        "paper2_area_packet_control": results["paper2_area_packet_control"],
        "truncation_convergence": results["truncation_convergence"],
        "all_checks_pass": bool(all_ok),
        "runtime_seconds": 0.0,
        "scope_note": SCOPE_NOTE,
    }
    payload["runtime_seconds"] = float(time.time() - t0)
    if write_outputs:
        tc.save_json_strict(OUT_JSON, payload)
        reloaded = tc.load_json_strict(OUT_JSON)
        assert reloaded["module"] == payload["module"]
        bad = tc.scan_banned_tokens([Path(__file__), OUT_JSON])
        if bad:
            raise RuntimeError(f"banned token found in {bad}")
    if log_decision:
        bch = payload["two_hamiltonian_bch"]
        cs = payload["constraint_slices"]
        tc.append_decision(
            "wave13-track1-module4",
            "single-generator Euclidean-Lorentzian transfer checks recorded",
            "test Krein/reflection positivity, slice unitarity and BCH scaling with exact common-regulator couplings",
            f"slopes LT {bch['slope_lie_trotter']:.3f} S {bch['slope_strang']:.3f}; leakage slope "
            f"{cs['leakage_slope_vs_g3_mismatched_E_small_g3']:.3f}",
            f"all_checks_pass={payload['all_checks_pass']}",
        )
    return payload


def _summary(r: Dict[str, Any]) -> None:
    a = r["single_hamiltonian_semigroup"]
    b = r["two_hamiltonian_bch"]
    c = r["constraint_slices"]
    d = r["ground_energy_scan"]
    e = r["krein_gupta_bleuler"]
    g = r["paper2_area_packet_control"]
    print("module4_euclidean_lorentzian_transfer")
    print(f"  A: semigroup {a['semigroup_residual_max']:.2e}  unitarity {max(a['unitarity_defect']):.2e}  "
          f"RP min/max {a['reflection_gram_min_over_max']:.2e}  cont {a['analytic_continuation_residual_max']:.2e}")
    print(f"  area packet: C_E max res {max(abs(x - y) for x, y in zip(g['C_E_quadrature'], g['C_E_closed_form'])):.2e}  "
          f"Cauchy det rel {g['cauchy_det_rel_residual']:.2e}  det {g['cauchy_det_closed_form_float']:.4e}")
    print(f"  B: slope LT {b['slope_lie_trotter']:.4f}  slope S {b['slope_strang']:.4f}  "
          f"ratio LT(dmin) {b['bch_ratio_lie_trotter'][0]:.5f}  ratio S(dmin) {b['bch_ratio_strang'][0]:.5f}  "
          f"||[H_E,H_L]|| {b['commutator_norm']:.4f}  d||H_L||(dmax) {b['d_times_norm_H_L_at_largest_d']:.3f}  "
          f"single-H max {max(max(b['err_single_H_lie_trotter']), max(b['err_single_H_strang'])):.2e}")
    print(f"  C: max leak {c['max_leak_default_g3']}  slope(g3) small {c['leakage_slope_vs_g3_mismatched_E_small_g3']:.4f} "
          f"all {c['leakage_slope_vs_g3_mismatched_E_all']:.4f}  free@g3=0 {c['mismatched_free_max_leak_at_g3_0']:.3e}")
    x = d["extended_scan"]
    print(f"  D: E0(160) cubic {d['E0_cubic_only'][-1]:.10f} complete {d['E0_complete_converged']:.12f} "
          f"projected {d['E0_projected_converged']:.12f} wrong {d['E0_wrong_sign_quartic'][-1]:.3f}  "
          f"p_wrong {d['wrong_sign_exponent_last4']:.4f}  cubic ext raw {x['cubic_only_raw_exponent_last4']:.4f} "
          f"edge {x['cubic_only_edge_corrected_exponent_last4']:.4f} onset {x['cubic_only_onset_between']}")
    n1 = e["negative_control_1_constraint_violating_frequencies"]
    n3 = e["negative_control_3_J_self_adjoint_non_hermitian"]
    print(f"  E: NC1 Krein min {n1['krein_norm_T_tau_v1_min']:.4f} gram min {n1['krein_gram_min_eig_over_tau']:.4f}  "
          f"NC3 rates {n3['growth_rate_one_particle']:.6f} / {n3['growth_rate_full_truncated']:.6f}")
    print(f"  truncation max change {r['truncation_convergence']['max_abs_change']:.2e}")
    fails = {k: r[k]["failed_checks"] for k in r if isinstance(r[k], dict) and r[k].get("failed_checks")}
    print(f"  all_checks_pass {r['all_checks_pass']}  failed {fails}  runtime {r['runtime_seconds']:.2f} s")


if __name__ == "__main__":
    _summary(run_module4(write_outputs=True, log_decision=False))
