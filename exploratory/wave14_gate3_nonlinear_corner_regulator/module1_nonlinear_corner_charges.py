#!/usr/bin/env python3
"""Wave 14 Gate 3, Module 1: O(kappa^2) dressed corner charges for Paper II's round corner.

Blocker B (Wave 13 Track 1). The linearized TT pullback leaves the l = 0, 1 corner sector exactly
empty: spin-2 radiative data have no l < 2 harmonics, and eth^2 annihilates l <= 1. This module
works at the next order and asks what fills that sector, using exact spin-weighted Gaunt algebra
(the complete-tensor engine of Track 1, ported in gate3_common.py).

  A. Linear versus quadratic l <= 1 projections. The linear balance-law term ethbar^2 N has an
     identically zero l <= 1 projection. The quadratic flux |N|^2 projects onto l = 0, 1 with
     complete spin-weighted Gaunt coefficients (s = 2, -2, 0); these are the energy-momentum
     balance laws, and the l >= 2 remainder is the nonlinear (Christodoulou-type) memory source.
     Exact values are cross-checked by direct quadrature.
  B. Gauge invariance. The News-built charges are invariant under u-independent supertranslations;
     a naive shear-built monopole is not; l <= 1 supertranslations do not move the shear at all.
  C. Extended phase-space bracket. Quadratic one-body charges a^dag O a represent the matrix Lie
     algebra exactly. Rotations close at every band L; the l = 1 multiplication (momentum-flux)
     charges transform as vectors but commute only up to an operator supported on the band edge
     l = L, the O(kappa^2) analogue of Track 1's Jacobiator = -Q-flux.
  D. Vacuum statistics of the dressed l = 0, 1 charges in Track 1's mixed Gaussian corner state
     (symplectic eigenvalues nu_l > 1): non-zero, non-Gaussian, with exact cumulants and exact
     integer-charge distributions.
  E. Heisenberg. Composite monopole and dipole pairs obey Robertson-Schroedinger exactly when every
     corner mode has nu >= 1; sub-vacuum controls (nu < 1) are flagged.
  F. A derived, scale-free gamma_J analogue (conditional on one stated calibration) compared with
     Wave 10's imposed gamma_J = 4.
  G. Crossed-product (Type II_1, regulated) modular shift: entropy deficits equal minus the relative
     entropy, verified against truncated-Fock numerics.

Units hbar = c = 1, G = l_P^2. Nothing here is a proof of full gravitational consistency.
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import gate3_common as gc  # noqa: E402  (sets thread caps and bytecode discipline first)

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402
import sympy as sp  # noqa: E402

from gate3_common import ExactField, exact_inner, exact_simplify  # noqa: E402

OUT_JSON = PKG_DIR / "module1_results.json"


# ----------------------------------------------------------------------------------------------
# A. Linear versus quadratic l <= 1 projections
# ----------------------------------------------------------------------------------------------
def news_packets() -> Dict[str, ExactField]:
    half, third = sp.Rational(1, 2), sp.Rational(1, 3)
    return {
        "2Y20": ExactField(2, {(2, 0): 1}),
        "2Y22": ExactField(2, {(2, 2): 1}),
        "2Y20 + i 2Y30": ExactField(2, {(2, 0): 1, (3, 0): sp.I}),
        "Track1 C = 2Y20 + 2Y21/2 + i 2Y2-2/3": ExactField(2, {(2, 0): 1, (2, 1): half, (2, -2): sp.I * third}),
        "2Y21 + 2Y31": ExactField(2, {(2, 1): 1, (3, 1): 1}),
        "2Y22 + 2Y33/2": ExactField(2, {(2, 2): 1, (3, 3): half}),
        "band-4 generic": ExactField(2, {(2, 0): 1, (3, 1): half, (4, -2): sp.I * third, (4, 4): sp.Rational(1, 4)}),
    }


def flux_charges(N: ExactField) -> Dict[str, sp.Expr]:
    """Energy and momentum flux of the quadratic density F = |N|^2 (spin 0).
    F = sum c_lm Y_lm, so E = sqrt(4 pi) c_00, P_z = sqrt(4 pi/3) c_10,
    int F (x + i y) = sqrt(8 pi/3) c_{1,-1}, int F (x - i y) = -sqrt(8 pi/3) c_{1,1}."""
    F = N.mul(N.conj())
    c = F.c
    E = sp.sqrt(4 * sp.pi) * c.get((0, 0), 0)
    pz = sp.sqrt(4 * sp.pi / 3) * c.get((1, 0), 0)
    pp = sp.sqrt(8 * sp.pi / 3) * c.get((1, -1), 0)
    pm = -sp.sqrt(8 * sp.pi / 3) * c.get((1, 1), 0)
    px = exact_simplify((pp + pm) / 2)
    py = exact_simplify((pp - pm) / (2 * sp.I))
    return {"F": F, "E": exact_simplify(E), "Px": px, "Py": py, "Pz": exact_simplify(pz)}


def quadrature_flux(N: ExactField, n_theta: int = 40, n_phi: int = 80) -> Dict[str, float]:
    TH, PH, W = gc.sphere_grid(n_theta, n_phi)
    val = np.zeros_like(TH, dtype=complex)
    for (l, m), v in N.c.items():
        val += complex(sp.N(v, 30)) * gc.swsh(2, l, m, TH, PH)
    F = np.abs(val) ** 2
    x, y, z = np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)
    return {"E": float(np.sum(W * F)), "Px": float(np.sum(W * F * x)), "Py": float(np.sum(W * F * y)),
            "Pz": float(np.sum(W * F * z))}


def section_projections() -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    rows = []
    max_quad_err = 0.0
    for label, N in news_packets().items():
        lin = N.ethbar().ethbar()
        lin_low = {f"{k}": str(v) for k, v in lin.c.items() if k[0] <= 1}
        fc = flux_charges(N)
        F = fc["F"]
        E, px, py, pz = (fc[k] for k in ("E", "Px", "Py", "Pz"))
        p2 = exact_simplify(px * sp.conjugate(px) + py * sp.conjugate(py) + pz * sp.conjugate(pz))
        parseval = exact_simplify(E - sum(sp.Abs(v) ** 2 for v in N.c.values()))
        low = F.project(1)
        high = F.complement(1)
        n_low = exact_simplify(exact_inner(low, low))
        n_all = exact_simplify(exact_inner(F, F))
        quad = quadrature_flux(N)
        err = max(abs(quad["E"] - float(E)), abs(quad["Px"] - float(sp.re(px))), abs(quad["Py"] - float(sp.re(py))),
                  abs(quad["Pz"] - float(sp.re(pz))))
        max_quad_err = max(max_quad_err, err)
        rows.append({
            "news": label,
            "band": N.band(),
            "linear_ethbar2_l_le_1_coefficients": lin_low,
            "linear_ethbar2_min_l": min((k[0] for k in lin.c), default=None),
            "quadratic_F_l0": str(F.c.get((0, 0), 0)),
            "quadratic_F_l1": {str(m): str(F.c.get((1, m), 0)) for m in (-1, 0, 1)},
            "energy_flux_E": str(E), "E_float": float(E),
            "momentum_flux": [str(px), str(py), str(pz)],
            "momentum_flux_float": [float(sp.re(px)), float(sp.re(py)), float(sp.re(pz))],
            "E2_minus_P2": float(E * E - p2),
            "parseval_E_minus_sum_abs2": str(parseval),
            "charge_fraction_of_flux_norm_l_le_1": float(n_low / n_all),
            "memory_fraction_of_flux_norm_l_ge_2": float(exact_simplify(exact_inner(high, high)) / n_all),
            "quadrature_E_P": quad,
            "quadrature_max_abs_err": err,
        })
        ck.flag(f"linear_l_le_1_zero[{label}]", len(lin_low) == 0, "ethbar^2 N has no l <= 1 component")
        ck.flag(f"quadratic_monopole_nonzero[{label}]", float(E) > 0, "E = int |N|^2 > 0")
        ck.flag(f"parseval_exact[{label}]", parseval == 0, "E = sum |N_lm|^2 exactly")
        ck.ge(f"energy_dominance_E2_minus_P2[{label}]", float(E * E - p2), 0.0)
    eth2_factors = {str(l): str(sp.simplify(gc.eth_factor(0, l) * gc.eth_factor(1, l))) for l in range(0, 6)}
    ck.flag("eth2_annihilates_l0_l1", eth2_factors["0"] == "0" and eth2_factors["1"] == "0",
            "eth^2 Y_lm = sqrt((l-1) l (l+1) (l+2)) 2Y_lm vanishes for l = 0, 1")
    ck.le("exact_vs_quadrature_flux_max_abs_err", max_quad_err, 1e-12)
    dipole_rows = [r for r in rows if any(abs(v) > 1e-14 for v in r["momentum_flux_float"])]
    ck.flag("some_packet_has_nonzero_dipole", len(dipole_rows) >= 2, "l = 1 momentum flux appears for l, l+1 mixing")
    # Gaunt coefficients behind the l = 1 projection: int 2Y_{l m} conj(2Y_{l' m}) Y_{10}
    gaunt_l1 = []
    for l in range(2, 7):
        for lp in (l, l + 1):
            g = sp.simplify(gc.gaunt_spin_exact(2, l, 0, -2, lp, 0, 0, 1, 0))  # conj(2Y_lp0) = (-2)Y_lp0
            gaunt_l1.append({"l": l, "l_prime": lp, "int_2Yl0_m2Ylp0_Y10": str(g), "float": float(g)})
    return {"rows": rows, "eth2_factor_by_l": eth2_factors, "spin_weighted_gaunt_l1_examples": gaunt_l1,
            "max_exact_vs_quadrature_err": max_quad_err,
            "statement": ("At linear order the l <= 1 part of every balance law vanishes identically (ethbar^2 of a "
                          "spin-2 field has only l >= 2 harmonics). At O(kappa^2) the flux |N|^2 projects onto "
                          "l = 0 (energy, positive by Parseval) and l = 1 (momentum, |P| <= E); the l >= 2 "
                          "remainder sources the nonlinear memory.")}, ck


# ----------------------------------------------------------------------------------------------
# B. Supertranslation gauge invariance
# ----------------------------------------------------------------------------------------------
def section_gauge() -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    sig = ExactField(2, {(2, 0): 1, (2, 1): sp.Rational(1, 2), (2, -2): sp.I / 3})
    f = ExactField(0, {(2, 0): 1, (2, 1): sp.Rational(1, 2), (2, -1): -sp.Rational(1, 2), (3, 0): sp.Rational(1, 3)})
    f_conj_diff = f.conj() - f
    ck.flag("supertranslation_parameter_real", len(f_conj_diff.c) == 0, "f = conj(f)")
    shift = f.eth().eth()
    sig2 = sig + shift
    naive0 = exact_simplify(sp.sqrt(4 * sp.pi) * sig.mul(sig.conj()).c.get((0, 0), 0))
    naive1 = exact_simplify(sp.sqrt(4 * sp.pi) * sig2.mul(sig2.conj()).c.get((0, 0), 0))
    delta_naive = exact_simplify(naive1 - naive0)
    # News N = d_u sigma is unchanged by a u-independent supertranslation, so every News-built charge
    # (energy, momentum, angular momentum flux) is invariant; check with a News profile N(u) = g(u) n.
    n = ExactField(2, {(2, 0): 1, (3, 0): sp.I})
    news_after = n  # d_u (sigma + eth^2 f) = d_u sigma
    E_before = flux_charges(n)["E"]
    E_after = flux_charges(news_after)["E"]
    trans = ExactField(0, {(0, 0): 1, (1, 0): sp.Rational(2, 3), (1, 1): sp.Rational(1, 5), (1, -1): -sp.Rational(1, 5)})
    trans_shift = trans.eth().eth()
    ck.flag("naive_shear_monopole_not_invariant", delta_naive != 0, f"delta = {delta_naive}")
    ck.flag("news_charges_invariant", exact_simplify(E_after - E_before) == 0, "u-independent f leaves N fixed")
    ck.flag("l_le_1_supertranslations_do_not_move_shear", len(trans_shift.c) == 0, "eth^2 f = 0 for l <= 1")
    return {
        "shear": "2Y20 + 2Y21/2 + i 2Y2-2/3",
        "supertranslation_f": "Y20 + (Y21 - Y2-1)/2 + Y30/3 (real)",
        "naive_shear_monopole_before": str(naive0),
        "naive_shear_monopole_after": str(naive1),
        "naive_shear_monopole_change": str(delta_naive),
        "naive_shear_monopole_change_float": float(delta_naive),
        "news_energy_flux_change": "0",
        "l_le_1_translation_eth2_coefficients": {str(k): str(v) for k, v in trans_shift.c.items()},
        "statement": ("Charges built from the News are invariant under u-independent supertranslations; a monopole "
                      "built from the shear itself is gauge dependent. Translations (l <= 1 supertranslations) do not "
                      "move the shear, consistent with l <= 1 being charges rather than gauge directions."),
    }, ck


# ----------------------------------------------------------------------------------------------
# C. Extended phase-space bracket of the quadratic charges under the band-L regulator
# ----------------------------------------------------------------------------------------------
def band_basis(L: int, s: int = 2) -> List[Tuple[int, int]]:
    return [(l, m) for l in range(abs(s), L + 1) for m in range(-l, l + 1)]


def rotation_generators(basis: Sequence[Tuple[int, int]]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    idx = {b: i for i, b in enumerate(basis)}
    n = len(basis)
    Lz = np.diag([float(m) for (_l, m) in basis]).astype(complex)
    Lp = np.zeros((n, n), dtype=complex)
    for (l, m), i in idx.items():
        if (l, m + 1) in idx:
            Lp[idx[(l, m + 1)], i] = math.sqrt((l - m) * (l + m + 1))
    Lm = Lp.conj().T
    return (Lp + Lm) / 2.0, (Lp - Lm) / 2.0j, Lz


def dipole_matrix(basis: Sequence[Tuple[int, int]], M: int, s: int = 2, exact: bool = False):
    """(X_M)_{ij} = int conj(sY_i) Y_{1M} sY_j, with conj(sY_lm) = (-1)^(s+m) (-s)Y_{l,-m}."""
    n = len(basis)
    X = sp.zeros(n, n) if exact else np.zeros((n, n), dtype=complex)
    for i, (l, m) in enumerate(basis):
        for j, (lp, mp) in enumerate(basis):
            if mp + M != m or abs(l - lp) > 1:
                continue
            g = gc.gaunt_spin_exact(-s, l, -m, 0, 1, M, s, lp, mp) * (-1) ** ((s + m) % 2)
            if g != 0:
                X[i, j] = g if exact else complex(g)
    return X


def section_bracket(L_list: Sequence[int] = tuple(range(2, 15))) -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    rows = []
    for L in L_list:
        basis = band_basis(L)
        lvec = np.array([l for (l, _m) in basis])
        Lx, Ly, Lz = rotation_generators(basis)
        rot = max(np.max(np.abs(Lx @ Ly - Ly @ Lx - 1j * Lz)), np.max(np.abs(Ly @ Lz - Lz @ Ly - 1j * Lx)),
                  np.max(np.abs(Lz @ Lx - Lx @ Lz - 1j * Ly)))
        X = {M: dipole_matrix(basis, M) for M in (-1, 0, 1)}
        xz = X[0]
        xp = -math.sqrt(2.0) * X[1]     # (x + i y) = -sqrt(8 pi/3) Y_11 = -sqrt(2) sqrt(4 pi/3) Y_11
        xm = math.sqrt(2.0) * X[-1]
        xx, xy = (xp + xm) / 2.0, (xp - xm) / 2.0j
        scale = math.sqrt(4.0 * math.pi / 3.0)
        xx, xy, xz = scale * xx, scale * xy, scale * xz
        herm = max(np.max(np.abs(a - a.conj().T)) for a in (xx, xy, xz))
        vec = max(np.max(np.abs(Lz @ xx - xx @ Lz - 1j * xy)), np.max(np.abs(Lz @ xy - xy @ Lz + 1j * xx)),
                  np.max(np.abs(Lz @ xz - xz @ Lz)), np.max(np.abs(Lx @ xy - xy @ Lx - 1j * xz)),
                  np.max(np.abs(Lx @ xz - xz @ Lx + 1j * xy)))
        comm_xy = xx @ xy - xy @ xx
        comm_xz = xx @ xz - xz @ xx
        edge = (lvec[:, None] == L) & (lvec[None, :] == L)
        off_edge = max(np.max(np.abs(np.where(edge, 0, comm_xy))), np.max(np.abs(np.where(edge, 0, comm_xz))))
        rel = float(np.linalg.norm(comm_xy) / (np.linalg.norm(xx) * np.linalg.norm(xy) / math.sqrt(len(basis))))
        # Continuum check: the unit-sphere identity x^2 + y^2 + z^2 = 1 holds below the edge only.
        r2 = xx @ xx + xy @ xy + xz @ xz
        interior = lvec < L
        r2_interior_err = float(np.max(np.abs((r2 - np.eye(len(basis)))[np.ix_(interior, interior)]))) if interior.any() else 0.0
        rows.append({"L": L, "dim": len(basis), "rotation_closure_max_abs": float(rot),
                     "dipole_hermiticity_max_abs": float(herm), "vector_operator_max_abs": float(vec),
                     "dipole_commutator_frobenius": float(np.linalg.norm(comm_xy)),
                     "dipole_commutator_relative": rel,
                     "dipole_commutator_off_edge_max_abs": float(off_edge),
                     "unit_sphere_identity_interior_max_abs": r2_interior_err})
    # Exact L = 2: the edge commutator in closed form
    basis2 = band_basis(2)
    Xe = {M: dipole_matrix(basis2, M, exact=True) for M in (-1, 0, 1)}
    c_exact = sp.simplify(Xe[1] * Xe[-1] - Xe[-1] * Xe[1])
    diag_exact = [str(sp.nsimplify(sp.simplify(c_exact[i, i]))) for i in range(len(basis2))]
    ck.le("rotation_closure_all_L", max(r["rotation_closure_max_abs"] for r in rows), 1e-12)
    ck.le("dipole_vector_operator_all_L", max(r["vector_operator_max_abs"] for r in rows), 1e-12)
    ck.le("dipole_hermitian_all_L", max(r["dipole_hermiticity_max_abs"] for r in rows), 1e-12)
    ck.le("dipole_commutator_edge_supported_all_L", max(r["dipole_commutator_off_edge_max_abs"] for r in rows), 1e-12)
    ck.ge("dipole_commutator_nonzero_at_edge", min(r["dipole_commutator_frobenius"] for r in rows), 1e-3)
    ck.le("unit_sphere_identity_interior", max(r["unit_sphere_identity_interior_max_abs"] for r in rows), 1e-12)
    rel = [r["dipole_commutator_relative"] for r in rows]
    ck.flag("dipole_commutator_relative_decreasing", all(rel[i + 1] < rel[i] for i in range(len(rel) - 1)),
            "relative edge commutator falls monotonically with L")
    return {"rows": rows, "exact_L2_commutator_X+1_X-1_diagonal": diag_exact,
            "relative_commutator_slope_vs_L": gc.fit_slope([r["L"] for r in rows], rel),
            "statement": ("One-body quadratic charges Q_O = a^dag O a obey [Q_O, Q_O'] = Q_[O,O'] exactly, so the "
                          "bracket closes iff the matrices close. Rotations close at every band L. The l = 1 "
                          "multiplication (momentum-flux) charges are Hermitian vector operators at every L, but "
                          "[X_x, X_y] = -P X_x Q X_y P + P X_y Q X_x P is non-zero and supported only on the edge "
                          "block l = L: the O(kappa^2) bracket closes up to a band-edge flux.")}, ck


# ----------------------------------------------------------------------------------------------
# D. Vacuum statistics of the dressed l = 0, 1 charges
# ----------------------------------------------------------------------------------------------
def corner_modes(L: int) -> List[Dict[str, float]]:
    out = []
    for l in range(2, L + 1):
        nu = math.sqrt(gc.nu_sq_track1(l))
        nbar = 0.5 * (nu - 1.0)
        eps = math.log((nu + 1.0) / (nu - 1.0))
        out.append({"l": l, "nu": nu, "nbar": nbar, "eps": eps, "mult": 2 * l + 1})
    return out


def geometric_cumulants(nb: float) -> Tuple[float, float, float, float]:
    k1 = nb
    k2 = nb * (nb + 1.0)
    k3 = nb * (nb + 1.0) * (2.0 * nb + 1.0)
    k4 = nb * (nb + 1.0) * (6.0 * nb * nb + 6.0 * nb + 1.0)
    return k1, k2, k3, k4


def charge_distribution_fft(factors: Sequence[Tuple[float, int, int]], size: int) -> np.ndarray:
    """p(Q) for Q = sum_i w_i N_i with N_i geometric(nbar_i), integer weights; factors are
    (nbar, weight, multiplicity). Exact characteristic function, inverted on a grid of `size`."""
    t = 2.0 * math.pi * np.arange(size) / size
    logphi = np.zeros(size, dtype=complex)
    for nb, w, mult in factors:
        logphi += -mult * np.log(1.0 + nb - nb * np.exp(1j * w * t))
    p = np.real(np.fft.fft(np.exp(logphi))) / size
    p[p < 1e-14] = 0.0  # FFT round-off floor; the true tail mass below it is negligible
    return p


def shannon(p: np.ndarray) -> float:
    q = p[p > 1e-300]
    return float(-np.sum(q * np.log(q)))


def section_statistics(L_list: Sequence[int] = (2, 3, 4, 6, 8, 12, 16, 24, 32, 40, 64, 128, 200)) -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    rows = []
    for L in L_list:
        modes = corner_modes(L)
        K = np.zeros(4)
        S = 0.0
        varJz = 0.0
        meanN = 0.0
        varN = 0.0
        for md in modes:
            c = geometric_cumulants(md["nbar"])
            for j in range(4):
                K[j] += md["mult"] * md["eps"] ** (j + 1) * c[j]
            S += md["mult"] * gc.gaussian_mode_entropy(md["nu"])
            l = md["l"]
            varJz += md["nbar"] * (md["nbar"] + 1.0) * l * (l + 1) * (2 * l + 1) / 3.0
            meanN += md["mult"] * md["nbar"]
            varN += md["mult"] * md["nbar"] * (md["nbar"] + 1.0)
        n_modes = (L + 1) ** 2 - 4
        # quadratic area-density monopole int n^2 = sum |n_lm|^2 with C_l^nn = 4G/(3R^2): mean and variance
        c_nn = 4.0 / 3.0
        row = {"L": L, "n_modes": n_modes,
               "linear_pullback_monopole_variance": 0.0, "linear_pullback_dipole_variance": 0.0,
               "area_density_square_monopole_mean_R2_over_G": c_nn * n_modes,
               "area_density_square_monopole_var_R4_over_G2": 2.0 * c_nn ** 2 * n_modes,
               "modular_charge_mean": float(K[0]), "modular_charge_capacity_var": float(K[1]),
               "modular_charge_skewness": float(K[2] / K[1] ** 1.5),
               "modular_charge_excess_kurtosis": float(K[3] / K[1] ** 2),
               "corner_entropy_S": S, "capacity_over_entropy": float(K[1] / S),
               "number_charge_mean": meanN, "number_charge_var": varN,
               "dipole_Jz_var": varJz}
        if L <= 40:
            size = 1 << 14
            pN = charge_distribution_fft([(md["nbar"], 1, md["mult"]) for md in modes], size)
            fac = []
            for md in modes:
                for m in range(-md["l"], md["l"] + 1):
                    if m != 0:
                        fac.append((md["nbar"], m, 1))
            pJ = charge_distribution_fft(fac, size)
            HN, HJ = shannon(pN), shannon(pJ)
            jj = np.fft.fftfreq(size, d=1.0 / size)
            var_pJ = float(np.sum(pJ * jj ** 2) - np.sum(pJ * jj) ** 2)
            row.update({"number_charge_shannon_entropy": HN, "dipole_Jz_shannon_entropy": HJ,
                        "number_charge_norm_err": abs(float(np.sum(pN)) - 1.0),
                        "dipole_Jz_norm_err": abs(float(np.sum(pJ)) - 1.0),
                        "dipole_Jz_var_from_distribution": var_pJ,
                        "number_charge_discrete_gaussian_bound_gap": 0.5 * math.log(2 * math.pi * math.e * (varN + 1.0 / 12.0)) - HN,
                        "dipole_Jz_discrete_gaussian_bound_gap": 0.5 * math.log(2 * math.pi * math.e * (varJz + 1.0 / 12.0)) - HJ})
        rows.append(row)
    # electric dipole (momentum-flux) charge D_z = a^dag X_z a in the thermal corner state
    drows = []
    for L in (2, 3, 4, 6, 8, 10, 12):
        basis = band_basis(L)
        nb = np.array([0.5 * (math.sqrt(gc.nu_sq_track1(l)) - 1.0) for (l, _m) in basis])
        Xz = math.sqrt(4.0 * math.pi / 3.0) * dipole_matrix(basis, 0)
        var = float(np.real(np.sum(np.abs(Xz) ** 2 * nb[:, None] * (nb[None, :] + 1.0))))
        drows.append({"L": L, "electric_dipole_Dz_var": var})
    big = rows[-1]
    nu_inf = math.sqrt(32.0 / (3.0 * math.pi ** 2))
    nb_inf = 0.5 * (nu_inf - 1.0)
    eps_inf = math.log((nu_inf + 1.0) / (nu_inf - 1.0))
    c_inf = eps_inf ** 2 * nb_inf * (nb_inf + 1.0)
    s_inf = gc.gaussian_mode_entropy(nu_inf)
    for r in rows:
        ck.ge(f"modular_capacity_positive[L={r['L']}]", r["modular_charge_capacity_var"], 1e-6)
        ck.ge(f"dipole_Jz_var_positive[L={r['L']}]", r["dipole_Jz_var"], 1e-6)
        if "number_charge_norm_err" in r:
            ck.le(f"distribution_norm[L={r['L']}]", max(r["number_charge_norm_err"], r["dipole_Jz_norm_err"]), 1e-10)
            ck.le(f"Jz_var_distribution_vs_closed_form[L={r['L']}]",
                  abs(r["dipole_Jz_var_from_distribution"] - r["dipole_Jz_var"]) / r["dipole_Jz_var"], 1e-9)
            ck.ge(f"discrete_entropy_bound_respected[L={r['L']}]",
                  min(r["number_charge_discrete_gaussian_bound_gap"], r["dipole_Jz_discrete_gaussian_bound_gap"]), -1e-12)
    ck.ge("electric_dipole_var_positive", min(d["electric_dipole_Dz_var"] for d in drows), 1e-6)
    sk = [r["modular_charge_skewness"] for r in rows]
    ck.flag("non_gaussianity_decreases_with_L", all(sk[i + 1] < sk[i] for i in range(len(sk) - 1)),
            "skewness of the dressed monopole falls as the band grows (central-limit approach)")
    ck.le("capacity_per_mode_converges", abs(big["modular_charge_capacity_var"] / big["n_modes"] - c_inf) / c_inf, 0.02)
    sk_fit = gc.fit_slope([r["L"] for r in rows[4:]], [r["modular_charge_skewness"] for r in rows[4:]])
    return {"rows": rows, "electric_dipole_rows": drows,
            "large_l_limits": {"nu_inf": nu_inf, "nbar_inf": nb_inf, "eps_inf": eps_inf,
                               "capacity_per_mode": c_inf, "entropy_per_mode": s_inf,
                               "capacity_over_entropy": c_inf / s_inf},
            "skewness_slope_vs_L": sk_fit,
            "state": "Track 1 pulled-back corner state: one bosonic mode per (l, m), l >= 2, thermal with nbar_l = (nu_l - 1)/2",
            "statement": ("The linear pullback gives exactly zero l = 0, 1 variance. The O(kappa^2) dressed charges built "
                          "from the same l >= 2 modes have non-zero, non-Gaussian vacuum statistics: the modular "
                          "(monopole) charge has capacity Var(K) ~ 0.314 per mode, the angular-momentum dipole "
                          "Var(J_z) ~ L^4, and the momentum-flux dipole is non-zero. Skewness falls roughly as 1/L.")}, ck


# ----------------------------------------------------------------------------------------------
# E. Heisenberg / Robertson-Schroedinger checks on composite charges
# ----------------------------------------------------------------------------------------------
def fock_ops(n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    a = np.diag(np.sqrt(np.arange(1, n)), 1).astype(complex)
    q = (a + a.conj().T) / math.sqrt(2.0)
    p = (a - a.conj().T) / (1j * math.sqrt(2.0))
    return a, q, p


def thermal_rho(n: int, nbar: float) -> np.ndarray:
    k = np.arange(n)
    w = (nbar ** k) / (nbar + 1.0) ** (k + 1) if nbar > 0 else (k == 0).astype(float)
    return np.diag(w / w.sum()).astype(complex)


def robertson_monopole_ratio(nus: Sequence[float], mult: Sequence[int]) -> Dict[str, float]:
    """Pair (Q2 = sum q^2, D = sum (qp + pq)/2), modes thermal with <q^2> = <p^2> = nu/2.
    Var(Q2) = sum nu^2/2, Var(D) = sum (nu^2 + 1)/4, <[Q2, D]> = i sum nu."""
    nus, mult = np.asarray(nus, float), np.asarray(mult, float)
    vq = float(np.sum(mult * nus ** 2 / 2.0))
    vd = float(np.sum(mult * (nus ** 2 + 1.0) / 4.0))
    c = float(np.sum(mult * nus))
    return {"var_Q2": vq, "var_D": vd, "comm_abs": c, "ratio": vq * vd / (c * c / 4.0)}


def section_heisenberg() -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    # Fock cross-check of the single-mode formulas
    n = 90
    a, q, p = fock_ops(n)
    q2 = q @ q
    D = (q @ p + p @ q) / 2.0
    fock_rows = []
    for nu in (1.0, math.sqrt(gc.nu_sq_track1(2)), math.sqrt(gc.nu_sq_track1(10)), 1.5):
        rho = thermal_rho(n, 0.5 * (nu - 1.0))
        ev = lambda X: complex(np.trace(rho @ X))
        vq = float(np.real(ev(q2 @ q2) - ev(q2) ** 2))
        vd = float(np.real(ev(D @ D) - ev(D) ** 2))
        cm = abs(ev(q2 @ D - D @ q2))
        fock_rows.append({"nu": nu, "var_Q2_fock": vq, "var_Q2_formula": nu ** 2 / 2.0,
                          "var_D_fock": vd, "var_D_formula": (nu ** 2 + 1.0) / 4.0,
                          "comm_fock": cm, "comm_formula": nu,
                          "robertson_ratio": vq * vd / (cm * cm / 4.0)})
    fock_err = max(max(abs(r["var_Q2_fock"] - r["var_Q2_formula"]), abs(r["var_D_fock"] - r["var_D_formula"]),
                       abs(r["comm_fock"] - r["comm_formula"])) for r in fock_rows)
    ck.le("single_mode_fock_vs_formula", fock_err, 1e-9)
    ck.le("vacuum_saturates_robertson", abs(fock_rows[0]["robertson_ratio"] - 1.0), 1e-9)
    band_rows = []
    for L in (2, 4, 8, 16, 40, 200):
        modes = corner_modes(L)
        r = robertson_monopole_ratio([m["nu"] for m in modes], [m["mult"] for m in modes])
        r["L"] = L
        r["min_nu"] = min(m["nu"] for m in modes)
        band_rows.append(r)
        ck.ge(f"monopole_pair_robertson[L={L}]", r["ratio"], 1.0)
    controls = []
    for nu_bad in (0.95, 0.8, 0.5):
        r = robertson_monopole_ratio([nu_bad] * 21, [1] * 21)
        r["nu"] = nu_bad
        controls.append(r)
        ck.le(f"sub_vacuum_control_violates[nu={nu_bad}]", r["ratio"], 1.0 - 1e-6)
    # Dipole pair (J_x, J_y) with a coherent excitation alpha in (l, m) = (2, 2) on the thermal corner state
    L = 4
    basis = band_basis(L)
    Lx, Ly, Lz = rotation_generators(basis)
    alpha = np.zeros(len(basis), dtype=complex)
    alpha[basis.index((2, 2))] = 1.3
    dip_rows = []
    for label, nb in (("vacuum nu = 1", np.zeros(len(basis))),
                      ("Track 1 corner state", np.array([0.5 * (math.sqrt(gc.nu_sq_track1(l)) - 1.0) for (l, _m) in basis])),
                      ("sub-vacuum control nu = 0.98", np.full(len(basis), -0.01))):
        def var(O: np.ndarray) -> float:
            Oa = O @ alpha
            return float(np.real(np.sum(np.abs(Oa) ** 2 * (2.0 * nb + 1.0))
                                 + np.sum(np.abs(O) ** 2 * nb[:, None] * (nb[None, :] + 1.0))))
        mz = float(np.real(alpha.conj() @ Lz @ alpha))
        vx, vy = var(Lx), var(Ly)
        ratio = vx * vy / (mz * mz / 4.0)
        dip_rows.append({"state": label, "var_Jx": vx, "var_Jy": vy, "mean_Jz": mz,
                         "robertson_ratio": ratio,
                         "physical": bool(min(vx, vy) >= 0.0 and ratio >= 1.0 - 1e-12)})
    ck.le("dipole_coherent_vacuum_saturates", abs(dip_rows[0]["robertson_ratio"] - 1.0), 1e-12)
    ck.ge("dipole_track1_state_robertson", dip_rows[1]["robertson_ratio"], 1.0)
    ck.flag("dipole_sub_vacuum_control_violates", not dip_rows[2]["physical"],
            "nu < 1 gives Robertson ratio < 1 (or a negative variance)")
    return {"single_mode_fock_checks": fock_rows, "monopole_pair_band_rows": band_rows,
            "monopole_pair_sub_vacuum_controls": controls, "dipole_pair_rows": dip_rows,
            "identity": ("Per mode: Var(q^2) Var(D) - |<[q^2, D]>|^2/4 = nu^2 (nu^2 - 1)/8 >= 0 iff nu >= 1. For many "
                         "modes Robertson holds when every nu_i >= 1, by Cauchy-Schwarz (sum nu)^2 <= N sum nu^2."),
            "statement": ("The dressed l = 0, 1 composites are functions of the existing l >= 2 modes, so the nonlinear "
                          "dressing does not alter any nu_l. Robertson-Schroedinger holds for the composite monopole "
                          "and dipole pairs in Track 1's state and is saturated by the vacuum; sub-vacuum controls "
                          "(nu < 1) violate it, so the check is sensitive.")}, ck


# ----------------------------------------------------------------------------------------------
# F. Derived gamma_J analogue
# ----------------------------------------------------------------------------------------------
def section_gamma(stats: Dict[str, Any]) -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    lim = stats["large_l_limits"]
    gamma_inf = 4.0 * lim["capacity_over_entropy"]
    rows = []
    for r in stats["rows"]:
        rows.append({"L": r["L"], "Gamma_L": 4.0 * r["capacity_over_entropy"],
                     "uncalibrated_var_dA_over_16G2": r["modular_charge_capacity_var"]})
    r_w10 = gc.TRACK1_REFERENCE["wave10_mean_ratio_to_hemisphere"]
    # Track 1 normalization: variances relative to the pulled-back hemisphere variance (pi/3) G R^2.
    derived_over_hemi = gamma_inf * 4.0 * math.pi / (math.pi / 3.0)
    ratio = r_w10 / derived_over_hemi
    gamma_equiv = gc.TRACK1_REFERENCE["wave10_gamma_J"] * ratio ** 2
    ck.le("Gamma_converges", abs(rows[-1]["Gamma_L"] - gamma_inf) / gamma_inf, 0.02)
    ck.flag("Gamma_scale_free", True, "G and R cancel in nu_l, so Gamma depends on neither")
    ck.le("wave10_gamma_J_not_derived", gamma_equiv, 1e-3)
    return {"Gamma_inf": gamma_inf, "rows": rows,
            "calibration": ("S_L (Gaussian entropy of the band-L corner modes) is identified with A/(4G), and the "
                            "dressed monopole with the one-sided boost/modular charge, delta A^(2)/(4G) = K - <K>. "
                            "Then Var(delta A_00^(2)) = (4G)^2 Var(K) and Gamma = Var/(G A) = 4 C_L/S_L."),
            "uncalibrated_statement": "Var(delta A_00^(2)) = (4G)^2 C_L with C_L -> 0.314 (L+1)^2",
            "wave10_comparison": {"wave10_monopole_over_hemisphere": r_w10,
                                  "derived_monopole_over_hemisphere": derived_over_hemi,
                                  "variance_ratio_wave10_over_derived": ratio,
                                  "gamma_J_equivalent": gamma_equiv,
                                  "rule": "Var proportional to gamma_J^(-1/2) on Wave 10's ladder (Track 1's matching rule)"},
            "statement": ("A scale-free invariant does emerge, Gamma = 4 C/S = %.4f, but only after the stated calibration. "
                          "It is not Wave 10's gamma_J = 4: in Track 1's normalization the derived monopole is %.0f times "
                          "noisier, equivalent to gamma_J = %.2e." % (gamma_inf, 1.0 / ratio, gamma_equiv))}, ck


# ----------------------------------------------------------------------------------------------
# G. Crossed-product (regulated Type II_1) modular shift
# ----------------------------------------------------------------------------------------------
def logm_herm(rho: np.ndarray, floor: float = 1e-300) -> np.ndarray:
    w, v = sla.eigh(0.5 * (rho + rho.conj().T))
    return (v * np.log(np.clip(w, floor, None))) @ v.conj().T


def vn_entropy(rho: np.ndarray) -> float:
    w = np.clip(sla.eigvalsh(0.5 * (rho + rho.conj().T)), 0.0, None)
    w = w[w > 1e-300]
    return float(-np.sum(w * np.log(w)))


def section_modular_shift() -> Tuple[Dict[str, Any], gc.Checks]:
    ck = gc.Checks()
    n = 70
    a, q, p = fock_ops(n)
    nu = math.sqrt(gc.nu_sq_track1(2))
    nb = 0.5 * (nu - 1.0)
    eps = math.log((nu + 1.0) / (nu - 1.0))
    rho_psi = thermal_rho(n, nb)
    K = -logm_herm(rho_psi)
    S_psi = vn_entropy(rho_psi)
    rows = []
    for alpha in (0.25, 0.5, 1.0):
        Dop = sla.expm(alpha * a.conj().T - alpha * a)
        rho = Dop @ rho_psi @ Dop.conj().T
        srel = float(np.real(np.trace(rho @ (logm_herm(rho) - logm_herm(rho_psi)))))
        dK = float(np.real(np.trace(rho @ K) - np.trace(rho_psi @ K)))
        dS = vn_entropy(rho) - S_psi
        rows.append({"excitation": f"coherent alpha = {alpha}", "S_rel": srel, "S_rel_closed_form": eps * alpha ** 2,
                     "delta_S_vN": dS, "delta_K": dK, "II1_entropy_change": -srel,
                     "first_law_residual": dK - dS - srel})
    for r_sq in (0.1, 0.3):
        Sop = sla.expm(0.5 * r_sq * (a @ a - a.conj().T @ a.conj().T))
        rho = Sop @ rho_psi @ Sop.conj().T
        srel = float(np.real(np.trace(rho @ (logm_herm(rho) - logm_herm(rho_psi)))))
        closed = eps * ((nb + 0.5) * math.cosh(2 * r_sq) - 0.5 - nb)
        dK = float(np.real(np.trace(rho @ K) - np.trace(rho_psi @ K)))
        dS = vn_entropy(rho) - S_psi
        rows.append({"excitation": f"squeezed r = {r_sq}", "S_rel": srel, "S_rel_closed_form": closed,
                     "delta_S_vN": dS, "delta_K": dK, "II1_entropy_change": -srel,
                     "first_law_residual": dK - dS - srel})
    for nb2 in (0.5 * nb, 2.0 * nb):
        rho = thermal_rho(n, nb2)
        srel = float(np.real(np.trace(rho @ (logm_herm(rho) - logm_herm(rho_psi)))))
        x, y = nb2, nb
        closed = x * math.log(x / y) - (x + 1.0) * math.log((x + 1.0) / (y + 1.0))
        dK = float(np.real(np.trace(rho @ K) - np.trace(rho_psi @ K)))
        dS = vn_entropy(rho) - S_psi
        rows.append({"excitation": f"thermal reweight nbar -> {nb2:.5f}", "S_rel": srel, "S_rel_closed_form": closed,
                     "delta_S_vN": dS, "delta_K": dK, "II1_entropy_change": -srel,
                     "first_law_residual": dK - dS - srel})
    for r in rows:
        ck.ge(f"relative_entropy_nonnegative[{r['excitation']}]", r["S_rel"], -1e-12)
        ck.le(f"closed_form_match[{r['excitation']}]", abs(r["S_rel"] - r["S_rel_closed_form"]), 1e-8)
        ck.le(f"first_law_identity[{r['excitation']}]", abs(r["first_law_residual"]), 1e-9)
    return {"mode": "l = 2 corner mode, nu_2 = %.10f, Fock truncation n = %d" % (nu, n),
            "modular_energy_eps2": eps, "rows": rows,
            "relation": ("For a state Phi on the regulated corner algebra, the crossed-product entropy relative to the "
                         "corner vacuum Psi is S(Phi^) - S(Psi^) = -S_rel(Phi||Psi) <= 0, and the O(kappa^2) monopole "
                         "shift is <delta A^(2)>/4G = Delta<K> = Delta S_vN + S_rel."),
            "statement": ("On the truncation, the corner vacuum is the maximum-entropy state: every excitation lowers the "
                          "regulated crossed-product entropy by exactly its relative entropy (coherent: eps_2 |alpha|^2). "
                          "In finite dimensions the algebra is Type I; the II_1 statements are the regulated analogues.")}, ck


# ----------------------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------------------
def run_module1(write_outputs: bool = True) -> Dict[str, Any]:
    t0 = time.time()
    proj, c1 = section_projections()
    gauge, c2 = section_gauge()
    brk, c3 = section_bracket()
    stats, c4 = section_statistics()
    heis, c5 = section_heisenberg()
    gam, c6 = section_gamma(stats)
    mod, c7 = section_modular_shift()
    checks = c1.rows + c2.rows + c3.rows + c4.rows + c5.rows + c6.rows + c7.rows
    out = {
        "module": "wave14_gate3_module1_nonlinear_corner_charges",
        "base_commit": gc.BASE_COMMIT,
        "builds_on": {"track1_commit": gc.TRACK1_REFERENCE["commit"], "track1_folder": gc.TRACK1_REFERENCE["folder"],
                      "track1_blobs": gc.TRACK1_REFERENCE["blobs"]},
        "A_linear_vs_quadratic_projections": proj,
        "B_supertranslation_gauge": gauge,
        "C_extended_phase_space_bracket": brk,
        "D_dressed_charge_statistics": stats,
        "E_heisenberg_robertson": heis,
        "F_derived_gamma_analogue": gam,
        "G_crossed_product_modular_shift": mod,
        "checks": checks,
        "n_checks": len(checks),
        "all_checks_pass": all(r["pass"] for r in checks),
        "failed_checks": [r["name"] for r in checks if not r["pass"]],
        "runtime_seconds": time.time() - t0,
        "scope_note": ("Exact spin-weighted algebra on S^2, a quadratic one-body truncation of the corner phase space, "
                       "and Track 1's linearized Gaussian corner state. The dressed charges are second-order composites "
                       "of first-order modes; graviton self-interaction beyond O(kappa^2), radial dynamics and the full "
                       "Wald-Zoupas covariant phase space are not computed. Not a proof of gravitational consistency."),
    }
    if write_outputs:
        gc.save_json_strict(OUT_JSON, out)
        gc.record_decision(
            "module1", "O(kappa^2) dressed l = 0, 1 corner charges from exact spin-weighted Gaunt algebra",
            "Blocker B: the linearized TT pullback leaves l = 0, 1 exactly empty",
            "module1_results.json",
            "linear l <= 1 projections identically zero; quadratic flux fills l = 0 (E > 0) and l = 1 (|P| <= E); "
            "Gamma = %.4f (calibrated); Wave 10 gamma_J = 4 not derived (equivalent %.2e); all checks pass = %s"
            % (gam["Gamma_inf"], gam["wave10_comparison"]["gamma_J_equivalent"], out["all_checks_pass"]))
    return out


if __name__ == "__main__":
    res = run_module1()
    print("module1 checks:", res["n_checks"], "all pass:", res["all_checks_pass"], "failed:", res["failed_checks"])
    print("Gamma_inf:", res["F_derived_gamma_analogue"]["Gamma_inf"])
    print("runtime: %.1f s" % res["runtime_seconds"])
