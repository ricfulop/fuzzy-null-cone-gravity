#!/usr/bin/env python3
"""Wave 13 Track 1, Module 1: spin-2 common Galerkin-Gaunt master action.

1. Positive controls: independent exact re-derivation of Paper II's scalar common-regulator
   identities (3/35, 69/1225, 36/1225, 12/35; 53/1001, 289/5929, 324/77077, 18/77; -36/245;
   9/35; 9/5, -9/35, 9/35 vs 531/1225, -216/1225).
2. Spin-2 extension: the band-L spin-2 space V_L = span{2Y_lm, 2 <= l <= L} (V_2 has exactly the
   ten real E/B quadrupole parameters of Paper II's reduced chart, C = eth^2(E + iB)). The
   quartic corner-area term int |C|^4 can be contracted in the spin-0 channel <C Cbar, C Cbar> or
   the spin-4 channel <C C, C C>. Exact SymPy 3j arithmetic gives the complete tensors (both
   channels agree: "Gaunt crossing") and the repeated-binary-projection defects.
3. Area-preserving diffeomorphisms of the sphere acting on spin-2 data,
   D_h C = (eth h ethbar C - ethbar h eth C)/(2i) + i (ethbar eth h) C, are checked exactly:
   Lie-derivative Leibniz rule, continuum invariance of int |C|^4, closure, the finite-L Ward
   identity delta S_4 = -4 Re <Q(|C|^2 C), Q(D_h C)>, and the projected closure defect = -flux.
4. Numerical L-scan (quadrature engine, independent of the exact engine) for a smooth,
   non-band-limited spin-2 configuration; monotonicity and convergence rates are measured.
"""

from __future__ import annotations

import math
import time
from fractions import Fraction
from typing import Any, Dict, List, Tuple

import numpy as np
import sympy as sp
from scipy.special import spherical_in

import track1_common as tc
from track1_common import ExactField, exact_inner, exact_simplify

OUT_JSON = tc.PKG_DIR / "module1_results.json"
F = Fraction


# ----------------------------------------------------------------------------------------------
# 1. Paper II scalar positive controls (exact Fractions, independent implementation)
# ----------------------------------------------------------------------------------------------
def paper2_scalar_controls() -> Dict[str, Any]:
    P = tc.legendre_poly
    u = P(2)
    avg = tc.poly_avg
    mul = tc.poly_mul
    u2 = mul(u, u)
    u3 = mul(u2, u)
    co_u2 = tc.legendre_coeffs(u2)
    full4 = avg(mul(u2, u2))
    Pu2 = tc.band_project_poly(u2, 2)
    Qu2 = tc.band_complement_poly(u2, 2)
    proj4 = avg(mul(Pu2, Pu2))
    miss4 = avg(mul(Qu2, Qu2))
    assert co_u2 == {0: F(1, 5), 2: F(2, 7), 4: F(18, 35)}
    assert (full4, proj4, miss4) == (F(3, 35), F(69, 1225), F(36, 1225))
    assert proj4 + miss4 == full4 and miss4 / full4 == F(12, 35)

    # sextic at L = 4: repeated multiplication operator (P M_u P)^3 1
    full6 = avg(mul(u3, u3))
    v = [F(1)]
    for _ in range(3):
        v = tc.band_project_poly(mul(u, v), 4)
    proj6 = avg(mul(v, v))
    Qu3 = tc.legendre_coeffs(tc.band_complement_poly(u3, 4))
    quartic_agrees = tc.band_complement_poly(u2, 4) == [F(0)] or all(c == 0 for c in tc.band_complement_poly(u2, 4))
    assert full6 == F(53, 1001) and proj6 == F(289, 5929) and full6 - proj6 == F(324, 77077)
    assert Qu3 == {6: F(18, 77)} and quartic_agrees

    # inverse series difference at order 3 (L = 2): P[(1+eps u)^-1] - (P(1+eps u)P)^-1 1
    pw3 = tc.band_project_poly(u3, 2)
    vv = [F(1)]
    for _ in range(3):
        vv = tc.band_project_poly(mul(u, vv), 2)
    diff3 = tc.legendre_coeffs(tc.poly_add(pw3, vv, F(-1)))
    diff3 = {k: -c for k, c in diff3.items()}  # coefficient of (-eps)^3 = -eps^3
    assert diff3 == {2: F(-36, 245)}

    # field-redefinition: exp(P log(1+eps u)) - (1+eps u) at order eps^2 = (1/2) Q(u^2)
    redef2 = {k: c / 2 for k, c in tc.legendre_coeffs(Qu2).items()}
    assert redef2 == {4: F(9, 35)}

    # conformal Einstein density (3/2) <|grad(1+eps u)|^2/(1+eps u)>
    du = [F(k) * c for k, c in enumerate(u)][1:]
    r = mul([F(1), F(0), F(-1)], mul(du, du))
    rows = []
    vk = [F(1)]
    Pr = tc.band_project_poly(r, 2)
    uk = [F(1)]
    for k in range(3):
        full = F(3, 2) * ((-1) ** k) * avg(mul(r, uk))
        proj = F(3, 2) * avg(mul(Pr, vk))
        rows.append({"order": 2 + k, "full_pointwise": full, "specified_projected_comparator": proj,
                     "difference_full_minus_projected": full - proj})
        uk = mul(uk, u)
        vk = [-c for c in tc.band_project_poly(mul(u, vk), 2)]
    assert [rw["full_pointwise"] for rw in rows] == [F(9, 5), F(-9, 35), F(9, 35)]
    assert [rw["specified_projected_comparator"] for rw in rows] == [F(9, 5), F(-9, 35), F(531, 1225)]
    Qr = tc.band_complement_poly(r, 2)
    assert rows[2]["difference_full_minus_projected"] == F(3, 2) * avg(mul(Qr, Qu2)) == F(-216, 1225)
    return {
        "status": "all Paper II scalar identities reproduced exactly by an independent Fraction implementation",
        "quartic_L2": {"u2_legendre": co_u2, "full": full4, "projected": proj4, "missing": miss4,
                       "relative_missing": miss4 / full4},
        "sextic_L4": {"full": full6, "repeated_projected": proj6, "missing": full6 - proj6,
                      "Q_u3_legendre": Qu3, "quartic_agrees": bool(quartic_agrees)},
        "inverse_series_order3_difference": diff3,
        "field_redefinition_order2_difference": redef2,
        "conformal_einstein_density": rows,
    }


# ----------------------------------------------------------------------------------------------
# 2. Exact spin-2 quartic / sextic channel analysis
# ----------------------------------------------------------------------------------------------
def _norm2(f: ExactField) -> sp.Expr:
    return exact_simplify(exact_inner(f, f))


def spin2_channel_analysis(C: ExactField, L: int, label: str) -> Dict[str, Any]:
    """Exact complete vs projected quartic in the spin-0 and spin-4 channels."""
    assert C.s == 2 and C.band() <= L
    Cb = C.conj()
    s0 = C.mul(Cb)               # spin 0, band <= 2L
    s4 = C.mul(C)                # spin 4, 4 <= l <= 2L
    full0 = _norm2(s0)
    full4 = _norm2(s4)
    crossing = exact_simplify(full0 - full4)
    proj0 = _norm2(s0.project(L))
    proj4 = _norm2(s4.project(L))
    miss0 = exact_simplify(full0 - proj0)
    miss4 = exact_simplify(full4 - proj4)
    per_l0: Dict[str, str] = {}
    for l in range(0, 2 * L + 1):
        part = ExactField(0, {k: v for k, v in s0.c.items() if k[0] == l})
        val = _norm2(part) if part.c else sp.Integer(0)
        if val != 0:
            per_l0[str(l)] = str(exact_simplify(val * sp.pi))
    per_l4: Dict[str, str] = {}
    for l in range(4, 2 * L + 1):
        part = ExactField(4, {k: v for k, v in s4.c.items() if k[0] == l})
        val = _norm2(part) if part.c else sp.Integer(0)
        if val != 0:
            per_l4[str(l)] = str(exact_simplify(val * sp.pi))
    rel0 = exact_simplify(miss0 / full0)
    rel4 = exact_simplify(miss4 / full4)
    return {
        "label": label,
        "L": L,
        "pi_times_int_abs_C4_spin0_channel": str(exact_simplify(full0 * sp.pi)),
        "pi_times_int_abs_C4_spin4_channel": str(exact_simplify(full4 * sp.pi)),
        "channel_crossing_difference_exact": str(crossing),
        "pi_times_projected_spin0": str(exact_simplify(proj0 * sp.pi)),
        "pi_times_projected_spin4": str(exact_simplify(proj4 * sp.pi)),
        "relative_missing_spin0": str(rel0),
        "relative_missing_spin4": str(rel4),
        "relative_missing_spin0_float": float(sp.N(rel0, 20)),
        "relative_missing_spin4_float": float(sp.N(rel4, 20)),
        "projected_channel_mismatch_over_full": str(exact_simplify((proj0 - proj4) / full0)),
        "pi_times_spin0_channel_per_l": per_l0,
        "pi_times_spin4_channel_per_l": per_l4,
        "_exact": {"full": full0, "proj0": proj0, "proj4": proj4, "rel0": rel0, "rel4": rel4},
    }


def spin2_sextic_control(C: ExactField, L: int) -> Dict[str, Any]:
    """Repeated binary projection at a cutoff where the quartic already agrees."""
    Cb = C.conj()
    s0 = C.mul(Cb)
    quartic_agrees = len(s0.complement(L).c) == 0
    t = s0.mul(C)                                     # |C|^2 C, spin 2
    full6 = _norm2(t)
    rep = s0.project(L).mul(C).project(L)
    proj6 = _norm2(rep)
    miss = exact_simplify(full6 - proj6)
    q_tail = _norm2(t.complement(L))
    assert exact_simplify(miss - q_tail) == 0
    return {"L": L, "quartic_agrees": bool(quartic_agrees),
            "pi2_times_full_int_abs_C6": str(exact_simplify(full6 * sp.pi ** 2)),
            "pi2_times_repeated_projected": str(exact_simplify(proj6 * sp.pi ** 2)),
            "relative_missing": str(exact_simplify(miss / full6)),
            "relative_missing_float": float(sp.N(miss / full6, 20)),
            "missing_equals_Q_tail_norm": True}


def exact_tensor_crossing_L2() -> Dict[str, Any]:
    """All 625 quartic tensor entries at L=2: complete spin-0 channel == complete spin-4 channel."""
    modes = [(2, m) for m in range(-2, 3)]
    Y = {k: ExactField(2, {k: 1}) for k in modes}
    Yb = {k: Y[k].conj() for k in modes}
    A = {(i, j): Y[i].mul(Yb[j]) for i in modes for j in modes}
    B = {(i, k): Y[i].mul(Y[k]) for i in modes for k in modes}
    max_trunc_mismatch = 0.0
    n_exact_zero = 0
    n_trunc_nonzero = 0
    for i in modes:
        for j in modes:
            for k in modes:
                for l in modes:
                    # T0 = sum A_ij conj(A_lk) ; T4 = sum B_ik conj(B_jl)
                    t0 = exact_inner(A[(l, k)], A[(i, j)])
                    t4 = exact_inner(B[(j, l)], B[(i, k)])
                    d = exact_simplify(t0 - t4)
                    if d == 0:
                        n_exact_zero += 1
                    t0L = exact_inner(A[(l, k)].project(2), A[(i, j)].project(2))
                    t4L = exact_inner(B[(j, l)].project(2), B[(i, k)].project(2))
                    mm = abs(complex(sp.N(t0L - t4L, 18)))
                    if mm > 1e-14:
                        n_trunc_nonzero += 1
                    max_trunc_mismatch = max(max_trunc_mismatch, mm)
    return {"tuples": 625, "complete_channels_equal_exactly": n_exact_zero,
            "truncated_channels_differ_count": n_trunc_nonzero,
            "max_abs_truncated_channel_mismatch": max_trunc_mismatch}


# ----------------------------------------------------------------------------------------------
# 3. Exact area-preserving diffeomorphism checks on spin-2 data
# ----------------------------------------------------------------------------------------------
def D_h(h: ExactField, eta: ExactField) -> ExactField:
    assert h.s == 0
    term = h.eth().mul(eta.ethbar()) - h.ethbar().mul(eta.eth())
    out = term.scale(1 / (2 * sp.I))
    if eta.s != 0:
        lap = h.eth().ethbar()
        out = out + lap.mul(eta).scale(sp.I * sp.Rational(eta.s, 2))
    return out


def A_full(h: ExactField, rho: ExactField, sig: ExactField) -> Tuple[ExactField, ExactField]:
    """Lie derivative of the full corner metric q = rho (m mbar + mbar m) + sigbar m m + sig mbar mbar
    along the area-preserving field X_h (real-linear in (rho, sig))."""
    e2h = h.eth().eth()
    eb2h = h.ethbar().ethbar()
    drho = D_h(h, rho) + (eb2h.mul(sig) - e2h.mul(sig.conj())).scale(sp.I / 2)
    dsig = D_h(h, sig) - e2h.mul(rho).scale(sp.I)
    return drho, dsig


def _mx(f: ExactField) -> float:
    return max((abs(complex(sp.N(v, 25))) for v in f.c.values()), default=0.0)


def _re_inner(a: ExactField, b: ExactField) -> sp.Expr:
    return exact_simplify(sp.re(sp.expand(exact_inner(a, b))))


def exact_ward_hierarchy(h: ExactField, r: ExactField, sig: ExactField, L: int) -> Dict[str, Any]:
    """Order-by-order Ward identities W_n = delta_0 S_{n+1} + delta_1 S_n of the corner area functional
    int sqrt((1+r)^2 - |sig|^2), continuum and with band-L projected transformations."""
    one = ExactField(0, {(0, 0): 2 * sp.sqrt(sp.pi)})
    e2h = h.eth().eth()
    d0sig = e2h.scale(-sp.I)
    d1r_full = D_h(h, r) + (h.ethbar().ethbar().mul(sig) - e2h.mul(sig.conj())).scale(sp.I / 2)
    d1sig_full = D_h(h, sig) - e2h.mul(r).scale(sp.I)
    absS2 = sig.mul(sig.conj())
    rsig = r.mul(sig)
    r2sig = r.mul(rsig)
    abs2sig = absS2.mul(sig)

    def W(d1r: ExactField, d1s: ExactField) -> Tuple[sp.Expr, sp.Expr, sp.Expr]:
        w1 = exact_simplify(-_re_inner(sig, d0sig) + exact_inner(one, d1r))
        w2 = exact_simplify(_re_inner(rsig, d0sig) - _re_inner(sig, d1s))
        w3 = exact_simplify(-_re_inner(r2sig, d0sig) - _re_inner(abs2sig, d0sig) / 2
                            + exact_inner(absS2, d1r) / 2 + _re_inner(rsig, d1s))
        return w1, w2, w3

    c1, c2, c3 = W(d1r_full, d1sig_full)
    f1, f2, f3 = W(d1r_full.project(L), d1sig_full.project(L))
    flux3 = exact_simplify(exact_inner(absS2.complement(L), d1r_full.complement(L)) / 2
                           + _re_inner(rsig.complement(L), d1sig_full.complement(L)))
    return {"continuum_W1": str(c1), "continuum_W2": str(c2), "continuum_W3": str(c3),
            "finite_L_W1": str(f1), "finite_L_W2": str(f2), "finite_L_W3": str(f3),
            "finite_L_W3_float": float(sp.N(f3, 20)), "Q_flux3": str(flux3),
            "W3_plus_flux3_exact": str(exact_simplify(f3 + flux3))}


def exact_diffeo_checks() -> Dict[str, Any]:
    h1 = ExactField(0, {(2, 0): 1})
    h2 = ExactField(0, {(2, 1): 1, (2, -1): -1})          # real combination
    h12 = D_h(h1, h2)
    hr1 = ExactField(0, {(1, 0): 1})
    hr2 = ExactField(0, {(1, 1): 1, (1, -1): -1})
    C = ExactField(2, {(2, 0): 1, (2, 1): sp.Rational(1, 2), (2, -2): sp.I / 3})
    L = 2
    # (a) trace-free projection obstruction: D_h on sigma alone closes only for rotations
    tf_comm = D_h(h1, D_h(h2, C)) - D_h(h2, D_h(h1, C))
    tf_obstruction = _mx(tf_comm - D_h(h12, C))
    rot_comm = D_h(hr1, D_h(hr2, C)) - D_h(hr2, D_h(hr1, C))
    rot_closure = _mx(rot_comm - D_h(D_h(hr1, hr2), C))
    DrC = D_h(hr1, C)
    rot_m = max(abs(complex(sp.N(DrC.c.get(k, 0) - sp.I * sp.sqrt(sp.Rational(3, 4) / sp.pi) * k[1] * v, 25)))
                for k, v in C.c.items())
    # (b) full symmetric-tensor action on (rho, sigma) closes exactly with sigma_c = +1
    rho = ExactField(0, {(0, 0): 2 * sp.sqrt(sp.pi), (2, 0): sp.Rational(1, 5)})
    a1 = A_full(h1, *A_full(h2, rho, C))
    a2 = A_full(h2, *A_full(h1, rho, C))
    d12 = A_full(h12, rho, C)
    full_closure = max(_mx(a1[0] - a2[0] - d12[0]), _mx(a1[1] - a2[1] - d12[1]))
    full_closure_wrong_sign = max(_mx(a1[0] - a2[0] + d12[0]), _mx(a1[1] - a2[1] + d12[1]))
    # Leibniz rule on sigma alone (spin terms cancel in |C|^2)
    DC = D_h(h1, C)
    leib = _mx(DC.mul(C.conj()) + C.mul(DC.conj()) - D_h(h1, C.mul(C.conj())))
    # (c) projected closure defect on the full tensor action equals minus the Q-flux
    rho_b = rho  # in band L
    P2 = tuple(x.project(L) for x in A_full(h2, rho_b, C))
    P1 = tuple(x.project(L) for x in A_full(h1, rho_b, C))
    K = [u.project(L) - v.project(L) - w.project(L)
         for u, v, w in zip(A_full(h1, *P2), A_full(h2, *P1), A_full(h12, rho_b, C))]
    Q2 = tuple(x.complement(L) for x in A_full(h2, rho_b, C))
    Q1 = tuple(x.complement(L) for x in A_full(h1, rho_b, C))
    Fq = [u.project(L) - v.project(L) for u, v in zip(A_full(h1, *Q2), A_full(h2, *Q1))]
    k_plus_f = max(_mx(K[0] + Fq[0]), _mx(K[1] + Fq[1]))
    k_norm = float(sp.N(sp.sqrt(_norm2(K[0]) + _norm2(K[1])), 20))
    # (d) Ward hierarchy of the corner area functional
    hW = ExactField(0, {(2, 0): 1, (2, 2): sp.Rational(1, 2), (2, -2): sp.Rational(1, 2)})
    rW = ExactField(0, {(2, 0): sp.Rational(1, 5), (2, 1): sp.Rational(1, 7), (2, -1): -sp.Rational(1, 7)})
    ward = exact_ward_hierarchy(hW, rW, C, L)
    rot_ward = exact_ward_hierarchy(hr1, rW, C, L)
    return {
        "test_fields": "sigma = 2Y20 + (1/2) 2Y21 + (i/3) 2Y2-2; h1 = Y20; h2 = Y21 - Y2-1; L = 2",
        "tracefree_only_closure_obstruction_max_abs": tf_obstruction,
        "rotation_closure_on_sigma_alone_max_abs": rot_closure,
        "rotation_acts_as_i_m_max_err": rot_m,
        "full_tensor_closure_max_abs": full_closure,
        "full_tensor_closure_wrong_sign_max_abs": full_closure_wrong_sign,
        "leibniz_abs_C2_max_abs": leib,
        "projected_full_closure_defect_norm": k_norm,
        "projected_defect_plus_flux_max_abs": k_plus_f,
        "ward_hierarchy_generic_h": ward,
        "ward_hierarchy_rotation_h": rot_ward,
        "ward_test_fields": "h = Y20 + (Y22 + Y2-2)/2; r = Y20/5 + (Y21 - Y2-1)/7; sigma as above",
    }


# ----------------------------------------------------------------------------------------------
# 4. Numerical L-scan with the independent quadrature engine
# ----------------------------------------------------------------------------------------------
def _scalar_exp_coeffs(kappa: float, axis: np.ndarray, band: int) -> Dict[Tuple[int, int], complex]:
    """exp(kappa n.a) = sum_l 4 pi i_l(kappa) sum_m conj(Y_lm(a)) Y_lm(n)."""
    th = math.acos(axis[2] / np.linalg.norm(axis))
    ph = math.atan2(axis[1], axis[0])
    out = {}
    for l in range(band + 1):
        il = spherical_in(l, kappa)
        for m in range(-l, l + 1):
            ylm = tc.swsh_theta(0, l, m, np.array([math.cos(th)]))[0] * complex(math.cos(m * ph), math.sin(m * ph))
            out[(l, m)] = 4 * math.pi * il * np.conj(ylm)
    return out


def smooth_spin2_coeffs(band: int, kE: float = 1.6, kB: float = 1.2) -> Dict[Tuple[int, int], complex]:
    """C = eth^2 (E + i B) with E = exp(kE n.a) and B = exp(kB n.b) (entire, not band-limited)."""
    a = np.array([0.3, -0.2, 0.93])
    b = np.array([-0.6, 0.5, 0.62])
    e = _scalar_exp_coeffs(kE, a, band)
    bb = _scalar_exp_coeffs(kB, b, band)
    out = {}
    for (l, m) in e:
        if l >= 2:
            f = math.sqrt(math.factorial(l + 2) / math.factorial(l - 2))
            out[(l, m)] = f * (e[(l, m)] + 1j * bb[(l, m)])
    return out


def numeric_D_h(grid: tc.SpinGrid, h_coeff: np.ndarray, C_coeff: np.ndarray, s: int = 2) -> np.ndarray:
    """Grid values of D_h C for spin-s C (coefficient vectors on the grid band)."""
    eh = grid.synth(1, grid.eth_coeff(0, h_coeff))
    ebh = grid.synth(-1, grid.ethbar_coeff(0, h_coeff))
    ebC = grid.synth(s - 1, grid.ethbar_coeff(s, C_coeff))
    eC = grid.synth(s + 1, grid.eth_coeff(s, C_coeff))
    out = (eh * ebC - ebh * eC) / (2j)
    if s != 0:
        lap = grid.synth(0, grid.ethbar_coeff(1, grid.eth_coeff(0, h_coeff)))
        out = out + 1j * (s / 2.0) * lap * grid.synth(s, C_coeff)
    return out


def numeric_A_full(grid: tc.SpinGrid, h: np.ndarray, rho: np.ndarray, sig: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Grid values of the full corner-metric Lie derivative (real-linear in (rho, sig))."""
    e2h = grid.synth(2, grid.eth_coeff(1, grid.eth_coeff(0, h)))
    eb2h = grid.synth(-2, grid.ethbar_coeff(-1, grid.ethbar_coeff(0, h)))
    sg = grid.synth(2, sig)
    drho = numeric_D_h(grid, h, rho, 0) + 0.5j * (eb2h * sg - e2h * np.conj(sg))
    dsig = numeric_D_h(grid, h, sig, 2) - 1j * e2h * grid.synth(0, rho)
    return drho, dsig


def numeric_L_scan(L_values: List[int], L_ref: int = 26) -> Dict[str, Any]:
    band = 3 * L_ref + 8
    grid = tc.SpinGrid(n_x=2 * band + 6, n_phi=4 * band + 8, band=band, spins=range(-3, 5))
    cdict = smooth_spin2_coeffs(L_ref + 30)
    Cfull = grid.from_dict(2, {k: v for k, v in cdict.items() if k[0] <= band})
    rdict = _scalar_exp_coeffs(1.1, np.array([0.7, 0.1, -0.7]), band)
    rfull = grid.from_dict(0, {k: 0.05 * v for k, v in rdict.items()})
    rfull[grid.pos[0][(0, 0)]] = 0.0
    lvec2 = grid.l_of(2)
    lvec0 = grid.l_of(0)
    one = grid.from_dict(0, {(0, 0): 2.0 * math.sqrt(math.pi)})
    h1 = grid.from_dict(0, {(2, 0): 1.0, (3, 1): 0.4, (3, -1): -0.4})
    h2 = grid.from_dict(0, {(2, 2): 0.5, (2, -2): 0.5, (3, 0): -0.7})
    h12 = grid.analyse(0, numeric_D_h(grid, h1, h2, 0))

    def S4_complete(cc: np.ndarray) -> float:
        g = grid.synth(2, cc)
        return float(np.real(grid.inner(np.abs(g) ** 2, np.abs(g) ** 2)))

    def proj_pair(L: int, a: np.ndarray, b: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        return grid.analyse(0, a, band=L), grid.analyse(2, b, band=L)

    def full_pair(a: np.ndarray, b: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        return grid.analyse(0, a), grid.analyse(2, b)

    def pair_norm(a: Tuple[np.ndarray, np.ndarray]) -> float:
        return float(math.sqrt(np.sum(np.abs(a[0]) ** 2) + np.sum(np.abs(a[1]) ** 2)))

    S4_ref = S4_complete(np.where(lvec2 <= L_ref, Cfull, 0))
    rows = []
    for L in L_values:
        cL = np.where(lvec2 <= L, Cfull, 0)
        rL = np.where(lvec0 <= L, rfull, 0)
        g = grid.synth(2, cL)
        rg = np.real(grid.synth(0, rL))
        a2 = np.abs(g) ** 2
        S4c = float(np.real(grid.inner(a2, a2)))
        p0 = grid.project(0, a2, L)
        S4p0 = float(np.real(grid.inner(p0, p0)))
        p4 = grid.project(4, g * g, L) if L >= 4 else np.zeros_like(g)
        S4p4 = float(np.real(grid.inner(p4, p4)))
        # quartic Ward identity W3 of the corner area functional with band-L projected transformations
        e2h = grid.synth(2, grid.eth_coeff(1, grid.eth_coeff(0, h1)))
        d0s = -1j * e2h
        d1r, d1s_tot = numeric_A_full(grid, h1, rL, cL)
        d1s = d1s_tot  # numeric_A_full uses rho = r here, so it is delta_1 sigma exactly
        Pd1r = grid.project(0, d1r, L)
        Pd1s = grid.project(2, d1s, L)
        rs = rg * g
        w_static = (-np.real(grid.inner(rg * rs, d0s)) - 0.5 * np.real(grid.inner(a2 * g, d0s)))
        W3_cont = w_static + 0.5 * np.real(grid.inner(a2, d1r)) + np.real(grid.inner(rs, d1s))
        W3_L = w_static + 0.5 * np.real(grid.inner(a2, Pd1r)) + np.real(grid.inner(rs, Pd1s))
        flux3 = (0.5 * np.real(grid.inner(a2 - grid.project(0, a2, L), d1r - Pd1r))
                 + np.real(grid.inner(rs - grid.project(2, rs, L), d1s - Pd1s)))
        # projected closure defect of the full tensor action on (rho, sigma) = (1 + r_L, sigma_L)
        rho = rL + one
        A2 = proj_pair(L, *numeric_A_full(grid, h2, rho, cL))
        A1 = proj_pair(L, *numeric_A_full(grid, h1, rho, cL))
        t1 = proj_pair(L, *numeric_A_full(grid, h1, *A2))
        t2 = proj_pair(L, *numeric_A_full(grid, h2, *A1))
        d12 = proj_pair(L, *numeric_A_full(grid, h12, rho, cL))
        K = (t1[0] - t2[0] - d12[0], t1[1] - t2[1] - d12[1])
        F2 = full_pair(*numeric_A_full(grid, h2, rho, cL))
        F1 = full_pair(*numeric_A_full(grid, h1, rho, cL))
        Q2 = (F2[0] - A2[0], F2[1] - A2[1])
        Q1 = (F1[0] - A1[0], F1[1] - A1[1])
        f1 = proj_pair(L, *numeric_A_full(grid, h1, *Q2))
        f2 = proj_pair(L, *numeric_A_full(grid, h2, *Q1))
        Fq = (f1[0] - f2[0], f1[1] - f2[1])
        Kn = pair_norm(K)
        kf = pair_norm((K[0] + Fq[0], K[1] + Fq[1]))
        rows.append({
            "L": L, "S4_complete": S4c, "S4_projected_spin0": S4p0, "S4_projected_spin4": S4p4,
            "rel_defect_spin0": 1.0 - S4p0 / S4c, "rel_defect_spin4": 1.0 - S4p4 / S4c,
            "complete_err_vs_ref": abs(S4c - S4_ref) / S4_ref,
            "projected_spin0_err_vs_ref": abs(S4p0 - S4_ref) / S4_ref,
            "W3_continuum": float(W3_cont), "W3_finite_L": float(W3_L), "Q_flux3": float(flux3),
            "W3_plus_flux3": float(W3_L + flux3),
            "closure_defect_norm": Kn, "closure_defect_plus_flux_norm": kf,
        })

    def nonincreasing(key: str, absval: bool = False, from_peak: bool = False) -> Dict[str, Any]:
        vals = [abs(r[key]) if absval else r[key] for r in rows]
        start = int(np.argmax(vals)) if from_peak else 0
        floor = 1e-12 * max(vals)
        tail = [max(v, floor) for v in vals[start:]]
        ok = all(tail[i + 1] <= tail[i] * (1 + 1e-9) for i in range(len(tail) - 1))
        return {"nonincreasing": bool(ok), "from_L": rows[start]["L"], "floor": floor}

    mono = {
        "rel_defect_spin0": nonincreasing("rel_defect_spin0"),
        "rel_defect_spin4": nonincreasing("rel_defect_spin4"),
        "complete_err_vs_ref": nonincreasing("complete_err_vs_ref"),
        "projected_spin0_err_vs_ref": nonincreasing("projected_spin0_err_vs_ref"),
        "abs_W3_flux_from_L2": nonincreasing("Q_flux3", absval=True),
        "abs_W3_flux_after_peak": nonincreasing("Q_flux3", absval=True, from_peak=True),
        "closure_defect_from_L2": nonincreasing("closure_defect_norm"),
        "closure_defect_after_peak": nonincreasing("closure_defect_norm", from_peak=True),
    }

    def rate(key: str, lo: int, hi: int) -> float:
        xs = [r["L"] for r in rows if lo <= r["L"] <= hi and abs(r[key]) > 1e-200]
        ys = [math.log(abs(r[key])) for r in rows if lo <= r["L"] <= hi and abs(r[key]) > 1e-200]
        return float(np.polyfit(xs, ys, 1)[0]) if len(xs) >= 3 else 0.0

    hi = max(L_values)
    rates = {
        "dlog_complete_err_dL": rate("complete_err_vs_ref", 6, min(hi, 14)),
        "dlog_projected_err_dL": rate("projected_spin0_err_vs_ref", 6, min(hi, 14)),
        "dlog_abs_flux3_dL": rate("Q_flux3", 6, min(hi, 14)),
        "dlog_closure_defect_dL": rate("closure_defect_norm", 6, min(hi, 14)),
        "fit_window": [6, min(hi, 14)],
    }
    return {"grid": {"n_x": grid.n_x, "n_phi": grid.n_phi, "band": grid.band},
            "data": "sigma = eth^2(E + iB), E = exp(1.6 n.a), B = exp(1.2 n.b); r = 0.05 (exp(1.1 n.c) - mean); "
                    "h1 = Y20 + 0.4 (Y31 - Y3-1), h2 = (Y22 + Y2-2)/2 - 0.7 Y30",
            "S4_reference_L": L_ref, "S4_reference": S4_ref, "rows": rows, "monotonicity": mono,
            "log_rates": rates,
            "max_abs_W3_continuum": max(abs(r["W3_continuum"]) for r in rows),
            "max_abs_W3_plus_flux3": max(abs(r["W3_plus_flux3"]) for r in rows),
            "max_closure_defect_plus_flux": max(r["closure_defect_plus_flux_norm"] for r in rows)}


def area_functional_tower(L: int = 4, eps_values: Tuple[float, ...] = (0.04, 0.08, 0.16)) -> Dict[str, Any]:
    """Finite-amplitude corner-area functional int sqrt(1 - |eps C|^2) by converged quadrature
    versus its Taylor tower with complete Gaunt tensors (through |C|^6) and with repeated projection."""
    band = 4 * L + 4
    grid = tc.SpinGrid(n_x=3 * band, n_phi=6 * band + 8, band=band, spins=range(-1, 5))
    cdict = smooth_spin2_coeffs(L)
    cL = grid.from_dict(2, {k: v for k, v in cdict.items() if k[0] <= L})
    g = grid.synth(2, cL)
    a2 = np.abs(g) ** 2
    nrm = float(np.max(a2))
    g = g / math.sqrt(nrm)
    a2 = np.abs(g) ** 2
    I2 = float(np.real(grid.inner(np.ones_like(a2), a2)))
    I4 = float(np.real(grid.inner(a2, a2)))
    I6 = float(np.real(grid.inner(a2, a2 * a2)))
    p0 = grid.project(0, a2, L)
    I4p = float(np.real(grid.inner(p0, p0)))
    rep = grid.project(2, p0 * g, L)
    I6p = float(np.real(grid.inner(rep, rep)))
    rows = []
    for eps in eps_values:
        exact = float(np.real(grid.inner(np.ones_like(a2), np.sqrt(1.0 - eps ** 2 * a2))))
        tower_c = 4 * math.pi - eps ** 2 * I2 / 2 - eps ** 4 * I4 / 8 - eps ** 6 * I6 / 16
        tower_p = 4 * math.pi - eps ** 2 * I2 / 2 - eps ** 4 * I4p / 8 - eps ** 6 * I6p / 16
        rows.append({"eps": eps, "exact_quadrature": exact, "complete_tower_err": abs(exact - tower_c),
                     "projected_tower_err": abs(exact - tower_p)})
    sl_c = float(np.polyfit(np.log([r["eps"] for r in rows]), np.log([r["complete_tower_err"] for r in rows]), 1)[0])
    sl_p = float(np.polyfit(np.log([r["eps"] for r in rows]), np.log([r["projected_tower_err"] for r in rows]), 1)[0])
    return {"L": L, "normalization": "max |C|^2 = 1 before scaling by eps", "I2": I2, "I4_complete": I4,
            "I4_projected": I4p, "I6_complete": I6, "I6_repeated_projected": I6p, "rows": rows,
            "loglog_slope_complete_tower_err": sl_c, "loglog_slope_projected_tower_err": sl_p}


def run_module1(write_outputs: bool = True, log_decision: bool = False, fast: bool = False) -> Dict[str, Any]:
    t0 = time.time()
    checks = tc.engine_self_checks(L=4 if fast else 5)
    scalar = paper2_scalar_controls()
    ex = []
    ex.append(spin2_channel_analysis(ExactField(2, {(2, 0): 1}), 2, "C = 2Y20 (E-mode quadrupole, analog of u = P2)"))
    ex.append(spin2_channel_analysis(ExactField(2, {(2, 2): 1}), 2, "C = 2Y22 (helicity-aligned quadrupole)"))
    ex.append(spin2_channel_analysis(ExactField(2, {(2, 0): 1, (3, 0): sp.I}), 3, "C = 2Y20 + i 2Y30 (chiral E+iB mixture)"))
    if not fast:
        ex.append(spin2_channel_analysis(ExactField(2, {(2, 0): 1}), 4, "C = 2Y20 at L = 4 (quartic band closed)"))
    for e in ex:
        assert e["channel_crossing_difference_exact"] == "0"
    sextic = spin2_sextic_control(ExactField(2, {(2, 0): 1}), 4)
    tensor = exact_tensor_crossing_L2() if not fast else {"skipped_in_fast_mode": True}
    diffeo = exact_diffeo_checks()
    scan = numeric_L_scan([2, 3, 4, 5, 6] if fast else list(range(2, 17)), L_ref=12 if fast else 26)
    tower = area_functional_tower(L=3 if fast else 4)
    for e in ex:
        e.pop("_exact", None)
    payload = {
        "module": "module1_spin2_gaunt_master_action",
        "engine_self_checks": checks,
        "paper2_scalar_positive_controls": scalar,
        "spin2_exact_channel_examples": ex,
        "spin2_exact_sextic_negative_control": sextic,
        "spin2_exact_tensor_crossing_L2": tensor,
        "spin2_exact_diffeomorphism_checks": diffeo,
        "spin2_numeric_L_scan": scan,
        "corner_area_functional_tower": tower,
        "runtime_seconds": time.time() - t0,
        "scope_note": ("Angular (S^2) algebra only: complete Gaunt contractions, sdiff(S^2) Ward identities and "
                       "closure for spin-2 corner data. Not a 4D constraint algebra, not a Wilsonian action."),
    }
    if write_outputs:
        tc.save_json_strict(OUT_JSON, payload)
    if log_decision:
        e0 = ex[0]
        tc.append_decision(
            "module1",
            "Extended the common Galerkin-Gaunt action to spin-2 corner data with exact 3j arithmetic",
            "Brief item 1: test whether complete Gaunt contractions remove the projected quartic defect for spin-2",
            f"2Y20 at L=2: spin-0 channel missing {e0['relative_missing_spin0']}, spin-4 channel missing "
            f"{e0['relative_missing_spin4']}; complete channels agree exactly; W1=W2=0 at L=2, "
            f"W3+Qflux={diffeo['ward_hierarchy_generic_h']['W3_plus_flux3_exact']}; full-tensor closure "
            f"{diffeo['full_tensor_closure_max_abs']}",
            "complete Gaunt removes the action defect exactly; Ward identities hold through cubic order and "
            "fail at quartic order by an exact Q-flux; sdiff closes on (area density, shear) not on shear alone",
        )
    return payload


if __name__ == "__main__":
    res = run_module1(write_outputs=True, log_decision=True)
    print("engine:", res["engine_self_checks"])
    for e in res["spin2_exact_channel_examples"]:
        print(e["label"], "| rel missing s0:", e["relative_missing_spin0"], "| s4:", e["relative_missing_spin4"],
              "| mismatch:", e["projected_channel_mismatch_over_full"])
    print("sextic:", res["spin2_exact_sextic_negative_control"])
    print("tensor:", res["spin2_exact_tensor_crossing_L2"])
    print("diffeo:", res["spin2_exact_diffeomorphism_checks"])
    sc = res["spin2_numeric_L_scan"]
    print("mono:", sc["monotonicity"], sc["log_rates"], sc["max_abs_W3_continuum"], sc["max_abs_W3_plus_flux3"],
          sc["max_closure_defect_plus_flux"])
    for r in sc["rows"]:
        print(r["L"], round(r["rel_defect_spin0"], 8), round(r["rel_defect_spin4"], 8), r["complete_err_vs_ref"],
              r["projected_spin0_err_vs_ref"], r["Q_flux3"], r["closure_defect_norm"])
    print("tower:", res["corner_area_functional_tower"]["loglog_slope_complete_tower_err"],
          res["corner_area_functional_tower"]["loglog_slope_projected_tower_err"])
    print("runtime", res["runtime_seconds"])
