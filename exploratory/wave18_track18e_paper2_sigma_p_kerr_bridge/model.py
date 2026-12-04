"""Paper II interacting Wigner-6j occupation-budget sector, two independent builders.

The Hamiltonian is Paper II's (tex line 189; verification script
``projection_and_constraint_defects.py``, function
``evaluate_prop2_occupation_budget_resolvent`` at main 35f67a9):

    H = H0 + g V3,  H0 = Q_N (diagonal: energy of a Fock state equals its cost),
    probe |Z(j=2, k=1)>  with E0 = omega_{1,2} = 3,
    pair  |F(j1, k1), Z(j2, k2)>  with E = omega^(0)_{k1,j1} + omega_{k2,j2},
    <pair|V|probe> = C^(N)(j1, j2) sqrt(k1 k2) / sqrt(omega^(0)_{k1,j1} omega_{k2,j2}),
    omega_{k,j} = k + (j-1)(j+2)/(2k)  (spin 2),  omega^(0)_{k,j} = k + j(j+1)/(2k)  (scalar).

Channel rules:
    "paper": exactly the published code (2 <= j1, j2 <= 6 and 1 <= k1, k2 <= 19),
    "full":  2 <= j1, j2 <= N - 1 and every k >= 1 with total cost <= B_ext
             (the code caps are lifted; this is the object whose B_ext -> infinity
             and N -> infinity limits are studied).

Builder A ("float"): float costs, Paper II's own 6j/3j helpers (copied verbatim in
paper2_copy/). Builder C ("exact"): Fraction costs and the independent Racah code
in wigner_exact.py. They share no vertex or enumeration code.
"""

from __future__ import annotations

import math
import os
import sys
from fractions import Fraction

import numpy as np

import wigner_exact as wx

HERE = os.path.dirname(os.path.abspath(__file__))

PROBE_J, PROBE_K = 2, 1
E0 = 3.0


# ---------------------------------------------------------------- builder A ----
def _paper2_helpers():
    path = os.path.join(HERE, "paper2_copy")
    if path not in sys.path:
        sys.path.insert(0, path)
    from fuzzy_scaling_resolution import exact_wigner_3j_float, exact_wigner_6j_float  # noqa: E402

    return exact_wigner_3j_float, exact_wigner_6j_float


def couplings_A(N: int, jmax: int) -> dict:
    """C^(N)(j1, j2) with Paper II's float helpers, for 2 <= j1, j2 <= jmax."""
    w3f, w6f = _paper2_helpers()
    two_jl, two_jr = N + 1, N - 3
    out = {}
    for j1 in range(2, jmax + 1):
        for j2 in range(max(2, j1 - 2), min(jmax, j1 + 2) + 1):
            if (j1 + j2 + 2) % 2:
                continue
            w3 = w3f(j1, 2, j2, 0, 0, 0)
            if abs(w3) <= 1e-12:
                continue
            s6m = math.sqrt(N - 2) * w6f(2 * j1, 4, 2 * j2, two_jl, two_jr, two_jr)
            s6p = math.sqrt(N + 2) * w6f(2 * j1, 4, 2 * j2, two_jr, two_jl, two_jl)
            val = 0.5 * math.sqrt((2 * j1 + 1) * 5 * (2 * j2 + 1)) * w3 * (s6m + s6p)
            if abs(val) > 1e-12:
                out[(j1, j2)] = abs(val)
    return out


def build_A(N: int, B_ext: float, g: float, rule: str = "paper") -> dict:
    """Float builder (A). Returns energies, couplings and labels (probe at index 0)."""
    if rule == "paper":
        cpl = couplings_A(N, 6)
        kmax = 19
    elif rule == "full":
        cpl = couplings_A(N, N - 1)
        kmax = None
    else:
        raise ValueError(rule)
    energies = [E0]
    couplings = [0.0]
    labels = [(PROBE_J, PROBE_K, -1, -1)]
    for (j1, j2), c in sorted(cpl.items()):
        t1 = 0.5 * j1 * (j1 + 1)
        t2 = 0.5 * (j2 - 1) * (j2 + 2)
        k1 = 1
        while True:
            if kmax is not None and k1 > kmax:
                break
            e1 = k1 + t1 / k1
            if e1 >= B_ext:
                if k1 * k1 >= t1:
                    break
                k1 += 1
                continue
            k2 = 1
            while True:
                if kmax is not None and k2 > kmax:
                    break
                e2 = k2 + t2 / k2
                if e1 + e2 <= B_ext + 1e-12:
                    energies.append(e1 + e2)
                    couplings.append(g * c * math.sqrt(k1 * k2) / math.sqrt(e1 * e2))
                    labels.append((j1, k1, j2, k2))
                elif k2 * k2 >= t2:
                    break
                k2 += 1
            k1 += 1
    return {
        "E": np.array(energies, dtype=float),
        "V": np.array(couplings, dtype=float),
        "labels": labels,
        "N": N,
        "B_ext": B_ext,
        "g": g,
        "rule": rule,
        "builder": "A",
    }


# ---------------------------------------------------------------- builder C ----
def omega_gr(j: int, k: int) -> Fraction:
    return Fraction(k) + Fraction((j - 1) * (j + 2), 2 * k)


def omega_sc(j: int, k: int) -> Fraction:
    return Fraction(k) + Fraction(j * (j + 1), 2 * k)


def couplings_C(N: int, jmax: int) -> dict:
    out = {}
    for j1 in range(2, jmax + 1):
        for j2 in range(2, jmax + 1):
            c = wx.vertex_coefficient(N, j1, j2)
            if c > 0:
                out[(j1, j2)] = c
    return out


def _k_range(t_num: Fraction, budget: Fraction):
    """All integers k >= 1 with k + t/k <= budget (the set is an interval)."""
    ks = []
    k = 1
    while True:
        val = Fraction(k) + t_num / k
        if val <= budget:
            ks.append(k)
        elif k * k >= t_num:
            break
        k += 1
    return ks


def build_C(N: int, B_ext, g, rule: str = "paper") -> dict:
    """Exact builder (C): Fraction energies, independent Racah vertices.

    B_ext and g are converted with Fraction(str(x)) so decimal inputs are exact.
    Energies are exact rationals; |V|^2 = g^2 C^2 k1 k2 / (w1 w2) is formed from the
    50-digit C^2 and the exact rational k1 k2 / (w1 w2), rounded once to float.
    """
    Bx = Fraction(str(B_ext))
    if rule == "paper":
        cpl = couplings_C(N, 6)
        kcap = 19
    elif rule == "full":
        cpl = couplings_C(N, N - 1)
        kcap = None
    else:
        raise ValueError(rule)
    E_exact = [Fraction(3)]
    w_sq = [0.0]  # |V|^2 / g^2 as float (mpmath-rounded)
    labels = [(PROBE_J, PROBE_K, -1, -1)]
    for (j1, j2), c in sorted(cpl.items()):
        c2 = float(c * c)
        t1 = Fraction(j1 * (j1 + 1), 2)
        t2 = Fraction((j2 - 1) * (j2 + 2), 2)
        for k1 in _k_range(t1, Bx):
            if kcap is not None and k1 > kcap:
                continue
            e1 = omega_sc(j1, k1)
            for k2 in _k_range(t2, Bx - e1):
                if kcap is not None and k2 > kcap:
                    continue
                e2 = omega_gr(j2, k2)
                E_exact.append(e1 + e2)
                r = Fraction(k1 * k2) / (e1 * e2)
                w_sq.append(c2 * (r.numerator / r.denominator))
                labels.append((j1, k1, j2, k2))
    gf = float(Fraction(str(g)))
    W = np.array(w_sq, dtype=float) * gf * gf
    return {
        "E_exact": E_exact,
        "E": np.array([float(e) for e in E_exact], dtype=float),
        "V2": W,  # |V_q|^2 including g^2 (probe entry 0)
        "labels": labels,
        "N": N,
        "B_ext": float(Bx),
        "g": gf,
        "rule": rule,
        "builder": "C",
    }


def split_PQ(E: np.ndarray, B: float):
    """Index sets of P = 1[cost <= B] and Q (probe kept at index 0 when 3 <= B)."""
    inP = E <= B + 1e-12
    return np.where(inP)[0], np.where(~inP)[0]
