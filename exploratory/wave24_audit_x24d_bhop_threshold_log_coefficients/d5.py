"""Dimension-five spot checks (probe 5): charge screen, flavour counts, D5 benchmark caps.

The cap formula is X24C's degenerate-wino benchmark (re-implemented here, not imported):
C6 = (c5/M_str) * alpha2(M_S)/(8 pi M_S) * A_L * A_SM * A_MSSM, with
A_SM = prod_i (alpha_i(MZ)/alpha_i(M_S))^(gamma_i/(2|b_i|) sign) as in X24C, and
Gamma = m_p/(32 pi) (1 - m_M^2/m_p^2)^2 |W C6|^2.  This is an arithmetic reproduction of
the frozen caps, not a re-derivation of the anomalous dimensions.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import hypot, pi, prod, sqrt

from equivariant import addc, scalec, spin10_data
from running import K, MSSM_B, SM_B, rk4, run

SPECIES = {  # (Y, 3(B-L))
    "Q": (Q(1, 6), 1), "u": (Q(-2, 3), -1), "d": (Q(1, 3), -1), "L": (Q(-1, 2), -3),
    "e": (Q(1), 3), "N": (Q(0), 3), "T": (Q(-1, 3), -2), "Tbar": (Q(1, 3), 2),
}


def charge_screen():
    data = spin10_data()
    chars = dict(data["spinor"])
    chars.update({k: data["vector"][k] for k in ("T", "Tbar")})
    vertices = {"QQT": "Q Q T", "ueT": "u e T", "dNT": "d N T", "QLTbar": "Q L Tbar", "udTbar": "u d Tbar"}
    operators = {"QQQL": "Q Q Q L", "ucucdcec": "u u d e"}
    out = {}
    for name, fields in list(vertices.items()) + list(operators.items()):
        fs = fields.split()
        y = sum(SPECIES[f][0] for f in fs)
        bl = sum(SPECIES[f][1] for f in fs)
        ch = addc(*(tuple(chars[f]) for f in fs))
        out[name] = {"Y": y, "3(B-L)": bl, "Wilson": list(ch), "allowed": y == 0 and bl == 0 and ch == (0, 0)}
    return out


def hook_content_dim(shape, n):
    """Dimension of the GL(n) irrep with Young diagram `shape` (hook-content formula)."""
    num, den = 1, 1
    for i, row in enumerate(shape):
        for j in range(row):
            num *= n + j - i
            arm = row - j - 1
            leg = sum(1 for r in shape[i + 1:] if r > j)
            den *= arm + leg + 1
    return num // den


def flavour_counts(generations=3):
    # QQQL: colour epsilon (antisymmetric) x SU(2) mixed symmetry [2,1] on the three Q;
    # chiral superfields commute, so the flavour tensor carries [2,1]: dim 8 per L flavour.
    qqql = hook_content_dim((2, 1), generations) * generations
    # Explicit enumeration as a cross-check: multisets of three Q flavours with weight
    # (number of distinct labels - 1), i.e. 1 for two equal labels and 2 for three distinct.
    enum = sum(len(set(q)) - 1 for q in combinations_with_replacement(range(generations), 3)) * generations
    # u^c u^c d^c e^c: the colour epsilon makes the two u^c antisymmetric in flavour.
    uude = len(list(combinations(range(generations), 2))) * generations * generations
    return {"QQQL": qqql, "QQQL_enumeration": enum, "ucucdcec": uude}


def qcd_run(g0, mu0, mu1, nf, steps=400):
    b0 = 11 - 2 * nf / 3
    b1 = 102 - 38 * nf / 3
    return rk4(lambda y: [-K * y[0] ** 3 * (b0 + K * b1 * y[0] ** 2)], [g0], mu0, mu1, steps)[0]


def caps(alpha_s=0.118, mt=172.57, g_str=0.7, ms_values=(1e10, 1e11, 1e12)):
    mz = 91.1876
    gz = sqrt(4 * pi * alpha_s)
    gb = qcd_run(gz, mz, 4.18, 5)
    g2gev = qcd_run(gb, 4.18, 2.0, 4)
    a_long = (gb * gb / (gz * gz)) ** (6 / 23) * (g2gev * g2gev / (gb * gb)) ** (6 / 25)
    alpha_mz = [1 / (0.6 * 127.93 * (1 - 0.23122)), 1 / (127.93 * 0.23122), alpha_s]
    m_p, m_pi, m_k = 0.938272, 0.134977, 0.493677
    hbar, year = 6.582119569e-25, 31557600.0
    channels = {
        "e_pi": (2.4e34, m_pi, (0.151 + hypot(0.014, 0.008, 0.026)) / sqrt(2)),
        "nu_K": (5.9e33, m_k, 0.1006 + hypot(0.0080, 0.0060, 0.0046)),
    }
    rows = []
    for ms in ms_values:
        r = run(ms, g_str, alpha_s, mt)
        inv_ms, inv_dr, inv_str = r["inv_ms"], r["inv_dr"], r["inv_str"]
        a_sm = prod((alpha_mz[i] * inv_ms[i]) ** (-gam / (2 * SM_B[i]))
                    for i, gam in enumerate((1 / 10, 9 / 2, 4)))
        a_mssm = prod((inv_str[i] / inv_dr[i]) ** (-gam / (2 * MSSM_B[i]))
                      for i, gam in enumerate((2 / 5, 6, 8)))
        wino = 1 / (8 * pi * inv_ms[1] * ms)
        unit = a_long * a_sm * a_mssm * wino / r["mstr"]
        row = {"MS_GeV": ms}
        for name, (tau, meson, w) in channels.items():
            pref = m_p / (32 * pi) * (1 - (meson / m_p) ** 2) ** 2
            amp = sqrt(hbar / (tau * year * pref))
            row[name] = amp / (w * unit)
        rows.append(row)
    return rows


def triplet_coupling():
    """Which single-region cross-section holonomies leave the colour triplets of the 10 light."""
    data = spin10_data()
    tk = set(map(tuple, data["triplet_kernel"]))
    classes = {k: set(map(tuple, v["kernel"])) for k, v in data["classes"].items()}
    shared = sorted(k for k, ker in classes.items() if ker == tk)
    return {"triplet_kernel": sorted(tk), "class_with_same_kernel": shared}


if __name__ == "__main__":
    print(charge_screen())
    print(flavour_counts())
    print(caps())
    print(triplet_coupling())
