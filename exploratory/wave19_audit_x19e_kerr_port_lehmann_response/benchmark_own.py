"""Audit X19E probe 2a: Paper II's Sigma_P benchmark from the auditor's own Wigner code.

Paper II (35f67a9, paper2/paper2_einstein_gravity.tex lines 166-197) quotes
||Sigma_P(E0=3)|| = 0.1605 at B = 6 for N = 32, g = 0.08, B_ext = 26 with 2,497 Fock
states. The vertex structure (3j(000) times the parity-symmetrized pair of 6j symbols,
times sqrt(k1 k2 / (w1 w2))) is read from Paper II's own read-only script
paper2/verification/projection_and_constraint_defects.py, lines 116-163. All angular
numbers here come from wigner_own.py. Costs are exact Fractions.
"""

from fractions import Fraction
from math import fsum, sqrt

from wigner_own import exact_sqrt_float, sixj_sq, threej000_sq

G_BENCH = 0.08
PROBE = Fraction(3)


def shear_cost(j, k):
    return k + Fraction((j - 1) * (j + 2), 2 * k)


def scalar_cost(j, k):
    return k + Fraction(j * (j + 1), 2 * k)


def angular(rank, probe_j, scalar_j, shear_j):
    """|C| = |3j(j_F, p, j_Z; 000)| sqrt((2p+1)(2j_F+1)(2j_Z+1))
    |sqrt(N-2){j_F p j_Z; (N+1)/2 (N-3)/2 (N-3)/2} + sqrt(N+2){j_F p j_Z; (N-3)/2 (N+1)/2 (N+1)/2}| / 2.
    """
    s3, q3 = threej000_sq(scalar_j, probe_j, shear_j)
    if s3 == 0:
        return 0.0
    if scalar_j > rank - 1 or shear_j > rank - 1:
        return 0.0
    big, small = rank + 1, rank - 3
    sa, qa = sixj_sq(2 * scalar_j, 2 * probe_j, 2 * shear_j, big, small, small)
    sb, qb = sixj_sq(2 * scalar_j, 2 * probe_j, 2 * shear_j, small, big, big)
    term = (sqrt(rank - 2) * sa * exact_sqrt_float(qa)
            + sqrt(rank + 2) * sb * exact_sqrt_float(qb))
    pref = exact_sqrt_float(q3 * (2 * probe_j + 1) * (2 * scalar_j + 1) * (2 * shear_j + 1))
    return abs(pref * term / 2)


def pair_table(rank=32, cutoff=26, j_cap=6, k_cap=19):
    """All (F, Z) pairs with nonzero vertex to the probe Z(2,1) and cost <= cutoff.

    j_cap/k_cap reproduce Paper II's verification caps; pass None for the natural rank caps.
    Returns a list of (j_F, k_F, j_Z, k_Z, cost(Fraction), vertex(float)).
    """
    j_max = rank - 1 if j_cap is None else j_cap
    k_max = int(cutoff) if k_cap is None else k_cap
    rows = []
    for jf in range(2, j_max + 1):
        for jz in range(2, j_max + 1):
            c = angular(rank, 2, jf, jz)
            if c <= 1e-12:
                continue
            for kf in range(1, k_max + 1):
                ef = scalar_cost(jf, kf)
                if ef > cutoff:
                    continue
                for kz in range(1, k_max + 1):
                    ez = shear_cost(jz, kz)
                    if ef + ez <= cutoff:
                        v = c * sqrt(kf * kz / float(ef * ez))
                        rows.append((jf, kf, jz, kz, ef + ez, v))
    return rows


def sigma_norms(rows, budgets=(6, 14, 24), g=G_BENCH, z=3.0):
    """At these budgets P is the probe plus retained pairs; Sigma_P(z) restricted to the
    probe row is sum over excluded pairs of g^2 v^2 / (z - E). Since the 1<->2 vertex
    couples pairs only to the probe, Sigma_P is rank one: norm = |that sum| (B=6 case
    has n_P = 1; for larger B the other P rows of Sigma_P vanish identically)."""
    out = {}
    for b in budgets:
        terms = [(g * v) ** 2 / (float(e) - z) for (_, _, _, _, e, v) in rows if e > b]
        out[b] = fsum(terms)
    return out


def run():
    capped = pair_table()
    uncapped = pair_table(j_cap=None, k_cap=None)
    norms_c = sigma_norms(capped)
    norms_u = sigma_norms(uncapped)
    lowest = min(float(r[4]) for r in capped)
    return {
        "capped_j6_k19": {"dimension": len(capped) + 1,
                          "norms": {str(k): v for k, v in norms_c.items()},
                          "bare_pair_edge": lowest,
                          "resolvent_distance_B6": lowest - 3.0},
        "natural_caps_j31_kBext": {"dimension": len(uncapped) + 1,
                                   "norms": {str(k): v for k, v in norms_u.items()}},
        "paper_quote": {"dimension": 2497, "norm_B6": 0.1605, "norm_B14": 0.1321,
                        "norm_B24": 0.0253},
    }


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=2))
