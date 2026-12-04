# Provenance: verbatim copy of f82aad1:exploratory/wave21_track21c_rigid_e7_proton_safety/flux.py (Wave 21 Track 21C, read with git show; this line added).
"""Flux data of the rigid E7 model: Theta, chiral indices, HRR multiplicities, tadpoles.

Conventions frozen in decisions.tsv (G004, F001-F005). Exact Fraction arithmetic.
"""
from __future__ import annotations

from fractions import Fraction as Fr

import e7
import geometry as geo

C = e7.C
M = geo.gram_sigma()                         # (sigma, E1, E2, F)
KP = geo.k_sigma_pairings()[0]               # D_alpha . K_Sigma = (0,-1,-1,-1)
C56P = [5, 3, 0, 1]                          # D_alpha . C56
D56_COEF = [0, 1, 4, 4]                      # C56 = Sigma.(F_E1 + 4F_E2 + 4F_F)
PHI_R = [2, 4, 6, 4, 2, 1, 3]                # remainder flux on C_rem, C_rem^2 = -2
CREM2 = -2

H = Fr(1, 2)
P0 = {"n": (0, -3 * H, 0, 3 * H), "phi5": (0, -5, 2, 3), "phi6": (1, -7 * H, 1, -H)}
P20 = {"n": (0, -3 * H, 0, 3 * H), "phi5": (0, -4, -1, 5), "phi6": (1, -5 * H, -1, 3 * H)}

COPIES = {"A": (H, 1, H), "B": (H, 0, H), "C": (H, 0, -H)}   # (b4,b5,b6) of d^c and L
Q_B = (3 * H, 1, H)
UC_B = (3 * H, 1, H)
EC_B = (3 * H, 1, H)
HU_B = (-3, -2, -1)
SINGLETS_56 = {"S1": (5 * H, 2, 3 * H), "S2": (5 * H, 2, H), "nuc": (5 * H, 1, H)}


def hd_b(copy):
    """H_d charges from Q d^c H_d neutrality."""
    d = COPIES[copy]
    return tuple(-(q + x) for q, x in zip(Q_B, d))


def flux_matrix(n, phi5, phi6):
    n = [Fr(x) for x in n]
    rows = [[2 * x for x in n], [4 * x for x in n], [6 * x for x in n], [5 * x for x in n],
            [Fr(x) for x in phi5], [Fr(x) for x in phi6], [3 * x for x in n]]
    return rows


def c_phi(phi):
    return [[sum(C[i][j] * phi[j][a] for j in range(7)) for a in range(4)] for i in range(7)]


def theta(phi):
    """Theta_{i beta} = -sum_j C_ij sum_alpha phi_{j alpha} M_{alpha beta}  (7 x 4)."""
    cp = c_phi(phi)
    return [[-sum(cp[i][a] * M[a][b] for a in range(4)) for b in range(4)] for i in range(7)]


def theta_on(phi, pairing):
    """Theta_{i,D} = -sum_alpha (C phi)_{i alpha} (D_alpha . D) for a class D on Sigma."""
    cp = c_phi(phi)
    return [-sum(cp[i][a] * pairing[a] for a in range(4)) for i in range(7)]


def theta_sigma_a(phi):
    """Column of sigma_A restricted to Sigma: sigma_A|Sigma = -(4 F_sigma + 3 F_E1)|Sigma."""
    th = theta(phi)
    return [-(4 * th[i][0] + 3 * th[i][1]) for i in range(7)]


def b7_from(b456, y):
    """Full 7-vector b for an SM weight: only b3 (via Y) and b4,b5,b6 enter (rows 1,2,7 of C phi vanish)."""
    b4, b5, b6 = (Fr(x) for x in b456)
    b3 = Fr(6, 5) * (Fr(y) + b4)
    return [Fr(0), Fr(0), b3, b4, b5, b6, Fr(0)]


def chi56(phi, b456):
    """Chiral index on C56: b_i Theta_{i,C56} (only rows 4,5,6 contribute)."""
    t = theta_on(phi, C56P)
    return sum(Fr(b) * t[3 + k] for k, b in enumerate(b456))


def chi133(phi, b456):
    t = theta_on(phi, KP)
    return sum(Fr(b) * t[3 + k] for k, b in enumerate(b456))


def c1_data(phi, b7):
    cp = c_phi(phi)
    v = [-sum(b7[i] * cp[i][a] for i in range(7)) for a in range(4)]
    cpr = [sum(C[i][j] * PHI_R[j] for j in range(7)) for i in range(7)]
    r = -sum(b7[i] * cpr[i] for i in range(7))
    sq = sum(v[a] * M[a][b] * v[b] for a in range(4) for b in range(4)) + CREM2 * r * r
    ck = sum(v[a] * KP[a] for a in range(4))
    return v, r, sq, ck


def n_bulk(phi, b456, y):
    """HRR multiplicity n_beta = chi_beta/2 - c1(L_beta)^2/2 - 1, chi_beta = c1.K_Sigma."""
    _, _, sq, ck = c1_data(phi, b7_from(b456, y))
    return ck / 2 - sq / 2 - 1


def tadpole_vertical(phi):
    return -H * sum(C[i][j] * phi[i][a] * phi[j][b] * M[a][b]
                    for i in range(7) for j in range(7) for a in range(4) for b in range(4))


def tadpole_remainder():
    return -H * CREM2 * sum(C[i][j] * PHI_R[i] * PHI_R[j] for i in range(7) for j in range(7))


def primitivity_rows(n, phi5, phi6):
    """Rows whose primitivity must hold: n (rows 1,2,3,4,7 are multiples), phi5, phi6."""
    return [list(map(Fr, n)), list(map(Fr, phi5)), list(map(Fr, phi6))]


def primitivity_u_coeffs(row):
    """sum_alpha phi_alpha w_alpha as coefficients of u = (t1, t2+3t5, t3+t5, t4) (paper Eq.)."""
    ps, pe1, pe2, pf = row
    return [pe2 + ps, pe1 + ps, pf + 2 * ps, pf + pe1 + pe2]


def primitive_ray(rows):
    """Exact test: does some u > 0 make every row primitive? Returns a witness u or None.

    Kernel of the (<=3) x 4 coefficient matrix; positive vector found by vertex search of the
    kernel cone intersected with u >= 1 (exact rational LP by enumeration, dimension <= 4).
    """
    A = [primitivity_u_coeffs(r) for r in rows]
    return _positive_kernel_vector(A)


def _rref(A):
    A = [list(map(Fr, r)) for r in A]
    piv = []
    r = 0
    for c in range(len(A[0]) if A else 0):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def kernel_basis(A, ncols=4):
    R, piv = _rref(A) if A else ([], [])
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)] * ncols
        v[f] = Fr(1)
        for row, pc in zip(R, piv):
            v[pc] = -row[f]
        basis.append(v)
    return basis


def _positive_kernel_vector(A):
    K = kernel_basis(A)
    if not K:
        return None
    k = len(K)
    if k == 1:
        v = K[0]
        if all(x > 0 for x in v):
            return v
        if all(x < 0 for x in v):
            return [-x for x in v]
        return None
    # general: find lambda with sum lambda_j K_j > 0 componentwise.
    # Exact approach: the set {lambda : K^T lambda >= 1} is a polyhedron in R^k; test
    # vertices formed by k tight constraints (4 choose k candidates).
    import itertools
    rows = [[K[j][c] for j in range(k)] for c in range(4)]
    for combo in itertools.combinations(range(4), k):
        sub = [rows[c] + [Fr(1)] for c in combo]
        R, piv = _rref(sub)
        if len(piv) < k or any(p >= k for p in piv):
            continue
        lam = [Fr(0)] * k
        for row, pc in zip(R, piv):
            lam[pc] = row[k]
        u = [sum(lam[j] * K[j][c] for j in range(k)) for c in range(4)]
        if all(x >= 1 for x in u):
            return u
    return None


def t_from_u(u, w=None):
    """A Kahler point t > 0 realizing u: t1=u1, t4=u4, t5=w in (0, min(u2/3, u3)), t2=u2-3w, t3=u3-w."""
    u = [Fr(x) for x in u]
    if w is None:
        w = min(u[1] / 3, u[2]) / 2
    return (u[0], u[1] - 3 * w, u[2] - w, u[3], w)


# Paper Table 1 (P0): ((SM rep, Y, (b4,b5,b6)), multiplicity)
TABLE1 = [
    (("(1,2)", Fr(-1, 2), (3, 2, 1)), 18), (("(1,2)", H, (-3, -2, -1)), 18),
    (("(1,2)", Fr(-1, 2), (-2, -2, -1)), 4), (("(1,2)", H, (2, 2, 1)), 4),
    (("(1,2)", Fr(-1, 2), (-2, -1, -1)), 19), (("(1,2)", H, (2, 1, 1)), 16),
    (("(1,2)", Fr(-1, 2), (-2, -1, 0)), 24), (("(1,2)", H, (2, 1, 0)), 27),
    (("(3b,1)", Fr(1, 3), (3, 2, 1)), 21), (("(3,1)", Fr(-1, 3), (-3, -2, -1)), 21),
    (("(3b,1)", Fr(1, 3), (-2, -2, -1)), 3), (("(3,1)", Fr(-1, 3), (2, 2, 1)), 3),
    (("(3b,1)", Fr(1, 3), (-2, -1, -1)), 16), (("(3,1)", Fr(-1, 3), (2, 1, 1)), 13),
    (("(3b,1)", Fr(1, 3), (-2, -1, 0)), 21), (("(3,1)", Fr(-1, 3), (2, 1, 0)), 24),
    (("(3b,1)", Fr(-2, 3), (-1, -1, -1)), 6), (("(3,1)", Fr(2, 3), (1, 1, 1)), 3),
    (("(3b,1)", Fr(-2, 3), (-1, -1, 0)), 1), (("(3,1)", Fr(2, 3), (1, 1, 0)), 4),
    (("(3b,1)", Fr(-2, 3), (-1, 0, 0)), 19), (("(3,1)", Fr(2, 3), (1, 0, 0)), 19),
    (("(3,2)", Fr(1, 6), (-1, -1, -1)), 5), (("(3b,2)", Fr(-1, 6), (1, 1, 1)), 2),
    (("(3,2)", Fr(1, 6), (-1, -1, 0)), 0), (("(3b,2)", Fr(-1, 6), (1, 1, 0)), 3),
    (("(3,2)", Fr(1, 6), (-1, 0, 0)), 16), (("(3b,2)", Fr(-1, 6), (1, 0, 0)), 16),
    (("(3,2)", Fr(-5, 6), (0, 0, 0)), 0), (("(3b,2)", Fr(5, 6), (0, 0, 0)), 0),
    (("(1,1)", Fr(1), (-1, -1, -1)), 6), (("(1,1)", Fr(-1), (1, 1, 1)), 3),
    (("(1,1)", Fr(1), (-1, -1, 0)), 1), (("(1,1)", Fr(-1), (1, 1, 0)), 4),
    (("(1,1)", Fr(1), (-1, 0, 0)), 15), (("(1,1)", Fr(-1), (1, 0, 0)), 15),
]


def table1_check(phi):
    rows = []
    for (rep, y, b), want in TABLE1:
        got = n_bulk(phi, b, y)
        rows.append((rep, y, b, want, got))
    return rows


def paper_coset_summary():
    phi = flux_matrix(**P0)
    th = theta(phi)
    t1 = table1_check(phi)
    return {
        "theta_rows_4_5_6": [[int(x) for x in th[i]] for i in (3, 4, 5)],
        "theta_rows_1_2_3_7_zero": all(th[i][a] == 0 for i in (0, 1, 2, 6) for a in range(4)),
        "theta_sigma_A_col": [int(x) for x in theta_sigma_a(phi)][3:6],
        "rT_theta_X20A": [int(sum(r * th[i][a] for i, r in enumerate([0, 0, 0, 1, 0, 1, 1]))) for a in range(4)],
        "chi56_Q": chi56(phi, Q_B),
        "chi56_dc_copies": {k: chi56(phi, v) for k, v in COPIES.items()},
        "chi56_singlets": {k: chi56(phi, v) for k, v in SINGLETS_56.items()},
        "chi133_32_total": sum(chi133(phi, b) for b in ((-1, -1, -1), (-1, -1, 0), (-1, 0, 0))),
        "tadpole_vertical": tadpole_vertical(phi),
        "tadpole_remainder": tadpole_remainder(),
        "tadpole_vertical_P20": tadpole_vertical(flux_matrix(**P20)),
        "table1_all_match": all(w == g for *_, w, g in t1),
        "table1_mismatches": [(r, str(y), b, w, str(g)) for r, y, b, w, g in t1 if w != g],
        "primitive_u": primitive_ray(primitivity_rows(**P0)),
    }


if __name__ == "__main__":
    import pprint
    pprint.pprint(paper_coset_summary())
