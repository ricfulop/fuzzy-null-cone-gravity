"""Fixed loci of coordinate reflections z_k -> -z_k on a toric CY hypersurface (auditor code).

Follows the published algorithm in words (arXiv:2204.13115 Sec. 4.1): keep the invariant
monomials (even power of z_k), list the ambient loci fixed by sigma_k composed with a
2-torsion element of the GLSM torus, and test whether the invariant equation vanishes there.
Implementation is independent: exact integers, monomials from nonnegative solutions of
Q e = degree, Euler numbers from the intersection ring of toric.py.
"""
from fractions import Fraction as F
from itertools import product

from toric import Toric


def monomials(Q, degree):
    """All nonnegative integer e with Q e = degree (requires Q >= 0 entrywise)."""
    n = len(Q[0])
    if any(x < 0 for row in Q for x in row):
        raise ValueError("enumerator assumes a nonnegative weight matrix")
    out = []
    last = [max(j for j in range(n) if Q[r][j] > 0) for r in range(len(Q))]

    def rec(i, rem, e):
        if i == n:
            if all(r == 0 for r in rem):
                out.append(tuple(e))
            return
        caps = [rem[r] // Q[r][i] for r in range(len(Q)) if Q[r][i] > 0]
        if not caps:
            raise ValueError("coordinate with zero weights")
        forced = [r for r in range(len(Q)) if last[r] == i]
        if forced:
            # this coordinate is the last one that can absorb row r's remaining degree
            r0 = forced[0]
            if rem[r0] % Q[r0][i]:
                return
            choices = [rem[r0] // Q[r0][i]]
            if choices[0] > min(caps):
                return
        else:
            choices = range(min(caps) + 1)
        for k in choices:
            rec(i + 1, [rem[r] - k * Q[r][i] for r in range(len(Q))], e + [k])
    rec(0, list(degree), [])
    return out


def fixed_loci(T: Toric, Q, mons, k):
    """Return the maximal fixed loci of z_k -> -z_k as (S, dim_in_X, vanishing)."""
    n, r = T.n, len(Q)
    invariant = [m for m in mons if m[k] % 2 == 0]
    seen = {}
    trivial = False
    for g in product((0, 1), repeat=r):
        S = []
        for j in range(n):
            parity = sum(g[a] * Q[a][j] for a in range(r)) % 2
            if j == k:
                parity ^= 1
            if parity:
                S.append(j)
        S = frozenset(S)
        if not S:
            trivial = True
            continue
        if not T.is_face(S) or len(S) > 4:
            continue
        vanish = all(any(m[j] > 0 for j in S) for m in invariant)
        dim = (4 - len(S)) if vanish else (3 - len(S))
        if dim < 0:
            continue
        seen[S] = (dim, vanish)
    # keep loci not contained in another fixed locus
    loci = []
    for S, (dim, vanish) in seen.items():
        if any(S2 < S for S2 in seen):
            continue
        loci.append((tuple(sorted(S)), dim, vanish))
    return sorted(loci), trivial, len(invariant)


def o_plane_data(T: Toric, loci):
    """Euler numbers, cubes and O3 counts for the fixed loci."""
    o7, o3, o5 = [], 0, []
    for S, dim, vanish in loci:
        if dim == 2:
            if len(S) == 1 and not vanish:
                a = T.unit(S[0])
                chi = T.divisor_euler(a)
                cube = T.cy_triple(a, a, a)
            elif len(S) == 2 and vanish:
                chi = F(sum(1 for c in T.cones if set(S) <= c))  # toric surface
                cube = 12 - chi  # K^2 = 12 chi(O) - chi for a rational surface
            else:
                raise ValueError("unexpected O7 locus")
            o7.append({"S": list(S), "chi": chi, "cube": cube})
        elif dim == 0:
            if len(S) == 3 and not vanish:
                cnt = T.kappa(*S)
            elif len(S) == 4 and vanish:
                cnt = T.int4(tuple(sorted(S)))
            else:
                raise ValueError("unexpected O3 locus")
            o3 += cnt
        else:
            o5.append(list(S))
    chi_o7 = sum((x["chi"] for x in o7), F(0))
    cube_o7 = sum((x["cube"] for x in o7), F(0))
    return {
        "o7": o7, "n_o3": o3, "o5": o5,
        "chi_o7": chi_o7, "cube_o7": cube_o7,
        "q_op_cover": chi_o7 / 6 + F(o3) / 2,
    }


def h21_split(h11, h21, chi_fixed, h11_minus=0):
    """Lefschetz (2204.13115 Eq. 3.5): returns (h21_plus, h21_minus)."""
    h11_plus = h11 - h11_minus
    delta = F(4 + 2 * (h11_plus - h11_minus) - chi_fixed, 2)  # h21_+ - h21_-
    hp, hm = (h21 + delta) / 2, (h21 - delta) / 2
    return hp, hm
