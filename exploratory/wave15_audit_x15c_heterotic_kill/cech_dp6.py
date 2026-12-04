"""Exact weight-zero Cech checks on one dP6 factor (independent of Track 15C).

Verifies, with exact rational linear algebra:
  1. h^1(dP6, O(-D_a - D_b)) = 1 for the 9 disjoint pairs and 0 for the 6
     adjacent pairs, and that this matches -chi from Riemann-Roch, so all of
     H^1 sits in torus weight 0;
  2. the secondary-differential constant kappa_{ab} = z_a beta^(a) - z_b beta^(b)
     (the map H^1(wedge^2 E*) -> H^0(S^2 6O*) is X_ab -> kappa_ab l_a l_b) is a
     nonzero global constant for every disjoint pair;
  3. naturality: every hexagon rotation sends the normalized class X_ab
     (kappa = 1, placed in the summand e_a* ^ e_b*) to +X_{rho a, rho b}.
     For the half-turn on (D_a, D_{a+3}) this combines the wedge sign and
     the cocycle sign, so g^6 acts trivially (Reg_Z6, not the odd characters).
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations

NCHART = 6


def chart_rays(a):
    return frozenset({a % 6, (a + 1) % 6})


def rays_of(subset):
    out = None
    for a in subset:
        r = chart_rays(a)
        out = r if out is None else out & r
    return out


def cochains(p, negset):
    """Sorted (p+1)-subsets of charts whose intersection cone avoids negset."""
    return [A for A in combinations(range(NCHART), p + 1) if not (rays_of(A) & negset)]


def differential(p, neg_src, neg_tgt=None):
    """Matrix of d: C^p(neg_src) -> C^{p+1}(neg_tgt) in weight 0 (restrictions are 1)."""
    if neg_tgt is None:
        neg_tgt = neg_src
    src = cochains(p, neg_src)
    tgt = cochains(p + 1, neg_tgt)
    sidx = {A: i for i, A in enumerate(src)}
    mat = [[Fraction(0)] * len(src) for _ in tgt]
    for r, B in enumerate(tgt):
        for j in range(len(B)):
            face = B[:j] + B[j + 1:]
            if face in sidx:
                mat[r][sidx[face]] += (-1) ** j
    return mat, src, tgt


def rank(mat):
    m = [row[:] for row in mat]
    if not m:
        return 0
    nr, nc = len(m), len(m[0]) if m[0] else 0
    rk = 0
    for c in range(nc):
        piv = next((r for r in range(rk, nr) if m[r][c] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        pv = m[rk][c]
        m[rk] = [x / pv for x in m[rk]]
        for r in range(nr):
            if r != rk and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[rk])]
        rk += 1
    return rk


def solve(mat, rhs):
    """One exact solution x of mat x = rhs (raises if inconsistent)."""
    nr = len(mat)
    nc = len(mat[0]) if nr else 0
    aug = [mat[r][:] + [rhs[r]] for r in range(nr)]
    pivots = []
    rk = 0
    for c in range(nc):
        piv = next((r for r in range(rk, nr) if aug[r][c] != 0), None)
        if piv is None:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        pv = aug[rk][c]
        aug[rk] = [x / pv for x in aug[rk]]
        for r in range(nr):
            if r != rk and aug[r][c] != 0:
                f = aug[r][c]
                aug[r] = [x - f * y for x, y in zip(aug[r], aug[rk])]
        pivots.append(c)
        rk += 1
    for r in range(rk, nr):
        if aug[r][nc] != 0:
            raise ValueError("inconsistent system")
    x = [Fraction(0)] * nc
    for r, c in enumerate(pivots):
        x[c] = aug[r][nc]
    return x


def h_dims(negset):
    dims = []
    for p in range(3):
        n_p = len(cochains(p, negset))
        d_out = differential(p, negset)[0] if p < NCHART - 1 else []
        d_in = differential(p - 1, negset)[0] if p > 0 else []
        r_out = rank(d_out) if d_out else 0
        r_in = rank(d_in) if d_in else 0
        dims.append(n_p - r_out - r_in)
    return dims


def rr_chi_minus_two_divisors(a, b):
    """chi(O(-D_a - D_b)) on dP6 by Riemann-Roch: 1 + D.(D - K)/2 with D = -(D_a + D_b)."""
    # intersection numbers on dP6: D_a^2 = -1, D_a.D_b = 1 if adjacent, 0 otherwise; K.D_a = -1
    d2 = -2 + (2 if (a - b) % 6 in (1, 5) else 0)
    dk = 2  # (-(D_a + D_b)).K = -(-1 - 1)
    return 1 + (d2 - dk) // 2


def nullspace(mat, ncols):
    """Exact basis of {x : mat x = 0}."""
    m = [row[:] for row in mat]
    nr = len(m)
    pivots = []
    rk = 0
    for c in range(ncols):
        piv = next((r for r in range(rk, nr) if m[r][c] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        pv = m[rk][c]
        m[rk] = [x / pv for x in m[rk]]
        for r in range(nr):
            if r != rk and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[rk])]
        pivots.append(c)
        rk += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fc in free:
        vec = [Fraction(0)] * ncols
        vec[fc] = Fraction(1)
        for r, pc in enumerate(pivots):
            vec[pc] = -m[r][fc]
        basis.append(vec)
    return basis


def h1_generator(a, b):
    neg = frozenset({a, b})
    d1, src1, _ = differential(1, neg)
    d0, src0, tgt0 = differential(0, neg)
    if tgt0 != src1:
        raise AssertionError("Cech index mismatch")
    image_cols = [list(r) for r in zip(*d0)]
    im_rank = rank(image_cols) if image_cols else 0
    for vec in nullspace(d1, len(src1)):
        if rank(image_cols + [vec]) > im_rank:
            return dict(zip(src1, vec))
    raise AssertionError("no H^1 generator found")


def kappa(cocycle, a, b):
    """kappa for the ordered pair (a, b); cocycle is a dict on C^1(O(-D_a-D_b))."""
    out = {}
    for first, other in ((a, b), (b, a)):
        neg = frozenset({first})
        d0, src0, tgt0 = differential(0, neg)
        rhs = [cocycle.get(B, Fraction(0)) for B in tgt0]
        beta = solve(d0, rhs)
        out[first] = dict(zip(src0, beta))
    vals = []
    for chart in range(NCHART):
        za_beta = out[a].get((chart,), Fraction(0))
        zb_beta = out[b].get((chart,), Fraction(0))
        vals.append(za_beta - zb_beta)
    return vals


def rotate_cocycle(cocycle, s):
    out = {}
    for A, val in cocycle.items():
        img = [(x + s) % NCHART for x in A]
        order = sorted(range(len(img)), key=lambda t: img[t])
        sign = 1
        for i in range(len(order)):
            for j in range(i + 1, len(order)):
                if order[i] > order[j]:
                    sign = -sign
        out[tuple(sorted(img))] = sign * val
    return out


def run():
    report = {"pairs": [], "rotations": []}
    normalized = {}
    for a, b in combinations(range(6), 2):
        dims = h_dims(frozenset({a, b}))
        chi = rr_chi_minus_two_divisors(a, b)
        entry = {"a": a + 1, "b": b + 1, "h0_h1_h2_weight0": dims, "rr_chi": chi,
                 "adjacent": (a - b) % 6 in (1, 5)}
        if dims[1] == 1:
            coc = h1_generator(a, b)
            kv = kappa(coc, a, b)
            if len(set(kv)) != 1 or kv[0] == 0:
                raise AssertionError("kappa is not a nonzero constant")
            entry["kappa"] = str(kv[0])
            normalized[(a, b)] = {A: v / kv[0] for A, v in coc.items()}
        report["pairs"].append(entry)
    for s in range(1, 6):
        for (a, b), coc in normalized.items():
            ra, rb = (a + s) % 6, (b + s) % 6
            eps = 1 if ra < rb else -1
            lo, hi = min(ra, rb), max(ra, rb)
            rot = rotate_cocycle(coc, s)
            kv = kappa(rot, lo, hi)
            if len(set(kv)) != 1:
                raise AssertionError("rotated kappa not constant")
            total = eps * kv[0]
            report["rotations"].append({"shift": s, "a": a + 1, "b": b + 1,
                                        "wedge_sign": eps, "cocycle_sign": str(kv[0]),
                                        "total_sign": str(total)})
    return report


def summary(report):
    disjoint = [p for p in report["pairs"] if p["h0_h1_h2_weight0"][1] == 1]
    adjacent = [p for p in report["pairs"] if p["h0_h1_h2_weight0"][1] == 0]
    rr_ok = all(p["h0_h1_h2_weight0"][0] == 0 and p["h0_h1_h2_weight0"][2] == 0
                and p["h0_h1_h2_weight0"][1] == -p["rr_chi"] for p in report["pairs"])
    all_plus = all(r["total_sign"] == "1" for r in report["rotations"])
    half_turn = [r for r in report["rotations"] if r["shift"] == 3 and (r["b"] - r["a"]) == 3]
    return {
        "n_disjoint_pairs_h1_eq_1": len(disjoint),
        "n_adjacent_pairs_h1_eq_0": len(adjacent),
        "riemann_roch_matches_weight0": rr_ok,
        "all_rotations_act_by_plus_one": all_plus,
        "half_turn_on_opposite_pairs": [
            {"pair": [r["a"], r["b"]], "wedge_sign": r["wedge_sign"],
             "cocycle_sign": r["cocycle_sign"], "total": r["total_sign"]} for r in half_turn],
    }


if __name__ == "__main__":
    import json

    rep = run()
    print(json.dumps(summary(rep), indent=1))
