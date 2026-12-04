"""Probe 1 (vacuum): active invariants, abelian rank, hypercharge survival, complex stabiliser.

All exact.  The complex stabiliser of a D-flat (polystable) point is the complexification of
the compact stabiliser, so its complex dimension equals the real dimension of the unbroken
compact gauge algebra.
"""
from fractions import Fraction as F

import audit_core as A
import spec_engine as E


def rank_q(rows):
    M = [list(map(F, r)) for r in rows if any(r)]
    if not M:
        return 0
    rank = 0
    ncol = len(M[0])
    for c in range(ncol):
        p = next((i for i in range(rank, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rank], M[p] = M[p], M[rank]
        for i in range(len(M)):
            if i != rank and M[i][c] != 0:
                f = M[i][c] / M[rank][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[rank])]
        rank += 1
    return rank


def nullspace_q(rows, ncol):
    M = [list(map(F, r)) for r in rows]
    piv = []
    r = 0
    for c in range(ncol):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(ncol) if c not in piv]
    basis = []
    for fc in free:
        v = [F(0)] * ncol
        v[fc] = F(1)
        for i, pc in enumerate(piv):
            v[pc] = -M[i][fc]
        basis.append(v)
    return basis


def active_invariants(pts):
    gens = A.invariant_generators()
    act = [g for g in gens if A.invariant_value_dirs(g, pts) != 0]
    return gens, act


def u1_charge(gen):
    return E.vadd(*[A.fields()[n]["pab"] for n in gen])


def u1_basis():
    """Rational basis of the 9-dim U(1) directions (orthogonal complement of all roots)."""
    roots = A.model()["roots"]
    return nullspace_q([list(r) for r in roots], 16)


def stabiliser(pts):
    """Complex stabiliser of the VEV configuration in the full 4d gauge algebra.

    Unknowns: Cartan t (16) and one coefficient per root of the gauge algebra.  A root alpha
    maps the component of weight w to weight w + alpha with coefficient +1 (fundamental
    basis) or -1 (antitriplet in the dual basis), the convention of the moment map.
    """
    m = A.model()
    roots = m["roots"]
    nun = 16 + len(roots)
    eqs = []
    for n, (_, d) in pts.items():
        f = A.fields()[n]
        b = A.block_of(n)
        if b is None:
            ws = [f["weights"][0]]
            sg = 1
        else:
            ws = list(A.axes(n))
            sg = b[1]
        comp = dict(zip(ws, d))
        for w in ws:  # component of X.v at weight w
            row = [F(0)] * nun
            for i in range(16):
                row[i] += w[i] * comp[w]
            for k, r in enumerate(roots):
                src = tuple(a - c for a, c in zip(w, r))
                if src in comp and comp[src] != 0:
                    row[16 + k] += sg * comp[src]
            if any(row):
                eqs.append(row)
    ns = nullspace_q(eqs, nun)
    dim = len(ns)
    # unbroken U(1)-direction content: stabiliser elements with zero root part whose Cartan
    # part lies in the U(1) complement
    ub = u1_basis()
    ub_rows = []
    for v in ns:
        if all(x == 0 for x in v[16:]):
            ub_rows.append(v[:16])
    # count stabiliser dimension per simple factor of the root system
    fac = m["factors"]
    per = {}
    for g, rs in fac.items():
        idx = [16 + roots.index(r) for r in rs]
        sub = [[v[i] for i in idx] for v in ns]
        per[g] = rank_q(sub)
    return {"dim": dim, "cartan_only_rows": ub_rows, "root_rank_per_factor": per,
            "n_equations": len(eqs), "u1_basis_dim": len(ub)}


def published_support():
    """Kappl Eq. 3.2 / D.3 / D.8 support (axis map: identity); nonzero-ness only."""
    import fi_sign as FS
    pts = {}
    for n, ax in FS.PUBLISHED.items():
        if ax is None:
            pts[n] = (F(1), (F(1),))
        else:
            d = [F(0)] * len(A.fields()[n]["weights"])
            for a in ax:
                d[a - 1] = F(1)
            pts[n] = (F(1), tuple(d))
    _, act = active_invariants(pts)
    ch = [u1_charge(g) for g in act]
    ub = u1_basis()
    co = nullspace_q([[E.dot(b, c) for b in ub] for c in ch], len(ub))
    return {"n_active": len(act), "abelian_rank": rank_q(ch), "unbroken_u1_dim": len(co),
            "nonzero_baryons": ["*".join(g) for g in act if len(g) == 3]}


def run():
    w, pts = A.load_witness()
    gens, act = active_invariants(pts)
    charges = [u1_charge(g) for g in act]
    rank = rank_q(charges)
    Y = A.model()["gens"]["q_Y"]
    y_orth = all(E.dot(Y, c) == 0 for c in charges)
    # unique survivor: the orthogonal complement of the active charges inside the U(1) space
    ub = u1_basis()
    # solve for t in span(ub) with t.c = 0 for all charges
    coeffs = nullspace_q([[E.dot(b, c) for b in ub] for c in charges], len(ub))
    surv = [E.vadd(*[E.vscale(a, b) for a, b in zip(cv, ub)]) for cv in coeffs]
    surv_is_Y = len(surv) == 1 and rank_q([list(surv[0]), list(Y)]) == 1
    st = stabiliser(pts)
    cart = st["cartan_only_rows"]
    # SM singlets: no VEV field carries SM weight
    sm = [n for n in pts if A.fields()[n]["rep"][:2] != ["1", "1"]]
    yvals = {n: str(E.dot(A.fields()[n]["pab"], Y)) for n in pts}
    act_names = ["*".join(g) for g in act]
    out = {
        "n_generators": len(gens),
        "n_active": len(act),
        "active": act_names,
        "abelian_rank": rank,
        "hypercharge_orthogonal_to_active": y_orth,
        "unbroken_u1_dim": len(surv),
        "unbroken_u1_is_hypercharge": surv_is_Y,
        "stabiliser_complex_dim": st["dim"],
        "stabiliser_root_rank_per_factor": st["root_rank_per_factor"],
        "stabiliser_cartan_only_dim": len(cart),
        "sm_charged_vev_fields": sm,
        "vev_hypercharges_nonzero": [n for n, v in yvals.items() if v != "0"],
        "published_support": published_support(),
    }
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
