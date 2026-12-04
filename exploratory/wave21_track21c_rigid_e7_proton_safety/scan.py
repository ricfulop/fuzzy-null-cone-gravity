"""Tier A coset scan (route A1) over the frozen flux family F002-F005 (decisions.tsv F006).

For each copy X in {A,B,C} and every n, phi5, phi6 in the box: quantization, chirality
constraints, tadpole <= 45 and primitivity (exact), then the charge lattice and the tier A
rule T002. Vectorized prefilters use numpy int64 on doubled integers (entries <= 40, no
overflow risk); every survivor is re-checked in exact Fraction arithmetic.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction as Fr

import numpy as np

import flux as fx
import lattice as lt

H = Fr(1, 2)
TADPOLE_MAX = 45


def constraint_forms(copy):
    """Linear constraints g(n, phi5, phi6) = target as (fn, a5, a6, target) with fn callable on n."""
    others = [c for c in fx.COPIES if c != copy]
    hd = fx.hd_b(copy)
    funcs = [
        (lambda phi, o=others[0]: fx.chi56(phi, fx.COPIES[o]), 0),
        (lambda phi, o=others[1]: fx.chi56(phi, fx.COPIES[o]), 0),
        (lambda phi: fx.chi133(phi, hd), 0),
    ]
    forms = []
    z = (0, 0, 0, 0)
    for f, target in funcs:
        def g(n, p5, p6, f=f):
            return f(fx.flux_matrix(n, p5, p6))
        a5 = []
        a6 = []
        for k in range(4):
            e = [0, 0, 0, 0]
            e[k] = 1
            a5.append(g(z, e, z) - g(z, z, z))
            a6.append(g(z, z, e) - g(z, z, z))
        forms.append((g, a5, a6, target))
    return forms


def n_candidates(bn=4):
    out = []
    for ns in range(-bn, bn + 1):
        for two_e1 in range(-2 * bn + 1, 2 * bn, 2):
            e1 = Fr(two_e1, 2)
            e2 = 3 + 2 * e1 + 5 * ns
            f = -e1 - e2
            if abs(e2) > bn or abs(f) > bn:
                continue
            n = (Fr(ns), e1, Fr(e2), f)
            phi = fx.flux_matrix(n, (0, 0, 0, 0), (0, 0, 0, 0))
            assert fx.chi56(phi, fx.Q_B) == 3
            assert n[1] + n[2] + n[3] == 0
            out.append(n)
    return out


def phi_grid(bp, half_mask):
    """All 4-vectors with |entry| <= bp; entries flagged in half_mask lie in Z + 1/2 (doubled ints)."""
    axes = []
    for h in half_mask:
        if h:
            axes.append([x for x in range(-2 * bp + 1, 2 * bp, 2)])
        else:
            axes.append([2 * x for x in range(-bp, bp + 1)])
    return np.array(list(itertools.product(*axes)), dtype=np.int64)   # doubled


def tadpole_doubled(N2, P5, P6, M):
    """4 * vertical tadpole = -10 (2n)M(2n) + 5 (2n)M(2p5) - ... (all doubled)."""
    Mm = np.array(M, dtype=np.int64)
    nMn = N2 @ Mm @ N2
    nM5 = P5 @ Mm @ N2
    t5 = np.einsum("ij,jk,ik->i", P5, Mm, P5)
    return nMn, nM5, t5


def prim_coeffs_doubled(row2):
    """Doubled primitivity coefficients (u-basis) for doubled rows, works on arrays (..., 4)."""
    ps, pe1, pe2, pf = row2[..., 0], row2[..., 1], row2[..., 2], row2[..., 3]
    return np.stack([pe2 + ps, pe1 + ps, pf + 2 * ps, pf + pe1 + pe2], axis=-1)


def kernel_sign_ok(A):
    """For stacked 3x4 integer matrices A (k,3,4): kernel vector via signed 3x3 minors.

    Returns (rank3_mask, positive_mask): positive_mask True iff the unique kernel ray has all
    components of one strict sign.
    """
    cols = [0, 1, 2, 3]
    minors = []
    for j in cols:
        sub = A[:, :, [c for c in cols if c != j]]
        d = (sub[:, 0, 0] * (sub[:, 1, 1] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 1])
             - sub[:, 0, 1] * (sub[:, 1, 0] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 0])
             + sub[:, 0, 2] * (sub[:, 1, 0] * sub[:, 2, 1] - sub[:, 1, 1] * sub[:, 2, 0]))
        minors.append(((-1) ** j) * d)
    u = np.stack(minors, axis=1)
    rank3 = np.any(u != 0, axis=1)
    pos = np.all(u > 0, axis=1) | np.all(u < 0, axis=1)
    return rank3, pos


def scan(bn=4, bp=8, copies=("A", "B", "C"), log=None):
    M = fx.M
    results = []
    stats = {}
    g5 = phi_grid(bp, (False, False, False, False))
    g6 = phi_grid(bp, (False, True, False, True))
    for copy in copies:
        forms = constraint_forms(copy)
        A5 = np.array([[int(2 * x) for x in f[1]] for f in forms], dtype=np.int64)  # doubled coeffs
        A6 = np.array([[int(2 * x) for x in f[2]] for f in forms], dtype=np.int64)
        # constraint values on doubled grids: (2a).(2phi) = 4 a.phi
        k5 = g5 @ A5.T
        k6 = g6 @ A6.T
        idx6 = {}
        for i, key in enumerate(map(tuple, k6.tolist())):
            idx6.setdefault(key, []).append(i)
        st = {"n_candidates": 0, "pairs_constraint": 0, "pairs_tadpole": 0, "pairs_primitive": 0}
        for n in n_candidates(bn):
            st["n_candidates"] += 1
            g0 = [f[0](n, (0, 0, 0, 0), (0, 0, 0, 0)) for f in forms]
            need = [int(4 * (Fr(f[3]) - c)) for f, c in zip(forms, g0)]
            N2 = np.array([int(2 * x) for x in n], dtype=np.int64)
            Mm = np.array(M, dtype=np.int64)
            nMn = int(N2 @ Mm @ N2)
            pn = prim_coeffs_doubled(N2[None, :])[0]
            # group phi5 by key5
            k5l = k5.tolist()
            by5 = {}
            for i, key in enumerate(k5l):
                comp = tuple(nd - k for nd, k in zip(need, key))
                if comp in idx6:
                    by5.setdefault(comp, []).append(i)
            for comp, i5s in by5.items():
                i6s = np.array(idx6[comp], dtype=np.int64)
                P5 = g5[np.array(i5s)]
                P6 = g6[i6s]
                st["pairs_constraint"] += len(i5s) * len(i6s)
                # 4 T = -10 nMn' ... with doubled vectors: T = -10 nMn + 5 nMp5 - p5Mp5 + p5Mp6 - p6Mp6
                # doubled: each bilinear picks a factor 4 -> 4T = -10 N.M.N + 5 N.M.P5 - P5MP5 + P5MP6 - P6MP6
                nM5 = P5 @ Mm @ N2                       # (a,)
                p5p5 = np.einsum("ij,jk,ik->i", P5, Mm, P5)
                p6p6 = np.einsum("ij,jk,ik->i", P6, Mm, P6)
                p5p6 = P5 @ Mm @ P6.T                    # (a, b)
                T4 = (-10 * nMn + 5 * nM5 - p5p5)[:, None] + p5p6 - p6p6[None, :]
                ok = T4 <= 4 * TADPOLE_MAX
                ia, ib = np.nonzero(ok)
                st["pairs_tadpole"] += len(ia)
                if len(ia) == 0:
                    continue
                pa = prim_coeffs_doubled(P5[ia])
                pb = prim_coeffs_doubled(P6[ib])
                Amat = np.stack([np.broadcast_to(pn, pa.shape), pa, pb], axis=1)
                rank3, pos = kernel_sign_ok(Amat)
                for j in range(len(ia)):
                    p5 = tuple(Fr(int(x), 2) for x in P5[ia[j]])
                    p6 = tuple(Fr(int(x), 2) for x in P6[ib[j]])
                    if rank3[j] and not pos[j]:
                        continue
                    # exact re-check (covers rank < 3 and confirms everything)
                    rows = fx.primitivity_rows(n, p5, p6)
                    u = fx.primitive_ray(rows)
                    if u is None:
                        continue
                    phi = fx.flux_matrix(n, p5, p6)
                    tad = fx.tadpole_vertical(phi)
                    assert tad == Fr(int(T4[ia[j], ib[j]]), 4)
                    assert tad <= TADPOLE_MAX
                    for f in forms:
                        assert f[0](n, p5, p6) == f[3]
                    assert fx.chi56(phi, fx.COPIES[copy]) == 3
                    st["pairs_primitive"] += 1
                    ta = lt.tier_a(phi, copy)
                    results.append({
                        "copy": copy, "n": [str(x) for x in n], "phi5": [str(x) for x in p5],
                        "phi6": [str(x) for x in p6], "tadpole_vertical": str(tad),
                        "tadpole_integral": tad.denominator == 1,
                        "u": [str(x) for x in u],
                        "invariants": ta["invariants"], "order": ta["order"],
                        "mu_class": list(ta["mu_class"]),
                        "classes": {k: list(v) for k, v in ta["classes"].items()},
                        "forbidden_all": all(ta["forbidden"].values()),
                        "yukawas_all": all(ta["yukawas_allowed"].values()),
                        "coincident_any": any(bool(v) for v in ta["coincident_with_mu_subgroup"].values()),
                        "rpv_minus_mu_in_L": ta["rpv_minus_mu_in_L"], "e4_in_L": ta["e4_in_L"],
                        "tier_a_pass": ta["tier_a_pass"],
                    })
        stats[copy] = st
        if log:
            print(copy, st, file=log, flush=True)
    return results, stats


if __name__ == "__main__":
    bp = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    bn = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    out = sys.argv[3] if len(sys.argv) > 3 else f"scan_bp{bp}.json"
    t0 = time.process_time()
    w0 = time.time()
    res, stats = scan(bn=bn, bp=bp, log=sys.stdout)
    summary = {
        "box": {"n": bn, "phi": bp}, "tadpole_max": TADPOLE_MAX, "stats": stats,
        "n_cosets": len(res), "n_tier_a_pass": sum(r["tier_a_pass"] for r in res),
        "groups": sorted({json.dumps(r["invariants"]) for r in res}),
        "all_rpv_minus_mu_in_L": all(r["rpv_minus_mu_in_L"] for r in res),
        "all_coincident": all(r["coincident_any"] for r in res),
        "cpu_seconds": round(time.process_time() - t0, 1), "wall_seconds": round(time.time() - w0, 1),
        "cosets": res,
    }
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1, allow_nan=False)
        fh.write("\n")
    print({k: v for k, v in summary.items() if k != "cosets"})
