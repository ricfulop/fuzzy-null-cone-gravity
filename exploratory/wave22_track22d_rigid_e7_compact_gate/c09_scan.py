"""C09 correction search on the parity class that passes C08 (c09.py), frozen rule C009.

Family F001 (21C): phi_i = m_i n (i = 1, 2, 3, 4, 7; m = (2, 4, 6, 5, 3)), phi5, phi6 free, the
same remainder, all twelve entries in Z/2, box |n_a| <= 4, |phi5_a|, |phi6_a| <= 8, copies A, B, C,
constraints F003 (chi56(Q) = 3, total (3,2) index 0, all d^c and L in the copy, triplet partner
of H_d non-chiral), F004 primitivity, half-tadpole <= 45. C08 on L1+ holds exactly on one parity
class (c09.py): 2n = (1, 0, 1, 1), 2phi5 = 0, 2phi6 = (1, 0, 1, 1) mod 2 over (sigma, E1, E2, F).
A correction keeps the Z4: Smith invariants (1, 1, 4) and the 21C rule T002 (i)-(iv) passes.
Smallest = minimal half-tadpole, ties broken by the l1 distance to B45 in (n, phi5, phi6).

The constraint, tadpole and primitivity machinery is the 21C scan (f82aad1 scan.py), restated
here with the parity masks as parameters; flux.py, lattice.py, e7.py, geometry.py are verbatim
copies in vendor21c/. numpy int64 prefilters on doubled integers (entries <= 40); every survivor
is re-checked in exact Fraction arithmetic. The minimal corrections are then re-checked for C08
directly by task3.membership on L1+ when python-flint is available (--membership).
Writes c09_scan.json.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "vendor21c"))
sys.path.insert(1, str(HERE))

import flux as fx  # noqa: E402  (vendor21c)
import lattice as lt  # noqa: E402  (vendor21c)

TADPOLE_MAX = 45
N_PARITY = (1, 0, 1, 1)
PHI5_MASK = (False, False, False, False)
PHI6_MASK = (True, False, True, True)
B45 = {"n": (0, Fr(-1, 2), 2, Fr(-3, 2)), "phi5": (-1, -1, 6, -1), "phi6": (0, Fr(-5, 2), 5, Fr(3, 2))}


def constraint_forms(copy):
    others = [c for c in fx.COPIES if c != copy]
    hd = fx.hd_b(copy)
    funcs = [(lambda phi, o=others[0]: fx.chi56(phi, fx.COPIES[o]), 0),
             (lambda phi, o=others[1]: fx.chi56(phi, fx.COPIES[o]), 0),
             (lambda phi: fx.chi133(phi, hd), 0)]
    forms = []
    z = (0, 0, 0, 0)
    for f, target in funcs:
        def g(n, p5, p6, f=f):
            return f(fx.flux_matrix(n, p5, p6))
        a5, a6 = [], []
        for k in range(4):
            e = [0, 0, 0, 0]
            e[k] = 1
            a5.append(g(z, e, z) - g(z, z, z))
            a6.append(g(z, z, e) - g(z, z, z))
        forms.append((g, a5, a6, target))
    return forms


PAPER_PARITY = ((0, 1, 0, 1), (False, False, False, False), (False, True, False, True))   # 21C F002


def n_candidates(bn=4, n_parity=N_PARITY):
    """n with the given parity, chi56(Q) = 3 and n_E1 + n_E2 + n_F = 0 (F003)."""
    out = []
    for two_ns in range(-2 * bn, 2 * bn + 1):
        if two_ns % 2 != n_parity[0]:
            continue
        ns = Fr(two_ns, 2)
        for two_e1 in range(-2 * bn, 2 * bn + 1):
            if two_e1 % 2 != n_parity[1]:
                continue
            e1 = Fr(two_e1, 2)
            e2 = 3 + 2 * e1 + 5 * ns
            f = -e1 - e2
            if abs(e2) > bn or abs(f) > bn:
                continue
            if (2 * e2) % 2 != n_parity[2] or (2 * f) % 2 != n_parity[3]:
                continue
            n = (ns, e1, e2, f)
            phi = fx.flux_matrix(n, (0, 0, 0, 0), (0, 0, 0, 0))
            assert fx.chi56(phi, fx.Q_B) == 3 and n[1] + n[2] + n[3] == 0
            out.append(n)
    return out


def phi_grid(bp, half_mask):
    axes = []
    for h in half_mask:
        axes.append(list(range(-2 * bp + 1, 2 * bp, 2)) if h else [2 * x for x in range(-bp, bp + 1)])
    return np.array(list(itertools.product(*axes)), dtype=np.int64)


def prim_coeffs_doubled(row2):
    ps, pe1, pe2, pf = row2[..., 0], row2[..., 1], row2[..., 2], row2[..., 3]
    return np.stack([pe2 + ps, pe1 + ps, pf + 2 * ps, pf + pe1 + pe2], axis=-1)


def kernel_sign_ok(A):
    cols = [0, 1, 2, 3]
    minors = []
    for j in cols:
        sub = A[:, :, [c for c in cols if c != j]]
        d = (sub[:, 0, 0] * (sub[:, 1, 1] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 1])
             - sub[:, 0, 1] * (sub[:, 1, 0] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 0])
             + sub[:, 0, 2] * (sub[:, 1, 0] * sub[:, 2, 1] - sub[:, 1, 1] * sub[:, 2, 0]))
        minors.append(((-1) ** j) * d)
    u = np.stack(minors, axis=1)
    return np.any(u != 0, axis=1), np.all(u > 0, axis=1) | np.all(u < 0, axis=1)


def l1_to_b45(n, p5, p6):
    return sum(abs(Fr(a) - Fr(b)) for a, b in zip(n + p5 + p6, B45["n"] + B45["phi5"] + B45["phi6"]))


def scan(bn=4, bp=8, copies=("A", "B", "C"), parity=(N_PARITY, PHI5_MASK, PHI6_MASK)):
    Mm = np.array(fx.M, dtype=np.int64)
    g5 = phi_grid(bp, parity[1])
    g6 = phi_grid(bp, parity[2])
    results, stats = [], {}
    for copy in copies:
        forms = constraint_forms(copy)
        A5 = np.array([[int(2 * x) for x in f[1]] for f in forms], dtype=np.int64)
        A6 = np.array([[int(2 * x) for x in f[2]] for f in forms], dtype=np.int64)
        k5, k6 = g5 @ A5.T, g6 @ A6.T
        idx6 = {}
        for i, key in enumerate(map(tuple, k6.tolist())):
            idx6.setdefault(key, []).append(i)
        st = {"n_candidates": 0, "pairs_constraint": 0, "pairs_tadpole": 0, "pairs_primitive": 0}
        k5l = k5.tolist()
        for n in n_candidates(bn, parity[0]):
            st["n_candidates"] += 1
            g0 = [f[0](n, (0, 0, 0, 0), (0, 0, 0, 0)) for f in forms]
            need = [4 * (Fr(f[3]) - c) for f, c in zip(forms, g0)]
            if any(x.denominator != 1 for x in need):
                continue
            need = [int(x) for x in need]
            N2 = np.array([int(2 * x) for x in n], dtype=np.int64)
            nMn = int(N2 @ Mm @ N2)
            pn = prim_coeffs_doubled(N2[None, :])[0]
            by5 = {}
            for i, key in enumerate(k5l):
                comp = tuple(nd - k for nd, k in zip(need, key))
                if comp in idx6:
                    by5.setdefault(comp, []).append(i)
            for comp, i5s in by5.items():
                P5, P6 = g5[np.array(i5s)], g6[np.array(idx6[comp], dtype=np.int64)]
                st["pairs_constraint"] += len(P5) * len(P6)
                nM5 = P5 @ Mm @ N2
                p5p5 = np.einsum("ij,jk,ik->i", P5, Mm, P5)
                p6p6 = np.einsum("ij,jk,ik->i", P6, Mm, P6)
                T4 = (-10 * nMn + 5 * nM5 - p5p5)[:, None] + P5 @ Mm @ P6.T - p6p6[None, :]
                ia, ib = np.nonzero(T4 <= 4 * TADPOLE_MAX)
                st["pairs_tadpole"] += len(ia)
                if not len(ia):
                    continue
                Amat = np.stack([np.broadcast_to(pn, (len(ia), 4)), prim_coeffs_doubled(P5[ia]),
                                 prim_coeffs_doubled(P6[ib])], axis=1)
                rank3, pos = kernel_sign_ok(Amat)
                for j in range(len(ia)):
                    if rank3[j] and not pos[j]:
                        continue
                    p5 = tuple(Fr(int(x), 2) for x in P5[ia[j]])
                    p6 = tuple(Fr(int(x), 2) for x in P6[ib[j]])
                    u = fx.primitive_ray(fx.primitivity_rows(n, p5, p6))
                    if u is None:
                        continue
                    phi = fx.flux_matrix(n, p5, p6)
                    tad = fx.tadpole_vertical(phi)
                    assert tad == Fr(int(T4[ia[j], ib[j]]), 4) and tad <= TADPOLE_MAX
                    for f in forms:
                        assert f[0](n, p5, p6) == f[3]
                    assert fx.chi56(phi, fx.COPIES[copy]) == 3 and fx.chi56(phi, fx.Q_B) == 3
                    st["pairs_primitive"] += 1
                    ta = lt.tier_a(phi, copy)
                    results.append({
                        "copy": copy, "n": [str(x) for x in n], "phi5": [str(x) for x in p5],
                        "phi6": [str(x) for x in p6], "tadpole_vertical": str(tad),
                        "invariants": list(ta["invariants"]), "order": ta["order"],
                        "tier_a_pass": bool(ta["tier_a_pass"]), "l1_to_B45": str(l1_to_b45(n, p5, p6)),
                        "keeps_Z4": bool(ta["tier_a_pass"]) and list(ta["invariants"]) == [1, 1, 4]})
        stats[copy] = st
    return results, stats


def membership_check(cands):
    import fluxdata as FD
    import ring
    import task3
    L = task3.Lift("L1+")
    extra = {}
    for k, c in enumerate(cands):
        phi = FD.flux_matrix(tuple(Fr(x) for x in c["n"]), tuple(Fr(x) for x in c["phi5"]),
                             tuple(Fr(x) for x in c["phi6"]))
        G = {}
        for i in range(7):
            ci = L.lin(L.cartan(i + 1))
            for a, name in enumerate(FD.BASE_A):
                if phi[i][a]:
                    G = ring.padd(G, {kk: v * phi[i][a] for kk, v in ring.pmul(ci, L.lin(L.base_div(name)), 2).items()})
        extra[f"cand{k}"] = ring.padd(G, {kk: Fr(v, 2) for kk, v in L.c2.items()})
    m = task3.membership(L, cosets=(), extra=extra)
    return [m[f"cand{k}"]["member"] for k in range(len(cands))]


def main(bn=4, bp=8, do_membership=False):
    t0 = time.process_time()
    res, stats = scan(bn, bp)
    keep = sorted((r for r in res if r["keeps_Z4"]), key=lambda r: (Fr(r["tadpole_vertical"]), Fr(r["l1_to_B45"])))
    out = {"box": {"n": bn, "phi": bp}, "parity": {"2n": N_PARITY, "phi5_half": PHI5_MASK, "phi6_half": PHI6_MASK},
           "stats": stats, "n_meeting_F003_F004_tadpole": len(res),
           "n_tier_a_pass_any_group": sum(r["tier_a_pass"] for r in res),
           "groups": sorted({json.dumps(r["invariants"]) for r in res}),
           "n_corrections_keep_Z4": len(keep),
           "minimal": keep[:10], "min_half_tadpole": keep[0]["tadpole_vertical"] if keep else None,
           "n_at_min_tadpole": sum(1 for r in keep if keep and r["tadpole_vertical"] == keep[0]["tadpole_vertical"])}
    if do_membership and keep:
        out["C08_membership_minimal"] = membership_check(keep[:5])
    # control: the same scan on the paper parity (21C F002) reproduces 21C's box-8 scan
    cres, _ = scan(bn, bp, parity=PAPER_PARITY)
    names = {(r["copy"], tuple(r["n"]), tuple(r["phi5"]), tuple(r["phi6"])) for r in cres}
    b45 = ("B", tuple(str(x) for x in B45["n"]), tuple(str(x) for x in B45["phi5"]), tuple(str(x) for x in B45["phi6"]))
    out["control_paper_parity"] = {"n_cosets": len(cres), "n_keep_Z4": sum(r["keeps_Z4"] for r in cres),
                                   "contains_B45": b45 in names, "expected_21C_box8": 339}
    out["C09_correction_exists"] = bool(keep)
    out["cpu_seconds"] = round(time.process_time() - t0, 1)
    return out


if __name__ == "__main__":
    res = main(do_membership="--membership" in sys.argv)
    (HERE / "c09_scan.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "minimal"}, indent=1))
    for r in res["minimal"][:5]:
        print(r)
