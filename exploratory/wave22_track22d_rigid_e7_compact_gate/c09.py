"""C09 (run because C08 is not PASS): exact mod-2 reduction of the correction search on L1+.

Let M be the Gram matrix of the 171 ambient products g_k on Y4 (task3.membership) and Lambda its
integer row lattice (rank 49). For x = G_vert(phi) + c2/2 the frozen PASS condition is
M c(x) in Lambda. Every Cartan-times-base product C_i . D_a is integral and ambient, so
w_ia = M c(C_i D_a) lies in Lambda, as does w_c2 = M c(c2). With psi = 2 phi (integral for every
flux of the F001 family, whose twelve entries lie in Z/2):
        2 M c(x) = w_c2 + sum_ia psi_ia w_ia  in Lambda,
and M c(x) in Lambda  <=>  [w_c2] + sum_ia psi_ia [w_ia] = 0  in  Lambda / 2 Lambda = F2^49.
F001: phi_i = m_i n for i = 1, 2, 3, 4, 7 with m = (2, 4, 6, 5, 3), and phi5, phi6 free, so mod 2
only m_4 = 5 and m_7 = 3 survive: the reachable set is [w_c2] + span{[w_4a] + [w_7a], [w_5a],
[w_6a]}. If 0 is not in it, no flux of the family (any box, any copy, any further constraint)
passes C08 on L1+. It is in it, with a unique parity pattern; the box search over that pattern
with F003, F004, the tadpole and the Z4 requirement is c09_scan.py, which decides C09. The same
test is run for a fully free half-integral phi (all 28 entries) as a stronger statement.
Writes c09.json. Needs python-flint (HNF).
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import fluxdata as FD  # noqa: E402
import ring  # noqa: E402
import task3  # noqa: E402

M_F001 = {1: 2, 2: 4, 3: 6, 4: 5, 7: 3}


def f2_rank(vecs):
    rows = [int("".join(str(b) for b in v), 2) for v in vecs if any(v)]
    basis = []
    for r in rows:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
    return len(basis), basis


def in_span(target, vecs):
    r0, _ = f2_rank(vecs)
    r1, _ = f2_rank(vecs + [target])
    return r1 == r0


def solve_f2(gens, target):
    """Coefficients x in F2^len(gens) with sum x_k gens_k = target, or None (exact elimination)."""
    m = len(gens)
    rows = [list(g) + [1 if k == j else 0 for j in range(m)] for k, g in enumerate(gens)]
    t = list(target) + [0] * m
    n = len(target)
    piv = []
    for r in rows:
        for pc, pr in piv:
            if r[pc]:
                r[:] = [(a + b) % 2 for a, b in zip(r, pr)]
        pc = next((j for j in range(n) if r[j]), None)
        if pc is not None:
            piv.append((pc, r))
    for pc, pr in piv:
        if t[pc]:
            t = [(a + b) % 2 for a, b in zip(t, pr)]
    if any(t[:n]):
        return None
    return t[n:]


def run(lift="L1+"):
    import flint
    L = task3.Lift(lift)
    keys, M = L.gram()
    n = len(keys)
    H = flint.fmpz_mat(M).hnf()
    rows = [[int(H[i, j]) for j in range(n)] for i in range(H.nrows())]
    rows = [r for r in rows if any(r)]
    piv = [next(j for j, x in enumerate(r) if x) for r in rows]

    def w_of(poly):
        c = task3.coeff_vector(L, poly)
        w = [sum(M[i][j] * c[j] for j in range(n)) for i in range(n)]
        assert all(Fr(x).denominator == 1 for x in w)
        return [int(x) for x in w]

    def coords(w):
        w = list(w)
        k = []
        for r, p in zip(rows, piv):
            assert w[p] % r[p] == 0
            q = w[p] // r[p]
            k.append(q)
            if q:
                w = [a - q * b for a, b in zip(w, r)]
        assert not any(w)
        return k

    def mod2(v):
        return [x % 2 for x in v]

    kc2 = mod2(coords(w_of(L.c2)))
    kia = {}
    for i in range(1, 8):
        ci = L.lin(L.cartan(i))
        for a in FD.BASE_A:
            kia[(i, a)] = mod2(coords(w_of(ring.pmul(ci, L.lin(L.base_div(a)), 2))))
    f001 = []
    for a in FD.BASE_A:
        f001.append([(x + y) % 2 for x, y in zip(kia[(4, a)], kia[(7, a)])])
        f001.append(kia[(5, a)])
        f001.append(kia[(6, a)])
    full = list(kia.values())
    out = {"lift": lift, "lattice_rank": len(rows), "c2_class_mod_2Lambda_nonzero": any(kc2),
           "F001_span_rank_mod2": f2_rank(f001)[0], "full_phi_span_rank_mod2": f2_rank(full)[0],
           "F001_can_pass_C08": in_span(kc2, f001), "any_half_integral_phi_can_pass_C08": in_span(kc2, full)}
    # the frozen cosets themselves (consistency with task3.membership)
    for c in FD.COSETS:
        phi = FD.flux_matrix(**FD.COSETS[c])
        tot = list(kc2)
        for i in range(1, 8):
            for ai, a in enumerate(FD.BASE_A):
                psi = int(2 * Fr(phi[i - 1][ai]))
                if psi % 2:
                    tot = [(x + y) % 2 for x, y in zip(tot, kia[(i, a)])]
        out[f"{c}_passes_mod2"] = not any(tot)
    # the unique parity pattern (psi mod 2) that passes, for F001 and for a free phi
    x = solve_f2(f001, kc2)
    out["F001_required_parity"] = None if x is None else {
        a: {"2n": x[3 * k], "2phi5": x[3 * k + 1], "2phi6": x[3 * k + 2]} for k, a in enumerate(("sigma", "E1", "E2", "F"))}
    xf = solve_f2(full, kc2)
    keys_ia = list(kia)
    out["free_phi_required_parity"] = None if xf is None else [
        [xf[keys_ia.index((i, a))] for a in FD.BASE_A] for i in range(1, 8)]
    # F003 forces 2n_E2 = 2n_sigma and 2n_F = 2n_E1 + 2n_sigma mod 2 (chi56(Q) = 3, n_E1 + n_E2 + n_F = 0)
    if x is not None:
        ns, ne1, ne2, nf = (x[3 * k] for k in range(4))
        out["F001_parity_compatible_with_F003"] = (ne2 == ns) and (nf == (ne1 + ns) % 2)
    # mutation control: drop c2 (an integral class) -> the target becomes 0, reachable trivially
    out["control_c2_dropped_reachable"] = in_span([0] * len(rows), f001)
    out["C09_parity_allows_C08_pass"] = out["F001_can_pass_C08"]     # necessary only; C09 itself: c09_scan.py
    return out


if __name__ == "__main__":
    res = run()
    (HERE / "c09.json").write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))
