"""Hodge numbers of row-43 fourfolds from toric line-bundle cohomology and Koszul sequences.

PROVENANCE: the line-bundle cohomology routine is adapted from Track 17A,
commit 25897e0, exploratory/wave17_track17a_matter_parity_p3/hodge.py
(full subcomplexes on rays of negative weight; the three linearly equivalent
base rays a, b, c summed by stars and bars).  Track 18B changes: the twisted
c-ray of row (3, 1, 5, 1), an explicit enumeration-window check, and the full
deformation count giving h^{3,1} directly, so that h^{2,1} is obtained in two
independent ways:
  (i)  vanishing route: H^1(N_Y) = 0 and H^2(O_Y(D_r)) = 0 for every toric D_r
       give H^2(T_Y) = 0, i.e. h^{2,1} = h^{3,2} = 0;
  (ii) count route: h^{3,1} = h^1(T_Y) = h0(O_Y(Q)) + h0(O_Y(P))
       - sum_r h0(O_Y(D_r)) + rk Cl(X); then chi = 6 (8 + h11 + h31 - h21)
       fixes h^{1,1}, which is compared with rk Cl(X) - 1 (D_z is trivial on Y).
Every vanishing is an upper bound from the Koszul spectral sequence that is
exactly zero, so no differential needs to be computed.

For a line bundle O(D), D = sum_r d_r D_r, H^i(X, O(D))_m = reduced
H^{i-1} of the full subcomplex of the fan on {r : <m, v_r> + d_r < 0}.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import comb

import numpy as np
from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix

from toric43 import build_fan

RAYS, CONES_SET = build_fan()
CONES = tuple(tuple(sorted(c)) for c in CONES_SET)
NAMES = tuple(sorted(RAYS))
BASE_TRIPLE = ("a", "b", "c")
OTHER = tuple(n for n in NAMES if n not in BASE_TRIPLE)
POS = {n: i for i, n in enumerate(NAMES)}
BASE_MASK = sum(1 << POS[n] for n in BASE_TRIPLE)
# coordinates 0, 3, 4, 5 of the rays: a and b vanish there for every OTHER ray
assert all(RAYS[n][1] == 0 and RAYS[n][2] == 0 for n in OTHER)
WEIGHTS = [tuple(RAYS[n][i] for i in (0, 3, 4, 5)) for n in (*OTHER, "c")]


@cache
def face_masks():
    return [sorted({sum(1 << POS[n] for n in s) for c in CONES for s in combinations(c, k)})
            for k in range(7)]


@cache
def topology(mask):
    """Reduced Betti numbers (index k = simplices of size k, i.e. dimension k-1)."""
    if mask == 0:
        return {0: 1}
    simplex = [[f for f in faces if f & mask == f] for faces in face_masks()]
    ranks = [0, 1]
    for k in range(2, 7):
        if not simplex[k]:
            ranks.append(0)
            continue
        row_index = {f: i for i, f in enumerate(simplex[k - 1])}
        entries = {}
        for j, f in enumerate(simplex[k]):
            bits = [1 << i for i in range(len(NAMES)) if f & (1 << i)]
            for t, bit in enumerate(bits):
                entries[row_index[f ^ bit], j] = (-1) ** t
        dm = DomainMatrix.from_dok(entries, (len(row_index), len(simplex[k])), ZZ)
        ranks.append(dm.rank())
    ranks.append(0)
    return {k: len(simplex[k]) - ranks[k] - ranks[k + 1] for k in range(1, 7)
            if len(simplex[k]) - ranks[k] - ranks[k + 1]}


@cache
def vertex_maps():
    vertices = []
    for inds in combinations(range(len(WEIGHTS)), 4):
        m = Matrix([WEIGHTS[i] for i in inds])
        if m.det():
            vertices.append((list(inds), m.inv()))
    return vertices


@cache
def dimensions(coeffs, pad=1):
    """(h^0, ..., h^6) of O(D) for D = sum coeffs[r] D_r (coeffs in NAMES order)."""
    d = dict(zip(NAMES, coeffs))
    shifts = np.array([d[n] for n in OTHER] + [sum(d[n] for n in BASE_TRIPLE)], dtype=np.int64)
    bound = [0] * 4
    for inds, inverse in vertex_maps():
        v = inverse * Matrix([int(shifts[i]) for i in inds])
        bound = [max(b, abs(x)) for b, x in zip(bound, v)]
    axes = [range(-int(b) - pad, int(b) + pad + 1) for b in bound]
    points = np.array(list(product(*axes)), dtype=np.int64)
    values = points @ np.array(WEIGHTS, dtype=np.int64).T + shifts
    flags = (values[:, :-1] < 0) @ np.array([1 << POS[n] for n in OTHER], dtype=np.int64)
    counts = defaultdict(int)
    for mask, t in zip(flags.tolist(), values[:, -1].tolist()):
        if t >= 0:
            counts[mask] += comb(t + 2, 2)
        if t <= -3:
            counts[mask | BASE_MASK] += comb(-t - 1, 2)
    out = [0] * 7
    for mask, count in counts.items():
        for k, n in topology(mask).items():
            out[k] += n * count
    return tuple(out)


def vec(classes):
    """{name: coefficient} -> coefficient tuple in NAMES order."""
    return tuple(int(classes.get(n, 0)) for n in NAMES)


QCLASS = {"e0": 1, "e1": 1}
PCLASS = {n: 1 for n in NAMES}
PCLASS["e0"] -= 1
PCLASS["e1"] -= 1


def sub(a, b):
    return {n: a.get(n, 0) - b.get(n, 0) for n in NAMES}


def koszul(dcls):
    """Cohomology of O(D), O(D-Q), O(D-P), O(D-Q-P) on X."""
    return {"D": dimensions(vec(dcls)), "D-Q": dimensions(vec(sub(dcls, QCLASS))),
            "D-P": dimensions(vec(sub(dcls, PCLASS))),
            "D-Q-P": dimensions(vec(sub(sub(dcls, QCLASS), PCLASS)))}


def bounds(k):
    """Upper bounds b_i >= h^i(O_Y(D)) from the Koszul spectral sequence:
    b_i = h^i(D) + h^{i+1}(D-Q) + h^{i+1}(D-P) + h^{i+2}(D-Q-P)."""
    get = lambda col, i: k[col][i] if 0 <= i <= 6 else 0
    return [get("D", i) + get("D-Q", i + 1) + get("D-P", i + 1) + get("D-Q-P", i + 2)
            for i in range(5)]


def euler(k):
    return sum((-1) ** i * (k["D"][i] - k["D-Q"][i] - k["D-P"][i] + k["D-Q-P"][i])
               for i in range(7))


def h0_on_Y(k):
    """h^0(O_Y(D)) = chi(O_Y(D)) when every bound b_1..b_4 vanishes."""
    assert all(b == 0 for b in bounds(k)[1:]), bounds(k)
    return euler(k)


def numbers(chi=1056):
    data = {"0": koszul({})}
    data["Q"] = koszul(QCLASS)
    data["P"] = koszul(PCLASS)
    for n in NAMES:
        data[n] = koszul({n: 1})
    # O_Y: only H^0(O_X) = 1 and H^6(O_X(-Q-P)) = H^6(K_X) = 1, so
    # h^{0,0} = h^{0,4} = 1 and h^{0,1} = h^{0,2} = h^{0,3} = 0 (SU(4) holonomy data)
    z = data["0"]
    assert z["D"] == (1, 0, 0, 0, 0, 0, 0) and z["D-Q"] == (0,) * 7 and z["D-P"] == (0,) * 7
    assert z["D-Q-P"] == (0, 0, 0, 0, 0, 0, 1)
    assert bounds(z) == [1, 0, 0, 0, 1]
    # D_z restricts trivially: Q = e0 e1 - z W2 with SR {e0 z, e1 z} forces z != 0 on Y
    assert bounds(data["z"]) == [1, 0, 0, 0, 1] and euler(data["z"]) == 2
    toric = [n for n in NAMES if n != "z"]
    b = {label: bounds(k) for label, k in data.items()}
    # h^{2,1} = h^2(T_Y): Euler sequence + normal sequence need
    #   H^1(N_Y) = 0, H^2(O_Y(D_r)) = 0 (all r), H^3(O_Y) = 0
    # h^{3,1} = h^1(T_Y) = h0(N_Y) - sum_r h0(O_Y(D_r)) + rk Cl(X), needing
    #   H^1(O_Y(D_r)) = 0, H^1(N_Y) = 0, H^1(O_Y) = H^2(O_Y) = 0, H^0(T_Y) = 0
    needed = {"H1(O_Y(Q))": b["Q"][1], "H1(O_Y(P))": b["P"][1]}
    for n in toric:
        needed[f"H1(O_Y(D_{n}))"] = b[n][1]
        needed[f"H2(O_Y(D_{n}))"] = b[n][2]
    assert all(v == 0 for v in needed.values()), needed
    rk_cl = len(NAMES) - 6
    h0 = {label: (1 if label == "z" else h0_on_Y(k)) for label, k in data.items() if label != "0"}
    h31 = h0["Q"] + h0["P"] - sum(h0[n] for n in NAMES) + rk_cl
    h21 = 0
    assert chi % 6 == 0
    # CY4 relation chi = 6 (8 + h11 + h31 - h21) fixes h11
    h11 = chi // 6 - 8 - h31 + h21
    h22 = 44 + 4 * h11 - 2 * h21 + 4 * h31
    assert h22 == chi - 4 - 2 * h11 + 4 * h21 - 2 * h31
    return {"h11": h11, "h21": h21, "h31": h31, "h22": h22, "rk_Cl_X": rk_cl,
            "h11_equals_rk_Cl_minus_1": h11 == rk_cl - 1,
            "h0_on_Y": h0, "vanishing_bounds_needed": needed,
            "koszul_columns": {k: {kk: list(vv) for kk, vv in v.items()} for k, v in data.items()}}


def window_stable(labels=("Q", "P", "z", "e1")):
    """Enlarging the enumeration window by 3 changes no Koszul column."""
    ok = True
    for lab in labels:
        cls = QCLASS if lab == "Q" else PCLASS if lab == "P" else {lab: 1}
        for c in (cls, sub(cls, QCLASS), sub(cls, PCLASS), sub(sub(cls, QCLASS), PCLASS)):
            ok = ok and dimensions(vec(c), 1) == dimensions(vec(c), 4)
    return ok


if __name__ == "__main__":
    import json
    from pathlib import Path
    res = numbers()
    res["window_stable"] = window_stable()
    out = Path(__file__).resolve().parent / "hodge43.json"
    out.write_text(json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "koszul_columns"}, indent=1))
