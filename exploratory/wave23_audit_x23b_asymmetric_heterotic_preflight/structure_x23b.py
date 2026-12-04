"""X23B structural checks: degeneracy of the b_i sectors for every GGSO matrix.

* zero-mode rank: the restriction of the basis to the periodic real fermions of
  each b_i has F2-rank 6 (delta = alpha + beta + gamma there), so a surviving
  b_i carries 2^12 / 2^6 = 64 states = 2 x (16 + CPT conjugate): two copies of
  each Pati-Salam spinor at one helicity, for every consistent GGSO matrix;
* counterfactual: the first basis of Eq. (11.1) (with e24t, e36t, e15t, z1)
  has rank 7 there, giving 32 states = one copy;
* random scan over consistent GGSO matrices of the Eq. (11.5) basis.
"""
import random
import numpy as np

from ffcore import Model, IDX, REALS, survivors
from fractions import Fraction as Fr


def f2_rank(rows):
    rows = [int("".join(str(int(x)) for x in r), 2) for r in rows]
    rank = 0
    basis = []
    for r in rows:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
            rank += 1
    return rank


def sector_zero_mode_rank(model, k):
    """F2-rank of all basis vectors restricted to the periodic reals of b_k."""
    v = model.B[k]
    per = [i for i in range(len(REALS)) if v[i]]
    rows = [b[per] for b in model.B]
    return len(per), f2_rank(rows)


def random_consistent_C(order_len, model_template, rng):
    """Random GGSO matrix obeying the basis rules for the template's basis."""
    from ffcore import dot
    n = order_len
    B = model_template.B
    C = [[0] * n for _ in range(n)]
    C[0][0] = rng.choice((1, -1))
    for i in range(n):
        for j in range(i + 1, n):
            C[i][j] = rng.choice((1, -1))
    for i in range(n):
        for j in range(i):
            d = int(dot(B[i], B[j]))
            C[i][j] = C[j][i] * (1 if d % 4 == 0 else -1)
    for i in range(1, n):
        d = int(dot(B[i], B[i]))
        # C[i;i] = - i^{d/2} C[i;1], d = 0 mod 4 -> sign (-1)^{d/4}
        C[i][i] = -C[i][0] * (1 if (d // 2) % 4 == 0 else -1)
    return C


def bi_content(model, k):
    """(# (4,2,1), # (4b,1,2), # (4b,2,1), # (4,1,2)) multiplets at helicity +1/2."""
    from spectrum_x23b import ps_class, PS_LABEL
    a = 1 << k
    res = survivors(model, a, Fr(0), Fr(0))
    cnt = {lab: 0 for lab in PS_LABEL.values()}
    for (Q, h, m, d) in res:
        if h != Fr(1, 2):
            continue
        pc = ps_class(model, Q)
        if pc is not None:
            cnt[PS_LABEL[pc]] += m
    return {k2: v // 8 for k2, v in cnt.items()}


def a00_scan(basis, order, template_C, n_samples, seed):
    """Random consistent matrices: (net family index, a_00 = N_B - N_F at the
    massless level, physical tree tachyon present, number of massless
    gravitino helicity states in the S sector: 2 means N=1, 0 means N=0)."""
    from partition_x23b import q_expansion, physical_tachyons
    rng = random.Random(seed)
    tmpl = Model(basis, order, template_C)
    rows = []
    for _ in range(n_samples):
        C = random_consistent_C(len(order), tmpl, rng)
        m = Model(basis, order, C)
        if m.check_basis_rules():
            continue
        net = 0
        for k in (2, 3, 4):
            c = bi_content(m, k)
            net += c["(4,2,1)"] - c["(4b,2,1)"]
        co = q_expansion(m, mmax=0)
        grav = sum(r[2] for r in survivors(m, 2, Fr(0), Fr(1)) if abs(r[1]) == Fr(3, 2))
        rows.append((net, co.get((Fr(0), Fr(0)), 0), bool(physical_tachyons(co)), grav))
    return rows


def scan(basis, order, template_C, n_samples, seed):
    rng = random.Random(seed)
    tmpl = Model(basis, order, template_C)
    hist = {}
    per_sector = {}
    ok = 0
    for _ in range(n_samples):
        C = random_consistent_C(len(order), tmpl, rng)
        m = Model(basis, order, C)
        if m.check_basis_rules():
            continue
        ok += 1
        net = 0
        for k in (2, 3, 4):
            c = bi_content(m, k)
            key = (c["(4,2,1)"], c["(4b,1,2)"], c["(4b,2,1)"], c["(4,1,2)"])
            per_sector[key] = per_sector.get(key, 0) + 1
            net += c["(4,2,1)"] - c["(4b,2,1)"]
        hist[net] = hist.get(net, 0) + 1
    return ok, hist, per_sector
