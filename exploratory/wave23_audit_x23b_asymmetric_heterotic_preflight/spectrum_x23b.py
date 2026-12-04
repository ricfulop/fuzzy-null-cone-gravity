"""X23B massless spectrum, family index, gauge algebra, tachyons and neutral moduli.

Independent of Track 23B: built on ffcore.py (X23B) only.
"""
import collections
from fractions import Fraction as Fr
import numpy as np

from ffcore import Model, survivors, NL

HALF = Fr(1, 2)


def level_pairs(model, a):
    """All (N_L, N_R) oscillator levels with E+N <= 0 that are level matched."""
    EL, ER = model.sector_energies(a)
    out = []
    for nl in (Fr(0), HALF):
        for nr in (Fr(0), HALF, Fr(1)):
            mL, mR = EL + nl, ER + nr
            if mL == mR and mL <= 0:
                out.append((nl, nr, mL))
    return out


def unit_names(model):
    return [u[0] for u in model.units]


def ps_class(model, Q):
    """SO(6) and SO(4) spinor chiralities (+1 even number of minus signs)."""
    names = unit_names(model)
    q = [Q[names.index("psib%d" % k)] for k in range(1, 6)]
    if any(abs(x) != HALF for x in q):
        return None
    c6 = 1 if sum(1 for x in q[:3] if x < 0) % 2 == 0 else -1
    c4 = 1 if sum(1 for x in q[3:] if x < 0) % 2 == 0 else -1
    return (c6, c4)


PS_LABEL = {(1, 1): "(4,2,1)", (-1, -1): "(4b,1,2)", (-1, 1): "(4b,2,1)", (1, -1): "(4,1,2)"}


def full_spectrum(model):
    """Massless and tachyonic surviving states in every sector.

    Returns dict with per-sector lists and summary counts."""
    sectors = {}
    tach = []
    nb = nf = 0
    for a in range(model.N):
        for (nl, nr, m2) in level_pairs(model, a):
            res = survivors(model, a, nl, nr)
            if not res:
                continue
            fermion = bool(model.X[a][model.psi])
            tot = sum(r[2] for r in res)
            if m2 < 0:
                tach.append({"sector": a, "NL": str(nl), "NR": str(nr), "m2": str(m2), "states": tot})
                continue
            sectors.setdefault(a, []).append({"NL": nl, "NR": nr, "fermion": fermion, "states": res})
            if fermion:
                nf += tot
            else:
                nb += tot
    return {"sectors": sectors, "tachyons": tach, "NB": nb, "NF": nf}


def family_index(model, spec):
    """Net chiral PS index at helicity +1/2 in each sector (multiplet counts)."""
    out = {}
    total = collections.Counter()
    for a, blocks in spec["sectors"].items():
        for blk in blocks:
            if not blk["fermion"]:
                continue
            c = collections.Counter()
            for (Q, h, m, d) in blk["states"]:
                if h != HALF:
                    continue
                pc = ps_class(model, Q)
                if pc is None:
                    continue
                c[PS_LABEL[pc]] += m
            if c:
                # each PS spinor multiplet has 8 weight states
                assert all(v % 8 == 0 for v in c.values()), c
                row = {k: v // 8 for k, v in c.items()}
                out[a] = row
                for k, v in row.items():
                    total[k] += v
    net_L = total["(4,2,1)"] - total["(4b,2,1)"]
    net_R = total["(4b,1,2)"] - total["(4,1,2)"]
    return out, dict(total), (net_L, net_R)


def gauge_vectors(model, spec):
    """Helicity +1 vectors psi^mu_{-1/2} (x) right current, with right charges."""
    names = unit_names(model)
    right_units = [k for k, u in enumerate(model.units) if u[1] == -1]
    vecs = []
    other = []
    for a, blocks in spec["sectors"].items():
        for blk in blocks:
            if blk["fermion"]:
                continue
            for (Q, h, m, d) in blk["states"]:
                if h != 1:
                    continue
                if d.startswith("psi+") and "dXbar" not in d:
                    for _ in range(m):
                        vecs.append((a, tuple(Q[k] for k in right_units), d))
                else:
                    other.append((a, d, m))
    return vecs, other, [names[k] for k in right_units]


def root_components(roots):
    """Split a root list into connected components (non-orthogonal = linked)."""
    roots = [np.array([float(x) for x in r]) for r in roots]
    n = len(roots)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if abs(roots[i] @ roots[j]) > 1e-12:
                parent[find(i)] = find(j)
    comps = collections.defaultdict(list)
    for i in range(n):
        comps[find(i)].append(i)
    out = []
    for idxs in comps.values():
        R = np.array([roots[i] for i in idxs])
        rank = int(np.linalg.matrix_rank(R))
        out.append((len(idxs), rank))
    return sorted(out, key=lambda t: (-t[0], -t[1]))


def identify(nroots, rank):
    for name, f in (("SU(%d)", lambda r: r * (r + 1)), ("SO(%d)", lambda r: 2 * r * (r - 1))):
        if f(rank) == nroots:
            if name == "SU(%d)":
                return name % (rank + 1)
            return name % (2 * rank)
    if rank == 2 and nroots == 12:
        return "G2"
    if rank == 6 and nroots == 72:
        return "E6"
    if rank == 7 and nroots == 126:
        return "E7"
    if rank == 8 and nroots == 240:
        return "E8"
    return "rank%d_roots%d" % (rank, nroots)


def gauge_group(model, spec):
    vecs, other, rnames = gauge_vectors(model, spec)
    cartan = [v for v in vecs if all(x == 0 for x in v[1])]
    roots = [v[1] for v in vecs if any(x != 0 for x in v[1])]
    comps = root_components(roots)
    factors = [identify(nr, rk) for (nr, rk) in comps]
    rank_nonab = sum(rk for (_, rk) in comps)
    return {"n_vectors": len(vecs), "n_cartan_like": len(cartan),
            "nonabelian": factors, "nonabelian_rank": rank_nonab,
            "n_abelian": len(cartan) - rank_nonab,
            "other_helicity1": collections.Counter((a, d) for (a, d, m) in other)}


def neutral_scalars(model, spec):
    """Massless helicity-0 bosons with every refined right charge zero."""
    right_units = [k for k, u in enumerate(model.units) if u[1] == -1]
    out = collections.Counter()
    for a, blocks in spec["sectors"].items():
        for blk in blocks:
            if blk["fermion"]:
                continue
            for (Q, h, m, d) in blk["states"]:
                if h != 0:
                    continue
                if all(Q[k] == 0 for k in right_units):
                    out[(a, d)] += m
    return out
