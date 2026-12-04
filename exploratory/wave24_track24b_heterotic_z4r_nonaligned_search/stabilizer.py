"""Recover the subgroup of the discrete group that has a compact gauge lift."""
from itertools import product
from math import prod
import numpy as np
import exact as X
from model24 import HIGGS, MULT, TRIPLETS, W, add
from mass import PAIRS, matching


def discrete_image(model, active):
    """Exact finite projection of the stabilizer at a zero hidden moment map."""
    inv = [model.invariants[i] for i in active]
    kernel = X.left_kernel([r.q for r in inv])
    es = np.array(list(product(range(4), range(4), range(4), *([range(2)] * 6))), dtype=np.int64)
    if kernel:
        phases = es @ (np.array([r.geo for r in inv], dtype=np.int64) * MULT).T % 4
        equations = np.array([[x % 4 for x in row] for row in kernel], dtype=np.int64)
        es = es[~(phases @ equations.T % 4).any(axis=1)]
    return es.tolist()


def even_relaxation(mass, active):
    """Intersection with ker(W) models removal of the odd-theta R selection."""
    rows = tuple(mass.chars[i] for i in active) + mass.periods + ((0,) * mass.model.n + W,)
    h, _, piv = X.hnf_with_transform(rows)

    def allowed(pair):
        remainder = list(mass.targets[pair])
        for r, i in zip(h, piv):
            n, rem = divmod(remainder[i], r[i])
            if rem:
                return False
            remainder = [a - n * b for a, b in zip(remainder, r)]
        return not any(remainder)

    before = mass.upper(active)
    after = tuple(p for p in PAIRS if allowed(p))
    return {"additional_edges": ["/".join(p) for p in after if p not in before],
            "even_upper": [len(matching(b, after)) for b in (HIGGS, TRIPLETS)]}


def anomaly_characters(model):
    """Five mixed instanton phases in the X23D Dynkin-index normalization."""
    dims = {"1": 1, "2": 2, "3": 3, "3b": 3}
    rows = []
    for j, adj in enumerate((6, 4, 6, 4, 4)):
        weighted = [(n, prod(dims[r] for k, r in enumerate(f["rep"]) if k != j))
                    for n, f in model.fields.items() if f["rep"][j] != "1"]
        q = add([tuple(m * x for x in model.q[n]) for n, m in weighted], model.n)
        geo = add([tuple(m * x for x in model.geo[n]) for n, m in weighted], 9)
        offset = adj - sum(m for _, m in weighted)
        rows.append((q, tuple(x + (offset if k < 3 else 0) for k, x in enumerate(geo))))
    return tuple(rows)


def parity_candidates(model, active, anomaly):
    """Projection with marked matter/Higgs phases and all five mixed phases zero."""
    from spectrum import MATTER, LIGHT_HIGGS
    from model24 import discrete_parts

    names = MATTER + LIGHT_HIGGS
    inv = [model.invariants[i] for i in active]
    rows = [r.q for r in inv] + [model.q[n] for n in names] + [q for q, _ in anomaly]
    geom = [r.geo for r in inv] + [model.geo[n] for n in names] + [g for _, g in anomaly]
    target = [0] * len(inv) + [2] * len(MATTER) + [0] * (len(LIGHT_HIGGS) + len(anomaly))
    es = np.array(discrete_parts("P"), dtype=np.int64)
    kernel = np.array([[x % 4 for x in k] for k in X.left_kernel(rows)], dtype=np.int64)
    rhs = (np.array(target, dtype=np.int64) - es @ (np.array(geom, dtype=np.int64) * MULT).T) % 4
    return es[~(rhs @ kernel.T % 4).any(axis=1)].tolist()
