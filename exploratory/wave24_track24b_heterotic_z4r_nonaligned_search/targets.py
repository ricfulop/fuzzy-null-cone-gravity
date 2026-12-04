"""Exact simultaneous matching cover. Congruences use quarter-turn RHS."""
from collections import Counter
from itertools import permutations
from functools import lru_cache
import numpy as np
from model24 import HIGGS, TRIPLETS, MULT, discrete_parts, dot
import exact as X


@lru_cache(maxsize=32768)
def normal(rows):
    h, transform, pivots = X.hnf_with_transform(rows)
    return tuple(map(tuple, h[:len(pivots)])), np.array(
        [[x % 4 for x in r] for r in transform], dtype=np.int64)


def matches(block):
    return tuple(tuple(zip(block[0], cols)) for cols in permutations(block[1]))


def cover(model, kind, marked=False):
    from spectrum import MATTER, LIGHT_HIGGS

    e_list = discrete_parts("R" if kind == "A" else kind)
    e_array = np.array(e_list, dtype=np.int64)
    base_names = (MATTER + LIGHT_HIGGS) if kind != "A" else LIGHT_HIGGS
    base = tuple(model.q[n] for n in base_names)
    b0 = np.array([([1 if kind == "R" else 2] * (len(base_names) - 2) + [0, 0])],
                  dtype=np.int64) - e_array @ (np.array([model.geo[n] for n in base_names]) * MULT).T
    ext = {p: model.phase_constraint(p)
           for block in (HIGGS, TRIPLETS) for a in block[0] for b in block[1] for p in [(a, b)]}
    ext_b = {p: -(e_array @ (np.array(geo) * MULT)) % 4 for p, (_, geo) in ext.items()}
    if marked:
        h_targets = matches((HIGGS[0][1:], HIGGS[1][1:]))
    else:
        h_targets = tuple(p for a in HIGGS[0] for b in HIGGS[1]
                          for p in matches(([x for x in HIGGS[0] if x != a],
                                            [y for y in HIGGS[1] if y != b]))
                          if kind != "R" or ("hb1", "h1") not in p)
    t_targets = matches(TRIPLETS)

    def classify(pattern, select):
        h, trans = normal(base + tuple(ext[p][0] for p in pattern))
        rhs = np.column_stack([b0[select]] + [ext_b[p][select] for p in pattern])
        rhs = rhs @ trans.T % 4
        keep = np.nonzero(~rhs[:, len(h):].any(axis=1))[0]
        return h, select[keep], rhs[keep, :len(h)]

    def filter_matches(patterns):
        for p in patterns:
            _, active, _ = classify(p, np.arange(len(e_list)))
            if active.size:
                yield p, active

    groups = {}
    named = {}
    patterns = 0
    for hg, h_mask in filter_matches(h_targets):
        for tr, t_mask in filter_matches(t_targets):
            subset = np.intersect1d(h_mask, t_mask, assume_unique=True)
            if not subset.size:
                continue
            h, active, phases = classify(hg + tr, subset)
            if not active.size:
                continue
            patterns += 1
            phase_groups = groups.setdefault(h, {})
            for idx, rhs in zip(active.tolist(), phases.tolist()):
                phase_groups.setdefault(tuple(rhs), set()).add(idx)
            named[hg + tr] = len(active)
    print(kind, "joint matchings", patterns, "HNF groups", len(groups),
          "coset/e memberships", sum(len(es) for bs in groups.values() for es in bs.values()),
          "ranks", dict(Counter(map(len, groups))), flush=True)
    return e_list, groups, named
