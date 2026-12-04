"""Exact stabilizer characters and certified nonzero holomorphic dressings."""
from functools import cache
from itertools import product
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from model24 import HIGGS, TRIPLETS, W, add
import exact as X

MOD = (4, 4, 4, 2, 2, 2, 2, 2, 2)
PAIRS = tuple((a, b) for left, right in (HIGGS, TRIPLETS) for a in left for b in right)
FLIPS = {(1, 0): (0, 1, 1), (0, 1): (1, 0, 1), (1, 1): (1, 1, 0)}


def matching(block, edges):
    """Return a maximum bipartite matching, with deterministic tie breaking."""
    by_col = {}

    def augment(a, visited):
        for b in block[1]:
            if (a, b) not in edges or b in visited:
                continue
            visited.add(b)
            if b not in by_col or augment(by_col[b], visited):
                by_col[b] = a
                return True
        return False

    for a in block[0]:
        augment(a, set())
    return tuple(sorted((a, b) for b, a in by_col.items()))


class Mass:
    def __init__(self, model):
        self.model = model
        self.chars = tuple(row.q + row.geo for row in model.invariants)
        self.periods = tuple((0,) * model.n + tuple(m if k == j else 0 for k in range(9))
                             for j, m in enumerate(MOD))
        self.targets = {p: tuple(-x for x in q + g)
                        for p in PAIRS for q, g in [model.phase_constraint(p)]}
        self.ext = {p: self.expanded(p) for p in PAIRS}
        self.flavours = tuple(self.expanded(i.names) for i in model.invariants)

    def expanded(self, names):
        fields = [self.model.fields[n] for n in names]
        v = tuple(sum((f["n"][i] or 0) for f in fields) for i in (1, 3, 5))
        sectors = {f["sector"] for f in fields} - {(0, 0)}
        return v, sectors

    @cache
    def stabilizer(self, indices):
        h, _, piv = X.hnf_with_transform(tuple(self.chars[i] for i in indices) + self.periods)
        return tuple(map(tuple, h[:len(piv)])), piv

    def belongs(self, indices, target):
        rows, cols = self.stabilizer(indices)
        rem = list(target)
        for row, j in zip(rows, cols):
            n, r = divmod(rem[j], row[j])
            if r:
                return False
            if n:
                rem = [a - n * b for a, b in zip(rem, row)]
        return not any(rem)

    @cache
    def upper(self, indices):
        return tuple(p for p in PAIRS if self.belongs(indices, self.targets[p]))

    def verify_dressing(self, pair, exponents, active):
        if any(i not in active or type(c) is not int or c <= 0 for i, c in exponents.items()):
            return False
        target = self.targets[pair]
        sums = add([tuple(c * x for x in self.chars[i]) for i, c in exponents.items()], len(target))
        if sums[:self.model.n] != target[:self.model.n]:
            return False
        if any((a - b) % k for a, b, k in zip(sums[self.model.n:], target[self.model.n:], MOD)):
            return False
        v, sectors = self.ext[pair]
        v = tuple((a + sum(c * self.flavours[i][0][j] for i, c in exponents.items())) % 2
                  for j, a in enumerate(v))
        sectors = sectors.union(*(self.flavours[i][1] for i in exponents))
        reach = {(0, 0, 0)}
        for sector in sectors:
            reach |= {tuple((a + b) % 2 for a, b in zip(x, FLIPS[sector])) for x in reach}
        return v in reach

    @cache
    def dressing(self, pair, active):
        if not self.belongs(active, self.targets[pair]):
            return None
        # LP/MILP is only a witness generator. Results are checked with exact
        # integer arithmetic and the full free-orbit selection rule.
        target = self.targets[pair]
        rows = tuple(self.chars[i] for i in active) + self.periods
        n = len(active)
        matrix = np.array(rows, dtype=float).T
        result = milp([len(self.model.invariants[i].names)
                       for i in active] + [0] * 9,
                      integrality=np.ones(n + 9), constraints=LinearConstraint(matrix, target, target),
                      bounds=Bounds([0] * n + [-np.inf] * 9, np.inf),
                      options={"time_limit": 0.5})
        if result.x is None:
            return None
        exponents = {i: int(round(c)) for i, c in zip(active, result.x) if round(c) != 0}
        return exponents if self.verify_dressing(pair, exponents, active) else None

    def lower(self, block, active, candidates, size):
        """Get a certified matching without solving for edges unnecessarily."""
        edges = set(candidates)
        fitted = {}
        while True:
            path = matching(block, edges)
            if len(path) < size:
                return {}
            for p in path:
                if p not in fitted:
                    fitted[p] = self.dressing(p, active)
                if fitted[p] is None:
                    edges.remove(p)
                    break
            else:
                return {p: fitted[p] for p in path}
