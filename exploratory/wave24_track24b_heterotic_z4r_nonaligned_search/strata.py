"""Integer upper-bound and strict-C2 grading on invariant support strata."""
from functools import cache
from fractions import Fraction as F
from model24 import HIGGS, TRIPLETS, add
from mass import matching
from exact import rank_q, zspan_coeffs
from verdict import class_grade

MARKED = (HIGGS[0][1:], HIGGS[1][1:])
MU = ("hb1", "h1")


class Strata:
    def __init__(self, cone, mass):
        self.cone = cone
        self.mass = mass
        self.nodes = {}
        self.max_nodes = 4000

    def certify(self, active, limit=None, depth=0):
        if active in self.nodes:
            return self.nodes[active]["grade"]
        if limit is not None and len(self.nodes) >= limit:
            return "OPEN"
        if len(self.nodes) >= self.max_nodes:
            return "OPEN"
        subset, duals = self.cone.prune(active)
        node = self.nodes[active] = {"grade": "OPEN", "duals": duals, "face": subset}
        if rank_q([self.cone.rows[i] for i in subset]) < 8:
            node["grade"] = class_grade("OPEN", "FAIL", "OPEN", "OPEN")
            return node["grade"]
        if subset != active:
            node["grade"] = self.certify(subset, limit, depth)
            return node["grade"]

        edges = self.mass.upper(active)
        upper = tuple(len(matching(b, edges)) for b in (MARKED, TRIPLETS, HIGGS))
        node["upper"] = upper
        if upper[0] < 5 or upper[1] < 3:
            node["grade"] = class_grade("OPEN", "OPEN", "OPEN", "FAIL")
            return node["grade"]
        if depth >= 4:
            return "OPEN"
        if MU not in edges:
            # Other off-diagonal entries can still give rank six.
            if upper[-1] == 6:
                lower = self.mass.lower(HIGGS, active, edges, 6)
                if lower:
                    split = sorted(set().union(*(v.keys() for v in lower.values())))
                    node["rank6"] = {"/".join(p): v for p, v in lower.items()}
                    return self.split(node, subset, split, limit, depth)
            return "OPEN"

        rows = tuple(self.mass.chars[i] for i in active) + self.mass.periods
        vector = zspan_coeffs(rows, self.mass.targets[MU])
        assert vector is not None
        node["mu_signed_only"] = vector
        return self.split(node, subset, [i for i, k in zip(active, vector) if k], limit, depth)

    def split(self, node, active, split, limit, depth):
        node["branch_on_missing_invariant"] = split
        # If no split variable vanishes, the augmented matching or the
        # rank-six determinant rules out the stratum itself.
        children = [self.certify(tuple(j for j in active if j != i), limit, depth + 1) for i in split]
        if all(g in {"EXCLUDED-C2", "EXCLUDED-DFLAT"} for g in children):
            node["grade"] = class_grade("OPEN", "OPEN", "OPEN", "FAIL")
        return node["grade"]

    @cache
    def generic(self, active):
        coeff = self.cone.positive(active)
        if coeff is None:
            return {"D1": "OPEN"}
        edges = self.mass.upper(active)
        upper = [len(matching(b, edges)) for b in (HIGGS, TRIPLETS)]
        lower = [self.mass.lower(b, active, edges, target)
                 for b, target in zip((HIGGS, TRIPLETS), upper)]
        from math import lcm
        scale = lcm(*(x.denominator for x in coeff))
        powers = [int(scale * x) for x in coeff]
        assert all(p > 0 for p in powers)
        assert add([tuple(p * c for c in self.cone.rows[i]) for i, p in zip(active, powers)], self.cone.n
                   ) == tuple(scale * x for x in self.cone.rhs)
        lattice, pivots = self.mass.stabilizer(active)
        return {
            "D1": "PASS",
            "FI_power": scale,
            "invariant_powers": powers,
            "stabilizer_annihilator": lattice,
            "pivot_columns": pivots,
            "upper_pattern": ["/".join(p) for p in edges],
            "upper": upper,
            "lower": [len(block) for block in lower],
            "dressings": {"/".join(p): v for block in lower for p, v in block.items()},
        }
