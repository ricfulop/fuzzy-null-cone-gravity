"""Screen invariant fibre strata before constructing smooth tuned members."""
from itertools import combinations
from math import prod

from fan import cox_terms


def candidates(ring):
    d, h = ring.d, ring.h
    # A selected exceptional coordinate imposes the corresponding stack
    # equation automatically when the base point or curve lies in that stack.
    fibre = tuple(k for k in d if k not in "abcd" and k not in ("v", "z"))
    faces_in_open = [set(c) for c in ring.cones if "v" not in c and "z" not in c]
    terms = dict(cox_terms(ring.lift))
    for dim_base in (0, 1):
        for codimension in range(8):
            for zero in combinations(fibre, codimension):
                if not any(set(zero) <= cone for cone in faces_in_open):
                    continue
                e_stack = any(k.startswith("e") for k in zero)
                f_stack = any(k.startswith("f") for k in zero)
                q = [q for q, forced in zip(ring.q, (e_stack, f_stack)) if not forced]
                if len(q) + codimension != dim_base + 2:
                    continue
                surface = prod(q)*h**(3-dim_base)*prod(d[k] for k in zero)
                active = [i for i,names in terms.items() if set(zero).isdisjoint(names)]
                yield {
                    "base_dimension": dim_base, "zero": list(zero), "needed": active,
                    "possible_with_d8_nonzero": 8 not in active,
                    **ring.pair(surface),
                }
