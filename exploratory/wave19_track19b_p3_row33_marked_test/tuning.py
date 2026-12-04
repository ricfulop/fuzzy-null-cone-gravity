"""A member containing the toric surface at e1=f1=0 over a base point."""
import json
import random
from itertools import combinations_with_replacement
from pathlib import Path

from fan import ROW33, evaluate_terms
from paper_classes import coefficient_degrees

HERE = Path(__file__).resolve().parent
POINT = (0, 0, 1, -1)
NEEDED = (6, 7)
SEED = 19033


def tuned_member(point=POINT, needed=NEEDED, seed=SEED):
    reference = json.loads((HERE/"trial33.json").read_text())
    assert point[2] == 1
    assert all(evaluate_terms(reference[k], point) == 0 for k in ("W2", "W3"))
    rng = random.Random(seed)
    coefficients = {}
    for i, degree in coefficient_degrees(*ROW33).items():
        monomials = {
            tuple(c.count(k) for k in range(4)): rng.randint(1, 29)
            for c in combinations_with_replacement(range(4), degree)
        }
        if i in needed:
            pure_c = (0, 0, degree, 0)
            monomials[pure_c] = -sum(
                evaluate_terms([[*m,v]], point) for m,v in monomials.items() if m != pure_c
            )
        coefficients[str(i)] = [[*m,v] for m,v in monomials.items() if v]
    return {"seed": seed, "W2": reference["W2"], "W3": reference["W3"], "coefficients": coefficients}
