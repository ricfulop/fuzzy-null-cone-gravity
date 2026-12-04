"""III x B forced (4,6,12) points (Lin-Weigand 1406.6071 p. 24): f, g, Delta vanish to orders
(4,6,12) on W2 n W3 n {b1 = 0}, b1 a section of Kbar, and the fibre is non-flat there.  The
III x B model is well defined only if that point set is empty.

On a smooth toric base with Kbar nef (hence globally generated) and W2 n W3 a curve, the set is
empty iff Kbar . W2 . W3 = 0: every component C of W2 n W3 then has Kbar . C = 0, Kbar|_C is
trivial, and a generic b1 is a nonzero constant on C.

This module enumerates effective (W2, W3) on Sage 410 T2 (sums of at most `weight` toric
prime divisors) and records the pairs with Kbar . W2 . W3 = 0 and W2 . W3 . J > 0, together
with the Kbar-trivial divisors and curves of the base.  The auditor's own screen (exact).
"""
import json
import os
from itertools import product

from toric import ks410

HERE = os.path.dirname(os.path.abspath(__file__))


def effective(t, weight):
    rays = [tuple(t.ray_in_basis[r]) for r in range(t.n)]
    eff = {tuple([0] * len(t.basis))}
    front = set(eff)
    for _ in range(weight):
        new = set()
        for v in front:
            for r in rays:
                w = tuple(int(a) + int(b) for a, b in zip(v, r))
                if w not in eff:
                    new.add(w)
        eff |= new
        front = new
    eff.discard(tuple([0] * len(t.basis)))
    return sorted(eff)


def screen(weight=2, J=(9, 2, 10, 10, 11, 11)):
    t = ks410()
    K = [int(x) for x in t.kbar_vec]
    assert t.is_ample(list(J)) and t.is_nef(K)
    walls = t.wall_curves()
    kbar_trivial_curves = sorted(str(k) for k, c in walls.items() if t.curve_dot(c, K) == 0)
    prime = {r: tuple(int(x) for x in t.ray_in_basis[r]) for r in range(t.n)}
    kbar_trivial_divisors = sorted(r for r, d in prime.items()
                                   if all(t.triple(K, d, e) == 0 for e in [[int(i == j) for i in range(6)]
                                                                            for j in range(6)]))
    eff = effective(t, weight)
    hits, n_pairs = [], 0
    for W2, W3 in product(eff, eff):
        n_pairs += 1
        if t.triple(K, W2, W3) != 0:
            continue
        d = t.triple(W2, W3, list(J))
        if d > 0:
            hits.append({"W2": list(W2), "W3": list(W3), "Q_degree_at_J": str(d)})
    nef_pairs = sum(1 for h in hits if t.is_nef(h["W2"]) and t.is_nef(h["W3"]))
    return {"base": "Sage 410 T2", "weight": weight, "pairs_with_both_nef": nef_pairs, "J": list(J), "effective_classes": len(eff),
            "pairs_tested": n_pairs, "kbar_trivial_wall_curves": kbar_trivial_curves,
            "kbar_trivial_prime_divisors": kbar_trivial_divisors,
            "pairs_with_empty_4612_set": len(hits), "examples": hits[:12]}


if __name__ == "__main__":
    r = screen()
    with open(os.path.join(HERE, "iiib_points.json"), "w") as fh:
        json.dump(r, fh, indent=1, allow_nan=False)
    print(json.dumps({k: v for k, v in r.items() if k != "examples"}, indent=1))
    for e in r["examples"]:
        print(e)
