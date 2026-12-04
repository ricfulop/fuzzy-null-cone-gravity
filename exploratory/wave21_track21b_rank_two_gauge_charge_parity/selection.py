"""Class-level curve inventory and exact three-family remnant selection rules."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd

import sympy as sp

from tops import DOUBLETS, Q, SINGLETS, TRIPLETS, primitive_kernel

# Resultants in Lin–Weigand Tables 3.1, B.3, 4.1, C.1 and C.3.
# All symbols in these strings are residual coefficients of the two tops.
WEAK = {
    "I": ("c2", "c1**2*d1-b1*b2*c1+b2**2*c2",
          "b0**2*d1**2+b0*(b1**2*d2-b1*d0*d1-2*c2*d1*d2)"
          "+c2*(d0**2*d1-b1*d0*d2+c2*d2**2)"),
    "III": ("b0", "b2", "b0*c1**2-b1*c1*c2+b2*c2**2"),
}
COLOR = {
    "A": ("b0", "c1", "b0*c1-b1*c2", "b1*b2-c1*d1",
          "b0*d1**2-b1*d0*d1+b1**2*d2"),
    "B": ("c1", "c2", "d2", "b1**2*b2-b1*c1*d1+c1**2*d2",
          "b0*b1**2+c2**2*d2-b1*c2*d0"),
    "C": ("b2", "c2", "b1*c1-b2*c2", "b0*b1-c2*d0",
          "b2*d0**2+b1**2*d2-b1*d0*d1"),
}
SINGLET_LOCI = ("b0=c2=0", "eq. (2.9) residual", "b2=c1=0",
                "eq. (2.10) residual", "c1=c2=0", "eq. (2.11) residual")
CANONICAL = {
    "D2": ("D2/e0",),
    "D3": ("D3/e1/r1", "D3/e1/r2"),
    "T3": ("T3/f0",),
    "T4": ("T4/f1",),
    "T5": ("T5/f2/r1", "T5/f2/r2"),
}
KNOWN_EMPTY = {"D1", "T1", "T2", "S1", "S3", "S4", "S5"}


def bezout_complement(kernel):
    x,y = kernel
    return next((a,b) for a,b in product(range(-abs(y)-1,abs(y)+2),
                                         range(-abs(x)-1,abs(x)+2))
                if a*x+b*y == 1)


def character(model, embedding):
    y = embedding["Y"]
    kernel = primitive_kernel(y)
    # Sign conventions oriented to q2 in C04, to q1 when Y depends on q2 alone.
    if kernel[0] < 0 or (kernel[0] == 0 and kernel[1] < 0):
        kernel = tuple(-v for v in kernel)
    if kernel[0] == 1:
        extra = (1,0)
    elif kernel[1] == 1:
        extra = (0,1)
    else:
        extra = bezout_complement(kernel)
    weak,color = model[:-1],model[-1]
    rows = [("Q", "W2 ∩ W3 (distinct stack equations)", Q[model])]
    for prefix, loci, charges in (("D", WEAK[weak], DOUBLETS[weak]),
                                  ("T", COLOR[color], TRIPLETS[color]),
                                  ("S", SINGLET_LOCI, SINGLETS)):
        rows.extend((f"{prefix}{i}", locus, charge)
                    for i,(locus,charge) in enumerate(zip(loci,charges),1))
    canonical = model == "IA" and tuple(y) == (1,0)
    inventory = {}
    for name, locus, charge in rows:
        available = "generic locus; effectivity conditional on base"
        if canonical:
            available = "empty at equality" if name in KNOWN_EMPTY else "effective class at equality"
        if model == "IIIB" and name == "T3":
            available = "empty: d2 restriction is a stack factor"
        loc_id = CANONICAL.get(name, (name,)) if canonical else (name,)
        for key in loc_id:
            inventory[key] = {"type": name[0], "locus": locus, "original": name,
                              "charge1": sp.Rational(charge[0],6), "charge2": sp.Rational(charge[1],6),
                              "Y": sum(a*q for a,q in zip(y,charge))/6,
                              "q_prime": sp.Rational(sum(a*q for a,q in zip(extra,charge)),6),
                              "status": available}
    return {"primitive_kernel": kernel, "q_prime_generator": extra, "loci": inventory}


def appropriate(loci, species):
    types = {"Q": "Q", "u": "T", "d": "T", "L": "D", "e": "S", "Hu": "D", "Hd": "D", "VEV": "S"}
    hyper_y = dict(zip(types, (sp.Rational(1,6), -sp.Rational(2,3), sp.Rational(1,3),
                               -sp.Rational(1,2), 1, sp.Rational(1,2), -sp.Rational(1,2), 0)))
    orientations = (1,) if species == "Q" else (-1,) if species in ("u","d") else (1,-1)
    return [(key if s == 1 else key+"*", s*row["q_prime"])
            for key,row in loci.items() if row["type"] == types[species]
            and not row["status"].startswith("empty")
            for s in orientations if s*row["Y"] == hyper_y[species]]


def sums(assignment):
    q,u,d,l,e,hu,hd = assignment
    q = [state[1] for state in q]
    u = [state[1] for state in u]
    d = [state[1] for state in d]
    l = [state[1] for state in l]
    e = [state[1] for state in e]
    hu,hd = hu[1],hd[1]
    operators = {
        "up": [a+b+hu for a,b in product(q,u)],
        "down": [a+b+hd for a,b in product(q,d)],
        "lepton": [a+b+hd for a,b in product(l,e)],
        "mu": [hu+hd],
        "LQD": [a+b+c for a,b,c in product(l,q,d)],
        "LLE": [a+b+c for (a,b),c in product(combinations(l,2),e)],
        "UDD": [a+b+c for a,(b,c) in product(u,combinations(d,2))],
        "LHu": [a+hu for a in l],
        # The invariant of three identical Q superfields vanishes by the SU(2) Schouten identity.
        "QQQL": [sum(q[i] for i in ix)+a for ix in combinations_with_replacement(range(3),3)
                 if len(set(ix)) > 1 for a in l],
        "uude": [a+b+c+z for (a,b),c,z in product(combinations(u,2),d,e)],
    }
    assert all(value == int(value) for row in operators.values() for value in row)
    return {key: [int(v) for v in values] for key,values in operators.items()}


REQUIRED = ("up", "down", "lepton")
FORBIDDEN = ("LQD", "LLE", "UDD", "LHu")
MATCHINGS = tuple(tuple(i*3+j for i,j in enumerate(p)) for p in permutations(range(3)))


def accepts(operators, order):
    def neutral(charge):
        return charge % order == 0 if order else charge == 0
    return (neutral(operators["mu"][0])
            and all(any(all(neutral(operators[tag][i]) for i in m) for m in MATCHINGS) for tag in REQUIRED)
            and all(not neutral(charge) for op in FORBIDDEN for charge in operators[op]))


def mechanisms(vevs, max_abs):
    # Nonzero VEV gcd means gcd(n,d) ranges over exactly the divisors of d.
    d = gcd(*(abs(int(v)) for _,v in vevs))
    assert all(int(v) == v for _,v in vevs)
    if not d:
        yield "massless", 0, "unbroken"
    if d > 1:
        yield "Higgs", d, "VEV gcd"
    if d:
        for order in range(1,d+1):
            if d % order == 0:
                yield "Stueckelberg", order, "gcd(raw Smith invariant, VEV gcd)"
    else:
        for order in range(1,max_abs+1):
            yield "Stueckelberg", order, "exact order"
        yield "Stueckelberg", max_abs+1, f"all orders > {max_abs}"


def scan(loci):
    result = {"assignments": 0, "selection_cases": {}, "survivors": [], "max_operator_abs": 0}
    names = ("Q","u","d","L","e","Hu","Hd","VEV")
    pools = {name: appropriate(loci,name) for name in names}
    result["pools"] = pools
    family = [list(combinations_with_replacement(pools[key],3)) for key in names[:5]]
    assignments = [(row,sums(row)) for row in product(*family,pools["Hu"],pools["Hd"])]
    result["assignments"] = len(assignments)
    largest = max((abs(q) for _,ops in assignments for values in ops.values() for q in values), default=0)
    result["max_operator_abs"] = largest
    vevs = [row for i in range(len(pools["VEV"])+1) for row in combinations(pools["VEV"],i)]
    result["VEV_subsets"] = len(vevs)
    counts = Counter()
    for assignment,ops in assignments:
        for subset in vevs:
            for mechanism, order, order_class in mechanisms(subset, largest):
                counts[mechanism] += 1
                if accepts(ops, order):
                    result["survivors"].append({
                        "assignment": dict(zip(names[:7],assignment)), "VEVs": subset,
                        "mechanism": mechanism, "order": order, "order_class": order_class,
                        "operators": ops,
                    })
    result["selection_cases"] = dict(counts)
    return result


def anomalies(survivor):
    """Doubled fundamental Dynkin index for pure SU factors; exact canonical Y."""
    a = survivor["assignment"]
    fields = {
        "Q": (3,2,sp.Rational(1,6)), "u": (3,1,-sp.Rational(2,3)),
        "d": (3,1,sp.Rational(1,3)), "L": (1,2,-sp.Rational(1,2)), "e": (1,1,1),
    }
    rows = [(nc,nw,y,q) for field,(nc,nw,y) in fields.items() for _,q in a[field]]
    rows += [(1,2,sp.Rational(1,2),a["Hu"][1]),(1,2,-sp.Rational(1,2),a["Hd"][1])]
    result = {
        "SU3_sq_q": sum(nw*q for nc,nw,y,q in rows if nc == 3),
        "SU2_sq_q": sum(nc*q for nc,nw,y,q in rows if nw == 2),
        "grav_q": sum(nc*nw*q for nc,nw,y,q in rows),
        "Y_sq_q": sum(nc*nw*y*y*q for nc,nw,y,q in rows),
        "Y_q_sq": sum(nc*nw*y*q*q for nc,nw,y,q in rows),
        "q_cubed": sum(nc*nw*q**3 for nc,nw,y,q in rows),
    }
    return result
