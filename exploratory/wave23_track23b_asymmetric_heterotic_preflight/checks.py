"""Selected checks in conventions independent of the representation subtraction."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod

from fermions import INDEX, parity
from representations import ABELIAN


def fixed_family_traces(model):
    """Fix one weight per PS family representation; project via raw insertions.

    The two measured weights are highest for (4,2,1) and (4bar,1,2).
    Their eta/horizontal charges are left free. Extract the positive
    spacetime-helicity coefficient before comparing multiplicities.
    """
    left_pairs, left_real = model.pairs("left")
    right_pairs, right_real = model.pairs("right")
    loci = {name: f for name, f, _ in left_pairs+right_pairs}
    results = {}
    for a in (4, 8, 16):
        va = model.sectors[a]
        counts = []
        for p3, p5 in ((1, 1), (-1, -1)):
            pinned = {"p": 1, "P1": 1, "P2": 1, "P3": p3, "P4": 1, "P5": p5}
            fixed = [loci[n] for n in pinned]
            assert all(va & INDEX[f] for f in fixed)
            free_paired = [f for n, f, _ in left_pairs+right_pairs if n not in pinned and va & INDEX[f]]
            free_real = [f for f in left_real+right_real if va & INDEX[f]]
            free_mask = sum(INDEX[f] for f in free_paired+free_real)
            neg_mask = sum(INDEX[loci[n]] for n, q in pinned.items() if q == -1)
            assert len(free_real) % 2 == 0
            insertions = sum(model.spin[a]*model.phase(a, b) * (-1 if parity(vb & neg_mask) else 1)
                             for b, vb in enumerate(model.sectors) if not vb & free_mask)
            dim = 2**(len(free_paired)+len(free_real)//2)
            count, rem = divmod(insertions*dim, model.size)
            assert rem == 0
            counts.append(count)
        results[model.label(a)] = counts
    return results


def scalar_yukawa_support(spec):
    """Necessary sector-sum and unbroken right-Cartan tests only."""
    by_sector = {s["sector"]: s["representations"] for s in spec["sectors"]}
    left, right = defaultdict(list), defaultdict(list)
    candidates = []
    for a in (4, 8, 16):
        for rep in by_sector[a]:
            if rep["helicity_times_2"] != 1:
                continue
            obs = rep["SU4"], rep["SU2_dimensions"][:2]
            if obs == ("4", [2, 1]):
                left[a].append(rep["abelian_charges_times_2"])
            if obs == ("4bar", [1, 2]):
                right[a].append(rep["abelian_charges_times_2"])
    for h in by_sector[0]:
        if h["helicity_times_2"] or h["SU2_dimensions"][:2] != [2,2]:
            continue
        charge = h["abelian_charges_times_2"]
        entries = []
        for a in sorted(left.keys() & right.keys()):
            for li, ri in product(left[a], right[a]):
                if all(x + y + z == 0 for x,y,z in zip(li, ri, charge)):
                    entries.append({"family_sector": a, "left_charge": li, "right_charge": ri})
        candidates.append({"H_charge": charge, "multiplicity_at_charge": h["multiplicity"], "entries": entries})
    return candidates


def perturbative_matter_screen(spec):
    trace = [sum(q[i]*count for row in spec["sectors"] for h, q, count in row["weights"] if h == 1)
             for i in ABELIAN]
    beta = []
    for j in range(2,10):
        indices = {0: Fraction(0), 1: Fraction(0)}
        for row in spec["sectors"]:
            for rep in row["representations"]:
                h = rep["helicity_times_2"]
                if h not in indices:
                    continue
                dims = rep["SU2_dimensions"]
                d = dims[j]
                su4_dim = int(rep["SU4"].replace("bar", ""))
                indices[h] += Fraction(d*(d*d-1),12)*prod(dims[:j]+dims[j+1:])*su4_dim*rep["multiplicity"]
        b0 = Fraction(22,3)-Fraction(2,3)*indices[1]-Fraction(1,6)*indices[0]
        beta.append({"weyl_dynkin_index": str(indices[1]), "real_scalar_dynkin_index": str(indices[0]), "b0": str(b0)})
    return {"massless_weyl_trace_of_doubled_abelian_charges": trace, "hidden_SU2_beta": beta}
