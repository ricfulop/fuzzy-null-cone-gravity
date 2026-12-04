"""Cartan character lattices and charge tests for candidate neutral VEVs."""
from collections import defaultdict
from itertools import product

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from fermions import INDEX, LEFT_MASK

def lattice_generators(model):
    """Project the full perturbative spectrum to doubled right charges.

    A complex charge has q=alpha+2F. Its oscillator parity is F mod 2.
    At sufficiently high excitation, left movers and real right oscillators
    realize every signature in their span at fixed q. Projected energies
    have integral spin, so transverse integer oscillators can level match.
    The returned generators span all sector affine cosets, not just m=0.
    """
    pairs, real = model.pairs("right")
    names = [a for a, _, _ in pairs]
    columns = [model.signatures[a] for _, a, _ in pairs]
    nuisance = {sig for f, sig in model.signatures.items() if INDEX[f] & LEFT_MASK or f in real}

    # Eliminate mod 2. A pivot carries both the syndrome and the choice
    # of right charge components. Left/real pivots cost no right charge.
    pivots = {}
    kernel = []
    def reduce(s, w=0):
        for k, (ps, pw) in sorted(pivots.items(), reverse=True):
            if s >> k & 1:
                s ^= ps
                w ^= pw
        return s,w
    for s in sorted(nuisance):
        rest, _ = reduce(s)
        if rest:
            pivots[rest.bit_length()-1] = rest, 0
    for j, s in enumerate(columns):
        rest, w = reduce(s, 1 << j)
        if rest:
            pivots[rest.bit_length()-1] = rest, w
        else:
            kernel.append(w)

    n = len(names)
    generators = [[4*int(i==j) for i in range(n)] for j in range(n)]
    generators += [[2*(w >> i & 1) for i in range(n)] for w in kernel]
    accessible = 0
    for a, boundary in enumerate(model.sectors):
        rest, w = reduce(model.row(a))
        if rest:
            continue
        accessible += 1
        generators.append([int(bool(boundary & INDEX[f])) + 2*(w >> i & 1)
                           for i, (_, f, _) in enumerate(pairs)])
    return names, hermite_normal_form(Matrix(generators).T), accessible


def neutral_vevs(model):
    """All SM- and hidden-singlet scalar weights in doubled coordinates."""
    _, spectra, _ = model.spectrum()
    heavy, ordinary = defaultdict(set), set()
    for (a, lev), row in spectra.items():
        for h, q in row:
            if h or len(set(q[:3])) != 1 or q[3] != -q[4] or sum(q[:3]) != 3*q[3]:
                continue
            if any(q[8:16]):
                continue
            if any(q[:5]):
                heavy[a].add(q)
            elif a == 0 and any(q):
                ordinary.add(q)
    return heavy, ordinary


def charge_tests(model, spec):
    names, hnf, accessible = lattice_generators(model)
    heavy, singlets = neutral_vevs(model)
    raw = sorted(set().union(*heavy.values(), singlets))
    charge = Matrix(raw).T
    inverse = hnf.inv()
    coordinates = inverse*charge
    assert all(c.q == 1 for c in coordinates)
    coordinates = Matrix([[int(c) for c in row] for row in coordinates.tolist()])
    snf = smith_normal_form(coordinates, domain=ZZ)
    diagonal = [abs(int(snf[j,j])) for j in range(snf.rows) if snf[j,j]]
    spans = hermite_normal_form(coordinates)
    hy = [-2,-2,-2,3,-3]+[0]*14  # 12Y in doubled-charge coordinates
    hy_basis = list((Matrix([hy])*hnf))
    from math import gcd
    hy_gcd = gcd(*(int(k) for k in hy_basis))

    def survives(q):
        rhs = inverse * Matrix(q)
        try:
            coeff, _ = spans.gauss_jordan_solve(rhs)
        except ValueError:
            return False
        return all(x.q == 1 for x in coeff)

    family = {}
    for sector in spec["sectors"]:
        if sector["sector"] not in (4, 8, 16):
            continue
        for h, q, _ in sector["weights"]:
            if h != 1:
                continue
            q = tuple(q)
            if q[3] == q[4]:
                label = "L" if sum(q[:3]) == 3 else "Q"
            else:
                is_lepton = sum(q[:3]) == -3
                label = ("E" if q[3] == 1 else "N") if is_lepton else ("D" if q[3] == 1 else "U")
            family.setdefault(label, set()).add(q)
    # Exact Cartan-neutral support, including remnant, for dimension-six
    # scalar-type chiral four-fermion operators. This is only a necessary test.
    op_witnesses = {}
    for name, fields in (("QQQL","QQQL"), ("UUDE","UUDE")):
        for qs in product(*(sorted(family[f]) for f in fields)):
            if len({q[:3] for q in qs[:3]}) != 3:
                continue
            qsum = tuple(map(sum, zip(*qs)))
            if any(qsum[:5]):
                continue
            if not any(qsum) or survives(qsum):
                op_witnesses[name] = {"external_charges_times_2": qs, "sum_times_2": qsum}
                # Prefer a zero-sum witness which needs no VEV.
                if not any(qsum):
                    break
    return {"right_basis": names, "hnf_columns": [list(map(int, hnf[:,i])) for i in range(hnf.cols)],
            "realizable_sector_cosets": accessible, "hypercharge_12Y_covector_divisor": hy_gcd,
            "candidate_neutral_VEV_charges": [list(q) for q in raw],
            "heavy_vev_counts_by_sector": {str(k): len(v) for k,v in sorted(heavy.items())},
            "charged_ns_singlet_weights": len(singlets), "candidate_vev_lattice_smith": diagonal,
            "remaining_cartan_rank": len(names)-len(diagonal), "nontrivial_finite_factors": [d for d in diagonal if d>1],
            "dimension_six_charge_witnesses": op_witnesses}
