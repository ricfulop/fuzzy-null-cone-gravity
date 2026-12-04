"""Exact upper-half-plane iterated residues in anchored differences x=8Δ.

Set x=i t. Each contour then supplies -2π times the rational t-residue.
Linear factors are stored as (a, b, c) for t_a-t_b+c, with t_0=0.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import inf, prod
from time import process_time

from localization import BudgetReached, partitions, spins, symmetry


def canonical(a, b, c):
    if a == b:
        return (0, 0, c), 1
    if a > b:
        return (a, b, c), 1
    return (b, a, -c), -1


def factor_pairs(sizes):
    """Build factors for R(i t)."""
    factors = Counter()
    scalar = F(1)
    for a, b in combinations(range(len(sizes)), 2):
        # Use high-first orientation for every original pair.
        for spin in spins(sizes[a], sizes[b]):
            j3 = F(3*spin, 2)
            for shift, power in ((j3+2, 3), (j3, 1), (j3+1, -3), (j3+3, -1)):
                for root in (-shift, shift):
                    key, sign = canonical(b, a, root)
                    factors[key] += power
                    scalar *= F(sign)**power
    return {tuple(sorted((key, p) for key, p in factors.items() if p)): scalar}


def pole_choices(factors, variable):
    """Actual upper poles for generic real remaining x (imaginary t)."""
    for (a, b, c), power in factors:
        if power < 0 and a == variable and c < 0:
            yield b, -c, -power
        if power < 0 and b == variable and c > 0:
            yield a, c, -power


def residue_term(factors, variable, other, shift, order, scalar):
    """Expand in h=t_variable-t_other-shift through degree order-1."""
    expandable = []
    fixed = Counter()
    for (a, b, c), power in factors:
        if a == variable or b == variable:
            h = 1 if a == variable else -1
            key, sign = canonical(other if a == variable else a,
                                  other if b == variable else b, c + h*shift)
            if key == (0, 0, 0):
                scalar *= F(h)**power
                continue
            scalar *= F(sign)**power
            expandable.append((key, h*sign, power))
        else:
            fixed[(a, b, c)] += power

    def expand(index, remaining, value):
        if index == len(expandable):
            if remaining == 0:
                yield tuple(sorted((key, p) for key, p in fixed.items() if p)), value
            return
        key, h, power = expandable[index]
        value_at_degree = value
        for degree in range(remaining+1):
            if not value_at_degree:
                break
            exponent = power-degree
            if key[0] == key[1]:
                yield from expand(index+1, remaining-degree, value_at_degree * key[2]**exponent)
            else:
                fixed[key] += exponent
                yield from expand(index+1, remaining-degree, value_at_degree)
                fixed[key] -= exponent
            value_at_degree *= F(h*(power-degree), degree+1)

    yield from expand(0, order-1, scalar)


def residues(sizes, order=None, deadline=inf):
    if order is None:
        order = tuple(range(len(sizes)-1, 0, -1))
    terms = factor_pairs(sizes)
    steps = [len(terms)]
    for variable in order:
        new_terms = defaultdict(F)
        for factors, scalar in terms.items():
            if process_time() >= deadline:
                raise BudgetReached
            for other, shift, multiplicity in pole_choices(factors, variable):
                for key, value in residue_term(factors, variable, other, shift, multiplicity, scalar):
                    new_terms[key] += value
        terms = {key: value for key, value in new_terms.items() if value}
        steps.append(len(terms))
    assert set(terms) <= {()}
    return terms.get((), F(0)), steps


def normalized_prefactor(sizes):
    dim = len(sizes)-1
    return F(-8, 3)**dim / symmetry(sizes) * prod(
        F(1, a)*prod(F(3*j+2, 3*j+1)**3 for j in range(1, a)) for a in sizes
    )


def target(n):
    return sum(F(1, k*k) for k in range(1, n+1) if n % k == 0)


PUBLISHED_N3 = {(1, 1, 1): F(83*241, 2*3**2*5**2*7**3),
                (1, 2): F(499, 2*3*5**2*7**3),
                (3,): F(1000, 1029)}


def run(ns=(2, 3, 4), deadline=inf):
    rows = {}
    for n in ns:
        start = process_time()
        details = []
        for sizes in partitions(n):
            # Cross-check the anchor at the opposite end and reverse integration order.
            primary, steps = residues(sizes, deadline=deadline)
            reverse, other_steps = residues(sizes[::-1], tuple(range(1, len(sizes))), deadline)
            ratio = primary * normalized_prefactor(sizes)
            alternate = reverse * normalized_prefactor(sizes)
            details.append(dict(partition=sizes, rational_residue=str(primary), Z_over_base=str(ratio),
                                alternative_Z_over_base=str(alternate),
                                terms_by_stage=steps, alternative_terms_by_stage=other_steps))
        total = sum(F(row["Z_over_base"]) for row in details)
        rows[str(n)] = dict(sectors=details, total_over_base=str(total),
                            eq_2_4_over_base=str(target(n)), signed_gap=str(total-target(n)),
                            cpu_seconds=process_time()-start,
                            anchors_equal=all(row["Z_over_base"] == row["alternative_Z_over_base"] for row in details))
    if "3" in rows:
        rows["3"]["published_sectors_equal"] = all(
            F(row["Z_over_base"]) == PUBLISHED_N3[tuple(row["partition"])] for row in rows["3"]["sectors"]
        )
    return rows
