"""Integral character and Chern-class checks for the Braun et al. branch."""
from collections import Counter
from itertools import combinations, combinations_with_replacement

from sympy import Matrix, eye, zeros, ZZ
from sympy.matrices.normalforms import smith_normal_form

ORDER = 12
N1, N2, K = 3, 4, 4
DIVISOR_CYCLE = (1, 9, 2, 10, 3, 11, 4, 12, 5, 7, 6, 8)
EULER_CHARS = (0, 2, 3, 4, 6, 8, 9, 10)

# Table 1: exponents of the visible Wilson line per unit k.
WILSON = {"Q": 1, "u": 8, "e": 6, "d": 2, "L": 9, "Hd": 9, "Hu": 3,
          "triplet": 10}
TWIST = 7 * (N1 + N2) % ORDER


def invariant_count(chars, charge):
    return sum((exponent + charge) % ORDER == 0 for exponent in chars)


def quotient_h2_smith():
    """Integral H2 of the cover is the lattice of toric ray relations."""
    q = Matrix([[1, 0, 0, 1, 0, 0], [0, 1, 0, 0, 1, 0],
                [0, 0, 1, 0, 0, 1], [1, -1, 1, 0, 0, 0]])
    relation_basis = Matrix.diag(q.T, q.T)
    permutation = zeros(12)
    for source, target in zip(DIVISOR_CYCLE, DIVISOR_CYCLE[1:] + DIVISOR_CYCLE[:1]):
        permutation[target - 1, source - 1] = 1
    action, _ = relation_basis.gauss_jordan_solve(permutation * relation_basis)
    if any(not entry.is_Integer for entry in action) or action**12 != eye(8):
        raise ValueError("invalid integral toric action")
    smith = smith_normal_form(action - eye(8), domain=ZZ)
    return [list(map(int, row)) for row in action.tolist()], [abs(int(value)) for value in smith.diagonal()]


def spectrum():
    euler = tuple(n for n in EULER_CHARS if n not in (N1, N2))
    h1_v_extras = tuple(sorted((TWIST + n) % ORDER for n in euler))
    domain = Counter(range(ORDER)) + Counter(range(0, ORDER, 2))
    target = Counter((-a-b) % ORDER for a, b in combinations_with_replacement(euler, 2))
    # Paper section 4.4 computes the extra kernel at character 10.
    # All other ranks follow from those published kernel dimensions.
    published_kernel = Counter((10, 11))
    block_ranks = [domain[n] - published_kernel[n] for n in range(ORDER)]
    if any(rank < 0 or rank > target[n] for n, rank in enumerate(block_ranks)):
        raise ValueError("block ranks violate the published dimensions")
    anti5 = tuple(sorted((n + 2*(N1+N2)) % ORDER for n in published_kernel.elements()))
    cover_euler = 2*(8-44)
    quotient_euler = cover_euler//ORDER
    families = -(quotient_euler//2)
    regular = list(range(ORDER))*families
    conjugate_extras = sorted((-n) % ORDER for n in h1_v_extras)
    ten = {f: families + invariant_count(h1_v_extras, K*WILSON[f]) for f in ("Q", "u", "e")}
    anti_ten = {f: invariant_count(conjugate_extras, -K*WILSON[f]) for f in ten}
    five_partners = {f: invariant_count(anti5, K*WILSON[f]) for f in ("Hu", "triplet")}
    action, smith = quotient_h2_smith()
    charges = (TWIST, TWIST, TWIST, TWIST+N1, TWIST+N2)
    return {
        "branch": [N1, N2, K],
        "cover_hodge": [8, 44],
        "quotient_hodge": [1, 4],
        "cover_euler": cover_euler,
        "quotient_euler": quotient_euler,
        "visible_net_families": families,
        "determinant_twist": TWIST,
        "toric_h2_action": action,
        "coinvariant_smith_diagonal": smith,
        "h4_integral": "Z" if smith == [1]*7 + [0] else None,
        "c2_difference_coefficient_of_flat_l_squared": sum(a*b for a, b in combinations(charges, 2)),
        "h1_v_extra_characters": h1_v_extras,
        "h1_v": sorted(regular + list(h1_v_extras)),
        "h1_v_dual": conjugate_extras,
        "projected_anti_ten": anti_ten,
        "wedge_dual_domain": [domain[n] for n in range(ORDER)],
        "wedge_dual_target": [target[n] for n in range(ORDER)],
        "wedge_dual_rank_from_published_kernel": block_ranks,
        "h1_wedge2_v_dual": anti5,
        "h1_wedge2_v": sorted(regular + [(-n) % ORDER for n in anti5]),
        "visible": ten | {"d": families+five_partners["triplet"], "L_plus_Hd": families+five_partners["Hu"],
                          "Hu": five_partners["Hu"], "exotic_triplet_pairs": five_partners["triplet"]},
        "higgs_pairs": five_partners["Hu"],
    }
