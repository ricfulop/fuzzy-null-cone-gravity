"""Independent audit of 23E Task 1: fluxed O(1) E3 on a Model I dP5 slice S (D3 or D4).

Exact parts (integers/Fractions): Picard lattice, involution, the odd lattice D4(-1), its 24 roots
in a box much larger than needed, line-bundle cohomology decided by the ample class H = -K_S, the
map-independent Ext of the restricted D7 complex [K_S^8 -> O_S^8] (X23C, audited), Freed-Witten and
O(1) checks, and the 3 x 8 split of the roots modulo (1 - sigma*) Pic(S) = 2 (Lambda_-)^dual.

Numerical/heuristic part (labelled): theta-function identities behind the root-sum cancellation risk.
"""
from fractions import Fraction
from itertools import product
from math import exp, pi

import mpmath

# Pic(S) = Z h + Z e1 + ... + Z e5 with h^2 = 1, e_i^2 = -1; tuples are coefficients (no implicit signs).
KS = (-3, 1, 1, 1, 1, 1)
H = (3, -1, -1, -1, -1, -1)           # anticanonical, ample on a del Pezzo surface
A_INV = (1, -1, 0, 0, 0, 0)           # h - e1: first conic pencil (pull-back ruling)
B_INV = (2, 0, -1, -1, -1, -1)        # 2h - e2 - e3 - e4 - e5: second conic pencil
UNIT = [tuple(int(i == j) for j in range(6)) for i in range(6)]
STACK = 8


def pair(x, y):
    return x[0] * y[0] - sum(a * b for a, b in zip(x[1:], y[1:]))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def sigma(x):
    """Involution of the double cover S -> P1 x P1: +1 on span(A, B), -1 on its complement.

    Gram(A, B) = [[0, 2], [2, 0]], so the projection to span(A, B) is (x.B/2) A + (x.A/2) B and
    sigma* = 2 P_+ - 1 = (x.B) A + (x.A) B - x, which is integral.
    """
    return tuple(pair(x, B_INV) * a + pair(x, A_INV) * b - c for a, b, c in zip(A_INV, B_INV, x))


def to_d4(x):
    """Odd lattice {A, B}^perp -> D4 = {y in Z^4 : sum y even}; x = (-s/2, s/2, y), s = sum(y)."""
    assert pair(x, A_INV) == 0 and pair(x, B_INV) == 0
    return x[2:]


def from_d4(y):
    s = sum(y)
    assert s % 2 == 0
    return (-s // 2, s // 2, *y)


def chi(line):
    """Riemann-Roch on a rational surface: chi(L) = 1 + L.(L - K)/2."""
    value = pair(line, sub(line, KS))
    assert value % 2 == 0
    return 1 + value // 2


def h0_by_degree(line):
    degree = pair(line, H)
    if degree < 0:
        return 0
    if degree == 0:
        return int(not any(line))
    raise ValueError("h0 not decided by the ample degree")


def cohomology(line):
    h0 = h0_by_degree(line)
    h2 = h0_by_degree(sub(KS, line))          # Serre duality
    h1 = h0 + h2 - chi(line)
    assert h1 >= 0
    return (h0, h1, h2)


def two_term_ext(first, second, rank=STACK):
    """Hypercohomology of [first^rank -> second^rank] in degrees 0, 1 (two-column spectral sequence).

    Only d1 can act; it vanishes when no q has both H^q(first) and H^q(second) nonzero, in which
    case the answer is independent of the map. Returns total degrees 0..3.
    """
    hf, hs = cohomology(first), cohomology(second)
    map_free = all(not (hf[q] and hs[q]) for q in range(3))
    total = [0, 0, 0, 0]
    for q in range(3):
        total[q] += rank * hf[q]
        total[q + 1] += rank * hs[q]
    return tuple(total), map_free


def roots_in_box(bound=3):
    found = []
    for x in product(range(-bound, bound + 1), repeat=6):
        if pair(x, A_INV) == 0 and pair(x, B_INV) == 0 and pair(x, x) == -2:
            found.append(x)
    return found


def det(rows):
    m = [[Fraction(v) for v in row] for row in rows]
    n, sign, result = len(m), 1, Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            m[c], m[p] = m[p], m[c]
            sign = -sign
        result *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            m[r] = [a - f * b for a, b in zip(m[r], m[c])]
    return sign * result


def hermite(vectors):
    """Row Hermite normal form (upper triangular, positive pivots) of an integer generating set."""
    rows = [list(v) for v in vectors if any(v)]
    n = len(rows[0])
    basis, col = [], 0
    while rows and col < n:
        nonzero = [r for r in rows if r[col] != 0]
        zero = [r for r in rows if r[col] == 0]
        while len(nonzero) > 1:
            nonzero.sort(key=lambda r: abs(r[col]))
            pivot = nonzero[0]
            reduced = [pivot]
            for r in nonzero[1:]:
                q = r[col] // pivot[col]
                r = [a - q * b for a, b in zip(r, pivot)]
                (reduced if r[col] != 0 else zero).append(r)
            nonzero = reduced
        if nonzero:
            pivot = nonzero[0]
            if pivot[col] < 0:
                pivot = [-a for a in pivot]
            basis.append(pivot)
        rows = [r for r in zero if any(r)]
        col += 1
    return basis


def in_lattice(vector, hnf):
    rest = list(vector)
    for row in hnf:
        col = next(i for i, a in enumerate(row) if a != 0)
        if rest[col] % row[col]:
            return False
        q = rest[col] // row[col]
        rest = [a - q * b for a, b in zip(rest, row)]
    return not any(rest)


def theta_checks(tau=mpmath.mpc("0.3", "1.1"), digits=40):
    """Numerical check of Jacobi's identity and of the S, T rules used in the monodromy argument."""
    with mpmath.workdps(digits):
        def th4(n, t):
            return mpmath.jtheta(n, 0, mpmath.exp(1j * mpmath.pi * t)) ** 4
        t2, t3, t4 = (th4(n, tau) for n in (2, 3, 4))
        s = -1 / tau
        rules = {
            "jacobi": abs(t3 - t2 - t4),
            "T_theta2": abs(th4(2, tau + 1) + t2),
            "T_theta3": abs(th4(3, tau + 1) - t4),
            "T_theta4": abs(th4(4, tau + 1) - t3),
            "S_theta2": abs(th4(2, s) + tau ** 2 * t4),
            "S_theta3": abs(th4(3, s) + tau ** 2 * t3),
            "S_theta4": abs(th4(4, s) + tau ** 2 * t2),
        }
        scale = abs(t3) + abs(tau ** 2 * t3)
        return {k: float(v / scale) for k, v in rules.items()}, float(abs(t2 + t3 + t4) / abs(t3))


def no_covariant_line():
    """Exact: in the basis (u, v) = (theta2^4, theta4^4), theta3^4 = u + v (Jacobi).

    Coefficient action (alpha, beta) of alpha u + beta v, up to the common factor -tau^2 for S:
    T: (alpha, beta) -> (beta - alpha, beta);  S: (alpha, beta) -> (beta, alpha).
    T has eigenlines (1, 0) [eigenvalue -1] and (1, 2) [eigenvalue +1]; S moves both, so no nonzero
    combination of the three theta^4/eta^4 blocks transforms by a character of SL(2, Z).
    """
    def t_map(v):
        return (v[1] - v[0], v[1])

    def s_map(v):
        return (v[1], v[0])

    lines = []
    for vec, eig in (((1, 0), -1), ((1, 2), 1)):
        assert t_map(vec) == tuple(eig * a for a in vec)
        image = s_map(vec)
        lines.append(image[0] * vec[1] - image[1] * vec[0] != 0)
    return all(lines)


def audit():
    # Involution sanity.
    assert all(sigma(sigma(e)) == e for e in UNIT)
    assert all(pair(sigma(x), sigma(y)) == pair(x, y) for x in UNIT for y in UNIT)
    assert sigma(A_INV) == A_INV and sigma(B_INV) == B_INV and add(A_INV, B_INV) == H
    assert (pair(A_INV, A_INV), pair(B_INV, B_INV), pair(A_INV, B_INV)) == (0, 0, 2)

    roots = roots_in_box(3)
    # Completeness: on {A,B}^perp, x1 = -x0 and x0 = -(x2+..+x5)/2, so x^2 = -(x2^2+..+x5^2);
    # x^2 = -2 forces |x_i| <= 1 for i >= 2 and |x0| <= 1, far inside the [-3, 3] box.
    for x in product(range(-3, 4), repeat=6):
        if pair(x, A_INV) == 0 and pair(x, B_INV) == 0:
            assert pair(x, x) == -sum(c * c for c in x[2:])
    assert all(sigma(f) == neg(f) for f in roots)
    assert all(pair(f, H) == 0 for f in roots)

    d4_basis = [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)]
    basis6 = [from_d4(y) for y in d4_basis]
    gram = [[pair(u, v) for v in basis6] for u in basis6]
    disc = abs(det(gram))

    # Classes of roots modulo the kernel lattice (1 - sigma*) Pic(S), computed directly.
    kernel_gens = [to_d4(sub(e, sigma(e))) for e in UNIT]
    kernel_hnf = hermite(kernel_gens)
    kernel_index_in_z4 = abs(det(kernel_hnf)) if len(kernel_hnf) == 4 else None
    index_in_lambda = kernel_index_in_z4 / 2          # [Z^4 : D4] = 2
    classes = []
    for f in roots:
        y = to_d4(f)
        for cls in classes:
            if in_lattice(sub(y, cls[0]), kernel_hnf):
                cls.append(y)
                break
        else:
            classes.append([y])
    # Same classes from the mod-2 pairing with Lambda_- (i.e. modulo 2 Lambda_-^dual).
    parity = {}
    for f in roots:
        key = tuple(pair(f, b) % 2 for b in basis6)
        parity.setdefault(key, []).append(to_d4(f))
    roots_in_kernel = sum(in_lattice(to_d4(f), kernel_hnf) for f in roots)

    # Ext with the X23C restricted D7 complex [K_S^8 -> O_S^8], twisted by O(-f).
    unfluxed, unfluxed_map_free = two_term_ext(KS, (0,) * 6)
    fluxed = {two_term_ext(sub(KS, f), neg(f)) for f in roots}
    acyclic_f = all(cohomology(f) == (0, 0, 0) for f in roots)
    acyclic_f_plus_k = all(cohomology(add(f, KS)) == (0, 0, 0) for f in roots)
    # Restriction to the fixed curve C in |-K_S|: 0 -> O(f+K) -> O(f) -> O_C(f) -> 0 with both
    # outer terms acyclic gives H^0(O_C(f|C)) = 0, so f|C is a NONtrivial degree-0 2-torsion class.
    # Freed-Witten: F_E3 = H/2 + f, F_E3 + K/2 = f integral; gauge-invariant flux F - B|S = f (B|S = H/2).
    def twice_fw(flux_twice):            # 2 (F + K/2) = 2F + K must lie in 2 Pic(S)
        return all(v % 2 == 0 for v in add(flux_twice, KS))
    fw_integral = all(twice_fw(add(H, tuple(2 * c for c in f))) for f in roots)
    fw_forces_half_shift = not any(twice_fw(tuple(2 * c for c in f)) for f in roots)
    theta, equal_sign_ratio = theta_checks()
    return {
        "picard_involution": {"sigma_is_isometric_involution": True, "invariant_gram": [[0, 2], [2, 0]],
                              "H_equals_A_plus_B": True},
        "odd_lattice": {"type": "D4(-1)", "discriminant": int(disc),
                        "rank": 4, "root_count": len(roots), "enumeration_box": [-3, 3],
                        "complete_by_norm_identity": True},
        "roots": [list(f) for f in roots],
        "roots_odd_under_sigma": True,
        "anticanonical_degree_zero": True,
        "line_cohomology": {"f": [0, 0, 0], "f_plus_K": [0, 0, 0],
                            "all_roots_f_acyclic": acyclic_f,
                            "all_roots_f_plus_K_acyclic": acyclic_f_plus_k,
                            "O_S": list(cohomology((0,) * 6)), "K_S": list(cohomology(KS))},
        "ext_unfluxed": list(unfluxed), "ext_unfluxed_map_independent": unfluxed_map_free,
        "ext_fluxed_each_root": [list(e[0]) for e in fluxed],
        "ext_fluxed_map_independent": all(e[1] for e in fluxed),
        "self_ext": list(cohomology((0,) * 6)), "deformations_h0_K_S": cohomology(KS)[0],
        "O1_sigma_f_equals_minus_f": True,
        "freed_witten_F_plus_K_over_2_integral": fw_integral,
        "freed_witten_requires_half_H_shift": fw_forces_half_shift,
        "flux_weight": {"delta_S_over_2pi_times_gs": 1, "at_gs_0p1": exp(-2 * pi / 0.1)},
        "root_classes": {
            "kernel_lattice": "(1 - sigma*) Pic(S)",
            "kernel_index_in_lambda_minus": int(index_in_lambda),
            "class_sizes": sorted(len(c) for c in classes),
            "class_sizes_mod_2_dual_pairing": sorted(len(v) for v in parity.values()),
            "roots_in_kernel": int(roots_in_kernel),
            "example_classes_D4": [sorted(map(list, c))[:4] for c in classes],
            "restriction_to_C": "isomorphism Lambda_-/(1-sigma*)Pic -> Pic0(C)[2]; 8:8:8 onto the "
                                "three nontrivial 2-torsion points (even spin structures of C)",
        },
        "root_sum_risk": {
            "label": "heuristic",
            "theta_rule_residuals": theta,
            "equal_sign_sum_over_theta3": equal_sign_ratio,
            "no_sl2z_covariant_combination": no_covariant_line(),
            "statement": "If each class contributes theta_alpha^4/eta^4 (8 MW fermions on C), Jacobi's "
                         "identity cancels the GSO-signed sum identically, and no nonzero combination is "
                         "covariant under SL(2,Z) acting on the three even spin structures.",
        },
        "verdict_task1": "CONFIRMED (24 roots, Ext 0, rigid, O(1), FW); root sum OPEN with named cancellation risk",
    }


if __name__ == "__main__":
    import json
    print(json.dumps(audit(), indent=1, allow_nan=False)[:3000])
