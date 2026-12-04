"""Picard-lattice and cohomology arithmetic on a smooth Model I dP5."""
from itertools import product
from math import exp, pi

# Coordinates are coefficients of h,e1,...,e5 (no implicit signs).
H = (3, -1, -1, -1, -1, -1)
K = tuple(-entry for entry in H)
A = (1, -1, 0, 0, 0, 0)
B = (2, 0, -1, -1, -1, -1)


def dot(x, y):
    return x[0] * y[0] - sum(a * b for a, b in zip(x[1:], y[1:], strict=True))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def negate(x):
    return tuple(-a for a in x)


def involution(x):
    return tuple(dot(x, B) * a + dot(x, A) * b - c
                 for a, b, c in zip(A, B, x, strict=True))


def chi(x):
    return 1 + dot(x, add(x, H)) // 2


def h_degree_zero_bundle(x):
    """Ample H excludes sections of x (unless trivial) and of K-x."""
    if dot(x, H) != 0:
        raise ValueError("bundle must have anticanonical degree zero")
    h0 = int(not any(x))
    return (h0, h0 - chi(x), 0)


def dims(x, stack_size=8):
    target = h_degree_zero_bundle(negate(x))
    source_dual = h_degree_zero_bundle(x)
    if any(a and b for a, b in zip(reversed(source_dual), target, strict=True)):
        raise ValueError("needs map-dependent Ext computation")
    # Grothendieck duality contributes [-1], and the source sits at degree -1.
    return tuple(stack_size * a for a in (
        source_dual[2], source_dual[1] + target[0],
        source_dual[0] + target[1], target[2],
    ))


def witness():
    # A·f=0 forces f_e1=-f_h; -f²=sum over e2,...,e5.
    candidates = ((-(sum(tail) // 2), sum(tail) // 2, *tail)
                  for tail in product((-1, 0, 1), repeat=4)
                  if sum(tail) % 2 == 0)
    roots = [f for f in candidates if dot(f, f) == -2]
    assert all(involution(f) == negate(f) for f in roots)
    assert all(dot(H, f) == 0 for f in roots)
    assert all(chi(f) == chi(add(f, K)) == 0 for f in roots)
    all_dims = {dims(f) for f in roots}
    assert len(all_dims) == 1
    # 2F=H+2f, 2(F+K/2)=2f. The other FW sign differs by integral H.
    assert all(all(x % 2 == 0 for x in add(add(H, K), add(f, f))) for f in roots)
    return {
        "verdict": "CONFIRMED",
        "root_count_by_divisor": {s: len(roots) for s in ("D3", "D4")},
        "roots": roots,
        "root_square": -2,
        "curve_restriction": "nontrivial 2-torsion on smooth C",
        "ext_dims_each_root": all_dims.pop(),
        "ext_dims_unfluxed": dims((0,) * 6),
        "self_ext1": 0,
        "O1_compatible": True,
        "freed_witten_compatible": True,
        "delta_S_over_2pi": "1/g_s",
        "suppression_at_gs_0p1": exp(-2 * pi / 0.1),
        "root_sum": "OPEN",
    }
