"""Six Euclidean Clifford generators and explicit ordinary finite Dirac blocks."""
from functools import reduce
from operator import mul

from sympy import I, Matrix, Rational, diag, eye, kronecker_product as kron, zeros


def units(n, i, j):
    ans = zeros(n)
    ans[i, j] = 1
    return ans


SIGMA = (Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), diag(1, -1))
GAMMA = tuple(kron(*([SIGMA[2]] * j + [SIGMA[k]] + [eye(2)] * (2 - j)))
              for j in range(3) for k in range(2))
GRADE = -I * reduce(mul, GAMMA)


def real_coordinates(unitaries):
    return [(u + u.H) / 2 if real else (u - u.H) / (2 * I)
            for u in unitaries for real in (True, False)]


def sphere():
    return [matrix / 2 for matrix in SIGMA]


def torus(n):
    phase = {2: -1, 4: I}[n]
    clock = diag(*[phase ** k for k in range(n)])
    shift = sum((units(n, (k + 1) % n, k) for k in range(n)), zeros(n))
    assert clock * shift == phase * shift * clock
    return real_coordinates([clock, shift]) + [zeros(n)] * 2


def squashed_cp2():
    # Fundamental SU(3) irrep retaining six root directions.
    return real_coordinates([units(3, i, j) for i, j in ((0, 1), (1, 2), (0, 2))])


def sphere_product_intersection(alpha):
    # Aoki–Nishimura–Tsuchiya (3.1), with the second sphere rescaled as in (5.1).
    x, y, z = sphere()
    unit = eye(2)
    shifted = z + unit / 2
    left = [x, y, shifted] + [zeros(2)] * 3
    right = [alpha * kron(unit, shifted), kron(shifted, unit), kron(x, unit),
             kron(y, unit), alpha * kron(unit, x), alpha * kron(unit, y)]
    return left, right


def dirac(left, right):
    a, b = left[0].rows, right[0].rows
    return sum((kron(g, kron(x, eye(b)) - kron(eye(a), y.T))
                for g, x, y in zip(GAMMA, left, right, strict=True)), zeros(8 * a * b)).expand()


def calculate():
    for j, x in enumerate(GAMMA):
        for k, y in enumerate(GAMMA):
            assert x * y + y * x == (2 * eye(8) if j == k else zeros(8))
    assert GRADE ** 2 == eye(8) and GRADE.trace() == 0
    s2 = sphere()
    zero, cp2 = [zeros(2)] * 3, squashed_cp2()
    t2, t4 = torus(2), torus(4)
    controls = {
        "sphere_adjoint": (s2 + zero, s2 + zero),
        "torus_2_adjoint": (t2, t2),
        "torus_4_adjoint": (t4, t4),
        "squashed_cp2_adjoint": (cp2, cp2),
        "squashed_cp2_to_point": (cp2, [zeros(1)] * 6),
        "sphere_product_intersection": sphere_product_intersection(1),
        "sphere_product_intersection_rescaled": sphere_product_intersection(Rational(1, 8)),
        "orthogonal_spheres": (s2 + zero, zero + s2),
        "orthogonal_spheres_shifted": (s2 + zero, zero + [s2[0], s2[1], s2[2] + eye(2)]),
    }
    rows = []
    for name, (left, right) in controls.items():
        d = dirac(left, right)
        gamma = kron(GRADE, eye(d.rows // 8))
        assert d.H == d and gamma * d == -d * gamma and gamma.trace() == 0
        plus = [index for index in range(d.rows) if gamma[index, index] == 1]
        minus = [index for index in range(d.rows) if gamma[index, index] == -1]
        # Gaussian rational row reduction is exact.
        block = d.extract(minus, plus)
        rank = block.to_DM().to_field().rank()
        assert d.extract(plus, minus) == block.H
        rows.append({"geometry": name, "dimension": d.rows, "trace_gamma": 0,
                     "off_diagonal_rank": rank, "nullity_plus": len(plus) - rank,
                     "nullity_minus": len(minus) - rank})
    return rows


def gauge_control():
    sizes = {"c": 3, "w": 2, "u": 1, "d": 1, "l": 1}
    hypercharge6 = {"c": 1, "w": 0, "u": -3, "d": 3, "l": -3}
    arrows = {"Q": "cw", "u_c": "uc", "d_c": "dc", "L": "lw", "e_c": "dl", "nu_c": "ul"}
    charges6 = {field: hypercharge6[a] - hypercharge6[b] for field, (a, b) in arrows.items()}
    dimensions = {field: sizes[a] * sizes[b] for field, (a, b) in arrows.items()}
    assert sum(dimensions.values()) == 16
    assert all(sum(dimensions[f] * charges6[f] ** power for f in arrows) == 0 for power in (1, 3))
    assert 2 * charges6["Q"] + charges6["u_c"] + charges6["d_c"] == 0
    assert 3 * charges6["Q"] + charges6["L"] == 0
    return {"multiplicities": sizes, "commutant_lie_dimension": sum(m * m for m in sizes.values()),
            "trace_u1_count": len(sizes), "extra_relative_u1_count": len(sizes) - 2,
            "hypercharge_times_6": charges6, "weyl_components_per_assumed_generation": 16}
