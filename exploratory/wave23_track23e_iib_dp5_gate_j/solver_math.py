"""Replay the 2107.09064v3 section 6.1 flux benchmark."""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import exp, log, pi
from tarfile import open as tar_open

from control_math import bisect_zero

ARCHIVE = "https://arxiv.org/src/2107.09064"
ARCHIVE_SHA = "03c7d9d76e04f4bb294503043b1ef0d64ef458465ff0af2a0f8e9e0b8862e92b"
ANC = "anc/paper_data/5-113-4627-main/"
M = (0, 2, 4, 11, -8)
K = (8, -15, 11, -2, 13)
C2 = (146, -4, 24, 24, 14)
# Eq. (6.5): entries indexed by a <= b <= c, 1-based in the paper.
INTERSECTIONS = {
    (1, 1, 1): 89, (1, 1, 3): 16, (1, 1, 4): 12, (1, 1, 5): 7,
    (1, 3, 4): 3, (1, 4, 5): 3, (1, 5, 5): -3,
    (2, 2, 2): 8, (2, 2, 3): -2, (2, 2, 4): -2, (2, 2, 5): -2,
    (2, 3, 4): 1, (2, 4, 5): 1, (5, 5, 5): -1,
}
LEADING = (((0, -2, 1, 0, 1), -2), ((3, 0, 0, 0, 1), 252))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def kappa(a, b, c):
    return INTERSECTIONS.get(tuple(sorted((a + 1, b + 1, c + 1))), 0)


def matrix(m):
    return [[sum(kappa(i, j, k) * m[k] for k in range(5))
             for j in range(5)] for i in range(5)]


def solve_rational(n, rhs):
    rows = [[Fraction(v) for v in (*row, val)] for row, val in zip(n, rhs, strict=True)]
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for j, row in enumerate(rows):
            if j != i:
                rows[j] = [v - row[i] * w for v, w in zip(row, rows[i], strict=True)]
    return tuple(row[-1] for row in rows)


def integer_flux():
    a = [[Fraction(kappa(i, j, max(i, j)), 2) for j in range(5)] for i in range(5)]
    lower = [Fraction(dot(C2, M), 24), *(dot(row, M) for row in a)]
    assert all(value.denominator == 1 for value in lower)
    return tuple(int(value) for value in lower) + (0, *M)


def leading_control():
    n = matrix(M)
    p = solve_rational(n, K)
    assert dot(K, p) == 0
    r1, r2 = (dot(q, p) for q, _ in LEADING)
    c1, c2 = (-dot(q, M) * gv / (2**1.5 * pi**2.5) for q, gv in LEADING)

    def slope(y):
        return -(2 * pi * r1 + 2 / y) * c1 - (
            (2 * pi * r2 + 2 / y) * c2 * exp(-2 * pi * (r2 - r1) * y)
        )

    y = bisect_zero(slope, 60, 130)
    w = exp(-2 * pi * r1 * y) * (c1 + c2 * exp(-2 * pi * (r2 - r1) * y))
    return {
        "N": n, "M": M, "K": K, "p": tuple(map(str, p)),
        "f": integer_flux(), "h": (0, *K, *(0,) * 6),
        "q1_q2_M_dot_q": tuple(dot(q, M) for q, _ in LEADING),
        "quotient_Q": -dot(M, K) // 2, "covering_Q": -dot(M, K),
        "actions": (str(r1), str(r2)), "action_gap": str(r2-r1),
        "gs": 1 / y, "abs_W0": abs(w),
    }


def read_ancillary(archive):
    if sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA:
        raise ValueError("unexpected archive digest")
    required = (
        "dual_points", "dual_simplices", "points", "basis", "M_vec", "K_vec",
        "dual_curves", "dual_curves_gv", "g_s", "W_0",
    )
    with tar_open(archive) as package:
        # Read specific data members without extracting or executing an archive.
        members = {name: package.extractfile(ANC + name + ".dat").read()
                   for name in required}
    hashes = {name: sha256(data).hexdigest() for name, data in members.items()}
    fields = {name: raw.decode("ascii").strip() for name, raw in members.items()}
    assert tuple(map(int, fields["M_vec"].split(","))) == M
    assert tuple(map(int, fields["K_vec"].split(","))) == K
    curves = [tuple(map(int, line.split(","))) for line in fields["dual_curves"].splitlines()]
    gv = tuple(map(int, fields["dual_curves_gv"].split(",")))
    data = tuple((q[1:6], count) for q, count in zip(curves, gv, strict=True))
    assert all(pair in data for pair in LEADING)
    return data, hashes, float(fields["g_s"]), float(fields["W_0"])


def full_control(archive):
    """Solve all six F-terms at a purely imaginary representative.

    Requires mpmath. Shift and rescale the heavy directions so a 1e-62
    racetrack is not hidden by roundoff in the polynomial GVW terms.
    """
    import mpmath as mp

    data, hashes, source_gs, source_w = read_ancillary(archive)
    n = matrix(M)
    p_exact = solve_rational(n, K)
    assert min(dot(q, p_exact) for q, _ in data) > 0
    with mp.workdps(100):
        p = [mp.mpf(v.numerator) / v.denominator for v in p_exact]
        scale = mp.mpf("1e-60")
        norm = mp.sqrt(2 / mp.pi)
        a = 2 * mp.pi
        zeta = 1 / (2**mp.mpf("1.5") * mp.pi**mp.mpf("2.5"))
        xi_im = mp.zeta(3) * 216 / (2 * a**3)
        cubic = [(i, j, k, kappa(i, j, k)) for i, j, k in product(range(5), repeat=3)
                 if kappa(i, j, k)]
        # At the root the removed terms are smaller than exp(-300) in q;
        # the all-row F-term residual is checked independently below.
        active = [(q, gv) for q, gv in data if dot(p_exact, q) < Fraction(1, 2)]

        def evaluate(y, scaled_delta, instantons):
            delta = [scale * x for x in scaled_delta]
            t = [pi_ * y + di for pi_, di in zip(p, delta, strict=True)]
            n_delta = [dot(row, delta) for row in n]
            w = norm * dot(delta, n_delta) / 2
            s = -4 * xi_im
            ds = [mp.mpf(0) for _ in t]
            d_w = [-norm * v for v in n_delta]
            for i, j, k, value in cubic:
                s += mp.mpf(4) / 3 * value * t[i] * t[j] * t[k]
                ds[i] += 4 * value * t[j] * t[k]
            for q, gv in instantons:
                action = dot(q, t)
                x = mp.exp(-a * action)
                li1 = -mp.log1p(-x)
                li2 = mp.polylog(2, x)
                li3 = mp.polylog(3, x)
                coeff = -zeta * gv * dot(q, M)
                w += coeff * li2
                s += 4 * gv * (li3 / a**3 + action * li2 / a**2)
                for i, charge in enumerate(q):
                    ds[i] -= 4 * gv * action * charge * li1 / a
                    d_w[i] += a * coeff * charge * li1
            f = [norm * dot(K, delta) + w / (2 * y)]
            f.extend(dw + w * si / (2 * s) for dw, si in zip(d_w, ds, strict=True))
            return w, f

        def equations(y, *delta):
            return [f / scale for f in evaluate(y, delta, active)[1]]

        root = mp.findroot(equations, (1 / leading_control()["gs"], 0, 0, 0, 0, 0),
                           tol=mp.mpf("1e-92"), maxsteps=30)
        w, residual = evaluate(root[0], root[1:], data)
        return {
            "published_g_s_kklt": source_gs,
            "published_abs_W0": source_w,
            "replayed_g_s_flux": float(1 / root[0]),
            "replayed_abs_W0": float(abs(w)),
            "max_abs_all_row_F": float(max(map(abs, residual))),
            "n_ancillary_gv_rows": len(data),
            "n_active_rows": len(active),
            "min_tabulated_q_dot_p": str(min(dot(q, p_exact) for q, _ in data)),
            "relative_abs_W0_error": float(abs(abs(w) / source_w - 1)),
            "member_sha256": hashes,
        }
