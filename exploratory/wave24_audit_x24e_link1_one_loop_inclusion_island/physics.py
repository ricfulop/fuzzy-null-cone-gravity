"""Independent row arithmetic from the frozen moment definitions."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import ceil, comb, floor, factorial
import os
import time

from flint import acb, arb, ctx, fmpq, fmpq_mat

A = Q(1, 2500)
ROWS = list(product((1, 3), (Q(1, 4), Q(1, 16))))
NAMES = ("source", "g0", "g2", "g3", "g4")
PI_LOW, PI_HIGH = Q("3.141592653589793"), Q("3.141592653589794")
WINDOW = (Q(-10), Q("-4.2587"))
EDGES = [Q(1, d) for d in (1600, 800, 400, 200, 100)]


def load_guard():
    while os.getloadavg()[0] > 16:
        time.sleep(5)


def ball(value):
    return arb(fmpq(str(value)))


def interval(lo, hi):
    return arb(ball((lo + hi) / 2), ball((hi - lo) / 2))


def endpoints(value):
    def dyadic(endpoint):
        mantissa, exponent = endpoint.man_exp()
        return Q(int(mantissa)) * Q(2) ** int(exponent)
    return dyadic(value.lower()), dyadic(value.upper())


def support():
    """Enclose integrals of the normalized bump and the squared SL derivative."""
    ctx.prec = 128
    edges = list(map(Q, ("1", "9/8", "5/4", "3/2", "2", "3", "4", "8",
                        "16", "32", "128", "62710"))) + [None]
    assert ball(PI_LOW) < arb.pi() < ball(PI_HIGH)
    answers = []
    for power, b in ROWS:
        length = ball(b - A)
        panels = []
        for i in range(256):
            z = interval(Q(i, 256), Q(i + 1, 256))
            w = 30 * (z * (1 - z)) ** 2 / length
            dw = 60 * z * (1 - z) * (1 - 2 * z) / length**2
            d2w = 60 * (1 - 6 * z + 6 * z * z) / length**3
            panels.append((ball(A) + length * z, w, dw, d2w))
        accum = Q(0)
        for left, right in zip(edges, edges[1:]):
            y = interval(Q(0) if right is None else 1 / right, 1 / left)
            area = arb(0)
            norms = [arb(0), arb(0)]
            m = power + 4
            for q, w, dw, d2w in panels:
                h = 1 - q * y
                F = w / h**m
                dF = dw / h**m + m * y * w / h**(m + 1)
                d2F = (d2w / h**m + 2 * m * y * dw / h**(m + 1)
                       + m * (m + 1) * y**2 * w / h**(m + 2))
                area += F * length / 256
                norms[0] += abs((q * h * d2w + (1 - 2 * q * y) * dw) / 2)**2 * length / 256
                norms[1] += abs((q * h * d2F + (1 - 2 * q * y) * dF) / 2
                                - 8 * y * F / h)**2 * length / 256
            def ceiling(value):
                return Q(ceil(endpoints(value)[1] * 10**10), 10**10)
            mass = (left**(-power-2) - (0 if right is None else right**(-power-2))) / (power + 2)
            m1 = 1 + ceiling(area)
            c = sum(ceiling(2 * norm.upper().sqrt()) for norm in norms)
            prefactor = min((beta+1)**2 * m1 + c / beta for beta in range(1, 33))
            accum += mass * prefactor / PI_LOW
        answers.append(Q(ceil(accum * 10**10), 10**10))
    return answers


@lru_cache(None)
def moment(j, b):
    return sum(Q(60 * comb(j, n), (n + 3) * (n + 4) * (n + 5))
               * A**(j-n) * (b-A)**n for n in range(j+1))


def bare():
    return [[Q(1), 2 * moment(2, b), Q(0), 4 * moment(4, b)] if k == 1
            else [Q(0), Q(2), moment(1, b), 12 * moment(2, b)] for k, b in ROWS]


def vertices(record):
    """Validate each archived density directly by exact projection and summation."""
    ctx.prec = 128
    spins = record["spins"]
    cells = [tuple(map(Q, pair)) for pair in record["mass_cells"]]
    assert spins == list(range(0, 21, 2))
    assert all(1 <= l < h <= 4 for l, h in cells)
    assert all(x[1] == y[0] for x, y in zip(cells, cells[1:]))
    pi_hi = Q(record["pi_high"])
    assert ball(pi_hi) > arb.pi()
    weights = []
    for k, b in ROWS:
        line = []
        for spin in spins:
            coeff = [(-1)**n * comb(spin, n) * comb(spin+n, n) * moment(n, b)
                     for n in range(spin+1)]
            for lo, hi in cells:
                line.append(fmpq(str(2 * (2 * spin + 1) / pi_hi * sum(
                    c * (lo**(-n-k-3) - hi**(-n-k-3)) / (n+k+3)
                    for n, c in enumerate(coeff)))))
        weights.append(line)
    matrix = fmpq_mat(weights)
    del_q = Q(record["delta"])
    found = set()
    examples = []
    for witness in record["vertex_certificates"]:
        upper = set(witness["theta_hi_cells"])
        basic = {int(j): Q(x) for j, x in witness["theta_basic"].items()}
        assert all(0 <= j < len(weights[0]) for j in upper | set(basic))
        theta = [basic.get(j, 1-del_q if j in upper else del_q)
                 for j in range(len(weights[0]))]
        assert all(0 <= x <= 1 for x in theta)
        mapped = matrix * fmpq_mat([[fmpq(str(x))] for x in theta])
        endpoints_q = tuple(map(Q, witness["vertex"]))
        assert all(mapped[j, 0] == fmpq(str(x)) for j, x in enumerate(endpoints_q))
        found.add(endpoints_q)
        if len(examples) < 2:
            examples.append([str(x) for x in endpoints_q])
    radii = list(map(Q, record["r"]))
    assert found == set(product(*[(-r, r) for r in radii]))
    return radii, len(found), examples


def harmonic(j):
    return sum((Q(1, n) for n in range(1, j+1)), Q(0))


def poly(x, y):
    z = -x-y
    square = x*x+y*y+z*z
    return (1, square, x*y*z, square**2)


@lru_cache(None)
def born_projection(index, opposite):
    """Obtain Jacobi coefficients by exact interpolation at rational angles."""
    degree = (0, 2, 3, 4)[index]
    def value(n, t):
        return sum(comb(n, k) * comb(n+(8 if opposite else 0), k)
                   * (t-1)**k * t**(n-k) for k in range(n+1))
    points = [Q(i, degree or 1) for i in range(degree+1)]
    matrix = fmpq_mat([[fmpq(str(value(n, t))) for n in range(degree+1)] for t in points])
    rhs = fmpq_mat([[fmpq(str(poly(Q(1), t-1)[index]))] for t in points])
    projection = matrix.solve(rhs)
    data = []
    for n in range(degree+1):
        norm = -2 * harmonic(n)
        if opposite:
            norm = -harmonic(n) - harmonic(n+8) + (-1)**n * Q(factorial(7)*factorial(n), factorial(n+8))
        product_q = Q(str(projection[n, 0])) * norm
        if product_q:
            data.append((n, product_q))
    return degree, data


def dressing(index, x, crossed, opposite):
    degree, projection = born_projection(index, opposite)
    return sum(ball(c) * x**(degree-n) * sum(
        comb(n, j) * comb(n+(8 if opposite else 0), j) * crossed**j * (x+crossed)**(n-j)
        for j in range(n+1)) for n, c in projection)


def n8_hard_identity():
    """Coefficient cancellation using the basis (s^2, tu) after t+u=-s."""
    # Rows stand for the squared log, single log, and rational contribution.
    # Denominators are s^8, 30*s^7/(t-u), and 180*s^6, respectively.
    # Each tuple orders powers by increasing tu degree.
    gravity = ([4,-10,8,-1],[261,-235,30],[1682,-1425,180])
    minus_scalar = ([0,0,0,1],[-1,-5,-30],[-2,-15,-180])
    plus_n1 = ([0,0,-8,0],[40,240,0],[120,1440,0])
    minus_n4 = ([0,10,0,0],[-300,0,0],[-1800,0,0])
    plus_n6 = ([-4,0,0,0],[0,0,0],[0,0,0])
    return [list(map(sum,zip(*row))) for row in
            zip(gravity,minus_scalar,plus_n1,minus_n4,plus_n6)]


def integrate(index, row, log_e):
    """Enclose the raw value at fixed log E with a trigonometric half-circle."""
    ctx.prec = 104
    power, b = ROWS[row]
    pi = arb.pi()
    i = acb(0, 1)
    shift = ball(2*log_e)
    options = dict(abs_tol=8e-11, rel_tol=8e-11, eval_limit=8000, depth_limit=35)

    def transfer(v, outer_check):
        q = ball(A) + ball(b-A)*v

        def arc(z, inner_check):
            rad = (1-q/2) * (i*pi*z).exp()
            s, t = q/2+rad, -q
            u = -s-t
            check = inner_check or outer_check
            logs = ((-i*s).log(analytic=check)-i*pi/2-shift,
                    q.log(analytic=check)-shift,
                    (i*u).log(analytic=check)+i*pi/2-shift)
            if index == 0:
                ls, lt, lu = logs
                amplitude = (u*ls*lt + t*ls*lu + s*lt*lu)/(pi*s*t*u)
            else:
                channel = (dressing(index-1, s, t, False), dressing(index-1, t, s, True),
                           dressing(index-1, u, s, True))
                contact = poly(s, t)[index-1]
                amplitude = -sum(x*l*(contact*l/2+h)
                                 for x, l, h in zip((s,t,u), logs, channel))/pi
            return amplitude * rad / s**power

        return 30*v**2*(1-v)**2 * sum(
            acb.integral(arc, acb(j)/4, acb(j+1)/4, **options) for j in range(4))

    answer = acb.integral(transfer, 0, 1, **options).real
    assert answer.is_finite() and answer.rad() < 5e-8, (index, row, log_e, answer)
    return endpoints(answer)
