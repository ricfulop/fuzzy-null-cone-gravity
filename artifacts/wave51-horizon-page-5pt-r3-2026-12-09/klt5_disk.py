"""Five-point MSS disk integrals and sine kernel in the R2 tension convention."""
from fractions import Fraction
from functools import lru_cache
from itertools import product

from mpmath import mp

MP = mp.clone()
MP.dps = 76
HALF = MP.mpf("0.5")
IDENTITY = tuple(range(5))
PAIRS = (((0, 1, 2, 3, 4), (1, 0, 3, 2, 4)),
         ((0, 2, 1, 3, 4), (2, 0, 3, 1, 4)))


def numeric(value):
    if isinstance(value, Fraction):
        return MP.mpf(value.numerator) / value.denominator
    return MP.convert(value)


def cycle(order):
    return zip(order, order[1:] + order[:1])


def swap(order):
    a, b, c, d, e = order
    return a, c, b, d, e


@lru_cache(maxsize=8)
def legendre(size):
    x,w = MP.gauss_quadrature(size,"legendre")
    return tuple(zip(x,w))


@lru_cache(maxsize=16)
def rule(size, rim=None):
    """Normalized Friedrichs bump on (1, 2.5), as in R2, in high precision.

    For a real pole inside the interval, skirt it on the prescribed side
    using the analytic interior of the bump. Both endpoints remain fixed.
    The normalization is that of the real bump, also for the complex contour.
    """
    real_nodes = legendre(size)
    total = sum(w * MP.exp(-1/(1-x*x)) for x,w in real_nodes)
    displacement = {"upper": -MP.j/5, "lower": MP.j/5, None: MP.zero}[rim]
    contour = ((x + displacement*(1-x*x), w*(1-2*displacement*x))
               for x,w in real_nodes)
    return tuple(((7+3*z)/4, w*MP.exp(-1/(1-z*z))/total) for z,w in contour)


def tension_samples(values, form, tension, nodes, rim):
    if rim not in ("upper","lower"):
        raise ValueError("rim must be upper or lower")
    if form == "fixed":
        if tension <= 0:
            raise ValueError("fixed tension must be positive")
        return ((numeric(tension), MP.one),)
    if form != "smeared":
        raise ValueError("form must be fixed or smeared")
    if tension != 1:
        raise ValueError("smeared amplitudes use the full fixed bump interval")
    # Work with real spinor kinematics and the chosen common boundary value.
    crossing = any(x >= 1 and MP.ceil(2*x/5) <= MP.floor(x) for x in values)
    return rule(max(64,nodes),rim) if crossing else rule(nodes)



def endpoint(a, b, d, p, q, terms):
    """Integrate y^(q-1) (1-y)^p 2F1(a,b;d;y) from 0 to 1/2."""
    prev, cur = 0, MP.one
    accum = MP.zero
    middle = p*d-a*b
    middle_step = 2*p-d-a-b-1
    lower = (p-a)*(p-b)
    lower_step = a+b-2*p-1
    denom = MP.zero
    denom_step = d
    # Coefficients already include (1/2)^k. Update quadratic factors by
    # differences so each Taylor term needs only two multiplies.
    lower -= lower_step
    for k in range(terms):
        accum += cur / (q+k)
        denom += denom_step
        denom_step += 2
        prev, cur = cur, -(middle*cur + lower*prev/2)/(2*denom)
        middle += middle_step
        middle_step -= 4
        lower += lower_step
        lower_step += 2
    return HALF**q * accum


def integral(a, b, c, d, e, terms):
    """B(b,d-b) B(c,e-c) 3F2(a,b,c;d,e;1), continued at both endpoints."""
    excess = d-a-b
    return (
        MP.beta(b, d-b) * endpoint(a, b, d, e-c-1, c, terms)
        + MP.gamma(b)*MP.gamma(excess)/MP.gamma(d-a)
        * endpoint(a, b, 1-excess, c-1, e-c, terms)
        + MP.gamma(d-b)*MP.gamma(-excess)/MP.gamma(a)
        * endpoint(d-a, d-b, 1+excess, c-1, e-c+excess, terms)
    )


def disk_coefficients(s, terms=128):
    """MSS Eq. (2.15), columns YM(12345), YM(13245).

    s is (s12,s23,s34,s45,s51)/T, with the opposite sign to the
    Mandelstam variables in that equation. The two integrals use
    x=z3 and y=z2/z3. Eq. (2.15) follows by integration by parts.
    """
    a, b, c, d, e = s
    i, j = d-a-b, e-b-c
    return (a*c*integral(j, -a, 1-d, 1-a-b, 1-c-d, terms),
            i*j*integral(j+1, 1-a, 1-d, 2-a-b, 2-c-d, terms))


def kernel(s, form, *, basis=IDENTITY, tension=1, nodes=32, terms=128, rim="upper"):
    """Return four coefficients per KLT pair after the common-tension average."""
    s = tuple(tuple(numeric(value) for value in row) for row in s)
    samples = tension_samples((x for row in s for x in row),form,tension,nodes,rim)

    rows = []
    for local_left, local_right in PAIRS:
        left, right = (tuple(basis[i] for i in order) for order in (local_left, local_right))
        left_s, right_s = (tuple(s[a][b] for a, b in cycle(order)) for order in (left, right))
        coefficients = [MP.zero] * 4
        for scale, weight in samples:
            f, g = (disk_coefficients(tuple(x/scale for x in row), terms)
                    for row in (left_s, right_s))
            sine = (scale/MP.pi)**2 * MP.sinpi(left_s[0]/scale) * MP.sinpi(left_s[2]/scale)
            for k, (a, b) in enumerate(product(f, g)):
                coefficients[k] += weight*sine*a*b
        for coeff, (a, b) in zip(coefficients, product((left, swap(left)), (right, swap(right)))):
            rows.append((coeff, a, b))
    return tuple(rows)


def contract(rows, left, right):
    return sum(coefficient * numeric(left[a] * right[b]) for coefficient, a, b in rows)


def four_dressing(s, form, tension, nodes, rim="upper"):
    values = tuple(map(numeric,s))
    samples = tension_samples(values,form,tension,nodes,rim)
    return sum(weight * MP.fprod(MP.gamma(1-x/scale)/MP.gamma(1+x/scale) for x in values)
               for scale, weight in samples)
