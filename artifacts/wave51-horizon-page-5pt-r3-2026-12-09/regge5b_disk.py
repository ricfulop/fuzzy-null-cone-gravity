"""Regge residue expansion of the MSS disk functions in two open orderings.

The exact identities are the Gauss connection at y=1 in the Euler integral
for the MSS 3F2(1), followed by one Euler transformation. They resolve the
two local pole families, without subtracting the exponentially large terms
of the central-gauge series. The crossed orderings are asymptotic uses of
the analytically continued connection, and can retain a finite-width error.
"""
from klt5_disk import PAIRS, cycle, swap


def gamma_ratio(ctx, num, den):
    return ctx.exp(sum(map(ctx.loggamma, num)) - sum(map(ctx.loggamma, den)))


def family(ctx, p, q, f, g, large, order, precise):
    """Confluent 1F1 and daughters of 3F2(p,q,f;g,large;1).

    Replace the exact moment ratio (p)_n(q)_n/(large)_n by (pq/large)^n
    times the Taylor coefficients of its normalized finite product.
    Inverses of p and q scale as 1/s1 and 1/s2, and 1/large scales as 1/s.
    """
    # The log of the normalized finite product has coefficient H_m(n)*c_m,
    # where H_m(n)=sum_{j=0}^{n-1} j**m. Exponentiate by the coefficient
    # recurrence of exp(log_product), retaining every term through order.
    c = [None] + [(-1)**(m + 1) * (p**-m + q**-m - large**-m) / m
                  for m in range(1, order + 1)]
    convert = ctx.mpc if precise else complex
    c = [None] + [convert(value) for value in c[1:]]
    term = convert(1)
    z, f, g = convert(p * q / large), convert(f), convert(g)
    powers = [0] * (order + 1)
    totals = [convert(0)] * (order + 1)
    for n in range(256):
        log_product = [None] + [powers[m] * c[m] for m in range(1, order + 1)]
        coeffs = [1]
        for k in range(1, order + 1):
            coeffs.append(sum(j * log_product[j] * coeffs[k - j]
                              for j in range(1, k + 1)) / k)
        for k, value in enumerate(coeffs):
            totals[k] += term * value
        if n > 12 and max(abs(term * v) for v in coeffs) < 1e-31:
            return totals
        term *= z * (f + n) / ((g + n) * (n + 1))
        for m in range(1, order + 1):
            powers[m] += n**m
    raise ArithmeticError("confluent series did not converge")


def connection(ctx, a, b, c, d, e, shift, crossed):
    """Gamma prefactor and 3F2 tuple for each local solution."""
    j = e - b - c
    i = d - a - b
    if crossed:
        # The crossed orderings require a different MSS parameter permutation.
        # Now (A,B,C;D,E)=(j+k,1-d,-a+k;1-a-b+k,1-c-d+k).
        h = i - j
        q = 1 + a - c - d
        big = 1 - a - i
        large = 1 - c - d + shift + h
        one = (1-d, 1-h-q, 1-i-shift, 1-h, big)
        two = (1-a-b-j, q+h, i+shift, 1+h, large)
        factor1 = (ctx.pi / ctx.sinpi(b)) * gamma_ratio(
            ctx, (-a+shift, 1-d, h), (1-a-b-j, i+shift, big))
        factor2 = gamma_ratio(ctx, (-a+shift, 1-b, -c+shift, -h, q+h),
                             (j+shift, q, large))
        return (factor1, one), (factor2, two)

    h = a - c
    # Starting from the MSS 3F2, exchange the two beta variables to use
    # (A,B,C;D,E)=(-a+k,1-d,j+k;1-c-d+k,1-a-b+k).
    # Connect 2F1(A,B;D;y) at x=1-y, then integrate both branches.
    # Euler-transform 2F1(A,E-C;1-h;x) in the first branch.
    # The resulting tuples below precede their respective Gamma prefactors.
    one = (1-d, e, 1+c-shift, 1-h, 1+c+j)
    two = (1+h-d, 1-e, -c+shift, 1+h, 1-b-c+shift)
    factor1 = gamma_ratio(ctx, (-a+shift, 1-b, 1-d, h, c+j+d),
                         (1+h-d, 1+c+j, i+shift))
    factor2 = gamma_ratio(ctx, (1-b, -c+shift, -h, 1-e),
                         (1-h-e, 1-b-c+shift))
    return (factor1, one), (factor2, two)


def split(ctx, a, b, c, d, e, shift, order, crossed, precise):
    (f, one), (g, two) = connection(ctx, a, b, c, d, e, shift, crossed)
    return [f*x + g*y for x, y in zip(family(ctx, *one, order, precise),
                                      family(ctx, *two, order, precise))]


def disk(ctx, v, order, crossed, precise):
    a, b, c, d, e = v
    i, j = d - a - b, e - b - c
    return ([a*c*x for x in split(ctx, a, b, c, d, e, 0, order, crossed, precise)],
            [i*j*x for x in split(ctx, a, b, c, d, e, 1, order, crossed, precise)])


def kernel(ctx, inv, tension, order, precise):
    """Evaluate both KLT terms directly in their original four orderings."""
    return [
        ([(seq, disk(ctx, [inv[a][b] / tension for a, b in cycle(seq)],
                     order, crossed, precise)) for seq in (lo, ro)],
         (tension / ctx.pi)**2 * ctx.sinpi(inv[lo[0]][lo[1]] / tension)
         * ctx.sinpi(inv[lo[2]][lo[3]] / tension))
        for crossed, (lo, ro) in enumerate(PAIRS)
    ]


def contract(prepared, left, right):
    """Resolve all products by total daughter order."""
    def open_series(ym, data):
        seq, coeffs = data
        a, b = ym(seq), ym(swap(seq))
        return [f*a + g*b for f, g in zip(*coeffs)]

    total = []
    for (lo, ro), weight in prepared:
        a, b = open_series(left, lo), open_series(right, ro)
        terms = [weight*sum(a[j]*b[k-j] for j in range(k+1)) for k in range(len(a))]
        total.append(terms)
    return [sum(values) for values in zip(*total)]
