"""Central-gauge direct 3F2 at unity, with the W51 normalized-tail recurrence."""

from math import comb

from mpmath.libmp import from_man_exp, to_fixed


TAIL_DEPTH = 22
MAX_CUTOFF = 180_000


def _binomial(power, k):
    if power < 0:
        return (-1)**k * comb(k - power - 1, k)
    return comb(power, k) if k <= power else 0


# T(n) = n sum_j tail[j]/n**j. These integers expand the powers of
# (1 + 1/n) in T(n+1), independent of all kinematics and tensions.
TAIL_PRODUCTS = [
    [tuple(_binomial(1 - j, k + 1 - j - m) for m in range(k + 2 - j))
     for j in range(k)]
    for k in range(TAIL_DEPTH + 1)
]


def _tail_coefficients(ctx, top, bottom, excess):
    ratio = []
    for k in range(TAIL_DEPTH + 2):
        coefficient = top[k] if k < len(top) else 0
        ratio.append(coefficient - sum(bottom[j] * ratio[k-j]
                                       for j in range(1, min(k, 3) + 1)))
    tail = []
    for k, row in enumerate(TAIL_PRODUCTS):
        convolution = 0
        for value, products in zip(tail, row):
            convolution += value * sum(r * b for r, b in zip(ratio, products) if b)
        tail.append((int(k == 0) + convolution) / (excess + k))
    return tail[::-1]


def _multiply(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for j, a in enumerate(left):
        for k, b in enumerate(right):
            result[j+k] += a * b
    return result


def _ratio_bound_start(a, b, c, d, e):
    # |t[k+1]/t[k]| <= (k/(k+1))**2 iff the polynomial below
    # is nonnegative. A shift with nonnegative coefficients proves
    # the comparison for all subsequent k, including beyond our cutoff.
    def norm_poly(z):
        return [z.real**2 + z.imag**2, 2*z.real, 1]

    den = [0] * 4 + _multiply(norm_poly(d), norm_poly(e))
    num = [1, 2, 1]
    for z in (a, b, c):
        num = _multiply(num, norm_poly(z))
    poly = [x-y for x, y in zip(den, num)][:-1]
    if poly[-1] <= 0:
        return MAX_CUTOFF
    n = 1
    while n < MAX_CUTOFF:
        if all(sum(comb(j, k) * poly[j] * n**(j-k) for j in range(k, len(poly)))
               >= 0 for k in range(len(poly))):
            return max(n, 2)
        n *= 2
    return MAX_CUTOFF


def direct_series(ctx, a, b, c, d, e, audit=False):
    """Return a direct sum, term count and an estimated absolute error."""
    excess = d + e - a - b - c
    if excess.real <= 0:
        raise ArithmeticError("Direct cyclic gauge does not converge")
    top = (ctx.one, a+b+c, a*b+a*c+b*c, a*b*c)
    bottom = (ctx.one, 1+d+e, d+e+d*e, d*e)
    tolerance = ctx.mpf("1e-42" if audit else "1e-29")
    multiple = 8 if audit else 2
    cutoff = max(512 if audit else 192, int(multiple * max(map(abs, (a, b, c, d, e)))))
    bound_start = _ratio_bound_start(a, b, c, d, e)
    check_at = bound_start
    tail = previous = None
    bits = ctx.prec + 24
    scale = 1 << bits

    def fixed(z):
        return to_fixed(ctx.mpf(z.real)._mpf_, bits), to_fixed(ctx.mpf(z.imag)._mpf_, bits)

    def value(real, imag, exponent):
        return ctx.make_mpc((from_man_exp(real, exponent), from_man_exp(imag, exponent)))

    (a2r, a2i), (a1r, a1i), (a0r, a0i) = map(fixed, top[1:])
    (b1r, b1i), (b0r, b0i) = map(fixed, (d+e, d*e))
    tr, ti, exponent = scale, 0, 0
    sr = si = 0
    peak_bits = 0
    for n in range(MAX_CUTOFF):
        if n == check_at:
            total = value(sr, si, -bits)
            bound = abs(value(tr, ti, exponent-bits)) * n*n/(n-1)
            if bound <= tolerance * abs(total):
                rounding = ctx.ldexp(ctx.one, peak_bits - bits + 30)
                return total, n, bound + rounding
            check_at = n + max(16, n//8)
        if n == cutoff:
            if tail is None:
                tail = _tail_coefficients(ctx, top, bottom, excess)
            total = value(sr, si, -bits)
            term = value(tr, ti, exponent-bits)
            estimate = total + n*term*ctx.polyval(tail, ctx.one/n)
            if previous is not None:
                drift = abs(estimate - previous)
                if drift <= tolerance * abs(estimate):
                    rounding = ctx.ldexp(ctx.one, peak_bits - bits + 30)
                    return estimate, n, drift + rounding
            previous = estimate
            cutoff *= 2
        if exponent < 0:
            sr += tr >> -exponent
            si += ti >> -exponent
        else:
            sr += tr << exponent
            si += ti << exponent

        # Integer Horner evaluation of the rational term ratio. The term
        # mantissa is rescaled independently of the accumulator so very
        # small intermediate terms can still grow at later indices.
        nr = ((scale*n + a2r)*n + a1r)*n + a0r
        ni = (a2i*n + a1i)*n + a0i
        dr = ((scale*n + b1r)*n + b0r)*(n+1)
        di = (b1i*n + b0i)*(n+1)
        wr = tr*nr - ti*ni
        wi = tr*ni + ti*nr
        denominator = dr*dr + di*di
        tr, ti = (wr*dr + wi*di)//denominator, (wi*dr - wr*di)//denominator
        size = max(abs(tr).bit_length(), abs(ti).bit_length())
        peak_bits = max(peak_bits, size + exponent - bits)
        shift = size - bits
        if shift < -32:
            tr <<= -shift
            ti <<= -shift
            exponent += shift
        elif shift > 32:
            tr >>= shift
            ti >>= shift
            exponent += shift
    raise ArithmeticError(f"Direct 3F2 tail refinement failed, excess={complex(excess)}")


def direct(ctx, v, audit=False):
    a, b, c, d, e = v
    offset, other = e-b-c, d-a-b
    values, errors, terms = [], [], 0
    from . import gamma_ratio

    for shift, prefactor in ((0, a*c), (1, offset*other)):
        j, k, l = offset+shift, -a+shift, 1-d
        m, n = 1-a-b+shift, 1-c-d+shift
        value, count, error = direct_series(ctx, j, k, l, m, n, audit)
        factor = prefactor*gamma_ratio(ctx, (k, m-k, l, n-l), (m, n))
        values.append(factor*value)
        errors.append(abs(factor)*error)
        terms += count
    return values, errors, terms
