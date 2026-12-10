"""Auxiliary large-S check using the convergent connection basis.

The noncrossed 3F2 functions have positive large denominators. Their
convergent sums recover the exact open basis. Monodromy reconstructs the
crossed disk functions at high precision. The method is used at real and
shallow complex tension, where the reconstruction is numerically stable.
"""
from klt5_disk import PAIRS, cycle, swap
from regge5b_disk import connection


def convergent(ctx, p, q, f, g, large):
    """Bound the absolute 3F2 series tail by a quadratic comparison series."""
    P, Q, F, G, L = abs(p), abs(q), abs(f), g.real, large.real
    delta = F + 4
    linear = L + 1 - delta - P - Q
    if linear <= 0 or G <= 0:
        raise ArithmeticError("connection tail is outside the bounded sector")
    term, total = ctx.one, ctx.zero
    cutoff = ctx.mpf("1e-61")
    for n in range(512):
        # For every k >= n, the linear inequality gives
        # (k+P)(k+Q) <= (k+L)(k+1-delta). Also n >= delta and n > F.
        # Thus each term ratio is <= (k/(k+1))**2. The omitted
        # tail is <= |term_n|*n**2/(n-1) by integral comparison.
        if n >= delta and linear*n + L*(1-delta) - P*Q >= 0:
            if abs(term)*n**2/(n-1) < cutoff:
                return total
        total += term
        term *= (p+n)*(q+n)*(f+n)/((g+n)*(large+n)*(n+1))
    raise ArithmeticError("connection reference did not converge")


def exact_kernel(ctx, inv, tension):
    """Convergent exact disk columns and sine monodromy coefficients."""
    inv = [[value/tension for value in row] for row in inv]
    sn = ctx.sinpi
    x, y, s, m, n = inv[0][1], inv[2][3], inv[0][2], inv[1][4], inv[3][4]
    h, w = x-y, s-m-n
    v, u = m-s-y, n-s-x
    # Eliminate the auxiliary orderings by moving legs 1, 2 and 0,
    # respectively. With U=A(01234), V=A(10324), D=A(02314),
    # C=A(02134), Q=A(20314), the leg-1 sine equation first gives
    # D = sin(x)/sin(m) U + sin(n-s)/sin(m) C. The leg-2 sine
    # equation eliminates A(01324). The sine and cosine equations for
    # leg 0 then give C and Q below. Sine arguments are in units of pi.
    divisor = sn(s)*sn(w)*sn(m-n+h)
    dc = sn(n-s)/sn(m)
    cu = (sn(m-s+h)*sn(n-x)*sn(m)-sn(s)*sn(x)*sn(n-h))/divisor
    cv = -sn(v)*sn(m)*sn(n-h)/divisor
    qu = -sn(m+h)*sn(n)*sn(u)/divisor
    qv = (sn(x)-sn(m+h)*dc*cv)/sn(m-s+h)

    basis = []
    for seq in PAIRS[0]:
        a, b, c, d, e = (inv[i][j] for i, j in cycle(seq))
        columns = [multiplier*sum(factor*convergent(ctx, *args)
                                  for factor, args in connection(ctx, a, b, c, d, e, k, False))
                   for k, multiplier in enumerate((a*c, (d-a-b)*(e-b-c)))]
        basis.append((seq, columns))
    norm = (tension/ctx.pi)**2
    return basis, (cu, cv, qu, qv), (norm*sn(x)*sn(y), norm*sn(s)*sn(w))


def exact_contract(prepared, left, right):
    basis, (cu, cv, qu, qv), (first, second) = prepared

    def disk_amplitudes(ym):
        return [f*ym(seq) + g*ym(swap(seq)) for seq, (f, g) in basis]

    ul, vl = disk_amplitudes(left)
    ur, vr = disk_amplitudes(right)
    return first*ul*vr + second*(cu*ul+cv*vl)*(qu*ur+qv*vr)
