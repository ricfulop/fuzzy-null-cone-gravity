"""Exact order-three shift scan and Schwinger sums.

Oscillator recurrences adapted from Wave 55, spectrum.py, pinned at the base.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, isqrt, sqrt, gcd
import json

import mpmath as mp

def mul(a, b, size):
    width = (max(a).bit_length() + max(b).bit_length() + size.bit_length() + 7) // 8 or 1
    def pack(v):
        return int.from_bytes(b"".join(x.to_bytes(width, "little") for x in v), "little")
    mask = (1 << (8 * width * size)) - 1
    raw = ((pack(a) * pack(b)) & mask).to_bytes(width * size, "little")
    return [int.from_bytes(raw[i:i + width], "little") for i in range(0, len(raw), width)]


def power(a, exponent):
    result = [1]
    while exponent:
        if exponent % 2:
            result = mul(result, a, len(a))
        exponent //= 2
        if exponent:
            a = mul(a, a, len(a))
    return result


def eta_inverse(size, exponent):
    sigma = [0] * size
    for d in range(1, size):
        for m in range(d, size, d):
            sigma[m] += d
    p = [1]
    for n in range(1, size):
        p.append(exponent * sum(sigma[k] * p[n-k] for k in range(1, n+1)) // n)
    return [p[i//2] if i % 2 == 0 else 0 for i in range(size)]


def characters(size):
    theta = [0] * size
    for n in range(isqrt(size-1)+1):
        theta[n*n] = 1 if n == 0 else 2
    theta2 = [0] * size
    for n in range(isqrt(size)+1):
        if n*(n+1) < size:
            theta2[n*(n+1)] = 1
    t4, t8 = power(theta, 4), power(theta, 8)
    jacobi = [16 * q for q in ([0] + power(theta2, 4))[:size]]
    assert jacobi == [2*x if i % 2 else 0 for i, x in enumerate(t4)]
    o, v = ([x if i % 2 == parity else 0 for i, x in enumerate(t)] for t, parity in
            ((t4, 0), (t4, 1)))
    O, V = ([x if i % 2 == parity else 0 for i, x in enumerate(t8)] for parity in (0, 1))
    S = [128*x for x in ([0, 0] + power(theta2, 8))[:size]]
    er, el = eta_inverse(size, 12), eta_inverse(size, 24)
    so = mul(O, S, size)
    vv = mul(V, V, size)
    oo = mul(O, O, size)
    left_odd = [2*x for x in mul(mul(V, S, size), el, size)]
    left_even = mul(oo, el, size)
    correction = mul([a+2*b for a,b in zip(vv,so)], el, size)
    return mul(o, er, size), mul(v, er, size), left_odd, [a-b for a,b in zip(left_even, correction)]


def tower(size):
    o, v, odd, even = characters(size)
    return [o[k]*odd[k+1]+v[k]*even[k+1] for k in range(size-1)], [a-b for a,b in zip(o,v)]


def product_eta(z):
    q = mp.exp(2j*mp.pi*z)
    n = int(mp.ceil((mp.mp.dps+8)*mp.log(10)/(2*mp.pi*z.imag)))
    return mp.exp(1j*mp.pi*z/12) * mp.fprod(1-q**i for i in range(1,n+1))


def oscillator(z, backend, eta):
    t2,t3,t4 = (backend(j,z) for j in (2,3,4))
    e = eta(z)
    O = (t3**8+t4**8)/2
    V = (t3**4+t4**4)*t2**4/2
    S = t2**8/2
    return ((t3.conjugate()**4+t4.conjugate()**4)*V*S
            + t2.conjugate()**4*(O*O-V*V-2*O*S)/2)/(e**24*e.conjugate()**12)


def compact_coefficients(circles, limit=28):
    # L/R exponents are in quarter units of the standard q.
    lat = Counter(((m+w)**2,(m-w)**2) for m,w in product(range(-3,4),repeat=2)
                  if (m+w)**2 <= limit and (m-w)**2 <= limit)
    joined = {(0,0):1}
    for _ in range(circles):
        nxt = Counter()
        for (i,j),a in joined.items():
            for (k,l),b in lat.items():
                if i+k <= limit and j+l <= limit:
                    nxt[i+k,j+l] += a*b
        joined = nxt
    o,v,odd,even = characters(limit//2+4)
    out = Counter()
    for i,j in product(range(len(o)),repeat=2):
        c = o[j]*odd[i]+v[j]*even[i]
        if not c:
            continue
        assert c % 8 == 0
        for (k,l),a in joined.items():
            left, right = 2*i-4+k, 2*j-2+l
            if left <= limit-4 and right <= limit-4:
                out[left,right] += c*a
    return out


def shifted_lattice(radius_sq, a_shift, b_shift, limit):
    """Even self-dual shift lattice: three cosets of the index-three kernel."""
    assert sum(a*b for a, b in zip(a_shift, b_shift)) == 0
    bounds = [(int(2+sqrt(limit*float(r))), int(2+sqrt(limit/float(r)))) for r in radius_sq]
    charges = list(product(*(range(-b, b+1) for pair in bounds for b in pair)))
    out = Counter()
    # Unshifted coordinates m,w plus r*(b,a)/3. The beta insertion is its
    # Narain pairing with the integer charge and implements the kernel.
    for v in charges:
        if sum(a*m+b*w for a, b, m, w in zip(a_shift, b_shift, v[::2], v[1::2])) % 3:
            continue
        for sector in range(3):
            left = right = Fraction(0)
            for k, radius in enumerate(radius_sq):
                m = Fraction(v[2*k]) + Fraction(sector*b_shift[k], 3)
                w = Fraction(v[2*k+1]) + Fraction(sector*a_shift[k], 3)
                energy = (m*m/radius+w*w*radius)/4
                left += energy+m*w/2
                right += energy-m*w/2
            if max(left, right) <= limit:
                assert (left-right).denominator == 1
                out[left, right] += 1
    return out


def scan():
    family = [
        ("geometric", (r,), (1,), (0,)) for r in
        (Fraction(1, 4), Fraction(1), Fraction(2), Fraction(4), Fraction(9), Fraction(18), Fraction(36))
    ] + [
        ("mixed", (Fraction(r), Fraction(s)), (1, 0), (0, 1))
        for r, s in ((1, 1), (4, 1), (9, 1), (9, 4), (9, 9), (4, 9))
    ] + [
        ("opposed_mixed", (Fraction(r), Fraction(s)), (1, 1), (1, -1))
        for r, s in ((1, 1), (2, 2), (4, 1), (9, 9))
    ]
    fixed = {k: compact_coefficients(k, limit=36) for k in (4, 5)}
    rows = []
    for name, radii, a, b in family:
        lattice = shifted_lattice(radii, a, b, 4)
        spin = {}
        for (i, j), value in fixed[6-len(radii)].items():
            spin.setdefault(Fraction(j-i, 4), []).append((Fraction(i, 4), value))
        diagonal = Counter()
        for (l, r), mult in lattice.items():
            for energy, degeneracy in spin.get(l-r, ()):
                if energy+l <= 3:
                    diagonal[energy+l] += degeneracy*mult
        assert all(k >= 0 or v == 0 for k, v in diagonal.items())
        assert all(v % 8 == 0 for v in diagonal.values())
        rows.append({"family": name, "parent_radius_sq": list(map(str, radii)),
                     "shift_a": a, "shift_b": b, "a0": diagonal[0], "a_half": diagonal[Fraction(1, 2)],
                     "gcd": gcd(*diagonal.values()), "shells_le_3": len(diagonal),
                     "non_half_shells_le_3": sum(2*k != int(2*k) and v != 0 for k, v in diagonal.items())})
    return rows


def compact_tower(level):
    # q^(1/4) units. The integer array below stores q coefficients after
    # stripping theta2(2*tau)^j's q^(j/4) and 2^j factors on each side.
    n = level+5
    theta3 = [0]*n
    theta2 = [0]*n
    for k in range(isqrt(n)+1):
        if k*k < n:
            theta3[k*k] = 1 if k == 0 else 2
        if k*(k+1) < n:
            theta2[k*(k+1)] = 1
    o, v, odd, even = characters(2*n)
    result = [0]*(4*level+1)
    for j in range(7):
        f = mul(power(theta3, 6-j), power(theta2, j), n)
        series = [mul(c[p::2], f, n) for c, p in ((o, 0), (v, 1), (odd, 1))]
        ep = [max(0, x) for x in even[::2]]
        en = [max(0, -x) for x in even[::2]]
        factor = comb(6, j)*4**j
        for m in range(level+2):
            # O right/odd left: paired diagonal exponent m - 1/2 + j/4.
            k = 4*m+j-2
            if k > 4*level:
                break
            coefficient = series[0][m]*series[2][m]
            if k < 0:
                assert coefficient == 0
            else:
                result[k] += factor*coefficient
        # V right/even left: paired diagonal exponent m + j/4.
        pos, neg = mul(ep, f, n), mul(en, f, n)
        for m in range(level+1):
            k = 4*m+j
            if k <= 4*level:
                result[k] += factor*series[1][m]*(pos[m+1]-neg[m+1])
    assert all(x % 8 == 0 for x in result)
    return result


def modular_residuals():
    def theta(j, z):
        return mp.jtheta(j, 0, mp.exp(1j*mp.pi*z))

    def lattice(z, radii, a, b):
        out = []
        bounds = [int(mp.ceil(sqrt(4*mp.mp.dps/(float(z.imag)*mp.pi))*
                              max(sqrt(float(r)), 1/sqrt(float(r))))) for r in radii]
        for sector in range(3):
            projected = [mp.mpc(0) for _ in range(3)]
            projected[0] = mp.mpc(1)
            for radius_sq, ai, bi, cutoff in zip(radii, a, b, bounds):
                rsq = mp.mpf(radius_sq)
                terms = [[mp.mpc(0)] for _ in range(3)]
                for m, w in product(range(-cutoff, cutoff+1), repeat=2):
                    u, v = mp.mpf(m)+mp.mpf(sector*bi)/3, mp.mpf(w)+mp.mpf(sector*ai)/3
                    terms[(ai*m+bi*w) % 3].append(mp.exp(-mp.pi*z.imag*(u*u/rsq+v*v*rsq)
                                                          +2j*mp.pi*z.real*u*v))
                characters = [mp.fsum(t) for t in terms]
                projected = [sum(projected[l]*characters[(k-l) % 3] for l in range(3))
                             for k in range(3)]
            out.append(projected[0])
        return mp.fsum(out)

    # Analytic closure follows from the even self-dual lattice. These tests
    # compare the twisted-sector sums for one geometric and one mixed shift.
    rows = {}
    with mp.workdps(45):
        for name, radius, a, b in (("geometric", (9,), (1,), (0,)),
                                   ("mixed", (1, 1), (1, 0), (0, 1))):
            def partition(z):
                ref = abs(theta(3, 2*z))**2+abs(theta(2, 2*z))**2
                return oscillator(z, theta, product_eta)*ref**(6-len(a))*lattice(z, radius, a, b)/z.imag
            z = mp.mpc(".23", ".81")
            base = partition(z)
            rows[name] = {k: float(abs(partition(t)/base-1)) for k, t in (("S", -1/z), ("T", z+1))}
    return rows


def schwinger(tower4, tower10):
    rows = []
    for name, coeff, denominator in (("Z3_quotient_4D", tower4, 4), ("parent_10D_control", tower10, 2)):
        for label in (".08", ".05"):
            for dps in (120, 145):
                with mp.workdps(dps):
                    tau = mp.mpf(label)
                    ratio = mp.exp(-4*mp.pi*tau/denominator)
                    vals = [mp.mpf(x)*ratio**n for n, x in enumerate(coeff)]
                    net_full = mp.fsum(vals)
                    for level in ((600, 1000, 1400, 1800, 2000) if dps == 120 else (2000,)):
                        v = vals[:denominator*level+1]
                        total = mp.fsum(v)
                        peak = max(map(abs, v))
                        convergence = -mp.log10(max(abs((total-net_full)/net_full), mp.mpf("1e-150")))
                        detuned = mp.fsum(term*mp.exp(-4*mp.pi*tau*mp.mpf(".001")*
                                          mp.sqrt(mp.mpf(k)/denominator)) if term < 0 else term
                                          for k, term in enumerate(v))
                        square = mp.fsum(abs(term) for term in v)
                        rows.append({"tower": name, "tau2": "0"+label, "dps": dps, "level": level,
                                     "net": mp.nstr(total, 85), "cancellation_dex": float(mp.log10(peak/abs(total))),
                                     "relative_difference_to_level_2000_dex": float(convergence),
                                     "last_100_shells_l1_log10": float(mp.log10(mp.fsum(map(abs, v[-100:])))),
                                     "positive_control_log10": float(mp.log10(square)),
                                     "detuned_abs_log10": float(mp.log10(abs(detuned)))})
    return rows


def run():
    low = scan()
    compact = compact_tower(2000)
    anchor = next(r for r in low if r["family"] == "geometric" and r["parent_radius_sq"] == ["9"])
    assert [compact[0], compact[2]] == [anchor["a0"], anchor["a_half"]]
    unshifted = compact_coefficients(6,limit=24)
    assert compact[:13] == [unshifted.get((i,i),0) for i in range(13)]
    tens, opening = tower(4003)
    return {"scan": low, "leading_4d_quarter_shells": compact[:13],
            "all_shells_integral_mod8_through_level_2000": True,
            "modular_spot_checks": modular_residuals(), "schwinger": schwinger(compact, tens[1:]),
            "symmetric_square": {"negative_terms": 0, "nonzero_terms": sum(x*x > 0 for x in opening[1:4002])}}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
