"""Independent oscillator coefficients, thermal sums and circle-radius scan."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, log10, pi
import json

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import expn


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


def high_precision():
    mp.mp.dps = 130
    def bump(u):
        den = (u-1)*(mp.mpf("2.5")-u)
        return mp.exp(-1/den) if den > 0 else mp.mpf(0)
    panels = list(map(mp.mpf, ["1","1.25","1.75","2.25","2.5"]))
    raw = [mp.quadts(lambda u: bump(u)*u**k, panels) for k in range(4)]
    moments = [mp.nstr(v/raw[0],125) for v in raw]
    coeff, opening = tower(1203)
    levels = coeff[1:]
    def theta(j,z):
        return mp.jtheta(j,0,mp.exp(1j*mp.pi*z))
    def z4(z):
        return oscillator(z, theta, product_eta)*(abs(theta(3,2*z))**2+abs(theta(2,2*z))**2)**6/z.imag
    def z10(z):
        return oscillator(z, theta, product_eta)/z.imag**4
    residuals = {}
    for name, fn in (("Z10",z10), ("Z4",z4)):
        errors = [[],[]]
        for x,y in ((".23",".71"),(".41","1.13"),("-.31","1.57")):
            z = mp.mpc(x,y)
            ref = fn(z)
            for err, other in zip(errors,[-1/z,z+1]):
                err.append(float(abs(fn(other)/ref-1)))
        residuals[name] = list(map(max,errors))
    rows = []
    for label in ["0.08","0.05"]:
        t = mp.mpf(label)
        for end in (400,500,550,600):
            weights = [mp.mpf(d)*mp.exp(-2*mp.pi*t*k) for k,d in enumerate(levels[:2*end+1])]
            peak = max(map(abs,weights))
            net = mp.fsum(weights)
            detuned = mp.fsum(v * mp.exp(-4*mp.pi*t*mp.mpf(".001")*mp.sqrt(mp.mpf(k)/2))
                              if k%2 else v for k,v in enumerate(weights))
            rows.append(dict(tau2=float(t), n=end, net=mp.nstr(net,35),
                             cancellation_dex=float(mp.log10(peak/abs(net))),
                             log_tail=float(mp.log10(abs(weights[-1]))),
                             detuned_log=float(mp.log10(abs(detuned)))))
    square = [d*d for d in opening[1:1202]]
    return dict(dps=mp.mp.dps, normalization=mp.nstr(raw[0],125), moments=moments,
                log_moment=mp.nstr(mp.quadts(lambda u: bump(u)*u**2*mp.log(u), panels)/raw[0],125),
                levels=len(levels), first_coefficients=coeff[:8],
                flips=sum(a*b<0 for a,b in zip(levels,levels[1:])),
                jacobi_residual=0, modular_residuals=residuals, schwinger=rows,
                symmetric_min=min(square), symmetric_sign_flips=0)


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


def circle_shell(radius, cutoff, other):
    out = Counter()
    for m,w in product(range(-int(1+6*radius),int(2+6*radius)),
                       range(-int(1+6/radius),int(2+6/radius))):
        l,r = (m/radius+w*radius)**2/4,(m/radius-w*radius)**2/4
        for (i,j),coeff in other.items():
            if i-j+4*m*w == 0:
                energy = round((i+j)/4+l+r,13)
                if energy <= cutoff:
                    out[energy] += coeff
    return {e:c for e,c in out.items() if c}


def theta_double(j,z):
    p = 1j*pi*z
    if j == 2:
        return 2*sum(np.exp(p*(n+.5)**2) for n in range(9))
    sign = 1 if j == 3 else -1
    return 1+2*sum(sign**n*np.exp(p*n*n) for n in range(1,10))


def eta_double(z):
    return np.exp(1j*pi*z/12)*np.prod([1-np.exp(2j*pi*z*n) for n in range(1,13)])


def integrals():
    osc_and_five = compact_coefficients(5)
    six = compact_coefficients(6)
    a0, half = six[0,0], six[2,2]
    scale = Fraction(-129,a0)
    rescaled = half*scale

    def integrand(x,y,R):
        z = complex(x,y)
        r = theta_double(3,2*z)
        s = theta_double(2,2*z)
        lattice = sum(np.exp(-pi*y*((m/R)**2+(w*R)**2)+2j*pi*x*m*w)
                      for m in range(-int(8*R+1),int(8*R+2))
                      for w in range(-int(8/R+1),int(8/R+2)))
        return (oscillator(z,theta_double,eta_double)*(abs(r)**2+abs(s)**2)**5*lattice).real/y**3

    def curved(R):
        return 2*quad(lambda x: quad(lambda y: integrand(x,y,R),np.sqrt(1-x*x),1,
                                     epsabs=3e-9)[0],0,0.5,epsabs=3e-9)[0]

    def spectral(R,start):
        shells = circle_shell(R,12,osc_and_five)
        assert all(e >= 0 for e in shells)
        return sum(c*expn(3,2*pi*start*e)/start**2 for e,c in shells.items())

    # A second coordinate order and direct x averaging through y=2.25.
    def numeric_base():
        def row(y):
            edge = np.sqrt(max(0,1-y*y))
            return quad(lambda x: integrand(x,y,1),edge,0.5,epsabs=2e-8)[0]
        return 2*(quad(row,np.sqrt(3)/2,1,epsabs=2e-8)[0]+quad(row,1,2.25,epsabs=2e-8)[0])+spectral(1,2.25)

    radii = np.geomspace(0.5,4,25)
    radii = sorted(set([float(x) for x in radii] + [1.0]))
    scan = []
    for R in radii:
        value = curved(R)+spectral(R,1)
        scan.append(dict(radius=R, c4=value, kk_over_species=1/R,
                         first_compact_tower_over_species=min(R,1/R),
                         log_uv_over_obs=log10(abs(value)*3.1514389203983866*(3.989027e16)**4/(2*(2*pi)**4*2.51e-47))))
    return dict(a0_base=a0,a_half_base=half,rescaling=str(scale),rescaled_half=str(rescaled),
                coefficient_gcd_at_low_levels=gcd(*(a for a in six.values())),
                integral_x_first=next(row["c4"] for row in scan if row["radius"]==1),
                integral_y_first=numeric_base(), radius_scan=scan,
                assumptions="one circle varies, five at the enhanced radius, M_string = Lambda_sp")


if __name__ == "__main__":
    print(json.dumps({"spectral":high_precision(),"compact":integrals()},allow_nan=False))
