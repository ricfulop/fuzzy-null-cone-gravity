"""Independent dimensionless reconstruction. All Mandelstam variables are in M_UV²."""

import math
from functools import lru_cache

import mpmath as mp
import numpy as np
from scipy import special as sf

from algebra import RHO

DELTA = 1e-12
SUPPORT = {"b": ("1", "2"), "c": ("0.85", "2.5")}


def bounds(kind, cast=float):
    return tuple(map(cast, SUPPORT[kind]))


@lru_cache
def hybrid_norm():
    with mp.workdps(90):
        l, h = bounds("c", mp.mpf)
        return mp.quad(lambda v: (v-l)*(h-v)/((v-1)**2+mp.mpf(".04")), [l, 1, h])


def density(v, kind):
    l, h = bounds(kind, mp.mpf)
    env = (v-l)*(h-v)
    if kind == "b":
        return 6*env
    return env*(mp.mpf(".7")/(hybrid_norm()*((v-1)**2+mp.mpf(".04")))
                + mp.mpf(".3")/((h-l)**3/6))


def density_np(v, kind):
    l, h = bounds(kind)
    env = (v-l)*(h-v)
    if kind == "b":
        return 6*env
    return env*(.7/(float(hybrid_norm())*((v-1)**2+.04))+.3/((h-l)**3/6))


def levels(s, kind, cast=float):
    l, h = bounds(kind, cast)
    return [(n, s/n) for n in range(max(1, int(s/h)), int(s/l)+1) if l < s/n < h]


def residue(n, theta, other=None):
    # Residue in the scale variable v before the Jacobian v/n.
    if other is None:
        other = 1-theta
    r = theta*other
    for k in range(1, n):
        r = r*((k-n*theta)/(k+1))**2
    return r*n**3


def gamma_ratio(args):
    value = mp.mpf(1)
    for x in args:
        value *= mp.gamma(1-x)*mp.rgamma(1+x)
    return value


def pv_mp(s, z, kind):
    """Adaptive principal value after subtracting simple scale poles analytically."""
    l, h = bounds(kind, mp.mpf)
    theta = (1-z)/2
    active = [(v, density(v, kind)*residue(n, theta)*v/n)
              for n, v in levels(s, kind, mp.mpf)]
    cut_points = sorted([l, h] + [v for v, _ in active])

    def integrand(v):
        # The tiny removed intervals affect only the smooth, pole-subtracted integrand.
        if any(abs(v-pole) < mp.mpf("1e-32") for pole, _ in active):
            return mp.mpf(0)
        return (density(v, kind)*gamma_ratio((s/v, -s*theta/v, -s*(1-theta)/v))
                - sum(a/(v-pole) for pole, a in active))

    real = mp.quad(integrand, cut_points)
    real += sum(a*mp.log((h-pole)/(pole-l)) for pole, a in active)
    return mp.mpc(real, mp.pi*sum(a for _, a in active))


@lru_cache
def gauss(n):
    return sf.roots_legendre(n)


def form_vector(s, theta, kind, n_gl=192, original_rule=False, other=None):
    """Vectorized pole-subtracted quadrature, with scale nodes independent of angle nodes."""
    l, h = bounds(kind)
    if other is None:
        other = 1-theta
    active = levels(s, kind)
    poles = np.array([v for _, v in active])
    residues = np.array([density_np(v, kind)*residue(n, theta, other)*v/n for n, v in active])
    if original_rule and active:
        residues /= np.array([n for n, _ in active])[:, None]
    edges = sorted([l, h, *poles])
    count = max(24, n_gl//max(1, min(4, len(edges)-1))) if original_rule else n_gl
    nodes, weights = gauss(count)
    real = np.zeros_like(theta)
    for a, b in zip(edges[:-1], edges[1:]):
        if b-a < 1e-14:
            continue
        v = ((b+a)+(b-a)*nodes[:, None])/2
        x = s/v
        t, u = theta*x, other*x
        ratio_log = (sf.gammaln(t)+sf.gammaln(1+t)+sf.gammaln(u)+sf.gammaln(1+u)
                     -sf.gammaln(x)-sf.gammaln(1+x))
        gamma = np.sin(np.pi*t)*np.sin(np.pi*u)*np.exp(ratio_log)/(np.pi*np.sin(np.pi*x))
        f = density_np(v, kind)*gamma
        for (n, pole), c in zip(active, residues):
            if original_rule:
                f -= c/pole*n/(n-x)
            else:
                f -= c/(v-pole)
        real += (b-a)/2 * (weights @ f)
    for (n, pole), c in zip(active, residues):
        real += c*(np.log((h-pole)/(pole-l)) + ((h-l)/pole if original_rule else 0))
    imag = np.pi*residues.sum(axis=0) if active else np.zeros_like(theta)
    return real + 1j*imag


def threshold(x, a):
    """Boundary value of the once-subtracted elementary Stieltjes transform."""
    x = np.asarray(x)
    r = x/a
    out = np.zeros(x.shape, complex)
    small = abs(r) <= .001
    y = r[small]
    out[small] = sum(float(sf.beta(k+1, 1.5))*y**k for k in range(7))/a
    neg = (r < -.001)
    y = -r[neg]
    out[neg] = (2*(np.sqrt(1+1/y)*np.arcsinh(np.sqrt(y))-1))/(a*y)
    low = (r > .001) & (r <= 1)
    y = r[low]
    q = np.sqrt((1-y)/y)
    out[low] = 2*(1-q*np.arctan2(1, q))/(a*y)
    high = r > 1
    y = r[high]
    q = np.sqrt(1-1/y)
    # 1-q = 1 / (y(1+q)), avoiding cancellation in the log.
    out[high] = (2-q*np.log(y*(1+q)**2)+1j*np.pi*q)/(a*y)
    return out


def kernels(x, delta):
    a = 4*delta
    x = np.asarray(x)
    uv = np.zeros(x.shape, complex)
    small = abs(x) < .001
    uv[small] = sum(float(sf.beta(k+2, 1.5))*x[small]**k for k in range(7))
    uv[~small] = (threshold(x[~small], 1)-2/3)/x[~small]
    box = (threshold(x, a)-threshold(-1., a))/(1+x)
    return uv, box


def pairs(k):
    x, y, z = k
    return x*y+x*z+y*z


def amplitudes(s, theta, kind, delta=DELTA, rho=RHO, points=192, tree_only=False, other=None, original_rule=False):
    if other is None:
        other = 1-theta
    t, u = -s*theta, -s*other
    d = (s-delta)*(t-delta)*(u-delta)
    v = form_vector(s, theta, kind, points, original_rule=original_rule, other=other)
    base = rho*v/d
    if tree_only:
        return {"hh": s**4*base}
    uv_s, box_s = kernels(s, delta)
    uv_t, box_t = kernels(t, delta)
    uv_u, box_u = kernels(u, delta)
    grav = base + rho**2/4*v*pairs((box_s, box_t, box_u))
    matter = rho*(75/8)*pairs((uv_s, uv_t, uv_u))
    symmetric = (s*s+t*t+u*u)/2
    photons = symmetric*grav + matter
    out = {"hh": s**4*grav, "hh_opp": u**4*grav, "gg": s*s*photons,
           "gg_opp": u*u*photons, "hg1": -s**3*u*grav,
           "hg3": -u**3*s*grav, "hh_gg_opp": -u**3*t*grav,
           "gg_flip": np.zeros_like(t), "hh_gg": np.zeros_like(t)}
    if kind == "c":
        out["gg_flip"] = symmetric*matter/5
        out["hg1"] += 4*rho*s*s*(-u)*uv_s*uv_t/(4/15)**2
        out["hg3"] += 4*rho*u*u*s*uv_u*uv_t/(4/15)**2
    return out


@lru_cache
def angular(s, delta, count):
    # Integrate both hemispheres on a logarithmic distance from the nearest endpoint.
    nodes, weights = gauss(count)
    scale = delta/s
    top = np.log1p(.5/scale)
    y = (nodes+1)*top/2
    x = scale*np.expm1(y)
    dx = weights*top/2*scale*np.exp(y)
    return x, np.concatenate((dx, dx))


def projections(s, kind, spins, delta=DELTA, count=144, points=192, tree_only=False, original_rule=False):
    x, weights = angular(s, delta, count)
    theta = np.concatenate((x, 1-x))
    other = np.concatenate((1-x, x))
    z = other-theta
    amps = amplitudes(s, theta, kind, delta, points=points, tree_only=tree_only, other=other, original_rule=original_rule)
    helicities = {"hh": (0, 0), "gg": (0, 0), "gg_flip": (0, 0), "hh_gg": (0, 0),
                 "hh_opp": (4, 4), "gg_opp": (2, 2), "hh_gg_opp": (4, 2),
                 "hg1": (1, 1), "hg3": (3, 3)}
    result = {}
    for j in spins:
        wave = {}
        for key, amplitude in amps.items():
            m, n = helicities[key]
            if j < m:
                continue
            norm = 32*np.pi if m == 0 else 16*np.pi
            coeff = math.sqrt(math.factorial(j+m)*math.factorial(j-m) /
                              (math.factorial(j+n)*math.factorial(j-n)))
            angular_poly = coeff*other**((m+n)/2)*theta**((m-n)/2)*sf.eval_jacobi(j-m, m-n, m+n, z)
            wave[key] = np.dot(weights*angular_poly, amplitude)/norm
        result[j] = wave
    return result
