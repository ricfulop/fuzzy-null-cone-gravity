"""S3-Beta22 all-spin bounds and constructive equal-helicity inner interval."""
from fractions import Fraction as Q
from math import comb, ceil, floor, pi, sqrt

import numpy as np
from flint import arb

from one_loop import ball
from ircore import jacobi_iter, mass_nodes

PI_LOW = Q(3141592653589793, 10**15)
PI_HIGH = Q(3141592653589794, 10**15)
X = Q(62710)
MASS_EDGES = [Q(1), Q(9, 8), Q(5, 4), Q(3, 2), Q(2), Q(3), Q(4),
              Q(8), Q(16), Q(32), Q(128), X]
Q_UP = Q(1, 4)
DIGITS = 10**10
BETA_CHOICES = tuple(range(1, 33))
SPINS_INNER = tuple(range(0, 13, 2))


def endpoint(value):
    m, e = value.man_exp()
    return Q(int(m)) * Q(2)**int(e)


def upper(value):
    return Q(ceil(endpoint(value.upper()) * DIGITS), DIGITS)


def lower(value):
    return Q(floor(endpoint(value.lower()) * DIGITS), DIGITS)


def box(lo, hi):
    return ball((lo+hi)/2) + arb(0, ball((hi-lo)/2))


def grid(factor):
    base, _ = mass_nodes(factor)
    ratio = base[-1] / base[-2]
    nodes = np.r_[base, base[-1] * ratio**np.arange(1, 9*factor//4+1)]
    edges = np.r_[nodes[0], np.sqrt(nodes[1:]*nodes[:-1]), nodes[-1]]
    return list(zip(map(Q, nodes), map(Q, np.diff(edges))))


def spin_envelope(q_a, x_lo, x_hi, panels=256):
    """Uniform constants for a_J on a mass interval. Last cell has x_hi=None."""
    inv_x = box(Q(0) if x_hi is None else 1/x_hi, 1/x_lo)
    width = ball(Q_UP-q_a)
    lh_sq = [arb(0), arb(0)]
    norm1_opp = arb(0)
    for k in range(panels):
        t = box(Q(k,panels), Q(k+1,panels))
        q = ball(q_a) + width*t
        w = 30*(t*(1-t))**2/width
        wp = 60*t*(1-t)*(1-2*t)/width**2
        wpp = 60*(1-6*t+6*t*t)/width**3
        den = 1-q*inv_x

        fe, fep, fepp = w, wp, wpp
        fo = w/den**5
        fop = wp/den**5 + 5*inv_x*w/den**6
        fopp = wpp/den**5 + 10*inv_x*wp/den**6 + 30*inv_x**2*w/den**7
        leh = (q*den*fepp + (1-2*q*inv_x)*fep)/2
        loh = (q*den*fopp + (1-2*q*inv_x)*fop)/2 - 8*inv_x*fo/den
        lh_sq[0] += abs(leh)**2 * width/panels
        lh_sq[1] += abs(loh)**2 * width/panels
        norm1_opp += fo * width/panels

    norm1 = [Q(1), upper(norm1_opp)]
    constants = [upper(2*val.upper().sqrt()) for val in lh_sq]
    m1, c = sum(norm1), sum(constants)
    coefficient, beta = min(((beta+1)**2*m1 + c/beta, beta) for beta in BETA_CHOICES)
    return {"L1_x2_hi": list(map(str, norm1)), "C_sqrt_x_hi": list(map(str, constants)),
            "beta": beta, "support_prefactor": str(coefficient)}


def intervals(q_a):
    edges = [*MASS_EDGES, None]
    return [(lo, hi, spin_envelope(q_a, lo, hi)) for lo,hi in zip(edges, edges[1:])]


def raw_upper(cells, nodes=None):
    """Upper for either sign, in units 1/lambda. Endpoint reconstruction halves L1."""
    total = Q(0)
    for lo,hi,cell in cells:
        k = Q(cell["support_prefactor"]) / PI_LOW
        if nodes is None:
            mass_factor = (1/lo**3 - (0 if hi is None else 1/hi**3))/3
        else:
            mass_factor = sum(dx/x**4 for x,dx in nodes
                              if lo <= x and (hi is None or x < hi))
        total += k * mass_factor
    return Q(ceil(total * DIGITS), DIGITS)


def equal_coefficients(j, q_a):
    """Exact coefficients of the normalized smeared equal row in powers of 1/x."""
    width = Q_UP-q_a
    for k in range(j+1):
        moment = sum(comb(k,m)*q_a**(k-m)*width**m*Q(60,(m+3)*(m+4)*(m+5))
                     for m in range(k+1))
        yield k+2, (-1)**k*comb(j,k)*comb(j+k,k)*moment


def raw_witness(q_a, nodes=None):
    """Two fixed rational feasible densities/weights in units 1/lambda."""
    neg = pos = Q(0)
    terms = []
    if nodes is None:
        pairs = [(Q(32+i,32), Q(33+i,32)) for i in range(32)]
    else:
        pairs = [(x, dx) for x, dx in nodes if x <= 2]
    for first, second in pairs:
        for j in SPINS_INNER:
            coefs = list(equal_coefficients(j, q_a))
            if nodes is None:
                measure = sum(c*(first**(1-k)-second**(1-k))/(k-1) for k,c in coefs)
                cap = 2*(2*j+1)/(PI_HIGH*second**3)
            else:
                measure = sum(c/first**k for k,c in coefs)
                cap = 2*(2*j+1)*second/(PI_HIGH*first**3)
            contribution = measure*cap
            neg += min(0, contribution)
            pos += max(0, contribution)
            if contribution:
                terms.append((first, second, j, cap, 1 if contribution > 0 else -1))
    return neg, pos, terms


def numerical_support(q_a, nodes, split_beta=64, order=96):
    """Gauss quadrature/recurrence cross-check only. No certification uses it."""
    t, weights = np.polynomial.legendre.leggauss(order)
    t, weights = (t+1)/2, weights/2
    q = float(q_a) + float(Q_UP-q_a)*t
    weight = weights * 30*t*t*(1-t)**2
    total = np.zeros(2)
    for x_q,dx_q in nodes:
        x, dx = float(x_q), float(dx_q)
        cutoff = ceil(split_beta*sqrt(x))
        z = 1-2*q/x
        eq = (np.dot(v,weight)/x**2 for j,v in jacobi_iter(cutoff,0,0,z) if j%2 == 0)
        opp = (np.dot(v,weight/(x*(x-q))) for j,v in jacobi_iter(cutoff-4,0,8,z))
        cap0 = 2*dx/(pi*x**3)
        for j,a in enumerate(eq):
            total += cap0*(4*j+1)*np.array([min(0,a),max(0,a)])
        for n,a in enumerate(opp):
            total += cap0*(2*n+9)*np.array([min(0,a),max(0,a)])
    return list(map(float,total))
