"""Explicit presentation of the G05 cover (Clemens-Raby, 1908.01913 / 1908.01110).

Homogeneous coordinates
  P1:            u0, v0                 weights (1, 0, 0)
  P(1,1,1,2):    n, m1, m2 (weight 1), s (weight 2)   weights (0, 1, 0) / (0, 2, 0)
  fibre P2-bundle P(O + L^2 + L^3):  w (0,0,1), x (4,2,1), y (6,3,1)
with L = -K_B3 = O(2,1).  B2 = {Q = s^2 - R(n,m1,m2) = 0}, a degree-2 del Pezzo.
W4 = {P = 0}, P = -w y^2 + x^3 + a5 w x y + a4 z w x^2 + a3 z^2 w^2 y
                 + a2 z^3 w^2 x + a0 z^5 w^3,      a5+a4+a3+a2+a0 = 0.
The second section is tau = [w:x:y] = [1 : z^2 : z^3].

beta3 = C_{u,v} x beta2:  (u0,v0,n,m1,m2,s) -> (v0,u0,n,-m1,-m2,-s).
"""
import sympy as sp

u0, v0, n, m1, m2, s = sp.symbols("u0 v0 n m1 m2 s")
w, x, y = sp.symbols("w x y")
BASE = (u0, v0, n, m1, m2, s)
FIBRE = (w, x, y)
COORDS = BASE + FIBRE

# torus weights (C*_P1, C*_P1112, C*_fibre)
WEIGHTS = {
    u0: (1, 0, 0), v0: (1, 0, 0),
    n: (0, 1, 0), m1: (0, 1, 0), m2: (0, 1, 0), s: (0, 2, 0),
    w: (0, 0, 1), x: (4, 2, 1), y: (6, 3, 1),
}
DEG_Q = (0, 4, 0)
DEG_P = (12, 6, 3)

SIGMA = {u0: v0, v0: u0, n: n, m1: -m1, m2: -m2, s: -s}


def skew_basis():
    """5 sections of L = O(2,1) that change sign under the polynomial lift of beta3."""
    return [u0 * v0 * m1, u0 * v0 * m2, (u0**2 + v0**2) * m1,
            (u0**2 + v0**2) * m2, (u0**2 - v0**2) * n]


def inv_basis():
    """4 sections of L that are invariant under the polynomial lift of beta3."""
    return [u0 * v0 * n, (u0**2 + v0**2) * n, (u0**2 - v0**2) * m1,
            (u0**2 - v0**2) * m2]


def apply_sigma(expr):
    return sp.expand(expr.xreplace(SIGMA))


def quartic_R(alpha=2, beta=3, gamma=1, delta=1, eps=1, phi=-1, eta=2):
    """Quartic even in n with the two invariant bitangents {m1=0}, {m2=0}
    of 1908.01110 Lemma iii: R|_{m1=0} and R|_{m2=0} are perfect squares."""
    sq = n**2 + alpha * m1**2 + beta * m2**2 + gamma * m1 * m2
    return sp.expand(sq**2 + m1 * m2 * (delta * n**2 + eps * m1**2 + phi * m2**2
                                        + eta * m1 * m2))


def comb(coeffs, basis):
    return sp.expand(sum(sp.Integer(c) * b for c, b in zip(coeffs, basis)))


# Two explicit members.  Coefficients are fixed small integers (no RNG), in
# the skew basis order of skew_basis().
MEMBERS = {
    # generic member of the G05 family
    "generic": {
        "z": (1, 2, -1, 1, 1),
        "a5": (3, -1, 1, 2, -2),
        "a4": (-2, 1, 3, -1, 1),
        "a3": (1, 3, -2, 1, 2),
        "a2": (2, -2, 1, 3, -1),
        "R": dict(alpha=2, beta=3, gamma=1, delta=1, eps=1, phi=-1, eta=2),
    },
    # specialisation of 1908.01110 Sec. 5: a5 = -(l1 u0 v0 m1 + l2 (u0^2+v0^2) m2)
    # and z = k5 a5 + k4 a4 + k3 a3 + k2 a2
    "paper_special": {
        "a5": (-2, 0, 0, -3, 0),
        "a4": (1, -1, 2, 1, 1),
        "a3": (-1, 2, 1, -2, 3),
        "a2": (2, 1, -1, 1, -2),
        "kappa": (1, 1, -1, 2),
        "R": dict(alpha=1, beta=2, gamma=1, delta=2, eps=1, phi=1, eta=-1),
    },
}


def member(name):
    spec = MEMBERS[name]
    B = skew_basis()
    a5 = comb(spec["a5"], B)
    a4 = comb(spec["a4"], B)
    a3 = comb(spec["a3"], B)
    a2 = comb(spec["a2"], B)
    if "z" in spec:
        z = comb(spec["z"], B)
    else:
        k5, k4, k3, k2 = spec["kappa"]
        z = sp.expand(k5 * a5 + k4 * a4 + k3 * a3 + k2 * a2)
    a0 = sp.expand(-(a5 + a4 + a3 + a2))
    R = quartic_R(**spec["R"])
    return {"z": z, "a5": a5, "a4": a4, "a3": a3, "a2": a2, "a0": a0, "R": R}


def tate_P(z, a5, a4, a3, a2, a0):
    return sp.expand(-w * y**2 + x**3 + a5 * w * x * y + a4 * z * w * x**2
                     + a3 * z**2 * w**2 * y + a2 * z**3 * w**2 * x
                     + a0 * z**5 * w**3)


def generic_skew_symbols():
    """Fully generic skew data: z and a5..a2 with independent symbolic
    coefficients in the 5-dim skew space; a0 fixed by the section condition."""
    B = skew_basis()
    names = ["z", "a5", "a4", "a3", "a2"]
    out = {}
    syms = []
    for nm in names:
        cs = sp.symbols(nm + "_c0:5")
        syms.extend(cs)
        out[nm] = sp.expand(sum(c * b for c, b in zip(cs, B)))
    out["a0"] = sp.expand(-(out["a5"] + out["a4"] + out["a3"] + out["a2"]))
    return out, syms


def phi0_images():
    """(x, y, w) -> (x, -y, w) composed with the base polynomial lift."""
    img = dict(SIGMA)
    img.update({w: w, x: x, y: -y})
    return img


def phi1_images(a5, a3, z):
    """(x, y, w) -> (x, y - a5 x - a3 z^2 w, w) composed with the base lift
    (a5, a3, z evaluated at the source point)."""
    img = dict(SIGMA)
    img.update({w: w, x: x, y: sp.expand(y - a5 * x - a3 * z**2 * w)})
    return img


def pull_back(expr, images):
    """Pull-back of a polynomial under a map given by images of coordinates."""
    return sp.expand(expr.xreplace(images))
