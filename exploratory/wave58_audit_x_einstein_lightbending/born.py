"""Ordered Born checks in a superamplitude basis and covariant currents."""
import math
from itertools import product

import numpy as np


EPS = np.array([[0, 1], [-1, 0]])
PAULI = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
ETA = np.array([1, -1, -1, -1, -1])
ORDERS = ((0, 1, 2, 3), (0, 1, 3, 2))
SWAP = [0, 3, 2, 1]
KINDS = ("photon", "fermion", "photon_fermion")
# Each list of pairs picks one term from each of the four Grassmann deltas.
NUMERATOR_PAIRS = {
    "photon": ([(0, 3)] * 4, [(0, 2), (0, 3)] * 2),
    "fermion": ([(0, 3)] * 4, [(0, 2)] * 3 + [(0, 3)]),
    "photon_fermion": ([(0, 3)] * 3 + [(0, 2)], [(0, 2), (0, 3), (1, 2), (1, 3)]),
}


def dot(a, b):
    return (a * ETA[:len(a)]) @ b


def vector(matrix):
    return np.trace(PAULI @ matrix, axis1=1, axis2=2) * ETA[:4] / 2


def momenta(l, r):
    return np.array([vector(np.outer(a, b)) for a, b in zip(l, r)])


def sh(kind, crossed, parity, l, r):
    if parity:
        l, r = r, l
    br = l @ EPS @ l.T
    other = r @ EPS @ r.T
    permutation = SWAP if crossed else range(4)
    coeff = -br[0, 1] * other[0, 1]
    for pairs, cycle in zip(NUMERATOR_PAIRS[kind], ORDERS):
        num = math.prod(br[permutation[i], permutation[j]] for i, j in pairs)
        den = math.prod(br[i, j] for i, j in zip(cycle, cycle[1:] + cycle[:1]))
        coeff *= num / den
    return coeff


def pol(l, r, ref, positive):
    if positive:
        return vector(np.outer(ref, r)) * (-math.sqrt(2) / (ref @ EPS @ l))
    return vector(np.outer(l, ref)) * (-math.sqrt(2) / (r @ EPS @ ref))


def cubic(p, q, a, b):
    return dot(a, b) * (p - q) + 2 * (dot(a, q) * b - dot(b, p) * a)


def gauge(p, e):
    # This also evaluates two external adjoint scalars as fifth polarizations.
    j = [cubic(p[i], p[(i + 1) % 4], e[i], e[(i + 1) % 4]) for i in range(4)]
    ds = [2 * dot(p[i], p[i + 1]) for i in (0, 1)]
    exchange = sum(dot(j[i], j[i + 2]) / ds[i] for i in (0, 1))
    a, b, c, d = e
    quartic = 2 * dot(a, c) * dot(b, d) - dot(a, b) * dot(c, d) - dot(a, d) * dot(b, c)
    return (exchange + quartic) / 2


def fermion_current(l, r, i, j, positive_j):
    return vector(np.outer(l[i], r[j]) if positive_j else np.outer(l[j], r[i]))


def spin_line(l, r, f, anti, positive, *vectors):
    # Odd gamma string on a massless chiral line, evaluated in 4x4 form.
    slash = [np.tensordot(v * ETA[:4], PAULI, axes=1) for v in vectors]
    z = np.zeros((2, 2))
    gamma = [np.block([[z, m], [-EPS @ m.T @ EPS, z]]) for m in slash]
    if positive:
        left, right = np.r_[l[anti] @ EPS, z[0]], np.r_[z[0], EPS @ r[f]]
    else:
        left, right = np.r_[r[anti] @ EPS, z[0]], np.r_[z[0], EPS @ l[f]]
        gamma = [np.block([[z, m.T], [-EPS @ m @ EPS, z]]) for m in slash]
    mat = np.eye(4)
    for insertion in gamma:
        mat = mat @ insertion
    return left @ mat @ right


def gluon_fermion(p, e, l, r, order, positive):
    g, h, f, anti = order
    j = cubic(p[g], p[h], e[g], e[h])
    line = lambda *vs: spin_line(l, r, f, anti, positive, *vs)
    return (line(j) / (2 * dot(p[g], p[h]))
            + line(e[g], p[h] + p[f], e[h]) / (2 * dot(p[h], p[f]))) / 2


def stress_exchange(p, e, l, r, parity):
    # Direct de Donder graviton exchange. Both on-shell currents are traceless.
    f = np.outer(p[0], e[0]) - np.outer(e[0], p[0])
    g = np.outer(p[1], e[1]) - np.outer(e[1], p[1])
    eta = np.diag(ETA[:4])
    photon = f @ eta @ g.T + g @ eta @ f.T
    j = fermion_current(l, r, 3, 2, not parity)
    difference = p[2] - p[3]
    return (j @ eta @ photon @ eta @ difference) / (2 * dot(p[0], p[1]))


def covariant(kind, crossed, parity, l, r, refs, longitudinal=None):
    # Compute the crossed sheets in the relabelled KLT basis, with invariant u.
    if crossed:
        local = SWAP
        l, r, refs = l[local], r[local], refs[local]
        if longitudinal is not None:
            longitudinal = (local.index(longitudinal[0]), longitudinal[1])
    p = momenta(l, r)
    def polarization(i, copy):
        if longitudinal == (i, copy):
            return p[i]
        positive = ((i in (1, 2)) != parity)
        return pol(l[i], r[i], refs[i], positive)
    e = np.array([polarization(i, 0) for i in range(4)])
    if kind == "photon_fermion":
        return stress_exchange(p, e, l, r, parity)
    left = gauge(p, e)
    ax, bx = (polarization(i, 1) for i in (0, 1))
    if kind == "photon":
        ex = np.array([0, 0, 0, 0, 1])
        right = gauge(np.pad(p[list(ORDERS[1])], ((0, 0), (0, 1))),
                      [np.r_[ax, 0], np.r_[bx, 0], ex, ex])
    else:
        right = gluon_fermion(p, [ax, bx], l, r, ORDERS[1], not parity)
    return -(2 * dot(p[0], p[1])) * left * right


def real_spinors(energy, theta, phi):
    u = np.array([math.cos(theta / 2), np.exp(1j * phi) * math.sin(theta / 2)])
    v = np.array([-u[1].conjugate(), u[0]])
    l = math.sqrt(2 * energy) * np.array([[1, 0], [0, 1], u, v])
    return l, l.conjugate() * np.array([-1, -1, 1, 1])[:, None]


def on_shell(l, r3, r4):
    source = -l[2:].T @ np.array([r3, r4])
    den = l[0] @ EPS @ l[1]
    first = np.array([source.T @ EPS @ l[1], l[0] @ EPS @ source]) / den
    return np.vstack((first, r3, r4))


def residues():
    rng = np.random.default_rng(10143)
    errors = {}
    roots = np.exp(2j * np.pi * np.arange(64) / 64)
    for kind, parity in product(KINDS, (False, True)):
        maxima = []
        for _ in range(6):
            l0 = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
            r3, r4 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            l0, r3, r4 = (a.astype(np.clongdouble) for a in (l0, r3, r4))
            samples = []
            for z in roots * 0.02:
                l = l0.copy()
                if kind == "photon_fermion":
                    l[3] = (0.73 + 0.12j) * l[0] + z * l0[3]
                else:
                    l[3] *= z
                r = on_shell(l, r3, r4)
                a, b = l @ EPS @ l.T, -(r @ EPS @ r.T)
                m = sh(kind, True, parity, r if parity else l, l if parity else r)
                if kind == "photon_fermion":
                    # Freeze lower-point amplitudes at the u-channel pole.
                    lp = l[0]
                    rp = r[0] + (0.73 + 0.12j) * r[3]
                    photon3 = ((-r[3] @ EPS @ rp)**4 / b[0, 3]**2)
                    fermion3 = (lp @ EPS @ l[1])**3 * (l[2] @ EPS @ lp) / a[1, 2]**2
                    samples.append(m * a[0, 3] * b[3, 0] / (photon3 * fermion3))
                else:
                    soft = sum(b[3, i] * a[0, i] * a[1, i]
                               / (a[3, i] * a[0, 3] * a[1, 3]) for i in (2,))
                    lower = ((a[0, 1]**4 if kind == "photon" else a[0, 1]**3 * a[0, 2])
                             / a[1, 2]**2)
                    samples.append(m / (soft * lower))
            mean = sum(samples) / len(samples)
            if not maxima:
                sign = 1 if mean.real > 0 else -1
            maxima.append(abs(mean - sign))
        errors[f"{kind}_{int(parity)}"] = float(max(maxima))
    return errors


def check():
    rng = np.random.default_rng(9103)
    refs = rng.normal(size=(2, 4, 2)) + 1j * rng.normal(size=(2, 4, 2))
    rows = {}
    for kind, parity, crossed in product(KINDS, (False, True), (False, True)):
        residuals = dict(klt=0., ward=0., ref=0., cross=0.)
        for n in range(12):
            l, r = real_spinors(0.9 + n / 7, 0.31 + 0.21 * n, 0.7 * n)
            args = (kind, crossed, parity, l, r)
            shval = sh(*args)
            a, b = [covariant(*args, ref) for ref in refs]
            if n == 0:
                ratio = a / shval
                residuals["klt"] = abs(abs(ratio) - 1)
            residuals["klt"] = max(residuals["klt"], abs(a / shval - ratio))
            residuals["ref"] = max(residuals["ref"], abs(a - b) / abs(shval))
            legs = [(i, 0) for i in (range(4) if kind != "photon_fermion" else (0, 1))]
            if kind != "photon_fermion":
                legs += [(0, 1), (1, 1)]
            for i, copy in legs:
                leg = SWAP[i] if crossed else i
                value = covariant(*args, refs[0], longitudinal=(leg, copy))
                residuals["ward"] = max(residuals["ward"], abs(value / shval))
            alternate = sh(kind, not crossed, parity, l[SWAP], r[SWAP])
            if n == 0:
                crossing_sign = 1 if (shval / alternate).real > 0 else -1
            residuals["cross"] = max(residuals["cross"],
                                     abs(shval - crossing_sign * alternate) / abs(shval))
        rows[f"{kind}_{int(parity)}_{int(crossed)}"] = {k: float(v) for k, v in residuals.items()}
    soft = residues()
    return {"born_channels": len(rows), **{key + "_error": max(r[key] for r in rows.values())
                                           for key in ("klt", "ward", "ref", "cross")},
            "soft_error": max(soft.values()), "rows": rows, "residues": soft}
