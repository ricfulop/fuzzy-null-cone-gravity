"""GN finite compression in the audit conventions (Wave 46 principal.py)."""

from functools import cached_property
from math import pi

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import quad
from scipy.special import loggamma

SPIN = {"g": 2, "f": 0.5}
PROFILES = ("sharp", "friedrichs", "tukey", "fejer")


def adj(matrix):
    return matrix.conj().T


def comm(left, right):
    return left @ right - right @ left


def norm(matrix):
    if matrix.shape[0] < matrix.shape[1]:
        matrix = adj(matrix)
    return float(np.sqrt(max(0, np.linalg.eigvalsh(adj(matrix) @ matrix)[-1])))


def ratio(z, h):
    x = z * h
    small = abs(x) < 1e-4
    return (h / np.sinh(h)) * np.where(
        small, 1 + x*x/6 + x**4/120, np.sinh(x)/np.where(small, 1, x)
    )


def coefficient(j, s):
    return (j*j-s*s)*(j*j+1)/(j*j*(4*j*j-1))


def contact(depth, profile):
    """Weight each retained inter-shell link. Fejer is a Cesaro mixture of cuts."""
    x = np.clip((depth - np.arange(1, depth)) / 3, 0, 1)
    if profile == "sharp":
        return np.ones_like(x)
    if profile == "tukey":
        return (1 - np.cos(pi*x))/2
    if profile == "fejer":
        # Uniform mixture with equal weight on depths N, N-1 and N-2.
        return x
    y = x.clip(1e-15, 1-1e-15)
    return np.exp(-1/y) / (np.exp(-1/y) + np.exp(-1/(1-y)))


class Particle:
    def __init__(self, name, depth, area, profile):
        self.s = s = SPIN[name]
        self.depth = depth
        self.h = 0 if area is None else -pi/(area/4+2)
        self.basis = np.array([(j, w) for j in s+np.arange(depth)
                               for w in np.arange(-j, j+1)])
        j, w = self.basis.T
        self.j, self.w = j, np.asarray(2*w, int)
        self.weights = {a: np.flatnonzero(self.w == a) for a in np.unique(self.w)}
        index = {tuple(state): i for i, state in enumerate(self.basis)}
        self.lp = lp = np.zeros((len(j), len(j)))
        self.kz = kz = np.diag(s*w/(j*(j+1))).astype(complex)
        links = contact(depth, profile)
        for col, (spin, weight) in enumerate(self.basis):
            up = index.get((spin, weight+1))
            if up is not None:
                lp[up, col] = np.sqrt((spin-weight)*(spin+weight+1))
            down = index.get((spin-1, weight))
            if down is not None:
                a = np.sqrt((spin*spin-weight*weight)*coefficient(spin, s))
                kz[down, col] = 1j*a*links[int(spin-s)-1]
                kz[col, down] = -kz[down, col]
        self.kp = comm(kz, lp)

    @cached_property
    def eig(self):
        return {w: np.linalg.eigh(self.kz[np.ix_(i, i)]) for w, i in self.weights.items()}

    def chiral(self, sign):
        h = self.h
        e0 = (self.lp+sign*1j*self.kp)/2
        f0 = (self.lp.T+sign*1j*adj(self.kp))/2
        e, f, a = {}, {}, {}
        for w, idx in self.weights.items():
            values, u = self.eig[w]
            a[w] = (w/2 + sign*1j*values)/2
            spin = (self.s+sign*1j-1)/2
            phi = np.sqrt(ratio(spin-a[w], h)*ratio(spin+a[w]+1, h)) if h else 1
            if w+2 in self.weights:
                dst = self.weights[w+2]
                v = self.eig[w+2][1]
                e[w] = (adj(v) @ e0[np.ix_(dst, idx)] @ u)*phi
                # F maps the neighboring weight back to w.
                f[w+2] = np.asarray(phi)[..., None] * (adj(u) @ f0[np.ix_(idx, dst)] @ v)
        return a, e, f

    @cached_property
    def factors(self):
        return tuple(self.chiral(sign) for sign in (1, -1))

    def compact_matrix(self, sector, direction):
        blocks = self.factors[sector][direction]
        matrix = np.zeros_like(self.kz)
        for w, b in blocks.items():
            dst = w+2 if direction == 1 else w-2
            ii = np.ix_(self.weights[dst], self.weights[w])
            matrix[ii] = self.eig[dst][1] @ b @ adj(self.eig[w][1])
        return matrix


def algebra(part):
    ea, fa, eb, fb = (part.compact_matrix(s, d) for s, d in ((0, 1), (0, 2), (1, 1), (1, 2)))
    cross = comm(ea, fb)
    kx = ((ea+fa)-(eb+fb))/(2j)
    ky = ((ea-fa)-(eb-fb))/(-2)
    defect = comm(kx, ky)+1j*np.diag(part.w/2)
    j = part.j
    seed = j == part.s
    inside = j <= part.s+part.depth-4
    edge = ~inside

    def block_norm(operator, rows, cols):
        value = 0.0
        for indices in part.weights.values():
            rr, cc = indices[rows[indices]], indices[cols[indices]]
            if len(rr) and len(cc):
                value = max(value, norm(operator[np.ix_(rr, cc)]))
        return value

    all_rows = np.ones(len(j), dtype=bool)

    def summary(operator):
        return {
            "fixed_input": block_norm(operator, all_rows, seed),
            "interior_inputs": block_norm(operator, all_rows, inside),
            "edge_outputs": block_norm(operator, edge, all_rows),
            "interior_outputs": block_norm(operator, inside, all_rows),
            "edge_from_interior": block_norm(operator, edge, inside),
            "full": block_norm(operator, all_rows, all_rows),
        }

    jtop = j[-1]
    classical = 1j*(2*jtop+3)*coefficient(jtop+1, part.s)*np.diag(
        (j == jtop)*part.w/2
    )
    return {
        "cross": summary(cross), "boost": summary(defect),
        "cross_top_diagonal": abs(cross[-1, -1]).item(),
        "edge_identity_residual": float(np.max(abs(defect-classical))),
    }


def jacobi(name, depth, profile):
    s = SPIN[name]
    j = s + np.arange(depth, dtype=float)
    diagonal = s*s/(j*(j+1))
    off = np.sqrt((j[1:]**2-s*s)*coefficient(j[1:], s))*contact(depth, profile)
    return diagonal, off


def density(name, energy):
    """Fourier pushforward of the normalized lowest-type highest-weight vector."""
    s = SPIN[name]
    a, b = s+0.5, 0.5
    log_beta = loggamma(2*a)+loggamma(2*b)-loggamma(2*(a+b))
    amplitude = loggamma(a-0.5j*(energy+1)) + loggamma(b+0.5j*(energy-1))
    return float(np.exp(2*(amplitude-loggamma(a+b-1j)).real-log_beta)/(4*pi))


Z = (0.5j, 1j, 2j, 1+1j, -1+1j)


def spectral_reference(name):
    def integrate(function):
        integral = quad(lambda e: density(name, e)*function(e), -60, 60,
                        epsabs=2e-12, epsrel=2e-12, complex_func=True)[0]
        return integral

    moments = [integrate(lambda e: e**k).real for k in range(5)]
    energies, vectors = eigh_tridiagonal(*jacobi(name, 8, "sharp"))
    discrete_moments = [float(np.dot(vectors[0]**2, energies**k)) for k in range(5)]
    return [integrate(lambda e: 1/(e-z)) for z in Z], max(
        abs(x-y) for x,y in zip(moments, discrete_moments)
    )


def spectral(name, depth, profile, reference):
    nodes, vecs = eigh_tridiagonal(*jacobi(name, depth, profile))
    weights = vecs[0]**2
    error = max(abs(np.dot(weights, 1/(nodes-z))-target)
                for z, target in zip(Z, reference))
    return float(error)
