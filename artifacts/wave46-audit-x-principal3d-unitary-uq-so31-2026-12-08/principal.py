"""Independent GN compression, spectral deformation and tensor operators."""
from functools import cache, reduce
from itertools import combinations
from math import pi, sqrt

import numpy as np

SPIN = {"g": 2, "f": 0.5, "b": -0.5}
NAMES = ("Lx", "Ly", "Lz", "Kx", "Ky", "Kz")
PAIRS = tuple(combinations(range(6), 2))


def adj(matrix):
    return matrix.conj().T


def bracket(left, right):
    return left @ right - right @ left


def norm(matrix):
    """Spectral norm from the smaller Gram matrix."""
    if matrix.shape[0] < matrix.shape[1]:
        matrix = adj(matrix)
    if not np.any(matrix):
        return 0.0
    return float(np.sqrt(np.linalg.eigvalsh(adj(matrix) @ matrix)[-1]))


def coefficient(j, m, rho):
    return (j*j-m*m)*(j*j+rho*rho)/(j*j*(4*j*j-1))


def classical(m, rho, last):
    """last is J-|m|. Derive K+ from [Kz,L+]."""
    basis = [(j, w) for j in abs(m) + np.arange(last+1)
             for w in np.arange(-j, j+1)]
    index = {state: col for col, state in enumerate(basis)}
    lp = np.zeros((len(index), len(index)))
    kz = np.zeros(lp.shape, complex)
    for (j, w), col in index.items():
        kz[col, col] = m*rho*w/(j*(j+1))
        if (j, w+1) in index:
            lp[index[j, w+1], col] = sqrt((j-w)*(j+w+1))
        if (j-1, w) in index:
            a = sqrt((j*j-w*w)*coefficient(j, m, rho))
            kz[index[j-1, w], col] = 1j*a
            kz[col, index[j-1, w]] = -1j*a
    lz = np.diag([w for _, w in basis])
    kp = bracket(kz, lp)
    return np.array(basis), lp, lz, kp, kz


def q_number(x, h):
    return x if h == 0 else np.sinh(h*x)/np.sinh(h)


def regular_ratio(x, h):
    if h == 0:
        return np.ones_like(x)
    z = h*x
    small = np.abs(z) < 1e-4
    return (h/np.sinh(h))*np.where(
        small, 1+z*z/6+z**4/120, np.sinh(z)/np.where(small, 1, z))


@cache
def particle(name, rho, last, p, design):
    m = SPIN[name]
    basis, lp, lz, kp, kz = classical(m, rho, last)
    h = {"A": -pi/p, "B": 0, "circle": 1j*pi/p}[design]
    # Resolve only within fixed compact magnetic weight.
    unitary = np.zeros_like(kz)
    energy = np.zeros(len(basis))
    for w in np.unique(basis[:, 1]):
        ii = np.flatnonzero(basis[:, 1] == w)
        energy[ii], unitary[np.ix_(ii, ii)] = np.linalg.eigh(kz[np.ix_(ii, ii)])
    factors = []
    for sign in (1, -1):
        z = (lz+sign*1j*kz)/2
        a = (basis[:, 1]+sign*1j*energy)/2
        spin = (m+sign*1j*rho-1)/2

        def spectral(values):
            return (unitary*values) @ adj(unitary)

        if h:
            phi = spectral(np.sqrt(regular_ratio(spin-a, h)*regular_ratio(spin+a+1, h)))
            plus, minus = spectral(np.exp(h*a)), spectral(np.exp(-h*a))
        else:
            phi = plus = minus = np.eye(len(basis))
        e = (lp+sign*1j*kp) @ phi / 2
        f = phi @ (lp.T+sign*1j*adj(kp)) / 2
        factors.append(dict(E=e, F=f, Z=z, plus=plus, minus=minus, a=a,
                            q2=spectral(q_number(2*a, h)),
                            cas= f @ e + spectral(q_number(a, h)*q_number(a+1, h))))
    return dict(basis=basis, u=unitary, factors=factors, h=h, name=name, last=last)


def dense_cart(chiral):
    a, b = chiral
    x, y = [(s["E"]+s["F"])/2 for s in (a, b)], [(s["E"]-s["F"])/(2j) for s in (a, b)]
    return (x[0]+x[1], y[0]+y[1], a["Z"]+b["Z"],
            (x[0]-x[1])/1j, (y[0]-y[1])/1j, (a["Z"]-b["Z"])/1j)


def index_ir(part, count):
    j = part["basis"][:, 0]
    return np.flatnonzero(j < j[0]+count)


def tensor(blocks):
    return reduce(np.kron, blocks)


def product_columns(parts, ir):
    dims = [len(part["basis"]) for part in parts]
    choices = np.meshgrid(*(index_ir(part, ir) for part in parts), indexing="ij")
    return np.ravel_multi_index(tuple(i.ravel() for i in choices), dims)


def coproduct_terms(parts):
    eyes = [np.eye(len(part["basis"])) for part in parts]
    output = []
    for s in range(2):
        site = [part["factors"][s] for part in parts]
        output.append({
            gen: [tuple(site[locus][gen] if j == locus else
                        eyes[j] if gen == "Z" else site[j]["minus" if j < locus else "plus"]
                        for j in range(len(parts))) for locus in range(len(parts))]
            for gen in ("E", "F", "Z")
        })
    return output


def combine_terms(chiral):
    a, b = chiral
    # A term carries its scalar on the first factor.
    def add(*weighted):
        return [(v*t[0], *t[1:]) for v, terms in weighted for t in terms]
    x_a, x_b = [add((.5, s["E"]), (.5, s["F"])) for s in (a, b)]
    y_a, y_b = [add((-.5j, s["E"]), (.5j, s["F"])) for s in (a, b)]
    return tuple(add((1, l), (1, r)) for l, r in ((x_a, x_b), (y_a, y_b), (a["Z"], b["Z"]))) + tuple(
        add((-1j, l), (1j, r)) for l, r in ((x_a, x_b), (y_a, y_b), (a["Z"], b["Z"])))


def sum_tensor(terms):
    """Contract the term index before materializing the product columns."""
    shapes = [x.shape for x in terms[0]]
    if len(shapes) == 1:
        return sum(term[0] for term in terms)
    factors = [np.array([t[k].ravel() for t in terms], dtype=complex) for k in range(len(shapes))]
    leading = factors[0]
    for next_factor in factors[1:-1]:
        leading = (leading[:, :, None]*next_factor[:, None, :]).reshape(len(terms), -1)
    combined = leading.T @ factors[-1]
    axes = tuple(range(0, 2*len(shapes), 2)) + tuple(range(1, 2*len(shapes), 2))
    return combined.reshape(tuple(value for pair in shapes for value in pair)).transpose(axes).reshape(
        np.prod([p[0] for p in shapes]), np.prod([p[1] for p in shapes]))


def terms_columns(terms, indices):
    return sum_tensor([[x[:, i] for x, i in zip(term, indices)] for term in terms])


def cartesian_errors(gens, indices):
    values = {}
    for i, j in PAIRS:
        a, b = i % 3, j % 3
        terms = [tuple(x @ y[:, ind] for x, y, ind in zip(left, right, indices))
                 for left in gens[i] for right in gens[j]]
        for right in gens[j]:
            for left in gens[i]:
                item = [y @ x[:, ind] for x, y, ind in zip(left, right, indices)]
                item[0] = -item[0]
                terms.append(item)
        if a != b:
            k = 3-a-b + (3 if i//3 != j//3 else 0)
            sign = (1 if (b-a) % 3 == 1 else -1)*(-1 if i >= 3 else 1)
            terms.extend([(-1j*sign*t[0][:, indices[0]], *(x[:, ind] for x, ind in zip(t[1:], indices[1:])))
                          for t in gens[k]])
        values[NAMES[i]+NAMES[j]] = norm(sum_tensor(terms))
    return values


def hermiticity(gens, indices):
    terms = [[tuple(adj(x) for x in term) for term in g] for g in gens[3:]]
    return max(norm(terms_columns(g, indices)-terms_columns(t, indices))
               for g, t in zip(gens[3:], terms))


def chiral_relations(a, b):
    """Six intra-factor and nine cross-factor relations."""
    residual = {}
    for name, s in zip("AB", (a, b)):
        z, e, f = (s[i] for i in ("Z", "E", "F"))
        residual.update({name+"ZE": bracket(z, e)-e, name+"ZF": bracket(z, f)+f,
                         name+"EF": bracket(e, f)-s["q2"]})
    for i in ("E", "F", "Z"):
        for j in ("E", "F", "Z"):
            residual["A"+i+"B"+j] = bracket(a[i], b[j])
    return residual
