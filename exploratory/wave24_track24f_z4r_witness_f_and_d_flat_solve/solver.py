"""Numerical Laurent search and an exact Krawczyk inclusion verifier."""
from collections import defaultdict
from fractions import Fraction as Q
from math import pi, prod, sqrt

import numpy as np
from scipy.optimize import least_squares
from sympy import Matrix

from model import dot, read
from algebra import coefficient_draw


def chart(model):
    weights = model.verify_witness_moment()
    gauge_columns = Matrix(weights).T.rref()[1]
    assert len(gauge_columns) == 11
    active_quotient = [j for j in range(len(weights)) if j not in gauge_columns]
    nominal = read("design_gate.json")["search"]["nominal_fi"]
    kappa = nominal["c"] / (192*pi*pi*nominal["eta"]**2)
    c = model.witness["Dflat"]["norms_squared"]
    reference = [Q(round(sqrt(kappa * float(Q(c[n]))) * 10**8), 10**8)
                 for n in model.names]
    return list(gauge_columns), active_quotient, reference


def system(model, polys, draw, nmoduli, quotient, reference, laurent):
    """Exact coefficients in Q(i), indexed by exponent vectors."""
    count = len(quotient) + nmoduli
    out = []
    scale = []
    for name in model.kept_f:
        first = polys[name][0][1] if laurent else (0,) * len(reference)
        row = defaultdict(lambda: (Q(0), Q(0)))
        for i, p, sign in polys[name]:
            diff = tuple(a-b for a, b in zip(p, first))
            factor = sign * prod(v**e for v, e in zip(reference, diff)) / 8
            exponents = [diff[k] for k in quotient] + [0]*nmoduli
            for j in range(nmoduli+1):
                if j:
                    exponents[len(quotient)+j-1] = 1
                key = tuple(exponents)
                r, im = row[key]
                nr, ni = draw[i][j]
                row[key] = (r + factor * nr, im + factor * ni)
                if j:
                    exponents[len(quotient)+j-1] = 0
        assert all(len(p) == count for p in row)
        # Fixed rational row scale supports numerical conditioning with no change of roots.
        weight = max((abs(a)+abs(b) for a, b in row.values()), default=Q(1))
        assert weight > 0
        scale.append(weight)
        out.append({p: (a/weight, b/weight) for p, (a, b) in row.items() if a or b})
    return out, scale


class Evaluation:
    def __init__(self, polynomials, nonzero):
        self.nonzero = nonzero
        sparse = [(i, p, complex(*c)) for i, row in enumerate(polynomials) for p, c in row.items()]
        self.e = np.asarray([p for _, p, _ in sparse], dtype=int)
        self.a = np.asarray([c for _, _, c in sparse])
        self.left = np.zeros((len(polynomials), len(sparse)))
        self.left[[i for i, _, _ in sparse], np.arange(len(sparse))] = 1
        self.ediff = self.e[:, None, :] - np.eye(self.e.shape[1], dtype=int)[None, :, :]
        self.ediff[:, :nonzero, :nonzero] = self.e[:, None, :nonzero]
        self.ediff[self.e == 0] = 0

    def value_and_jac(self, zlog):
        z = zlog.copy()
        z[:self.nonzero] = np.exp(z[:self.nonzero])
        vals = self.a * np.prod(z**self.e, axis=1)
        jac = self.a[:, None] * self.e * np.prod(z**self.ediff, axis=2)
        return self.left @ vals, self.left @ jac

    def evaluate(self, w):
        n = len(w)//2
        return self.value_and_jac(w[:n]+1j*w[n:])

    def val(self, w):
        f, _ = self.evaluate(w)
        return np.r_[f.real, f.imag]

    def jac(self, w):
        _, j = self.evaluate(w)
        return np.block([[j.real, -j.imag], [j.imag, j.real]])


def numeric_search(model, polys, seed, nmoduli):
    gate = read("design_gate.json")["search"]
    fixed, quotient, reference = chart(model)
    draw = coefficient_draw(seed, len(read("inputs/truncation.json")["rows"]), nmoduli)
    rows, _ = system(model, polys, draw, nmoduli, quotient, reference, laurent=True)
    eq = Evaluation(rows, len(quotient))
    rnd = np.random.default_rng(seed + 9901)
    dof = len(quotient) + nmoduli
    lower = np.array([-7]*len(quotient) + [-1.999]*nmoduli
                     + [-20]*len(quotient) + [-1.999]*nmoduli)
    upper = np.array([7]*len(quotient) + [1.999]*nmoduli
                     + [20]*len(quotient) + [1.999]*nmoduli)
    candidates = []
    charges = np.asarray(model.verify_witness_moment(), dtype=float).T
    independent = Matrix(model.verify_witness_moment()).rref()[1]
    charges = charges[list(independent)]
    nominal = gate["nominal_fi"]
    kappa = nominal["c"] / (192*pi*pi*nominal["eta"]**2)
    norm2 = model.witness["Dflat"]["norms_squared"]
    raw = np.array([sqrt(kappa*float(Q(norm2[n]))) for n in model.names])
    ref = np.asarray(reference, dtype=float)
    correction = np.linalg.solve(charges[:, fixed].T, np.log(ref[fixed]/raw[fixed]))
    log_witness = np.log(raw/ref) + charges.T @ correction
    for start in range(gate["starts_per_draw"]):
        ini = np.zeros(2*dof)
        ini[:len(quotient)] = log_witness[quotient]
        if start:
            ini[:len(quotient)] = rnd.uniform(-0.8, 0.8, len(quotient))
            ini[dof:dof+len(quotient)] = rnd.uniform(-pi, pi, len(quotient))
            ini[len(quotient):dof] = rnd.uniform(-0.7, 0.7, nmoduli)
            ini[dof+len(quotient):] = rnd.uniform(-0.7, 0.7, nmoduli)
        fit = least_squares(eq.val, ini, jac=eq.jac, bounds=(lower, upper),
                            max_nfev=gate["max_nfev"], ftol=1e-12, gtol=1e-12, xtol=1e-12)
        res = float(np.max(np.abs(eq.val(fit.x))))
        q = fit.x[:dof]+1j*fit.x[dof:]
        q[:len(quotient)] = np.exp(q[:len(quotient)])
        candidates.append({"start": start, "residual": res, "steps": int(fit.nfev),
                           "z": [[v.real, v.imag] for v in q]})
    return candidates


def cmul(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def csum(terms):
    r = im = Q(0)
    for ar, ai in terms:
        r += ar
        im += ai
    return (r, im)


def cpow(z, n):
    v = (Q(1), Q(0))
    if n < 0:
        norm = z[0]**2+z[1]**2
        z = (z[0]/norm, -z[1]/norm)
        n = -n
    for _ in range(n):
        v = cmul(v, z)
    return v


def cprod(terms):
    out = (Q(1), Q(0))
    for v in terms:
        out = cmul(out, v)
    return out


def cnorm(a):
    return abs(a[0])+abs(a[1])


def deriv(row, j):
    return {p[:j]+(p[j]-1,)+p[j+1:]: (a*p[j], b*p[j])
            for p, (a, b) in row.items() if p[j]}


def exact_eval(row, center):
    return csum(cprod([c, *(cpow(v, n) for v, n in zip(center, p) if n)])
                for p, c in row.items())


def bound_on_box(row, center, varying, radius):
    """Rational upper bound on sup |p|_1 over complex |z-c|_1 <= radius."""
    bounds = []
    for z, v in zip(center, varying, strict=True):
        r = radius if v else 0
        hi = cnorm(z) + r
        lo = max(abs(z[0]), abs(z[1])) - r
        # |1/z|_1 <= 2 / max(|Re z|, |Im z|), via modulus.
        bounds.append((hi, Q(2)/lo if lo > 0 else None))
    return sum(cnorm(c) * prod((hi**e if e >= 0 else inv**(-e))
                               for e, (hi, inv) in zip(p, bounds, strict=True))
               for p, c in row.items())


def inclusion(rows, center, free, preconditioner, r):
    """Compute rigorous ||C F(c)|| and ||I-C J(B)|| in the complex 1-norm per slot."""
    varying = [j in free for j in range(len(center))]
    jrows = [[deriv(row, j) for j in free] for row in rows]
    f = [exact_eval(row, center) for row in rows]
    jac = [[exact_eval(d, center) for d in row] for row in jrows]
    variation = [[r*sum(bound_on_box(deriv(d, k), center, varying, r) for k in free)
                  for d in row] for row in jrows]
    move = max(cnorm(csum(cmul(a, b) for a, b in zip(row, f))) for row in preconditioner)
    row_bounds = []
    for i, row in enumerate(preconditioner):
        row_bounds.append(sum(
            cnorm(csum([((Q(1), Q(0)) if i == j else (Q(0), Q(0))),
                        *(cmul((-a[0], -a[1]), jac[k][j]) for k, a in enumerate(row))]))
            + sum(cnorm(a)*variation[k][j] for k, a in enumerate(row))
            for j in range(len(free))))
    contraction = max(row_bounds)
    return move, contraction, move + r * contraction < r


def certify(rows, candidate, quotient_count):
    from scipy.linalg import qr

    point = np.array([complex(*z) for z in candidate["z"]])
    nrow = len(rows)
    values = point.copy()
    values[:quotient_count] = np.log(values[:quotient_count])
    _, jac = Evaluation(rows, quotient_count).value_and_jac(values)
    jac[:, :quotient_count] /= point[:quotient_count]
    free = list(map(int, qr(jac, pivoting=True, mode="economic")[2][:nrow]))
    if len(free) != nrow:
        return None
    try:
        pre = np.linalg.inv(jac[:, free])
    except np.linalg.LinAlgError:
        return None
    center = [(Q(round(v.real * 10**13), 10**13), Q(round(v.imag * 10**13), 10**13))
              for v in point]
    c = [[(Q(str(round(v.real, 12))), Q(str(round(v.imag, 12)))) for v in row] for row in pre]
    for radius in (Q(1, 10**9), Q(1, 10**8), Q(1, 10**7), Q(1, 10**6)):
        if any(max(abs(a), abs(b)) <= radius for a, b in center[:quotient_count]):
            return None
        if any(max(abs(a), abs(b)) + radius >= 2 for a, b in center[quotient_count:]):
            return None
        move, contraction, ok = inclusion(rows, center, free, c, radius)
        if ok:
            return {"free": free, "center": [[str(a), str(b)] for a, b in center],
                    "C": [[[str(a), str(b)] for a, b in row] for row in c],
                    "radius": str(radius), "shift_float": float(move), "q_float": float(contraction)}
    return None


def ward_check(model, polys):
    for names in (("y1", "y3", "y5"), ("y2", "y4", "y6")):
        result = defaultdict(int)
        for name in names:
            j = model.names.index(name)
            for i, exponents, sign in polys[name]:
                powers = list(exponents)
                powers[j] += 1
                result[i, tuple(powers)] += sign
        assert not any(result.values())


def abelian_and_orbit(model):
    import sympy as sp

    weights = model.verify_witness_moment()
    pab = [model.pab[n] for n in model.names]
    rank_u1 = sp.Matrix(pab).rank()
    assert rank_u1 == 8 and dot(model.trace, model.y) == 0
    assert all(dot(p, model.y) == 0 for p in pab)
    assert all(model.fields[n]["rep"][:2] == ["1", "1"] for n in model.names)
    factors = model.spectrum["roots"]
    root_counts = {k: sum(all(dot(map(Q, model.witness[s]["cartan_lift"]), map(Q, root)) % 1 == 0
                             for s in ("parity", "odd"))
                          for root in roots) for k, roots in factors.items()}
    assert sum(root_counts.values()) == 12
    orbit = sp.Matrix(weights).rank() + root_counts["SU3h"]
    assert orbit == 13
    flips = [root for root in factors["SLOT5"] if
             dot(map(Q, model.witness["parity"]["cartan_lift"]), map(Q, root)) % 1 == 0
             and dot(map(Q, model.witness["odd"]["cartan_lift"]), map(Q, root)) % 1 == Q(1,2)]
    assert len(flips) == 2
    return {"r0": len(model.r0), "r2": len(model.r2), "root_counts": root_counts,
            "centralizer_dim": 16+sum(root_counts.values()), "aligned_cartan_rank": orbit-2,
            "orbit": orbit, "stabilizer_dim": 16+sum(root_counts.values())-orbit,
            "u1_rank": rank_u1, "ward_reductions": len(flips), "f_equations": len(model.kept_f),
            "v1_dimension": len(model.r0)-orbit, "v2_dimension": len(model.r0)-orbit+6}


def d_representative(model, center, quotient, reference):
    """Numerical minimizer. Exact existence follows from the positive FI witness."""
    from scipy.optimize import root

    w = Matrix(model.verify_witness_moment()).T
    columns = w.T.rref()[1]
    charges = np.array(w[list(columns), :], float)
    k = read("design_gate.json")["search"]["nominal_fi"]
    xi = k["c"] / (192*pi*pi*k["eta"]**2)
    fi = xi * np.asarray([float(model.trace[j]) for j in columns])
    point = np.asarray([complex(float(a), float(b)) for a, b in center])
    x = np.asarray(list(map(float, reference)), complex)
    x[quotient] *= point[:len(quotient)]
    n2 = np.abs(x)**2

    def evaluate(t):
        scaled = n2 * np.exp(np.clip(charges.T @ t, -300, 300))
        return charges @ scaled + fi, (charges * scaled) @ charges.T

    fit = root(lambda t: evaluate(t)[0], np.zeros(len(fi)), jac=lambda t: evaluate(t)[1])
    x *= np.exp(charges.T @ fit.x / 2)
    return x, float(np.max(np.abs(evaluate(fit.x)[0])))
