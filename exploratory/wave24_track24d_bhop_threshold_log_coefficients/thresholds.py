"""Independent linear programs, exact separators and scalar controls."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, log1p, pi, sin

import numpy as np
from scipy.optimize import linprog

from geometry import GROUP, IDENTITY, index


def rel(indices):
    a,b,c = indices
    return a-b,c-b


def scaling(multiplier, vector):
    return tuple(multiplier*v for v in vector)


def split_indices():
    matter = [(3,2,Q(1,6)), (3,1,Q(-2,3)), (3,1,Q(1,3)),
              (1,2,Q(-1,2)), (1,1,Q(1))]
    scalars = [scaling(Q(1,3), index(*entry)) for entry in matter]*3
    higgs = index(1,2,Q(1,2))
    return scalars + [(0,0,2),(0,Q(4,3),0),scaling(Q(4,3),higgs),scaling(Q(1,3),higgs)]


def vectors(data, factor):
    vector = {name: scaling(factor, rel(entry["T"])) for name, entry in data["classes"].items()}
    return vector | dict.fromkeys(("TrHu","TrHd"), rel(index(3,1,Q(1,3))))


def solve(classes, t, *, objective="minmax", window=log(10), caps=None):
    coefficients = list(classes.values())
    n = len(coefficients)
    w = [rel(x) for x in split_indices()]
    columns = coefficients + [scaling(-1,v) for v in w]
    bounds = [(0,None if caps is None else caps.get(name)) for name in classes] + [(-window,window)]*len(w)
    if objective == "minmax":
        nvars = len(columns)+1
        row = np.zeros((n,nvars))
        row[np.arange(n), np.arange(n)] = 1
        row[:,-1] = -1
        sol = linprog([0]*(nvars-1)+[1], A_ub=row, b_ub=np.zeros(n), bounds=bounds+[(0,None)],
                      A_eq=np.array(columns+[(0,0)], dtype=float).T, b_eq=t, method="highs")
    else:
        obj = np.zeros(len(columns))
        if objective == "XY":
            obj[list(classes).index("XY")] = 1
        sol = linprog(obj, bounds=bounds, A_eq=np.array(columns,dtype=float).T, b_eq=t, method="highs")
    if not sol.success:
        if sol.status != 2:
            raise RuntimeError(sol.message)
        return None
    return {"objective":float(sol.fun), "logs":dict(zip(classes,map(float,sol.x[:n]))),
            "splits":list(map(float,sol.x[n:n+len(w)])),
            "dual":sol.eqlin.marginals.tolist()}


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def certificate(y, classes, box, window, caps):
    target_min = sum(min(a*l,a*u) for a,(l,u) in zip(y,box))
    projections = {name:dot(y,v) for name,v in classes.items()}
    split_max = window*sum(abs(dot(y,rel(ts))) for ts in split_indices())
    upper = split_max + sum(p*caps[name] for name,p in projections.items() if p > 0)
    return dict(y=y, target_lower=target_min, class_projections=projections,
                split_support=split_max, total_upper=upper, margin=target_min-upper)


def supply(kappa, g4, gs, dimension, order):
    rho = (4*pi*gs**2/g4**2)**(1/dimension)
    return log(kappa*pi*rho/sin(pi/order))


def trace_difference_coefficient(character, trace_constants, subgroup):
    # Relative scalar coefficient = difference of zeta(0), after subtraction of kernels.
    # Re χ(a,b) is 1 or -1/2. The identity heat contribution cancels.
    return 1 + sum((Q(-3,2)*trace_constants[g] for g in subgroup
                   if g != IDENTITY and dot(character,g)%3), Q(0))/len(subgroup)


def scalar_models(gauge_data, geometry):
    full_trace = {g:Q(0) for g in GROUP}
    # All fixed loci in either B have three points and two nontrivial complex tangent weights.
    surface_trace = {tuple(row["element"]): Q(len(row["B1"]),9) for row in geometry["fixed"]}
    base = [(0,0),(1,0),(2,0)]
    translation = [(0,0),(0,1),(0,2)]
    models = {}
    for name, entry in gauge_data["classes"].items():
        a,b = entry["characters"][0]
        models[name] = {
            "E1": int(bool(b)),
            "E2": int(bool(b)),
            "P1": trace_difference_coefficient((a,b), {g:Q(2,3) for g in base}, base) if b == 0 else None,
            "E1+E2": int(bool(b)),
            "E1+P1": trace_difference_coefficient((a,b),surface_trace,GROUP),
            "E2+P1": trace_difference_coefficient((a,b),surface_trace,GROUP),
            "E1+E2+P1": trace_difference_coefficient((a,b),full_trace,GROUP),
            "translation_trace_check": trace_difference_coefficient((a,b),full_trace,translation) if b else 0,
        }
    return models


# Volume monomials, omitting positive constants. Exponents on (a1,a2,y).
VOLUME_TERMS = [(2,1,0),(1,2,0),(1,1,1)]


def adjoint_kk_coefficients(limits):
    # Scaling each chosen Kähler coordinate as R^2 yields V ~ R^(2p).
    # The Dolbeault torsion difference contributes (log V)/6 in log-mass units.
    axis = ("E1","E2","P1")
    return {limit:Q(max(sum(power for name,power in zip(axis,term) if name in limit.split("+"))
                       for term in VOLUME_TERMS),3) for limit in limits}


def literature_controls():
    def dkl(T):
        # eta(iT)^4 = exp(-pi*T/3) prod_n(1-exp(-2*pi*n*T))^4.
        return pi*T/3 - log(T) - 4*sum(log1p(-exp(-2*pi*n*T)) for n in range(1,33))

    theta = 1/3
    # Ross Eq. (5). Signed paired Fourier levels give Euler's product.
    paired = -sum(log1p(-(theta/n)**2) for n in range(1,40001))
    exact = -log(sin(pi*theta)/(pi*theta))
    return {
        "DKL_one_unit": {str(T):dkl(T) for T in (0.5,1,2,10)},
        "DKL_modular_pair_difference":dkl(0.5)-dkl(2),
        "DKL_asymptotic_error_at_10":dkl(10)-(10*pi/3-log(10)),
        "Ross_theta":theta, "Ross_one_unit_pair_product":paired, "Ross_exact":exact,
        "Ross_R_doubling_with_lifted_mode":log(2),
        "Ross_product_tail_bound":theta**2/(40000*(1-(theta/40001)**2)),
    }
