"""Independent exact rigid E7 checks. No imports from the audited source."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import exp, gcd, log, pi

import sympy as sp

from fibre import point_fibre
from geometry import (
    A, B, BASE, CARTAN_DIVISORS, D56, G5, H, KAEHLER, L, S, Y,
    VARS, chern_factors, compact_geometry, integrate_ambient, integrate_x, sigma_data,
)

HALF = sp.Rational(1, 2)
C = sp.eye(7)*2
for i, j in [(1,2), (2,3), (3,4), (4,5), (5,6), (3,7)]:
    C[i-1, j-1] = C[j-1, i-1] = -1
REMAINDER = sp.Matrix([2,4,6,4,2,1,3])
COS = {
    "P0": ("A", (0,-3*HALF,0,3*HALF), (0,-5,2,3), (1,-7*HALF,1,-HALF)),
    "B45": ("B", (0,-HALF,2,-3*HALF), (-1,-1,6,-1), (0,-5*HALF,5,3*HALF)),
    "C45": ("C", (0,-HALF,2,-3*HALF), (-1,-1,6,-1), (-1,3*HALF,1,-5*HALF)),
}
COPY = dict(zip("ABC", ((HALF,1,HALF), (HALF,0,HALF), (HALF,0,-HALF))))
U = {"P0": (3,3,3,1), "B45": (2,6,sp.Rational(2,3),1), "C45": (2,6,sp.Rational(2,3),1)}
FORBIDDEN = ("QLd", "LLe", "udd", "LHu")
NAMES = ("sigma", "E1", "E2", "F", "a", "zero_section", *(f"D{i}" for i in range(1, 8)))
DIVISORS = (*BASE, H, *CARTAN_DIVISORS)


def base_fixed_locus():
    # Coefficients in the effective generators (E1, E2, F) of dP2.
    # sigma restricts as -(E1+E2+F) on the negative section of A.
    restrictions = {k: [5-(5-k), 2-(5-k), 3-(5-k)] for k in range(4)}
    conic = sp.Matrix([1, 1, 2])
    form = sp.Matrix([[-1,0,1],[0,-1,1],[1,1,-1]])
    k_dp2 = -sp.Matrix([2,2,3])
    assert all(min(restrictions[k]) < 0 for k in range(3))
    assert min(restrictions[3]) == 0
    assert (conic.T*form*(conic+k_dp2))[0] == -2
    residual = 2*S+3*BASE[1]+2*BASE[2]+3*BASE[3]
    return {"restrictions_after_k_divisions": restrictions,
            "forced_E1_order": 2,
            "graph_residual_square_and_intersections": [
                integrate_x(B*A*residual*d) for d in (residual,S,BASE[1])],
            "second_coefficient_restriction": list(conic), "singular_curve_genus": 0,
            "generic_transverse_singularity": "A2", "minimum_forced_order": 3,
            "meets_gauge_divisor": False}


def dynamical_charges(copy):
    q, d, hu = map(sp.Matrix, ((3*HALF,1,HALF), COPY[copy], (-3,-2,-1)))
    hd = -q-d
    s1, s2, nu = map(sp.Matrix, ((5*HALF,2,3*HALF),(5*HALF,2,HALF),(5*HALF,1,HALF)))
    weights = {
        "QLd": q+2*d, "LLe": q+2*d, "udd": q+2*d, "LHu": d+hu, "mu": hu+hd,
        "QuHu": 2*q+hu, "QdHd": q+d+hd, "LeHd": q+d+hd, "QQQL": 3*q+d, "uude": 3*q+d,
        "S1": s1, "S2": s2, "nuc": nu, "S1S2": s1+s2, "nucnuc": 2*nu,
        "LHu_nuc": d+hu+nu, "LHu_S1": d+hu+s1, "LHu_S2": d+hu+s2,
        "S1_squared": 2*s1, "S2_squared": 2*s2, "weinberg": 2*(d+hu),
        "TuTd": hu+hd, "TuTd_prime": 0*hu, "Tu_prime_Td": 0*hu,
    }
    conversion = sp.Matrix([[-sp.Rational(4,5),1,0],[1,-2,1],[0,1,-2]])
    return {k: conversion*v for k, v in weights.items()}


def invariants(theta):
    divisors = [1]
    for k in range(1,4):
        divisors.append(gcd(*(int(theta.extract(i,j).det())
                              for i in combinations(range(3),k)
                              for j in combinations(range(theta.cols),k))))
    return [b//a if a else 0 for a,b in zip(divisors, divisors[1:])]


def remnant_character(theta, order):
    # Prefer the character assigning P0 mu to class 2. Other primitive choices
    # can flip 1 and 3 but leave zero and order-two classes fixed.
    for v in product(range(order), repeat=3):
        row = sp.Matrix([v])
        if gcd(order, *v)==1 and all(x % order == 0 for x in row*theta):
            return row
    raise ValueError("No primitive cyclic character")


def kahler_data(name, phi):
    u1,u2,u3,u4 = U[name]
    w = min(sp.Rational(u2,3),u3)/2
    t = tuple(map(sp.Rational,(u1,u2-3*w,u3-w,u4,w)))
    J = sum(i*j for i,j in zip(t,KAEHLER))
    pairings = sp.Matrix([integrate_x(B*A*J*d) for d in BASE[:4]])
    assert min(t) > 0 and phi*pairings == sp.zeros(7,1)
    u = U[name]
    J0 = sum(i*j for i,j in zip((*u[:3],u[3],0),KAEHLER))
    tau = integrate_x(B*A*J0**2)/2
    # The last bundle fibre has area t5 and B-degree 1.
    control_square = sp.Rational(26)*min(sp.Rational(u2,3),u3)**2/tau
    return {"t": list(t), "primitive_u": list(u), "tau_at_unit_scale": tau,
            "control_min_curve_squared_upper_bound": control_square,
            "volume_closure": [integrate_x(B*sum(x*y for x,y in zip(
                (u1, u2-3*shape, u3-shape, u4, shape), KAEHLER))**3)/6
                for shape in (0, min(sp.Rational(u2,3),u3))]}


def invariant_curves():
    rays = (
        (1,0,0,0), (0,1,0,0), (-1,-1,-1,0), (-1,0,-1,-3),
        (0,-1,-1,0), (0,0,-1,-4), (0,0,1,0), (0,0,0,-1), (0,0,0,1),
    )
    classes = (BASE[1]+BASE[3], BASE[2]+BASE[3], BASE[3], BASE[1], BASE[2], S,
               S+BASE[1]+BASE[2]+BASE[3], A, A+4*S+3*BASE[1])
    cycle = (0,1,3,2,4)
    cones = [set((cycle[k],cycle[(k+1)%5],i,j))
             for k in range(5) for i in (5,6) for j in (7,8)]
    out = {}
    for left,right in combinations(cones,2):
        if len(left & right) != 3:
            continue
        shared = sorted(left & right)
        extra = sorted(left ^ right)
        matrix = sp.Matrix([rays[i] for i in shared]).T
        vec = matrix.gauss_jordan_solve(-sp.Matrix(rays[extra[0]])-sp.Matrix(rays[extra[1]]))[0]
        pairs = dict(zip(shared,vec)) | dict.fromkeys(extra,1)
        coefficients = {d: pairs.get(classes.index(d),0) for d in BASE}
        direction = [j.subs(coefficients) for j in KAEHLER]
        for k in (4,):
            if direction == list(sp.eye(5)[:,k]) and B.subs(coefficients)>0:
                out[f"t{k+1}"] = B.subs(coefficients)
    assert "t5" in out, out
    return out


@lru_cache(maxsize=None)
def coset_checks(name):
    copy,n,p5,p6 = COS[name]
    phi = sp.Matrix([[k*x for x in n] for k in (2,4,6,5)]+[p5,p6,[3*x for x in n]])
    data = sigma_data()
    gram = sp.Matrix(data["gram"])
    theta = -C*phi*gram
    assert all(theta.row(i)==sp.zeros(1,4) for i in (0,1,2,6))
    theta_massive = theta[3:6,:]
    inv = invariants(theta_massive)
    char = remnant_character(theta_massive, inv[-1])
    charges = dynamical_charges(copy)
    classes = {k: (char*v)[0] % inv[-1] for k,v in charges.items()}
    if name == "P0" and classes["mu"] == 4:
        char = -char
        classes = {k: (-v) % inv[-1] for k,v in classes.items()}
    assert all(v.is_integer for charge in charges.values() for v in charge)
    q56 = sp.Matrix([0,0,0,3*HALF,1,HALF,0])
    c56 = (-C*phi)*sp.Matrix(data["c56_pairings"])
    k_sigma = (-C*phi)*sp.Matrix(data["k_pairings"])
    copy_idx = {k:(sp.Matrix(v).T*c56[3:6,:])[0] for k,v in COPY.items()}
    singlet_idx = {k:(sp.Matrix(v).T*c56[3:6,:])[0] for k,v in {
        "S1":(5*HALF,2,3*HALF), "S2":(5*HALF,2,HALF), "nuc":(5*HALF,1,HALF),
    }.items()}
    triplet_chi = -(sp.Matrix(COPY[copy]).T*k_sigma[3:6,:])[0]-(q56.T*k_sigma)[0]
    assert (q56.T*c56)[0] == 3 and copy_idx[copy] == 3 and sum(copy_idx.values()) == 3
    bulk_q = [sp.Matrix(v).dot(k_sigma[3:6,:]) for v in ((-1,-1,-1),(-1,-1,0),(-1,0,0))]
    assert sum(bulk_q) == triplet_chi == 0
    vert = -sp.trace(C*phi*gram*phi.T)/2
    rem = (REMAINDER.T*C*REMAINDER)[0]
    # Remainder lives on a difference of two fibres, which pairs trivially with
    # ambient divisors restricted to Sigma. For zero section H is used as a
    # divisor representative; H|Y = 3Z and G is disjoint from its support.
    flux = sum(d*sum(phi[i,k]*v for k,v in enumerate(BASE[:4]))
               for i,d in enumerate(CARTAN_DIVISORS))
    jbase = sum(i*j for i,j in zip(kahler_data(name,phi)["t"],KAEHLER))
    _, _, c2 = chern_factors(2)
    hypersurface = sp.Poly(Y,*VARS)
    shifted = hypersurface*sp.Poly(flux+c2/2,*VARS)
    vertical = hypersurface*sp.Poly(flux,*VARS)
    primitive = vertical*sp.Poly(jbase,*VARS)
    divisors = [sp.Poly(v,*VARS) for v in DIVISORS]
    integrality_failures, nonzero_transverse, nonzero_primitive = [], [], []
    for i,j in combinations_with_replacement(range(len(divisors)),2):
        pair = (NAMES[i], NAMES[j])
        surface = divisors[i]*divisors[j]
        shift = integrate_ambient(shifted*surface)
        if sp.denom(shift) != 1:
            integrality_failures.append([*pair,shift])
        if i < 5 and j <= 5 and integrate_ambient(vertical*surface):
            nonzero_transverse.append(pair)
    for name_d, divisor in zip(NAMES,divisors):
        if integrate_ambient(primitive*divisor):
            nonzero_primitive.append(name_d)
    assert integrate_ambient(vertical*sp.Poly(flux,*VARS))/2 == vert
    return {"theta": theta_massive.tolist(), "smith": inv, "character": list(char),
            "charges": {k:list(v) for k,v in charges.items()}, "classes": classes,
            "chiral_56_Q":3, "chiral_56_copies":copy_idx,"singlet_indices":singlet_idx,"bulk_Q_copy_indices":bulk_q,
            "bulk_selected_triplet_index":triplet_chi,
            "coincident_operators":[k for k in FORBIDDEN
                                     if classes[k] in {i*classes["mu"] % inv[-1] for i in range(inv[-1])}],
            "tadpole_vertical":vert,"tadpole_remainder":rem,"formal_N_D3":49-vert-rem,
            "point_G4":0,"point_shift":compact_geometry()["point_surface_c2"]/2,
            "divisor_product_shift_failures": integrality_failures,
            "nonzero_transverse": nonzero_transverse, "nonzero_primitive_base_pairings": nonzero_primitive,
            **kahler_data(name,phi)}


def surface_data():
    # Marking of the degree-three del Pezzo, h and six exceptional classes.
    pics = sp.Matrix([[2,-1,-1,-1,-1,-1,-1],[0,1,0,0,0,0,0],
                      [0,0,1,0,0,0,0],[1,-1,-1,0,0,0,0]])
    dot = sp.diag(1,-1,-1,-1,-1,-1,-1)
    rem = sp.Matrix([0,0,0,1,-1,0,0])
    assert pics*dot*pics.T == sp.Matrix(sigma_data()["gram"])
    assert pics*dot*rem == sp.zeros(4,1)
    assert C*sp.Matrix([2,4,6,0,0,0,3]) == sp.Matrix([0,0,5,-6,0,0,0])
    # K_B|Sigma + (E1+F)|Sigma modulo 2 in the actual Pic(dP6).
    residue = (sp.Matrix([[3,3,-1,0]])*pics).applyfunc(lambda x: x % 2)
    assert list(residue) == [0,0,0,1,1,1,1]
    return {"remainder_square": (rem.T*dot*rem)[0],
            "effective_minus_two_curve": list(pics.row(0)),
            "minus_two_curve_canonical_pairing": (pics.row(0)*dot*sp.Matrix([-3,1,1,1,1,1,1]))[0], "remainder_ambient_pairings": list(pics*dot*rem),
            "quantization_parity_residue_on_sigma": list(residue),
            "weyl_node_6_relates_B45_and_C45": tuple(a-b for a,b in zip(COS["B45"][2], COS["B45"][3]))==COS["C45"][3]}


def rates_calibration():
    alpha = 0.0027/(10*3)
    return {"alpha_local": alpha,
            "kill_reach": {k:v*log(10)/log(1/alpha) for k,v in
                           {"HK_epi":7.8e34,"HK_nuk":3.2e34,"DUNE_nuk":1.3e34}.items()},
            "P0_dim4_S_needed": 0.5*log(1e6/(3.506e-25/4)),
            "poisson_scope": "zero candidates at quoted exposure and frozen registry",
            "illustrative_P0_product_at_toric_action": 1e6*exp(-2*72.89248938565181)}


@lru_cache(maxsize=1)
def audit():
    return {"base":base_fixed_locus(), "geometry":compact_geometry(), "fibre":point_fibre(),
            "divisor_marking":surface_data(), "curve_control":invariant_curves(),
            "cosets":{name:coset_checks(name) for name in COS}, "rate_checks":rates_calibration()}
