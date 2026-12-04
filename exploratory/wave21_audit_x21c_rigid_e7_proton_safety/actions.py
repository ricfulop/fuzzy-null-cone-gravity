"""Exact continuum check of the frozen vertical action relaxation."""
from itertools import combinations_with_replacement
from math import pi

import sympy as sp

from audit import U, coset_checks
from geometry import A, B, BASE, KAEHLER, RAYS, integrate_x


def kahler_on_ray(name, w):
    u1,u2,u3,u4 = U[name]
    return sum(a*b for a,b in zip((u1,u2-3*w,u3-w,u4,w),KAEHLER))


def lp_vertices(theta, charge):
    outer = sp.Matrix([
        [integrate_x(B*a*b*d) for d in BASE]
        for a,b in combinations_with_replacement(KAEHLER, 2)
    ])
    zero = sp.Matrix([0,0])
    vertices = set()
    for k,j in combinations_with_replacement(range(outer.rows),2):
        coefficients = theta.col_join(outer[[k,j],:])
        if not coefficients.det():
            continue
        vertex = coefficients.inv()*charge.col_join(zero)
        if min(outer*vertex) >= 0:
            vertices.add(tuple(vertex))
    return vertices


def volume_polynomial(divisor, name, rho):
    return integrate_x(B*divisor*kahler_on_ray(name,rho)**2)/2


def audit_action(name, track=None):
    data = coset_checks(name)
    theta = sp.Matrix(data["theta"])
    theta = theta.row_join(-4*theta[:,0]-3*theta[:,1])
    charges = {k:sp.Matrix(v) for k,v in data["charges"].items()}
    target_set = {
        tuple(charges["QLd"]+i*charges["S1"]+j*charges["S2"])
        for i in range(11) for j in range(11-i)
        if (sp.Matrix([data["character"]])*(charges["QLd"]+i*charges["S1"]+j*charges["S2"]))[0]%6==0
    } if name=="P0" else {tuple(charges["mu"])}
    # In the objective, use the actual Kahler parameter w, not the normalized rho.
    max_w = min(sp.Rational(U[name][1],3), U[name][2])
    tau_sigma = data["tau_at_unit_scale"]
    w = sp.Symbol("w")
    volume_basis = sp.Matrix([
        sp.interpolate([(pt,volume_polynomial(d,name,pt)) for pt in (0,1,2)],w) for d in BASE
    ])
    best = None
    for target in target_set:
        for sign in (1,-1):
            for vertex in lp_vertices(theta,sign*sp.Matrix(target)):
                objective = sp.expand(sp.Matrix(vertex).dot(volume_basis))
                critical = sp.solve(objective.diff(w),w)
                values = (0,max_w,*[r for r in critical if 0<r<max_w])
                for sample in values:
                    candidate = (objective.subs(w,sample), sample, target, sign)
                    if best is None or candidate < best:
                        best = candidate
    result = {"continuous_LB":float(46*pi*best[0]/tau_sigma), "w_at_LB":str(best[1]),
              "charge":list(map(int,best[2])), "charge_sign":best[3]}
    if track is not None:
        operator = "QLd" if name=="P0" else "mu_HuHd"
        verified = []
        for data in track["cosets"][name]["instanton_rows"]:
            rho = sp.Rational(data["rho"])
            candidate = data["ops"][operator]
            if candidate["ub_tau_raw"] is None:
                continue
            divisor = sum(RAYS[int(k)-1]*n for k,n in candidate["ub_divisor_rays"].items())
            target = charges["QLd" if name=="P0" else "mu"]
            k1,k2 = candidate["ub_monomial"]
            target = candidate["ub_sign"]*(target+k1*charges["S1"]+k2*charges["S2"])
            p = sp.Poly(divisor, *BASE)
            coeffs = sp.Matrix([p.coeff_monomial(d) for d in BASE])
            assert theta*coeffs == target
            tau = volume_polynomial(divisor,name,rho*max_w)
            assert tau/tau_sigma == sp.Rational(candidate["ub_tau_raw"])/sp.Rational(data["tau_sigma_raw"])
            verified.append(float(46*pi*tau/tau_sigma))
        result["rechecked_toric_UB_min"] = min(verified)
        result["rechecked_toric_witnesses"] = len(verified)
    return result
