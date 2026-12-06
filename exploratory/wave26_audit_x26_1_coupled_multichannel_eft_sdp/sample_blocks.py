"""Compare signed kernel quadrature, all off-diagonal signs, and zone seams."""
import argparse
from functools import lru_cache
from itertools import product
import json
from math import asin, comb, prod, sin, sqrt
from pathlib import Path
import os

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.special import eval_jacobi, roots_legendre

from exact_checks import LANE, Q, read_json


@lru_cache
def nodes(order):
    t, weight = roots_legendre(order)
    return (t+1)/2, weight/2


def gg_coefficients(w2, name):
    data = w2["gg_coupled_functional_coefficients_exact"][name]
    return {k: [0.0]*start + [float(Q(v)) for v in data[k]]
            for k, start in [("cg", 1), ("cf", 1), ("ch", 2), ("c0", 1), ("cb", 3)]}


def kernels(j, x, order, coef, scale):
    p, w = nodes(order)
    y = x*p*p
    q = 1-y
    u = 1+y
    ell = j*(j+1)
    z = 1-2*y
    pj = lambda n, a, b: eval_jacobi(n, a, b, z)
    sm = lambda v: float(np.sum(w*v))
    phi = {k: (1-p)**3 * np.polynomial.polynomial.polyval(p, v) for k, v in coef.items()}
    g, f, h, null, beta = (phi[k] for k in ("cg","cf","ch","c0","cb"))
    f0 = pj(j, 0, 0)
    f04 = pj(j-2, 0, 4)
    f22 = pj(j-2, 2, 2) / comb(j, 2)
    f40 = pj(j-2, 4, 0) / comb(j+2, 4)
    g1 = (f0-y)/q
    g2 = f04+y/u
    i01 = (ell*y*y*q-y*(1-f0))/q**2
    i02 = y*(1+(7-ell)*y)/u-y*f04
    i_f = (ell*y**3*q+u*((2-y)*f0-y*y*(4-3*y))/2)/(u*q*q)
    i_h = sqrt((j-1)*j*(j+1)*(j+2))*y*((2-y)*u*f22-2*y*y)/(8*q*u)
    i_b1 = ell*y*y/(4*u)
    i_b2 = y*y*(8-7*y-ell*q)/(4*q*q)
    i_b3 = prod((j-1, j, j+1, j+2))*y*y*(2-y)*f40/(96*q*q)
    uv = (1-p)**6*p*(23+p*(30+395*p))
    psi5 = 5544*p**5*(1-p)**6
    psi4 = 2310*p**4*(1-p)**6

    # Eq. (3.7) uses + I_beta2,3, but the audited input follows its A1c
    # sign correction. Keep both results available in the diagnostics.
    diagonal = np.array([
        sm(g*g1 + f*i_f + null*i01 + beta*i_b1),
        sm(g*g2 + null*i02 + beta*(i_b2-i_b3)),
        scale["w_hh"]*sm(uv*f0),
        scale["w_hh"]*sm(uv*q*pj(j-4,0,8)),
        scale["w_psipsi"]*sm(uv*pj(j-1,0,2)),
    ])
    links = [
        sm(h*i_h),
        scale["d_13"]*sm(psi5*f0)/2,
        scale["d_24"]*sqrt((j+3)*(j+4)/((j-3)*(j-2))) * sm(psi5*x*y*q*pj(j-4,2,6))/2,
        scale["d_34"]*sqrt(prod(j+k for k in (1,2,3,4))/prod(j-k for k in (0,1,2,3)))
        * sm(psi5*(2-y)*y*y*pj(j-4,4,4))/4,
        scale["d_45"]*sqrt(prod(j+k for k in (2,3,4))/prod(j-k for k in (1,2,3)))
        * sm(psi4*y*y*pj(j-4,3,5))/2,
    ]
    crossed = np.array([sm(psi5*pj(j-3,0,6)), sm(psi5*x*pj(j-1,0,2)/q),
                        sm(psi4*y*y*pj(j,3,0)/q)])
    flip = sqrt((j+2)*(j+3)/((j-2)*(j-1))) * sm(psi5*y*(2-y)*pj(j-3,2,4))/2
    hg11 = sm(uv*pj(j-1,0,2))
    hg3 = pj(j-3,0,6)
    hg22 = sm(uv*q*hg3)
    a = 0.75
    # Compare actual dispersive coefficients from the two meanings of alpha.
    # Divide out the common positive m^-6 from the residues.
    h3_const = sm(uv*(q-a*x)*hg3)
    h3_vary = sm(uv*(q-a*x*(1-p*p))*hg3)
    hg_w = scale["w_hg"]
    d_cross = [scale[k] for k in ("d_13","d_24","d_45")]
    h1 = hg_w*hg11 - d_cross[1]*abs(crossed[1])
    b = scale["d_flip"]*abs(flip)
    values = {
        "V_minus": sm(g*g1 - f*i_f + null*i01 + beta*i_b1),
        "hpsi_cross_envelope": scale["w_hpsi"]*sm(uv*pj(j,0,3)) - d_cross[2]*abs(crossed[2]),
        "h3_const": h3_const,
        "h3_vary": h3_vary,
        "h3_target_R_low_lower": hg22/4,
        "hg_R_low_margin": h1*(hg_w*hg22/4-d_cross[0]*abs(crossed[0]))-b*b,
        "hg_const_margin": h1*(hg_w*h3_const-d_cross[0]*abs(crossed[0]))-b*b,
        "gg22_printed_eq3_7": sm(g*g2 + null*i02 + beta*(i_b2+i_b3)),
    }
    return diagonal, np.array(links), crossed, values


def minors(diagonal, links, signs):
    mat = np.diag(diagonal)
    for (a,b), sign, value in zip(((0,1),(0,2),(1,3),(2,3),(3,4)), signs, links):
        mat[a,b] = mat[b,a] = sign*value
    return [float(np.linalg.det(mat[:n,:n])) for n in range(1,6)]


def points():
    grid = [2**-22, 0.001, 0.01, 0.0999998, 0.1, 0.1000002, 0.25, 0.5, 0.9, 0.9999998, 1.0]
    for j in (4,6,10,24,50,100,198,200):
        yield from (("R_low", j, x) for x in grid)
    for j in (202, 210, 400, 1024):
        b2 = (2*j+1)**2
        for b in (0.1, 1, 5, 10, 19.99, 19.99999, 20):
            yield "T3-compact", j, b*b/b2
        for b in (20, 20.00001, 30, 55, 74.99999, 75, 99.99999, 100, 110, 129.99999, 130):
            if b*b/b2 <= 0.1:
                yield "T3-mid", j, b*b/b2
        for b in (130, 130.00001, 150, 164.99999, 165, 200, 209.99999, 210, 250, 350, 640):
            if b*b/b2 <= 0.1:
                yield "T3-tail", j, b*b/b2
        yield "T3-mid" if sqrt(0.1)*(2*j+1) < 130 else "T3-tail", j, 0.1-2e-7
        yield from (("T2", j, x) for x in grid if x >= 0.1)
        for seam in (20, 130):
            x = (sin(seam/(2*j+1))**2 + (seam/(2*j+1))**2)/2
            if x < 0.1:
                yield ("T3-compact" if seam == 20 else "T3-mid"), j, x


def main(repo):
    w2 = read_json(repo / LANE / "results/w2_coupled_multichannel_sdp.json")
    coeff = gg_coefficients(w2, "coupled_rn_wgc")
    w3 = w2["dual_matrix_psd_witnesses"]["coupled_4sector_hh_hgamma_gg_hpsi"]
    weights = {k: float(Q(v)) for k,v in w3["weights_exact_rational"].items()}
    zones = {}
    counterexamples = []
    for zone, j, x in points():
        order = max(256, 2*j + 40)
        d, off, cuts, boundary = kernels(j, x, order, coeff, weights)
        check_d, check_off, check_cuts, check_boundary = kernels(j, x, 2*order, coeff, weights)
        errors = np.abs(np.concatenate([d-check_d, off-check_off, cuts-check_cuts]))
        scale = max(np.max(np.abs(check_d)), 1e-11)
        frac_error = float(np.max(errors) / scale)
        row = zones.setdefault(zone, {"points": 0, "min_signed_leading_minors": [float("inf")]*5,
                                     "min_all_sign_leading_minors": [float("inf")]*5,
                                     "worst_quadrature_error_over_largest_diagonal": 0.0,
                                     "min_boundary_values": {}})
        row["points"] += 1
        row["worst_quadrature_error_over_largest_diagonal"] = max(
            row["worst_quadrature_error_over_largest_diagonal"], frac_error)
        fixed = minors(check_d, check_off, [1]*5)
        sign_minima = [min(m) for m in zip(*(minors(check_d,check_off,s) for s in product([-1,1],repeat=5)))]
        for key, vals in (("min_signed_leading_minors", fixed), ("min_all_sign_leading_minors", sign_minima)):
            row[key] = [min(a,b) for a,b in zip(row[key], vals)]
        for key, value in check_boundary.items():
            if value < row["min_boundary_values"].get(key, {}).get("value", float("inf")):
                row["min_boundary_values"][key] = {"J": j, "x": x, "value": value}
        if min(sign_minima) <= 0 or check_boundary["hg_const_margin"] <= 0:
            counterexamples.append({"zone": zone, "J": j, "x": x, "det": sign_minima, "boundary": check_boundary})
    seams = []
    for j, seam in ((202, 20), (400, 130)):
        x = (sin(seam/(2*j+1))**2 + (seam/(2*j+1))**2)/2
        seams.append({"nominal_seam": seam, "J": j, "x": x, "B": (2*j+1)*sqrt(x),
                      "b_angular": (2*j+1)*asin(sqrt(x))})
    return {"zones": zones, "seam_coordinate_checks": seams,
            "matrix_and_constant_kernel_nonpositive_samples": counterexamples}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    args = parser.parse_args()
    print(json.dumps(main(args.repo), indent=2, allow_nan=False))
