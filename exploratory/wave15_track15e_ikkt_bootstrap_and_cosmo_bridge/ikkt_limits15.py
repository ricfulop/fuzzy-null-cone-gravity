"""Finite-regulator and source-selection controls for the full-phase bootstrap."""

import argparse
from itertools import product
from math import comb,factorial,prod
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from common import GATE56,HERE,dump,load_sources,prior_json,repo


def pair(z):
    return [float(z.real),float(z.imag)]


def rotated_rule(order,cut,damping):
    """Deform the spatial Gram ray after exact temporal Gaussian integration."""
    nodes,weights = roots_legendre(order)
    unit,weights = (nodes+1)/2,weights/2
    top,u,v = np.meshgrid(cut*unit,unit,unit,indexing="ij")
    eig = np.array([top,top*u,top*u*v])
    rot = np.exp(.5j*np.angle(damping+1j))
    radii = eig*rot
    a,b,c = radii
    qu = 2*np.hypot(damping,1.)*(eig[0]*eig[1]+eig[0]*eig[2]+eig[1]*eig[2])
    radius = a+b+c
    lamb = 1+2*(damping+1j)*(radius-radii)
    half_var = .5/lamb
    jac = np.einsum("i,j,k->ijk",cut*weights,weights,weights)*top**2*u
    p,q,r = eig
    base_weight = (jac*(p*q*r)**6.5*(p-q)*(p-r)*(q-r)*
                   np.prod(1/np.sqrt(lamb),axis=0)*np.exp(-qu-radius))
    inverse_scale = half_var/radii
    weight = np.zeros_like(radius)
    t = np.zeros_like(radius)
    for indices in product(range(5),repeat=3):
        k = sum(indices)
        if k>4:
            continue
        c = (-1)**k*comb(4,k)*factorial(k)/prod(factorial(n) for n in indices)
        term = c*prod(prod(range(1,2*n,2))*inverse_scale[i]**n for i,n in enumerate(indices))
        weight += term
        t += term*np.sum(half_var*(2*np.array(indices)+1)[:,None,None,None],axis=0)
    den = np.sum(base_weight*weight)
    return {"x0sq":np.sum(base_weight*t)/(2*den),
            "spatial":np.sum(base_weight*radius*weight)/(18*den)}


def run(root,out):
    files = {GATE56:["exact_su2.py","samples.py"]}
    with load_sources(root,files,["exact_su2"]) as (exact,):
        limits = []
        for damping in (1.,.5,.2,.05,0.):
            first = rotated_rule(44,17,damping)
            fine = rotated_rule(68,23,damping)
            temp = fine["x0sq"]
            spatial = fine["spatial"]
            limits.append({"epsilon_quartic_damping":damping,"mass2":1.,"temporal":pair(temp),
                           "spatial_single_axis":pair(spatial),
                           "temporal_rule_difference":float(abs(temp-first["x0sq"]))})
        unrotated = exact.lorentzian_reference(84,19)
    prior = prior_json(root,GATE56,"ikkt_results.json")["su4"]
    saddles = []
    for row in prior["saddles"]:
        r = complex(*row["radius_squared"])
        # (1/N)Tr J_i^2 = j(j+1)/3 = 5/4 for irrep j=3/2.
        contrast = (5/4)*r
        saddles.append({"fixed_triplet_anisotropy_at_saddle":pair(contrast),
                        "orientation_averaged_fixed_triplet_anisotropy":0,
                        "full_gradient_rms_gate5a":row["full_gradient_rms"],
                        "zero_modes_gate5a":row["hessian_near_zero_count_1e_7"]})
    result = {"normalization":"Tr X_mu^2 / N",
              "lorentzian_damping_path":limits,
              "damping_one_difference_to_reference":float(
                  abs(complex(*limits[0]["temporal"])-unrotated["x0sq"])),
              "scope":"Damping path keeps the Gaussian mass. Rule differences are refinement checks, not interval bounds.",
              "source_test":{"observable":"mean of axes 1–3 minus mean of axes 4–9",
                             "unsourced_finite_N":0,"spin_three_halves_saddles":saddles,
                             "source_selected_planar_value":None}}
    dump(out/"ikkt_limits.json",result)
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path)
    parser.add_argument("--out",type=Path,default=HERE)
    args = parser.parse_args()
    run(args.root or repo(),args.out)
