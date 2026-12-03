"""Joint point test for complete matching inputs in the finite model."""

import numpy as np

from dispersion import moments, project_mhv
from grid import Grid, contact, heavy, local, setup
from interference import NAMES, dressing
from joint import solve
from spectral import Spectrum


def check_point(point, *, low_arc_addition, factor=8, r=8, q0=.0004, diamond=None):
    """Evaluate an already matched point, with explicit extra light arc input.

    Pass measured/evaluated extra exchanges, finite-mass thresholds and
    nonminimal loop moments in low_arc_addition. Zero requires independent
    knowledge of their absence for the vacuum. The return is a numerical
    finite-grid diagnostic.
    """
    if point["scheme"] != "endpoint_E0.01_gap_Gate2":
        raise ValueError("Convert the input to the finite endpoint subtraction first")
    wilson = point["wilson"]
    if wilson["a3"] != 0 or wilson["f0"] != 0:
        raise ValueError("This moment implementation is for a3=f0=0")
    coupling = point["lambda"]
    grid = Grid(factor,r,q0=q0)
    sys = setup(grid)
    p2 = sys["p"]**2
    pole = local(sys,1/p2,0*p2,0*p2,0*p2)
    extra = np.asarray(low_arc_addition)
    if extra.shape != pole.shape or not np.all(np.isfinite(extra)):
        raise ValueError("Expected finite additional low moments in all active rows")
    matched = pole + extra + sum(moments(sys,coupling,Spectrum(**point["spectrum"]),.01,64).values())
    for name in NAMES:
        loop = project_mhv(sys,lambda s,t: dressing(name,s,t,coupling,.01,"cut_matched"),64)
        matched += wilson[name]*(contact(sys,name)+loop)
    nn, psd, cn, cp, _, bn, bp = heavy(grid,sys,return_impacts=True)
    cut = np.inf if diamond is None else diamond
    scalar, block = bn <= cut, bp <= cut
    result, _ = solve(nn[scalar],psd[block],cn[scalar]/coupling,cp[block]/coupling,
                      matched,np.empty((len(matched),0)))
    return result
