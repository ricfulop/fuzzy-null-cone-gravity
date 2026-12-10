"""Boundedness certificates and an independently run PQ-only control."""
import json
from math import log, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

LOOP = 16*pi*pi


def orthant_bound(diagonal, mixed):
    """Lower-bound a quartic by a matrix in nonnegative squared norms.

    The input mixed terms are optimistic only if angular contractions were
    already replaced by lower bounds. Dropping positive off-diagonal terms is
    harmless on the orthant. Normalize to unit diagonal before bounding the
    negative matrix by its maximal row sum.
    """
    d = np.array(diagonal,float)
    if np.any(d <= 0):
        raise ValueError("Positive diagonal inputs required for this certificate")
    scaled = np.minimum(np.asarray(mixed),0)/(2*np.sqrt(np.outer(d,d)))
    corner = 1-max(np.sum(abs(scaled),axis=1))
    return float(corner*(min(d) if corner >= 0 else max(d)))


def full_angular_bound(l):
    """Sufficient bound in squared radii H, S/sqrt(2), P, Phi1, Phi2."""
    d = [l[name] for name in ("lH","lS","lPQ","lP1","lP2")]
    mixed = np.zeros((5,5))
    def pair(i,j,v):
        mixed[i,j] += v
        mixed[j,i] += v
    pair(0,1,l["lHS"])
    pair(0,2,l["lHPQ"])
    pair(1,2,l["lSPQ"])
    for index in (1,2):
        field = 2+index
        pair(0,field,l[f"lHP{index}_3"]+min(0,l[f"lHP{index}_4"]))
        pair(1,field,l[f"lSP{index}"])
        pair(2,field,l[f"lPQP{index}"])
    pair(3,4,l["lP12_3"]+min(0,l["lP12_4"]-abs(complex(l["lP12_5r"],l["lP12_5i"]))))
    for index, field in ((6,3),(7,4)):
        bound = abs(complex(l[f"lP12_{index}r"],l[f"lP12_{index}i"]))
        d[field] -= bound
        pair(3,4,-bound)
    for field, prefixes in [(0,("lHP12_3","lHP12_4")), (1,("lSP12_",)), (2,("lPQP12_",))]:
        bound = sum(abs(complex(l[p+"r"],l[p+"i"])) for p in prefixes)
        pair(field,3,-bound)
        pair(field,4,-bound)
    return orthant_bound(d,mixed)


def pq_only(initial, mass, planck):
    # Independent single-complex-PQ / single-colored-Dirac reduced running,
    # with gauge and all portals switched off. Not a bound on the full RGE.
    def beta(_, y):
        yuk,lam = y
        return [(4*yuk**3)/LOOP,(20*lam*lam+12*lam*yuk*yuk-6*yuk**4)/LOOP]
    result = solve_ivp(beta,(log(mass),log(planck)),[initial,0.1],rtol=1e-10,atol=1e-12)
    if not result.success:
        raise RuntimeError(result.message)
    return {"max_y_PQ":float(max(result.y[0])),"min_lambda_PQ":float(min(result.y[1])),
            "lambda_PQ_at_MP":float(result.y[1,-1])}


def run(source, sweep):
    source = Path(source)
    evidence = json.loads((source/"results/evidence.json").read_bytes())
    data = json.loads(Path(sweep).read_bytes())
    portal = evidence["rge"]["generated_portal"]
    l_h = min(row["min_lambda_H"] for row in evidence["rge"]["grids"]["3"])
    # The MP portal entries are from the source central point. The individual
    # pairs use conservative diagonal minima observed across the source box.
    pair_hpq = orthant_bound([l_h,0.1], [[0,portal["lambda_HPQ_at_M_P"]],
                                         [portal["lambda_HPQ_at_M_P"],0]])
    pair_spq = orthant_bound([5e-7,0.1], [[0,portal["lambda_SPQ_at_M_P"]],
                                          [portal["lambda_SPQ_at_M_P"],0]])
    # An explicit quartic with positive archived-size diagonals and an
    # unreported negative portal. This is a missing-information witness.
    bounded_witness = l_h + 0.05 - 0.07
    maximum_y = max(row["y_PQ_at_matching"] for row in data["rows"])
    return {"generated_portal_one_loop":-12*(portal["y_PQ"]*portal["y_D1"])**2/LOOP,
            "central_pair_H_PQ_bound_at_MP":pair_hpq,"central_pair_S_PQ_bound_at_MP":pair_spq,
            "illustrative_allowed_by_diagonal_only_readout":bounded_witness,
            "PQ_only_without_gauge_or_portals":pq_only(maximum_y,8.504213732e10,2.43536e18),
            "positive_box_diagonals_archived":["H","S","PQ"],
            "full_five_field_angular_bound_evaluable_from_archive":False}


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1],sys.argv[2]),indent=2,sort_keys=True))
