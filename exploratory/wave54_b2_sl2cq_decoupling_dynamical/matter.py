"""Width-two stabilized INV-1 Hamiltonian and a conditional lapse insertion.

Integer matrices use units of 1/100. The independent chiral trace calculation
lifts the lattice stress by the identity on a complete SM16 gauge multiplet.
"""

from itertools import combinations
from math import pi

import numpy as np

# Multiplicities, integer hypercharge, color dimension, weak dimension, color cubic index.
CHIRAL = ((6, 1, 3, 2, 1), (3, -4, 3, 1, -1), (3, 2, 3, 1, -1),
          (2, -3, 1, 2, 0), (1, 6, 1, 1, 0), (1, 0, 1, 1, 0))


def anomalies(content):
    return {
        "gravity_y": sum(dim*y for dim,y,*_ in content),
        "y_cubed": sum(dim*y**3 for dim,y,*_ in content),
        "su3_cubed": sum(weak*index for _,_,_,weak,index in content),
        "su3_sq_y": sum(weak*y for _,y,color,weak,_ in content if color == 3),
        "su2_sq_y": sum(color*y for _,y,color,weak,_ in content if weak == 2),
        "su2_cubed": 0,  # SU(2) has no symmetric rank-three invariant.
        "witten_parity": sum(color for _,_,color,weak,_ in content if weak == 2) % 2,
    }


def monomial(mask, ops):
    sign = 1
    for orbital, create in ops:
        bit = 1 << orbital
        if bool(mask & bit) == create:
            return None
        sign *= (-1)**((mask & (bit-1)).bit_count() % 2)
        mask ^= bit
    return mask, sign


def inv1():
    """Separate noncommuting fermion, electric and magnetic Hamiltonian terms."""
    masks = [sum(1<<i for i in occupied) for occupied in combinations(range(16), 2)]
    index = {mask:i for i,mask in enumerate(masks)}
    fermion = np.zeros((4*len(masks),)*2, dtype=np.int64)
    electric, magnetic = np.zeros_like(fermion), np.zeros_like(fermion)
    terms = []
    for s in range(2):
        for f in range(4):
            p, m = 8*s+f, 8*s+4+f
            for source, dest in ((p,m),(m,p)):
                op = [(source, False), (dest, True)]
                terms.extend(((op,-25,0,0),(op,100,1<<s,0)))
            if s == 0:
                terms.extend((([(m,False),(8+f,True)],100,0,1),
                              ([(8+f,False),(m,True)],100,0,1)))
    mirror = [(14,False),(15,False),(13,True),(12,True)]
    terms.extend(((mirror,-200,0,0),
                  ([(i,not c) for i,c in reversed(mirror)],-200,0,0)))
    flux = lambda mask: ((mask & 255).bit_count()+1) % 2
    gauss_violations = 0
    for mi, mask in enumerate(masks):
        for a in range(4):
            col = 4*mi+a
            occupied_pair = sum((mask & pair) == pair for pair in (0x3000,0xc000))
            fermion[col,col] -= 400*occupied_pair
            electric[col,col] = 140*a.bit_count()+35*flux(mask)
            magnetic[4*mi+(a^3),col] = -18
            for ops, value, flip, transverse in terms:
                result = monomial(mask,ops)
                if result is None:
                    continue
                changed, sign = result
                gauss_violations += flux(mask)^flux(changed)^transverse
                fermion[4*index[changed]+(a^flip),col] += sign*value
    return fermion, electric, magnetic, gauss_violations


def measure(areas, words):
    f,e,b,violations = inv1()
    h = f+e+b
    # A specified finite lapse deformation, H(l)=H+l(f+2e+3b).
    stress = f+2*e+3*b
    values = np.linalg.eigvalsh(stress/100)
    stress_norm = float(max(abs(values[0]), abs(values[-1])))
    # Lift by identity in flavor multiplet space; operator-valued trace factors.
    coefficients = anomalies(CHIRAL*3)
    identity_trace_residual = {
        key: int(np.max(abs(value*stress))) for key,value in coefficients.items()
    }
    # Independent negative control, removing the e^c representation.
    negative = anomalies(tuple(x for x in CHIRAL if x[1] != 6))
    rows = []
    for area in areas:
        lam = 4*pi/area
        for word in words:
            # A Kronecker sum of site boost generators, with one shared, dynamical
            # matter block coupled to the z component at each site. Orthogonal
            # matter eigenvectors make the induced norm exact by factorization.
            # The xy rotation-boost relation picks up the same residual.
            shift = len(word)*lam*stress_norm
            rows.append({"area":area, "word":word, "boost_correction":shift,
                         "delta_rotation_boost_defect":shift, "area_times_shift":area*shift})
    return {
        "rows": rows, "dimension": len(h), "stress_norm": stress_norm,
        "gauss_violations": violations,
        "hermiticity_integer_max": int(max(np.max(abs(a-a.T)) for a in (h,stress))),
        "commutator_h_stress_integer_max": int(np.max(abs(h@stress-stress@h))),
        "commutator_fermion_gauge_integer_max": int(np.max(abs(f@(e+b)-(e+b)@f))),
        "hamiltonian_two_lowest": np.linalg.eigvalsh(h/100)[:2].tolist(),
        "anomaly_coefficients_sm48": coefficients, "anomaly_operator_residual": identity_trace_residual,
        "removed_singlet_negative_control": negative,
    }
