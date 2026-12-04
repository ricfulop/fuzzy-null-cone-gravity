"""Anomaly traces for the oriented rem=(3,10) matter representations."""
from fractions import Fraction as Q

from sympy import Matrix


def spectrum_check(charges):
    reps = ("Q", "u", "dA", "dB", "L", "H", "e", "nu")
    y, p = zip(*[(charges[i][0], charges[i][1]-charges[i][0]) for i in reps])
    dimension = [6, 3, 3, 3, 2, 2, 1, 1]
    su3 = [2, 1, 1, 1, 0, 0, 0, 0]
    su2 = [3, 0, 0, 0, 1, 1, 0, 0]
    pure_su3 = [2, -1, -1, -1, 0, 0, 0, 0]
    rows = [pure_su3]
    for group in (su3, su2, dimension):
        rows.extend([[n*q for n,q in zip(group, ys, strict=True)] for ys in (y,p)])
    for power in range(4):
        rows.append([n*a**power*b**(3-power) for n,a,b in zip(dimension,y,p,strict=True)])
    matrix = Matrix(rows)
    kernel = matrix.nullspace()
    assert len(kernel) == 1 and kernel[0][0] == 1
    # Indices of F*sigma_perp computed from matter charges and class multiples
    # of K^2, where sigma_perp = P + 4Y/5.
    common_classes = [1, 1, 1, 2, 1, 2, 1, 1]
    per_beta = [-5*n*(b+Q(4,5)*a) for n,a,b in zip(common_classes,y,p,strict=True)]
    return {"massless_anomaly_rank": matrix.rank(),
            "unit_indices": dict(zip(reps,kernel[0],strict=True)),
            "F_sigma_perp_indices_per_beta":dict(zip(reps,per_beta,strict=True))}
