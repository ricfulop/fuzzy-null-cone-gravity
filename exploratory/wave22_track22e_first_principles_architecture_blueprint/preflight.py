"""Exact small checks scoped to the source inputs in the report."""
import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

TETRA = [(-1,0,0,1),(-1,-3,2,2),(0,1,-1,0),(1,1,0,-2),(1,1,-1,-1)]
OTSUKA = [(-3,0,0,3),(1,0,-1,2),(0,-1,1,4)]
PS_INTERSECTIONS = {}
for indices, number in [
    [("123",),6], [("124","134","234"),5],
    [("112","113","122","133","223","233"),3],
    [("114","144","224","244","334","344"),2],
]:
    for triple in indices:
        PS_INTERSECTIONS[tuple(int(i)-1 for i in triple)] = number


def ps_triple(i, j, k):
    return PS_INTERSECTIONS.get(tuple(sorted((i, j, k))), 0)


def tetra_triple(i, j, k):
    return 2 if len({i,j,k}) == 3 else 0


def cup(a, b, c, intersections):
    return sum(intersections(i,j,k)*a[i]*b[j]*c[k] for i,j,k in product(range(4), repeat=3))


def index(bundle, intersections, c2):
    return Q(cup(bundle,bundle,bundle,intersections),6) + Q(c2*sum(bundle),12)


def evaluate():
    axes = [[int(i == j) for i in range(4)] for j in range(4)]
    c2 = [-sum(cup(axis,l,l,tetra_triple) for l in TETRA)//2 for axis in axes]
    plus = [a+b for a,b in zip(*OTSUKA[:2])]
    minus = [b-a for a,b in zip(*OTSUKA[:2])]
    d5 = (2,-1,-1,-1)
    d5_cube = 4*sum(x**3 for x in d5)
    d5_c2 = 4*sum(x*y for x,y in zip(d5,(10,1,1,1)))
    charge = {}
    for nb,n2 in product((0,1),(-1,0,1,2)):
        flux = (nb-Q(1,2), n2-Q(1,2), 0, 0)
        curvature = Q(d5_cube+d5_c2, 2)
        localized_capacity = curvature + 16*sum(x*y*y for x,y in zip(d5,flux))
        assert localized_capacity == 48+16*n2-16*n2*n2
        charge[f"{nb},{n2}"] = int(localized_capacity-8)
    return {
        "tetra_indices": [int(index(l,tetra_triple,24)) for l in TETRA],
        "tetra_c2_bundle": c2,
        "tetra_c2_difference": [24-x for x in c2],
        "tetra_slope_at_diagonal": [cup(l,[1]*4,[1]*4,tetra_triple) for l in TETRA],
        "otsuka_Q_downstairs_indices": [int(index(l,ps_triple,36)/3) for l in (plus,minus)],
        "dp5_d5_cube": d5_cube, "dp5_d5_c2": d5_c2,
        "dp5_SO8_capacity_after_visible_charge": charge,
        "BHOP_only_single_exchange_saturation_squark_GeV": 3000*(4.2e-22/9.1e-25)**0.5,
    }


if __name__ == "__main__":
    Path(__file__).with_name("preflight_results.json").write_text(json.dumps(evaluate(), indent=2, allow_nan=False)+"\n")
