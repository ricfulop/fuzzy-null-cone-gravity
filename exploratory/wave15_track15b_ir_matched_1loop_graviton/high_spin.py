"""Independently check the adverse high-spin cap at 16x."""

from fractions import Fraction
import json

import mpmath as mp
from scipy.special import roots_legendre

from campaign import HERE


def crosscheck(y, node_count):
    # This ray is the opposite-helicity principal diagonal at J=192 and the
    # second mass-squared node of the 16x grid's first geometric interval.
    j = 192
    q0 = mp.mpf("0.0001")
    x = mp.mpf("1.4")**(mp.mpf(1)/80)
    prev, nxt = mp.mpf(1), x*x
    mass_cell = mp.sqrt(x*nxt)-mp.sqrt(prev*x)
    cap = 2*(2*j+1)*mass_cell/(mp.pi*x**4*mp.mpf("0.02173661619638152"))
    pmax, pmin = mp.mpf(".995"), mp.mpf(".01")
    ref = mp.jacobi(j-4,0,8,1-2*q0/x)
    cut = q0-x
    nodes, weights = roots_legendre(node_count)
    acc = mp.mpf(0)
    for z,w in zip(nodes,weights):
        p = (pmax+pmin+(pmax-pmin)*mp.mpf(float(z)))/2
        q = p*p
        wave = mp.jacobi(j-4,0,8,1-2*q/x)
        b3 = wave/(x*(x-q))+q*ref/(x*cut*(cut-q))
        smear = sum(v*mp.chebyt(i,2*p/pmax-1) for i,v in enumerate(y[:-2]))
        acc += mp.mpf(float(w)) * smear*(pmax-p)**4 * p*b3
    coeff = acc*(pmax-pmin)/2 - ref*(y[-2]/(x*cut)+y[-1]/(x*cut**3))
    return {"nodes":node_count,"mass_squared":float(x),"impact":float(2*j/mp.sqrt(x)),
            "contracted_coefficient":float(coeff),"cap":float(cap),"adverse_cost":float(-coeff*cap)}


def main():
    item = json.loads((HERE/"certificates.json").read_text())["r8q1x16Cutmatched"]
    with mp.workdps(60):
        dual = [Fraction(x) for x in item["y"]]
        weights = [mp.mpf(x.numerator)/x.denominator for x in dual]
        checks = [crosscheck(weights,n) for n in (240,360)]
    out = {"spin":192,"working_digits":60,"gauss_nodes_and_weights_precision":"binary64",
           "checks":checks,"certificate_worst_cost":item["worst_cap_cost"],
           "certificate_worst_impact":item["worst_cap_impact"]}
    (HERE/"high_spin.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
