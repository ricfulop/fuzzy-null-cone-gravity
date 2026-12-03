"""Exact projection of the low-spin elastic contraction condition.

Use the historical cap as the scale for each represented absorptive block.
The real part is an independent variable because the finite system retains
only discontinuity moments. Eliminating it gives precisely the old cap.
"""
from fractions import Fraction as F

import exact as ex
import reproduce as rp

JSTAR = 8


def psd(a,b,c):
    return a >= 0 and b >= 0 and a*b >= c*c


def imaginary_completion_slack(a,b,w):
    """Entries of I - S^* S for H=0, T=[[a,w],[w,b]]."""
    return 4*(a-a*a-w*w), 4*(b-b*b-w*w), 4*w*(1-a-b)


def certify_low_spins(case, record):
    masses,widths = rp.ic.mass_nodes(case["factor"])
    n = len(masses)
    ids_n,ids_b = record["ids"]
    weights = list(map(F,record["weights"]))
    checks_n,checks_b = 0,0
    for idx,value in zip(ids_n,weights):
        group,k = divmod(idx,n)
        j = 2*group if group < 2 else 2*group+1
        if j > JSTAR:
            continue
        cap = ex.to_frac(rp.ic.cap_value(j,widths,masses)[k])
        t = value/cap
        assert 4*t*(1-t) >= 0
        checks_n += 1
    base = len(ids_n)
    for offset,idx in enumerate(ids_b):
        group,k = divmod(idx,n)
        j = 4+2*group
        if j > JSTAR:
            continue
        cap = ex.to_frac(rp.ic.cap_value(j,widths,masses)[k])
        t = [weights[base+m*len(ids_b)+offset]/cap for m in range(3)]
        assert psd(*imaginary_completion_slack(*t))
        checks_b += 1
    return dict(nonimplicit_scalar=checks_n,nonimplicit_block=checks_b,
                implicit_zero_scalar=4*n-checks_n,implicit_zero_block=3*n-checks_b)

def main():
    details = rp.read("island_boundary.json")
    n = len(details["rays"])
    case = details["case"]
    mass, _ = rp.ic.mass_nodes(case["factor"])
    named = ["boundary_witnesses/center.json",*[row["inside_witness"] for row in details["rays"]]]
    completions = {name:certify_low_spins(case,rp.read(name)) for name in named}
    rp.write("unitarity.json", dict(
        case=case,J_star=JSTAR,reason="J<=8 includes every tree MHV contact partial wave in the retained basis",
        cells=dict(scalar=len(mass)*4,matrix=len(mass)*3),
        convention="A=H+i T; T=rho/cap; S=I+2i A. Require [[I,S],[S*,I]] positive semidefinite.",
        necessity="For any unit vector v, absolute value of v* S v is at most 1. Its real part is 1-2 v*T v.",
        sufficiency="Set H=0. S=I-2T is a Hermitian contraction exactly when 0<=T<=I.",
        shrink_fraction_free_real_part=0., inherited_exact_brackets=n, witness_completions=completions,
        qualification="The finite rows do not determine a real partial wave or relate it across mass cells. No physical shrinkage estimate follows without the additional real-part relation, physical infrared prescription and normalization.",
        record="island_boundary.json"))


if __name__ == "__main__":
    main()
