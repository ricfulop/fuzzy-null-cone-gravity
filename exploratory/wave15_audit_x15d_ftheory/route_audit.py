"""Arithmetic gates for the direct Standard Model route and a rank counterexample."""
from fractions import Fraction as Q

from sympy import Matrix, symbols


def run():
    # Cvetič et al. Eq. (9), anticanonical volume for the Bies et al. P39 case.
    k = 18
    d3 = 12+Q(5*k,8)-Q(45,2*k)
    genus = 1+9*k//2
    degree = genus-1+3
    assert (d3,genus,degree)==(22,82,84)
    assert 4-(degree+1-genus)==1  # Shared lepton/Higgs curve.
    x,y = symbols("x y")
    p,q = symbols("p q")
    # Three or more distinct points do not force three independent residue
    # vectors. Even when each factor is nonzero, this example is rank one.
    left = Matrix([1,x,x*x]).subs(x,p)
    right = Matrix([1,y,y*y]).subs(y,q)
    residue = left*right.T
    total = sum((weight*residue for weight in range(1,17)),Matrix.zeros(3))
    assert total.rank()==1
    return {"P39_anticanonical_cube": k, "P39_D3_available": int(d3), "P39_doublet_genus":genus,
            "P39_doublet_degree":degree, "target_shared_doublet_h0_h1":[4,1],
            "counterexample_rank_from_16_nonzero_residues":int(total.rank())}


if __name__ == "__main__":
    print(run())
