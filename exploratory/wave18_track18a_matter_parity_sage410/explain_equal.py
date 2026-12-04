"""Exact minimizing witness for chosen and benchmark stack pairs."""
from fractions import Fraction as Q

from base import add, dot, fan, scale, screen, stretch, unit


def equality():
    base = fan(410)
    _,_,mori,_,verts,embed,jstar,*_ = stretch(410)
    direction = (0,1,1,1,0,1)
    assert all(dot(c,direction) >= 0 for c in mori)
    witness=add(jstar,scale(Q(1,2),direction))
    assert all(dot(c,witness) >= 1 for c in mori)
    volumes=[]
    # Use 2J to keep the localization engine in its integral domain.
    for i in (4,6):
        d=unit(i)
        span=embed(scale(2,witness))
        volumes.append(Q(base.integrate_cubic([span,span,d]),8))
    assert volumes == [Q(3,2),Q(3,2)]
    table=screen(410)["mixed_stack_volumes"]
    assert min(Q(v) for row in table[4] for v in row)==Q(3,2)
    assert min(Q(v) for row in table[2] for v in row)==5
    assert min(Q(v) for row in table[3] for v in row)==5
    scaled=embed(scale(2,witness))
    tau_k=Q(base.integrate_cubic([scaled,scaled,(1,)*9]),8)
    return {"W2_W3":[4,6],"lower_and_upper":str(volumes[0]),"tau_K_at_J_equal":str(tau_k),
            "J_equal":list(map(str,embed(witness))),
            "curve_areas":list(map(str,[dot(c,witness) for c in mori])),
            "J_multiplier_squared_interval":["16","52/3"],
            "benchmark":{"W2_W3":[2,3],"minimum":"5",
                         "J_multiplier_squared_interval":["24/5","26/5"]}}


if __name__=="__main__":
    print(equality())
