"""General untwisted-base Euler formula via three codimension-two blowups.

Independent of the chosen KS fan and of the numerical Chow/localization code.
S7=S9=K, smooth transverse stacks, and the fixed Y31 top phase.
"""
from functools import cache
from itertools import combinations
from math import prod

from sympy import Poly, expand, symbols

from base import fan, unit

A,B,K,C2,C3,X,Y,E,F,Z = symbols("A B K C2 C3 X Y E F Z")
V=(A,B,K,C2,C3,X,Y,E,F,Z)


def push(poly,exc,d1,d2):
    """Segre push using (d1-exc)(d2-exc)=0; pi_*exc=0."""
    total=0
    for (e,),c in Poly(poly,exc).terms():
        if e==0:
            total+=c
        elif e>=2:
            total-=c*d1*d2*sum(d1**j*d2**(e-2-j) for j in range(e-1))
    return expand(total)


@cache
def euler_polynomial():
    # Remove the two original stack roots from c(TB), then multiply the
    # transformed stack/fiber factors from the final toric Euler sequence.
    base=[1,K,C2,C3]
    for d in (A,B):
        base=[sum(base[j]*(-d)**(i-j) for j in range(min(i,3)+1))
              for i in range(5)]
    roots=[A-E,E,B-F,F-Z,Z,X,X-E-Z,Y-F,Y]
    total=[sum(base[i-j]*sum(map(prod,combinations(roots,j))) for j in range(i+1))
           for i in range(5)]
    p=K+2*X+2*Y-E-F-Z
    chi=expand(p*sum(total[j]*(-p)**(4-j) for j in range(5)))
    chi=push(chi,Z,F,X-E)
    chi=push(chi,F,B,Y)
    chi=push(chi,E,A,X)
    # Integrate the two P1 fibers of the original product bundle.
    return expand(chi).coeff(X,1).coeff(Y,1)


def evaluate(index,w2,w3):
    b=fan(index)
    forms=[unit(w2),unit(w3),(1,)*9]
    c2=[(unit(a),unit(d)) for a,d in combinations(range(9),2)]
    out=0
    for exponents,c in Poly(euler_polynomial(),A,B,K,C2,C3).terms():
        sub=[d for d,e in zip(forms,exponents[:3],strict=True) for _ in range(e)]
        if exponents[3]:
            n=sum(b.integrate_cubic([*sub,*p]) for p in c2)
        elif exponents[4]:
            n=len(b.cones)
        else:
            n=b.integrate_cubic(sub)
        out+=int(c)*n
    return out


if __name__=="__main__":
    print(euler_polynomial())
    for index,a,b in ((410,4,6),(410,6,4),(410,2,3),(356,1,0),(420,0,4)):
        print(index,a,b,evaluate(index,a,b))
