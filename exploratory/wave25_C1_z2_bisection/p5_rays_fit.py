from fractions import Fraction as F
# monomials of 1408.6831 eq (4.3): (u,v,w) exponents and (e0..e4) exponents
mons = {
 "w2":  ((0,0,2),(0,0,1,2,1)),
 "b0":  ((2,0,1),(1,0,0,1,1)),
 "b1":  ((1,1,1),(0,0,0,0,0)),
 "b2":  ((0,2,1),(0,1,1,0,0)),
 "c0":  ((4,0,0),(3,1,0,1,2)),
 "c1":  ((3,1,0),(2,1,0,0,1)),
 "c2":  ((2,2,0),(2,2,1,0,1)),
 "c3":  ((1,3,0),(2,3,2,0,1)),
 "c4":  ((0,4,0),(2,4,3,0,1)),
}
# fibre rays u=(1,0), v=(-1,-2), w=(0,1); exp_u = m1+1, exp_w = m2+1, exp_v = -m1-2m2+1
out={}
for k,(fx,ex) in mons.items():
    m1=fx[0]-1; m2=fx[2]-1
    assert -m1-2*m2+1==fx[1], k
    m3=ex[0]-1
    out[k]=(m1,m2,m3)
print(out)
# fit e_j = (x,y,1): exp = x m1 + y m2 + m3 + 1
import itertools
for j in range(1,5):
    sol=None
    for x in range(-4,5):
        for y in range(-4,5):
            if all(x*out[k][0]+y*out[k][1]+out[k][2]+1==mons[k][1][j] for k in mons):
                sol=(x,y,1)
    print("e%d"%j, sol)
