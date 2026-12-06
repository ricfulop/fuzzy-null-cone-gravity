"""Maurer–Cartan, scalar Laplacian and oriented cycle checks."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
import sympy as sp
from supergravity import B, matrix

STACKS = {
    "a": (4, ((1,0),(3,1),(3,-1))),
    "b": (1, ((0,1),(1,0),(0,-1))),
    "c": (1, ((0,1),(0,-1),(1,0))),
    "h1": (3, ((2,1),(1,0),(2,-1))),
    "h2": (3, ((2,1),(2,-1),(1,0))),
    "o": (4, ((1,0),(1,0),(1,0))),
}
E = [sp.eye(6)[:,i] for i in range(6)]


def algebra(b=B):
    c={}
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        c[j,k]=-b[i,i]*E[i]
        c[j+3,k+3]=16*E[i]
        c[j,k+3]=b[i,k]*E[i+3]
        c[j+3,k]=b[i,j]*E[i+3]
    c.update({(j,i):-v for (i,j),v in c.items()})
    return c


def jacobi(c):
    zero=sp.zeros(6,1)
    return all(c.get((j,k),zero).T*sp.Matrix.vstack(
        *[c.get((i,l),zero).T for l in range(6)]) + c.get((k,i),zero).T*sp.Matrix.vstack(
        *[c.get((j,l),zero).T for l in range(6)]) + c.get((i,j),zero).T*sp.Matrix.vstack(
        *[c.get((k,l),zero).T for l in range(6)]) == zero.T
               for i,j,k in combinations(range(6),3))


def bracket(c,x,y):
    return sum((x[i]*y[j]*v for (i,j),v in c.items()),sp.zeros(6,1))


def curvature(c, weights):
    adj=[sp.Matrix.hstack(*[bracket(c,x,y) for y in E]) for x in E]
    killing=[sp.trace(a*a) for a in adj]
    norm=sum(Q(int(v[k])**2)*weights[k]/(weights[i]*weights[j])
             for (i,j),v in c.items() for k in range(6))
    value=-norm/4-sum(Q(int(b),2)/g for b,g in zip(killing,weights))
    return killing,value


def d_eval(c,form,vs):
    return sum((-1)**(i+j)*form([bracket(c,vs[i],vs[j]),
                  *[v for k,v in enumerate(vs) if k not in (i,j)]])
               for i,j in combinations(range(len(vs)),2))


def basis_form(indices):
    return lambda vs: sp.Matrix.hstack(*vs)[list(indices),:].det()


def periods_and_bianchi(c):
    odd3=[(3,4,5),(3,1,2),(0,4,2),(0,1,5)]
    basis=[basis_form(i) for i in odd3]
    H=lambda vs: sum(a*f(vs) for a,f in zip((-12,1,1,1),basis))
    omega=lambda vs: -sum(basis_form((i,i+3))(vs) for i in range(3))
    triples=[list(vs) for vs in combinations(E,3)]
    d_omega=[d_eval(c,omega,vs) for vs in triples]
    assert all(H(vs)==-a/4 for vs,a in zip(triples,d_omega))
    assert all(d_eval(c,H,list(vs))==0 for vs in combinations(E,4))
    # Eq. (6.6), Poincare current of signed brane excess in the beta basis.
    sums=charge_sum(STACKS)
    rhs=(16,0,0,0)
    current=[sp.Rational(2)*sum((p-q)*f(vs) for p,q,f in zip(sums,rhs,basis))
             for vs in triples]
    # Source signs here pair with F2 = q*sum(omega) and dF2 + m H.
    assert all(d+cur==0 for d,cur in zip([-2*z for z in d_omega],current))
    return {"H_exact":True,"smeared_bianchi_residual":0}


def charges(w):
    (n1,m1),(n2,m2),(n3,m3)=w
    return sp.Matrix([n1*n2*n3,n1*m2*m3,m1*n2*m3,m1*m2*n3])


def shift(w):
    (n1,m1),(n2,m2),(n3,m3)=w
    return sp.Matrix([m1*m2*m3,-m1*n2*n3,-n1*m2*n3,-n1*n2*m3])


def charge_sum(stacks):
    return sum((n*charges(w) for n,w in stacks.values()),sp.zeros(4,1))


def tadpole(sums, h=8, q=6):
    return sums+sp.Matrix([24*(q-h),-2*(q-h),-2*(q-h),-2*(q-h)])-sp.Matrix([16,0,0,0])


def calibrated(w):
    real,imag=1,0
    for n,m in w:
        real,imag=real*n-12*imag*m,real*m+imag*n
    return imag==0 and real>0


def intersection(w,v):
    return prod(n*s-m*r for (n,m),(r,s) in zip(w,v))


def closed(c,w):
    plane=[n*E[i]+m*E[i+3] for i,(n,m) in enumerate(w)]
    return all(not any(w[k][0]*v[k+3]-w[k][1]*v[k] for k in range(3))
               for v in [bracket(c,plane[i],plane[j]) for i,j in combinations(range(3),2)])


def branes(c):
    a=matrix(sp.Symbol("h"),-12*sp.Symbol("h"))
    shifts={key:shift(w) for key,(_,w) in STACKS.items()}
    rows={key:{"closed":closed(c,w),"calibrated_plane":calibrated(w),
               "off_shell":list(map(int,a*shifts[key]))}
          for key,(_,w) in STACKS.items()}
    for key,(_,w) in STACKS.items():
        mirror=tuple((n,-m) for n,m in w)
        assert closed(c,mirror)==rows[key]["closed"]
        assert calibrated(mirror) and a*shift(mirror)==-a*shifts[key]
    m1=((-2,-1),(2,1),(2,1))
    m1_charge=charges(m1)
    assert calibrated(m1) and closed(c,m1) and a*shift(m1)==sp.zeros(4,1)
    added=sp.Symbol("N")
    assert (tadpole(charge_sum(STACKS)+added*m1_charge)[0]
            +12*tadpole(charge_sum(STACKS)+added*m1_charge)[1])==-32*added
    replacement=80*charges(STACKS["o"][1])+2*m1_charge
    assert tadpole(replacement)==sp.zeros(4,1)
    wrappings={name:w for name,(_,w) in STACKS.items()}
    wrappings.update({name+"'":tuple((n,-m) for n,m in w) for name,w in list(wrappings.items())})
    marks=[("a","b"),("a","c"),("b","c"),("a","h1"),("a","h1'"),("a","h2"),
           ("a","h2'"),("b","h2"),("c","h1"),("h1","h2'")]
    toroidal={a+":"+b:intersection(wrappings[a],wrappings[b]) for a,b in marks}
    rank=sp.Matrix.hstack(*shifts.values()).rank()
    classes=[(1,0),(0,1),(1,1),(-1,0),(0,-1),(-1,-1)]
    maxima=max(abs(a*d-b*c0) for (a,b),(c0,d) in product(classes,repeat=2))
    return {"table2":rows,"table3_signed":toroidal,"literal_shift_rank":rank,
            "cover_orbit_max_intersection":maxima,"general_h3_example":3,
            "M1_gauging":list(map(int,shift(m1))),"M1_calibrated_charge":list(map(int,m1_charge)),
            "replacement_o_and_pair":[80,2],"replacement_tadpole":[0]*4,
            "N2_tadpole":list(map(int,tadpole(charge_sum(STACKS),q=4)))}


def casimir(j):
    return j*(j+1)


def bottom(eligible, max_twice_spin):
    entries=[]
    for p,q in product(eligible,repeat=2):
        if p+q and p+q<=max_twice_spin:
            j,k,total=Q(p,2),Q(q,2),Q(abs(p-q),2)
            entries.append((casimir(j)+casimir(k)+casimir(total),p,q))
    return min(entries)[0]


def a5_multiplicity(j):
    # Rotation classes in SO(3). Coefficients of Chebyshev U_{2j}
    # evaluate the character at the cosines of the half angles.
    order5=(1+sp.sqrt(5))/4, (sp.sqrt(5)-1)/4
    return sp.simplify(((2*j+1)+15*sp.chebyshevu(2*j,0)
                        +20*sp.chebyshevu(2*j,sp.Rational(1,2))
                        +12*sum(sp.chebyshevu(2*j,x) for x in order5))/60)


def iwasawa():
    # Vectors in the source's 1-based notation. Integral coordinates and
    # rational subalgebras let the orbits descend for a Malcev lattice.
    c={(1,2):E[0],(3,4):E[0],(2,3):E[5],(1,4):E[5]}
    c.update({(j,i):-v for (i,j),v in c.items()})
    a=[E[0],E[1],E[2]]
    b=[E[5],E[3]+E[1],E[4]-E[2]]
    assert bracket(c,a[1],a[2])==a[0]
    assert bracket(c,b[1],b[2])==2*b[0]
    assert abs(sp.Matrix.hstack(*a,*b).det())==1
    re_terms=[((3,4,5),1),((1,2,5),1),((0,2,3),-1),((0,1,4),-1)]
    im_terms=[(0,1,2),(0,3,4),(1,4,5),(2,3,5)]
    for cycle in (a,b):
        assert all(basis_form(pair)([v,w])==0 for pair in [(0,5),(1,3),(2,4)]
                   for v,w in combinations(cycle,2))
        assert sum(sign*basis_form(idx)(cycle) for idx,sign in re_terms)==0
        assert sum(basis_form(i)(cycle) for i in im_terms)>0
    three=list(combinations(E,3))
    four=list(combinations(E,4))
    two_forms=list(map(basis_form,combinations(range(6),2)))
    three_forms=list(map(basis_form,combinations(range(6),3)))
    d2=sp.Matrix([[d_eval(c,f,list(vs)) for f in two_forms] for vs in three])
    d3=sp.Matrix([[d_eval(c,f,list(vs)) for f in three_forms] for vs in four])
    return {"b3_cover":20-d2.rank()-d3.rank(),"complementary_calibrated_planes":True}


def geometry():
    c=algebra()
    assert jacobi(c)
    wrong=B.copy()
    wrong[0,1]=8
    assert not jacobi(algebra(wrong))
    assert [sp.trace(sp.Matrix.hstack(*[bracket(c,x,y) for y in E])) for x in E]==[0]*6
    x=[E[i]/8+E[i+3]/16 for i in range(3)]
    y=[E[i]/8-E[i+3]/16 for i in range(3)]
    for i in range(3):
        assert bracket(c,x[i],x[(i+1)%3])==x[(i+2)%3]
        assert bracket(c,y[i],y[(i+1)%3])==y[(i+2)%3]
        assert all(bracket(c,x[i],yj)==sp.zeros(6,1) for yj in y)
    weights=[sp.Rational(1,12)]*3+[1]*3
    gram=sp.Matrix.hstack(*x,*y).T*sp.diag(*weights)*sp.Matrix.hstack(*x,*y)
    k, r=curvature(c,[Q(1,12)]*3+[Q(1)]*3)
    assert gram.inv().extract([0,3],[0,3])==sp.Matrix([[256,128],[128,256]])
    cover=bottom(range(0,25),24)
    central=bottom(range(0,25,2),24)
    ico_list=[int(a5_multiplicity(j)) for j in range(7)]
    assert ico_list==[1,0,0,0,0,0,1]
    ico=2*casimir(6)
    # Unit round S3: orthonormal basis with structure constant 2.
    round_s3={(i,(i+1)%3):2*E[(i+2)%3] for i in range(3)}
    round_s3.update({(j,i):-v for (i,j),v in round_s3.items()})
    _, round_curvature=curvature(round_s3,[Q(1)]*6)
    _, flat_curvature=curvature({},[Q(1)]*6)
    return {"killing":list(map(int,k)),"curvature_ttau":str(r),
            "cover_spin2_128_units":str(cover),"spin2_R_ratio":str(128*cover/r),
            "central_quotient_spin2_128_units":str(central),
            "binary_icosahedral_spin2_128_units":str(ico),
            "binary_icosahedral_h8_to_cover_factor":str(ico/cover),
            "P3":{"round_s3_R":int(round_curvature),
                  "round_s3_first_scalar":int(4*casimir(Q(1,2))),
                  "flat_t6_R":int(flat_curvature)},
            "N1_jacobi":False,**periods_and_bianchi(c),**branes(c),"iwasawa":iwasawa()}
