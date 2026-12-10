"""Contour residues and mixed-helicity partial waves at fixed tension."""
from math import factorial, prod

import numpy as np
from scipy.special import eval_jacobi, gamma
from singularities import jacobi_projection


def contour(n, t, radius):
    s=n+radius*np.exp(2j*np.pi*np.arange(96)/96)
    u=-s-t
    vs=gamma(1-s)*gamma(1-t)*gamma(1-u)/(gamma(1+s)*gamma(1+t)*gamma(1+u))
    residue=np.mean(vs*(s-n))
    expected=-t*(-n-t)*prod((a+t)**2 for a in range(1,n))/(factorial(n-1)*factorial(n))
    return {"n":n,"t":t,"radius":radius,"residue":[float(residue.real),float(residue.imag)],
            "target":expected,"relative":float(abs(residue-expected)/abs(expected))}


def wigner(j,m,p,x):
    z=1-2*x
    norm=np.sqrt(factorial(j+m)*factorial(j-m)/(factorial(j+p)*factorial(j-p)))
    return norm*(-np.sqrt(x))**(m-p)*np.sqrt(1-x)**(m+p)*eval_jacobi(j-m,m-p,m+p,z)


def coupled_level(n,count):
    x,w=np.polynomial.legendre.leggauss(count)
    x,w=(x+1)/2,w/2
    # Positive spectral convention -Res[V4/(stu)], with fixed tension a=1.
    common=np.ones_like(x)/(n*factorial(n-1)*factorial(n))
    for a in range(1,n):
        common *= (a-n*x)**2
    at,au=n*x,n*(1-x)
    # Adopt the Wave 49 linear opposite-helicity block. The contact cut is
    # regular at the fixed-tension poles and is outside this residue test.
    spins=(4,2,1)
    p={(0,0):au**4, (1,1):au**4, (2,2):au**2*(au**2+1.5*n*at),
       (0,1):au**3*at, (0,2):au**2.5*at**1.5, (1,2):-au**3.5*at**.5}
    table=[]
    for j in range(2,2*n+5):
        channels=tuple(i for i in range(3) if j>=spins[i])
        matrix=np.zeros((len(channels),len(channels)))
        for a,i in enumerate(channels):
            for b,k in enumerate(channels[a:],a):
                value=(2*j+1)*np.dot(w,common*p[i,k]*wigner(j,spins[i],spins[k],x))
                matrix[a,b]=matrix[b,a]=value
        table.append({"J":j,"channels":channels,"matrix":matrix.tolist(),
                      "eigenvalues":np.linalg.eigvalsh(matrix).tolist()})
    return table


def run():
    elastic=[{"n":n,"active":[float(jacobi_projection(n,j)) for j in range(4,2*n+3)],
              "exact":[str(jacobi_projection(n,j)) for j in range(4,2*n+5)]} for n in range(1,6)]
    coupled=[]
    for n in range(1,4):
        a,b=[coupled_level(n,size) for size in (48,96)]
        drift=max(np.max(np.abs(np.array(x["matrix"])-y["matrix"])) for x,y in zip(a,b))
        minima=[min(min(r["eigenvalues"]) for r in b if len(r["channels"])==dim) for dim in (2,3)]
        coupled.append({"n":n,"minima":minima,"drift":float(drift),"rows":b})
    contours=[[contour(n,t,radius) for t in (-.17,-.33) for radius in (.02,.04)] for n in range(1,6)]
    return elastic,coupled,contours
