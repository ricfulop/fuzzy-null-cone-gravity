"""Track unimodular column operations when finding an explicit product lift."""
from sympy import Matrix, eye, gcdex


def hermite_with_lifts(matrix):
    a = Matrix(matrix)
    t = eye(a.cols)

    def update(i,j,r,s,u,v):
        for m in (a,t):
            ci,cj=m[:,i],m[:,j]
            m[:,i],m[:,j]=r*ci+s*cj,u*ci+v*cj

    pivot=a.cols
    for i in range(a.rows-1,-1,-1):
        if not pivot:
            break
        pivot-=1
        for j in range(pivot-1,-1,-1):
            if a[i,j]:
                b,c=a[i,pivot],a[i,j]
                s,r,d=gcdex(c,b)
                update(pivot,j,r,s,-c//d,b//d)
        d=a[i,pivot]
        if d<0:
            a[:,pivot]=-a[:,pivot]
            t[:,pivot]=-t[:,pivot]
            d=-d
        if not d:
            pivot+=1
        else:
            for j in range(pivot+1,a.cols):
                n=a[i,j]//d
                a[:,j]-=n*a[:,pivot]
                t[:,j]-=n*t[:,pivot]
    H,L=a[:,pivot:],t[:,pivot:]
    assert matrix*L==H
    return H,L
