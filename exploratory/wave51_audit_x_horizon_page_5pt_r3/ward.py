"""Polarization-linear Yang–Mills currents over the rationals."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations

from five_tree import bracket


def scale(c, v):
    return tuple(c*x for x in v)


def add(*vectors):
    return tuple(map(sum,zip(*vectors)))


def outer(l,r):
    return tuple(x*y for x in l for y in r)+(Q(0),)


def inner(a,b):
    return (a[0]*b[3]+a[3]*b[0]-a[1]*b[2]-a[2]*b[1])/2+a[4]*b[4]


def slash(p, v):
    a,b,c,d,_ = p
    r,s,t,u = v
    return (a*t+b*u,c*t+d*u,d*r-b*s,-c*r+a*s)


def vector_current(l,t,states,insertion=None):
    momenta = tuple(outer(x,y) for x,y in zip(l,t))
    size = list(map(len,states))
    root = next(i for i,n in enumerate(size) if n in (0,4))
    zv,zs = (Q(0),)*5,(Q(0),)*4
    external = []
    for i,n in enumerate(size):
        if i==insertion:
            external.append((momenta[i],zs))
        elif n in (0,4):
            j = next(j for j in range(len(l)) if bracket(l[j],l[i])*bracket(t[j],t[i]))
            if n==0:
                pol = scale(1/bracket(l[j],l[i]),outer(l[j],t[i]))
            else:
                pol = scale(1/bracket(t[j],t[i]),outer(l[i],t[j]))
            external.append((pol,zs))
        elif n==2:
            external.append(((Q(0),)*4+(Q(1),),zs))
        else:
            external.append((zv,l[i]+(Q(0),Q(0)) if n==3 else (Q(0),Q(0),t[i][1],-t[i][0])))

    @cache
    def momentum(seq):
        return add(*(momenta[i] for i in seq))

    def vertices(seq):
        p = momentum(seq)
        vec,spin = zv,zs
        for i in range(1,len(seq)):
            left,right = seq[:i],seq[i:]
            el,sl = current(left)
            er,sr = current(right)
            pl,pr = momentum(left),momentum(right)
            vec = add(vec,scale(2*inner(pr,el),er),scale(-2*inner(pl,er),el),
                      scale(inner(el,er),add(pl,scale(-1,pr))))
            if any(sl) and any(sr):
                vec = add(vec,scale(2,outer(sl[:2],(-sr[3],sr[2]))),
                          scale(2,outer(sr[:2],(-sl[3],sl[2]))))
            if any(sl) or any(sr):
                spin = add(spin,slash(p,add(slash(el,sr),scale(-1,slash(er,sl)))))
            for cut in range(i+1,len(seq)):
                em,_ = current(seq[i:cut])
                en,_ = current(seq[cut:])
                vec = add(vec,scale(2*inner(el,en),em),scale(-inner(el,em),en),
                          scale(-inner(em,en),el))
        return vec,spin

    @cache
    def current(seq):
        if len(seq)==1:
            return external[seq[0]]
        p = momentum(seq)
        return tuple(scale(1/inner(p,p),v) for v in vertices(seq))

    def partial(order):
        index = order.index(root)
        seq = order[index+1:]+order[:index]
        fermions = [i for i in seq if size[i]%2]
        parity = (-1)**sum(a>b for a,b in combinations(fermions,2))
        return parity*inner(vertices(seq)[0],external[root][0])

    return partial
