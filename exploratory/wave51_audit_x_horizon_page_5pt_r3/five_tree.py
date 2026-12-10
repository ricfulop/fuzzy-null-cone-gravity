"""Type-II KLT sine kernel and exact superamplitude components."""
from functools import cache
from fractions import Fraction
from itertools import combinations
from math import prod

import mpmath

MP = mpmath.mp.clone()
MP.dps = 76
PAIRS = (((0,1,2,3,4),(1,0,3,2,4)),((0,2,1,3,4),(2,0,3,1,4)))
UNIVERSE = frozenset(range(4))
P = ((),())
M = (tuple(UNIVERSE),)*2
V = ((),(2,3))
U = (tuple(UNIVERSE),(0,1))
A = ((0,),(0,1))
D = ((1,2,3),(2,3))
B = ((1,2,3),())
SECTORS = {"hhhhh":(M,M,P,P,P),"hhh_gg":(M,U,V,P,P),"hhh_psipsi":(M,D,A,P,P),
           "hh_g_psipsi":(M,V,A,B,P)}


def bracket(a,b):
    return a[0]*b[1] - a[1]*b[0]


def cycle(order):
    return zip(order,order[1:]+order[:1])


def numeric(z, ctx=MP):
    return ctx.mpf(z.numerator)/z.denominator if isinstance(z,Fraction) else ctx.convert(z)


def adjacent(inv,order,tension):
    return tuple(inv[a][b]/tension for a,b in cycle(order))


def switched(order):
    return (order[0],order[2],order[1],order[3],order[4])


def component(l,t,legs,side):
    words = [state[side] for state in legs]
    n = len(l)
    if sum(map(len,words))==4*n-8 and sum(map(len,words))!=8:
        words = [UNIVERSE.difference(word) for word in words]
        spins = t
    else:
        spins = l
    pairs = [tuple(i for i,word in enumerate(words) if f in word) for f in range(4)]
    if any(len(pair)!=2 for pair in pairs):
        return lambda order: 0
    indices = [i for pair in pairs for i in pair]
    sign = (-1)**sum(a>b for a,b in combinations(indices,2))
    value = sign*prod(bracket(spins[i],spins[j]) for i,j in pairs)
    return lambda order: value/prod(bracket(spins[i],spins[j]) for i,j in cycle(order))


def invariant(l,t):
    return tuple(tuple(bracket(a,c)*bracket(b,d) for c,d in zip(l,t)) for a,b in zip(l,t))


def gamma_ratio(ctx, num, den):
    return ctx.exp(ctx.fsum(ctx.loggamma(z) for z in num)-ctx.fsum(ctx.loggamma(z) for z in den))


@cache
def quadrature(n, displacement=0):
    # Real Legendre weights define the real bump normalization.  The smooth
    # complex path is z=x-i*depth*(1-x^2) with the same endpoints.
    x,w = MP.gauss_quadrature(n,"legendre")
    d = -MP.j*numeric(displacement)
    normal = MP.fsum(weight*MP.exp(-1/(1-node*node)) for node,weight in zip(x,w))
    result = []
    for node,weight in zip(x,w):
        z = node+d*(1-node*node)
        result.append(((7+3*z)/4,weight*(1-2*d*node)*MP.exp(-1/(1-z*z))/normal))
    return result


def vs(ctx, invariants):
    return gamma_ratio(ctx,[1-x for x in invariants],[1+x for x in invariants])


def four(l,t,states,nodes):
    inv = invariant(l,t)
    left,right = (component(l,t,states,side) for side in (0,1))
    tree = numeric(inv[0][1]*left((0,1,2,3))*right((0,1,3,2)))
    st = tuple(numeric(x) for x in inv[0][1:])
    return tuple(tree*MP.fsum(w*vs(MP,[v/T for v in st]) for T,w in row) for row in nodes)


def pair_weights(ctx,inv,tension,left):
    a,b,c,d,_ = left
    return (tension/ctx.pi)**2 * ctx.sinpi(inv[a][b]/tension) * ctx.sinpi(inv[c][d]/tension)


def half_integral(ctx,a,b,d,p,q,terms):
    # Integrate the power series of (1-y)^p F(a,b;d;y) on [0,1/2].
    # The hypergeometric differential equation gives a three-term recursion.
    prev, now = ctx.zero,ctx.one
    integral = ctx.zero
    for k in range(terms):
        integral += now/(q+k)
        middle = p*d-a*b+(2*p-d-a-b+1)*k-2*k*k
        lower = (p-a-k+1)*(p-b-k+1)
        prev,now = now,-(middle*now/2+lower*prev/4)/((k+1)*(d+k))
    return ctx.power(ctx.mpf(".5"),q)*integral


def hard_disk(ctx, params, terms=105):
    """MSS form factors by two half-interval series and Gauss continuation."""
    a,b,c,d,e = params
    i,j = d-a-b,e-b-c
    vals = []
    for m,k in ((0,a*c),(1,i*j)):
        u,v,w = j+m,-a+m,1-d
        x,y = 1-a-b+m,1-c-d+m
        h = x-u-v
        left = ctx.beta(v,x-v)*half_integral(ctx,u,v,x,y-w-1,w,terms)
        rr = gamma_ratio(ctx,(v,h),(x-u,))*half_integral(ctx,u,v,1-h,w-1,y-w,terms)
        rs = gamma_ratio(ctx,(x-v,-h),(u,))*half_integral(ctx,x-u,x-v,1+h,w-1,y-w+h,terms)
        vals.append(k*(left+rr+rs))
    return tuple(vals)
