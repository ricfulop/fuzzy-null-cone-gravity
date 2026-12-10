"""Type-II KLT sine kernel and exact superamplitude components."""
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

def bracket(a,b):
    return a[0]*b[1] - a[1]*b[0]


def cycle(order):
    return zip(order,order[1:]+order[:1])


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


def pair_weights(ctx,inv,tension,left):
    a,b,c,d,_ = left
    return (tension/ctx.pi)**2 * ctx.sinpi(inv[a][b]/tension) * ctx.sinpi(inv[c][d]/tension)


STATES = {
    "hhhhh":(M,P,M,P,P), "hhh_gg":(M,P,U,V,P), "hhh_psipsi":(M,P,D,A,P),
    "hh_g_psipsi":(M,P,A,B,V), "hh_g_psipsi_central_fermion":(M,P,V,A,B),
}
TRANSFERS = (-.4, -.3)


def geometry(ctx,S,t,u,w):
    t,u = ctx.mpf(t),ctx.mpf(u)
    kappa = -t-u+ctx.sqrt(t*u)
    s = ctx.mpc(S,3*w)
    jet = ctx.mpc(ctx.sqrt(kappa*S),w)
    root = ctx.sqrt(s)
    pp,pm,qp,qm = (s-jet+t)/root,-t/root,-u/root,(s-jet+u)/root
    cp,cm = (jet-t+u)/root,(jet-u+t)/root
    x = ctx.sqrt(pp*pm)
    y = (cp*cm-pp*pm-qp*qm)/(2*x)
    z = ctx.sqrt(qp*qm-y*y)
    momenta = [(-root,0,0,0),(pp,pm,x,x),(0,-root,0,0),
               (qp,qm,y+1j*z,y-1j*z),(cp,cm,-x-y-1j*z,-x-y+1j*z)]
    l,sq = [],[]
    for plus,minus,transverse,bar in momenta:
        if abs(plus)>abs(minus):
            # Fix the little-group phase of the two incoming spinors.
            r = ctx.sqrt(-plus if plus==-root else plus)
            l.append((r,bar*r/plus))
            sq.append((plus/r,transverse/r))
        else:
            r = ctx.sqrt(-minus if minus==-root else minus)
            l.append((transverse*r/minus,r))
            sq.append((bar/r,minus/r))
    inv = invariant(l,sq)
    return inv,l,sq


def central(order):
    for i in range(5):
        o = order[i:]+order[:i]
        if set((o[4],o[0])) in ({0,4},{2,4}):
            return o
    raise ValueError("Missing central-negative cyclic gauge")
