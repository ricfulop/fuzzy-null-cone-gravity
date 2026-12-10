"""Independent endpoint-series evaluation of the specified five-point ansatz."""
from decimal import Decimal as D, getcontext
from functools import lru_cache
from itertools import product
import math

import numpy as np

getcontext().prec = 68
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816")
HALF = D("0.5")
A = 56
SPOUGE = [(2 * PI).sqrt()] + [
    (-1)**(k-1) * D(A-k)**(D(k)-HALF) * D(A-k).exp() / math.factorial(k-1)
    for k in range(1, A)
]
SECTORS = ("hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi")


@lru_cache(maxsize=4096)
def gamma(x):
    if x < 0:
        return gamma(1 + x) / x
    z = x - 1
    terms = sum(SPOUGE[k] / (z+k) for k in range(1, A))
    return ((z+A)**(z+HALF)) * (-(z+A)).exp() * (SPOUGE[0]+terms)


def sin_pi(x):
    n = int(x.to_integral_value())
    x = (x-n)*PI
    term, total = x, x
    for k in range(1, 45):
        term *= -(x*x)/((2*k)*(2*k+1))
        total += term
    return total if n % 2 == 0 else -total


@lru_cache
def rule(size):
    nodes, weights = np.polynomial.legendre.leggauss(size)
    nodes = [D(str(x)) for x in nodes]
    raw = [D(str(w)) * (-1/(1-x*x)).exp() for x,w in zip(nodes, weights)]
    return [(D("1.75")+D("0.75")*x, w/sum(raw)) for x,w in zip(nodes,raw)]


def endpoint(a, b, d, p, q, terms):
    """Integrate y^(q-1)(1-y)^p 2F1(a,b;d;y) over [0,1/2]."""
    prev, cur, half_k = D(0), D(1), D(1)
    acc = D(0)
    for k in range(terms):
        acc += cur * half_k / (q+k)
        middle = -2*k*(k-1)+(2*p-d-a-b-1)*k+p*d-a*b
        lower = (k-1)*(k-2)+(a+b+1-2*p)*(k-1)+(p-a)*(p-b)
        prev, cur = cur, -(middle*cur+lower*prev)/((k+1)*(k+d))
        half_k *= HALF
    return HALF**q * acc


def disk_integral(a, b, c, d, e, terms):
    excess = d-a-b
    left = gamma(b)*gamma(d-b)/gamma(d) * endpoint(a,b,d,e-c-1,c,terms)
    right_regular = gamma(b)*gamma(excess)/gamma(d-a)
    right_branch = gamma(d-b)*gamma(-excess)/gamma(a)
    return (left
            + right_regular * endpoint(a,b,1-excess,c-1,e-c,terms)
            + right_branch * endpoint(d-a,d-b,1+excess,c-1,e-c+excess,terms))


def disk_form(s, terms):
    a,b,c,d,e = s
    i,j = d-a-b,e-b-c
    return (a*c*disk_integral(j,-a,1-d,1-a-b,1-c-d,terms),
            i*j*disk_integral(j+1,1-a,1-d,2-a-b,2-c-d,terms))


def bracket(x,y):
    return x[0]*y[1]-x[1]*y[0]


def invariants(l,t):
    return [[bracket(a,b)*bracket(c,d) for b,d in zip(l,t)] for a,c in zip(l,t)]


def cyclic(order):
    return zip(order,order[1:]+order[:1])


KLT = ((0,1,2,3,4),(1,0,3,2,4),(0,2,1,3,4),(2,0,3,1,4))


def swap(order):
    a,b,c,d,e = order
    return a,c,b,d,e


def kernel(l,t,size=24,terms=76,fixed=None):
    s = invariants(l,t)
    nodes = rule(size) if fixed is None else [(fixed,D(1))]
    rows=[]
    for left,right in (KLT[:2],KLT[2:]):
        co = [D(0) for _ in range(4)]
        for u,w in nodes:
            f,g = (disk_form([s[a][b]/u for a,b in cyclic(order)],terms)
                   for order in (left,right))
            weight = w*(u/PI)**2*sin_pi(s[left[0]][left[1]]/u)*sin_pi(s[left[2]][left[3]]/u)
            for index,(i,j) in enumerate(product(range(2),repeat=2)):
                co[index] += weight*f[i]*g[j]
        rows.append((left,right,co))
    return rows


def contract(rows, left, right):
    return sum(value * left(a) * right(b)
               for l,r,co in rows
               for value,(a,b) in zip(co,product((l,swap(l)),(r,swap(r)))))


def tree_kernel(s):
    return [(l,r,[s[l[0]][l[1]]*s[l[2]][l[3]],0,0,0])
            for l,r in (KLT[:2],KLT[2:])]


def parketaylor(sp, powers):
    num = math.prod(bracket(sp[i],sp[j])**n for i,j,n in powers)
    return lambda o: num/math.prod(bracket(sp[i],sp[j]) for i,j in cyclic(o))


def yms(l,t,negative,positive,trace,parity):
    a,b = (t,l) if parity else (l,t)
    s = invariants(l,t)

    def contraction(g,k):
        numerator = -bracket(a[negative],a[k])*bracket(b[k],b[positive])
        denominator = ((1 if parity else -1)*bracket(b[negative],b[positive]) if g == negative
                       else (-1 if parity else 1)*bracket(a[negative],a[positive]))
        return numerator/denominator

    def emit(endpoint, legs):
        total, prior = 1, []
        for leg in legs:
            mass = s[endpoint][leg] + sum(s[leg][old] for old in prior)
            if prior:
                mass += sum(s[endpoint][old] for old in prior)
            total *= contraction(leg,endpoint)/mass
            prior.append(leg)
        return total

    def amplitude(order):
        start = order.index(trace[0])
        order = order[start:]+order[:start]
        ends = [n for n,i in enumerate(order) if i in trace]
        scalars = tuple(order[i] for i in ends)
        gaps = [order[i+1:j] for i,j in zip(ends,ends[1:]+[len(order)])]
        if positive is None:
            i = next(k for k,g in enumerate(gaps) if g)
            x,y = scalars[i],scalars[(i+1)%3]
            # For parity reversal the opposite bracket family changes sign.
            other_sign = 1 if parity else -1
            value = other_sign*bracket(b[x],b[y])/(bracket(b[x],b[negative])*bracket(b[negative],b[y]))
            return value if scalars == trace else -value
        value = 0
        for cuts in product(*(range(len(g)+1) for g in gaps)):
            line_orders = [(gaps[i][:cuts[i]],gaps[i-1][cuts[i-1]:][::-1]) for i in range(3)]
            streams = [tuple(set_interleave(*lines)) for lines in line_orders]
            contribution = math.prod(sum(emit(k,stream) for stream in arrangements)
                                     for k,arrangements in zip(scalars,streams))
            value += (-1)**(2-sum(cuts))*contribution
        return value if scalars == trace else -value

    return amplitude


def set_interleave(left,right):
    if not left or not right:
        yield left+right
    else:
        for rest in set_interleave(left[1:],right):
            yield left[:1]+rest
        for rest in set_interleave(left,right[1:]):
            yield right[:1]+rest


def builders(l,t,sector,parity=False,mode="default"):
    sp = [tuple(-x if k == 0 else x for k,x in enumerate(v)) for v in t] if parity else l
    b = 1 if mode == "collinear" else 2
    c = b+1
    powers = {
        "hhhhh": (((0,b,4),),((0,b,4),)),
        "hhh_gg": (((0,b,4),),((0,b,2),(0,c,2))),
        "hhh_psipsi": (((0,b,3),(0,c,1)),((0,b,2),(0,c,2))),
        "hh_g_psipsi": (((0,b,3),(0,c,1)),((0,b,2),(0,c,2))),
    }
    left,right = (parketaylor(sp,p) for p in powers[sector])
    if sector == "hh_g_psipsi":
        if len(l) == 5:
            right = yms(l,t,0,4,(2,3,1),parity) if mode=="grav" else yms(l,t,0,1,(2,3,4),parity)
        elif mode in {"grav","collinear"}:
            right = yms(l,t,0,None,(2,3,1) if mode=="grav" else (1,2,3),parity)
    return left,right


def vs(s,t,u):
    return math.prod(gamma(1-x/u)/gamma(1+x/u) for x in (s,t,-s-t))


def four(l,t,sector,parity,mode="default",dressed=True,size=24):
    s = invariants(l,t)
    a,b = builders(l,t,sector,parity,mode)
    value = s[0][1]*a((0,1,2,3))*b((0,1,3,2))
    if dressed:
        value *= sum(w*vs(s[0][1],s[1][2],u) for u,w in rule(size))
    return value
