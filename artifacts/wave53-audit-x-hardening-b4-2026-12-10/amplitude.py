"""Exact split-signature Yang-Mills currents and gravitational KLT contraction."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import prod
import random


def bracket(a,b):
    return a[0]*b[1]-a[1]*b[0]


def mul(a,b):
    return tuple(a*x for x in b)


def add(*a):
    return tuple(map(sum,zip(*a)))


def outer(a,b):
    return tuple(x*y for x in a for y in b)


def dot(a,b):
    return (a[0]*b[3]+a[3]*b[0]-a[1]*b[2]-a[2]*b[1])/2 + sum(x*y for x,y in zip(a[4:],b[4:]))


def conserve(lam,til):
    total = add(*(outer(a,b) for a,b in zip(lam[2:],til[2:])))
    u,v = lam[:2]
    det = bracket(u,v)
    return (
        tuple(-bracket((total[i],total[i+2]),v)/det for i in (0,1)),
        tuple(-bracket(u,(total[i],total[i+2]))/det for i in (0,1)),
        *til[2:],
    )


def point(seed):
    rng = random.Random(seed)
    while True:
        lam = tuple((Q(1),Q(x)) for x in rng.sample(range(-15,16),6))
        til = conserve(lam,tuple((Q(rng.randint(-17,17)),Q(rng.randint(-17,17))) for _ in lam))
        mom = tuple(outer(a,b) for a,b in zip(lam,til))
        if all(any(m) and dot(m,m)==0 for m in mom) and all(
            dot(add(*(mom[i] for i in subset)),add(*(mom[i] for i in subset)))
            for length in (2,3) for subset in combinations(range(6),length)
        ):
            return lam,til


def bosonic_currents(lam,til,minus,ward=None,reference=31,scalars=()):
    """Color-ordered off-shell cubic and quartic Yang-Mills recursion."""
    mom = tuple((*outer(a,b),Q(0)) for a,b in zip(lam,til))
    ref = (Q(1),Q(reference))
    pol = tuple(
        mom[i] if ward==i else (Q(0),Q(0),Q(0),Q(0),Q(1)) if i in scalars else
        (*mul(1/bracket(til[i],ref),outer(lam[i],ref)),Q(0)) if i in minus else
        (*mul(1/bracket(ref,lam[i]),outer(ref,til[i])),Q(0))
        for i in range(len(lam))
    )

    @cache
    def momentum(word):
        return add(*(mom[i] for i in word))

    @cache
    def numerator(word):
        pieces = []
        for i in range(1,len(word)):
            first,second = word[:i],word[i:]
            a,b = current(first),current(second)
            p,q = momentum(first),momentum(second)
            pieces.extend((mul(dot(a,b),add(p,mul(-1,q))),
                           mul(dot(add(p,mul(2,q)),a),b),
                           mul(-dot(add(mul(2,p),q),b),a)))
        for i in range(1,len(word)-1):
            for j in range(i+1,len(word)):
                a,b,c = (current(part) for part in (word[:i],word[i:j],word[j:]))
                pieces.extend((mul(2*dot(a,c),b),mul(-dot(a,b),c),mul(-dot(b,c),a)))
        return add(*pieces)

    @cache
    def current(word):
        if len(word)==1:
            return pol[word[0]]
        p = momentum(word)
        return mul(1/dot(p,p),numerator(word))

    return momentum,current,numerator,pol


def gauge_amplitudes(lam,til,minus,ward=None,reference=31):
    _,_,numerator,pol = bosonic_currents(lam,til,minus,ward,reference)

    @cache
    def amplitude(word):
        return dot(numerator(word[:-1]),pol[word[-1]])

    return amplitude


def gravity(lam,til,left,right,basis):
    pivot,a,b = basis
    perms = list(permutations(set(range(len(lam)))-set(basis)))
    s = [[bracket(lam[i],lam[j])*bracket(til[i],til[j])
          for j in range(len(lam))] for i in range(len(lam))]
    val_l = {seq:left((pivot,*seq,a,b)) for seq in perms}
    val_r = {seq:right((pivot,*seq,b,a)) for seq in perms}
    return sum(
        val_l[alpha]*val_r[beta]*prod(
            s[pivot][i]+sum(s[j][i] for j in alpha[:idx] if beta.index(j)<beta.index(i))
            for idx,i in enumerate(alpha)
        ) for alpha in perms for beta in perms
    )


def pt(lam,minus):
    a,b = sorted(minus)
    return lambda word: bracket(lam[a],lam[b])**4 / prod(
        bracket(lam[i],lam[j]) for i,j in zip(word,word[1:]+word[:1]))


def run():
    rows = []
    for seed in range(530831,530839):
        lam,til = point(seed)
        for minus in ({0,1},{0,1,4}):
            amp = gauge_amplitudes(lam,til,minus)
            val = gravity(lam,til,amp,amp,(0,4,5))
            if val == 0:
                raise ArithmeticError("zero KLT amplitude")
            ward = [gravity(lam,til,gauge_amplitudes(lam,til,minus,i),amp,(0,4,5))
                    for i in range(6)]
            # Symmetry of the six-leg sum is checked across all ordered fixed triples.
            pivots = [gravity(lam,til,amp,amp,pivot) for pivot in permutations(range(6),3)]
            word = tuple(range(6))
            rows.append({"seed":seed,"helicity":"MHV" if len(minus)==2 else "NMHV",
                         "value":str(val),"bases":len(pivots),
                         "basis_relative_error":float(max(abs(p-val)/abs(val) for p in pivots)),
                         "ward_relative_error":float(max(abs(p)/abs(val) for p in ward)),
                         "tree_over_parketaylor":str(amp(word)/pt(lam,minus)(word)) if len(minus)==2 else "NMHV"})
    return {"completed":False,"rows":rows,"kinematic_points":8,"sectors":["hhhhhh"],
            "klt_basis_max":max(row["basis_relative_error"] for row in rows),
            "ward_diffeo_max":max(row["ward_relative_error"] for row in rows)}
