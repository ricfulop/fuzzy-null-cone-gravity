"""Six-point component extraction from the N=4 tree superamplitude."""
from itertools import permutations
from math import prod

from amplitude import add, bracket, mul, outer

ALL = (0,1,2,3)
STATES = {
    "h-":(ALL,ALL),"h+":((),()),
    "g-":(ALL,(0,1)),"g+":((),(2,3)),
    "p-":((1,2,3),(2,3)),"p+":((0,),(0,1)),
}
SECTORS = {"hhhhhh":("h-","h+"),"hhhh_gg":("g-","g+"),"hhhh_psipsi":("p-","p+")}


def determinant(columns):
    indices = range(len(columns))
    return sum((-1)**sum(p[i]>p[j] for i in indices for j in range(i+1,len(columns))) *
               prod(columns[i][p[i]] for i in indices) for p in permutations(indices))


def component(lam,til,charges):
    by_flavor = tuple(tuple(i for i,row in enumerate(charges) if a in row) for a in range(4))
    word = [(i,a) for a,legs in enumerate(by_flavor) for i in legs]
    sign = (-1)**sum(v>w for j,w in enumerate(word) for v in word[:j])
    if all(len(legs)==2 for legs in by_flavor):
        numerator = sign*prod(bracket(lam[a],lam[b]) for a,b in by_flavor)
        return numerator/prod(bracket(a,b) for a,b in zip(lam,lam[1:]+lam[:1]))
    if not all(len(legs)==3 for legs in by_flavor):
        return 0

    # Region momenta x_i and Grassmann coefficients of chi_i from the same
    # cumulative sums. Three ordered five-brackets triangulate the NMHV tree.
    x = (0,0,0,0)
    z,chi = [],[]
    for i,(a,b) in enumerate(zip(lam,til)):
        z.append((*a,a[0]*x[2]-a[1]*x[0],a[0]*x[3]-a[1]*x[1]))
        chi.append(tuple(bracket(a,lam[j]) if j<i else 0 for j in range(len(lam))))
        x = add(x,outer(a,b))
    numerator = 0
    for a in range(1,len(lam)-3):
        for b in range(a+2,len(lam)-1):
            inds=(len(lam)-1,a-1,a,b-1,b)
            cof = [(-1)**j*determinant(tuple(z[i] for i in inds if i!=index))
                   for j,index in enumerate(inds)]
            denom = prod(cof)
            if denom==0:
                raise ZeroDivisionError("momentum-twistor minor vanishes")
            coeffs = add(*(mul(c,chi[i]) for c,i in zip(cof,inds)))
            numerator += prod(
                bracket(lam[i],lam[j])*coeffs[k]-bracket(lam[i],lam[k])*coeffs[j]+
                bracket(lam[j],lam[k])*coeffs[i] for i,j,k in by_flavor
            )/denom
    return sign*numerator/prod(bracket(a,b) for a,b in zip(lam,lam[1:]+lam[:1]))


def ordering(lam,til,charges):
    from functools import cache
    @cache
    def amplitude(word):
        # Color amplitude is expressed in the external Grassmann ordering.
        fermions = [i for i in word if len(charges[i])%2]
        sign = (-1)**sum(i>j for idx,i in enumerate(fermions) for j in fermions[idx+1:])
        return sign*component(tuple(lam[i] for i in word),tuple(til[i] for i in word),
                              tuple(charges[i] for i in word))
    return amplitude
