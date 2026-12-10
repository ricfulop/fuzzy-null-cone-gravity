"""Color-ordered scalar and Weyl-pair trees with explicit gluon polarizations."""
from functools import cache

from amplitude import add, bosonic_currents, bracket, dot, mul


def scalar_amplitudes(lam,til,charges,ward):
    minus = {i for i,q in enumerate(charges) if len(q)==4}
    scalars = {i for i,q in enumerate(charges) if len(q)==2}
    _,_,numerator,pol = bosonic_currents(lam,til,minus,ward,scalars=scalars)
    root = next(i for i in range(len(lam)) if i not in scalars)

    @cache
    def evaluate(word):
        r = word.index(root)
        current = word[r+1:]+word[:r]
        return dot(numerator(current),pol[root])

    return evaluate


def fermion_amplitudes(lam,til,charges,ward):
    # Root the diagram on the outgoing negative-helicity fermion. The
    # remaining word has exactly one fermion, so every split attaches a
    # bosonic Berends-Giele current on one side of the open Weyl line.
    root = next(i for i,q in enumerate(charges) if len(q)==3)
    source = next(i for i,q in enumerate(charges) if len(q)==1)
    minus = {i for i,q in enumerate(charges) if len(q)==4}
    momentum,boson,_,_ = bosonic_currents(lam,til,minus,ward)

    def contract(vector,spinor):
        a,b,c,d = vector[:4]
        x,y = spinor
        return a*x+b*y,c*x+d*y

    def adjugate(vector,spinor):
        a,b,c,d = vector[:4]
        x,y = spinor
        return d*x-b*y,-c*x+a*y

    @cache
    def vertex(word):
        result = (0,0)
        for j in range(1,len(word)):
            a,b = word[:j],word[j:]
            if source in a:
                result = add(result,mul(-1,contract(boson(b),weyl(a))))
            else:
                result = add(result,contract(boson(a),weyl(b)))
        return result

    @cache
    def weyl(word):
        if word==(source,):
            return til[source][1],-til[source][0]
        p = momentum(word)
        return mul(1/dot(p,p),adjugate(p,vertex(word)))

    @cache
    def evaluate(word):
        i = word.index(root)
        current = word[i+1:]+word[:i]
        return bracket(lam[root],vertex(current))

    return evaluate
