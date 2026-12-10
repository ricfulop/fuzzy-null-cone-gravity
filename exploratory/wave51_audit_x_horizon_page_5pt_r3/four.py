"""Exact Grassmann-component extraction with Jacobi partial-wave projection."""
from functools import cache
from itertools import combinations
import json
from math import factorial as fac
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sy

C, G = sy.symbols("c g", positive=True)
X = sy.symbols("x")
FULL = frozenset(range(4))
H = (FULL - FULL, FULL - FULL)
V = (H[0], frozenset({0, 1}))
F = (frozenset({0}), V[1])
S = (("hh", H, 4), ("gg", V, 2), ("pp", F, 1))
DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())["h2"]
LAM = [(sy.I,0),(0,sy.I),(C,G),(-G,C)]


def cpt(q):
    return tuple(FULL - leg for leg in q)


def bracket(i, j):
    a,b = LAM[i]
    c,d = LAM[j]
    return sy.expand(a*d-b*c).subs(C**2 + G**2, 1)


def delta8(legs):
    generated, coefficient = [], sy.Integer(1)
    for flavour in range(4):
        indices = [i for i, leg in enumerate(legs) if flavour in leg]
        if len(indices) != 2:
            return 0
        i, j = indices
        generated.extend(((i,flavour),(j,flavour)))
        coefficient *= bracket(i,j)
    inversions = sum(a > b for i,a in enumerate(generated) for b in generated[i+1:])
    return (-1)**inversions * coefficient


@cache
def angular(in_pair, out_pair):
    legs = tuple(map(cpt,in_pair)) + out_pair
    # Cross the incoming states and strip stu from the field-theory KLT product.
    numerator = sy.prod(delta8([leg[side] for leg in legs]) for side in (0,1))
    if numerator == 0:
        return sy.Integer(0)
    orders = ((0,1,2,3),(0,1,3,2))
    denominator = sy.prod(bracket(i,j) for order in orders for i,j in zip(order,order[1:]+order[:1]))
    # Overall sign is calibrated by the elastic all-graviton channel.
    return sy.cancel(C**2 * G**2 * numerator / denominator)


@cache
def residue(n):
    return sy.Poly(sy.prod((i-n*X)**2 for i in range(1,n))*sy.Rational(n**3,fac(n-1)*fac(n)), X)


@cache
def jacobi(j,m,k):
    return sy.Poly(sy.jacobi(j-max(m,k),abs(m-k),m+k,1-2*X),X)


def project(n, j, m, k, expression):
    if expression == 0:
        return sy.Integer(0)
    if expression.is_Add:
        return sum(project(n,j,m,k,term) for term in expression.args)
    coeff, powers = expression.as_coeff_Mul()
    powers = powers.as_powers_dict()
    ca, ga = powers.get(C,0)+m+k, powers.get(G,0)+abs(m-k)
    if ca%2 or ga%2 or min(ca,ga)<0:
        raise ValueError("Angular integrand must be a polynomial")
    polynomial = residue(n) * jacobi(j,m,k)
    integral = sum(v * sy.Rational(fac(int(ga//2+i))*fac(int(ca//2)),fac(int(ga//2+i+ca//2+1)))
                   for (i,), v in polynomial.terms())
    norm_ratio = sy.Rational(fac(j)**2, fac(j+min(m,k))*fac(j-min(m,k)))
    return coeff*(-1)**max(m-k,0)*(2*j+1)*norm_ratio*integral


def panel(n,j,channels):
    eligible = [(name,pair,m) for name,pair,m in channels if m<=j]
    names = [r[0] for r in eligible]
    factors = [sy.Rational(fac(j+m)*fac(j-m),fac(j)**2) for _,_,m in eligible]
    sign = angular((H,cpt(H)),(H,cpt(H))).as_coeff_Mul()[0]
    # Conjugating an incoming helicity state can contribute a crossing phase
    # in addition to the i used for reversing its momentum. Fix that phase
    # using the universal positive elastic graviton exchange in the forward
    # limit. Record the signs of the uncalibrated convention as a diagnostic.
    phase = [sy.sign(angular(pair,pair).subs({C:1,G:0})/sign) for _,pair,_ in eligible]
    if not all(v in (-1,1) for v in phase):
        raise ArithmeticError("Forward calibration is not a phase")
    exact = sy.Matrix([[project(n,j,m,k,phase[idx]*angular(ip,op)/sign)
                        for idx,(_,ip,m) in enumerate(eligible)] for _,op,k in eligible])
    scale = np.sqrt(np.array(factors,dtype=float))
    floats = np.array(exact,dtype=complex)*np.outer(scale,scale)
    if not names:
        return None
    hermitian = (exact == exact.H)
    return {"J": j, "states":names, "exact":[[str(x) for x in row] for row in exact.tolist()],
            "scale":scale.tolist(),"matrix": (floats.real.tolist() if np.max(abs(floats.imag)) == 0 else None),
            "min_eig":float(np.linalg.eigvalsh(floats)[0]) if hermitian else None,
            "hermitian":hermitian,"crossing_phases":[int(v) for v in phase]}


def channels(spec):
    return [(name,(state,cpt(state)),m) for name,state,m in spec]


def run():
    standard = channels(S)
    fixed = [{"n":n,"blocks":[panel(n,j,standard) for j in range(1,2*n+5)]} for n in DESIGN["levels"]]
    extra = channels(S + (
        ("v02", (H[0],frozenset({0,2})),2),
        ("v03", (H[0],frozenset({0,3})),2),
        ("f202", (frozenset({2}),frozenset({0,2})),1),
        ("f303", (frozenset({3}),frozenset({0,3})),1),
    ))
    extended = [{"n":n,"blocks":[panel(n,j,extra) for j in range(1,2*n+3)]} for n in DESIGN["levels"]]
    # Equal helicities of the two particles give a separate m=0 projection.
    equal = [(name+"++",(state,state),0) for name,state,_ in S if name!="pp"]
    same = [{"n":n,"blocks":[panel(n,j,equal) for j in range(2*n+3)]} for n in DESIGN["levels"]]
    mixed = standard + equal + [("h+g+",(H,V),1),("h+g-",(H,cpt(V)),3)]
    flavour_helicity = [{"n":n,"blocks":[panel(n,j,mixed) for j in range(2*n+3)]} for n in DESIGN["levels"]]
    mp.mp.dps = 45

    def bump(t):
        x = (4*t-7)/3
        return mp.exp(-1/(1-x*x)) if abs(x)<1 else mp.zero

    normal = mp.quad(bump,[1,mp.mpf("1.75"),mp.mpf("2.5")])
    smeared = []
    for s in DESIGN["smeared_s"]:
        levels = [n for n in range(1,13) if 1 < s/n < 2.5]
        weights = [float(bump(mp.mpf(s)/n)/normal*mp.mpf(s)**2/n**3) for n in levels]
        blocks = []
        for j in range(1,2*max(levels)+5):
            pieces = [panel(n,j,standard) for n in levels]
            array = sum(w*np.array(b["matrix"]) for w,b in zip(weights,pieces))
            blocks.append({"J":j,"states":pieces[0]["states"],"matrix":array.tolist(),
                           "min_eig":float(np.linalg.eigvalsh(array)[0])})
        smeared.append({"s":s,"levels":levels,"weights":weights,"blocks":blocks})
    first = fixed[0]["blocks"][2]
    det = sy.Matrix(first["exact"]).det() * sy.prod(sy.Rational(fac(3+m)*fac(3-m),fac(3)**2) for m in (2,1))
    old_photon = project(1,3,2,2,C**8)
    old_fermion = project(1,3,1,1,C**8+sy.Rational(3,2)*C**4*G**2)
    old_off = project(1,3,2,1,-C**7*G)
    legacy = sy.Rational(40,9)*(old_photon*old_fermion-old_off**2)
    return {"fixed":fixed,"extended":extended,"same_helicity":same,"mixed_helicity":flavour_helicity,
            "smeared":smeared,"klt_det_n1_J3":[int(det.p),int(det.q)],
            "legacy_det_n1_J3":[int(legacy.p),int(legacy.q)]}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
