"""Independent exact polynomial integration and interval block evaluation."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import comb, ceil

from flint import acb, arb, arb_poly, ctx, fmpq, fmpq_poly

from audit_data import coefficient_data, document, read

P = fmpq_poly([0, 1])
ONE = fmpq_poly([1])
U = 1 + P
T = 1 - P
PHI = T**6 * (23*P + 30*P**2 + 395*P**3)
PSI = {4: 2310*P**4*T**6, 5: 5544*P**5*T**6}
GG = {
    name: {key[1]: T**3 * fmpq_poly([0]*start + [fmpq(str(c)) for c in data[key]])
           for key, start in {"cg": 1, "cf": 1, "ch": 2, "c0": 1, "cb": 3}.items()}
    for name, data in coefficient_data().items()
}


def ball(x):
    return arb(fmpq(str(x))) if isinstance(x, Q) else arb(x)


def integral(poly, lo=0, hi=1):
    primitive = poly.integral()
    return primitive(hi) - primitive(lo)


def moment(poly, k):
    return integral(poly * P**k)


@lru_cache(maxsize=160)
def jacobi(n, a=0, b=0):
    # Derive the differential-equation recurrence at y=0 from
    # y(1-y)f'' + [(a+1)-(a+b+2)y]f' + n(n+a+b+1)f = 0.
    if n < 0:
        return 0*P
    coefficients = [comb(n+a, a)]
    for k in range(n):
        numerator = coefficients[-1] * ((k-n)*(k+n+a+b+1))
        denominator = (k+1)*(k+a+1)
        value, remainder = divmod(numerator, denominator)
        assert remainder == 0
        coefficients.append(value)
    return fmpq_poly(coefficients)


def exact_constants():
    beta = 3*(moment(PHI, 0) - moment(PHI, 2))
    constant_trial = moment(PHI*(1-P**2), 0)/4 - 3*moment(PHI*P**2, 0)/4
    assert (beta, constant_trial, beta/12) == tuple(map(fmpq, ("1759/660", "137/990", "1759/7920")))
    table = {}
    from json import loads
    specs = loads(read("design_gate.json"))["witnesses"]
    recorded = document("c1_exact")["weights"]
    weight_names = ("w_hg", "w_hh", "w_psipsi", "w_hpsi")
    for name, spec in specs.items():
        weights = {k: Q(v) for k, v in spec["w26_1_weights"].items()}
        g, f, b = (GG["pure" if name == "pure_g2" else "rn"][k] for k in ("g", "f", "b"))
        gamma = Q(str(4*moment(g, 2) + 5*moment(f, 2) - moment(b, 2)))
        bq = Q(str(beta))
        if gamma > bq * weights["w_hg"]:
            weights["w_hg"] = Q(ceil(10000*gamma/bq), 10000)
        net = gamma - bq*weights["w_hg"]
        c1 = Q(str(g[1])) + 23*sum(weights.get(k, 0) for k in weight_names)
        table[name] = {"w_hg": str(weights["w_hg"]), "net_beta2": str(net), "c1": str(c1)}
        expected = recorded[name]
        assert (weights["w_hg"], net, c1) == tuple(Q(expected[k]) for k in ("w_hg_resolved", "net_beta2_resolved", "c1_tot"))
    return {"beta": str(beta), "constant_trial": str(constant_trial), "envelope": str(beta/12), "witnesses": table}


def kernels(J):
    """Numerator and powers of (1-y),(1+y) in each heavy kernel."""
    f0, f04 = jacobi(J), jacobi(J-2,0,4)
    L = J*(J+1)
    v = (J-1)*J*(J+1)*(J+2)
    g1 = f0-P
    g2 = U*f04+P
    if J >= 2:
        f22 = jacobi(J-2,2,2)/comb(J,2)
        f40 = jacobi(J-2,4,0)/comb(J+2,4)
        kb = P**2*(8-7*P-L*T)/4
        tb = v*P**2*(2-P)*f40/96
        gg = {
            "g1": (g1,1,0,"g"), "g2": (g2,0,1,"g"),
            "f": (L*P**3*T+U*((2-P)*f0-P**2*(4-3*P))/2,2,1,"f"),
            "01": (L*P**2*T-P*(1-f0),2,0,"0"),
            "02": (P*(1+(7-L)*P)-P*f04*U,0,1,"0"),
            "b1": (L*P**2/4,0,1,"b"),
            "b+": (kb-tb,2,0,"b"), "b-": (kb+tb,2,0,"b"),
            "h": (P*((2-P)*U*f22-2*P**2)/8,1,1,"h"),
        }
    else:
        gg = {}
    univ = {"H0": f0, "P3": jacobi(J,0,3)}
    if J >= 1:
        univ.update(I2=jacobi(J-1,0,2), K2=T*jacobi(J-1,0,2))
    if J >= 3:
        univ.update(I3=jacobi(J-3,0,6), K3=T*jacobi(J-3,0,6))
    if J >= 4:
        univ["H4"] = T*jacobi(J-4,0,8)
    return univ, gg


def div_rational(poly, a, b):
    return divmod(poly, T**a*U**b)


def integrate_polynomial(poly, phi):
    """Integrate after expanding in y, with small-degree exact rational moments."""
    coefficients = poly.coeffs()
    weight = phi.coeffs()
    return arb_poly([ball(c*sum(v/(j+2*k+1) for j,v in enumerate(weight)))
                     for k,c in enumerate(coefficients)])


@lru_cache(maxsize=300)
def integrated_series(poly_key, phi_key, precision):
    return integrate_polynomial(fmpq_poly(list(poly_key)), fmpq_poly(list(phi_key)))


def series(poly, phi):
    return integrated_series(tuple(poly.coeffs()), tuple(phi.coeffs()), ctx.prec)


def prepare_rational(poly, phi, a, b):
    quotient, remainder = div_rational(poly, a, b)
    regular = integrate_polynomial(quotient,phi)
    cancelled, rest = divmod(phi,T**a)
    assert not rest

    def value_at(x):
        if x == 1 and a:
            # The vanishing factor of the weight cancels the endpoint pole.
            correction = low_rational(remainder,cancelled,0,b,x,linear=a)
        else:
            correction = low_rational(remainder,phi,a,b,x)
        return regular(ball(x)) + correction

    return value_at


def rational_value(poly, phi, a, b, x):
    if not phi or not poly:
        return arb(0)
    quotient, remainder = div_rational(poly, a, b)
    if x == 1 and a:
        cancelled, rest = divmod(phi,T**a)
        assert not rest
        return series(quotient,phi)(ball(x)) + low_rational(remainder,cancelled,0,b,x,linear=a)
    return series(quotient,phi)(ball(x)) + low_rational(remainder,phi,a,b,x)

def low_rational(rem, phi, a, b, x, lo=0, hi=1, linear=0):
    if not rem:
        return arb(0)
    r = [acb(ball(c)) for c in rem.coeffs()]
    w = [acb(ball(c)) for c in phi.coeffs()]
    xb = acb(ball(x))

    def evaluate(c, t):
        ans = acb(0)
        for v in reversed(c):
            ans = ans*t+v
        return ans

    def func(p, analytic):
        y = xb*p*p
        return evaluate(r, y)*evaluate(w, p)/((1-y)**a*(1+y)**b*(1+p)**linear)

    with ctx.workprec(min(ctx.prec, 256)):
        out = acb.integral(func, acb(ball(lo)), acb(ball(hi)), rel_tol=arb("1e-44"), abs_tol=arb("1e-48"))
    assert out.imag.contains(0)
    return out.real


def direct_blocks(J, x):
    ctx.prec = max(544, 3*J+88)
    univ, gg = kernels(J)
    u = {k: series(p, PHI)(ball(x)) for k, p in univ.items()}
    v = (J-1)*J*(J+1)*(J+2)
    out = {}
    for name, phis in GG.items():
        z = {key:rational_value(p,phis[w],a,b,x) for key,(p,a,b,w) in gg.items()}
        out[name] = (z["g1"]+z["01"]+z["b1"]+z["f"], z["g2"]+z["02"]+z["b+"],
                     z["h"]*arb(v).sqrt(), z["g1"]+z["01"]+z["b1"]-z["f"], z["g2"]+z["02"]+z["b-"])
    # Independent construction of the off-diagonal Wigner/Jacobi kernels.
    def off(p, k=5, a=0, pref=1):
        return rational_value(p,PSI[k],a,0,x)*pref
    e = {
        "M13_s": off(jacobi(J), pref=arb(1)/2),
        "u45_hpsi": off(P**2*jacobi(J,3,0), k=4, a=1),
        "u24_hg": off(jacobi(J-1,0,2), a=1, pref=ball(x)),
        "u13_hg": off(jacobi(J-3,0,6)),
    }
    if J >= 3:
        e["H12_flip"] = off(P*(2-P)*jacobi(J-3,2,4), pref=(arb((J+2)*(J+3))/((J-2)*(J-1))).sqrt()/2)
    if J >= 4:
        e["M24_s"] = off(P*T*jacobi(J-4,2,6), pref=ball(x)*(arb((J+3)*(J+4))/((J-3)*(J-2))).sqrt()/2)
        e["M34_s"] = off((2-P)*P**2*jacobi(J-4,4,4), pref=(arb((J+1)*(J+2)*(J+3)*(J+4))/(J*(J-1)*(J-2)*(J-3))).sqrt()/4)
        e["M45_s"] = off(P**2*jacobi(J-4,3,5), k=4, pref=(arb((J+2)*(J+3)*(J+4))/((J-3)*(J-2)*(J-1))).sqrt()/2)
    return u, out, e


def pivots(diagonal, links):
    """Unit lower-triangle factor, computed without in-place Schur updates."""
    matrix = dict(links)
    lower, result = {}, []
    for i, diagonal_i in enumerate(diagonal):
        d = diagonal_i - sum(lower[i,k]**2*result[k] for k in range(i))
        result.append(d)
        if not d > 0:
            break
        for j in range(i+1,len(diagonal)):
            lower[j,i] = (matrix.get((i,j),arb(0))-sum(lower[j,k]*lower[i,k]*result[k] for k in range(i)))/d
    return result


def uniform_psd(c, w, dim):
    """Comparison matrix at least diagonals and worst magnitudes, with rho normalized."""
    a = {k: Q(v) for k,v in c["ing"].items()}
    w = {k: Q(v) for k,v in w.items()}
    out = []
    lo, hi = Q(c["x_lo"]), Q(c["x_hi"])
    if "I2" in a:
        hg1 = w["w_hg"] * (Q(3,4)*a["K2"] + min((1+3*x)*a["I2"]/4 for x in (lo,hi)))
        hg1 -= w.get("d_24",0)*a.get("u24_hg",0)
        hg = [ball(hg1)]
        if "I3" in a:
            hg3 = w["w_hg"] * (a["K3"]/4 + min(3*(1-x)*a["I3"]/4 for x in (lo,hi)))
            hg3 -= w.get("d_13",0)*a.get("u13_hg",0)
            hg.append(ball(hg3))
        out += pivots(hg,{(0,1):-ball(w.get("d_flip",0)*a.get("H12_flip",0))})
    if dim == 5:
        out.append(ball(w["w_hpsi"]*a["P3"]-w["d_45"]*a.get("u45_hpsi",0)))
    if c["plus_block"]:
        # Congruence by diag(actual photon diagonals)^(-1/2) fixes photon diagonals to 1.
        diag, off = [arb(1)], {}
        has_two = "m22" in a
        assert a["m11"] > 0 and (not has_two or a["m22"] > 0)
        if has_two:
            diag.append(arb(1))
            off[0,1] = -ball(a["rho"])
        if dim >= 4:
            off[0,len(diag)] = -ball(w["d_13"]*a["M13_s"])/ball(a["m11"]).sqrt()
            diag.append(ball(w["w_hh"]*a["H0"]))
        if dim >= 4 and "H4" in a:
            off[1,3] = -ball(w["d_24"]*a["M24_s"])/ball(a["m22"]).sqrt()
            off[2,3] = -ball(w["d_34"]*a["M34_s"])
            diag.append(ball(w["w_hh"]*a["H4"]))
        if dim == 5 and has_two:
            if "H4" in a:
                off[3,4] = -ball(w["d_45"]*a["M45_s"])
            diag.append(ball(w["w_psipsi"]*a["I2"]))
        got = pivots(diag,off)
        assert len(got) == len(diag)
        out += got
    return out


def recalc_direct(J, x, u, gg, e, w, dim):
    w = {k:ball(Q(v)) for k,v in w.items()}
    get = lambda k: w.get(k,arb(0))
    xa = ball(x)
    d1 = (1+3*xa)*u["I2"]/4 + 3*u["K2"]/4
    d3 = (u["K3"]+3*(1-xa)*u["I3"])/4
    p = pivots([get("w_hg")*d1-get("d_24")*abs(e["u24_hg"]),
                get("w_hg")*d3-get("d_13")*abs(e["u13_hg"])],
               {(0,1):get("d_flip")*e["H12_flip"]})
    if dim==5:
        p.append(get("w_hpsi")*u["P3"]-get("d_45")*abs(e["u45_hpsi"]))
    g0,g1,gcross,even,odd = gg
    p.append(odd if J%2 else even)
    if J%2==0:
        diag, links = [g0,g1], {(0,1):gcross}
        if dim>=4:
            diag += [get("w_hh")*u["H0"],get("w_hh")*u["H4"]]
            links.update({(0,2):get("d_13")*e["M13_s"],(1,3):get("d_24")*e["M24_s"],(2,3):get("d_34")*e["M34_s"]})
        if dim==5:
            diag.append(get("w_psipsi")*u["I2"])
            links[3,4]=get("d_45")*e["M45_s"]
        for signs in product((-1,1),repeat=len(links)):
            p.extend(pivots(diag,{k:s*v for (k,v),s in zip(links.items(),signs,strict=True)}))
    return min(p,key=float)
