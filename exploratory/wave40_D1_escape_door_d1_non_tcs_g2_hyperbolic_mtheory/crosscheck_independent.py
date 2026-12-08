"""Independent decimal and exact rational check, with no project imports."""

import ast
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from math import factorial
from pathlib import Path
import sys

import numpy as np
from mpmath import mp


def audit_imports():
    allow = {"ast", "fractions", "itertools", "json", "math", "pathlib", "sys", "numpy", "mpmath"}
    names = set()
    for node in ast.walk(ast.parse(Path(__file__).read_text())):
        if isinstance(node, ast.Import):
            names.update(alias.name for alias in node.names)
        if isinstance(node, ast.ImportFrom):
            assert node.level == 0
            names.add(node.module)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            assert node.func.id not in {"__import__", "eval", "exec"}
    assert names <= allow
    return sorted(names)


def d(x):
    return mp.mpf(str(x))


def near(a, b, rel="2e-12", absolute="1e-55"):
    a, b = d(a), d(b)
    assert abs(a-b) <= max(d(absolute), abs(b)*d(rel)), (a, b)


def check_thermal(g, data):
    # Quartic temperature equation, avoiding a sequential width and temperature evaluation.
    p = d("2.435e18")
    floor = d("0.0041")
    gstar = Fraction(43,4)
    ncap = Fraction(693,2500)
    cap = ncap / (ncap + Fraction(43,7))
    refm = 1000*d(g["mlight_reference_TeV"])
    min_cube = (8*mp.pi*p)*(floor**2)*mp.sqrt(d(gstar.numerator)/gstar.denominator*mp.pi**2/90)
    near(g["gravity_only_mass_min_TeV"], mp.root(min_cube,3)/1000)
    near(g["minimum_width_multiple"], min_cube/refm**3)
    near(g["width_multiple_at_dark_cap"], min_cube/(refm**3*mp.sqrt(1-d(cap.numerator)/cap.denominator)))
    near(g["maximum_dark_fraction_at_BBN"], d(cap.numerator)/cap.denominator)
    near(g["gravity_reheat_MeV"], 1000*mp.sqrt(refm**3*floor**2/min_cube))
    near(g["gravity_reheat_MeV"], data["thermal"]["axion_gravity_MeV_diagnostic"])
    near(g["gauge_portal_f_over_coupling_GeV"], p/mp.sqrt((min_cube/refm**3-1)*32*mp.pi**2))
    for row in g["rows"]:
        m = d(row["m_light_TeV"])*1000
        near(row["gravity_reheat_MeV_visible_only"], 1000*floor*mp.sqrt(m**3/min_cube))
        hidden = d(row["effective_hidden_scale_GeV_C_equal_1"])
        near(hidden**3/(1000*d(row["m32_TeV"])), p*p)
        f = d(row["visible_only_anomaly_f_a_max_over_couplings_GeV"])
        near(f*f*32*mp.pi**2*min_cube/m**3, p*p)
        for dark, fmax in row["extra_visible_portal_f_max_GeV_by_gravity_dark_fraction"].items():
            if fmax is None:
                continue
            q = 1+(p/d(fmax))**2
            rad = d(dark)/q
            assert rad <= d(cap.numerator)/cap.denominator + d("1e-14")
            assert q*q*(1-rad) >= (1-d("1e-13"))*(min_cube/m**3)**2
    return {"width_floor": mp.nstr(min_cube/refm**3, 35), "b_dark_exact": str(cap)}


def racetrack(a2):
    rates = [2*mp.pi/n for n in (8,10,11,13,15)]
    a4 = d("-0.445")
    b, c, e = rates[2:]
    heavy = mp.log((e-b)/(a4*(c-e)))/(b-c)
    a5 = -mp.exp(e*heavy)*(mp.exp(-b*heavy)+a4*mp.exp(-c*heavy))

    def evaluate(x, amp, k_coeff, scale=1):
        s,t,r,th,ta,ps = x
        coords = [s+mp.j*th,t+mp.j*ta,r*mp.exp(mp.j*ps)]
        q = k_coeff * mp.power(s,-d(2)/9) * mp.power(t,-d(4)/3)
        # Differentiate K in its real arguments, then convert holomorphic derivatives.
        def kmod(u,v):
            return -mp.log(2*u)-6*mp.log(2*v)+k_coeff*mp.power(u,-d(2)/9)*mp.power(v,-d(4)/3)

        cmetric = mp.eye(3)
        cmetric[0,0] = mp.diff(kmod,(s,t),(2,0))/4
        cmetric[1,1] = mp.diff(kmod,(s,t),(0,2))/4
        cmetric[1,0] = cmetric[0,1] = mp.diff(kmod,(s,t),(1,1))/4
        kw = [mp.diff(kmod,(s,t),(1,0))/2,mp.diff(kmod,(s,t),(0,1))/2,coords[2].conjugate()]

        def w(z,y,phi):
            light = -mp.exp(-rates[0]*(2*z+y))*phi**(-d(1)/4) - a2*mp.exp(-rates[1]*(2*z+y))
            heavy_sector = sum(f*mp.exp(-rate*(z+y)) for f,rate in zip((1,a4,a5),rates[2:]))
            return scale*(light+heavy_sector)+amp*mp.exp(-2*mp.pi*z)

        w0 = w(*coords)
        eps = d("1e-23")
        terms = []
        for i in range(3):
            plus, minus = coords[:], coords[:]
            plus[i] += eps
            minus[i] -= eps
            terms.append((w(*plus)-w(*minus))/(2*eps)+kw[i]*w0)
        dw = mp.matrix(terms)
        ek = mp.exp(r*r+q)/(2*s*(2*t)**6)
        norm = ek*abs(w0)**2
        energy = ek*(mp.re((dw.H*mp.lu_solve(cmetric,dw))[0])-3*abs(w0)**2)
        metric = mp.diag([0,0,2,0,0,2*r*r])
        for j in (0,3):
            metric[j:j+2,j:j+2] = 2*cmetric[:2,:2]
        return energy,norm,metric

    return evaluate


def check_racetrack(main, upstream):
    *origin,a2 = map(d,upstream["racetrack_fields_and_A2"])
    origin += [mp.zero]*3
    evaluator = racetrack(a2)
    _, norm, _ = evaluator(origin,0,0)
    near(mp.sqrt(norm)*d("2.435e15"), upstream["stability"]["m32_TeV"])
    samples = [{"A_real":0,"c":0,"shifted_fields_decimal":origin,
                "light_m2_over_fixed_m32_squared":upstream["stability"]["m2_norm_threshold_over_m32_squared"],
                "V_over_fixed_m32_squared_M4_squared":upstream["stability"]["V_over_m32_squared_M4_squared"]},
               *upstream["finite_cp_samples"]]
    results = []
    for sample in samples:
        point = list(map(d,sample["shifted_fields_decimal"]))
        amp,k = d(sample["A_real"]),d(sample["c"])
        energy, _, metric = evaluator(point,amp,k)
        h = d("1e-13")

        def f(offset):
            x = [x+h*offset.get(i,0) for i,x in enumerate(point)]
            return evaluator(x,amp,k)[0]/norm

        orig = energy/norm
        grad = max(abs((f({i:1})-f({i:-1}))/(2*h)) for i in range(6))
        assert grad < d("1e-14")
        H = mp.diag([(f({i:1})+f({i:-1})-2*orig)/h**2 for i in range(6)])
        for i,j in combinations(range(6),2):
            H[i,j] = H[j,i] = sum(a*b*f({i:a,j:b}) for a,b in ((1,1),(1,-1),(-1,1),(-1,-1)))/(4*h*h)
        trans = mp.inverse(mp.cholesky(metric))
        min_mass = mp.eigsy(trans*H*trans.T,eigvals_only=True)[0]
        near(orig,sample["V_over_fixed_m32_squared_M4_squared"],"1e-10")
        near(min_mass,sample["light_m2_over_fixed_m32_squared"],"1e-10","1e-17")
        results.append({"A":str(amp),"c":str(k),"energy_over_m32_sq":mp.nstr(orig,25),
                        "light_m2_over_m32_sq":mp.nstr(min_mass,25)})
    # First-order stationary energy response equals the partial response at a critical point.
    for field, second in (("unit_m2_cosine",False),("volume_kahler_shift",True)):
        eps = d("1e-18")
        plus = evaluator(origin,0 if second else eps,eps if second else 0)[0]
        minus = evaluator(origin,0 if second else -eps,-eps if second else 0)[0]
        slope = (plus-minus)/(2*eps*norm)
        row = next(r for r in upstream["response"] if r["deformation"]==field)
        near(slope,row["dV_over_m32_squared_M4_squared"])
        for r in main["rows"]:
            scale = d(r["m32_TeV"])/d(main["rows"][0]["m32_TeV"])
            key = "max_Kahler_c_after_hypothetical_CC_retune" if second else "max_real_M2_A_after_hypothetical_CC_retune"
            near(r[key],d("6.4e-94")/(abs(slope)*scale**(2 if second else 1)),absolute="1e-110")
    Wscale = d("17.2")
    near(evaluator(origin,Wscale,d("0.1"),Wscale)[0]/evaluator(origin,1,d("0.1"))[0],Wscale**2)
    near(main["bare_M2_suppression"],mp.exp(-2*mp.pi*origin[0]))
    return results


def contractions(sections, ndim):
    """Trace bivector generators directly. Contract the epsilon term by disjoint edges."""
    k = {edge:d(value) for edge,value in sections.items() if value}
    generators = {}
    for a,b in k:
        matrix = np.zeros((ndim,ndim),dtype=np.int64)
        matrix[a,b],matrix[b,a] = 1,-1
        generators[a,b] = matrix
    pairs = {(a,b):g@h for a,g in generators.items() for b,h in generators.items()}
    factors = 0
    for a,b,c,e in combinations_with_replacement(k,4):
        def tr4(i,j,m,n):
            return int(np.sum(pairs[i,j]*pairs[m,n].T))

        value = 8*(tr4(a,b,c,e)+tr4(a,c,b,e)+tr4(a,c,e,b))
        value -= 8*((a==b and c==e)+(a==c and b==e)+(a==e and b==c))
        if value:
            edges = (a,b,c,e)
            multiplicity = 24
            for edge in set(edges):
                multiplicity //= factorial(edges.count(edge))
            factors += multiplicity*value**2*mp.fprod(k[edge] for edge in edges)
    eps = 1536*sum(mp.fprod(k[edge] for edge in es)
                   for es in combinations(k,4) if len(set(sum(es,())))==8)
    return factors,eps,2*sum(k.values())


def check_hyper(h, upstream):
    base = upstream["hyperbolic"]
    cap = {(0,6):9}
    cap.update({edge:-3 for j in range(1,6) for edge in [(0,j),(j,6)]})
    assert contractions(cap,7) == (9688896,0,-42)
    assert contractions(dict.fromkeys(combinations(range(7),2),-1),7) == (254016,0,-42)
    w = base["warped_tip_at_reference"]
    cap.update({pair:w["external_section_times_ell2"] for pair in combinations(range(7,11),2)})
    cap.update({(i,j):w["mixed_section_times_ell2"] for i in (0,6) for j in range(7,11)})
    t8, eps, ricci = contractions(cap,11)
    near(t8,w["t8_t8_r4_times_ell8"])
    near(eps,w["minus_eps_eps_r4_over_24_times_ell8"])
    near(ricci,w["ricci11_times_ell2"])
    p = d("2.435e18")
    r0 = d(base["reference_radius"])
    ell0 = d(base["reference_ell"])
    coeff = mp.power(2*mp.pi,-d(10)/3)/73728
    near(coeff,base["alpha_sq_over_ell_D6"])
    ratio = coeff*(t8+eps)/abs(ricci)/ell0**6
    kk = d("5.112e-12")
    for row in h["samples"]:
        r = d(row["r"])
        l = ell0*mp.sqrt((r/r0)**11)
        md = p/mp.sqrt(2*l**7)
        mkk = md/l
        # Solve N(E) E^2 = M4^2 for the bulk Weyl model at unit warped volume.
        sp = mp.root(p**2*mkk**7,9)
        near(row["m_KK_GeV_at_unit_vw"],mkk)
        near(row["species_GeV_at_unit_vw"],sp)
        near(row["local_R4_over_EH"],ratio*(ell0/l)**6)
        cap_lower = Fraction(3,64000)
        exact_lower_coefficient = (8*mp.pi**2/15)/32 * mp.pi/9 * mp.sinh(d("0.3"))**2 / 100
        assert exact_lower_coefficient > d(cap_lower.numerator)/cap_lower.denominator
        near(row["vw_min_regular_product_cap"],d(cap_lower.numerator)/cap_lower.denominator*(r/l)**5)
        near(row["flux_per_v7_continuous"]/base["reference_N7_over_v7"],(l/ell0)**6)
        for key, ref, bound in (("KK",mkk,kk),("GUT",sp,d(h["GUT_GeV"])),("EW",sp,d(h["EW_GeV"]))):
            v = d(row["vw_max_"+key])
            near(ref/mp.sqrt(v),bound)
    for key, cut in (("Lee",kk),("GUT",d(h["GUT_GeV"])),("EW",d(h["EW_GeV"]))):
        radius = d(h["per_unit_vw_r_max"][key])
        ell = ell0*mp.sqrt((radius/r0)**11)
        md = p/mp.sqrt(2*ell**7)
        near(md/ell if key=="Lee" else md*mp.root(2,9),cut)
    near(h["Lee_exact_conversion_meV"],d("197.3269804")/d("38.6"))
    low, high = Fraction(81,63), Fraction(3)
    assert low < Fraction(2) < high
    a,b,w,t = map(Fraction,(1,"17/6",2,0))
    powers = list(zip((a,-b,w,t),(-9,-18,-21,-15)))
    assert sum(c*p for c,p in powers)==0
    assert sum(c for c,p in powers)==Fraction(1,6)
    assert sum(c*p*p for c,p in powers)==45
    # Rational spot check of the full t-dependent stationary formula.
    for t in [Fraction(-1,5),Fraction(0),Fraction(4,7)]:
        b = (9+21*w+15*t)/18
        assert 1-b+w+t == (3-w+t)/6
        assert 81-324*b+441*w+225*t == 63*w-81-45*t
    return {"warped_local_ratio":mp.nstr(ratio,35),"t8":mp.nstr(t8,35),"epsilon_term":mp.nstr(eps,35)}


def check_topology(t):
    # Each character of the order-eight group acts once on the seven coordinates,
    # except the trivial character. An invariant triple is a line of the Fano plane.
    triples = [s for s in combinations(range(1,8),3) if s[0]^s[1]^s[2]==0]
    assert len(triples)==7
    assert t["resolved_b2"]==12 and t["resolved_b3"]==43
    assert sum(t["z2_su5_wilson_line"])==1 and t["centralizer_dimension"]==12
    assert t["sm_weyl"]==3*(6+3+3+2+1+1)
    assert all(r["b2"]+r["b3"]==55 for r in t["mixed_resolution_betti"])
    # Solve the heavy-condensate equal-phase conditions parametrically,
    # then verify all finite character classes of the resulting lattice.
    for j in range(-8,9):
        y = Fraction(2145*j,2)
        for k in range(-8,9):
            x = 10*k+5*j
            assert all((y/n-Fraction(x,10)).denominator==1 for n in (11,13,15))
            assert (x-y-Fraction(x,10)).denominator==1
    return {"invariant_triples":len(triples),"common_phase_check_classes":17*17}


def main(results, data):
    return {
        "imports":audit_imports(),
        "zero_local_imports":True,
        "decimal_precision":mp.dps,
        "thermal":check_thermal(results["g2"],data),
        "racetrack_stationary_samples":check_racetrack(results["g2"],data),
        "hyperbolic":check_hyper(results["hyperbolic"],data),
        "topology":check_topology(results["topology"]),
    }


if __name__=="__main__":
    mp.dps=72
    r,b = (json.loads(Path(p).read_text()) for p in sys.argv[1:])
    print(json.dumps(main(r,b),indent=2,sort_keys=True,allow_nan=False))
