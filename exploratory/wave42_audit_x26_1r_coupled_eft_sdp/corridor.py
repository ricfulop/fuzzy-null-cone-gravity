"""Construct MPS from exact moments and attack the finite-IR corridor."""
from fractions import Fraction as Q
from math import ceil

from flint import arb, ctx, fmpq, fmpq_mat, fmpq_poly
import mpmath as mp

from audit_data import document
from math_audit import GG, P, PHI, T, U, ball, integral, jacobi, kernels, moment, prepare_rational, integrate_polynomial, integrated_series

H0 = Q("2245193/798435859375000000000000000000000000000000000")
SCALES = dict(gate_upper=Q(1,100), x26_1_counterexample=Q(1,1000), w26_1_default=Q(1,10**6),
              H0_over_me=H0) | {"a5_shared_1e-10":Q(1,10**10)}
SPINS = (2,3,200,201,202,500,1000,10000)
BASIS = [P**k*T**2 for k in range(3)]
MATRIX = fmpq_mat(3,3,[integral(b*U**(2*m)) for m in range(3) for b in BASIS])


def smear(phi, e):
    e = fmpq(str(e))
    rhs = fmpq_mat(3,1,[integral(phi*P**(2*m),0,e)/e**(2*m+1) for m in range(3)])
    eta = MATRIX.solve(rhs)
    bump = sum(eta[k,0]*b for k,b in enumerate(BASIS))
    defect = [e**(2*m+1)*integral(bump*U**(2*m))-integral(phi*P**(2*m),0,e) for m in range(4)]
    assert defect[:3] == [0]*3 and defect[3] != 0
    norm = e*(sum(abs(phi[j])*e**j/(j+1) for j in range(len(phi)))+
              sum(abs(eta[k,0])*integral(b) for k,b in enumerate(BASIS)))
    return e, bump, norm, defect[3]


def inverse_square_polynomial(q, lo, hi):
    """Antiderivative of q(p)/p^2 is rational plus q[1] times log(p)."""
    rational = q[0]*(1/lo-1/hi) + sum(q[j]*(hi**(j-1)-lo**(j-1))/(j-1) for j in range(2,len(q)))
    return rational, q[1]


def sum_rules():
    mp.mp.dps = 80
    def mpq(v):
        return mp.mpf(int(v.p))/int(v.q)

    def polylog_coordinate(poly, t):
        x = mp.exp(t)
        return mp.polyval([mpq(v) for v in reversed(poly.coeffs())],x)/x

    rows=[]
    for name,phi in {"univ":PHI, **{k:v["g"] for k,v in GG.items()}}.items():
        for label,eps in SCALES.items():
            e,bump,_,d = smear(phi,eps)
            ra,la = inverse_square_polynomial(phi,e,fmpq(1))
            rb,lb = inverse_square_polynomial(bump(P-1),fmpq(1),fmpq(2))
            log_e = mp.log(mpq(e))
            closed = mpq(ra+rb/e)-mpq(la)*log_e+mpq(lb/e)*mp.log(2)
            direct = mp.quad(lambda t: polylog_coordinate(phi,t),[log_e,log_e/2,0])
            direct += mp.quad(lambda t:polylog_coordinate(bump(P-1),t),[0,mp.log(2)])/mpq(e)
            error = abs(direct-closed)
            rows.append({"phi":name,"scale":label,"error":mp.nstr(error,8),"fourth_moment_nonzero":bool(d),
                         "pass":bool(error <= mp.mpf("3e-46"))})
    for name, d in GG.items():
        g,f,h,z,b = (d[k] for k in ("g","f","h","0","b"))
        assert (moment(g,0),moment(f,0),moment(h,0)) == ((1,0,0) if name=="pure" else (1,1,-4))
        assert (moment(g+z,2),moment(f,2),moment(h,2),moment(z+b/4,4)) == (0,0,0,0)
    return rows


def perturbation(poly, a, b, omega, x, smear_data, kind):
    e,bump,norm,_=smear_data
    # At most 30 Taylor coefficients are integrated exactly against D.
    # Bound the omitted terms from their absolute generating function.
    if not x:
        return arb(0), arb(0)
    nterms = 30
    denom = T**a*U**b
    coeff=[]
    for n in range(nterms):
        coeff.append(poly[n] - sum(denom[k]*coeff[n-k] for k in range(1,min(n+1,len(denom)))))
    perturb=arb(0)
    xball=ball(x)
    for k in range(3,nterms):
        # The removed piece below epsilon and the bump in s in [0,1].
        remove = sum(F[j]*e**(j+power+1)/(j+power+1) for j in range(len(F))) if False else None
        defect = moment_defect(kind[1],e,bump,k)
        perturb += ball(coeff[k]*defect)*xball**k
    y_max = 4*ball(e)**2*xball
    t = max(ball(Q(9))/ball(omega)**2, (2*y_max).upper())
    if kind[0] in {"g1","g2"} and not t < 1:
        t = (1+y_max)/2
    assert t > y_max
    assert kind[0] not in {"g1", "g2"} or t < 1
    i0 = (2*ball(omega)*t.sqrt()).bessel_i(0)
    M = {"plain":lambda:i0, "weighted":lambda:(1+t)*i0,
         "g1":lambda:(i0+t)/(1-t), "g2":lambda:i0+t/(1-t)}[kind[0]]()
    ratio = y_max/t
    residual = (ball(norm)*ratio**nterms*M).upper()
    error_cap = (ball(norm)*ratio**3*M).upper()
    return perturb+arb(0,residual),error_cap


from functools import lru_cache

@lru_cache(maxsize=2048)
def _defect(coef,bump_coef,e,k):
    return e**(2*k+1)*integral(fmpq_poly(list(bump_coef))*U**(2*k))-sum(
        c*e**(j+2*k+1)/(j+2*k+1) for j,c in enumerate(coef))


def moment_defect(phi,e,bump,k):
    return _defect(tuple(phi.coeffs()),tuple(bump.coeffs()),e,k)


def grid(J, cap):
    """Use squared rational impact cutoffs, seam points and points close to x endpoints."""
    N = 2*J+1
    xcap=min(Q(1),(cap/N)**2)
    pts={Q(0), xcap, xcap*Q(99999999,10**8)}
    for b in (Q(1,2),Q(4),Q(10),Q(19999,1000),Q(20),Q(20001,1000),Q(130),Q(165),Q(300),Q(1000),Q(8000)):
        x=(b/N)**2
        if x <= xcap:
            pts.add(x)
    for x in (Q(1,100),Q(1,10),Q(1,2),Q(9,10),Q(999999,1000000)):
        if x <= xcap:
            pts.add(x)
    return sorted(pts)


def attack():
    target_caps=document("c2_finite_ir")["corridor"]
    rows=[]
    for J in SPINS:
        ctx.prec=max(520,ceil(2.75*J)+300)
        univ,gg=kernels(J)
        universal0={k:integrate_polynomial(p,PHI) for k,p in univ.items()}
        photon0={}
        selected=("g1","g2","01","02","f","b1","b+" if J%2==0 else "b-")
        for name,ph in GG.items():
            photon0[name]={}
            for k in selected:
                p,a,b,w=gg[k]
                if ph[w] and p:
                    photon0[name][k]=prepare_rational(p,ph[w],a,b)
        u0={}
        photon={}
        smears={}
        for label,eps in SCALES.items():
            caps = {}
            for key,name in (("pure_g2","pure"),("rn_wgc_5x5","rn")):
                exponent=Q(target_caps[key][label]["B_star_dyadic_exponent"])
                low=(arb(2)**ball(exponent)).lower()
                # 12 places directed down. Small relative margin at corridor edge.
                caps[name]=Q(int((low*10**12).floor().unique_fmpz()),10**12)
            for x in sorted(set(grid(J,caps["pure"])) | set(grid(J,caps["rn"]))):
                in_families=[name for name in GG if (2*J+1)**2*x <= caps[name]**2]
                if x not in u0:
                    u0[x]={k:pol(ball(x)) for k,pol in universal0.items()}
                def to_pert(pol,a,b,key,phi):
                    native=Q(2*J+4 if key=="P3" else 2*J+1,2)
                    kind=key if key in ("g1","g2") else ("weighted" if key in ("K2","K3","H4") else "plain")
                    cache_key=("univ" if phi is PHI else str(phi),eps)
                    if cache_key not in smears:
                        smears[cache_key]=smear(phi,eps)
                    return perturbation(pol,a,b,native,x,smears[cache_key],(kind,phi))
                du={k:to_pert(pol,0,0,k,PHI) for k,pol in univ.items()}
                ref=u0[x]
                u={k:v+du[k][0] for k,v in ref.items()}
                xa=ball(x)
                diagonals={"H0":u["H0"],"P3":u["P3"],"I2":u["I2"],
                           "d1":((1+3*xa)*u["I2"]+3*u["K2"])/4}
                if J>=3:
                    diagonals["d3"]=(u["K3"]+3*(1-xa)*u["I3"])/4
                if "H4" in u:
                    diagonals["H4"]=u["H4"]
                checks=list(du.values())
                for name in in_families:
                    ph=GG[name]
                    cache_key=(name,x)
                    if cache_key not in photon:
                        photon[cache_key]={k:photon0[name][k](x) if k in photon0[name] else arb(0) for k in selected}
                    z=photon[cache_key]
                    d_g = {}
                    for k in ("g1","g2"):
                        num,a,b,_=gg[k]
                        d_g[k]=to_pert(num,a,b,k,ph["g"])
                        checks.append(d_g[k])
                    lead=z["g1"]+d_g["g1"][0]+z["01"]+z["b1"]
                    if J%2==0:
                        diagonals[name+"_Vplus"]=lead+z["f"]
                        if name!="rn" or x!=0:  # exact RN duality zero at the forward endpoint
                            diagonals[name+"_Vminus"]=lead-z["f"]
                        diagonals[name+"_even"]=z["g2"]+d_g["g2"][0]+z["02"]+z["b+"]
                    else:
                        diagonals[name+"_odd"]=z["g2"]+d_g["g2"][0]+z["02"]+z["b-"]
                bound_ok=all(abs(value)<=limit for value,limit in checks)
                worst=min(diagonals,key=lambda k:float(diagonals[k]))
                rows.append({"J":J,"scale":label,"x":str(x),"B":float((2*J+1)*xa.sqrt()),
                             "families":in_families,"diagonals":len(diagonals),"error_checks":len(checks),
                             "bound_ok":bool(bound_ok),"min_diagonal":str(diagonals[worst].lower().str(11,radius=False)),
                             "min_channel":worst,"negative":[k for k,v in diagonals.items() if v<0],
                             "unresolved":[k for k,v in diagonals.items() if not v>0 and not v<0]})
        print(f"corridor J={J}: {sum(row['J']==J for row in rows)} points",flush=True)
        integrated_series.cache_clear()
    return rows
