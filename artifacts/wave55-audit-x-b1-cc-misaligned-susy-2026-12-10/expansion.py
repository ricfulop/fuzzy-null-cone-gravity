"""Independent DESI distance residuals and FLRW stress tests."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.special import roots_genlaguerre, roots_legendre

INPUTS = Path(__file__).parent / "inputs"


def closure_model(case, rad):
    w49 = case["constants_w49"]
    root = case["roots"][0]
    kc = root["k_c_GeV"]
    rho = root["rho_GeV4"]
    t, weights = roots_genlaguerre(96,.5)
    dof = np.array([f[1] for f in case["fields"]])
    mass = np.array([f[2] for f in case["fields"]])
    grid = np.linspace(-5,6,4401)
    k = kc*np.exp(grid)
    mu = (mass[None,:]/k[:,None])[:,:,None]
    v = mu+t[None,None,:]
    G = 2*np.exp(-mu[:,:,0])*((v**3*np.sqrt(t+2*mu)/(-np.expm1(-2*v)))@weights)
    F = k**4*(G@dof)/(4*np.pi**2*rho)
    mid = np.searchsorted(grid,0.)
    lo=hi=mid
    while lo>0 and 0<F[lo-1]<F[lo]:
        lo-=1
    while hi<len(grid)-1 and F[hi+1]>F[hi]:
        hi+=1
    forward = CubicSpline(grid,F)
    derivative = forward.derivative()
    inverse = CubicSpline(F[lo:hi+1],grid[lo:hi+1],extrapolate=False)
    pref = 3*w49["M_P_GeV"]**2*(100*w49["GeV_per_km_s_Mpc"])**2/rho
    def E(z,om,h):
        C=pref*h*h
        R=rad(h)
        g0=inverse(C*(1-om-R))
        u=1+z
        background=om*u**3+R*u**4
        g=np.log(background/(om+R))/2
        for _ in range(30):
            arg=g0+g/2
            esq=np.exp(2*g)
            delta=(esq-forward(arg)/C-background)/(2*esq-derivative(arg)/(2*C))
            g-=np.clip(delta,-.4,.4)
            if np.max(np.abs(delta))<1e-11:
                return np.exp(g)
        return np.full_like(z,np.nan,dtype=float)
    return E, float(forward(0))

def evaluate():
    case = json.loads((INPUTS/"likelihood.json").read_text())
    design, cfg = case["constants"], case["gates"]
    data = np.array(case["data"])
    z = data[:,0]
    chol = np.linalg.cholesky(case["cov"])
    nodes, weights = roots_legendre(64)
    zs = np.r_[z, ((1+nodes[None,:])*z[:,None]/2).ravel()]
    labels = case["labels"]
    rad = lambda h: design["omega_gamma_h2"]*(1+design["neutrino_energy_factor"]*design["N_eff"])/h**2

    closure, ckn_root_ratio = closure_model(case,rad)

    def density(kind,z,om,h,extra):
        R = rad(h)
        u = 1+np.asarray(z)
        if kind == "CPL":
            w,v = extra
            return om*u**3+R*u**4+(1-om-R)*u**(3*(1+w+v))*np.exp(-3*v*(1-1/u))
        if kind == "H2":
            return (om*u**3+R*u**4)/(om+R)
        if kind == "H2b":
            nu, = extra
            b,c = 1-nu,1-4*nu/3
            return 1+om/b*(u**(3*b)-1)+R/c*(u**(4*c)-1)
        if kind.startswith("GO"):
            b,alpha = (extra[0],1.5*extra[0]) if kind=="GO0" else extra
            m,r = om/(1-alpha+1.5*b),R/(1-alpha+2*b)
            return m*u**3+r*u**4+(1-m-r)*u**(2*(alpha-1)/b)
        if kind == "CKN":
            # Use the original W49 density kernel, but solve distances and
            # refit parameters in the independent statistic.
            return closure(np.asarray(z),om,h)**2
        c,delta,beta = extra
        t = -np.log(u)
        def rhs(x,v):
            omega, loge = v
            f = R*np.exp(-4*x-2*loge)
            if not 0 < omega < 1:
                return 0.0, -2.0
            B = (2-delta)*c*omega**(1/(2-delta))*np.exp(loge*delta/(2-delta))
            w = -(1+delta+B)/3-beta
            slope = -(3+f+3*w*omega)/2
            return omega*(-3*(1+w+beta)-2*slope), slope
        sol = solve_ivp(rhs,(0,min(float(t.min()),-1e-8)),[1-om-R,0],method="RK45",
                        rtol=2e-10,atol=2e-12,dense_output=True)
        return np.exp(2*sol.sol(t)[1]) if sol.success else np.full_like(u,np.nan)

    def residual(x, kind, get_extra):
        om,h,rd = x[:3]
        E2 = density(kind,zs,om,h,get_extra(x[3:]))
        if np.any(~np.isfinite(E2)) or np.any(E2<=0):
            return np.full(15,1e6)
        E = np.sqrt(E2)
        dh = 1/E[:len(z)]
        dm = (1/E[len(z):].reshape(len(z),len(nodes)))@weights*z/2
        p = {"DM_over_rs":dm,"DH_over_rs":dh,"DV_over_rs":np.cbrt(z*dm**2*dh)}
        pred = design["c_over_100_Mpc"]/(h*rd)*np.array([p[label][i] for i,label in enumerate(labels)])
        return np.r_[solve_triangular(chol,pred-data[:,1],lower=True),
                     (om*h*h-design["planck2018_omega_m_h2"])/design["planck2018_omega_m_h2_sigma"],
                     (rd-design["planck2018_r_d_Mpc"])/design["planck2018_r_d_sigma_Mpc"]]

    def fit(kind, get_extra, bounds=(), seeds=((),)):
        low,high = zip(*[(.050001,.699999),(.400001,.999999),(140,155),*bounds])
        best = min((least_squares(residual,[.31,.68,147.09,*seed],bounds=(low,high),
                                 args=(kind,get_extra),ftol=2e-10,xtol=2e-10,gtol=2e-10)
                    for seed in seeds),key=lambda r:r.cost)
        pars = best.x.tolist()
        return dict(chi2=2*best.cost,Om=pars[0],h=pars[1],rd=pars[2],theta=list(get_extra(pars[3:])))

    def emetrics(kind,res):
        om,h,th = (res[k] for k in ("Om","h","theta"))
        t = .0002
        zz = np.array([0,t,2*t,3*t] if kind=="CKN" else [0,t,2*t,3*t,0.5-t,0.5+t,1090.,1e9])
        ds = density(kind,zz,om,h,th)
        q = -1+(-3*ds[0]+4*ds[1]-ds[2])/(4*t)
        if kind == "CKN":
            return -0.02, 0.02, float(q), [], None
        de = ds - om*(1+zz)**3-rad(h)*(1+zz)**4
        spl = (-3*de[0]+4*de[1]-de[2])/(6*t*de[0])-1
        sec = (2*de[0]-5*de[1]+4*de[2]-de[3])/t**2
        local_wa = (sec/de[0] + 3*(1+spl)-9*(1+spl)**2)/3
        wp = -1+(de[5]-de[4])/(4*t*(de[5]+de[4])/2)
        return float(spl),float(3*(wp-spl)),float(q),[float(x) for x in de[-2:]/ds[-2:]],float(local_wa)

    def ellipse(w,v):
        out = {}
        for name,s in cfg["desi_dr2_published_projections"].items():
            if not isinstance(s,dict):
                continue
            x,y = (w-s["w0_mean"])/s["w0_sigma"],(v-s["wa_mean"])/s["wa_sigma"]
            r = s["rho_w0_wa"]
            out[name] = float((x*x+y*y-2*r*x*y)/(1-r*r))
        return out

    specs = {
        "CPL":("CPL",tuple,((-3,1),(-5,3)),((-0.7,-0.8),)),
        "H1":("CPL",lambda p:(-1,0),(),((),)),
        "H2":("H2",tuple,(),((),)),
        "H2b":("H2b",tuple,((-.005,.005),),((0,),)),
        "H3":("future",lambda p:(1,0,0),(),((),)),
        "H3b":("future",lambda p:(p[0],0,0),((.25,2.5),),((.7,),(1.3,))),
        "H4":("GO0",tuple,((.3,1.5),),((.67,),)),
        "H6":("future",lambda p:(p[0],p[1],0),((.4,3.5),(0,.4)),((1.2,.15),(.8,.05))),
        "interacting":("future",lambda p:(p[0],0,p[1]),((.4,2),(-.4,.4)),((.8,0),(.8,.25))),
        "GO_free":("GO",tuple,((.15,1.0),(.1,1.4)),((.65,.98),(.4,.58))),
    }
    fitted = {}
    for tag,(kind,ex,lim,seed) in specs.items():
        res = fit(kind,ex,lim,seed)
        w,wa,q,early,slope = emetrics(kind,res)
        if tag in {"H3","H3b"}:
            omega = 1-res["Om"]-rad(res["h"])
            c = 1/res["theta"][0]
            wa = np.sqrt(omega)/(3*c)*(1-omega)*(1+2*np.sqrt(omega)/c)
        elif tag == "H4":
            w,wa = -2/(3*res["theta"][0]),0.
        res.update(w0=float(w),wa=float(wa),local_wa=slope,q0=q,early_fractions=early,projection=ellipse(w,wa))
        fitted[tag] = res

    ckn = fit("CKN",tuple)
    w,wa,q,early,slope=emetrics("CKN",ckn)
    for tag in ("H5","H5b"):
        fitted[tag] = dict(ckn,w0=w,wa=wa,q0=q,early_fractions=early,
                           projection=ellipse(w,wa),local_wa=slope)
    # Scan the signed DE radiation budget with conserved matter and radiation.
    probes = []
    for b in np.linspace(.025,1.1,90):
        for alpha in np.linspace(.01,1.3,110):
            if 1-alpha+1.5*b <= .02 or 1-alpha+2*b <= .02:
                continue
            om,h=.3153,.673
            z_early = np.array([1090.,1e9])
            de2 = density("GO",z_early,om,h,(b,alpha))
            early = 1-(om*(1+z_early)**3+rad(h)*(1+z_early)**4)/de2
            if np.all(de2>0) and np.all(np.abs(early)<=.02):
                w,wa,q,_,slope=emetrics("GO",dict(Om=om,h=h,theta=(b,alpha)))
                probes.append([float(b),float(alpha),w,wa,q,slope])
    omega,c,delta,fr=.7,.4,1.,0.
    B=(2-delta)*c*omega**(1/(2-delta))
    growth=1+delta+B+fr
    op=(1-omega)*growth
    hp=(-3-fr+omega*growth)/2
    # d/d(1-a) at a=1, not a finite-redshift secant.
    barrow_wa=B*(op+delta*hp)/(3*(2-delta))
    sign_rows=[]
    for d in np.linspace(0,1,101):
        for c in np.linspace(.4,2,81):
            B=(2-d)*c*omega**(1/(2-d))
            growth=1+d+B
            wa=B*((1-omega)*growth+d*(-3+omega*growth)/2)/(3*(2-d))
            sign_rows.append((float(d),float(c),float(wa)))
    return dict(fits=fitted, lcdm_calibration=ellipse(-1,0),
                ckn_root_density_ratio=ckn_root_ratio,go_early_screen=probes,barrow_sign_grid_min=min(sign_rows,key=lambda row:row[2]),
                barrow_sign_grid_n=len(sign_rows),barrow_counterexample=float(barrow_wa),
                implemented_priors=["r_d","Omega_m h^2"],
                early_screen={"CMB_z":1090,"BBN_z":1e9,"absolute_fraction_max":.02,
                              "scope":"illustrative background screening threshold"})


if __name__ == "__main__":
    print(json.dumps(evaluate(),allow_nan=False))
