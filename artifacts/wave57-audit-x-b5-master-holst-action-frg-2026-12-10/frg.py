"""Cutoff integrals, fixed points and piecewise threshold checks on local CPU."""
from functools import lru_cache
from math import exp, expm1, gamma, log, pi, sqrt
import json

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

from physics import GAMMA_SU2, load


@lru_cache(maxsize=16384)
def moment(shape, n, p, w, tilde=False):
    if shape == "litim":
        return 1/(gamma(n+(2 if tilde else 1))*(1+w)**p)

    def integrand(z):
        delta = -expm1(-z)
        r = z*exp(-z)/delta
        p0 = z/delta
        numerator = r if tilde else r*p0
        return z**(n-1)*numerator/(p0+w)**p

    return quad(integrand, 0, 80, epsabs=4e-10, epsrel=4e-10, limit=250)[0]/gamma(n)


def contributions(couplings):
    ns, nw, nv, xi = couplings
    return ns + nw - 4*nv + 6*xi, ns - 2*nw + 2*nv


def coefficients(shape, lam, matter, model):
    def phi(n, p, w, tilde=False):
        return moment(shape,n,p,w,tilde)
    w = -2*lam
    b, st = contributions(matter)
    b1 = (-26*phi(1,1,w)+(b-20)*phi(1,1,0))/(6*pi)
    b2 = 0.0
    if model == "matched":
        # Minimal dressing of the retained -26 graviton trace only.
        b2 = 26*phi(1,1,w,True)/(12*pi)
    if model == "type_I":
        # Standard single-metric type-I graviton kernel, with fixed matter addendum.
        b1 = (20*phi(1,1,w)-72*phi(2,2,w)+(2*b-16)*phi(1,1,0)-24*phi(2,2,0))/(12*pi)
        b2 = -(20*phi(1,1,w,True)-72*phi(2,2,w,True))/(24*pi)
    c0 = (10*phi(2,1,w)+(st-8)*phi(2,1,0))/(2*pi)
    c_eta = -5*phi(2,1,w,True)/(2*pi) if model != "one_loop" else 0.0
    return b1, b2, c0, c_eta


def fixed_points(shape, matter, model):
    def where(lam):
        b1,b2,c0,c_eta = coefficients(shape,lam,matter,model)
        # g_* = -2/(B1-2 B2). Multiply out to avoid mistaking a pole for a zero.
        return 2*lam*(b1-2*b2) + c0 - 2*c_eta

    grid = np.unique(np.r_[np.linspace(-40, 0.49, 480), .5-np.geomspace(1e-4,.02,120)])
    roots = []
    previous = where(grid[0])
    for left, right in zip(grid[:-1], grid[1:]):
        current = where(right)
        if previous*current < 0:
            lam = brentq(where,left,right,xtol=1e-13)
            b1,b2,_,_ = coefficients(shape,lam,matter,model)
            if abs(b1-2*b2) > 1e-10:
                g = -2/(b1-2*b2)
                denominator = 1-g*b2
                if g > 0 and abs(denominator) > 1e-8:
                    def betas(g_lam):
                        g_local, lam_local = g_lam
                        aa,bb,cc,dd = coefficients(shape,lam_local,matter,model)
                        eta = g_local*aa/(1-g_local*bb)
                        return np.array([(2+eta)*g_local,(eta-2)*lam_local+g_local*(cc+dd*eta)])

                    point = np.array([g,lam])
                    residual = max(abs(betas(point)))
                    assert residual < 1e-8
                    step = 1e-7
                    jac = np.column_stack([(betas(point+step*d)-betas(point-step*d))/(2*step)
                                           for d in np.eye(2)])
                    exponents = sorted(np.linalg.eigvals(-jac),key=lambda x:(x.real,x.imag),reverse=True)
                    roots.append({"g":g,"lambda":lam,"denominator":denominator,"residual":residual,
                                  "critical_exponents":[[float(x.real),float(x.imag)] for x in exponents],
                                  "on_gaussian_denominator_branch": denominator > 0})
        previous = current
    return roots


def thresholds(card):
    mass = card["mass_spectrum_GeV"]
    cp = card["canonical_parameters"]
    return [
        (0, 0, 0, 12, 0), (91.1876, 0, 48, 0, 0), (125.2, 4, 0, 0, 4*cp["xi_H"]),
        (mass["M_S"], 1, 0, 0, cp["xi_S"]), (mass["M_Phi1"], 4, 0, 0, 0),
        (mass["M_D"], 0, 12, 0, 0), (mass["M_Phi2"], 4, 0, 0, 0),
        (mass["M_Q"], 0, 24, 0, 0), (mass["M_PQ_radial"], 2, 0, 0, 0),
    ]


def active(sectors, k, sign):
    ns,nw,nv,xi = np.sum([row[1:] for row in sectors if row[0] <= k],axis=0)
    return float(ns), float(nw), float(nv), float(sign*xi)


def trajectory(sectors, mp, sp, shape, sign, driver, model):
    start = 91.1876
    knots = sorted({start, sp, mp, 10*mp, *(row[0] for row in sectors if row[0]>start)})
    initial = [0,0,log(GAMMA_SU2)]
    output = {}
    samples = []
    for left,right in zip(knots[:-1],knots[1:]):
        matter = active(sectors,sqrt(left*right),sign)

        def rates(t, y):
            u, lam, lg = y
            w = exp(2*t+u)/(8*pi)
            q = exp(2*lg)
            lam_eval = min(lam, .4998)
            b1,b2,c0,ceta = coefficients(shape,lam_eval,matter,model)
            denom = 1-w*b2
            eta = w*b1/max(denom,1e-4)
            if driver == "HR":
                dgamma = -w*(55*lam*lam-192*lam+92)/(32*pi*(lam-1)**2)
            elif driver == "DR":
                dgamma = 1.94*w/3.30
            else:
                dgamma = w*(q+1)*(23*q-5)/(8*pi*q)
            return eta,(eta-2)*lam+w*(c0+ceta*eta),dgamma,denom

        def stop(t,y):
            u,lam,lg = y
            denom = rates(t,y)[3]
            return min(4-2*t-u+log(8*pi),.49-lam,lam+60,14+lg,14-lg,denom-1e-3)

        stop.terminal = True
        stop.direction = -1
        sol = solve_ivp(lambda t,y: rates(t,y)[:3],(log(left/mp),log(right/mp)),
                        initial, method="DOP853", rtol=1e-9,atol=1e-12,max_step=.45,events=stop)
        if model == "matched":
            for tick, values in zip(sol.t,sol.y.T):
                k = exp(tick)*mp
                if k >= 1e16:
                    samples.append([k,rates(tick,values)[3]])
        initial = sol.y[:,-1]
        endpoint = sol.t[-1]
        eta, _, dg, denom = rates(endpoint,initial)
        rel_k = exp(endpoint)
        row = {"k_GeV":rel_k*mp,"G_over_GN":exp(initial[0]),
               "lambda":initial[1],"gamma":exp(initial[2]),"eta":eta,"d_log_gamma":dg,
               "denominator":denom,"r4_slope":-2-eta-dg,
               "g":rel_k**2*exp(initial[0])/(8*pi)}
        if right == sp and sol.status == 0:
            output["species"] = row
        if right == mp and sol.status == 0:
            output["planck"] = row
        output["end"] = row
        output["stop"] = "event" if sol.status == 1 else ("solver_failure" if sol.status < 0 else "completed")
        if sol.status != 0:
            break
    if samples:
        output["denominator_samples"] = samples
    return output


def holst():
    lam = (192-sqrt(192**2-4*55*92))/110
    g = -64*pi*(lam-1)**2/(55*lam**2-42*lam-18)
    exponent = (-16*pi*lam/g-5*log((1-lam)**2)+34*log(g*g)+241.42)/24
    # Table 1, all numerators in units 1/pi^2, at lambda=0.
    p9 = 55/64
    projection = {}
    for basis,p8,p10 in (("B2",5/96,-178/384),("B3",-5/96,70/384),("B4",-5/32,25/32)):
        squared = -p8/(p9+p10)
        projection[basis] = {"gamma_sq":squared,"g_if_real":pi/(2*p9) if squared>0 else None}
    return {
        "HR_fixed_lambda_zero":projection,
        "HR_B1_g":g,"HR_B1_lambda":lam,"HR_log_target":exponent,
        "HR_euclidean_gamma":1/sqrt(1+exp(exponent)),
        "HR_formal_lorentzian_log_only_gamma":1/sqrt(expm1(exponent)),
        "DR_theta_gamma_at_zero":-1.98,"DR_theta_inverse_gamma_at_infinity":1.94,
        "BS_single_dirac_gamma":sqrt(5/23),"BS_single_dirac_g_off_shell":4*pi/11,
        "BS_single_dirac_theta_at_assumed_g":-28/11,
        "BS_naive_multiply_42_theta_at_same_g":-42*28/11,
    }


def xi_stress(xh,xs,ls):
    # delta_i is the plateau coefficient displaced from -1/6.
    # Fixed quartic local stress with representative SM couplings, gravity off.
    results = {}
    for portal in (0.0, .005, -.005):
        h_diag = 12*.05+6*.5**2-1.5*.46**2-4.5*.53**2
        jac = np.array([[h_diag,portal],[4*portal,6*ls]])/(16*pi*pi)
        delta = expm(jac*log(1e10))@np.array([xh+1/6,xs+1/6])
        results[str(portal)] = {"xi_plateau_H":delta[0]-1/6,"xi_plateau_S":delta[1]-1/6,
                                "eigenvalues":list(np.linalg.eigvalsh(np.diag([2.,1.])@jac@np.diag([.5,1.])))}
    return results


def main():
    card = load("exploratory/wave51_unified_desert_cosmo_r5/results/toe_parameter_card.json")
    cp = card["canonical_parameters"]
    mp = load("exploratory/wave53_b5_regulator_dictionary/results/pillar_b5b.json")["MP_GeV"]
    species = card["uv_spectrum"]["Lambda_sp_W48"]
    sectors = thresholds(card)
    ladder = {}
    for k in sorted({91.1876, 10*mp, *(row[0] for row in sectors if row[0]>0)}):
        ladder[str(k)] = {label:contributions(active(sectors,k,sgn))[0]-46
                          for label,sgn in [("target",-1),("minimal",0),("plateau",1)]}
    roots = {}
    for shape in ("litim","exponential"):
        for model in ("one_loop","matched","type_I"):
            for name, content in {
                "pure":(0,0,0,0),"SM48":(4,48,12,0),
                "minimal":active(sectors,mp,0),"target":active(sectors,mp,-1),
                "plateau":active(sectors,mp,1),
            }.items():
                roots[f"{shape}/{model}/{name}"] = fixed_points(shape,content,model)
    trajectories = {}
    for shape,sign,driver in [
        ("litim",-1,"HR"),("litim",-1,"DR"),("litim",-1,"BS"),
        ("exponential",-1,"HR"),("litim",0,"HR"),
        ("litim",1,"HR"),("exponential",1,"HR"),
    ]:
        for model in (("one_loop","matched") if sign==1 or (sign==-1 and driver=="HR") else ("one_loop",)):
            key = f"{shape}/{sign}/{driver}/{model}"
            trajectories[key] = trajectory(sectors,mp,species,shape,sign,driver,model)

    denominator_at_zero = {
        f"{shape}/{model}": coefficients(shape,0,active(sectors,mp,1),model)[1]
        for shape in ("litim","exponential") for model in ("matched","type_I")
    }
    return {"ladder_Btot":ladder,"species_GeV":species,"area_floor_ellP2":32*pi*pi*(mp/species)**2,
            "alternative_mp_over_sqrt_W_GeV":mp/sqrt(411),
            "roots":roots,"r_mass_dimensions":[0,0,1,0],"canonical_slopes":[0,0,1,-2],
            "trajectories":trajectories,"holst":holst(),"denominator_B2_at_lambda_0":denominator_at_zero,
            "xi_stress":xi_stress(cp["xi_H"],cp["xi_S"],cp["lambda_S"]),
            "xi_sum":4*cp["xi_H"]+cp["xi_S"],"B_mat_plateau":contributions(active(sectors,mp,1))[0]}


if __name__ == "__main__":
    print(json.dumps(main(),sort_keys=True,indent=2,allow_nan=False))
