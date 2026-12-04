"""Radial Schwinger–Dyson controls and the obstruction to full-phase positivity."""

import argparse
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.linalg.lapack import zgetrf
from scipy.special import gammaln, logsumexp, ndtri, roots_legendre
from scipy.stats import chi2, qmc

from common import GATE56, HERE, dump, load_sources, prior_json, repo


def pair(z):
    return [float(np.real(z)),float(np.imag(z))]


def euclidean_quadrature(mass2, order):
    """Positive SU(2) Wishart reduction, returning the normalized single-axis trace."""
    x,w = roots_legendre(order)
    u,v = np.meshgrid((1+x)/2,(1+x)/2,indexing="ij")
    normal = 1+u+u*v
    a,b,c = 1/normal,u/normal,u*v/normal
    q = 2*(a*b+a*c+b*c)
    spectral = (np.log(np.outer(w,w)*u/(4*normal**3))+
                7*np.log(a*b*c)+np.log((a-b)*(a-c)*(b-c)))
    if mass2 == 0:
        logs = [gammaln((27+k)/2)-np.log(2)-(27+k)/2*np.log(q) for k in (0,1)]
    else:
        center = 52/(mass2+np.sqrt(mass2**2+208*q))
        width = 1/np.sqrt(26/center**2+2*q)
        upper = center+20*width
        s = upper[...,None]*(1+x)/2
        kernel = 26*np.log(s)-mass2*s-q[...,None]*s*s+np.log(upper[...,None]*w/2)
        logs = [logsumexp(kernel+k*np.log(s),axis=-1) for k in (0,1)]
    return float(np.exp(logsumexp(spectral+logs[1])-logsumexp(spectral+logs[0]))/20)


def radial_sdp(mass2, order, reference=0.):
    """A relaxation on (s,Q), with SOS moment/localizing and radial Ward constraints."""
    # Balance moments around the scale of the low-degree integral. This is only
    # a coordinate change for the solver, even if the scale uses quadrature.
    scale = max(1.,20*reference)
    basis = [(i,j) for j in range(order+1) for i in range(2*order-2*j+1)]
    indices = {x:i for i,x in enumerate(basis)}
    n = len(basis)
    def row(terms):
        out = np.zeros(n)
        for key,value in terms.items():
            out[indices[key]] += value
        return out
    equalities = [row({(0,0):1})]
    for i,j in basis:
        if i+2*j+2 <= 2*order:
            equalities.append(row({(i,j):27+i+2*j,(i+1,j):-mass2*scale,(i,j+1):-2*scale**2}))
    blocks = [np.array(equalities)]
    cones = [clarabel.ZeroConeT(len(equalities))]
    for poly, degree in [({(0,0):1},0),({(1,0):1},1),({(0,1):1},2),
                         ({(2,0):2/3,(0,1):-1},2)]:
        words = [(i,j) for i,j in basis if 2*(i+2*j)+degree<=2*order]
        rows = []
        for j,(c,d) in enumerate(words):
            for i in range(j+1):
                a,b = words[i]
                factor = 1 if i==j else np.sqrt(2.)
                rows.append(-factor*row({(k+a+c,l+b+d):v for (k,l),v in poly.items()}))
        blocks.append(np.array(rows))
        cones.append(clarabel.PSDTriangleConeT(len(words)))
    a = sparse.csc_matrix(np.vstack(blocks))
    b = np.zeros(a.shape[0])
    b[0] = 1
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 2
    settings.max_iter = 180
    out = []
    for sign in (1,-1):
        cost = row({(1,0):sign*scale/20})
        sol = clarabel.DefaultSolver(sparse.csc_matrix((n,n)),cost,a,b,cones,settings).solve()
        objective = sol.obj_val
        out.append({"status":str(sol.status), "bound_candidate":float(sign*objective) if np.isfinite(objective) else None,
                    "primal_residual":float(sol.r_prim),"dual_residual":float(sol.r_dual)})
    return {"degree_in_s":2*order,"moment_count":n,"minimum":out[0],"maximum":out[1]}


def certified_radial_range(mass2):
    """Exact cone certificate using Q <= 2s²/3 and the first two Ward rows."""
    if not mass2:
        return [0,None]
    m = Fraction(str(mass2))
    lo = 27/(20*(m+Fraction(112,3)/m))
    hi = Fraction(27,20)/m
    return [str(lo),str(hi)]


def phase_witness(Model, n, signature, seed):
    model = Model(n,signature=signature)
    rng = np.random.default_rng(seed)
    phases = []
    euler = []
    records = []
    for i in range(4):
        x = rng.normal(size=(10,model.rank))
        m = model.fermion(x)
        p, magnitude = model.weight(m)
        p2, l2 = model.weight(model.fermion(1.25*x))
        euler.append(abs((l2-magnitude)/np.log(1.25)-model.degree))
        lu,piv,status = zgetrf(m)
        if status != 0:
            raise ArithmeticError(f"Unexpected singular phase witness at pivot {status}")
        diag = np.diag(lu)
        numeric_sign = np.prod(diag/abs(diag))*(-1)**int(np.count_nonzero(piv!=np.arange(len(piv))))
        numeric_det = np.log(abs(diag)).sum()
        boson = sum(model.boson(x)[:3])
        records.append({"pfaffian_phase":pair(p),"pfaffian_phase_dilation_error":float(abs(p2-p)),
                        "pf_squared_vs_determinant_phase_error":float(abs(p*p-numeric_sign)),
                        "pf_squared_vs_determinant_log_modulus_error":float(abs(2*magnitude-numeric_det)),
                        "action_imaginary":float(boson.imag)})
        phases.append(p*np.exp(-1j*boson.imag))
    return {"rank":model.rank,"fermion_degree":model.degree,"samples":records,
            "max_homogeneity_degree_error":float(max(euler)),
            "max_relative_density_phase_imaginary":float(max(abs((p/phases[0]).imag) for p in phases))}


def radial_flow_near_zero(a,b,degree):
    """Flat log flow and a smooth metric suppression, on the same complex ray."""
    cutoff = 1e-5
    records = []
    for r0 in (.005,.01,.02,.04):
        for regular in (False,True):
            z0 = r0*np.exp(.19j)
            def rhs(_,v):
                z = complex(*v)
                force = np.conj(2*a*z+4*b*z**3-degree/z)
                if regular:
                    force *= abs(z)**2/(1+abs(z)**2)
                return force.real,force.imag
            def end(_,v):
                return np.linalg.norm(v)-cutoff
            end.terminal = True
            end.direction = -1
            stop = 2*r0*r0/(2*degree) if not regular else 8/degree
            sol = solve_ivp(rhs,(0,stop),[z0.real,z0.imag],events=end,rtol=1e-9,atol=1e-12)
            records.append({"start_radius":r0,"metric_suppressed":regular,"hit":bool(len(sol.t_events[0])),
                "time_in_units_of_r0_squared_over_2P":float(sol.t[-1]*2*degree/r0**2),
                "start_speed":float(np.linalg.norm(rhs(0,sol.y[:,0]))),
                "end_radius":float(np.linalg.norm(sol.y[:,-1]))})
    return records


@lru_cache
def nodes(order):
    return roots_legendre(order)


def reduced_radial(a,b,shape,v,order,steep):
    """Two contours, same angular draws. On steep route choose Bu²+Au=t real."""
    x,w = nodes(order)
    center = 2*(shape-1)/(a.real+np.sqrt(a.real*a.real+8*b*(shape-1)))
    width = 1/np.sqrt((shape-1)/center**2+2*b)
    upper = center+18*width
    if steep:
        t = (a.real*upper+b*upper*upper)*(1+x)/2
        root = np.sqrt(a*a+4*b*t)
        u = 2*t/(a+root)
        log = (shape-1)*np.log(u)-t + np.log((a.real*upper+b*upper*upper)/2/root)
    else:
        u = upper*(1+x)/2
        log = (shape-1)*np.log(u)-a*u-b*u*u+np.log(upper/2)
    offset = max(log.real)
    ds = w*np.exp(log-offset)
    return offset,ds.sum(),v*np.dot(ds,u)


def angular_sample(Model, tilt, power):
    model = Model(3,signature="L")
    rank = model.rank
    degree = 10*rank+model.degree
    blocks = []
    radial_error = []
    control = None
    for seed in range(14200,14208):
        unit = qmc.Sobol(rank*(rank+1)//2+rank,scramble=True,seed=seed).random_base2(power)
        y = np.zeros((len(unit),10,rank))
        i,j = np.triu_indices(rank,k=1)
        d = np.arange(rank)
        y[:,1+d,d] = np.sqrt(chi2.ppf(unit[:,:rank],9-d))
        y[:,1+i,j] = ndtri(unit[:,rank:rank+len(i)])
        y[:,0] = ndtri(unit[:,-rank:])
        x = y/np.linalg.norm(y,axis=(1,2))[:,None,None]*tilt[None,:,None]
        for j,field in enumerate(x):
            phase, magnitude = model.weight(model.fermion(field))
            b,a = model.boson(field)[:2]
            b = float(b.real)
            v = np.sum(field[0]**2)/3
            vals = []
            for steep in (False,True):
                offset,den,num = reduced_radial(a,b,degree/2,v,64,steep)
                vals.append((offset+magnitude,den*phase,num*phase))
            if j%128==0:
                offset,den,num = reduced_radial(a,b,degree/2,v,96,True)
                oo,dd,nn = vals[0]
                radial_error.append(max(abs(dd*np.exp(oo-offset-magnitude)/(den*phase)-1),
                                        abs(nn*np.exp(oo-offset-magnitude)/(num*phase)-1)))
            blocks.append(vals)
            if control is None:
                control = radial_flow_near_zero(a,b,model.degree)
    logs = np.asarray([[v[0] for v in r] for r in blocks])
    raw = np.asarray([[[v[1],v[2]] for v in r] for r in blocks])
    weights = raw*np.exp(logs-logs.max(axis=0))[:,:,None]
    out = {}
    for k,key in enumerate(("linear","radial_bosonic_steepest")):
        den, num = weights[:,k].T
        wsum = den.sum()
        block_den = den.reshape(8,-1).sum(axis=1)
        block_num = num.reshape(8,-1).sum(axis=1)
        loo = (num.sum()-block_num)/(wsum-block_den)
        se = np.sqrt(7/8*np.sum(np.abs(loo-loo.mean())**2))
        out[key] = {"draws":len(den),"phase_adjusted_ess":float(abs(wsum)**2/np.sum(abs(den)**2)),
                    "phase_overlap":float(abs(wsum)/np.sum(abs(den))),
                    "x0sq":pair(num.sum()/wsum),"complex_jackknife_se":float(se)}
    out["max_radial_linear_vs_steep_96_relative"] = float(max(radial_error))
    out["flat_vs_suppressed_log_flow_near_origin"] = control
    return out


def run(root,out,power=10):
    inputs = {GATE56:["algebra.py","ikkt.py","samples.py","exact_su2.py","contours.py","ensemble.py"]}
    with load_sources(root,inputs,["ikkt","exact_su2","contours"]) as (ikkt,exact,contours):
        baseline = prior_json(root,GATE56,"ikkt_results.json")
        lor = exact.lorentzian_reference(order=84,top_cut=19.)
        lrow = baseline["su2"]["reference"]["x0sq"]
        eucl = []
        for mass in (1.,.3,.1,0.):
            first, second = [euclidean_quadrature(mass,k) for k in (32,56)]
            eucl.append({"mass2":mass,"normalized_trace_numerical":second,"quadrature_order_difference":abs(first-second),
                         "exact_ward_support_enclosure":certified_radial_range(mass),
                         "sdp_relaxations":[radial_sdp(mass,order,second) for order in (1,2,3)]})
        result = {"trace_convention":"Tr(X_mu²)/N","gpu_spend":0,
                  "lorentzian_epsilon_equals_mass2_equals_one":{
                    "quadrature_replay":{k:pair(v) for k,v in lor.items()},"gate5a_x0sq":lrow,
                    "minimum_distance_to_real_moment":abs(lrow["im"]),
                    "ordinary_positive_gram_bounds_available":False},
                  "euclidean_su2":eucl,
                  "phase_witnesses":{f"{sig}{n}":phase_witness(ikkt.Model,n,sig,1500+n)
                                     for sig in ("E","L") for n in (2,3,4)},
                  "phase_full_bounds":{"E3":None,"E4":None,"L2":None,"L3":None,"L4":None,"large_N":None},
                  "symmetry":{"anisotropy_one_point_difference":0,
                      "scope":"Exact finite-N permutation symmetry for unsourced spatial extents whenever Z is nonzero. "
                              "Ordered inertia eigenvalues and large-N source-selected vacua are distinct."},
                  "su3_radial_benchmark":angular_sample(ikkt.Model,contours.TILT,power),
                  "decision":{"gate":"HOLD","width_fraction_max_su2":.01,"target_absolute_width_su2":.000538363,
                              "target_relative_width_finite_n":.05,"thimble_min_phase_ess":100,
                              "thimble_min_overlap":.1,"gate5b_authorized":False}}
        dump(out/"ikkt_results.json",result)
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=None)
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--power",type=int,default=10)
    options = parser.parse_args()
    run(options.root or repo(),options.out,options.power)
