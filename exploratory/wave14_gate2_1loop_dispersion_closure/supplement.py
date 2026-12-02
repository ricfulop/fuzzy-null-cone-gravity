"""Additional interference, matched-point and finite precision controls."""

import json

import mpmath as mp
import numpy as np
from scipy.special import zeta

from certificate import audit, data, fit
from diagnose import HERE, LAM, eliminate
from dispersion import arc_coordinates, moments, project_mhv, soft_dressing
from grid import Grid, contact, heavy, local, setup
from sdp import solve
from spectral import SPECTRA, Spectrum, stripped_mhv_parts

E = .01
NAMES = ("g0","g2","g3","g4")
SCENARIOS = {
    "heterotic_Z12_visible_and_hidden_E8": Spectrum(98,61+248,12+248,1),
    "type_I_torus_generic_Wilson_lines": Spectrum(2+6*16,4+4*16,6+16,4),
    "type_IIB_torus_massless_N8": Spectrum(70,56,28,8),
}


def basis_polynomial(name, s, t):
    u = -s-t
    k = s*s+t*t+u*u
    return dict(g0=1, g2=k, g3=s*t*u, g4=k*k)[name]


def scenarios(grid):
    system = setup(grid)
    nn,psd,cn,cp,counts = heavy(grid,system)
    caps = np.r_[cn,cp]/LAM
    q = system["p"]**2
    pole = local(system, 1/q, 0*q, 0*q, 0*q)
    columns = {k:contact(system,k) for k in NAMES}
    rows = np.arange(len(pole))
    results = {}

    def check(name, source, free=(), metadata=None):
        na,pa,b,_ = eliminate(nn,psd,source,free,rows)
        res, y, x = solve(na,pa,b,caps,primal=bool(len(free)))
        if len(free):
            t,d,r = x[len(nn):].reshape(3,-1)
            j,k,m = psd.transpose(1,0,2)
            rhs_difference = nn.T@x[:len(nn)] + j.T@((t+d)/2) + k.T@((t-d)/2) + m.T@(r/2) - source
            local_terms = np.column_stack(free)
            couplings = np.linalg.lstsq(local_terms,rhs_difference,rcond=None)[0]
            res["fitted_free_couplings"] = dict(zip(NAMES, map(float,couplings)))
            res["unprojected_equality_error"] = float(np.max(abs(local_terms@couplings-rhs_difference)))
        # Re-evaluate the capped support function on all full blocks. This
        # numerical corroboration is separate from the exact B3 certificate.
        sdot = na@y
        a,bp,c = (pa@y).T
        tail = ~np.isfinite(cp)
        center,delta = (a+bp)/2, np.hypot(a-bp,c)/2
        finite = ~tail
        penalty = np.maximum(0,-sdot)@caps[:len(nn)]
        penalty += (np.maximum(0,-(center-delta)[finite])
                   +np.maximum(0,-(center+delta)[finite]))@caps[len(nn):][finite]
        res.update(metadata or {}, capped_dual_deficit=float(-b@y-penalty),
                   min_tail_dual_eigenvalue=float(np.min((center-delta)[tail])))
        results[name] = res
        print(grid.refinement,name,res["status"],res["phase1"],
              res["capped_dual_deficit"],flush=True)
        return res

    corrections = moments(system,LAM,SPECTRA["SM"],E,64)
    matched = pole + sum(corrections.values())
    dressed = []
    for name in NAMES:
        shift = project_mhv(system,lambda s,t: basis_polynomial(name,s,t)*soft_dressing(s,t,LAM,E),64)
        dressed.append(columns[name]+shift)
    check("universal_soft_Einstein_EFT_dressing",matched,dressed,
          {"free_Wilson_coordinates":list(NAMES),"finite_hard_interference_included":False})

    vs0, vs2 = 2*float(zeta(3)), float(zeta(5))
    het2 = vs2 + (1+float(zeta(3)))/3
    gs = .1
    inputs = {
        "heterotic_Z12_visible_and_hidden_E8": (vs0+1, het2, 0.),
        "type_I_torus_generic_Wilson_lines": (vs0, vs2, 0.),
        "type_IIB_torus_massless_N8": (vs0, vs2, 2*np.pi**2*gs**2/3),
    }
    for name,(g0,g2,dg0) in inputs.items():
        loop = moments(system,LAM,SCENARIOS[name],E,64)
        b = pole + (g0+dg0)*columns["g0"] + g2*columns["g2"]
        check(name,b+sum(loop.values()),metadata={"g0":g0+dg0,"g2":g2,"a3":0.,
              "analytic_10D_genus_one_delta_g0":dg0 if name.startswith("type_IIB") else None,
              "g_string_for_10D_term":gs if name.startswith("type_IIB") else None,
              "unknown_4D_finite_thresholds":True,
              "spectrum":SCENARIOS[name].__dict__})

    # A manufactured feasible point uses both diagonal channels and nonzero
    # coherence. It checks assembly, including the mixed moment and cap cone.
    x = np.zeros(len(nn)+3*len(psd))
    x[:len(nn)] = np.ldexp(caps[:len(nn)],-5)
    finite = np.isfinite(caps[len(nn):])
    t = np.where(finite, np.minimum(caps[len(nn):],1.)/32.,1./8192)
    a, d, c = x[len(nn):].reshape(3,-1)
    a[:] = 2*t
    d[:] = t/2
    c[:] = t/4
    p, u, r = psd.transpose(1,0,2)
    manufactured = nn.T@x[:len(nn)]+(p+u).T@(a/2)+(p-u).T@(d/2)+r.T@(c/2)
    res = check("manufactured_joint_positive_control",manufactured)
    res.update(constructed_mixed_norm=float(np.linalg.norm(manufactured[3*(grid.r+1):4*(grid.r+1)])))
    return dict(grid=grid.refinement,counts=counts,results=results)


def precision():
    """Re-evaluate B3's unsmeared reference integrals with 50-digit arithmetic."""
    mp.mp.dps = 50
    p = mp.mpf('.01')
    q0 = p*p
    lam = mp.mpf(repr(LAM))
    ends = tuple(map(mp.mpf, ('0','.005','.03','.12','.5','1.4','2.5','3.0'))) + (mp.pi,)
    results = {}
    for qstr in (".0001",".0004",".01",".25",".90"):
        q = mp.mpf(qstr)
        def integrand(theta,s0,kernel):
            contour = (1-s0/2)*mp.exp(1j*theta)
            s = s0/2+contour
            t,u = -s0,s0-s
            ls,lt,lu = [mp.log(-v/q0) for v in (s,t,u)]
            soft = (lam/mp.pi)*(s*lt*lu+t*ls*lu+u*ls*lt)/(s*t*u)
            return mp.re(contour*soft*kernel(s)/mp.pi)
        functions = [("direct", q,lambda s:1/s),
                     ("reference_subtraction", q0,lambda s:1/(s*(s-q)))]
        if qstr == ".0001":
            functions += [("cf5",q0,lambda s:1/s**3)]
        results[qstr] = {}
        for name,s0,kernel in functions:
            value = mp.quad(lambda theta:integrand(theta,s0,kernel),ends)
            s,w = arc_coordinates(float(s0),80)
            f = stripped_mhv_parts(s,-float(s0),LAM,E,SPECTRA["SM"])[0]
            raw = float(np.real(np.sum(w*f*np.array([complex(kernel(complex(v))) for v in s]))))
            results[qstr][name] = dict(precision_50_digits=mp.nstr(value,50),binary64=raw,
                                      difference=float(abs(value-raw)))
    return results


def exact_spectrum_margins(grid, y):
    """Reuse the binary64/multiprecision binding on the conditional spectra."""
    system = setup(grid)
    n = grid.r+1
    indices = np.r_[np.arange(2*n,3*n),4*n,4*n+1]
    uv = data(grid)[:-1]
    out = {}
    for name,spectrum in SCENARIOS.items():
        rhs = {k:v[indices] for k,v in moments(system,LAM,spectrum,E,64).items()}
        out[name] = audit((*uv, rhs),y)["margin"]
    return out


def main():
    y = fit(data(Grid(4)))
    reference = audit(data(Grid(4)),y)["margin"]
    quad = {}
    for n in (36,56):
        finer = data(Grid(4,quadrature=n),order=88)
        quad[str(n)] = audit(finer,fit(finer))["margin"]
    refined = [scenarios(Grid(f)) for f in (1,4,8)]
    for row in refined:
        row["exact_spectrum_margins"] = exact_spectrum_margins(Grid(row["grid"]),y)
    payload = dict(refined=refined, reference_margin=reference,
                   refined_integration_margins=quad, mp_spot_checks=precision())
    (HERE/"supplement_results.json").write_text(json.dumps(payload,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
