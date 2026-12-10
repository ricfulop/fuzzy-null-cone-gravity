"""Independent Einstein-frame h=0 valley control with frozen pivot couplings.

The h-reflection symmetry makes the turn vanish on this trajectory. The
adiabatic and entropy modes are integrated independently in canonical units.
"""
import json
from math import exp, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import sympy as sp

MP = 2.43536e18


def curvature(xh, xs):
    h,s = sp.symbols("h s", real=True)
    q = 1 + xh*h*h + xs*s*s
    x = [h,s]
    f = [xh*h,xs*s]
    metric = sp.eye(2)/q + 6*sp.Matrix(f)*sp.Matrix(f).T/q**2
    inv = q*(sp.eye(2) - 6*sp.Matrix(f)*sp.Matrix(f).T/(q + 6*sum(v*v for v in f)))

    def connection(a,b,c):
        return sum(inv[a,j]*(sp.diff(metric[j,c],x[b]) + sp.diff(metric[j,b],x[c])
                   - sp.diff(metric[b,c],x[j])) for j in range(2))/2

    shh = connection(1,0,0)
    ssh = connection(1,1,0)
    term = sp.diff(shh,s).subs(h,0) - sp.diff(ssh,h).subs(h,0)
    for j in range(2):
        term += (connection(1,1,j)*connection(j,0,0)
                 - connection(1,0,j)*connection(j,1,0)).subs(h,0)
    return sp.lambdify(s, 2*term*(1+xs*s*s), "math")


def run(card, evidence):
    source = evidence["cosmology"]["inflation"]
    _lh,lhs,ls = source["pivot"]["lambdas_star"]
    p = card["canonical_parameters"]
    xh,xs = p["xi_H"],p["xi_S"]
    c = source["mu_3_at_pivot_GeV"]/MP
    d = source["mu_HS_at_pivot_GeV"]/MP
    t = source["tadpole_at_pivot_GeV3"]/MP**3
    sm = source["mS2_at_pivot_GeV2"]/MP**2
    hm = source["mH2_at_pivot_GeV2"]/MP**2
    ricci = curvature(xh,xs)

    def geometry(s):
        omega = 1 + xs*s*s
        domega = 2*xs*s
        g = 1/omega + 6*xs**2*s*s/omega**2
        dg = (-domega/omega**2 + 12*xs**2*s/omega**2
              - 12*xs**2*s*s*domega/omega**3)
        return omega,domega,g,dg

    def potential(s, omega, domega):
        jordan = ls*s**4/4 + c*s**3/6 + sm*s*s/2 + t*s
        gradient = ls*s**3 + c*s*s/2 + sm*s + t
        u = jordan/omega**2
        return u, gradient/omega**2 - 2*u*domega/omega

    def background(e_folds, state):
        s, speed = state
        omega,domega,g,dg = geometry(s)
        u,du = potential(s,omega,domega)
        epsilon = g*speed*speed/2
        return [speed, -(3-epsilon)*(speed+du/(u*g)) - dg/(2*g)*speed**2]

    def end(e_folds, state):
        s, speed = state
        return geometry(s)[2]*speed*speed/2 - 1

    end.terminal = True
    end.direction = 1
    start_s = 1.95
    omega,domega,g,dg = geometry(start_s)
    u,du = potential(start_s,omega,domega)
    bg = solve_ivp(background, (0,150), [start_s, -du/(u*g)], events=end,
                   method="DOP853", dense_output=True, rtol=1e-11, atol=1e-13)
    if not bg.success or len(bg.t_events[0]) != 1:
        raise RuntimeError("Inflation endpoint unbracketed")
    endpoint = bg.t_events[0][0]
    pivot_time = endpoint - 55

    def local(time):
        s,speed = bg.sol(time)
        omega,domega,g,dg = geometry(s)
        u,du = potential(s,omega,domega)
        eps = g*speed*speed/2
        h2 = u/(3-eps)
        gamma = (6*xh+1)*xs*s/(g*omega**2)
        transverse = (lhs*s*s/2+d*s+hm)/omega**2 - 4*xh*u/omega
        entropy_mass = omega*(transverse-gamma*du)/h2 + eps*ricci(s)
        return s,eps,h2,entropy_mass

    h0 = sqrt(local(pivot_time)[2])
    samples = np.linspace(pivot_time-10,pivot_time+12,4000)
    values = np.array([local(n)[1:] for n in samples])
    logeps = CubicSpline(samples,np.log(values[:,0]))
    logh = CubicSpline(samples,0.5*np.log(values[:,1]))
    mass = CubicSpline(samples,values[:,2])

    def modes(k_relative, start_x):
        k = h0*k_relative

        def scale(n):
            return k*exp(pivot_time-n)

        def horizon(n):
            return scale(n)*exp(-float(logh(n)))

        n0 = brentq(lambda n:horizon(n)-start_x, samples[0],pivot_time+1)
        nf = pivot_time+9

        def rhs(n,v):
            x = horizon(n)
            eps = exp(float(logeps(n)))
            pump = 1+0.5*float(logeps(n,1))
            omegas = np.array([x*x-(0.5*float(logeps(n,2))+pump*pump+(1-eps)*pump),
                               x*x-(2-eps), x*x-(2-eps)+float(mass(n))])
            return np.hstack((v[3:],-(1-eps)*v[3:]-omegas*v[:3]))

        freq = sqrt(start_x**2+float(mass(n0))-(2-exp(float(logeps(n0)))))
        amplitudes = np.array([1,1,sqrt(start_x/freq)])
        velocities = -1j*np.array([start_x,start_x,freq])*amplitudes
        result = solve_ivp(rhs,(n0,nf),np.hstack((amplitudes,velocities)),
                           method="DOP853",rtol=2e-9,atol=1e-12)
        if not result.success:
            raise RuntimeError(result.message)
        scalar,tensor,entropy = abs(result.y[:3,-1])**2
        normalization = scale(nf)**2/(8*pi*pi*exp(float(logeps(nf))))
        return float(scalar*normalization), float(tensor*normalization*16*exp(float(logeps(nf)))), float(entropy*normalization)

    runs = {}
    for start_x in (120,240):
        dlogk = 0.025
        lo, central, hi = [modes(exp(n),start_x) for n in (-dlogk,0,dlogk)]
        runs[str(start_x)] = {"A_s":central[0],"n_s":1+log(hi[0]/lo[0])/(2*dlogk),
                              "r":central[1]/central[0],"beta_iso_at_Npivot_plus9":
                              central[2]/(central[0]+central[2])}
    field,eps,h2,isomass = local(pivot_time)
    return {"control":"zero-turn valley with fixed pivot couplings",
            "end_e_folds":endpoint,"pivot_s_MP":float(field),"pivot_eps":float(eps),
            "pivot_H_GeV":float(sqrt(h2)*MP),"isocurvature_mass_over_H2":float(isomass),
            "mode_results_by_initial_k_over_aH":runs}


if __name__ == "__main__":
    source_results = Path(sys.argv[1]) / "exploratory/wave51_unified_desert_cosmo_r2/results"
    def load(name):
        return json.loads((source_results / name).read_text())
    print(json.dumps(run(load("toe_parameter_card.json"),load("evidence.json")),indent=2,sort_keys=True))
