"""Reintegrate in physical e-fold log densities using equality-point bath inputs."""
from itertools import product
from math import exp, expm1, hypot, log, pi, sqrt, tanh

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import beta, kv, roots_jacobi

from kinetic_audit import thermodynamics

CHANNELS = ("G_12", "G_pre", "G_LD_coherent", "G_LD_broken", "G_bulk", "G_22")


def bose(mass_over_temp):
    def kernel(e):
        w = exp(-e)
        return sqrt((e-mass_over_temp)*(e+mass_over_temp))/e*w/(-expm1(-e))**2
    return quad(kernel, mass_over_temp, mass_over_temp+78, epsabs=1e-30, epsrel=3e-10)[0]


def quadrature():
    grid = np.linspace(log(0.02), log(120), 900)
    coeffs = CubicSpline(grid, [log(bose(exp(x))) for x in grid])
    def lookup(a):
        return np.exp(coeffs(np.log(a)))
    qs, qw = roots_jacobi(40, 0.5, 0)
    x = (1+qs)/2
    w = qw*np.sqrt((1+x)*(1+x*x))
    w /= w.sum()
    errs = []
    for c, a in ((0.42, 0.5), (0.42, 2), (0.42, 10), (0.35, 5)):
        exact = quad(lambda z: z*z*bose(hypot(c, a*z))*sqrt(1-z**4), 0, 1,
                     epsabs=1e-12, epsrel=1e-10)[0]/(beta(0.25, 1.5)/4)
        errs.append(abs((w @ (x*x*lookup(np.hypot(c, a*x))))/exact-1))
    sample = np.geomspace(0.03, 25, 80)*1.001
    return lookup, x, w, {
        "max_bose_rel_error": float(max(abs(lookup(a)/bose(a)-1) for a in sample)),
        "max_oscillation_rel_error": float(max(errs)),
    }


def evaluate(ev, gate):
    rge, p = ev["rge"], ev["parameters"]
    mp = gate["MP_GeV"]
    ls, ms = p["lambda_S"], p["M_S"]
    cubic, mixed = p["mu_3"], p["mu_HS"]
    portal = sqrt(4*ls*p["delta_lambda_H_reference"])
    vac = (-0.5*cubic-sqrt(0.25*cubic**2+8*ls*ms**2))/(4*ls)
    m0 = ls*vac*vac+cubic*vac/2
    therm = ls/4+portal/6
    tc = sqrt(m0/therm)
    freq = 2**0.5*pi/beta(0.25, 0.5)
    initial = ls*(mp/p["xi_S"])**4/4
    lookup, x, weights, qcheck = quadrature()
    source = ev["cosmology"]["reheating"]
    bath = [(rge[k], dim, stat) for k, dim, stat in (
        ("M_S", 1, 1), ("M_PQ_radial", 1, 1), ("M_Phi1", 4, 1),
        ("M_Phi2", 4, 1), ("M_D", 24, -1), ("M_Q", 48, -1),
    )]
    def solve(ref, name, norm=1, phase="sqrt", stat="bose", method="Radau"):
        temp0 = ref["T_reh_GeV"]
        dof = ref["gstar_rho_at_Treh"]
        c_h = ref["m_H_thermal_at_Treh_GeV"]/temp0
        cg = ref["m_H_gauge_only_at_Treh_GeV"]/temp0
        gam = ref["gamma_H_thermal_at_Treh_GeV"]/temp0
        g2 = rge["phi1_state"]["g2"]*(temp0/p["M_Phi1"])**(-0.005)
        yt_sq = max(0.02, (gam / {"double_gamma_H": 2, "half_gamma_H": 0.5}.get(name, 1) - cg*cg/pi*log(1/g2))*32*pi/3)
        sq = sqrt(portal/2)
        alpha = g2*g2/(4*pi)
        scatter = portal**2/(64*pi**3)
        bose_to_mb = 1.0 if stat == "bose" else c_h*c_h*kv(2, c_h)/quad(
            lambda z: z*z/expm1(hypot(z, c_h)), 0, 76, epsabs=1e-12)[0]
        def state(y, coherent, *, detailed=False):
            s, r = initial*np.exp(np.clip(y, -730, 200))
            temp = float((30*r/(pi*pi*dof))**0.25)
            m_h, width = c_h*temp, gam*temp
            h = sqrt((s+r)/3)/mp
            mass_sq = therm*temp**2-m0
            if mass_sq >= 0:
                amplitude2 = 4*s/(sqrt(mass_sq**2+4*ls*s)+mass_sq)
                amp = sqrt(amplitude2)
                eos = ls*amplitude2**2/(12*s)
                om = hypot(sqrt(mass_sq), freq*sqrt(ls)*amp)
                mix = mb = trilinear = 0
            else:
                barrier = mass_sq**2/(4*ls)
                mix = (1-tanh((s/barrier-1)/0.05))/2
                mb = sqrt(-2*mass_sq)
                amp4 = sqrt((-mass_sq+sqrt(mass_sq**2+4*ls*max(0, s-barrier)))/ls)
                amp = (1-mix)*amp4 + mix*sqrt(2*s)/mb
                eos = (1-mix)/3
                om = (1-mix)*freq*sqrt(ls)*amp4+mix*mb
                trilinear = mix*portal*sqrt(-mass_sq/ls)
            if mb > 2*m_h and mix > 1e-6:
                z = mb/(2*temp)
                g12 = mix*trilinear**2*sqrt(1-(2*m_h/mb)**2)/(8*pi*mb)*(1+2/expm1(min(700, z)))
            else:
                g12 = 0
            broken = (mix * trilinear**2/(pi*pi)*(-expm1(-mb/temp))/(mb/temp)
                      *lookup(c_h)*width/(mb*mb+4*width*width)) if mix > 1e-6 else 0
            pre = coherent_ld = bulk = 0
            if coherent and 1-mix > 1e-6:
                effective = om*max(1, sq*amp/temp)
                spec = effective if name == "detailed_balance_omega_eff" else om
                prefactor = 0.5 if name == "half_coherent_prefactor" else 1
                modal_a = np.hypot(c_h, sq*amp*x/temp)
                integrals = np.zeros_like(modal_a)
                supported = modal_a <= 120
                integrals[supported] = lookup(modal_a[supported])
                avg = (portal*amp)**2*(weights @ (x*x*integrals))
                coherent_ld = (prefactor*(1-mix)*(1+eos)*avg/pi**2
                               *(-expm1(-spec/temp))/(spec/temp)*width/(effective**2+4*width**2))
                if sq*amp > temp:
                    bulk = (1-mix)*(alpha/(4*pi))**2/log(1/alpha)*temp**3/amp**2
                if name != "perturbative_coherent_only":
                    k2 = sq*sqrt(2*s)
                    pre = ((1-mix)*om/pi*0.5*k2**1.5/pi**3*exp(-pi*m_h*m_h/k2)
                           *min(sq*amp, sqrt(8*pi*k2/(3*yt_sq)))/s)
            available = max(0, 1-(m_h/om)**2)
            f = 1 if phase == "none" else sqrt(available) if phase == "sqrt" else available
            g22 = norm*scatter*temp*f*bose_to_mb
            rates = [g12, pre, coherent_ld, broken, bulk, g22]
            if detailed:
                return {"T_reh_GeV":temp,"z_reheat":p["M_Phi1"]/temp,
                        "rho_S_eq_GeV4":float(s),"rho_R_eq_GeV4":float(r),"H_eq_GeV":h,
                        "gstar_rho_at_Treh":dof,"gstar_s_at_Treh":ref["gstar_s_at_Treh"],
                        "S0_at_Treh_GeV":amp,"omega_S_at_Treh_GeV":om,"w_S_at_Treh":eos,
                        "m_H_thermal_at_Treh_GeV":m_h,"m_H_gauge_only_at_Treh_GeV":cg*temp,
                        "gamma_H_thermal_at_Treh_GeV":width,"two_mH_over_MS_at_Treh":2*m_h/ms,
                        "on_shell_1to2_blocked_at_Treh":bool(2*m_h>=ms),"Gamma_total_eq_GeV":float(sum(rates)),
                        **{f"{key}_eq_GeV":float(value) for key,value in zip(CHANNELS,rates,strict=True)}}
            return temp, h, eos, rates, m_h/om

        def equality(n, y):
            return y[0]-y[1]
        equality.terminal = True
        equality.direction = -1
        cutoff = {"coherent_cutoff_N2": 2, "coherent_cutoff_N4": 4,
                  "incoherent_fragmented": 0}.get(name, 32)
        segments = [(0, cutoff, True), (cutoff, 32, False)]
        def broken_switch(n, y):
            s, r = initial*np.exp(y)
            temp = (30*r/(pi*pi*dof))**0.25
            mneg = m0-therm*temp*temp
            return log(s)-log(mneg*mneg/(4*ls)) if mneg > 0 else 1000.0
        broken_switch.direction = -1
        switch = None
        y0 = [0, log(1e-12)]
        peak = initial*exp(y0[1])
        for a, b, flag in segments:
            if a == b:
                continue
            def deriv(n, y):
                _, h, w, rates, _ = state(y, flag)
                decay = sum(rates)/h
                return [-3*(1+w)-decay, -4+decay*exp(min(y[0]-y[1], 650))]
            def peak_event(n,y):
                return deriv(n,y)[1]
            peak_event.direction = -1
            sol = solve_ivp(deriv, (a, b), y0, method=method, events=(equality, broken_switch, peak_event),
                            rtol=3e-9, atol=1e-10, max_step=0.14)
            if not sol.success:
                raise RuntimeError(sol.message)
            y0 = sol.y[:, -1]
            peak_log = max([float(sol.y[1].max()),*(float(y[1]) for y in sol.y_events[2])])
            peak = max(peak,initial*exp(peak_log))
            if switch is None and sol.y_events[1].size:
                switch = state(sol.y_events[1][0], flag)[0]
            if sol.t_events[0].size:
                t, h, _, rates, mass_ratio = state(y0, flag)
                fields = state(y0,flag,detailed=True)
                fields.update(T_max_GeV=(30*peak/(pi*pi*dof))**0.25,N_eq_efolds=float(sol.t[-1]))
                return {"T_GeV": t, "N": float(sol.t[-1]), "H_GeV": h, "m_H_over_omega": mass_ratio,
                        "channels_GeV": dict(zip(CHANNELS, map(float, rates), strict=True)),
                        "broken_switch_GeV": switch,"reducer_fields":fields}
        raise RuntimeError(f"No equality for {name}")

    results = {name: solve(ref, name) for name, ref in source["regimes"].items()}
    frag_name = "incoherent_fragmented"
    ref = source["regimes"][frag_name]
    sgrid = [(n, phase, stat, solve(ref, frag_name, n, phase, stat)["T_GeV"])
             for n, phase, stat in product((0.25, 0.5, 1, 2), ("none", "sqrt", "linear"), ("bose", "MB"))]
    no22 = solve(ref, frag_name, 0)["T_GeV"]

    def wall_state(temp):
        m = -m0+therm*temp*temp
        tilt = (cubic+4*mixed)*temp**2/24
        roots = np.sort(np.roots([ls, cubic/2, m, tilt]).real)
        lower, upper = roots[0], roots[-1]
        bias = abs((upper-lower)*(ls/4*(upper+lower)*(upper*upper+lower*lower)
                                +cubic/6*(upper**2+upper*lower+lower**2)+m/2*(upper+lower)+tilt))
        tension = (2*sqrt(2)/3)*sqrt(ls)*(-m/ls)**1.5
        return bias, tension

    def wall(with_thresholds):
        def hubble(t):
            g = thermodynamics(t, bath)[0] if with_thresholds else 107.75
            return sqrt(pi*pi*g/90)*t*t/mp
        def balance(t):
            bias, sigma = wall_state(t)
            return bias-2*2*0.8*sigma*hubble(t)
        tann = brentq(balance, 1e6, 1e9)
        tdom = brentq(lambda t: hubble(t)-2*0.8*wall_state(0)[1]/(3*mp*mp), 1e3, 1e7)
        return {"T_ann": tann, "T_dom": tdom, "T_ann_over_T_dom": tann/tdom}

    return {"quadrature": qcheck, "regimes": results, "stress_grid": sgrid, "no_2to2": no22,
            "T_c": tc, "wall": {"convention": wall(False), "physical_gstar": wall(True)},
            "formation_GeV": {"coherent": tc, "fragmented": results[frag_name]["broken_switch_GeV"]},
            "scope": "equality-point bath input and independently integrated hard-width two-fluid model"}
