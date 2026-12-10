"""Independent ideal-gas/Boltzmann calculation and a vacuum RIS-subtracted control."""
from math import exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import kv, kve, zeta

LIGHT = 107.75
MP = 2.43536e18
GL, WT = np.polynomial.legendre.leggauss(96)
ANG, AW = np.polynomial.legendre.leggauss(32)
THERM_X, THERM_W = 40*(GL+1), 40*WT
COSINE = (1+ANG)/2


def thermodynamics(temp, bath):
    x = THERM_X
    gr = gs = LIGHT
    dgs = 0
    for m, n, stat in bath:
        energy = np.hypot(x, m/temp)
        weight = np.exp(-energy)
        occupation = weight/(1-stat*weight)
        measure = THERM_W*x*x/(2*pi*pi)
        rho = measure @ (energy*occupation)
        pressure = measure @ (x*x*occupation/(3*energy))
        heat = measure @ (energy**2*occupation/(1-stat*weight))
        gr += n*30/pi**2*rho
        gs += n*45/(2*pi*pi)*(rho+pressure)
        dgs += n*45/(2*pi*pi)*(heat-3*(rho+pressure))
    return gr, gs, dgs


def gauge_density(z, state, d_mass, q_mass):
    m1, m2 = state["m1"], state["m2"]
    g2, gy = state["g2"], state["gY"]
    g, y = g2**2, gy**2

    def cross(u):
        s = (m1*u/z)**2
        beta2 = max(0.0, 1-(2*z/u)**2)
        beta = sqrt(beta2)
        b = 1-beta2
        den = 1-beta2*GL**2
        kernel = 1+2*(b/den)*(b/den-1)
        if b < 0.5:
            l = 2*np.arctanh(beta) if beta < 1 else 0
            i0 = 2-2*b*l/beta+2*b*(1+b*l/(2*beta))
            i2 = 2/3+(6*b-b*l*(2+b)/beta)/beta2
        else:
            i0, i2 = WT @ kernel, WT @ (GL**2*kernel)
        vec = (3*g*g/16 + y*y/16 + 3*g*y/8)*i0 + 3*g*g/8*beta2*i2
        n, ys = 12.5, 10.25
        for mass, nb, yy in ((d_mass, 0, 4/3), (q_mass, 12, 2/3), (m2, 0.5, 0.25)):
            r = 4*mass**2/s
            if r < 1:
                weight = sqrt(1-r)*(1+r/2) if mass != m2 else (1-r)**1.5
                n += weight*nb
                ys += weight*yy
        return beta*vec/(2*pi) + beta**3*(0.75*g*g*n+0.5*y*y*ys)/(12*pi)

    start = 2*z
    breaks = [0, min(0.02*start, 0.1), 1, 7, 24, 78]
    breaks += [2*z*(m/m1-1) for m in (d_mass, q_mass, m2) if 0 < 2*z*(m/m1-1) < 78]
    breaks.sort()
    def integrand(v):
        u = start+v
        return u*u*cross(u)*kve(1, u)*exp(-v)
    total = sum(quad(integrand, lo, hi, epsabs=1e-16, epsrel=2e-8)[0]
                for lo, hi in zip(breaks[:-1], breaks[1:], strict=True))
    return total/(32*pi**4*z**4)


def rates_offshell(z, width_ratio):
    """Return s-channel and crossed-channel rates relative to one contact s channel.

    The s-channel pole term is on-shell inverse decay times branching ratio.
    Subtract it with the same finite total width used in the propagator.
    """
    a = width_ratio
    # Subtract the value at the pole symmetrically and add the exact arctangent integral.
    def f(v):
        return v**2.5*kv(1, z*sqrt(v)) if v > 0 else 0.0

    vmax = max(4, (80/z)**2)
    near = quad(lambda x: (f(1+x)+f(1-x)-2*f(1))/(x*x+a*a),
                0, 0.5, epsabs=1e-22, epsrel=2e-8, points=[a, 10*a])[0]
    residual_constant = -2*np.arctan(2*a)*f(1)/a
    tail = sum(quad(lambda v: f(v)/((v-1)**2+a*a), lo, hi,
                    epsabs=1e-22, epsrel=2e-8)[0]
               for lo, hi in ((0, 0.5), (1.5, min(4, vmax)), (min(4, vmax), vmax)))
    s_factor = z**7/768*(near+residual_constant+tail)
    u = THERM_X
    ratio = ((u/z)**2)[:, None]*COSINE
    angular = (3/2)*(1/(1+ratio)**2) @ (AW*COSINE**2)
    t_factor = float(THERM_W @ (u**6*kv(1, u)*angular))/384
    return float(s_factor), t_factor


def evaluate(evidence, gate, modes=None, frag_temperatures=()):
    rge, kinetic = evidence["rge"], evidence["kinetics"]
    state = rge["phi1_state"]
    m1, m2 = state["m1"], state["m2"]
    d, q = rge["M_D"], rge["M_Q"]
    n1, n2, u1, u2 = (state[k] for k in ("y_nu1", "y_nu2", "y_u1", "y_u2"))
    bath = [(rge[k], dim, stat) for k, dim, stat in (
        ("M_S", 1, 1), ("M_PQ_radial", 1, 1), ("M_Phi1", 4, 1),
        ("M_Phi2", 4, 1), ("M_D", 24, -1), ("M_Q", 48, -1),
    )]
    tt = np.linspace(log(1e5), log(1e14), 275)
    thermo = CubicSpline(tt, [thermodynamics(exp(t), bath) for t in tt])
    zz = np.linspace(log(1e-5), log(40), 200)
    annihilation = CubicSpline(zz, [log(gauge_density(exp(z), state, d, q)) for z in zz])
    rr = np.linspace(log(0.01), log(150), 243)
    a = (n2*n2+3*u2*u2)/(16*pi)
    collision = CubicSpline(rr, [rates_offshell(exp(z), a) for z in rr])
    width1 = (n1*n1+3*u1*u1)*m1/(16*pi)
    width2nu = n2*n2*m2/(16*pi)
    branching = n1*n1/(n1*n1+3*u1*u1)
    eps = 3*n1*n2*u1*u2/(8*pi*(n1*n1+3*u1*u1))*m1*m1/(m2*m2-m1*m1)
    norm_y = 45/(2*pi**4*LIGHT)
    conversion = (28/79)*pi**4*3.9091/(45*zeta(3))*norm_y*1e-6

    def contact(yn, yu, mass, temp, norm=15):
        return norm*(yn*yu)**2*temp**8/(pi**5*mass**4)

    def density2(temp, mode):
        z = m2/temp
        if mode == "R5_contact":
            return contact(n2, u2, m2, temp)/(1+320/(3*z**4))
        if z < 0.01:
            # UV contribution in radiation domination is irrelevant to late survival.
            # Integrate directly outside the interpolation range.
            s, t = rates_offshell(z, a)
        elif z > 150:
            s = t = 1.0
        else:
            s, t = collision(log(z))
        # 3 colours, 2 weak components, and 2 CP-conjugate initial states.
        # A single crossed channel has one third of the contact s-channel rate.
        return contact(n2, u2, m2, temp, 18)*(s + (2*t/3 if mode != "RIS_s_channel" else 0))

    def run_history(z0, eq, mode, method, n_gen=1):
        def rates(x):
            z = exp(x)
            temp = m1/z
            gr, gs, dgs = thermo(log(temp))
            j = 1+dgs/(3*gs)
            norm = j/sqrt(pi*pi*gr/90)*MP/(temp*temp)
            density_norm = norm/(2*pi*pi/45*gs*temp**3*norm_y)
            neq = 2*z*z*kv(2, z)*LIGHT/gs
            decay = norm*width1*kve(1, z)/kve(2, z)
            scatter1 = contact(n1, u1, m1, temp)/(1+320/(3*z**4))
            id2 = 4*m2*m2*temp*kv(1, m2/temp)/(2*pi*pi)*width2nu
            # The new density sums particle and antiparticle forward rates.
            # For L_L=-L_R, MB susceptibilities give (1/4 + 1/2) L_L/n_MB.
            # Retain the legacy coefficient in explicit convention controls.
            multiplier = 0.75 if mode == "RIS_crossed_CP_normalized" else 1.5
            if mode == "RIS_crossed_FD_susceptibility":
                multiplier = 0.75*12/(pi*pi)
            scatter2 = density2(temp, mode)
            wash = (0.75*(branching*decay*neq+density_norm*id2)
                    + density_norm*(1.5*scatter1+multiplier*scatter2))*gs/LIGHT
            cp = 1 if mode in {"RIS_crossed_CP_normalized", "RIS_crossed_FD_susceptibility"} else 2
            source = density_norm*(2*scatter1+cp*scatter2+id2)
            return neq, decay, density_norm*exp(float(annihilation(x))-2*z)*m1**4, wash, 2*n_gen*LIGHT/gs, source

        def rhs(x, y):
            neq, decay, gauge, washout, nu_eq, scattering = rates(x)
            asym = y[0]-neq
            return [-asym*(decay+2*gauge*(y[0]+neq)/neq**2),
                    eps/1e-6*decay*asym-washout*y[1],
                    branching*decay*(y[0]-neq*y[2]/nu_eq)+scattering*(1-y[2]/nu_eq)]

        x0 = log(z0)
        sol = solve_ivp(rhs, (x0, log(35)), [rates(x0)[0]*eq, 0, 0],
                        method=method, atol=[1e-12, 1e-11, 3e-10], rtol=2e-8,
                        first_step=1e-12 if eq == 0 else 1e-5, max_step=0.1)
        if not sol.success:
            raise RuntimeError(f"{mode} {method} z0={z0} eq={eq} last={exp(sol.t[-1])}: {sol.message}")
        number_proxy = sol.y[2, -1]/2*(10.75/LIGHT)**(4/3)
        return float(conversion*sol.y[1, -1]), float(number_proxy)

    def decouple(mode, n_gen):
        def objective(lt):
            temp = exp(lt)
            gr, _, _ = thermodynamics(temp, bath)
            t1 = contact(n1, u1, m1, temp)
            t2 = contact(n2, u2, m2, temp) if mode == "R5_contact" else density2(temp, mode)
            self_rate = sum(5*(yn*yn/m**2)**2*temp**8/pi**5 for yn, m in ((n1, m1), (n2, m2)))
            inv = sum((m/temp)**2*kv(1, m/temp)*yn**2*m/(16*pi)
                      for yn, m in ((n1, m1), (n2, m2)))
            # The computed Phi2 density includes both CP-conjugate populations.
            if mode in {"RIS_crossed_CP_normalized", "RIS_crossed_FD_susceptibility"}:
                t2 *= 0.5
            gamma = (t1+t2+self_rate)/(temp**3/pi**2) + inv
            hubble = sqrt(pi*pi*(gr+1.75*n_gen)/90)*temp**2/MP
            return gamma/hubble-1
        temp = exp(brentq(objective, log(1e5), log(m1)))
        gr, gs, _ = thermodynamics(temp, bath)
        return {"T_dec_GeV": temp, "g_rho": float(gr), "g_s": float(gs),
                "Delta_N_eff_FD": float(n_gen*(10.75/gs)**(4/3))}

    names = [f"{h}_{a}_Phi1" for h in ("coherent", "fragmented") for a in ("equilibrium", "empty")]
    output = {}
    if modes is None:
        modes = ("R5_contact", "RIS_s_channel", "RIS_and_crossed",
                 "RIS_crossed_CP_normalized", "RIS_crossed_FD_susceptibility")
    for mode in modes:
        histories = {}
        population = {}
        for name in names:
            ini = kinetic[name]
            z0, eq = ini["z_initial"], ini["initial_doublet_fraction"]
            history = {method: run_history(z0, eq, mode, method) for method in ("Radau", "LSODA")}
            histories[name] = {method: eta for method, (eta, _) in history.items()}
            population[name] = {method: val for method, (_, val) in history.items()}
        etas = [row["Radau"] for row in histories.values()]
        fit = 2*gate["eta_B"]/(min(etas)+max(etas))
        output[mode] = {"unit_phase_eta": histories, "sin_delta_fit": fit,
                        "one_gen_number_density_proxy": population,
                        "one_gen": decouple(mode, 1), "three_gen": decouple(mode, 3),
                        "physical_phase": 0 < fit <= 1}
        if frag_temperatures:
            comparisons = []
            for name in names[2:]:
                eq = kinetic[name]["initial_doublet_fraction"]
                base = histories[name]["Radau"]
                for temp in sorted(set(frag_temperatures)):
                    variant, _ = run_history(m1/temp,eq,mode,"Radau")
                    comparisons.append(abs(variant/base-1))
            output[mode]["fragmented_stress_eta_B_max_rel_shift"] = max(comparisons)
            z0 = kinetic["fragmented_equilibrium_Phi1"]["z_initial"]
            _, distributed = run_history(z0,1,mode,"Radau",n_gen=3)
            output[mode]["three_gen_distributed_proxy"] = distributed
            initial = {}
            for tag, label in (("coh",names[0]),("frag",names[2])):
                z = kinetic[label]["z_initial"]
                temp = m1/z
                gr,gs,_ = thermo(log(temp))
                equilibrium = 4*m1**2*temp*kv(2,z)/(2*pi*pi)
                gamma = 2*exp(float(annihilation(log(z)))-2*z)*m1**4/equilibrium
                radiation = sqrt(pi*pi*gr/90)*temp**2/MP
                initial[tag] = {"g_rho":float(gr),"g_s":float(gs),"gauge_over_H_rad":gamma/radiation,
                                "gauge_over_H_total":gamma/(sqrt(2)*radiation)}
            output[mode]["initial_bath"] = initial
    return output
