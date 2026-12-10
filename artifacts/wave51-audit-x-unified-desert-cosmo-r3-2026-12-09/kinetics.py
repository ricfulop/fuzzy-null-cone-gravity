"""Independent massive-bath quadrature and fixed-phase abundance integration."""
import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import kv, kve, zeta

PI = math.pi
MP = 2.43536e18


def bath(temperature, spectrum):
    rho = 107.75
    entropy = 107.75
    for mass, degrees, fermi in spectrum:
        z = mass/temperature

        def moment(x, pressure):
            e = math.hypot(x, z)
            decay = math.exp(-e)
            occ = decay/(1+decay) if fermi else decay/(-math.expm1(-e))
            return occ*x*x*(x*x/(3*e) if pressure else e)

        energy = degrees*quad(moment, 0, np.inf, args=(False,), epsabs=1e-11)[0]/(2*PI**2)
        pressure = degrees*quad(moment, 0, np.inf, args=(True,), epsabs=1e-11)[0]/(2*PI**2)
        rho += 30*energy/PI**2
        entropy += 45*(energy+pressure)/(2*PI**2)
    return rho, entropy


def gauge_table(g2, gy, nodes=128):
    # Independent direct angular quadrature of the reduced Born cross section.
    a, wa = np.polynomial.legendre.leggauss(nodes)
    radial, rw = np.polynomial.legendre.leggauss(nodes)
    v = 1.75*(1+radial)
    zz = np.geomspace(.005, 60., 500)
    r = 2+v[None, :]**2/zz[:, None]
    b2 = (1.-4./r**2)[:, :, None]
    denominator = 1.-b2*a*a
    delta = 1.-b2
    scalar_qed = 1.-2*delta/denominator+2*delta**2/denominator**2
    base = 3/16*g2**4*(1+2*b2*a*a)+gy**4/16+3*g2*g2*gy*gy/8
    vv = np.sqrt(b2[:, :, 0])/(2*PI)*((scalar_qed*base) @ wa)
    ff = b2[:, :, 0]**1.5*(.75*g2**4*24.5+.5*gy**4*12.25)/(12*PI)
    arg = zz[:, None]*r
    kernel = 4*v/zz[:, None]*r*r*kve(1, arg)*np.exp(-arg)
    reaction = (kernel*(vv+ff)) @ (1.75*rw)/(64*PI**4*zz)
    return np.log(zz), np.log(reaction)


def solve(evidence):
    k = evidence["kinetics"]
    p = evidence["parameters"]
    r = evidence["rge"]
    m1, m2 = p["M_Phi1"], p["M_Phi2"]
    t0 = k["T_reh_GeV"]
    spec = [(p["M_S"], 1, False), (r["M_PQ_radial"], 1, False),
            (m1, 4, False), (m2, 4, False), (r["M_D"], 24, True), (r["M_Q"], 48, True)]
    rho, g = bath(t0, spec)
    phi = k["phi1_state"]
    yn, yu = phi["y_nu1"], phi["y_u1"]
    weight = yn**2+3*yu**2
    branching = yn**2/weight
    phase = k["canonical_sin_delta"]
    eps = 3/(8*PI)*yn*yu*p["y_nu_Phi"][1]*p["y_u_Phi"][1]*phase/weight/(m2*m2/(m1*m1)-1)
    table_z, table_gamma = gauge_table(phi["g2"], phi["gY"])

    def reaction(z):
        return math.exp(float(np.interp(math.log(z), table_z, table_gamma)))

    def hw(mass, degrees):
        return math.sqrt(PI**2*degrees/90)*mass**2/MP

    def relax(mass, temp, degrees):
        z = mass/temp
        neq = 2*mass*mass*temp*kv(2, z)/PI**2
        return 4*mass**4*reaction(z)/(neq*hw(temp, degrees))

    zz = m1/t0
    y0 = 45/(2*PI**4*g)
    eta_per_y = 28/79*PI**4*3.9091/(45*zeta(3))
    h0 = hw(m1, g)
    results = {}
    for gens in (1, 3):
        for init in ("equilibrium", "empty"):
            def rhs(z, abundance):
                n, asym, nu = abundance
                eq = 2*z*z*kv(2, z)
                decay = m1*weight/(16*PI*h0)*z*kve(1,z)/kve(2,z)
                conv = PI**2*m1*z**4/h0
                scatter = conv*15*(yn*yu)**2/(PI**5*z**4*(z**4+15*64/9))
                deviation = decay*(n-eq)
                inverse = branching*decay*eq/2+scatter
                return [-deviation - 2*reaction(z)*conv*((n/eq)**2-1),
                        eps*1e6*deviation-1.5*inverse*asym,
                        branching*deviation+2*inverse*(1-nu/(2*gens))]

            for solver in ("Radau", "BDF"):
                result = solve_ivp(rhs, (zz, 35.),
                                   [2*zz*zz*kv(2,zz) if init=="equilibrium" else 0., 0., 0.],
                                   method=solver, atol=1e-13, rtol=8e-10)
                if not result.success:
                    raise ValueError(result.message)
                results[f"{gens}_{init}_{solver}"] = {
                    "eta_B": float(result.y[1,-1]*1e-6*y0*eta_per_y),
                    "Delta_N_eff": float(result.y[2,-1]/2*(10.75/g)**(4/3))}
    return {"solutions": results, "sin_delta": phase, "gstar_s": g, "gstar_rho": rho,
            "gstar_s_reference": bath(1.48356811526e11, spec)[1],
            "relax_Phi1_at_reheat": relax(m1,t0,g),
            "relax_Phi2_at_reheat": relax(m2,t0,g),
            "relax_Phi1_at_mass": relax(m1,m1,bath(m1,spec)[1]),
            "Delta_N_eff_3_full": 3*(10.75/g)**(4/3)}
