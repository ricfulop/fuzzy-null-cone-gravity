"""Two-fluid reheating audit using archived couplings and independent quadrature."""
import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.special import ellipj, ellipk

PI = math.pi
MP = 2.43536e18


def bose_mass_kernel(z):
    def integrand(x):
        e = math.hypot(x, z)
        decay = math.exp(-e)
        return (x / e) ** 2 * decay / (-math.expm1(-e)) ** 2
    return quad(integrand, 0, np.inf, epsabs=1e-12)[0]


def osc_floquet():
    """Linear Lamé self-resonance, with no portal backreaction or thermal mass."""
    period = 2 * ellipk(0.5)
    bands = []
    for k2 in np.linspace(1.5, math.sqrt(3), 65):
        def matrix(x, flat):
            cn = ellipj(x, 0.5)[1]
            return (np.array([[0., 1.], [-k2 - 3 * cn * cn, 0.]])
                    @ flat.reshape(2, 2)).ravel()
        solution = solve_ivp(matrix, (0, period), np.eye(2).ravel(), method="DOP853",
                             atol=1e-11, rtol=1e-10)
        monodromy = solution.y[:, -1].reshape(2, 2)
        growth = math.log(max(abs(np.linalg.eigvals(monodromy)))) / period
        bands.append((float(growth), float(k2)))
    growth, k2 = max(bands)
    return {"max_dimensionless_amplitude_exponent": growth, "kappa_squared": k2}


def audit_reheating(evidence):
    p = evidence["parameters"]
    ref = evidence["cosmology"]["reheating"]
    kine = evidence["kinetics"]
    ls, ms = p["lambda_S"], p["M_S"]
    lhs = math.sqrt(4 * ls * p["delta_lambda_H_reference"])
    v = (-p["mu_3"]/2 - math.hypot(p["mu_3"]/2, math.sqrt(8*ls)*ms)) / (4*ls)
    m02 = ls*v*v + 0.5*p["mu_3"]*v
    sigma = ls/4 + lhs/6
    c_h = ref["trajectory"][-1]["two_mH_over_MS"] * ms / (2*ref["T_reh_GeV"])
    gamma_h = ref["gamma_H_thermal_at_Treh_GeV"] / ref["T_reh_GeV"]
    omega_const = PI / (2 * ellipk(0.5))
    amplitude0 = MP/p["xi_S"]
    rho0 = 0.25 * ls * amplitude0**4
    rad = PI**2/30 * ref["gstar_rho_at_Treh"]
    vev_mass = math.sqrt(lhs/2)
    grid = np.geomspace(c_h, 40., 420)
    kernel = PchipInterpolator(grid, [bose_mass_kernel(float(z)) for z in grid])
    x, weights = np.polynomial.legendre.leggauss(32)
    u = (1 + x)/2
    weights *= np.sqrt(1-u**4)
    weights /= sum(weights)
    alpha2 = kine["phi1_state"]["g2"]**2/(4*PI)

    def state(n, y, width_factor, ld_factor, preheat, fragmented, spectral_energy,
              scattering):
        s, radiation = np.maximum(y, 1e-290)
        dens_s, dens_r = np.array([s, radiation])*rho0*math.exp(-4*n)
        t = (dens_r/rad)**0.25
        h = math.sqrt((dens_s + dens_r)/3)/MP
        mh = c_h*t
        width = gamma_h*width_factor*t
        m2 = sigma*t*t - m02
        if m2 >= 0:
            # Rationalized positive root avoids cancellation for a quadratic-dominated phase.
            a2 = 4*dens_s/(math.sqrt(m2*m2+4*ls*dens_s)+m2)
            pressure = ls*a2*a2/(12*dens_s)
            omega = math.sqrt(m2+omega_const**2*ls*a2)
            broken, vacm, trilinear = 0., 0., 0.
        else:
            barrier = m2*m2/(4*ls)
            broken = (1-math.tanh(20*(dens_s/barrier-1)))/2
            vacm = math.sqrt(-2*m2)
            trilinear = broken*lhs*math.sqrt(-m2/ls)
            above = math.sqrt((-m2 + math.sqrt(m2*m2+4*ls*max(0., dens_s-barrier)))/ls)
            a2 = ((1-broken)*above + broken*math.sqrt(2*dens_s)/vacm)**2
            pressure = (1-broken)/3
            omega = (1-broken)*omega_const*math.sqrt(ls)*above + broken*vacm
        amplitude = math.sqrt(a2)

        def bose_weight(m):
            ratio = np.clip(np.asarray(m)/t, c_h, 40.)
            return np.where(ratio < 40, kernel(ratio), 0.)

        two_body = 0.
        if vacm > 2*mh:
            bose = 1/math.tanh(vacm/(4*t))
            two_body = broken*trilinear**2/(8*PI*vacm) * math.sqrt(1-(2*mh/vacm)**2)*bose
        broken_ld = 0.
        if broken > 0 and vacm > 0:
            broken_ld = (broken*(trilinear/PI)**2 * (-math.expm1(-vacm/t))/(vacm/t)
                         * float(bose_weight(mh))*width/(vacm**2+4*width**2))
        quartic_ld, pre, bulk = 0., 0., 0.
        if not fragmented and broken < 1:
            crossing = max(1., vev_mass*amplitude/t)
            eff = omega*crossing
            # In the two variants the detailed-balance factor is evaluated at
            # the fundamental or at the same effective frequency as the line shape.
            frequency = eff if spectral_energy else omega
            xw = frequency/t
            avg = np.dot(weights, u*u*bose_weight(np.hypot(mh, vev_mass*amplitude*u)))
            quartic_ld = ((1-broken)*(1+pressure)*(lhs*amplitude/PI)**2
                          * (-math.expm1(-xw))/xw * avg * width/(eff**2+4*width**2))
            k2 = vev_mass*math.sqrt(2*dens_s)
            ytop_proxy = 0.43
            e_loss = min(vev_mass*amplitude, math.sqrt(8*PI*k2/(3*ytop_proxy**2)))
            if preheat and k2 > 0:
                pre = ((1-broken)*omega/PI * k2**1.5*math.exp(-PI*mh*mh/k2)
                       * e_loss/(2*PI**3*dens_s))
            if crossing > 1:
                bulk = ((1-broken) * (alpha2/(4*PI))**2
                        / math.log(1/alpha2)*t**3/a2)
        gamma = (two_body + broken_ld + ld_factor*quartic_ld + bulk + pre
                 + scattering*lhs**2*t/(64*PI**3))
        time_scale = math.sqrt(ls)*amplitude/h
        return (gamma/h, pressure, t, h, two_body, quartic_ld, pre, bulk,
                omega, time_scale, vev_mass*amplitude/t)

    def integrate(label, width=1., ld=1., pre=True, fragment=32., spectral=False, scatter=1.):
        def integrate_part(n0, n1, initial, fragmented):
            def rhs(n, y):
                rates = state(n, y[:2], width, ld, pre, fragmented, spectral, scatter)
                g, w = rates[:2]
                return [(1-3*w-g)*y[0], g*y[0], rates[9]]
            def equal(n, y):
                return y[0]-y[1]
            equal.terminal = True
            equal.direction = -1
            return solve_ivp(rhs, (n0, n1), initial, method="Radau", events=equal, rtol=2e-8,
                             atol=[2e-11, 1e-22, 1e-8], max_step=0.15)

        first = integrate_part(0, fragment, [1., 1e-12, 0.], False) if fragment > 0 else None
        solutions = [first] if first is not None else []
        if first is None or (first.t_events[0].size == 0 and fragment < 32):
            initial = first.y[:, -1] if first is not None else [1., 1e-12, 0.]
            solutions.append(integrate_part(fragment, 32., initial, True))
        last = solutions[-1]
        if not all(s.success for s in solutions) or not last.t_events[0].size:
            raise ValueError(f"equality did not occur for {label}")
        n = float(last.t[-1])
        r = state(n, last.y[:2, -1], width, ld, pre, n >= fragment, spectral, scatter)
        max_t = max((rho0*max(0., yr)*math.exp(-4*ni)/rad)**0.25
                    for solution in solutions for ni, yr in zip(solution.t, solution.y[1]))
        return {"case": label, "T_reh_GeV": float(r[2]), "T_max_GeV": float(max_t),
                "N_eq": n, "Gamma_over_H": float(r[0]), "H_GeV": float(r[3]),
                "on_shell_width_GeV": float(r[4]), "coherent_LD_GeV": float(r[5]),
                "preheat_GeV": float(r[6]), "bulk_GeV": float(r[7]),
                "omega_over_width": float(r[8]/(gamma_h*width*r[2])),
                "crossing_frequency_over_width": float(r[8]*max(1., r[10])/(gamma_h*width*r[2])),
                "vacuum_lame_clock_to_equality": float(last.y[2, -1])}

    cases = [integrate("coherent"), integrate("half Higgs width", width=.5),
             integrate("double Higgs width", width=2.), integrate("half LD prefactor", ld=.5),
             integrate("matched spectral frequency", spectral=True),
             integrate("no instant preheat", pre=False),
             integrate("fragmented throughout", fragment=0., pre=False),
             integrate("fragmentation after N=2", fragment=2.),
             integrate("fragmentation after N=4", fragment=4.)]
    floquet = osc_floquet()
    growth = floquet["max_dimensionless_amplitude_exponent"]
    # Vacuum quartic benchmark: amplitude ~ a^-1 and H ~ a^-2.
    # Estimate the time for rms sqrt(lambda) fluctuations to become order 1.
    linear_clock = math.log(1/math.sqrt(ls))/growth
    h0 = math.sqrt(rho0/3)/MP
    n_frag = math.log1p(linear_clock*h0/(math.sqrt(ls)*amplitude0))
    floquet.update({"vacuum_clock_to_order_one_from_sqrt_lambda": linear_clock,
                    "vacuum_N_to_order_one": n_frag,
                    "vacuum_exponent_to_coherent_equality": growth*cases[0]["vacuum_lame_clock_to_equality"]})
    return {"cases": cases, "q_H": lhs/(4*ls), "M_Phi1_GeV": p["M_Phi1"],
            "thermal_mH_over_T": c_h, "Gamma_H_over_T": gamma_h,
            "two_mH_over_MS_at_source_T": 2*ref["m_H_thermal_at_Treh_GeV"]/ms,
            "two_mH_over_MS_at_audit_T": 2*c_h*cases[0]["T_reh_GeV"]/ms,
            "source_Gamma_1to2_GeV": ref["on_shell_1to2_rate_at_Treh_GeV"],
            "floquet": floquet}
