"""Independent local checks on specified perturbative subproblems."""
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import dblquad, quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import kv

PI = math.pi
MP = 2.43536e18
LOOP = (4 * PI)**2
SOURCE = "exploratory/wave51_unified_desert_cosmo_r2"


def fraction_moment(coefficients, power):
    """Integral of x^power times a polynomial from zero to one."""
    return sum(Q(a, i + power + 1) for i, a in enumerate(coefficients))


def vacuum_and_wall(card, witness):
    p = card["canonical_parameters"]
    ms, ls = p["M_S"], p["lambda_S"]
    mu3, muhs = p["mu_3"], p["mu_HS"]
    portal = math.sqrt(4 * ls * p["delta_lambda_H_reference"])
    v = 246.22
    # At h=0 solve the singlet stationarity and physical curvature equations.
    vs = brentq(lambda s: 2 * ls * s*s + mu3 * s / 2 - ms**2, -2*ms/math.sqrt(ls), 0)
    m0 = ls * vs**2 + mu3 * vs / 2
    kap = portal * vs + muhs
    vev_shift = -kap * v**2 / (2 * ms**2)
    angle = math.atan2(2 * kap * v, ms**2 - 125.2**2) / 2
    threshold = kap**2 / (2 * ms**2)

    def hubble(t, g):
        return math.sqrt(PI**2 * g / 90) * t**2 / MP

    def tension(t):
        a = m0 - (ls / 4 + portal / 6) * t*t
        return 2 * math.sqrt(2 * ls) / 3 * (a / ls)**1.5

    def bias(t):
        # First order in cubic and odd portal. Even-potential shifts cancel
        # at stationary points at first order.
        s = math.sqrt((m0 - (ls / 4 + portal / 6) * t*t) / ls)
        return abs(mu3 * s**3 / 3 + s * (mu3 + 4 * muhs) * t*t / 12)

    critical = math.sqrt(m0 / (ls / 4 + portal / 6))
    ann = brentq(lambda t: bias(t) - 3.2 * tension(t) * hubble(t, 107.75),
                 1e3, critical / 2)
    hdom = 1.6 * tension(0) / (3 * MP**2)
    dom = brentq(lambda t: hubble(t, 107.75) - hdom, 1, ann)
    inf = witness["cosmology"]["inflation"]
    pivot = inf["pivot"]
    l_sp = pivot["lambdas_star"][2]
    xi = p["xi_S"]
    s = pivot["s_star"]
    omega = 1 + xi * s*s
    u = l_sp * s**4 / (4 * omega**2)
    distances = {key: inf[key] / MP**power for key, power in [
        ("mu_3_at_pivot_GeV", 1), ("mu_HS_at_pivot_GeV", 1),
        ("tadpole_at_pivot_GeV3", 3), ("mS2_at_pivot_GeV2", 2),
    ]}
    delta_jordan = (distances["mu_3_at_pivot_GeV"] * s**3 / 6
                    + distances["tadpole_at_pivot_GeV3"] * s
                    + distances["mS2_at_pivot_GeV2"] * s*s / 2)
    gst = 176.75
    tr = card["cosmology_and_inflation"]["T_reh_GeV"]
    gauge = witness["kinetics"]["phi1_state"]
    gauge_thermal_mass = tr * math.sqrt((3 * gauge["g2"]**2 + gauge["gY"]**2) / 16)
    width = kap**2 / (8 * PI * ms)
    return {"vev_S_at_h0": vs, "vev_shift_from_EW_GeV": vev_shift,
            "sin_theta_HS": math.sin(angle), "tree_lH_threshold": threshold,
            "T_ann_leading_bias_GeV": ann, "T_dom_GeV": dom, "T_ann_over_T_dom": ann/dom,
            "singlet_pivot_relative_relevant_potential": delta_jordan / (u * omega**2),
            "pivot_H_from_plateau_GeV": math.sqrt(u / 3)*MP,
            "vacuum_cutoff_GeV": MP / xi,
            "background_formula_cutoff_GeV": MP * math.sqrt(omega) * (1 + 6*xi**2*s*s/omega) / xi,
            "gauge_only_higgs_thermal_mass_at_T_reh_GeV": gauge_thermal_mass,
            "thermal_twice_higgs_mass_over_MS": 2*gauge_thermal_mass / ms,
            "vacuum_width_over_H_at_reheat": width / hubble(tr, gst)}


def thermal_cross_section(energy_over_m, g, gp):
    """Gauge final states and light matter in the massless bath approximation."""
    speed2 = 1 - (2 / energy_over_m)**2
    speed = math.sqrt(speed2)
    defect = 1 - speed2

    def angular(c):
        den = 1 - speed2*c*c
        # Scalar QED angular kernel in a single common denominator.
        kernel = 1 - 2*defect/den + 2*defect**2/den**2
        group = g**4*(3/16 + 3*speed2*c*c/8) + gp**4/16 + 3*g*g*gp*gp/8
        return kernel * group

    bosons = speed / (2*PI) * quad(angular, -1, 1, epsabs=1e-10)[0]
    matter = speed**3 / (12*PI) * (g**4*3/4*24.5 + gp**4/2*12.25)
    return bosons + matter


def thermal_kinetics(witness, card):
    row = witness["kinetics"]["phi1_state"]
    p = card["canonical_parameters"]
    m1, m2 = p["M_Phi1"], p["M_Phi2"]
    z0 = m1 / card["cosmology_and_inflation"]["T_reh_GeV"]
    yu, yn, g, gp = (row[key] for key in ("y_u1", "y_nu1", "g2", "gY"))
    yu2, yn2 = p["y_u_Phi"][1], p["y_nu_Phi"][1]
    phase = p["cp_phase_sin_delta_seed"]
    gstar = witness["kinetics"]["gstar_kinetics"]
    weight = 3*yu**2 + yn**2
    width = m1 * weight / (16*PI)
    branching = yn**2 / weight
    h1 = math.sqrt(PI**2 * gstar / 90) * m1**2 / MP
    s1 = 2*PI**2 * gstar * m1**3 / 45
    yw = 45 / (2*PI**4*gstar)
    eps = 3 * yn * yn2 * yu * yu2 * phase / (8*PI * weight * ((m2/m1)**2 - 1))

    def reaction(z):
        def integrate(w):
            energy = w / z
            return (2*w*w/z**3) * kv(1, w) * thermal_cross_section(energy, g, gp)
        fit = quad(integrate, 2*z, 2*z + 45, epsabs=1e-40, epsrel=3e-8)[0]
        return fit / (64 * PI**4 * z)

    rates_z = np.geomspace(z0, 35, 480)
    gamma = CubicSpline(np.log(rates_z), np.log([reaction(z) for z in rates_z]))
    rates = {}
    for generations in (1, 3):
        for name, initial in (("equilibrium", 1), ("empty", 0)):
            def neq(z):
                return 2 * z*z * kv(2, z)

            def rhs(z, state):
                n, asym, nu = state
                equilibrium = neq(z)
                hz = h1 / (z*z)
                ent = s1 / z**3
                decay = width / (hz*z) * kv(1, z) / kv(2, z)
                ann = math.exp(float(gamma(math.log(z)))) * m1**4 / (hz*ent*z*yw)
                # Reduced-interpolation washout ansatz, with inverse-decay
                # and scatter both conserving total lepton number.
                scatter_n = (15*(yn*yu)**2 / (PI**5*z**8 + (15*64/9)*PI**5*z**4))
                scatter = scatter_n * m1**4 / (hz*ent*z*yw)
                wash = 1.5 * (branching*decay*equilibrium/2 + scatter)
                return [-decay*(n-equilibrium) - 2*ann*((n/equilibrium)**2-1),
                        eps*1e6*decay*(n-equilibrium)-wash*asym,
                        branching*decay*(n-equilibrium*nu/(2*generations))
                        + 2*scatter*(1-nu/(2*generations))]

            measurements = {}
            for method in ("BDF", "Radau"):
                ode = solve_ivp(rhs, (z0, 35), [initial*neq(z0), 0, 0], method=method,
                                rtol=2e-9, atol=1e-13)
                if not ode.success:
                    raise RuntimeError(ode.message)
                _, asym, nu = ode.y[:, -1]
                eta = (28/79)*PI**4*3.9091/(45*1.2020569031595942)*yw*1e-6*asym
                measurements[method] = {"eta_B_fixed_phase": eta,
                                        "sin_delta_for_target": phase*6.12e-10/eta,
                                        "Delta_N_eff_MB": nu/2*(10.75/gstar)**(4/3)}
            rates[f"{generations}_{name}"] = measurements
    gw_per_particle = reaction(z0)*m1**4 / (neq(z0)*yw*s1/z0**3)
    def relativistic_degrees(z, multiplicity):
        def rho(x):
            energy = math.hypot(x,z)
            return x*x*energy/math.expm1(energy)
        def pressure(x):
            energy = math.hypot(x,z)
            return x**4/(3*energy*math.expm1(energy))
        density = multiplicity*quad(rho,0,60)[0]/(2*PI**2)
        pressure_density = multiplicity*quad(pressure,0,60)[0]/(2*PI**2)
        return 30*density/PI**2, 45*(density+pressure_density)/(2*PI**2)

    z2 = z0*m2/m1
    ideal = (relativistic_degrees(z0,4),relativistic_degrees(z2,4))
    g_energy = gstar-4+sum(v[0] for v in ideal)
    g_entropy = gstar-4+sum(v[1] for v in ideal)
    phi2_relaxation = 4*reaction(z2)*m2**4 / (neq(z2)*yw*s1/z0**3) / (h1/z0**2)
    return {"z_reheat": z0, "Gamma_ann_per_equilibrium_particle_over_H": gw_per_particle/(h1/z0**2),
            "linearized_pair_relaxation_over_H": 4*gw_per_particle/(h1/z0**2),
            "inverse_decay_parameter": width/h1, "branch_to_sterile": branching,
            "full_equilibrium_FD_Delta_N_eff_3": 3*(10.75/gstar)**(4/3),
            "fixed_phase": phase, "scenarios": rates,
            "Phi2_linearized_pair_relaxation_over_H_at_reheat_if_gauge_only":phi2_relaxation,
            "ideal_bath_gstar_rho_including_Phi2":g_energy,
            "ideal_bath_gstar_entropy_including_Phi2":g_entropy}


def optical_moments():
    # Vacuum polarization expanded at second order in s/m^2. The x^2(1-x)^2
    # weight is multiplied by x(1-x) or (1-2x)^2 for spinor or scalar.
    scalar = fraction_moment([1, -6, 13, -12, 4], 2)
    spinor = 8 * fraction_moment([1, -3, 3, -1], 3)
    assert (scalar, spinor) == (Q(1, 210), Q(2, 35))
    # Expansion of x coth x and x / sinh x in constant field.
    eh = {"g_2_scalar": Q(2, 45), "g_2_dirac": Q(11, 45),
          "f_2_scalar": Q(1, 30), "f_2_dirac": -Q(1, 15),
          "beta_scalar": -Q(1, 720), "beta_dirac": Q(1, 360),
          "g_3_per_signed_dof": Q(2, 315) / (4*64),
          "c_4psi_scalar": scalar, "c_4psi_dirac": spinor}

    def hg(c, b, spinor):
        base = (1-c*c) / (1-b*b*c*c)**2
        if spinor:
            return (b**4*(1-c*c)*(2-b*b+b*b*c*c)*base,
                    b*b*(1-b*b)*(1+b*b)*base)
        return (0.5*b**6*(1-c*c)**2*base, 0.5*b*b*(1-b*b)**2*base)

    def hf(c, x, heavy_fermion):
        den = (1+x-(1-x)*c)**2
        if heavy_fermion:
            return (0.5*(1-c)**2*(1-x)**2*(1+x+(1-x)*c)/den,
                    2*x*(1-c)*(1-x)**2/den)
        return (0.5*(1-c)**3*(1-x)**3/den, 2*x*x*(1-c)*(1-x)/den)

    # Sum the helicity cuts using a forward s^4 dispersion moment. The
    # two-body phase space is v/(32 pi) times the angle integral.
    hg_moments = [[dblquad(lambda c,b: b*b*(1-b*b)**2*hg(c,b,spin)[i]/256,
                           0, 1, -1, 1, epsabs=1e-12)[0] for i in range(2)]
                  for spin in (False, True)]
    hf_moments = [[dblquad(lambda c,x: x*x*(1-x)*hf(c,x,spin)[i]/32,
                           0, 1, -1, 1, epsabs=1e-12)[0] for i in range(2)]
                  for spin in (False, True)]
    def photon_scalar(c, b):
        return b*b*(1-b*b)*((1-b*b)**2 + b**4*(1-c*c)**2) / (4*(1-b*b*c*c)**2)

    photon_calibration = dblquad(photon_scalar, 0, 1, -1, 1, epsabs=1e-12)[0]
    return {"rational_reference": {name:str(q) for name,q in eh.items()},
            "photon_forward_calibration": photon_calibration,
            "hg_moments_scalar_dirac": hg_moments,
            "hf_moments_heavy_scalar_fermion": hf_moments,
            "scope": "Optical integrals of stated tree kernels; operator projection and light subtractions unverified."}


def split_bounds(card):
    spectrum = card["mass_spectrum_GeV"]
    p = card["canonical_parameters"]
    y, v = p["y_mix"], 246.22
    md, mq = spectrum["M_D"], spectrum["M_Q"]
    theta_d, theta_q = [y*v/(math.sqrt(2)*mass) for mass in (md,mq)]
    # With gauge-invariant masses for whole doublets, Q/D splitting changes
    # logs in unification, and is not itself an isospin splitting.
    bt_d = np.array([4/15,0,2/3])
    bt_q = np.array([2/15,2,4/3])
    return {"theta_D": theta_d, "theta_Q": theta_q,
            "tree_Z_shift_over_weak_charge": 2*theta_d**2,
            "B_s_CKM_aligned_overlap": 2*theta_d**2*0.041,
            "K_CKM_aligned_overlap": 2*theta_d**2*0.041*0.009,
            "inverse_alpha_split_threshold_relative_to_geometric_mean":
                ((bt_q-bt_d)*math.log(mq/md)/(4*PI)).tolist(),
            "oblique_S_T_zero_in_unmixed_degenerate_multiplet_limit": True}


def build(repo, output):
    original = repo / SOURCE / "results"
    evidence = json.loads((original / "evidence.json").read_bytes())
    card = json.loads((original / "toe_parameter_card.json").read_bytes())
    checks = {"vacuum": vacuum_and_wall(card, evidence), "thermal": thermal_kinetics(evidence, card),
              "eft": optical_moments(), "split": split_bounds(card)}
    (output / "physics.json").write_text(json.dumps(checks, indent=2, sort_keys=True) + "\n")
    return checks


if __name__ == "__main__":
    print(json.dumps(build(Path(sys.argv[1]), Path(__file__).parent / "results"), indent=2))
