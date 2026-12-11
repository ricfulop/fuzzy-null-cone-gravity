"""Independent local calculation of the torsion and observational benchmarks."""
import json
import math as m
from pathlib import Path

import sympy as s
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
def canonical_gamma(su2):
    modes = [(m.sqrt(n*(n+2)), n+1 if su2 else 2) for n in range(1,256)]

    def partition(g):
        return m.fsum(deg*m.exp(-m.pi*g*length) for length,deg in modes)

    value = brentq(lambda g:partition(g)-1, .15,.4,xtol=1e-15)
    thermal = m.fsum(deg*4*m.pi*value*length*m.exp(-m.pi*value*length) for length,deg in modes)
    return value, thermal/partition(value)


GAMMA_U1, THERMAL_U1 = canonical_gamma(False)
GAMMA_SU2, THERMAL_SU2 = canonical_gamma(True)


def load(path):
    return json.loads((ROOT / path).read_bytes())


def symbolic():
    g, a, t, v, j = s.symbols("gamma alpha T S J5", real=True)
    r, G, h, E, ell, b, u = s.symbols("R G hbar E ell abar u", positive=True)
    g0, gj, ge, flux, dK, dGamma, curvature = s.symbols("g0 gJ geta flux dK dGamma Rscalar")
    iv = s.eye(3)
    star = s.BlockMatrix([[s.zeros(3), iv], [-iv, s.zeros(3)]]).as_explicit()
    holst = star - s.eye(6)/g
    det = s.factor(holst.det())
    theta_connection = s.diff(flux * (dGamma + g*dK), dGamma) / (8*s.pi*G*g)
    theta_extrinsic = s.diff(flux * (dGamma + g*dK), dK) / (8*s.pi*G*g)
    k_area = 4*s.pi*r*r/(4*s.pi*g*ell**2)
    k_energy = k_area.subs({r: G*E, ell: s.sqrt(G*h)})
    qprod = s.sin(s.pi*u/2)*s.sin(3*s.pi*u/2)/s.sin(s.pi*u)**2
    gap = 8*s.pi*g*ell**2*s.sqrt(qprod)
    lag = (-16*t*t + v*v - 8*t*v/g)/(384*s.pi*G) - (v + 4*a*t)*j/8
    matrix = s.hessian(lag, (t, v))
    source = -s.Matrix([a*j/2, j/8])
    solution = (-matrix.inv()*source).applyfunc(s.factor)
    contact = s.factor((source.T*solution)[0]/2)
    ec = -3*s.pi*G*j*j/2
    prefactor = g*g/(1+g*g)
    frequency_sq = g0*g0*gj*ge*(4*s.pi*r*r/b)/(4*r*r)

    def equal(x, y):
        return s.simplify(x-y) == 0

    checks = {
        "holst_determinant": equal(det, (g*g+1)**3/g**6) and star*star == -s.eye(6),
        "time_gauge_and_cs_level": equal(k_energy, G*E*E/(g*h))
        and equal(theta_connection, flux/(8*s.pi*G*g))
        and equal(theta_extrinsic, flux/(8*s.pi*G)),
        "area_gap_and_series": equal(s.limit(gap, u, 0), 4*s.sqrt(3)*s.pi*g*ell**2),
        "torsion_and_contact": equal(contact, ec*prefactor*(1-2*a/g-a*a))
        and all(s.simplify(x) == 0 for x in matrix*solution + source),
        "minimal_limit": equal(contact.subs(a, 0), ec*prefactor),
        "einstein_cartan_limit": equal(s.limit(contact.subs(a, 0), g, s.oo), ec),
        "ashtekar_poles": s.residue(prefactor, g, s.I) == s.I/2
        and s.residue(prefactor, g, -s.I) == -s.I/2,
        "mercuri_nieh_yan": equal(contact.subs(a, -1/g), ec),
        "extensive_radius_invariance": s.diff(frequency_sq, r) == 0,
    }
    assert all(checks.values())
    xi = s.symbols("xi")
    return {
        "checks": checks,
        "determinant": str(det), "cs_level_from_energy": str(k_energy),
        "area_gap_q": str(gap), "area_gap_series": str(s.series(gap, u, 0, 6)),
        "q_product_series": str(s.series(qprod, u, 0, 6)),
        "torsion_trace": str(solution[0]), "torsion_axial": str(solution[1]),
        "hessian_determinant": str(s.factor(matrix.det())), "contact": str(contact),
        "omega_squared": str(frequency_sq), "a1_euclidean": str(curvature/6-xi*curvature),
        "a1_plateau": str(curvature/6+xi*curvature),
    }


def collider(mp):
    limit = 40.0
    rows = {}
    for name, gamma in [("EC", m.inf), ("U1", GAMMA_U1), ("SU2", GAMMA_SU2), ("grid_min", 1e4)]:
        f = 1 / (1 + (1/gamma)**2)
        torsion = 4*mp/m.sqrt(3*f)
        elp = torsion*m.sqrt(m.pi)
        alternate = torsion*m.sqrt(2*m.pi)
        rows[name] = {
            "f": f, "torsion_TeV": torsion, "elp_2pi_cross_TeV": elp,
            "elp_4pi_cross_TeV": alternate, "margin_over_40_TeV": elp/limit,
            "M_eff_max_2pi_TeV": limit*mp/elp, "M_eff_max_4pi_TeV": limit*mp/alternate,
        }
    gamma = GAMMA_SU2
    for tag, factor in [("2pi", 1.0), ("4pi", 2.0)]:
        target = factor*rows["SU2"]["elp_2pi_cross_TeV"]**2/limit**2
        rad = m.sqrt(1+1/gamma**2+target)
        rows["SU2"][f"alpha_positive_min_{tag}"] = -1/gamma+rad
        rows["SU2"][f"alpha_negative_max_{tag}"] = -1/gamma-rad
    return rows


def ringdown():
    G, c, hbar, solar_mass = 6.67430e-11, 299792458.0, 1.054571817e-34, 1.988409870698051e30
    lp = m.sqrt(hbar*G/c**3)
    gamma = GAMMA_SU2
    gap = 4*m.sqrt(3)*m.pi*gamma
    omega = c/lp*gamma*m.sqrt(m.pi/gap)
    omega_thermal = omega*m.sqrt(gap/THERMAL_SU2)
    fits = {
        "220": (1.5251, -1.1568, 0.1292, 0.7000, 1.4187, -0.4990),
        "221": (1.3673, -1.0260, 0.1628, 0.1000, 0.5436, -0.4731),
    }
    archived = load("exploratory/ncqg_experimental_data_figures/data/06_horizons_and_page_invariants.json")
    archive_by_key = {row["citation_key"]: row for row in archived["astrophysical_black_holes"]}
    prereg = load("exploratory/wave19_audit_x19e_kerr_port_lehmann_response/inputs/prereg_19e_2baf373.json")
    gw15 = archive_by_key["LIGO_GW150914_2016"]
    gw19 = archive_by_key["LIGO_GW190521_2020"]
    gw25 = prereg["events"]["GW250114_082203"]
    events = [
        ("GW150914", gw15["M_Msun"], prereg["events"]["GW150914"]["M_detector"], gw15["spin_a_ref"], 0.10),
        ("GW190521", gw19["M_Msun"], gw19["M_Msun"]*1.82, gw19["spin_a_ref"], 0.20),
        ("GW250114", gw25["final_mass_source"][1], gw25["final_mass"][1], gw25["final_spin"][1], 0.05),
    ]
    rows = {}
    for name, mass, det_mass, chi, epsilon in events:
        mt = G*mass*solar_mass/c**3
        a = 8*m.pi*(c*mt/lp)**2*(1+m.sqrt(1-chi*chi))
        r_area = lp*m.sqrt(a/(4*m.pi))
        omega_nonext = c*gamma/(2*r_area)
        k = a/(4*m.pi*gamma)
        row = {"M_source_Msun": mass, "M_detector_Msun": det_mass, "chi": chi,
               "area_ellP2": a, "k_CS": k, "punctures": a/gap,
               "finite_k_fractional_omega_shift": m.pi**2/(48*(k+2)**2),
               "f_c_ext_Hz": omega/(2*m.pi), "f_c_thermal_Hz": omega_thermal/(2*m.pi),
               "f_c_nonext_Hz": omega_nonext/(2*m.pi)}
        for mode, (f1,f2,f3,q1,q2,q3) in fits.items():
            w = (f1+f2*(1-chi)**f3)/mt
            q = q1+q2*(1-chi)**q3
            f = w/(2*m.pi)
            tau = 2000*q/w
            tol = epsilon if mode == "220" else 0.30
            row[mode] = {
                "f_Hz": f, "tau_ms": tau, "f_detector_Hz": f*mass/det_mass,
                "tau_detector_ms": tau*det_mass/mass, "ratio_ext": omega/w,
                "ratio_nonext": omega_nonext/w, "stiffness_at_band": (w/omega)**2,
                "stiffness_at_unit_map": (w/omega)**2/tol,
                "kappa_for_benchmark_shift": tol*(omega/w)**2,
                "shift_at_kappa_1e4": 1e4*(w/omega)**2,
            }
        rows[name] = row
    return rows


def main():
    mass = load("exploratory/wave53_b5_regulator_dictionary/results/pillar_b5b.json")["MP_GeV"]
    m1 = symbolic()
    m1["canonical"] = {
        "U1": {"gamma":GAMMA_U1,"thermal_area":THERMAL_U1,"gap":4*m.sqrt(3)*m.pi*GAMMA_U1},
        "SU2": {"gamma":GAMMA_SU2,"thermal_area":THERMAL_SU2,"gap":4*m.sqrt(3)*m.pi*GAMMA_SU2},
    }
    return {"m1":m1,"m3":{"collider":collider(mass/1000),"ringdown":ringdown()}}


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2))
