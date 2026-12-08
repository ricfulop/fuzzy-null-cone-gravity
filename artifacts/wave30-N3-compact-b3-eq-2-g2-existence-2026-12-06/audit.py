"""Deterministic finite numerical checks and Wave 25 evidence intake."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from mpmath import mp

from verdict import DESIGN, classify

ROOT = Path(__file__).resolve().parent
WAVE25 = {
    "A5": ("wave25_handoff.json", "a5_verdict", "A5-CERTIFIED-COMMON-SLICE"),
    "A1c": ("wave25_handoff.json", "track_verdict", "A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED"),
    "A2d": ("wave25_handoff.json", "overall_verdict", "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED"),
    "A3g": ("a3g_handoff.json", "overall_verdict", "A3G_CERTIFIED_ALLSPIN_BMAX"),
}


def render(x):
    return mp.nstr(x, 45)


def racetrack(p, q, shape, correction, start):
    """Follow the ABKKS reduced stationary branch at fixed prefactor or tune it.

    x is the common period, u is the raw real meson, and rho=u^2/V.
    An overall A1=1 drops out of the stationary and V/m_32^2 tests.
    """
    power = mp.mpf(7) / 3
    exponent = -mp.mpf(2) / p
    b1, b2 = 2 * mp.pi / p, 2 * mp.pi / q
    c4 = mp.mpf(correction)
    if shape == "democratic":
        ratio = mp.mpf("0.5")

        def volume(s, t):
            return (s * t) ** (mp.mpf(7) / 6)
    else:
        def volume(s, t):
            return ((s*t) ** (mp.mpf(7)/6) + s*t**(mp.mpf(4)/3)/3
                    + s**(mp.mpf(1)/3)*t*t/2)

        ratio = mp.findroot(lambda r: mp.diff(lambda v: volume(v, 1-v), r),
                            (mp.mpf("0.3"), mp.mpf("0.5")), tol=mp.mpf("1e-110"))
    scale = volume(ratio, 1-ratio)

    def potential(x, rho, log_a2):
        vx = scale * x**power
        u = mp.sqrt(vx * rho)
        h1 = 1 + 2*c4*rho
        h_metric = 1 + 4*c4*rho
        t1 = u**exponent * mp.exp(-b1*x)
        t2 = -mp.exp(log_a2-b2*x)
        w = t1 + t2
        d_mod = b1*t1 + b2*t2 + (7+power*rho*h1)*w/(2*x)
        d_mes = (exponent*t1 + rho*h1*w)/u
        a = (7+power*rho*h1+power**2*rho*h_metric)/(4*x*x)
        b = power*rho*h_metric/(2*x*u)
        c = rho*h_metric/(u*u)
        f_squared = (c*d_mod**2 - 2*b*d_mod*d_mes + a*d_mes**2)/(a*c-b*b)
        k_exp = mp.exp(rho+c4*rho*rho)/(4*mp.root(mp.pi, 3)*vx)**3
        return k_exp*(f_squared-3*w*w), k_exp*w*w

    def equations(x, rho, log_a2):
        energy, m32_squared = potential(x, rho, log_a2)
        dx, drho = (mp.diff(lambda v: potential(v, rho, log_a2)[0], x),
                    mp.diff(lambda v: potential(x, v, log_a2)[0], rho))
        return dx/m32_squared, drho/m32_squared, energy/m32_squared-mp.mpf("1e-24")

    if start is None:
        x0, r0, p0 = map(mp.mpf, ("48.823692", "0.7462254", "61.616988") if q == 15
                         else ("97.647397", "0.7462234", "61.648281"))
        a0 = mp.log(mp.mpf(q)/p) + exponent*mp.log(mp.sqrt(scale*x0**power*r0)) - p0/p
        x, rho, log_a2 = mp.findroot(equations, (x0, r0, a0), tol=mp.mpf("1e-100"))
    else:
        x0, r0, log_a2 = start
        x, rho = mp.findroot(lambda a, b: equations(a, b, log_a2)[:2],
                             (x0, r0), tol=mp.mpf("1e-100"))
    residual = max(abs(v) for v in equations(x, rho, log_a2)[:2])
    s1, s2 = ratio*x, (1-ratio)*x
    vx = volume(s1, s2)
    energy, m32_squared = potential(x, rho, log_a2)
    hessian = mp.matrix([
        [mp.diff(lambda u, v: potential(u, v, log_a2)[0], (x, rho), (i, j))
         / m32_squared for i, j in orders]
        for orders in [[(2, 0), (1, 1)], [(1, 1), (0, 2)]]
    ])
    if residual >= mp.mpf("1e-90"):
        raise ArithmeticError("Reduced stationarity residual too large")
    return (x, rho, log_a2), {
        "P": p, "Q": q, "shape": shape, "quartic": correction,
        "s1": render(s1), "s2": render(s2), "volume": render(vx),
        "common_period": render(x), "meson_convention_sqrt_rho": render(mp.sqrt(rho)),
        "log_A2_over_A1": render(log_a2),
        "P_eff_including_meson": render(p*(mp.log(mp.mpf(q)/p)
                                           + exponent*mp.log(mp.sqrt(vx*rho))-log_a2)),
        "V_over_m32_squared": render(energy/m32_squared),
        "normalized_gradient_inf": render(residual),
        "reduced_coordinate_hessian_positive": bool(hessian[0, 0] > 0 and mp.det(hessian) > 0),
        "exact_flat_phase_lower_bound": 2,
        "status": "published_ansatz_racetrack_stationary_branch",
    }


def hydra_controls():
    def radiative_law(n, c):
        return (mp.mpf(43)/49)*(n-2)/(1+c/(n-1))

    # W28-A non-diagonal cubic at its rounded two-saxion input. This reproduces
    # a selected single channel and visible coupling, not a branching prediction.
    point = (mp.mpf("34.516"), mp.mpf("63.133"))

    def kin(s, t):
        v = ((s*t)**(mp.mpf(7)/6) + s*t**(mp.mpf(4)/3)/3 + s**(mp.mpf(1)/3)*t*t/2)
        return -3*mp.log(v)

    def metric(s, t):
        return mp.matrix([[mp.diff(kin, (s, t), (2, 0)), mp.diff(kin, (s, t), (1, 1))],
                          [mp.diff(kin, (s, t), (1, 1)), mp.diff(kin, (s, t), (0, 2))]])/2

    g = metric(*point)
    w = mp.matrix([1, -1])
    w /= mp.sqrt((w.T*g*w)[0])
    cubic = mp.diff(lambda h: (w.T*metric(point[0]+h*w[0], point[1]+h*w[1])*w)[0], 0)/2
    gauge = w[0]/point[0]
    return {
        "democratic_b3_2": "0",
        "democratic_b3_3": {str(c): render(radiative_law(3, mp.mpf(c.numerator)/c.denominator))
                            for c in [Fraction(6, 7), Fraction(9, 7)]},
        "nondiagonal_w28_single_channel": render((mp.mpf(43)/7)*cubic**2/(6*gauge**2)),
        "conditional_width_ratio_ceiling": str(Fraction(17, 100)*Fraction(7, 43)),
        "scope": "Low-temperature width benchmarks and a selected cubic, without microscopic branching fractions",
    }


def phenomenology():
    lens = 24*mp.sin(5*mp.pi/6)**2
    unit_enhance = lens**(mp.mpf(2)/3)*mp.root(25, 3)/2
    tau_ref, sk, hk = map(mp.mpf, ("5e35", "2.4e34", "7.8e34"))

    def lifetime(c):
        return tau_ref/(mp.mpf("0.8")*(unit_enhance*c)**2+mp.mpf("0.2"))

    def coefficient_at(tau):
        return mp.sqrt((tau_ref/tau-mp.mpf("0.2"))/mp.mpf("0.8"))/unit_enhance

    # Gamma_vis = D_vis m^3 / M_P^2, instantaneous reheating into visible radiation.
    mass, planck = mp.mpf("1e5"), mp.mpf("2.43536e18")
    reheat_prefactor = (90/(mp.pi**2*mp.mpf("10.75")))**(mp.mpf(1)/4)*mp.sqrt(mass**3/planck)
    bhsr_probability = Fraction(26, 30)
    return {
        "bhsr_iid_log_prior_survival_one_light": str(bhsr_probability),
        "bhsr_iid_log_prior_survival_two_light": str(bhsr_probability**2),
        "bhsr_physical_survival": "UNSCORED",
        "T_reheat_MeV_at_D_vis_one": render(1000*reheat_prefactor),
        "D_vis_strict_threshold_at_4_MeV": render((mp.mpf("0.004")/reheat_prefactor)**2),
        "D_vis_strict_threshold_at_4p1_MeV": render((mp.mpf("0.0041")/reheat_prefactor)**2),
        "ray_singer_L_for_w1_q6": render(lens),
        "proton_lifetime_yr": {c: render(lifetime(mp.mpf(c))) for c in ["0.5", "1", "2"]},
        "proton_C_at_SuperK": render(coefficient_at(sk)),
        "proton_C_at_HyperK_10y": render(coefficient_at(hk)),
        "non_wino_dark_matter": "UNSCORED",
    }


def eft_evidence(read_json):
    result = {}
    for key, (filename, grade_key, grade) in WAVE25.items():
        path = ROOT / "inputs" / (key + "_" + filename)
        data = read_json(path)
        if data[grade_key] != grade or data["link1_full_pass_granted"] is not False:
            raise ValueError(f"Unexpected Wave 25 scope for {key}")
        result[key] = {"grade": grade, "sha256": sha256(path.read_bytes()).hexdigest()}
        if key == "A5":
            corridor = data["c3_common_corridor_summary"]
            if Fraction(corridor["common_c1"]) != Fraction(2801, 100):
                raise ValueError("Unexpected A5 common rung")
            if not all(row["certified_5ch_common_corridor_valid"] is True
                       for row in corridor["per_scheme_physical_GeV_inv"].values()):
                raise ValueError("Unexpected A5 corridor scope")
            if data["link1_global_verdict"] != "LINK1-CONDITIONAL":
                raise ValueError("Unexpected A5 global grade")
            result[key].update(global_grade=data["link1_global_verdict"],
                               c1=corridor["common_c1"],
                               benchmarks_only=True, hgamma_key=False,
                               bmax_floors_GeV_inverse={
                                   name: row["certified_5ch_min_phys_floor"]
                                   for name, row in corridor["per_scheme_physical_GeV_inv"].items()
                               })
    return result


def calculate(read_json):
    with mp.workdps(DESIGN["working_digits"]):
        rows = []
        for p, q, shape in [(12, 15, "democratic"), (12, 15, "non_diagonal"),
                            (27, 30, "non_diagonal")]:
            start, row = racetrack(p, q, shape, "0", None)
            rows.append(row)
            for index in range(1, 11):
                correction = format(index * 5, "03d")
                start, row = racetrack(p, q, shape, "0." + correction, start)
                if index in (2, 10):
                    rows.append(row)
        evidence = dict.fromkeys(DESIGN["closures"], False) | {
            "fabricated_proxy_spectrum_used": False,
            "obstruction_proved": True,
            "obstruction_scope": "proportional_shift_preserving_racetrack",
        }
        witness = read_json(ROOT / "inputs" / "predecessors.json")["w29_n3_row"]["witness_tuple"]
        meson_squared = Fraction(witness["phi_c2"])
        meson_bound = Fraction(DESIGN["target"]["maximum_canonical_meson_vev_mp"])
        return {
            "w29_n3_intake": {
                "canonical_meson_vev_mp": render(mp.sqrt(mp.mpf(meson_squared.numerator)/meson_squared.denominator)),
                "passes_current_meson_screen": meson_squared <= meson_bound**2,
                "equal_sharing_upper_bound_on_minimum_weighted_saxion": str(Fraction(witness["V_E"])/2),
                "claimed_stabilization_verified": False,
            },
            "analytic_eft_controls": {
                "k_no_scale_constant": 7,
                "radial_sectional_curvature": "2/7",
                "formal_local_F_term_exists_with_free_superpotential_derivatives": True,
                "formal_example_has_microscopic_matching": False,
                "proportional_racetrack_only_all_axions_lifted": False,
            },
            "precision_digits": DESIGN["working_digits"],
            "racetrack_controls": rows,
            "dark_radiation_controls": hydra_controls(),
            "phenomenology": phenomenology(),
            "eft": eft_evidence(read_json),
            "evidence": evidence,
            "decision": classify(evidence),
        }
