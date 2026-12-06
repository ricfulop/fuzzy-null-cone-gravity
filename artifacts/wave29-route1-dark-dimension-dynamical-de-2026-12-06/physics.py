"""Interval and exact calculations for the dark-dimension parameter boxes."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
from itertools import product

import mpmath as mp

mp.iv.dps = 45
YEAR_OVER_HBAR = Q("31557600") / Q("6.582119569e-25")
PROTON_MASS = Q("0.938272")
RELATIVE = (Q("0.95"), Q("1.05"))


def encloses(lo, hi):
    """Build a rigorous ball from rational, inclusive endpoints."""
    def convert(x):
        x = Q(x)
        return mp.iv.mpf(x.numerator) / x.denominator

    return mp.iv.mpf([convert(lo).a, convert(hi).b])


def bounds(interval):
    """Round the display endpoints outwards to 12 significant digits."""
    with localcontext() as ctx:
        ctx.prec = 12
        result = []
        for index, rounding in enumerate((ROUND_FLOOR, ROUND_CEILING)):
            sign, mantissa, exponent, _ = interval._mpi_[index]
            ctx.rounding = rounding
            with localcontext() as exact:
                exact.prec = 500
                endpoint = Decimal((-1)**sign * mantissa) * (Decimal(2) ** exponent)
            result.append(str(+endpoint))
    return result


def upper_rational(interval):
    sign, mantissa, exponent, _ = interval._mpi_[1]
    return (-1)**sign * Q(mantissa) * Q(2)**exponent


def point_force_tail(n, r_um):
    """First-shell-normalized spin-2 force from subsequent shells at 52 µm.

    The circular sum is analytic. The square-torus sum uses a square lattice
    through |k_i|<=16 and a positive exponential upper bound outside it.
    """
    x = 52.0 / r_um
    q = mp.exp(-x)
    if n == 1:
        return [float((1/(1-q) + x/(1-q)**2)/(1+x)-1)] * 2
    inner = sum((1+x*mp.sqrt(i*i+j*j))*mp.exp(-x*mp.sqrt(i*i+j*j))
                for i, j in product(range(-16, 17), repeat=2)
                if i*i+j*j > 1)
    # At fixed sup norm k there are 8k points, and the radial force kernel decreases.
    q0 = q/(1-q)
    outer = 8*q**17/(1-q)*(17+q0 + x*(17**2+34*q0+q*(1+q)/(1-q)**2))
    first = 4*(1+x)*q
    return [float(inner/first), float((inner+outer)/first)]


def dd_boxes(design, gravity, matrix):
    c = design["constants"]
    g = gravity.read_json(gravity.GATE)["inputs"]
    mp0 = Q(c["reduced_planck_GeV"])
    rho = Q(c["rho_de_quarter_eV"])
    radius_scale = Q(c["hbar_c_eV_um"]) / rho
    ag = Q(design["domain"]["alpha_GUT_central"])
    alpha_gut_low, alpha_gut_high = (rel * ag for rel in RELATIVE)
    kappa_low, kappa_high = (rel * Q("0.1") for rel in RELATIVE)
    # Table V (HR) and §5 / conservative 17.8 solar-mass combined result (Hardy et al.).
    astro = {
        1: {"SN1987A_HR": "4.9e8", "SN1987A_Hardy_brem_17p8Msun": "3.0e8",
            "diffuse_EGRET": "4.9e6", "NS_halo_HR": "1.6e7", "NS_heat_HR": "8.3e6"},
        2: {"SN1987A_HR": "1.0", "SN1987A_Hardy_conservative": str(Q(c["hbar_c_eV_um"])/Q("0.6")),
            "diffuse_EGRET": "0.10", "NS_halo_HR": "0.067", "NS_heat_HR": "0.059",
            "NS_halo_Fermi_30MeV": "0.0095"},
    }

    rows = []
    for n, lam in product(design["domain"]["equal_radius_dimensions"],
                          design["domain"]["lambda_dd_central"]):
        lam_lo, lam_hi = (rel*Q(lam) for rel in RELATIVE)
        r_lo, r_hi = (l * radius_scale for l in (lam_lo, lam_hi))
        m_lo, m_hi = rho/lam_hi, rho/lam_lo
        mkk_GeV = encloses(m_lo, m_hi) / 10**9
        sp = mp.iv.exp(mp.iv.ln(mp0.numerator**2 * mkk_GeV**n)/(n+2))
        tau = sp**4 / (encloses(kappa_low, kappa_high)
                       * encloses(alpha_gut_low, alpha_gut_high)**2
                       * encloses(PROTON_MASS, PROTON_MASS)**5
                       * encloses(YEAR_OVER_HBAR, YEAR_OVER_HBAR))
        r = [float(r_lo), float(r_hi)]
        shell = Q(8*n, 3)
        with localcontext() as ctx:
            ctx.prec = 45
            radius_decimal = []
            for endpoint, mode in zip((r_lo, r_hi), (ROUND_FLOOR, ROUND_CEILING), strict=True):
                ctx.rounding = mode
                radius_decimal.append(Decimal(endpoint.numerator)/Decimal(endpoint.denominator))
            ctx.rounding = ROUND_FLOOR
            alpha_lo = Decimal(shell.numerator)/Decimal(shell.denominator)
            ctx.rounding = ROUND_CEILING
            alpha_hi = Decimal(shell.numerator)/Decimal(shell.denominator)
        gamma_gap = Q(n, n + 1)  # alpha_scalar=n/(n+2), |gamma-1|=2alpha/(1+alpha)
        ratios = {}
        for name, limit in astro[n].items():
            # Signal proportional to R**n at fixed stellar/cascade assumptions.
            ratios[name] = bounds(encloses(r_lo/Q(limit), r_hi/Q(limit))**n)
        rows.append({
            "n": n, "lambda_dd": lam,
            "lambda_dd_5pct": [str(lam_lo), str(lam_hi)],
            "casimir_Ceff_5pct": bounds(encloses(lam_lo, lam_hi)**4),
            "radius_um_5pct": r,
            "radius_um_exact_5pct": [str(r_lo), str(r_hi)],
            "mKK_eV_5pct": bounds(encloses(m_lo, m_hi)),
            "alpha_yukawa_spin2": str(shell),
            "gravity_circle_leading_template": gravity.classify(
                {"model": "flat_circle_first_shell", "range_um": radius_decimal}, g) if n == 1 else
                gravity.classify({"model": "unmatched"}, g),
            "gravity_full_spectrum": matrix.classify_short_range_gravity(
                alpha_lo, alpha_hi, *radius_decimal, False, None, False)["status"],
            "gravity_if_single_yukawa_template": matrix.classify_short_range_gravity(
                alpha_lo, alpha_hi, *radius_decimal, True, matrix.LEE_CONSTRUCTION_ID, True)["status"],
            "spin2_force_tail_to_first_at_52um_max_R": point_force_tail(n, r[1]),
            "massless_radion_alpha": str(Q(n, n+2)),
            "massless_radion_abs_gamma_minus_1": str(gamma_gap),
            "species_scale_GeV_5pct": bounds(sp),
            "max_Hinf_GeV_for_all_box": bounds(sp * encloses(Q("0.01"), Q("0.01")))[0],
            "dim6_tau_at_species_yr_5pct": bounds(tau),
            "dim6_matched_filter_at_species": matrix.classify_proton_dim6(
                Q(bounds(tau)[0]), Q(bounds(tau)[1]), strict_decimal=True)["status"],
            "astro_signal_to_published_limit_5pct": ratios,
        })
        assert m_lo > 0 and m_hi < 3
        assert upper_rational(sp) < 3*10**9 < mp0
        assert upper_rational(tau) < Q(c["proton_lifetime_years"]["SK_e_pi"])
        assert gamma_gap > Q(c["cassini_abs_gamma_minus_one"])
    return rows


def radiation_and_proton(design, matrix):
    c = design["constants"]
    axions = []
    for gs in design["domain"]["thermal_axion_gstar_s_dec"]:
        lo, hi = (rel*Q(str(gs)) for rel in RELATIVE)
        # One real, fully thermalized boson, conserved separate sector entropy.
        dneff = encloses(Q("10.75")/hi, Q("10.75")/lo)**encloses(Q(4, 3), Q(4, 3))
        dneff *= encloses(Q(4, 7), Q(4, 7))
        box = bounds(dneff)
        axions.append({"gstar_s_dec": gs, "one_thermal_axion_DeltaNeff_5pct": box,
                       "matrix_screen": matrix.classify_thermal_dneff(*(Decimal(x) for x in box))["status"]})
    cassini = Q(c["cassini_abs_gamma_minus_one"])
    cassini_beta = mp.iv.sqrt(encloses(cassini/(2*(2-cassini)), cassini/(2*(2-cassini))))
    lifetimes = {}
    for key, years in c["proton_lifetime_years"].items():
        years = Q(years)
        # Rate convention: Gamma=0.1*m_p^5*|C_eff|^2.
        rate_norm = encloses(Q(".095"), Q(".105")) * encloses(PROTON_MASS, PROTON_MASS)**5
        coefficient = 1/mp.iv.sqrt(rate_norm * encloses(years*YEAR_OVER_HBAR,
                                                       years*YEAR_OVER_HBAR))
        result = {"coefficient_GeVminus2_5pct_hadronic": bounds(coefficient)}
        if key.endswith("e_pi"):
            alpha = encloses(Q(".038"), Q(".042"))
            result["unit_overlap_M_X_GeV_5pct"] = bounds(mp.iv.sqrt(alpha/coefficient))
        lifetimes[key] = result
    return {
        "axions": axions,
        "cassini_max_abs_visible_charge": bounds(cassini_beta),
        "three_times_cassini_charge": bounds(3*cassini_beta),
        "proton_coefficient_thresholds": lifetimes,
        "dim5_candidate_filter": matrix.classify_proton_dim5(
            None, None, strict_decimal=True)["status"],
    }


def localized_sm_checks():
    """One LH SM generation on an interval boundary, weak hypercharge Y."""
    # Q, u^c, d^c, L, e^c. Multiplicities include weak and color dimensions.
    y = [Q(1, 6), Q(-2, 3), Q(1, 3), Q(-1, 2), Q(1)]
    weights = [6, 3, 3, 2, 1]
    gauge = {
        "SU3_cubic": 2-1-1,
        "SU3_squared_Y_over_fundamental_index": 2*y[0]+y[1]+y[2],
        "SU2_squared_Y_over_fundamental_index": 3*y[0]+y[3],
        "Y_cubic": sum(w*q**3 for w, q in zip(weights, y, strict=True)),
        "gravity_squared_Y": sum(w*q for w, q in zip(weights, y, strict=True)),
        "SU2_Witten_mod_2": (3+1) % 2,
    }
    # Tr(Y²) in the fundamental of SU(5), Tr(T_a T_b)=delta_ab/2.
    su5 = [Q(-1, 3)]*3+[Q(1, 2)]*2
    normalization = 2*sum(q*q for q in su5)
    assert all(value == 0 for value in gauge.values())
    return {"SM_anomalies_per_generation": {k: str(v) for k, v in gauge.items()},
            "generations_assigned_to_boundary": 3, "SU5_embedding_kY": str(normalization),
            "chiral_index_derived_from_geometry": False, "orthogonal_moduli_spectrum": None}
