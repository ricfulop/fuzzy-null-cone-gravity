"""Closed-form reductions and sourced benchmarks for the flat five-dimensional interval."""

from itertools import combinations_with_replacement
from math import cos, exp, expm1, log, log1p, pi, sin, sinh, sqrt, tan

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import zeta

HBARC_EV_UM = 0.1973269804
HBAR_GEV_S = 6.582119569e-25
MP_GEV = 2.435e18
C_CASIMIR = float(3 * zeta(5) / (128 * pi**6))
LAMBDA_OBS_EV4 = (2.25e-3) ** 4
CASSINI_LIMIT = 2.3e-5
SOLAR_RADII_UM = 6.957e14
G_STAR = 75.75
OCCUPIED_PHOTON_CHANNEL_COUPLING = 2  # c_n squared for a flat-interval endpoint
MU_PREFACTOR = 0.1056583755**3 * 246.22**2 / (8 * pi * (HBAR_GEV_S / 2.1969811e-6))
PROTON_WIDTH_LIMIT = HBAR_GEV_S / (2.4e34 * 31557600)
PROTON_COEFFICIENT_LIMIT = sqrt(PROTON_WIDTH_LIMIT / (0.1 * 0.93827208816**5))

STELLAR_RADIUS_M = {
    "SN1987A_HR_bremsstrahlung": 490.0,
    "SN1987A_Hardy_17p8_bremsstrahlung": 300.0,
    "SN1987A_Hardy_17p8_combined_pion_a": 1 / (1 / 300 + 1 / 360 + 1 / 96000),
    "SN1987A_Hardy_25_combined_pion_b": 1 / (1 / 83 + 1 / 12 + 1 / 4600),
    "EGRET_all_SN_HR_long_lived": 4.9,
    "EGRET_RXJ1856_HR_long_lived": 16.0,
    "PSRJ0953_heat_HR_long_lived": 8.3,
}


def interval_scales(radius_um):
    gap_gev = HBARC_EV_UM / radius_um * 1e-9
    return gap_gev, (MP_GEV**2 * gap_gev / pi) ** (1 / 3)


def cassini_screen():
    # Constant-coupling Yukawa PPN at the solar limb, used as a length-scale diagnostic.
    suppression = CASSINI_LIMIT / ((2 - CASSINI_LIMIT) / 3)
    return -log(suppression) * HBARC_EV_UM / SOLAR_RADII_UM


def diagonal_interval_casimir(radius_inv_ev, mass_ev, phase, fermion):
    """Nonlocal one-loop Jordan energy of one free real polarization."""
    gap_ev = 1 / radius_inv_ev
    sign = 1 if fermion else -1
    if mass_ev == 0 and phase == 0:
        return sign * C_CASIMIR * gap_ev**4
    first_argument = 2 * pi * mass_ev * radius_inv_ev
    # 512 terms also resolve the massless cases with a tail O(512^-4).
    total = 0.0
    for winding in range(1, 513):
        x = first_argument * winding
        if x > 740:
            break
        total += cos(2 * pi * winding * phase) * exp(-x) * (1 + x + x*x/3) / winding**5
    return sign * 3 / (128 * pi**6) * gap_ev**4 * total


def dirac_boundary_casimir(radius_inv_ev, a_ev):
    """One exact massless bulk Dirac plus boundary active Weyl winding determinant."""
    scaled_a = 2 * pi * radius_inv_ev * a_ev

    def integrand(x):
        reflection = (scaled_a - x) / (scaled_a + x)
        return x**3 * log1p(reflection * exp(-x))

    return -quad(integrand, 0, 100, epsabs=1e-11, epsrel=1e-11)[0] / (
        4 * pi**2 * (2 * pi * radius_inv_ev)**4
    )


def flat_dirichlet_energy(length, mass, lower_value, upper_value):
    """Jordan energy of a free bulk scalar with stiff Dirichlet values."""
    if mass == 0:
        return (upper_value - lower_value)**2 / (2 * length)
    x = mass * length
    if x > 350:
        return mass / 2 * (lower_value**2 + upper_value**2)
    difference = upper_value - lower_value
    numerator = difference**2 + 2 * (lower_value**2 + upper_value**2) * sinh(x/2)**2
    return mass / 2 * numerator / sinh(x)


def casimir_mass_bound(gap_ev):
    # 5 gravitational, 12 neutrino and at most 8 gravitino free bulk polarizations.
    # Bounds evaluated at b=1 with constant 5D masses/couplings and a b^-2 brane term.
    potential_bound = 25 * C_CASIMIR * gap_ev**4
    return sqrt(16 * potential_bound) / (MP_GEV * 1e9)


def yukawa_coefficient(radius_um, separation_um, strength):
    return strength / expm1(separation_um / radius_um)


def torque_tail_bound(radius_um, min_separation_um, last_mode, strength):
    # Bound the force correction pointwise before integration over mass elements.
    t = min_separation_um / radius_um
    q = exp(-t)
    first = last_mode + 1
    return strength * q**first * ((1 + first * t) / (1 - q) + t * q / (1 - q)**2)


def emission_geometry():
    def kernel(mu):
        return sqrt(1 - mu * mu) * (19 / 18 + 11 * mu**2 / 9 + 2 * mu**4 / 9)

    def trapped(power):
        def radial(r):
            lower = 1 - 0.1139 * (3 - r * r) / 2
            return 3 * r * r * quad(lambda mu: mu**power * kernel(mu), lower, 1)[0]

        return quad(radial, 0, 1)[0]

    def thermal(power, minimum):
        return quad(lambda x: x**power * exp(-x) / (1 + exp(-x)), minimum, 100)[0]

    return {
        "g1f1": 25 * pi**3 / 432,
        "trap_number_fraction": trapped(0) / (25 * pi / 72),
        "I1_Emin100_at_T30": trapped(4) * thermal(3, 200 / 30),
        "J1": trapped(4) * thermal(4, 0),
    }


def stellar_at_radius(radius_um, geometry):
    rt = radius_um * 0.03 / (HBARC_EV_UM * 1e-9)
    # Match the covering-circle sums: half the massive multiplicity times a factor
    # two in each massive coupling squared for a source at the interval endpoint.
    return {
        "SN_Q_erg_g_s_at_30MeV": geometry["g1f1"] * rt * 2.35e16 / 3e14,
        "SN_discrete_to_continuum_relative_error_ceiling": (
            2 * 5 * log(2) / (rt * geometry["g1f1"])
        ),
        "NS_Egamma_gt_100MeV_flux_cm2_s_at_123pc": (
            6.3e-24 * 2 * rt * geometry["I1_Emin100_at_T30"] / 0.123**2
        ),
        "NS_heat_Lsun": 4.53e-18 * 2 * rt * 0.149 * geometry["J1"],
    }


def freeze_in_coefficient(gap_gev):
    # Integrate the GMOV continuum source with constant g*=g*s and conserved entropy.
    # int_0^inf x^6 K_1(x) dx = 384. This returns Omega h^2 / Ti^3 before decays.
    yield_prefactor = (
        56 * 384 / (128 * pi**3)
        * 45 / (2 * pi**2 * G_STAR)
        * sqrt(90 / (pi**2 * G_STAR)) / (3 * MP_GEV * gap_gev)
    )
    return yield_prefactor * 2891.2 / 1.05375e-5


def d_wave_ratio(parent_gev, q_value_gev):
    # Eq. (22) of Langhoff for comparable daughters sharing the remaining mass.
    reduced_mass = (parent_gev - q_value_gev) / 4
    x = reduced_mass / parent_gev
    f = (1 - x) * (1 - 3 * x + 4 * x**2 - x**3)
    return 8 * f / (7 * (1 - x)**2) * (q_value_gev / reduced_mass)**2


def photon_lifetime(mass_gev):
    return HBAR_GEV_S * 80 * pi * MP_GEV**2 / (OCCUPIED_PHOTON_CHANNEL_COUPLING * mass_gev**3)


def neutrino_mixing(gap_ev, target_ev):
    eigenvalue = target_ev / gap_ev
    if eigenvalue >= 0.5:
        return {"target_ev": target_ev, "attainable": False, "first_excited_active_weight": None}
    xi2 = eigenvalue * tan(pi * eigenvalue) / pi
    first_excited = brentq(
        lambda y: y * sin(pi * y) - pi * xi2 * cos(pi * y), 1, 1.5
    )
    weight = 2 / (1 + pi**2 * xi2 + first_excited**2 / xi2)
    return {"target_ev": target_ev, "attainable": True, "first_excited_active_weight": weight}


# Left-handed Weyl multiplets, with hypercharge and baryon number scaled to integers.
FIELDS = ("Q", "u", "d", "L", "e", "N")
MULTIPLICITY = (6, 3, 3, 2, 1, 1)
Y6 = (1, -4, 2, -3, 6, 0)
B3 = (1, -1, -1, 0, 0, 0)
DISCRETE = {
    "baryon_triality": (3, (0, 2, 1, 2, 2, 0), 1),
    "proton_hexality": (6, (0, 1, 5, 4, 1, 3), 5),
}


def discrete_audit():
    result = {}
    for name, (order, charges, higgs_charge) in DISCRETE.items():
        q, u, d, ell, e, n = charges
        linear = 3 * sum(m * charge for m, charge in zip(MULTIPLICITY, charges))
        cubic = 3 * sum(m * charge**3 for m, charge in zip(MULTIPLICITY, charges))
        residues = {
            "su3_index2": 3 * (2 * q + u + d) % order,
            "su2_index2": 3 * (3 * q + ell) % order,
            "linear_gravity_mod_order": linear % order,
            "integer_y2_z": 3 * sum(m * y**2 * z for m, y, z in zip(MULTIPLICITY, Y6, charges)) % order,
            "integer_y_z2": 3 * sum(m * y * z**2 for m, y, z in zip(MULTIPLICITY, Y6, charges)) % order,
            "spin_z_cubic": ((order + 1) * (order + 2) * cubic) % (6 * order),
            "spin_z_linear": 2 * linear % order,
        }
        # Check the complete integer-charge identity on generators, including H.
        # For hexality the order-three subgroup reverses the triality generator.
        orientation = 1 if order == 3 else -1
        assert all((3 * z - orientation * (y - b)) % 9 == 0
                   for y, b, z in zip((*Y6, 3), (*B3, 0), (*charges, higgs_charge)))
        assert not any(residues.values())
        result[name] = {
            "order": order, "charges": dict(zip((*FIELDS, "H"), (*charges, higgs_charge))),
            "s1": linear, "s3": cubic, "residues": residues,
            "qqql_charge": (3 * q + ell) % order,
            "six_quark_charge": (2 * (u + 2 * d)) % order,
            "dirac_neutrino_yukawa_charge": (ell + higgs_charge + n) % order,
            "weinberg_charge": (2 * (ell + higgs_charge)) % order,
            "sterile_majorana_charge": 2 * n % order,
        }

    # Continuous 3(B-L) charges include one conjugate sterile zero mode per generation.
    # Mixed Abelian sums use integral hypercharge.
    charges_bl = (1, -1, -1, -3, 3, 3)
    q, u, d, ell, _, _ = charges_bl
    result["b_minus_l"] = {
        "su3_index2": 3 * (2 * q + u + d),
        "su2_index2": 3 * (3 * q + ell),
        "linear": 3 * sum(m * z for m, z in zip(MULTIPLICITY, charges_bl)),
        "cubic": 3 * sum(m * z**3 for m, z in zip(MULTIPLICITY, charges_bl)),
        "integer_y2_bl": 3 * sum(m * y**2 * z for m, y, z in zip(MULTIPLICITY, Y6, charges_bl)),
        "integer_y_bl2": 3 * sum(m * y * z**2 for m, y, z in zip(MULTIPLICITY, Y6, charges_bl)),
        "qqql_charge": 3 * q + ell,
    }
    return result


def operator_scan():
    # Overcount gauge-singlet Lorentz scalars by imposing only hypercharge and an
    # even number of Weyl factors. Derivatives and field strengths have B=Y=q=0.
    charges = [(y, b, z) for y, b, z in zip(Y6, B3, DISCRETE["baryon_triality"][1])]
    signed = charges + [tuple(-v for v in item) for item in charges]
    rows = {}
    for ceiling in range(6, 10):
        tested = 0
        allowed_baryon_violation = 0
        for count in range(2, 2 * ceiling // 3 + 1, 2):
            for fields in combinations_with_replacement(signed, count):
                y, baryon, charge = map(sum, zip(*fields))
                if not baryon or abs(y) % 3 or abs(y) // 3 + 3 * count // 2 > ceiling:
                    continue
                tested += 1
                if (charge - y // 3) % 3 == 0:
                    allowed_baryon_violation += 1
        rows[str(ceiling)] = {"baryon_violating_hypercharge_neutral_patterns": tested,
                              "triality_neutral_patterns": allowed_baryon_violation}
    return rows
