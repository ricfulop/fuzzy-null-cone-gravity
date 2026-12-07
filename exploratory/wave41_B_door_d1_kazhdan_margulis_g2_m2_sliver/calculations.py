"""Deterministic geometry, spin and character calculations for Door D1."""

from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, lcm

import mpmath as mp

from verdict import DESIGN, KEYS, classify


def determinant(u, v):
    return u[0] * v[1] - u[1] * v[0]


def character_order(rows, target):
    """Order of the target in Z² modulo the comparison rows. None means infinite."""
    index = gcd(*(determinant(u, v) for u, v in combinations(rows, 2)))
    if index:
        augmented = gcd(index, *(determinant(row, target) for row in rows))
        return index // augmented
    nonzero = next((row for row in rows if any(row)), None)
    if nonzero is None:
        return 1 if not any(target) else None
    if determinant(nonzero, target):
        return None
    coordinate = 0 if nonzero[0] else 1
    step = gcd(*(row[coordinate] for row in rows))
    return step // gcd(step, target[coordinate])


def selection(condensates, yukawas=(), non_r=False):
    """Rows carry effective rational characters in the two shift variables."""
    phases = [tuple(Fraction(q, n) for q in row) for row, n in condensates]
    phases.extend(tuple(map(Fraction, row)) for row in yukawas)
    reference = (Fraction(0), Fraction(0)) if non_r else phases[0]
    scale = lcm(*(x.denominator for row in phases for x in row))
    rows = [tuple(int(scale * (a - b)) for a, b in zip(row, reference)) for row in phases]
    targets = [tuple(int(scale * (e - b)) for e, b in zip(unit, reference))
               for unit in [(1, 0), (0, 1)]]
    return [character_order(rows, target) for target in targets]


def spin_system(dimension, loops):
    """Each row encodes the mod-2 class and the required change from reference spin."""
    pivots = {}
    for mask, rhs in loops:
        while mask:
            pivot = mask.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = (mask, rhs)
                break
            known, value = pivots[pivot]
            mask ^= known
            rhs ^= value
        if not mask and rhs:
            return 0, None
    witness = 0
    for _, (mask, rhs) in sorted(pivots.items()):
        if bool((mask & witness).bit_count() % 2) != bool(rhs):
            witness |= 1 << (mask.bit_length() - 1)
    return 2 ** (dimension - len(pivots)), witness


def scale_values(radius, volume, r0):
    """Use the frozen local radius scaling and an imposed one-mode KK coefficient."""
    m4 = mp.mpf("2.435e18")
    ell = 221 * (radius / r0) ** (mp.mpf(11) / 2)
    c7 = 1 / (840 * mp.pi**4)
    lee = mp.mpf("1.973269804e-16") / mp.mpf("38.6e-6")
    weyl_one = m4 * 2 ** (-mp.mpf(7) / 18) * ell ** (-mp.mpf(7) / 2)
    kk_one = m4 / (mp.sqrt(2) * ell ** (mp.mpf(9) / 2))
    return {
        "radius": radius,
        "ell_in_action_units": ell,
        "kk_unit_coefficient_at_vw_1_gev": kk_one,
        "lee_single_alpha_1_gev": lee,
        "lee_unit_coefficient_vw_ceiling": (kk_one / lee) ** 2,
        "legacy_ew_vw_ceiling": (weyl_one / mp.mpf("246.22")) ** 2,
        "legacy_gut_vw_ceiling": (weyl_one / mp.mpf("3.29e15")) ** 2,
        "weyl_ew_volume_threshold": (weyl_one / c7**(mp.mpf(1) / 9) / mp.mpf("246.22")) ** 2,
        "weyl_gut_volume_threshold": (weyl_one / c7**(mp.mpf(1) / 9) / mp.mpf("3.29e15")) ** 2,
        "weyl_ceiling_gev": weyl_one / c7**(mp.mpf(1) / 9) / mp.sqrt(volume),
        "local_action_scale_ceiling_gev": m4 / (mp.sqrt(2 * volume) * ell**(mp.mpf(7) / 2)),
    }


def evaluate():
    mp.mp.dps = 75
    rho = 1 / (432 * mp.pi**2)
    ball = 16 * mp.pi**3 / 15 * mp.quad(lambda t: mp.sinh(t)**6, [0, rho])
    inradius = 1 / (10 * mp.pi**6)
    inradius_ball = 16 * mp.pi**3 / 15 * mp.quad(lambda t: mp.sinh(t)**6, [0, inradius])
    cusp = mp.pi**3 / 2304
    # Conservative floor of the printed prefactor in Theorem 0.1.
    aw = 360 * mp.pi / (65**14 * factorial(13)) * mp.quad(
        lambda t: mp.sin(t)**27, [0, mp.mpf("0.08") * mp.sqrt(65)]
    )
    r0 = mp.mpf("1.3632491951")
    ball_fill = ball / 2
    core_fill = cusp / 2
    ball_values = scale_values(mp.mpf(5), ball_fill, r0)
    core_values = scale_values(mp.mpf(5), core_fill, r0)
    m4 = mp.mpf("2.435e18")
    threshold = mp.mpf("0.0041")
    bbn = (threshold * mp.sqrt(8 * mp.pi * m4) *
           (mp.pi**2 * mp.mpf("10.75") / 90)**(mp.mpf(1) / 4))**(mp.mpf(2) / 3)
    base_mass = mp.mpf("81746.92")
    light_ratio = mp.mpf("3066.942") / base_mass
    gravitino = bbn / light_ratio
    amplitude = gravitino / base_mass
    w40 = [((2, 1), 10), ((1, 1), 11), ((1, 1), 13), ((1, 1), 15)]
    algebraic = [((4, 0), 2), ((0, 4), 2)]
    spin_cases = {
        "independent": [(1, 1), (2, 1), (4, 1), (8, 1)],
        "linked_consistent": [(1, 1), (2, 0), (3, 1)],
        "linked_conflict": [(1, 1), (2, 0), (3, 0)],
        "null_conflict": [(0, 1)],
    }
    evidence = dict.fromkeys(sorted(KEYS), False)
    return {
        "verdict": classify(evidence),
        "evidence": evidence,
        **{key: DESIGN[key] for key in ("link1", "gate5_credit", "fabricated_proxy_spectrum_used")},
        "geometry": {
            "kellerhals_displacement": 2 * rho,
            "ball_floor_unit_curvature": ball,
            "kellerhals_inradius_ball_floor": inradius_ball,
            "embedded_ball_half_volume_floor": ball_fill,
            "single_toral_cusp_floor": cusp,
            "retained_core_half_volume_floor": core_fill,
            "adeboye_wei_conservative_formula_floor": aw,
            "phase_space_coefficient_per_polarization": 1 / (840 * mp.pi**4),
            "ball_at_r5": ball_values,
            "core_at_r5": core_values,
            "ball_umin_for_excluding_1e-35": mp.mpf("1e-35") / ball_fill,
            "core_umin_for_excluding_1e-35": mp.mpf("1e-35") / core_fill,
            "core_optical_volume_at_vw_1e-35_lower": core_fill**(mp.mpf(9) / 2) * mp.mpf("1e-35")**(-mp.mpf(7) / 2),
            "r5_benchmark_legacy_kk_gev": core_values["kk_unit_coefficient_at_vw_1_gev"] / mp.sqrt(mp.mpf("1e-35")),
            "fixed_profile_radii": [scale_values(mp.mpf(r), core_fill, r0) for r in (5, 6, 8, 10)],
        },
        "spin": {name: spin_system(4, rows) for name, rows in spin_cases.items()},
        "selection": {
            "w40_with_free_meson_phase": selection(w40),
            "w40_non_r": selection(w40, non_r=True),
            "nonunimodular_with_neutral_yukawa": selection(algebraic, [(0, 0)]),
            "nonunimodular_with_unit_yukawa": selection(algebraic, [(1, 0)]),
            "nonunimodular_non_r": selection(algebraic, non_r=True),
            "nonunimodular_without_yukawa": selection(algebraic),
            "examples": [
                {"n": n, "r": selection([((4, 0), n), ((0, 4), 2), ((0, 4), 4)]),
                 "non_r": selection([((4, 0), n), ((0, 4), 2), ((0, 4), 4)], non_r=True)}
                for n in range(2, 21)
            ],
        },
        "bbn": {
            "gravity_only_decaying_mass_gev": bbn,
            "gravity_only_gravitino_mass_gev": gravitino,
            "scale_multiplier": amplitude,
            "real_m2_tolerance": mp.mpf("3.686e-89") / amplitude,
            "kahler_tolerance": mp.mpf("1.012e-91") / amplitude**2,
            "real_stability_crossing_low": mp.mpf("1.28078") * amplitude,
            "real_stability_crossing_high": mp.mpf("1.28080") * amplitude,
        },
    }
