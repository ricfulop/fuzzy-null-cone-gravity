"""Closed-form diagnostics for the frozen compactification benchmarks."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import exp, pi, sqrt
from pathlib import Path

from verdict import FAMILIES, HYPERBOLIC, decide


ROOT = Path(__file__).resolve().parent
PLANCK = 2.435e18
G_BBN = 10.75
BBN_MEV = 4.1
DELTA_NEFF = 0.2772
B_DARK = 7 * DELTA_NEFF / (43 + 7 * DELTA_NEFF)
RC_CONTROL = 5.0
R4_TOL = 1e-2
KK_MEV = 5.112
GUT_GEV = 3.29e15
EW_GEV = 246.22


def topology():
    # Affine involutions of Joyce Example 2.1. Store shifts in half-periods.
    signs = ({4, 5, 6, 7}, {2, 3, 6, 7}, {1, 3, 5, 7})
    shifts = (set(), {6}, {5, 7})
    counts = [
        sum(all(len(set(axes) & mask) % 2 == 0 for mask in signs)
            for axes in combinations(range(1, 8), degree))
        for degree in range(8)
    ]
    fixed = []
    for selected in product((0, 1), repeat=3):
        if not any(selected):
            continue
        neg, half = set(), set()
        for active, mask, shift in zip(selected, signs, shifts):
            if active:
                neg ^= mask
                half ^= shift
        fixed.append({
            "element": "".join(letter for letter, active in zip("abc", selected) if active),
            "fixed_tori_on_cover": 0 if half - neg else 2**len(neg),
        })
    # Mod out the four distinct tori permuted by the two other generators.
    tori = sum(row["fixed_tori_on_cover"] for row in fixed) // 4
    mixed = [{"ell": k, "b2": 8+k, "b3": 47-k} for k in range(9)]
    return {
        "invariant_betti": counts,
        "fixed_sets": fixed,
        "singular_tori": tori,
        "unresolved_a1_gauge_rank_in_product_limit": tori,
        "resolved_b2": counts[2] + tori,
        "resolved_b3": counts[3] + 3*tori,
        "mixed_resolution_betti": mixed,
        "sm_weyl": 3*(10+5+1),
        "z2_su5_wilson_line": [1, 1, 1, -1, -1],
        "centralizer_dimension": 3**2 + 2**2 - 1,
        "centralizer_rank": 4,
        "odd_character_higgs_fundamental_invariant_components": 2,
        "condensate_charge_rank": 2,
        "untouched_axion_directions_if_only_two_charge_vectors": [counts[3]+3*tori-2, 39-2, 47-2],
        "associative_count_lower_bound_from_b3": None,
    }


def grav_reheat(mass, dark=0):
    gamma = mass**3 / (8*pi*PLANCK**2)
    return 1000 * (90/(pi**2*G_BBN))**0.25 * (1-dark)**0.25 * sqrt(gamma*PLANCK)


def g2(b):
    stability = b["stability"]
    mass32 = stability["m32_TeV"]
    mass_ratio = sqrt(stability["m2_norm_threshold_over_m32_squared"])
    mlight = 1000*mass32*mass_ratio
    tref = grav_reheat(mlight)
    q0 = (BBN_MEV/tref)**2
    m_bbn = mlight*q0**(1/3)
    m32_bbn = m_bbn/(mass_ratio*1000)
    s, t = map(float, b["racetrack_fields_and_A2"][:2])
    volume = s**(1/3)*t**2
    md = PLANCK/sqrt(2*volume)
    base_tol = stability["observed_cc_over_m32_squared_M4_squared"]
    real_slope = b["response"][0]["dV_over_m32_squared_M4_squared"]
    kahler_slope = b["response"][2]["dV_over_m32_squared_M4_squared"]
    rows = []
    for m32 in [mass32, 104., 500., 1000., m32_bbn, 5000.]:
        scale = m32/mass32
        mass = 1000*m32*mass_ratio
        temp = grav_reheat(mass)
        q = (BBN_MEV/temp)**2
        # Baseline gravity width has dark fraction d0. The portal itself is visible.
        portal = {}
        for dark0 in (0, 0.5, 1):
            q_reheat = (dark0 + sqrt(dark0**2 + 4*q**2))/2
            q_min = max(q_reheat, dark0/B_DARK)
            portal[str(dark0)] = PLANCK/sqrt(q_min-1) if q_min>1+1e-14 else None
        rows.append({
            "m32_TeV": m32,
            "m_light_TeV": mass/1000,
            "gravity_reheat_MeV_visible_only": temp,
            "gravity_reheat_MeV_at_dark_cap": grav_reheat(mass, B_DARK),
            "width_factor_at_dark_cap": q/sqrt(1-B_DARK),
            "independent_f_max_GeV_at_dark_cap": PLANCK*(1-B_DARK)**0.25 / sqrt(q),
            "extra_visible_portal_f_max_GeV_by_gravity_dark_fraction": portal,
            "visible_only_anomaly_f_a_max_over_couplings_GeV": PLANCK/sqrt(q*32*pi*pi),
            "common_W_amplitude_multiplier": scale,
            "effective_hidden_scale_GeV_C_equal_1": (m32*1000*PLANCK**2)**(1/3),
            "max_real_M2_A_after_hypothetical_CC_retune": base_tol/abs(real_slope)/scale,
            "max_Kahler_c_after_hypothetical_CC_retune": base_tol/abs(kahler_slope)/scale**2,
            "CP_sample_A_crossing_interval_if_only_condensates_rescaled": [1.28078*scale, 1.28080*scale],
        })
    return {
        "mass_ratio": mass_ratio,
        "mlight_reference_TeV": mlight/1000,
        "gravity_reheat_MeV": tref,
        "maximum_dark_fraction_at_BBN": B_DARK,
        "minimum_width_multiple": q0,
        "width_multiple_at_dark_cap": q0/sqrt(1-B_DARK),
        "gravity_only_mass_min_TeV": m_bbn/1000,
        "gravity_only_m32_min_TeV": m32_bbn,
        "gravity_only_m32_at_dark_cap_min_TeV": m32_bbn/(1-B_DARK)**(1/6),
        "gravity_only_m32_min_TeV_for_saxion_ratio_1p96": (m_bbn/1000)/1.96,
        "gauge_portal_f_over_coupling_GeV": PLANCK/sqrt((q0-1)*32*pi*pi),
        "bare_M2_action": 2*pi*s,
        "bare_M2_suppression": exp(-2*pi*s),
        "trial_V7": volume,
        "trial_M11_GeV_ell_D_convention": md,
        "trial_isotropic_KK_GeV": md/volume**(1/7),
        "ranks_N": [8, 10, 11, 13, 15],
        "illustrative_hidden_Lambda_i_over_matching_scale": [
            exp(-2*pi*f/(3*n)) for f,n in zip((2*s+t,2*s+t,s+t,s+t,s+t),(8,10,11,13,15))
        ],
        "rows": rows,
    }


def hyperbolic(b):
    h = b["hyperbolic"]
    r0, ell0 = h["reference_radius"], h["reference_ell"]
    kk0 = PLANCK/(sqrt(2)*ell0**4.5)
    sp0 = (PLANCK**2*kk0**7)**(1/9)
    kk_cut = KK_MEV*1e-12
    r4_base = h["warped_tip_at_reference"]["warped_pure_r4_over_abs_R11"]
    r4_min = r0*(r4_base/R4_TOL)**(1/33)

    # Analytic conservative volume floor for the specified regular cap only.
    cap_coefficient = float(Fraction(3,64000))

    def sample(rc):
        q = rc/r0
        scale = q**5.5
        return {
            "r": rc,
            "m_KK_GeV_at_unit_vw": kk0/q**24.75,
            "species_GeV_at_unit_vw": sp0/q**19.25,
            "vw_max_KK": (kk0/kk_cut)**2/q**49.5,
            "vw_max_EW": (sp0/EW_GEV)**2/q**38.5,
            "vw_max_GUT": (sp0/GUT_GEV)**2/q**38.5,
            "local_R4_over_EH": r4_base/q**33,
            "short_circle_loop_power_count": rc**-9,
            "flux_per_v7_continuous": h["reference_N7_over_v7"]*q**33,
            "cap_flux_ratio_fixed_periods": scale**(21/11),
            "vw_min_regular_product_cap": cap_coefficient*(rc/(ell0*scale))**5,
        }

    return {
        "r0": r0, "ell0": ell0,
        "kk0_GeV": kk0, "species0_GeV": sp0,
        "GUT_GeV": GUT_GEV, "EW_GeV": EW_GEV, "KK_meV": KK_MEV,
        "Lee_exact_conversion_meV": 197.3269804/38.6,
        "R4_ref": r4_base, "R4_trial_tolerance": R4_TOL,
        "r_min_local_R4_with_extrapolation": r4_min,
        "short_circle_diagnostic_r_min": RC_CONTROL,
        "per_unit_vw_r_max": {
            "Lee": r0*(kk0/kk_cut)**(1/24.75),
            "GUT": r0*(sp0/GUT_GEV)**(1/19.25),
            "EW": r0*(sp0/EW_GEV)**(1/19.25),
        },
        "species_KK_ceiling_crossing_r": {
            tag:r0*(kk0*threshold/(kk_cut*sp0))**(2/11)
            for tag, threshold in (("GUT",GUT_GEV),("EW",EW_GEV))
        },
        "log_plane_slopes": {"Lee": -49.5, "species": -38.5, "R4": -33},
        "at_r5": sample(RC_CONTROL),
        "at_r0": sample(r0),
        "samples": [sample(x) for x in (r4_min, 1, r0, 2, 3, RC_CONTROL, 7, 10)],
        "w_window": [str(Fraction(9,7)), "3"],
        "R4_trial_radion_window": "(81+45t)/63 < w < 3+t, w>0, 9+21w+15t>0",
        "regular_cap_diagnostic": {
            "minimum_warp_factor_u": 0.01,
            "radial_depth_in_curvature_units": 0.1,
            "torus_systole_over_Rc_min": 1,
            "conservative_volume_coefficient": str(Fraction(3,64000)),
            "cap_floor_to_GUT_ceiling_ratio_at_r5":
                sample(RC_CONTROL)["vw_min_regular_product_cap"]/sample(RC_CONTROL)["vw_max_GUT"],
            "floor_to_species_ceiling_radius_power": 16,
        },
        "physical_plane_projected_region": None,
    }


def calculate():
    b = json.loads((ROOT/"benchmark.json").read_text())
    closed = dict.fromkeys((*FAMILIES,HYPERBOLIC), False)
    return {
        "verdict": decide([], closed),
        "audited_compact_constructive_candidates": [],
        "proven_full_route_closures": closed,
        "baseline": "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb",
        "gravity": "LINK1-CONDITIONAL",
        "gate5_credit": "OPEN",
        "fabricated_proxy_spectrum_used": False,
        "compute": {"local_single_thread": True, "cloud_spend_dollars": 0, "cloud_runs": 0},
        "topology": topology(),
        "g2": g2(b),
        "hyperbolic": hyperbolic(b),
    }


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, sort_keys=True, allow_nan=False))
