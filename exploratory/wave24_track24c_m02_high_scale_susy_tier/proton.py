"""Two-body proton partial widths and single-source diagnostic envelopes."""
import json
from math import exp, log, pi, sqrt
from pathlib import Path

from scipy.integrate import quad

from rge.diagnostics import MZ, SM_INPUTS, qcd_alpha, visible_gauge

OBS = json.loads(Path(__file__).with_name("observables.json").read_text())
HBAR_GEV_S = 6.582119569e-25
SECONDS_IN_YEAR = 31557600
LIMITS = OBS["reinforced_screen_years"]


def phase_space(channel):
    mp = OBS["proton_mass_GeV"]
    m = OBS["meson_mass_GeV"][channel]
    return mp / (32 * pi) * (1 - (m / mp)**2)**2


def tau(channel, amplitudes):
    """Pass a coherent sum per orthogonal spin/lepton channel (m_e=0)."""
    width = phase_space(channel) * sum(abs(a)**2 for a in amplitudes)
    return HBAR_GEV_S / (width * SECONDS_IN_YEAR) if width else None


def amplitude_max(channel, years):
    return sqrt(HBAR_GEV_S / (phase_space(channel) * years * SECONDS_IN_YEAR))


def lattice_max(form_factor):
    central, *errors = OBS["lattice_W0_GeV2"][form_factor]
    normal = sqrt(2) if form_factor.startswith("pi_charged") else 1
    return (abs(central) + sqrt(sum(e**2 for e in errors))) / normal


def leading_qcd_left():
    """One-loop BNV anomalous dimension, five to four to three active quarks.

    Charm is decoupled at 2 GeV for the three-flavor lattice comparison
    with leading (continuous) matching.
    """
    a = SM_INPUTS["alphas"]
    factor = 1.0
    segments = [(MZ, 4.18, 5), (4.18, 2, 4)]
    for high, low, nf in segments:
        a_low = qcd_alpha(high, low, a, nf, loops=1)
        factor *= (a_low / a)**(2 / (11 - 2 * nf / 3))
        a = a_low
    # At this logarithmic order the matching of this light operator at 2 GeV is the identity.
    return factor


def gauge_evolution(ms, sm, weak_coefficient, hypercharge_coefficient):
    """Log-leading SMEFT gauge evolution, then QCD LEFT."""
    mt = SM_INPUTS["mt"]
    def gamma(scale):
        a, b, c = sm(scale)[:3]
        return (4*c + weak_coefficient*b + hypercharge_coefficient*a) / (16*pi**2)

    mz_to_mt, _ = quad(lambda x: gamma(exp(x)), log(MZ), log(mt))
    mt_to_ms, _ = quad(lambda x: gamma(exp(x)), log(mt), log(ms), epsabs=1e-10)
    return exp(mz_to_mt + mt_to_ms) * leading_qcd_left()


def degenerate_dressing(coupling_product, mass):
    """Couplings times m_ino times a zero-momentum equal-mass triangle integral."""
    return coupling_product / (32 * pi**2 * mass)


def proton_diagnostics(ms_points, mstr, prefactor_max):
    legacy = OBS["published_SK90_years"]
    # Two distinct possible contractions of the selected down-squark product.
    one_entry = {"e_pi": "pi_charged_LR", "nu_K": "K_uds_LR"}
    bounds = {}
    for channel, form_factor in one_entry.items():
        bound = amplitude_max(channel, LIMITS[channel])
        bounds[channel] = {"projected_amplitude_bound": bound,
                           "single_LEFT_C6_max_GeV^-2": bound / lattice_max(form_factor),
                           "legacy_single_LEFT_C6_max_GeV^-2": amplitude_max(channel, legacy[channel]) / lattice_max(form_factor)}
    rows = []
    for ms in ms_points:
        _, sm, _, at_ms = visible_gauge(ms, 1)
        A = gauge_evolution(ms, sm, 9 / 2, 11 / 10)
        # qqqℓ Eq. (6): class sum of the three transpositions has eigenvalues 0
        # in the standard representation and +3 in the symmetric representation.
        # Either value is a diagnostic in a projected flavor tensor, not a tower prediction.
        Aq = {name: gauge_evolution(ms, sm, b, 1 / 5)
              for name, b in (("mixed", 3), ("symmetric", 15))}
        # At v_N=MS and W= c N*operator/M*, lambda=c*MS/(sqrt(2)M*).
        # One-entry direct/direct case, no amplitude from any other source.
        contact_models = []
        projected_dim5 = []
        allowed_product = {c: b["single_LEFT_C6_max_GeV^-2"] * ms**2 / A for c,b in bounds.items()}
        wino = degenerate_dressing(at_ms[1], ms)
        for suppression in (mstr, 2.4e18):
            lambda_double_max = prefactor_max * ms / (sqrt(2)*suppression)
            product_max = lambda_double_max**2
            contact_models.append({"Mstar_GeV": suppression, "lambda_prime_times_double_prime_max": product_max,
                                   "bilinear_induced_lambda_prime_max_if_lambda_double_saturates": {
                                       c: limit / lambda_double_max for c, limit in allowed_product.items()},
                                   "lifetime_lower_years": {
                                       c: tau(c, [A * product_max / ms**2 * lattice_max(f)])
                                       for c, f in one_entry.items()}})
            ll = {"e_pi": lattice_max("pi_charged_LL"), "nu_K": lattice_max("K_uds_LL")}
            projected_dim5.append({"Mstar_GeV": suppression, "lower_years_single_unit_wino_contraction": {
                c: tau(c, [Aq["symmetric"] * wino * prefactor_max * W / suppression])
                for c, W in ll.items()}})
        # C6 = (lambda' * conj(lambda''))/m_dR² for unit canonical contraction.
        # Contact basis defined by the single product and the stated lattice W0.
        synthetic = {c: tau(c, [A / ms**2 * lattice_max(f)]) for c, f in one_entry.items()}
        rows.append({"MS_GeV": ms, "A_duql": A, "A_qqql": Aq, "unit_product_years": synthetic,
                     "allowed_single_product": allowed_product,
                     "direct_direct_only": contact_models,
                     "projected_dim5_only": projected_dim5,
                     "degenerate_wino_dressing_GeV^-1": float(wino),
                     "degenerate_higgsino_factor_for_yt_yb_GeV^-1":
                         float(degenerate_dressing(2 * sqrt(at_ms[3] * at_ms[4]), ms))})
    return {"bounds": bounds, "rows": rows,
            "lower_envelope_direct_direct_only_years": {c:[
                min(r["direct_direct_only"][i]["lifetime_lower_years"][c] for r in rows)
                for i in (0,1)] for c in one_entry},
            "physical_lower_envelope_years": dict.fromkeys(one_entry),
            "physical_upper_envelope_years": dict.fromkeys(one_entry)}
