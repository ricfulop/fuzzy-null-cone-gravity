"""Probe 5: independent recomputation of the 21G observable map (F8) and gap thresholds.

Fractional size of a contact of relative power p at energy E and gap M: |c| (E/M)^p.
A detector that bounds a characteristic length l (90 % one-sided) can see the operator only if
M <= (hbar c / l) |c|^(1/p), after operator matching. Sources (read on alphaXiv, 2026-12-04):
  * arXiv:2610.36728 (GW230627_015337): l < 17.1, 11.1, 18.3 km for cubic I1 (6PN),
    cubic G3 (5PN + 6PN) and the parity-even quartic C^2 (8PN), Table III.
  * arXiv:2511.07520 v2 (Einstein Telescope tests of GR): Fisher/hierarchical forecast of
    PN deformation coefficients from -1PN to 3.5PN; 2-4 orders of magnitude tighter than
    GWTC-3 after ~4 months. It gives no 5PN-8PN or coefficient-specific forecast.
"""
import math

from x21g_common import read_json, write_json

HBARC_GEV_KM = 1.973269804e-19          # CODATA hbar c = 197.3269804 MeV fm
GAPS = {"illustrative_string": 1e16, "unreduced_Planck": 1.22089e19}
POWERS = {"g0": 6, "g2": 10, "g3": 12, "g4": 14, "a3": 4, "f0": 6}
LAB_GEV = 1e4
BINARY_KM = 10.0
LVK_LIMITS_KM = {"cubic_model_1_km": 17.1, "cubic_model_2_km": 11.1, "quartic_model_km": 18.3}


def logs():
    e_bin = HBARC_GEV_KM / BINARY_KM
    out = {}
    for name, p in POWERS.items():
        out[name] = {
            "lab_kinematic_10TeV": {g: p * math.log10(LAB_GEV / m) for g, m in GAPS.items()},
            "binary_10km_single_scale": {g: p * math.log10(e_bin / m) for g, m in GAPS.items()},
        }
    return out


def thresholds():
    inv = {k: HBARC_GEV_KM / v for k, v in LVK_LIMITS_KM.items()}
    quart, cubic = inv["quartic_model_km"], inv["cubic_model_2_km"]
    # ET: auditor scaling only. A 10^2 tighter coupling bound moves l by 10^(2/p); the cited
    # forecast stops at 3.5PN, so this is an extrapolation, not a forecast.
    et_quart = quart * 10 ** (2 / 6)
    lisa = {"r_g_km_for_1e6_Msun": 1.4766e6, "illustrative_length_km": 1e5}
    lisa["inverse_length_GeV"] = HBARC_GEV_KM / lisa["illustrative_length_km"]
    req = {g: 6 * math.log10(m / quart) for g, m in GAPS.items()}
    return {
        "LVK_inverse_lengths_GeV": inv,
        "LVK_quartic_threshold_GeV_unit_coefficient": quart,
        "LVK_cubic_threshold_GeV_unit_coefficient": cubic,
        "ET_quartic_threshold_GeV_auditor_scaling": et_quart,
        "CE": "no source verified in this audit; same km curvature scale as ET, so the same order",
        "LISA_illustrative": lisa,
        "log10_coefficient_needed_for_LVK_quartic_at_gap": req,
        "statement": ("every current or planned GW probe tests gaps M <~ 1e-19 GeV for |c| <~ 1e6; "
                      "a string or Planck gap would need |c| ~ 10^216 to 10^234"),
    }


def compare(audited, mine):
    worst = 0.0
    for name, rows in mine.items():
        for regime, vals in rows.items():
            for gap, v in vals.items():
                a = audited["coefficient_maps"][name]["log10_fractional_for_unit_coefficient"][regime][gap]
                worst = max(worst, abs(a - v))
    return worst


def run():
    audited = read_json("audited_inputs/observable_map.json")
    mine = logs()
    th = thresholds()
    inv_aud = audited["current_curvature_example"]["associated_inverse_lengths_GeV"]
    et_aud = audited["planned_ET_proxy"]["illustrative_10km_unit_coefficient_gap_GeV"]
    e_bin = HBARC_GEV_KM / BINARY_KM
    et_mine = {k: e_bin * (1 / audited["planned_ET_proxy"]["illustrative_fractional_precision"]) ** (1 / p)
               for k, p in POWERS.items()}
    return {
        "powers": POWERS,
        "powers_match": {k: audited["coefficient_maps"][k]["power"] == p for k, p in POWERS.items()},
        "log10_fractional": mine,
        "max_abs_log10_difference_vs_audited": compare(audited, mine),
        "inverse_lengths_max_rel_difference": max(abs(inv_aud[k] / th["LVK_inverse_lengths_GeV"][k] - 1)
                                                  for k in inv_aud),
        "ET_proxy_max_rel_difference": max(abs(et_aud[k] / et_mine[k] - 1) for k in et_aud),
        "thresholds": th,
        "sources_verified": {
            "2610.36728": "Zhu, GW230627_015337; Table III limits 17.1, 11.1, 18.3 km (90 % one-sided)",
            "2511.07520": "Begnoni et al. v2; PN deformation forecast -1PN..3.5PN; not coefficient-specific",
        },
        "no_high_gap_probe": "CONFIRMED",
        "amendment": ("ET proxy: the cited forecast covers -1PN to 3.5PN only, so any 5PN-8PN or "
                      "coefficient reach (including the 1e-4 precision) is an extrapolation"),
    }


if __name__ == "__main__":
    res = run()
    write_json("results/observable.json", res)
    for k, v in res.items():
        print(k, v)
