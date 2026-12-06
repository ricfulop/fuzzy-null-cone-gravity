"""L1-f: Wilson-coefficient observable map for the Link 1 coefficients, computed from certificates.

Inputs: the certified window bounding boxes (largest |g_k| Link 1 allows), the certified
inner box (sizes Link 1 always admits), the lambda window, and the GW230627 limits of
arXiv:2610.36728 (Table III, verified on alphaXiv in this track). The gap follows from
lambda = G_N M_gap^2 with the unreduced Planck mass.

Threshold rule (21G/X21G, schematic, subject to operator matching and EFT validity): a
curvature bound at length l can bite on a coefficient of mass power p only if
M_gap <= (hbar c / l) |c|^(1/p).
"""
import math

import common24e as c

HBAR_C_GEV_M = 1.973269804e-16
M_PLANCK_GEV = 1.22089e19
LVK = {  # arXiv:2610.36728 Table III, GW230627_015337, one-sided 90% limits
    "cubic_I1_beta1_6PN": 17.1,
    "cubic_G3_beta2_5PN": 11.1,
    "quartic_C2_beta3_8PN": 18.3,
}
OPERATORS = {"g0": ("R^4", "constant MHV contact"),
             "g2": ("D^4 R^4", "(s^2+t^2+u^2) MHV contact"),
             "g3": ("D^6 R^4", "stu MHV contact"),
             "g4": ("D^8 R^4", "(s^2+t^2+u^2)^2 MHV contact")}
LAB_ENERGY_GEV = 1.0e4
BINARY_LENGTH_KM = 10.0
SOURCES = {
    "2610.36728": {"verified": True, "via": "alphaXiv",
                   "content": "T. Zhu, GW230627_015337: Table III one-sided 90% limits l < 17.1 km (beta1, 6PN), 11.1 km (beta2, 5PN), 18.3 km (beta3, quartic C^2, 8PN)"},
    "2103.12728": {"verified": True, "via": "alphaXiv",
                   "content": "Bern-Kosmopoulos-Zhiboedov eq. F35: pure-GR double-minus one loop with IR pole (2/eps)(1/stu) sum x log(-x/mu^2), soft double logs 2/(stu)(u Lt Ls + t Ls Lu + s Lt Lu) and the hard polynomial terms; the paper does not analyse massless loops in its islands"},
    "1502.06698": {"verified": True, "via": "alphaXiv",
                   "content": "D'Hoker-Green-Vanhove eq. 2.9: tree 3/sigma3 + 2 zeta3 + zeta5 sigma2 + (2/3) zeta3^2 sigma3 + (1/2) zeta7 sigma2^2, sigma3 = 3 stu (PC3 control and the T6 tree)"},
}


def inverse_length_gev(km):
    return HBAR_C_GEV_M / (km * 1e3)


def gap_gev(lam):
    return math.sqrt(float(lam)) * M_PLANCK_GEV


def run():
    boxes = c.read_json("certificates/bounding_boxes.json")["boxes"]
    inner = c.read_json("certificates/inner_box.json")
    lam_lo, lam_hi = c.LAMBDA_PIECES[0][0], c.LAMBDA_PIECES[-1][1]
    gaps = {"lambda_lo": gap_gev(lam_lo), "lambda_hi": gap_gev(lam_hi)}
    inv = {k: inverse_length_gev(v) for k, v in LVK.items()}
    quartic = inv["quartic_C2_beta3_8PN"]
    binary_scale = inverse_length_gev(BINARY_LENGTH_KM)
    cmap = {}
    for k, name in enumerate(c.CONTACTS):
        p = c.MASS_POWERS[k]
        hmax = max(float(b["half_widths_float"][k]) for b in boxes.values())
        inner_size = {piece: float(c.Q(inner["r"][k]) / hi) for piece, (lo, hi) in
                      zip(boxes, c.LAMBDA_PIECES)}
        bite_unit = quartic
        bite_max = quartic * hmax ** (1.0 / p)
        frac = {}
        for label, scale in (("lab_10TeV", LAB_ENERGY_GEV), ("binary_10km", binary_scale)):
            frac[label] = {g: p * math.log10(scale / gaps[g]) for g in gaps}
        cmap[name] = {
            "operator": OPERATORS[name][0], "amplitude_basis": OPERATORS[name][1], "mass_power": p,
            "dimensionful": f"8 pi G g/M_gap^{p} multiplies the {OPERATORS[name][1]} (stripped units)",
            "link1_outer_max_abs": hmax,
            "link1_inner_half_width_by_piece": inner_size,
            "log10_fractional_correction_unit_coefficient": frac,
            "max_gap_where_LVK_quartic_could_bite_GeV": {"unit_coefficient": bite_unit,
                                                         "link1_outer_max": bite_max},
            "status_in_certified_window": "UNMEASURABLE",
        }
    worst = max(v["max_gap_where_LVK_quartic_could_bite_GeV"]["link1_outer_max"] for v in cmap.values())
    return {
        "computed_by_code": True,
        "sources": SOURCES,
        "constants": {"hbar_c_GeV_m": HBAR_C_GEV_M, "M_Planck_unreduced_GeV": M_PLANCK_GEV},
        "lambda_window": [c.fstr(lam_lo), c.fstr(lam_hi)],
        "gap_window_GeV": gaps,
        "LVK_GW230627_limits_km": LVK,
        "LVK_inverse_lengths_GeV": inv,
        "coefficients": cmap,
        "largest_gap_any_link1_coefficient_could_be_tested_GeV": worst,
        "orders_of_magnitude_below_certified_gaps": math.log10(gaps["lambda_lo"] / worst),
        "X21G_statement": "no Link 1 coefficient can supply an experimental falsifier for any gap above about 1e-18 GeV (X21G, fe79380)",
        "X21G_statement_confirmed": worst < 1e-18,
        "ET_note": "arXiv:2511.07520 v2 forecasts PN deformations only from -1PN to 3.5PN (X21G amendment); not used",
        "link4_can_get": [
            "an exact necessary-condition (inclusion) test for any Link 3 vacuum's (g0, g2, g3, g4) on the N8 MHV slice, at lambda in [1/1600, 1/100] and ln E in its W1/W2 window, through c5_interface.py",
            "certified outer magnitudes |g_k| <= H_k (strong-coupling REJECT) and certified inner sizes that every such vacuum may have",
            "the mapping of each coefficient to its operator, mass power and dimensionful size",
        ],
        "link4_cannot_get": [
            f"any experimental falsifier: the certified window corresponds to gaps of {gaps['lambda_lo']:.2e} to {gaps['lambda_hi']:.2e} GeV, while the GW230627 curvature bounds (the strongest verified here) could bite on a Link 1 coefficient only for gaps below {worst:.1e} GeV",
            "a sign test (reflection lemma, erratum 41) or sufficiency (inclusion is necessary only; real-part unitarity not imposed)",
            "anything for a3, f0, non-maximal-SUSY contacts or SM light content (criterion L1-g is OPEN)",
        ],
    }


if __name__ == "__main__":
    res = run()
    c.write_json("observable_map.json", res)
    print(res["gap_window_GeV"], res["largest_gap_any_link1_coefficient_could_be_tested_GeV"],
          res["X21G_statement_confirmed"])
