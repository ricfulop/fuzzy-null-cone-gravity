"""G2 (SM positive control) and G3 (beta species row) for the HMRV Example-1 bound.

Inputs (pinned by sha256, copied verbatim into inputs/):
  sm_light_spectrum_v1.json  (@swift-quasar, cd81fa85...)  per-species masses, N_c, Q
  beta_g2_handoff.json       (@photon,      ad2fd3d4...)  g2, f2, beta per Dirac / complex scalar (particle-mass units)
  w_sector_v1.json           (@swift-quasar, b34bd3e9...) W EH coefficients (29/160, 27/160)
  a4b_m1_results_f10e255.json (@lumen, ef05a7da...) W beta 1/240 and W g2 14/5 (A4b M1), cross-checked (D29)
M_W is declared here and must equal w_sector_v1.json mass_gev; W beta = +alpha/(240 pi m_W^2).

Bound (G0c/(3.44), HMRV conventions, M_P reduced):  g2 M^2 MP^2 >= -[c1 log(M/m_IR) + 42 - 91 c1/30].
c1 = 28.01: the frozen G2 rung (pumice #1596).  Its G1 grade (CERTIFIED since D23) is applied in reproduce.py.
"""
import hashlib
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
INP = HERE / "inputs"
PINS = {
    "sm_light_spectrum_v1.json": "cd81fa85b903cdc51b374afe4d8c3807060a0fafe486a8360cc0a21cebff6c08",
    "beta_g2_handoff.json": "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc",
    "w_sector_v1.json": "b34bd3e93279a0ce9e27ddfb5cc8757a2f2a61715e1268868cc971bae552fa4f",
    # D29 (cobalt XA1G-m2): @lumen A4b M1 results, byte-identical blob of f10e255
    # exploratory/wave25_A4b_sm_matching_enclosure/results/m1_results.json (W beta and g2 coefficients)
    "a4b_m1_results_f10e255.json": "ef05a7da1990ed505d324e3a717c337b43d43aff8a025fb3248c901c0c612d93",
}
ALPHA = 1 / 137.035999084
MP = 2.435e18            # reduced Planck mass, GeV (gate)
H0 = 2.1332e-42 * 0.6736  # GeV (gate: Planck 2018)
C1 = Fr("28.01")
M_W_DECLARED = "80.3692"  # GeV, PDG 2024; must equal the pinned w_sector_v1.json mass_gev (D29)
M_W = float(Fr(M_W_DECLARED))
M_PI_CHARGED = 0.13957039  # GeV, PDG; charged-pion scalar loop for the hadronic end of the G3 interval (photon #913)
HADRON_BOX_REL = 1.86e-3  # @lumen A4b M2: widest (naive current-quark) non-electron shift relative to electron g2


def load_pinned():
    out = {}
    for name, sha in PINS.items():
        raw = (INP / name).read_bytes()
        got = hashlib.sha256(raw).hexdigest()
        if got != sha:
            raise ValueError(f"pin mismatch for {name}: {got}")
        out[name] = json.loads(raw)
    return out


def w_inputs(d):
    """M_W and the W beta/g2 coefficients, each bound to a pinned input and cross-checked (D29)."""
    ws = d["w_sector_v1.json"]["species"][0]
    m1 = d["a4b_m1_results_f10e255.json"]
    w_dh = m1["drummond_hathrell_a6"]["species"]["w_boson"]
    w_eh = m1["euler_heisenberg"]["species"]["w_boson"]
    beta_coeff = Fr(w_dh["beta_Lag_over_alpha_pi_m2"])
    g2_w = 8 * (Fr(ws["eh_c1_per_nc_q4_alpha2_over_m4"]) + Fr(ws["eh_c2_per_nc_q4_alpha2_over_m4"]))
    checks = {
        "M_W_declared_equals_pinned": Fr(ws["mass_gev"]) == Fr(M_W_DECLARED),
        "beta_W_spin_rule_1_over_240": beta_coeff == Fr(1, 240)
        == Fr(m1["drummond_hathrell_a6"]["universal_spin_rule"]["spin_1_W"])
        == Fr(m1["hmrv_beta_reconciliation"]["factor_2_resolution"]["true_beta_over_alpha_pi_m2"]["w_boson"]),
        "g2_W_w_sector_equals_a4b": g2_w == Fr(w_eh["g2_over_alpha2_m4"]),
        "eh_pair_w_sector_equals_a4b": (Fr(ws["eh_c1_per_nc_q4_alpha2_over_m4"]), Fr(ws["eh_c2_per_nc_q4_alpha2_over_m4"]))
        == (Fr(w_eh["alpha1_over_alpha2_m4"]), Fr(w_eh["alpha2_over_alpha2_m4"])),
    }
    if not all(checks.values()):
        raise ValueError(f"W input cross-check failed: {checks}")
    return {"M_W_GeV": ws["mass_gev"], "beta_W_alpha_over_pi_m2": str(beta_coeff), "g2_W_alpha2_over_m4": str(g2_w),
            "checks": checks}, beta_coeff, g2_w


def allowed_negativity(c1, M, m_ir):
    return float(c1) * math.log(M / m_ir) + 42 - 91 * float(c1) / 30


def compute():
    d = load_pinned()
    sm, hb, ws = d["sm_light_spectrum_v1.json"], d["beta_g2_handoff.json"], d["w_sector_v1.json"]
    dir_ = hb["species"]["dirac"]
    g2_dirac = Fr(dir_["g2_alpha2_over_m4"])
    beta_dirac = Fr(dir_["beta_alpha_over_pi_m2"])
    beta_dirac_hmrv = beta_dirac * Fr(dir_["hmrv_over_derived"])
    w_rec, beta_coeff_w, g2_w = w_inputs(d)
    species = sm["dirac_species"]
    me = float(next(s for s in species if s["name"] == "e")["mass_GeV"])
    rows = []
    g2_sum = 0.0
    beta_sum = 0.0
    beta_sum_hmrv = 0.0
    for s in species:
        m = float(s["mass_GeV"])
        ncq4 = float(Fr(s["N_c_Q4"]))
        ncq2 = float(Fr(s["N_c_Q2"]))
        g2 = float(g2_dirac) * ncq4 * ALPHA**2 / m**4
        beta = float(beta_dirac) * ncq2 * ALPHA / (math.pi * m**2)
        rows.append({"name": s["name"], "kind": s["kind"], "mass_GeV": s["mass_GeV"], "g2_GeV-4": g2,
                     "beta_GeV-2": beta})
        g2_sum += g2
        beta_sum += beta
        beta_sum_hmrv += float(beta_dirac_hmrv) * ncq2 * ALPHA / (math.pi * m**2)
    g2_W = float(g2_w) * ALPHA**2 / M_W**4
    beta_W = ALPHA * beta_coeff_w.numerator / (beta_coeff_w.denominator * math.pi * M_W**2)
    beta_lept = sum(r["beta_GeV-2"] for r in rows if r["kind"] == "lepton")
    beta_pi = ALPHA / (720 * math.pi * M_PI_CHARGED**2)
    g2_e = rows[[r["name"] for r in rows].index("e")]["g2_GeV-4"]
    g2_total = g2_sum + g2_W
    g2_lower = g2_e * (1 - HADRON_BOX_REL)  # conservative: electron only, minus widest hadronic box
    res = {"c1_star": str(C1), "alpha": ALPHA, "MP_reduced_GeV": MP, "H0_GeV": H0, "rows": rows,
           "g2_W_GeV-4": g2_W, "beta_W_GeV-2": beta_W, "W_inputs": w_rec}
    for label, M in (("M_eq_me_primary", me), ("M_eq_2me_secondary", 2 * me)):
        neg = allowed_negativity(C1, M, H0)
        g2n = g2_lower * M**2 * MP**2
        res[label] = {
            "M_GeV": M, "log_M_over_mIR": math.log(M / H0),
            "allowed_negativity_units_1_over_M2MP2": neg,
            "g2_SM_lower_units_1_over_M2MP2": g2n,
            "g2_SM_total_units_1_over_M2MP2": g2_total * M**2 * MP**2,
            "C_plus_SM_inside": g2n >= -neg,
            # D31 (cobalt XA1G-m1): reverse-sign exclusion, k_star and C_scaled use the conservative g2_SM_lower
            "C_reverse_SM_excluded": -g2n < -neg,
            "C_origin_inside": 0 >= -neg,
            "k_star": neg / g2n,
            "k_star_total_informational": neg / (g2_total * M**2 * MP**2),
            "C_scaled": {str(k): (-k * g2n < -neg) for k in (1e-30, 1e-33, 1e-35, 1e-36, 1e-38)},
        }
    res["G2_pass_primary"] = bool(res["M_eq_me_primary"]["C_plus_SM_inside"])
    res["G2_discriminates_sign"] = bool(res["M_eq_me_primary"]["C_reverse_SM_excluded"])
    res["G3"] = {"beta_SM_fermions_GeV-2": beta_sum, "beta_SM_fermions_plus_W_GeV-2": beta_sum + beta_W,
                 "beta_SM_hmrv_printed_sensitivity_GeV-2": beta_sum_hmrv + beta_W / 2,
                 "beta_SM_interval_GeV-2": [beta_sum + beta_W, beta_lept + beta_W + beta_pi],
                 "beta_SM_interval_note": ("lower end: perturbative quark loops at current masses (u/d share "
                                           f"{(beta_sum - beta_lept) / beta_sum:.4f}); upper end: leptons + W + "
                                           "charged-pion scalar loop +alpha/(720 pi m_pi^2); quote the interval, "
                                           "not a point value (photon #913)"),
                 "beta_SM_interval_HMRV_mostly_plus_GeV-2": [-(beta_lept + beta_W + beta_pi), -(beta_sum + beta_W)],
                 "sign_convention": ("rows and beta_SM_interval_GeV-2 carry the pinned input sign (beta_Dirac < 0: "
                                     "Euclidean / mostly-minus); in HMRV's mostly-plus (-,+,+,+) signature "
                                     "beta_Dirac = +alpha/(360 pi m^2) (@quasar MAJOR-SIGN-01, #1076), so the "
                                     "HMRV-signed interval is the negation. G1/G2 use beta^2 only: unaffected."),
                 "beta2_M4_at_me": (beta_sum + beta_W) ** 2 * me**4,
                 "schematic_species_ratio_MP2_over_M2": (MP / me) ** 2,
                 "label": "NUMERICAL, no PASS credit (HMRV fig. 5 boundary is uncertified SDPB output)"}
    return res


if __name__ == "__main__":
    r = compute()
    with open(HERE / "g2_g3_results.json", "w") as fh:
        json.dump(r, fh, indent=2, allow_nan=False)
    print(json.dumps({k: r[k] for k in ("M_eq_me_primary", "M_eq_2me_secondary", "G2_pass_primary",
                                         "G2_discriminates_sign", "G3")}, indent=1))
