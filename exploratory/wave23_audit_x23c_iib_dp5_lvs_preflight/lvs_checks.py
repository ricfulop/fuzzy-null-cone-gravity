"""Probes 3-5 (numerical side): LVS arithmetic, instanton actions, control and cost estimates.

All quantities are floating point and labelled NUMERICAL in the report. Literature formulas
are replayed with their inputs taken from this audit's exact geometry where possible.
"""

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ZETA3 = 1.2020569031595942854

# arXiv:2106.11964v2 Table 4 (SO(8) configuration, Minkowski minima): g_s, |W0|/|A|, tau_s, V
TABLE4 = {"chi_eff": [(0.10, 3.57e-6, 3.23, 115.6), (0.05, 2.22e-13, 5.98, 301.1),
                      (0.03, 3.72e-23, 9.63, 626.4), (0.02, 1.79e-35, 14.21, 1131.3),
                      (0.01, 1.21e-72, 27.94, 3145.2)],
          "chi_full": [(0.10, 2.88e-9, 4.42, 188.6), (0.05, 1.05e-19, 8.35, 503.2),
                       (0.03, 8.38e-34, 13.59, 1057.4), (0.02, 1.61e-51, 20.15, 1919.3),
                       (0.01, 6.85e-105, 39.82, 5363.7)]}


def dp6_lvs():
    """F07: arXiv:1312.0014 Eqs. (4.20), (4.24) with the reported g_s and |W0| as inputs."""
    chi, gs, W0 = -132, 0.29, 126.5
    zeta = -chi * ZETA3 / (2 * (2 * math.pi) ** 3)
    lam = math.sqrt(2 / 3) / 3
    tau_s = (zeta / (2 * lam * gs ** 1.5)) ** (2 / 3)
    vol_A = 3 * lam * math.sqrt(tau_s) * W0 * math.exp(2 * math.pi * tau_s) / (8 * math.pi)
    return {"zeta": zeta, "lambda": lam, "tau_s": tau_s, "V_times_A": vol_A,
            "matches_23C": abs(tau_s - 2.41906) < 5e-5 and abs(vol_A / 2.55057e7 - 1) < 1e-4}


def model1_control():
    """String-frame volumes of Table 4 and the T-brane dS bound of arXiv:2609.35985 (Sec. 6)."""
    rows = {}
    for key, table in TABLE4.items():
        rows[key] = [{"g_s": g, "V_E": V, "V_s": g ** 1.5 * V,
                      "bare_E3_S_over_2pi": t - 8 / (24 * g),
                      "odd_flux_E3_S_over_2pi": t - 8 / (24 * g) + 1 / g,
                      "W0_over_A_needed_bare": w,
                      "log10_W0_over_A_needed_odd_flux": math.log10(w) - 2 * math.pi / (g * math.log(10))}
                     for g, w, t, V in table]
    # Junghans (3.1): V_s < 729 pi^3 (9/8)^3 xi / (2 a^3 k_bbb^2 (N p_b f_b / 2)^3 k_sss)
    const = 729 * math.pi ** 3 * (9 / 8) ** 3 * ZETA3 / (2 * 2 * (2 * math.pi) ** 3)
    a_s, k_bbb, N_d7, p_b, f_b = 2 * math.pi, 4, 8, 2, 0.5     # SO(8) stack on D5 = 2D_b - ...
    k_sss = 4 / 2 ** 2   # effective kappa for two equal small dP5 cycles (kappa_iii = 4)
    chi_hat = {"chi_eff": 56, "chi_full": 96}
    bound = {k: const * c / (a_s ** 3 * k_bbb ** 2 * (N_d7 * p_b * f_b / 2) ** 3 * k_sss)
             for k, c in chi_hat.items()}
    bound_source_norm = {k: v * N_d7 ** 3 for k, v in bound.items()}
    return {"table4": rows, "junghans_constant": const, "V_s_bound_corrected_uplift": bound,
            "V_s_bound_source_uplift_normalization": bound_source_norm,
            "inputs": {"chi_eff": "-96 + 2 D5^3 = -56 (source eq. chi_eff)", "a_s": "2 pi",
                       "kappa_bbb": k_bbb, "N_D7_upstairs": N_d7, "p_b": p_b, "f_b": f_b,
                       "kappa_sss_effective": k_sss},
            "max_V_s_table4": max(r["V_s"] for rs in rows.values() for r in rs),
            "all_table4_V_s_below_source_norm_bound": all(
                r["V_s"] < bound_source_norm[k] for k, rs in rows.items() for r in rs)}


def small_w0_estimate():
    """Heuristic: expected hits of a brute flux enumeration that draws |W0| ~ uniform in a disk."""
    out = {}
    for w_typ in (1.0, 10.0, 100.0):
        p_bare = (3.57e-6 / w_typ) ** 2
        log_p_odd = 2 * (math.log10(3.57e-6 / w_typ) - 2 * math.pi / (0.1 * math.log(10)))
        out["W_typ=%g" % w_typ] = {"hits_in_1e5_bare": 1e5 * p_bare,
                                   "log10_hits_in_1e5_odd_flux": 5 + log_p_odd}
    return out


def odd_flux_suppression():
    return {"g_s=%g" % g: math.exp(-2 * math.pi / g) for g in (0.29, 0.1, 0.05)}


def compute():
    return {"dp6_lvs": dp6_lvs(), "model1_control": model1_control(),
            "small_w0_enumeration_heuristic": small_w0_estimate(),
            "odd_flux_suppression_exp_minus_2pi_over_gs": odd_flux_suppression()}


def main():
    out = compute()
    (HERE / "outputs" / "lvs_checks.json").write_text(
        json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    res = main()
    print(json.dumps(res["dp6_lvs"], indent=1))
    mc = res["model1_control"]
    print(json.dumps({k: mc[k] for k in mc if k != "table4"}, indent=1))
    for k, rs in mc["table4"].items():
        for r in rs:
            print(k, {a: (round(b, 4) if isinstance(b, float) and abs(b) > 1e-3 else b) for a, b in r.items()})
    print(json.dumps(res["small_w0_enumeration_heuristic"], indent=1))
