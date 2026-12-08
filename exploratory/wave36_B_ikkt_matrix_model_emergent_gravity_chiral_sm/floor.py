"""Read the audited baseline blobs and replay their common rational corridor."""
import hashlib
import json
import subprocess
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

TRACK = Path(__file__).resolve().parent
ROOT = TRACK.parents[1]
PINS = {
    "A5_c3": ("wave25_A5_common_cross_channel_cert/results/c3_results.json",
              "2c3f875112d208220f1e763fd3c1e0110de9a286fbcbf6b2a173c14491eadbc3"),
    "A5_c4": ("wave25_A5_common_cross_channel_cert/results/c4_results.json",
              "6c847050f31a48aa1cf0b18830fbc4522530735068a76f4e8b106876b7e58cf0"),
    "A1c_e3": ("wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json",
               "c3d650645476f237224e946037b8fd62ca25d81ea76e8fd5c003f7fa9811b4c8"),
    "A2d_S4": ("wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json",
               "bd97406d788341ac1cb921fb5b714c0d207d45da293df391a00142000ceab578"),
    "A3g_g2": ("wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json",
               "8623c833fa5a54e06b9baf0625c7c1a5c19bbf60ad150b968500546136e2718e"),
}


def dyadic(entry):
    return Q(int(entry["man"])) * Q(2) ** int(entry["exp"])


def reject_constant(value):
    raise ValueError(f"Invalid JSON constant {value}")


def verify():
    gate = json.loads((TRACK / "design_gate.json").read_text())
    baseline = gate["baseline"]
    data, verified = {}, {}
    for name, (suffix, expected) in PINS.items():
        path = f"exploratory/{suffix}"
        raw = subprocess.check_output(["git", "show", f"{baseline}:{path}"], cwd=ROOT)
        assert hashlib.sha256(raw).hexdigest() == expected and (ROOT / path).read_bytes() == raw
        verified[name] = {"path": path, "sha256": expected}
        data[name] = json.loads(raw, parse_float=Q, parse_constant=reject_constant)
    c3, c4, e3, s4, g2 = (data[name] for name in PINS)
    mass = Q(c3["common_M_primary_GeV"])
    c1 = Q(c3["common_c1"])
    hubble = Q(c3["common_H0_GeV"])
    assert mass == Q("0.00051099895") == Q(s4["common_M_primary_GeV"])
    assert c1 == Q("28.01") and hubble == Q("1.43692352e-42")
    assert Q(c3["common_M_secondary_GeV"]) == Q(s4["common_M_secondary_GeV"]) == 2 * mass
    assert c4["erratum60_status"] == {
        "core_link_1_status": "PARTIAL",
        "link1_full_pass_granted": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
    }
    mutations = c4["mutation_battery"]
    assert len(mutations) == 30 and all(row["killed"] is True for row in mutations)
    assert e3["all_sm_inside_all_benchmarks"] and e3["max_sm_recomp_rel_err"] < Q("1e-15")
    assert s4["continuous_all_m_amgm_ir_cert_verified"]
    assert g2["grade"] == "VERIFIED_PASS" and g2["coord_factor_exact_one_verified"]
    negative = g2["j0_4_counterexample"]
    bessel = c4["pumice_3185_bessel_counterexample"]
    argument = Q(bessel["impact_parameter_b_times_mIR"]) * bessel["ring_momentum_q_over_mIR"]
    terms = [(-1)**k * (argument / 2)**(2*k) / factorial(k)**2 for k in range(9)]
    assert terms == list(map(Q, bessel["terms_k0_to_k8"]))
    upper = sum(terms)
    assert upper == Q(bessel["even_partial_sum_S8_exact"]) == Q(negative["exact_rational_upper_bound_s8"]) < 0
    assert sum(terms[:-1]) == Q(negative["exact_rational_lower_bound_s7"]) < upper
    matrix = c4["pumice_1702_negative_control"]["integrated_matrix_check"]
    det = Q(matrix["w11"]) * Q(matrix["w22"]) - Q(matrix["w12"])**2
    assert det == Q("-95/256") == Q(matrix["det"])
    rows = {}
    for scheme, ratio in (("1e-6", Q("1e-6")), ("1e-10", Q("1e-10")), ("H0_over_me", hubble / mass)):
        common = c3["per_mir_scheme"][scheme]
        hh = s4["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]
        hpsi = g2["schemes"][scheme]
        rn = e3["ir_impact_parameter_ceilings"][scheme]
        b = Q(common["common_bmax_Mb_linear_dimless"])
        assert b == Q(common["common_bmax_tilde_dimless"]) * Q("0.96188315")
        assert b == min(map(Q, common["channel_bmax_raw_Mb_caps"].values()))
        hh_b, hpsi_b = int(hh["b_lin_max_int"]), int(hpsi["b_raw_Mb_max_binding"])
        assert 0 < b < min(hh_b, hpsi_b)
        assert hh_b == Q(common["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"])
        assert hpsi_b == Q(common["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"])
        assert Q(hh["m_IR_over_M"]) == ratio
        assert Q(hh["physical_b_lin_max_GeV_inv_exact"]) == hh_b / mass
        b2 = Q(hh["delta_ir_b2_upper_exact"])
        b3 = Q(hh["delta_ir_b3_amgm_upper_exact"])
        assert 0 < b3 < b2 and b2 + b3 == Q(hh["delta_ir_total_upper_exact"])
        rn_b = dyadic(rn["b_phys_max_GeV_inv_lb"])
        assert b / mass == Q(common["common_bmax_physical_GeV_inv"]) < rn_b
        slope_abs = dyadic(rn["per_benchmark"]["pure_g2_sharp"]["M_g_ub"])
        assert 0 <= slope_abs - Q(3243, 125) < Q("1e-9")
        rows[scheme] = {"ir_over_M": str(ratio), "binding_channel": common["binding_channel"],
                        "A5_Mb": str(b), "A5_b_GeV_inv": str(b / mass), "A2d_Mb": hh_b,
                        "A3g_Mb": hpsi_b, "A1c_b_GeV_inv_lower": str(rn_b),
                        "A1c_slope_abs_upper": str(slope_abs)}
    return {"baseline": baseline, "pins": verified, "c4_pinned_mutations_killed": len(mutations),
            "c1": str(c1), "M_GeV": str(mass), "H0_over_M": str(hubble / mass),
            "pure_g2_slope_reference": "-3243/125", "bessel_J0_4_upper": str(upper),
            "non_psd_counterexample_determinant": str(det), "schemes": rows}
