"""Read the five audited blobs at the immutable baseline and replay witnesses."""
import hashlib
import json
from fractions import Fraction as F
from subprocess import check_output

from verdict import DESIGN

PINS = {
    "a5_c3": ("wave25_A5_common_cross_channel_cert/results/c3_results.json",
              "2c3f875112d208220f1e763fd3c1e0110de9a286fbcbf6b2a173c14491eadbc3"),
    "a5_c4": ("wave25_A5_common_cross_channel_cert/results/c4_results.json",
              "6c847050f31a48aa1cf0b18830fbc4522530735068a76f4e8b106876b7e58cf0"),
    "a1c_e3": ("wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json",
               "c3d650645476f237224e946037b8fd62ca25d81ea76e8fd5c003f7fa9811b4c8"),
    "a2d_s4": ("wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json",
               "bd97406d788341ac1cb921fb5b714c0d207d45da293df391a00142000ceab578"),
    "a3g_g2": ("wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json",
               "8623c833fa5a54e06b9baf0625c7c1a5c19bbf60ad150b968500546136e2718e"),
}


def dyadic(record):
    return F(record["man"]) * F(2)**record["exp"]


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def replay():
    data = {}
    custody = {}
    for role, (relative, expected) in PINS.items():
        path = "exploratory/" + relative
        blob = check_output(["git", "show", f"{DESIGN['baseline']}:{path}"])
        sha = hashlib.sha256(blob).hexdigest()
        require(sha == expected, f"Invalid digest for {role}")
        custody[role] = {"sha256": sha, "path": path}
        data[role] = json.loads(blob)
    c3, c4, e3, s4, g2 = (data[key] for key in PINS)
    reference_mass = F(10219979, 20000000000)
    require(F(c3["common_M_primary_GeV"]) == F(s4["common_M_primary_GeV"]) ==
            reference_mass, "Common mass")
    coefficients = []
    for scheme, c in c3["per_mir_scheme"].items():
        hh = s4["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]
        psi = g2["schemes"][scheme]
        rn = e3["ir_impact_parameter_ceilings"][scheme]
        eps = F(c["m_IR_over_M"])
        require(eps == F(hh["m_IR_over_M"]) == F(psi["m_IR_over_M"]),
                f"Misaligned infrared scheme {scheme}")
        hh_delta = F(hh["delta_ir_total_upper_exact"])
        psi_delta = eps**2 / (1 - eps**2)**5
        require(F(c["hh_delta_ir_exact"]) == hh_delta and
                F(c["hpsi_delta_ir_exact"]) == F(psi["delta_ir_exact"]) == psi_delta,
                f"IR shape {scheme}")
        h_b, p_b, b = hh["b_tilde_max_int"], psi["b_tilde_max_binding"], F(c["common_bmax_tilde_dimless"])
        require(b == rn["a5_binding_lumen_r2_cap_tilde"] == psi["a5_binding_r2_btilde"],
                f"Common binding cap {scheme}")
        require(F(c["common_bmax_physical_GeV_inv"]) * reference_mass ==
                F(c["common_bmax_Mb_linear_dimless"]), f"Coordinate conversion {scheme}")
        require(F(c["common_c1"]) == F(2801, 100), f"Common c1 {scheme}")
        require(b < h_b and b < p_b - 1 == psi["b_raw_Mb_max_binding"],
                f"Channel headroom {scheme}")
        require((h_b+1)**3 * hh_delta < F(c["a2d_a_eff_fg4_exact"]) == F(26509, 1000),
                f"hh certificate {scheme}")
        require(p_b**3 * psi_delta < F(c["a3g_a_eff_pure_exact"]) ==
                dyadic(g2["a_eff_pure_lb"]) < F(24, 5), f"hpsi certificate {scheme}")
        rn_num, rn_den = rn["m_IR_over_M_exact"].split("/")
        rn_lower = dyadic(rn["b_tilde_max_lb"])
        require(rn_lower > b and F(rn_num) / F(rn_den) == eps, f"RN headroom {scheme}")
        coefficients.append({
            "scheme": scheme, "common_b_tilde": str(b), "hh_b_tilde": h_b,
            "hpsi_b_tilde": p_b, "rn_b_tilde_lower_over_common": float(rn_lower / b),
        })
    example = c4["pumice_1702_negative_control"]
    w_diag, w_off = [list(map(F, example[k])) for k in ["w_diag", "w_off"]]
    nodes = [example[f"node{j}_psd"] for j in (1, 2)]
    diag = [sum(w * F(node[k]) for w, node in zip(w_diag, nodes)) for k in ["w11", "w22"]]
    off = sum(w * F(node["w12"]) for w, node in zip(w_off, nodes))
    det = diag[0] * diag[1] - off**2
    require(det == F(c4["pumice_counterexample_det"]) == F(-95, 256), "C4 determinant")
    require(c4["erratum60_status"]["link1_global_verdict"] == "LINK1-CONDITIONAL" and
            not c4["erratum60_status"]["link1_full_pass_granted"], "Conditional Link 1 scope")
    return {
        "custody": custody, "sha256_count": len(custody), "replayed_corridors": coefficients,
        "c4_negative_determinant": str(det), "c4_pinned_mutations_passed": c4["mutations_passed"],
    }
