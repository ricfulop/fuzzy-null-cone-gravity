"""Read only audited baseline blobs and compare their bounds as rationals."""

from fractions import Fraction as F
from hashlib import sha256
import json
import subprocess

from verdict import DESIGN

INPUTS = {
    "A5": ("wave25_A5_common_cross_channel_cert/results/c3_results.json",
           "2c3f875112d208220f1e763fd3c1e0110de9a286fbcbf6b2a173c14491eadbc3"),
    "A5_scope": ("wave25_A5_common_cross_channel_cert/results/c4_results.json",
                 "6c847050f31a48aa1cf0b18830fbc4522530735068a76f4e8b106876b7e58cf0"),
    "A1c": ("wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json",
            "c3d650645476f237224e946037b8fd62ca25d81ea76e8fd5c003f7fa9811b4c8"),
    "A2d": ("wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json",
            "bd97406d788341ac1cb921fb5b714c0d207d45da293df391a00142000ceab578"),
    "A3g": ("wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json",
            "8623c833fa5a54e06b9baf0625c7c1a5c19bbf60ad150b968500546136e2718e"),
}


def wave25_replay():
    data, sources = {}, {}
    for key, (relative, digest) in INPUTS.items():
        path = f"exploratory/{relative}"
        blob = subprocess.check_output(["git", "show", f"{DESIGN['baseline']}:{path}"])
        if sha256(blob).hexdigest() != digest:
            raise ArithmeticError(f"Baseline integrity failed for {key}")
        data[key] = json.loads(blob)
        sources[key] = dict(path=path, sha256=digest)

    a5 = data["A5"]
    status = data["A5_scope"]["erratum60_status"]
    if (status["link1_global_verdict"] != "LINK1-CONDITIONAL"
            or status["link1_full_pass_granted"] is not False
            or F(a5["common_c1"]) != F(2801, 100)):
        raise ArithmeticError("Unexpected Wave 25 scope")
    comparison = {}
    for scheme, row in a5["per_mir_scheme"].items():
        a1c = data["A1c"]["ir_impact_parameter_ceilings"][scheme]
        a2d = data["A2d"]["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]
        a3g = data["A3g"]["schemes"][scheme]
        ratio = F(row["m_IR_over_M"])
        mass = F(row["common_M_GeV"])
        cap = F(row["common_bmax_Mb_linear_dimless"])
        tilde = F(row["common_bmax_tilde_dimless"])
        physical = F(row["common_bmax_physical_GeV_inv"])
        dyadic = a1c["b_phys_max_GeV_inv_lb"]
        floor = int(dyadic["man"]) * F(2)**dyadic["exp"]
        hh = a2d["b_lin_max_int"]
        hpsi = a3g["b_raw_Mb_max_binding"]
        if not (row["certified_5ch_corridor_bmax_certified"] is True
                and ratio == F(a1c["m_IR_over_M_exact"].split("/")[0]) /
                F(a1c["m_IR_over_M_exact"].split("/")[1])
                and ratio == F(a2d["m_IR_over_M"]) == F(a3g["m_IR_over_M"])
                and mass == F(a1c["M_reference_GeV"]) == F(a5["common_M_primary_GeV"])
                and row["binding_channel"] == "gg_g1c_lumen_route"
                and cap == tilde*F(19237663, 20000000)
                and physical*mass == cap
                and mass*F(a2d["physical_b_lin_max_GeV_inv_exact"]) == hh
                and hpsi == a3g["b_tilde_max_binding"]-1
                and physical < floor and cap < min(hh, hpsi)):
            raise ArithmeticError(f"IR coordinate or headroom failure in {scheme}")
        comparison[scheme] = dict(M_GeV=str(mass), m_IR_over_M=str(ratio),
                                  A5_binding_tilde_b=str(tilde), A5_raw_Mb=str(cap),
                                  A5_b_GeV_inv=str(physical), A1c_b_GeV_inv_lower=str(floor),
                                  A2d_raw_Mb=hh, A3g_raw_Mb=hpsi)
    if set(comparison) != {"H0_over_me", "1e-10", "1e-6"}:
        raise ArithmeticError("Missing pinned IR scheme")
    return dict(baseline=DESIGN["baseline"], inputs=sources, status=status,
                common_c1="2801/100", comparison=comparison, new_amplitude_matched=False)
