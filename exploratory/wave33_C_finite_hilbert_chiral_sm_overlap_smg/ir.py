"""Read the actual Wave 25 evidence from the pinned baseline tree."""

import hashlib
import json
import subprocess
from fractions import Fraction as F

BASE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
FILES = {
    "A5": "wave25_A5_common_cross_channel_cert/results/c3_results.json",
    "A5_scope": "wave25_A5_common_cross_channel_cert/results/c4_results.json",
    "A1c": "wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json",
    "A2d": "wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json",
    "A3g": "wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json",
}


def dyadic(obj):
    return F(int(obj["man"])) * F(2)**obj["exp"]


def audited_floor():
    upstream, pins = {}, {}
    for label, name in FILES.items():
        path = "exploratory/" + name
        obj = subprocess.check_output(["git", "show", f"{BASE}:{path}"])
        upstream[label] = json.loads(obj)
        pins[label] = {"path": path, "sha256": hashlib.sha256(obj).hexdigest()}
    a5, a1, a2, a3 = (upstream[k] for k in ("A5", "A1c", "A2d", "A3g"))
    scope = upstream["A5_scope"]["erratum60_status"]
    assert scope["link1_full_pass_granted"] is False
    assert a1["all_sm_inside_all_benchmarks"] is True
    assert a2["continuous_all_m_amgm_ir_cert_verified"] is True
    assert a3["grade"] == "VERIFIED_PASS"
    rows = {}
    for scheme, row in a5["per_mir_scheme"].items():
        raw = F(row["common_bmax_Mb_linear_dimless"])
        tilde = F(row["common_bmax_tilde_dimless"])
        m = F(row["common_M_GeV"])
        a2_raw = a2["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]["b_lin_max_int"]
        a3_raw = int(a3["a5_pinned_pending_channel_intake"]["b_raw_Mb_max_binding"][scheme])
        a3_tilde = int(a3["a5_pinned_pending_channel_intake"]["b_tilde_max_binding"][scheme])
        a1_phys = dyadic(a1["ir_impact_parameter_ceilings"][scheme]["b_phys_max_GeV_inv_lb"])
        assert a3_tilde == a3_raw + 1
        assert raw == min(map(F, row["channel_bmax_raw_Mb_caps"].values()))
        assert raw / m == F(row["common_bmax_physical_GeV_inv"])
        assert a2_raw == F(row["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"])
        assert a3_raw == F(row["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"])
        assert all(cap > raw for cap in (a2_raw, a3_raw, a1_phys*m))
        assert row["common_bmax_certified"] is True
        rows[scheme] = {
            "m_IR_over_M_exact": row["m_IR_over_M"],
            "M_GeV_exact": str(m),
            "A5_binding_tilde_b_exact": str(tilde),
            "A5_raw_Mb_exact": str(raw),
            "A5_physical_b_GeV_inv_exact": str(raw/m),
            "A1c_b_phys_GeV_inv_lower_exact": str(a1_phys),
            "A2d_raw_Mb": a2_raw,
            "A3g_raw_Mb": a3_raw,
            "A3g_tilde_b": a3_tilde,
        }
    return {"baseline": BASE, "inputs": pins, "link1": scope,
            "common_c1": a5["common_c1"], "comparison": rows,
            "scope": "Inherited dispersive weak-coupling IR slices; no amplitudes computed for the new screen or Hamiltonians."}
