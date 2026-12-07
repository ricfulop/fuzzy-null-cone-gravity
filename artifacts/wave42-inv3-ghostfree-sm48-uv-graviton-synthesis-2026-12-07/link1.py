"""Exact arithmetic replay of pinned Link 1 comparators."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from verdict import classify

BASELINE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
A5 = "exploratory/wave25_A5_common_cross_channel_cert"
A1 = "exploratory/wave25_A1c_wgc_matrix_cert"
A2 = "exploratory/wave25_A2d_hh_flatspace_b4_corridor"
A3 = "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor"
PINS = {
    f"{A5}/wave25_handoff.json": "d81a35c921b66aaace82743821dec9759cd60ca1b36a63db781f6b2184848623",
    f"{A5}/results/c3_results.json": "2c3f875112d208220f1e763fd3c1e0110de9a286fbcbf6b2a173c14491eadbc3",
    f"{A5}/results/c4_results.json": "6c847050f31a48aa1cf0b18830fbc4522530735068a76f4e8b106876b7e58cf0",
    f"{A1}/wave25_handoff.json": "1dbeaafe758468649cf0e6e56ede25d84ed719f48401b9708faa235bc2898fe0",
    f"{A1}/results/e3_sm_rn_wgc_and_ir.json": "c3d650645476f237224e946037b8fd62ca25d81ea76e8fd5c003f7fa9811b4c8",
    f"{A1}/inputs/beta_g2_handoff.json": "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc",
    f"{A1}/inputs/w_sector_v1.json": "b34bd3e93279a0ce9e27ddfb5cc8757a2f2a61715e1268868cc971bae552fa4f",
    f"{A2}/wave25_handoff.json": "dcc37b5b4dedc537646a62c2f1b878b6b08362d8c3df74d77749525856dff2e8",
    f"{A3}/a3g_handoff.json": "eeb8c9ba8d9a85f1f2a26f9d511159064b34d0b546a5537c8a731c74f6789088",
}


def read_pins(repo):
    pins = {}
    for name, digest in PINS.items():
        contents = subprocess.check_output(["git", "show", f"{BASELINE}:{name}"], cwd=repo)
        if sha256(contents).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch: {name}")
        pins[name] = json.loads(contents)
    return pins


def link1_results(repo):
    data = read_pins(repo)
    a5 = data[f"{A5}/results/c3_results.json"]
    a1 = data[f"{A1}/results/e3_sm_rn_wgc_and_ir.json"]
    hh = data[f"{A2}/wave25_handoff.json"]["a5_c3_pending_channel_certificate"]["per_mir_scheme"]
    hpsi = data[f"{A3}/a3g_handoff.json"]["a5_c3_pending_channel_certificate"]["per_mir_scheme"]
    scale = Fraction(a5["common_M_primary_GeV"])
    hubble = Fraction(a5["common_H0_GeV"])
    corridors = {}
    for scheme in ("1e-6", "1e-10", "H0_over_me"):
        row = a5["per_mir_scheme"][scheme]
        cap = Fraction(row["common_bmax_tilde_dimless"])
        raw = Fraction(row["common_bmax_Mb_linear_dimless"])
        if Fraction(row["common_bmax_physical_GeV_inv"]) != raw / scale:
            raise ArithmeticError("Common physical coordinate mismatch.")
        cap_hh = hh[scheme]["hh_joint_b_raw_Mb_max_int"]
        cap_hpsi = hpsi[scheme]["b_raw_Mb_max_binding"]
        if cap_hh != Fraction(row["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"]):
            raise ArithmeticError("A2d adoption mismatch.")
        if cap_hpsi != Fraction(row["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"]):
            raise ArithmeticError("A3g adoption mismatch.")
        floor = a1["ir_impact_parameter_ceilings"][scheme]["b_tilde_max_lb"]
        a1_tilde = Fraction(int(floor["man"])) * Fraction(2)**floor["exp"]
        if not (a1_tilde > cap and cap_hh > raw and cap_hpsi > raw):
            raise ArithmeticError("Pinned corridor hierarchy failed.")
        epsilon = hubble / scale if scheme == "H0_over_me" else Fraction(scheme)
        if Fraction(row["m_IR_over_M"]) != epsilon:
            raise ArithmeticError("IR normalization mismatch.")
        corridors[scheme] = {
            "epsilon": str(epsilon), "A5_tilde": str(cap), "A5_raw": str(raw),
            "A2d_raw": cap_hh, "A3g_raw": cap_hpsi, "A1c_tilde_floor": str(a1_tilde),
            "A1c_tilde_floor_approx": format(float(a1_tilde), ".9g"),
            "A5_physical_GeV_inv": format(float(raw / scale), ".9g"),
            "A2d_raw_over_A5_raw": str(cap_hh / raw),
            "A3g_raw_over_A5_raw": str(cap_hpsi / raw),
        }
    a1_handoff = data[f"{A1}/wave25_handoff.json"]
    a5_handoff = data[f"{A5}/wave25_handoff.json"]
    c4 = data[f"{A5}/results/c4_results.json"]
    beta = data[f"{A1}/inputs/beta_g2_handoff.json"]["species"]
    w = data[f"{A1}/inputs/w_sector_v1.json"]["species"][0]
    return {
        "classification": classify(False, False, False, False, True, False),
        "pinned_sha256": PINS,
        "common_M_GeV": str(scale),
        "A5_c1": a5["common_c1"],
        "A1c_g2_c1": a1_handoff["e2_summary"]["benchmarks"]["pure_g2_sharp"]["c1_eff_exact_rational"],
        "A1c_mixed_c1": a1_handoff["e3_summary"]["rn_wgc_c1_g2_f2_4beta"],
        "A5_C4_mutations": [c4["mutations_passed"], c4["mutations_total"]],
        "A5_global_verdict": a5_handoff["link1_global_verdict"],
        "A5_full_pass": a5_handoff["link1_full_pass_granted"],
        "physical_residuals": dict.fromkeys(("A5", "A1c", "A2d", "A3g")),
        "beta_dirac": beta["dirac"]["beta_alpha_over_pi_m2"],
        "beta_complex_scalar": beta["complex_scalar"]["beta_alpha_over_pi_m2"],
        "W_RFF_pinned_status": w["rff_status"],
        "corridors": corridors,
    }
