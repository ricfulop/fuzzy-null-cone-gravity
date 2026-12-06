"""Extract the frozen data this audit reads from pinned commits (git show; nothing is merged or imported).

Writes inputs/frozen_inputs.json with provenance (commit, path, sha256 of the blob as shown).
Only data is copied; no 24C code is used.  Run once from inside the repository:
    python -I extract_inputs.py
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import dump_json  # noqa: E402

T24C = "a52a69b8a7e3fded14c5124961e6089502ddfe5e"
GATE = "fdb499e415e129f18c3b9bfbc77d1b0813d49898"
SHEETS = "80df7b164b5ec802da7a52bb38ad20c74d03b1df"
X22A = "e61f87c32ddef7b0eca56559013ad94a4357de92"
T22A = "59057df3071b26d4353895ac8c842176f84aeb20"
D24C = "exploratory/wave24_track24c_m02_high_scale_susy_tier/"

SOURCES = {
    "sheets": (SHEETS, D24C + "vacuum_sheets.json"),
    "sheets_final": (T24C, D24C + "vacuum_sheets.json"),
    "gate": (GATE, D24C + "design_gate.json"),
    "gate_final": (T24C, D24C + "design_gate.json"),
    "results_24c": (T24C, D24C + "results.json"),
    "handoff_24c": (T24C, D24C + "wave24_handoff.json"),
    "x22a": (X22A, "exploratory/wave22_audit_x22a_heterotic_bhop_schoen_su4/wave23_handoff.json"),
    "t22a": (T22A, "exploratory/wave22_track22a_heterotic_bhop_schoen_su4/handoff.json"),
}


def show(commit: str, path: str) -> bytes:
    return subprocess.run(["git", "show", f"{commit}:{path}"], check=True, capture_output=True,
                          cwd=HERE).stdout


def main() -> None:
    raw = {k: show(c, p) for k, (c, p) in SOURCES.items()}
    prov = {k: {"commit": SOURCES[k][0], "path": SOURCES[k][1],
                "sha256": hashlib.sha256(v).hexdigest()} for k, v in raw.items()}
    data = {k: json.loads(v) for k, v in raw.items()}
    sheets = data["sheets"]["sheets"]
    tetra = {}
    for name in ("m2", "m4", "m5", "m7", "m8", "BCL-V0", "m1"):
        s = sheets[name]
        tetra[name] = {
            "degrees": s["degrees"],
            "fields": s["representative"]["fields"],
            "support_root_pairs_0_based": s.get("support_root_pairs_0_based"),
            "theta": s.get("theta"),
            "perturbative_trilinear_candidate_counts_24c": s.get("perturbative_trilinear_candidate_counts"),
        }
    b = sheets["BHOP"]
    bhop = {k: b[k] for k in ("wilson", "light", "q6Y", "q3BL")}
    x22a = data["x22a"]
    t22a = data["t22a"]
    r = data["results_24c"]
    claims_24c = {
        "gauge_rows": [{k: row[k] for k in ("MS_GeV", "alpha_inverse_Mstr", "required_delta",
                                             "required_delta_relative_SU2", "M12_GeV", "delta3_at_M12")}
                       for row in r["gauge"]["common_visible_only"]],
        "proton_bounds": r["proton"]["bounds"],
        "proton_rows": [{"MS_GeV": row["MS_GeV"], "allowed_single_product": row["allowed_single_product"],
                         "projected_dim5_only": row["projected_dim5_only"],
                         "wino": row["degenerate_wino_dressing_GeV^-1"],
                         "A_qqql": row["A_qqql"], "A_duql": row["A_duql"]}
                        for row in r["proton"]["rows"]],
        "higgs_3loop_central_tb1_GeV": None,
        "task_grades": r["task_grades"],
        "severity_tally": r["severity_tally"],
        "findings": r["findings"],
        "BHOP_broken_root_classes": r["gauge"]["BHOP_broken_root_classes"],
        "operator_rules_m7": r["operator_rules"].get("m7") if isinstance(r.get("operator_rules"), dict) else None,
    }
    for row in r["Higgs"]["3"]:
        if row["top_shift_sigma"] == 0 and row["alpha_s_shift_sigma"] == 0:
            claims_24c["higgs_3loop_central_tb1_GeV"] = row["roots_by_tan_beta_GeV"][0]
            claims_24c["higgs_3loop_central_tb_endpoints"] = row["tan_beta_at_M02_endpoints"]
    for row in r["Higgs"]["2"]:
        if row["top_shift_sigma"] == 0 and row["alpha_s_shift_sigma"] == 0:
            claims_24c["higgs_2loop_central_tb1_GeV"] = row["roots_by_tan_beta_GeV"][0]
    out = {
        "provenance": prov,
        "gate_unchanged_fdb499e_to_a52a69b": raw["gate"] == raw["gate_final"],
        "sheets_unchanged_80df7b1_to_a52a69b": raw["sheets"] == raw["sheets_final"],
        "design_gate": data["gate"],
        "tetraquadric": tetra,
        "BHOP": bhop,
        "x22a": {"neutral_state_x_values": x22a["tier_A_STOP"]["neutral_state_x_values"],
                 "C2_conditions": x22a["C2_consistent_lift"]["conditions"],
                 "A04": x22a["audit_findings"]["A04"]["summary"],
                 "A05": x22a["audit_findings"]["A05"]["summary"],
                 "A06": x22a["audit_findings"]["A06"]["summary"],
                 "A07": x22a["audit_findings"]["A07"]["summary"],
                 "leray": x22a["bundle"]["leray"]},
        "t22a": {"operators_y6_and_x3": t22a["charges"]["operators_y6_and_x3"],
                 "sneutrino_x3": t22a["charges"]["sneutrino_x3"],
                 "H1_V": t22a["bundle"]["H1_V"], "H1_V_dual": t22a["bundle"]["H1_V_dual"],
                 "H1_wedge2_V": t22a["bundle"]["H1_wedge2_V"],
                 "character_order": t22a["bundle"]["character_order"],
                 "vector_retained": t22a["bundle"]["wilson_cases"]["vector_retained"]},
        "claims_24c": claims_24c,
        "handoff_24c_top_keys": sorted(data["handoff_24c"].keys()),
    }
    dump_json(out, HERE / "inputs" / "frozen_inputs.json")
    print("wrote inputs/frozen_inputs.json")


if __name__ == "__main__":
    main()
