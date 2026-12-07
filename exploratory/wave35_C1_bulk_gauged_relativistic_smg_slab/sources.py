"""Pinned input custody and exact comparison of the audited Link-1 window."""

from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import subprocess

from verdict import GATE

ROOT = Path(__file__).resolve().parents[2]
BASELINE = GATE["baseline"]
FREEZE = "67c76aa67812b9f89a66e5b6d54174a9476260e1"
FROZEN = {
    "design_gate.json": "c25391b18d8d5957b46d940c6eb608c7be29dbfc74635605bd7b33c3d44e2e4a",
    "verdict.py": "7e3685561cd4996a809c71a3c33f766b84936cd6b6a5bdd6ec71717cb1dea3c4",
    "test_gate.py": "5d7226697e0d7cf4bb91feed64ad9ff1bb405641dc5e4acdc592bfd6a6cbf51c",
}
TRACK = Path(__file__).resolve().parent
ARTIFACT_SLUG = "wave35-C1-bulk-gauged-relativistic-smg-slab-2026-12-07"
DURABLE = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
PREDECESSOR = {
    "report.md": "ccf1145553c9d809eca6d54ef76d0310bc2acd9497f2184238835d3cb56a1e29",
    "w34c_interface.json": "61cd7cdbfaced4a61376004c6644a54908a08919e3e1b02856ca881e8f19091d",
    "results.json": "d846ff70fa72680b99025df68d801ec4fbb10c024dd9873051ff30b36a726f51",
}
W25 = {
    "A1c": ("wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json",
            "c3d650645476f237224e946037b8fd62ca25d81ea76e8fd5c003f7fa9811b4c8"),
    "A2d": ("wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json",
            "bd97406d788341ac1cb921fb5b714c0d207d45da293df391a00142000ceab578"),
    "A3g": ("wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json",
            "8623c833fa5a54e06b9baf0625c7c1a5c19bbf60ad150b968500546136e2718e"),
    "A5": ("wave25_A5_common_cross_channel_cert/results/c3_results.json",
           "2c3f875112d208220f1e763fd3c1e0110de9a286fbcbf6b2a173c14491eadbc3"),
    "A5_scope": ("wave25_A5_common_cross_channel_cert/results/c4_results.json",
                 "6c847050f31a48aa1cf0b18830fbc4522530735068a76f4e8b106876b7e58cf0"),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def custody():
    assert git("rev-parse", FREEZE + "^").decode().strip() == BASELINE
    names = [str((TRACK / name).relative_to(ROOT)) for name in FROZEN]
    diff = git("diff", FREEZE, "--", *names)
    assert not diff
    for name, digest in FROZEN.items():
        assert sha((TRACK / name).read_bytes()) == digest
    quarantine = {
        commit: subprocess.run(["git", "merge-base", "--is-ancestor", commit, "HEAD"], cwd=ROOT).returncode
        for commit in GATE["quarantine"]
    }
    assert set(quarantine.values()) == {1}
    predecessor = Path(os.getenv("W35_PREDECESSOR", str(DURABLE /
                       "wave34-C-coupled-lorentzian-smg-gauge-wall-2026-12-06")))
    hashes = {name: sha((predecessor / name).read_bytes())
              for name in PREDECESSOR}
    assert hashes == PREDECESSOR
    return {"baseline": BASELINE, "task0_commit": FREEZE, "task0_diff_bytes": len(diff),
            "task0_sha256": FROZEN, "quarantine_exit_codes": quarantine,
            "predecessor_sha256": hashes}


def ratio(value):
    numerator, _, denominator = value.partition("/")
    return Fraction(numerator) / Fraction(denominator or "1")


def link1():
    raw, provenance = {}, {}
    for name, (relative, digest) in W25.items():
        path = f"exploratory/{relative}"
        data = git("show", f"{BASELINE}:{path}")
        assert sha(data) == digest
        raw[name] = json.loads(data)
        provenance[name] = {"path": path, "sha256": digest}

    assert raw["A5"]["guarded_grade"]["grade"] == "CERTIFIED"
    assert raw["A5_scope"]["guarded_grade"]["grade"] == "CERTIFIED"
    assert raw["A2d"]["continuous_all_m_amgm_ir_cert_verified"]
    assert raw["A3g"]["grade"] == "VERIFIED_PASS"
    comparisons = {}
    for scheme, a5 in raw["A5"]["per_mir_scheme"].items():
        a1c = raw["A1c"]["ir_impact_parameter_ceilings"][scheme]
        a2d = raw["A2d"]["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]
        b3 = raw["A3g"]["schemes"][scheme]
        mass = Fraction(a5["common_M_GeV"])
        tilde = Fraction(a5["common_bmax_tilde_dimless"])
        mb = Fraction(a5["common_bmax_Mb_linear_dimless"])
        b = Fraction(a5["common_bmax_physical_GeV_inv"])
        a1c_dyadic = a1c["b_phys_max_GeV_inv_lb"]
        lower = int(a1c_dyadic["man"]) * Fraction(2)**a1c_dyadic["exp"]
        assert mb == Fraction(a5["coord_factor_lumen_region2"]) * tilde == mass * b
        assert mass == Fraction(a1c["M_reference_GeV"]) == Fraction(raw["A2d"]["common_M_primary_GeV"])
        assert Fraction(a5["m_IR_over_M"]) == ratio(a1c["m_IR_over_M_exact"]) == Fraction(a2d["m_IR_over_M"])
        assert b < lower
        assert mb < a2d["b_lin_max_int"] and mb < b3["b_raw_Mb_max_binding"]
        assert b3["b_raw_Mb_max_binding"] + 1 == b3["b_tilde_max_binding"]
        comparisons[scheme] = {"m_IR_over_M": a5["m_IR_over_M"], "A5_binding_tilde_b": str(tilde),
                               "A5_raw_Mb": str(mb), "A5_physical_b_GeV_inv": str(b),
                               "A1c_physical_b_GeV_inv_lower": str(lower),
                               "A2d_raw_Mb": a2d["b_lin_max_int"], "A3g_raw_Mb": b3["b_raw_Mb_max_binding"]}
    grades = raw["A5_scope"]["erratum60_status"]
    assert grades["link1_global_verdict"] == "LINK1-CONDITIONAL" and grades["link1_full_pass_granted"] is False
    return {"baseline": BASELINE, "common_M_GeV": raw["A5"]["common_M_primary_GeV"],
            "common_c1": raw["A5"]["common_c1"], "status": grades, "source_blobs": provenance,
            "comparisons": comparisons, "new_amplitude_matched": False}
