"""Comprehensive verification, input-mutation, every-leaf handoff tamper, and hygiene test suite for Wave 25 A4b."""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import pytest

import c5_sm_contract_v1 as c5sm
import reproduce
import verdict

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
BANNED = bytes((111, 114, 120))


def _leaves(value, path=()):
    if isinstance(value, dict):
        for k, v in value.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(value, list):
        for i, v in enumerate(value):
            yield from _leaves(v, path + (i,))
    else:
        yield path


def test_m1_exact_w_boson_and_beta_reconciliation():
    m1 = json.loads((RESULTS_DIR / "m1_results.json").read_text(encoding="utf-8"))
    assert verdict.grade_m1(m1)["grade"] == "CERTIFIED"
    w_eh = m1["euler_heisenberg"]["species"]["w_boson"]
    assert Q(w_eh["alpha1_over_alpha2_m4"]) == Q(29, 160)
    assert Q(w_eh["alpha2_over_alpha2_m4"]) == Q(27, 160)
    assert Q(w_eh["g2_over_alpha2_m4"]) == Q(14, 5)
    assert Q(w_eh["f2_over_alpha2_m4"]) == Q(1, 10)
    w_dh = m1["drummond_hathrell_a6"]["species"]["w_boson"]["alpha_over_pi_m2"]
    assert Q(w_dh["RF2"]) == Q(-3, 32)
    assert Q(w_dh["RicFF"]) == Q(41, 120)
    assert Q(w_dh["RiemFF_equals_CFF"]) == Q(1, 240)
    assert Q(w_dh["divF2"]) == Q(37, 240)
    assert Q(m1["drummond_hathrell_a6"]["species"]["w_boson"]["g2_prime_hat_M_eq_2m_over_alpha_pi_M2_MP2"]) == Q(-28, 5)
    assert Q(m1["hmrv_beta_reconciliation"]["factor_2_resolution"]["hmrv_printed_to_true_ratio_at_M_eq_2m"]) == Q(1, 2)


def test_m2_full_sm_thresholds_and_positive_control():
    m2 = json.loads((RESULTS_DIR / "m2_results.json").read_text(encoding="utf-8"))
    assert verdict.grade_m2(m2)["grade"] == "CERTIFIED"
    assert m2["upstream_swift_quasar_check"]["all_9_fermions_match_M1_exact"] is True
    assert float(m2["w_boson_impact"]["EW_10GeV_W_over_top_g2"]["mid"]) > 400.0
    assert m2["w_boson_impact"]["EW_10GeV_total_beta_sign_flipped_positive_by_W"] is True
    pc1 = m2["sm_positive_controls"]["M_eq_me_primary"]
    pc2 = m2["sm_positive_controls"]["M_eq_2me_secondary"]
    assert float(pc1["sm_S3_physical_hadron_hull"]["g2_M2_MP2"]["lower"]) > 2.9e38
    assert float(pc2["sm_S3_physical_hadron_hull"]["g2_M2_MP2"]["lower"]) > 1.1e39
    assert float(pc1["hmrv_ex1_lower_bound_g2_M2_MP2"]["upper"]) < -2000.0


def test_m3_mir_perturbation_and_bcrit_sign_flips():
    m3 = json.loads((RESULTS_DIR / "m3_results.json").read_text(encoding="utf-8"))
    assert verdict.grade_m3(m3)["grade"] == "CERTIFIED"
    assert m3["b_crit_certification"]["witness_count"] == 25
    assert all(w["strict_sign_flip_certified"] for w in m3["b_crit_certification"]["witnesses"])
    assert float(m3["b_crit_certification"]["contour_vs_direct_checks"][1]["abs_diff_upper"]) < 1e-40
    assert float(m3["r_low_safety"]["safety_ratio_min_margin_over_H0_shift"]["lower"]) > 1e70
    assert float(m3["r_low_safety_c1_28p01"]["safety_ratio_min_margin_over_H0_shift"]["lower"]) > 1e70

    # Verify continuum positivity enclosures (Argon #691 & Krypton #698)
    cp = m3["continuum_positivity_enclosures"]
    assert cp["per_c1_global_C0_status"]["280033/10000"]["global_C0_nonnegative_certified"] is False
    assert float(cp["independent_argon_691_witness"]["C0"]["upper"]) < 0.0
    assert float(cp["independent_krypton_698_witness"]["C_eps"]["upper"]) < 0.0
    for c1_ok in ("2801/100", "281/10", "29", "30"):
        assert cp["per_c1_global_C0_status"][c1_ok]["global_C0_nonnegative_certified"] is True
    p_krypton = next(p for p in cp["per_pair"] if p["c1"] == "281/10" and p["eps_label"] == "1/1000000")
    assert float(p_krypton["b_pos_certified_upper"]) < float(p_krypton["b_star_lower"]) < 4054.0

    # Verify physical H0/m_e zero crossing at certified primary rung c1=28.01 (~9.46e24) and plateau witness at 28.0033 (~6.54e24)
    w_h0_2801 = next(
        w for w in m3["b_crit_certification"]["witnesses"]
        if w["c1"] == "2801/100" and w["eps_label"] == "H0_over_me_primary"
    )
    assert 9.4e24 < float(w_h0_2801["b_star_certified_zero"]["mid"]) < 9.5e24
    w_h0 = next(
        w for w in m3["b_crit_certification"]["witnesses"]
        if w["c1"] == "280033/10000" and w["eps_label"] == "H0_over_me_primary"
    )
    b_star = float(w_h0["b_star_certified_zero"]["mid"])
    assert 6.5e24 < b_star < 6.6e24
    assert float(w_h0["C_eps_at_0p5_bcrit"]["lower"]) > 0.0
    assert float(w_h0["C_eps_at_2p0_bcrit"]["upper"]) < 0.0
    assert float(w_h0["C_eps_at_10p0_bcrit_plateau"]["upper"]) < 0.0


def test_m4_contract_and_live_input_mutations(tmp_path):
    m4 = json.loads((RESULTS_DIR / "m4_results.json").read_text(encoding="utf-8"))
    assert verdict.grade_m4(m4)["grade"] == "CERTIFIED"
    assert m4["mismatched_count"] == 0 and m4["crashed_count"] == 0
    assert m4["case_count"] == 25

    m3_sha = hashlib.sha256((RESULTS_DIR / "m3_results.json").read_bytes()).hexdigest()
    m3_enc = {"artifact_path": "results/m3_results.json", "artifact_sha256": m3_sha}

    # Live input mutation tests directly calling classify_sm_submission (zero tautologies!)
    base = {
        "threshold_unit": "M_eq_m",
        "planck_convention": "reduced_MP",
        "graviton_pole_coeff": "1",
        "dh_sign_convention": "lorentzian_standard",
        "beta_role": "primary_baseline",
        "species": {
            "dirac_spinor": {"g2": "11/45", "f2": "-1/15", "beta": "-1/360"},
            "complex_scalar": {"g2": "2/45", "f2": "1/30", "beta": "1/720"},
            "w_boson": {"g2": "14/5", "f2": "1/10", "beta": "1/240"},
        },
        "m_ir_control": {
            "m_IR_over_M": "1/1000000",
            "c1": "281/10",
            "b_max": "4000",
            "positivity_enclosure": m3_enc,
            "all_b_unconditional_positivity_claimed": False,
        },
    }
    assert c5sm.classify_sm_submission(base)["status"] == "PASS"

    # Mutate 1: corrupt W+- g2 -> REJECT[UNIT-CLASH]
    mut1 = deepcopy(base)
    mut1["species"]["w_boson"]["g2"] = "13/5"
    assert c5sm.classify_sm_submission(mut1)["code"] == "UNIT-CLASH"

    # Mutate 2: remove W+- DH beta -> HOLD[MISSING-W-SECTOR]
    mut2 = deepcopy(base)
    mut2["species"]["w_boson"]["beta"] = None
    assert c5sm.classify_sm_submission(mut2)["code"] == "MISSING-W-SECTOR"

    # Mutate 3: substitute HMRV 1/2-size beta as primary -> REJECT[BETA-FACTOR2]
    mut3 = deepcopy(base)
    mut3["species"]["dirac_spinor"]["beta"] = "-1/720"
    assert c5sm.classify_sm_submission(mut3)["code"] == "BETA-FACTOR2"

    # Mutate 4 (Krypton #698 finding 1): b_max=4054 < asym 4056.003 MUST STILL BE REJECTED (with OR without enclosure!)
    mut4a = deepcopy(base)
    mut4a["m_ir_control"]["b_max"] = "4054"
    assert c5sm.classify_sm_submission(mut4a)["code"] == "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE"
    mut4b = deepcopy(mut4a)
    del mut4b["m_ir_control"]["positivity_enclosure"]
    assert c5sm.classify_sm_submission(mut4b)["code"] == "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE"

    # Mutate 5 (Argon #691): c1=28.0033 fails global C_0>=0 -> REJECT[C0-NOT-GLOBALLY-POSITIVE]
    mut5_c1 = deepcopy(base)
    mut5_c1["m_ir_control"]["c1"] = "280033/10000"
    mut5_c1["m_ir_control"]["b_max"] = "500"
    assert c5sm.classify_sm_submission(mut5_c1)["code"] == "C0-NOT-GLOBALLY-POSITIVE"

    # Mutate 6 (Krypton #698 finding 2): nonreduced_MPl with pole_coeff="0" & flag=True -> REJECT[PLANCK-NORM]
    mut6_pole = deepcopy(base)
    mut6_pole["planck_convention"] = "nonreduced_MPl"
    mut6_pole["graviton_pole_coeff"] = "0"
    mut6_pole["planck_conversion_8pi_applied"] = True
    assert c5sm.classify_sm_submission(mut6_pole)["code"] == "PLANCK-NORM"
    mut6_ok = deepcopy(mut6_pole)
    mut6_ok["graviton_pole_coeff"] = "8"
    assert c5sm.classify_sm_submission(mut6_ok)["status"] == "PASS"

    # Mutate 7 (Krypton #698 finding 3): b_max=1e35 with bare Boolean tail budget -> REJECT[NONQUANTITATIVE-TAIL-BUDGET]
    mut7_bool = deepcopy(base)
    mut7_bool["m_ir_control"] = {
        "m_IR_over_M": "1/1000000",
        "c1": "281/10",
        "b_max": "100000000000000000000000000000000000",
        "eikonal_tail_budget_disclosed": True,
        "all_b_unconditional_positivity_claimed": False,
    }
    assert c5sm.classify_sm_submission(mut7_bool)["code"] == "NONQUANTITATIVE-TAIL-BUDGET"

    # Mutate 8: tampered SHA-256 on positivity_enclosure -> REJECT[UNVERIFIED-ENCLOSURE-ARTIFACT]
    mut8_sha = deepcopy(base)
    mut8_sha["m_ir_control"]["positivity_enclosure"] = {
        "artifact_path": "results/m3_results.json",
        "artifact_sha256": "0" * 64,
    }
    assert c5sm.classify_sm_submission(mut8_sha)["code"] == "UNVERIFIED-ENCLOSURE-ARTIFACT"

    # Mutate 9: flip BDS08 sign under lorentzian_standard -> REJECT[BETA-MISMATCH]
    mut9 = deepcopy(base)
    mut9["species"]["w_boson"]["beta"] = "-1/240"
    assert c5sm.classify_sm_submission(mut9)["code"] == "BETA-MISMATCH"

    # Mutate 10: pass float -> INVALID without uncaught exception
    mut10 = deepcopy(base)
    mut10["species"]["w_boson"]["g2"] = 2.8
    assert c5sm.classify_sm_submission(mut10)["status"] == "INVALID"

    # Mutate 11 (Krypton #881 trust-boundary probe 1): self-hashed JSON stub claiming min_C0_on_0_10_lower="1"
    stub_bytes = json.dumps({
        "continuum_positivity_enclosures": {
            "per_c1_global_C0_status": {
                "281/10": {"global_C0_nonnegative_certified": True, "min_C0_on_0_10_lower": "1"}
            }
        }
    }).encode("utf-8")
    (tmp_path / "stub.json").write_bytes(stub_bytes)
    stub_sha = hashlib.sha256(stub_bytes).hexdigest()
    mut11_stub = deepcopy(base)
    mut11_stub["m_ir_control"]["positivity_enclosure"] = {"artifact_path": "stub.json", "artifact_sha256": stub_sha}
    assert c5sm.classify_sm_submission(mut11_stub, artifact_root=tmp_path)["code"] == "UNTRUSTED-ENCLOSURE-ARTIFACT"
    assert c5sm.classify_sm_submission(
        mut11_stub, artifact_root=tmp_path, trusted_enclosure_sha256={stub_sha}
    )["code"] == "UNVERIFIED-ENCLOSURE-ARTIFACT"

    # Registry adversarial checks (Krypton #698 finding 4 & #881 trust-boundary probe 2)
    reg_zero = {r: {"status": "APPROVED", "sha256": "0" * 64} for r in c5sm.REQUIRED_ERRATUM60_ROLES}
    assert c5sm.evaluate_erratum60_registry(reg_zero)["link1_global_verdict"] == "LINK1-CONDITIONAL"
    reg_zero_nofiles = c5sm.evaluate_erratum60_registry(reg_zero, verify_files=False, verify_git_commits=False)
    assert reg_zero_nofiles["link1_global_verdict"] == "LINK1-CONDITIONAL" and reg_zero_nofiles["approved_count"] == 0

    # Real ephemeral git repository verifying R04 (LINK1-PASS), R05 (txt + '0000000'), R06 (txt + real commit), and tamper
    subprocess.run(["git", "-C", str(tmp_path), "init", "-q"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "config", "user.email", "test@local"], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "config", "user.name", "Verifier"], check=True)
    reg_txt_zero = {}
    reg_txt_real = {}
    reg_real = {}
    for idx, role in enumerate(c5sm.REQUIRED_ERRATUM60_ROLES, start=1):
        t_rel = f"plain_{idx}.txt"
        t_raw = f"plain text {idx} {role}\n".encode("utf-8")
        (tmp_path / t_rel).write_bytes(t_raw)
        j_rel = f"slot_{idx}_{role}.json"
        j_raw = json.dumps(
            {"erratum60_role": role, "approval_status": "APPROVED", "verdict": "CERTIFIED-PASS", "idx": idx},
            sort_keys=True,
        ).encode("utf-8")
        (tmp_path / j_rel).write_bytes(j_raw)
        reg_txt_zero[role] = {"status": "APPROVED", "sha256": hashlib.sha256(t_raw).hexdigest(), "artifact_path": t_rel, "commit": "0000000"}
        reg_txt_real[role] = {"status": "APPROVED", "sha256": hashlib.sha256(t_raw).hexdigest(), "artifact_path": t_rel, "commit": ""}
        reg_real[role] = {"status": "APPROVED", "sha256": hashlib.sha256(j_raw).hexdigest(), "artifact_path": j_rel, "commit": ""}
    subprocess.run(["git", "-C", str(tmp_path), "add", "."], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "commit", "-q", "-m", "test fixture"], check=True)
    head_sha = subprocess.run(["git", "-C", str(tmp_path), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    for role in c5sm.REQUIRED_ERRATUM60_ROLES:
        reg_txt_real[role]["commit"] = head_sha
        reg_real[role]["commit"] = head_sha

    assert c5sm.evaluate_erratum60_registry(reg_txt_zero, artifact_root=tmp_path)["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert c5sm.evaluate_erratum60_registry(reg_txt_real, artifact_root=tmp_path)["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert c5sm.evaluate_erratum60_registry(reg_real, artifact_root=tmp_path)["link1_global_verdict"] == "LINK1-PASS"

    # Krypton #1089 residual check 1: verdict="UNCERTIFIED" (substring trap!) MUST reject!
    uncert_rel = "slot_1_uncertified.json"
    uncert_raw = json.dumps(
        {"erratum60_role": c5sm.REQUIRED_ERRATUM60_ROLES[0], "approval_status": "APPROVED", "verdict": "UNCERTIFIED"},
        sort_keys=True,
    ).encode("utf-8")
    (tmp_path / uncert_rel).write_bytes(uncert_raw)
    subprocess.run(["git", "-C", str(tmp_path), "add", uncert_rel], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "commit", "-q", "-m", "add uncertified role"], check=True)
    head2 = subprocess.run(["git", "-C", str(tmp_path), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    reg_uncert = deepcopy(reg_real)
    reg_uncert[c5sm.REQUIRED_ERRATUM60_ROLES[0]] = {
        "status": "APPROVED",
        "sha256": hashlib.sha256(uncert_raw).hexdigest(),
        "artifact_path": uncert_rel,
        "commit": head2,
    }
    res_uncert = c5sm.evaluate_erratum60_registry(reg_uncert, artifact_root=tmp_path)
    assert res_uncert["link1_global_verdict"] == "LINK1-CONDITIONAL" and res_uncert["approved_count"] == 6

    # Krypton #1089 residual check 2: default M3 allowlist is pinned to audited constant (appending newline rejects!)
    assert c5sm._default_trusted_enclosure_digests() == frozenset({c5sm.PINNED_AUDITED_M3_RESULTS_SHA256})
    m3_nl = (RESULTS_DIR / "m3_results.json").read_bytes() + b"\n"
    (tmp_path / "m3_nl.json").write_bytes(m3_nl)
    mut12_nl = deepcopy(base)
    mut12_nl["m_ir_control"]["positivity_enclosure"] = {
        "artifact_path": "m3_nl.json",
        "artifact_sha256": hashlib.sha256(m3_nl).hexdigest(),
    }
    assert c5sm.classify_sm_submission(mut12_nl, artifact_root=tmp_path)["code"] == "UNTRUSTED-ENCLOSURE-ARTIFACT"

    # Tamper one file on disk -> drops back to LINK1-CONDITIONAL!
    (tmp_path / "slot_1_sm_light_spectrum.json").write_bytes(b"tampered")
    assert c5sm.evaluate_erratum60_registry(reg_real, artifact_root=tmp_path)["link1_global_verdict"] == "LINK1-CONDITIONAL"


def test_m5_lean_certified():
    m5 = json.loads((RESULTS_DIR / "m5_lean_status.json").read_text(encoding="utf-8"))
    assert verdict.grade_m5(m5)["grade"] == "CERTIFIED"
    assert m5["compiled_ok"] is True
    assert m5["warnings"] == 0
    assert m5["sorry_count"] == 0
    assert m5["native_decide_count"] == 0
    assert m5["theorem_count"] >= 12
    assert m5["live_mutations_killed"] >= 4
    assert m5["live_mutations_escaped"] == 0
    assert set(m5["axioms_used"]).issubset(verdict.ALLOWED_AXIOMS)


def test_m6_figures_arial_and_300dpi():
    hyg = reproduce.check_hygiene()
    assert hyg["banned_token_hits"] == 0
    assert hyg["control_byte_hits"] == 0
    assert hyg["rfc8259_json_strict"] is True
    assert hyg["figures_arial_only"] is True
    assert hyg["figures_300dpi"] is True
    assert hyg["pdf_count"] == 3 and hyg["png_count"] == 3


def test_deterministic_replay_and_every_leaf_handoff_tamper(tmp_path):
    results, handoff = reproduce.build_results_and_handoff()
    assert handoff["a4b_verdict"] == "A4B-CERTIFIED-SM-MATCHING"
    assert handoff["c5_sm_contract_verdict"] == "READY"
    assert handoff["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert handoff["core_link_1_status"] == "PARTIAL"

    # Verify committed files match deterministic rebuild byte-for-byte
    reproduce.check_handoff(HERE / "results.json", results)
    reproduce.check_handoff(HERE / "wave25_handoff.json", handoff)

    # Every-leaf tamper test across EVERY single leaf of wave25_handoff.json
    tmp_ho = tmp_path / "wave25_handoff.json"
    tmp_ho.write_text(reproduce.serialize(handoff), encoding="utf-8")
    reproduce.check_handoff(tmp_ho, handoff)

    leaf_paths = list(_leaves(handoff))
    assert len(leaf_paths) >= 40
    for path in leaf_paths:
        tampered = deepcopy(handoff)
        parent = tampered
        for key in path[:-1]:
            parent = parent[key]
        orig = parent[path[-1]]
        parent[path[-1]] = "__TAMPERED__" if orig != "__TAMPERED__" else "__TAMPERED_ALT__"
        tmp_ho.write_text(reproduce.serialize(tampered), encoding="utf-8")
        with pytest.raises(ValueError, match="differs"):
            reproduce.check_handoff(tmp_ho, handoff)


def test_report_has_honest_open_limits_and_hygiene():
    report = (HERE / "report.md").read_text(encoding="utf-8")
    assert "## Honest Open Limits" in report
    assert "A4B-CERTIFIED-SM-MATCHING" in report
    assert "LINK1-CONDITIONAL" in report
    assert BANNED not in report.lower().encode("utf-8")
