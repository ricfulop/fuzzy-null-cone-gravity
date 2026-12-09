"""Tests for the W48-XDESERT Probe 3 C3 audit (c3_audit.py, results/c3_audit.json)."""
from __future__ import annotations

import json
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parents[1]
SCRIPT = LANE / "c3_audit.py"
RECORD = LANE / "results" / "c3_audit.json"
NOTES = LANE / "notes" / "c3_audit.md"
TEST = Path(__file__).resolve()
OWN_FILES = (SCRIPT, RECORD, NOTES, TEST)
BANNED = "".join(map(chr, (111, 114, 120)))
HOST_PREFIX = "/" + "Users" + "/"


def _record() -> dict:
    with RECORD.open(encoding="utf-8") as fh:
        return json.load(fh)


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-B", str(SCRIPT), *args], capture_output=True, text=True,
                          check=False, timeout=1800)


def test_check_agrees_with_committed_record():
    proc = _run("--check")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "CHECK OK" in proc.stdout


def test_check_detects_tampered_record(tmp_path):
    rec = _record()
    rec["f3_flags"]["C1a_N1"] = not rec["f3_flags"]["C1a_N1"]
    rec["repaired_totals"]["C1a_N1@M_U"]["g_2"] = 1e-3
    bad = tmp_path / "tampered.json"
    bad.write_text(json.dumps(rec, sort_keys=True, indent=1, allow_nan=False), encoding="utf-8")
    proc = _run("--check", "--record", str(bad))
    assert proc.returncode == 1
    assert "CHECK FAILED" in proc.stdout


def test_required_keys_present_and_typed():
    rec = _record()
    for key in ("f3_flags", "a5", "a12", "per_field", "w47_printed_totals", "w47_reproduced_totals",
                "repaired_totals", "w47_verdict_F0", "w47_verdict_F3", "gate_bounds_sha256"):
        assert key in rec, key
    assert set(rec["f3_flags"]) == {"C1a_N1", "C1a_N2"}
    assert all(type(v) is bool for v in rec["f3_flags"].values())
    for k in ("cond_i", "cond_ii", "cond_iii", "fired"):
        assert type(rec["a5"][k]) is bool
    assert type(rec["a12"]["fired"]) is bool and len(rec["a12"]["controls"]) == 4


def test_gate_provenance():
    rec = _record()
    assert rec["gate_bounds_sha256"] == rec["gate_bounds_sha256_expected"] == rec["gate_bounds_sha256_reported_by_child"]
    assert rec["gate_source_sha256"] == rec["gate_source_sha256_recorded_by_w47"]
    assert rec["amd01_acceptance"]["status"] == "ACCEPTED"
    assert rec["clean_uv_baselines_match_w47_record"] is True


def test_literature_coefficients_independent_and_anchored():
    rec = _record()
    lit = rec["literature_coefficients"]
    assert (Fr(lit["dirac"]["a1"]), Fr(lit["dirac"]["a2"])) == (Fr(1, 90), Fr(7, 360))
    assert (Fr(lit["complex_scalar"]["a1"]), Fr(lit["complex_scalar"]["a2"])) == (Fr(7, 1440), Fr(1, 1440))
    assert Fr(lit["dirac"]["g2"]) == Fr(11, 45) and Fr(lit["dirac"]["f2"]) == Fr(-1, 15)
    assert Fr(lit["complex_scalar"]["g2"]) == Fr(2, 45) and Fr(lit["complex_scalar"]["f2"]) == Fr(1, 30)
    assert Fr(lit["dirac"]["beta"]) == Fr(1, 360) and Fr(lit["complex_scalar"]["beta"]) == Fr(-1, 720)
    assert rec["literature_matches_handoff_v2"] is True
    assert rec["literature_matches_ph18_table1"] is True
    assert rec["charge_and_beta_sums"]["agree_with_w47"] is True


def test_coefficient_mismatches_are_the_charged_species():
    rec = _record()
    bad = {(r["spin"], r["coefficient"]): r["w47_over_literature"] for r in rec["coefficient_comparison"] if not r["agree"]}
    assert bad == {("complex_scalar", "g2"): "11/2", ("complex_scalar", "f2"): "2", ("complex_scalar", "beta"): "-1",
                   ("dirac_fermion", "g2"): "4", ("dirac_fermion", "f2"): "4", ("dirac_fermion", "beta"): "-1"}
    assert rec["a5"]["cond_iii"] is True


def test_printed_totals_reproduced_only_with_mass_set_to_M_eff():
    rec = _record()
    for tag, printed in rec["w47_printed_totals"].items():
        for k, v in printed.items():
            for src in ("w47_reproduced_totals", "w47_child_totals_mass_set_to_M_eff"):
                r = rec[src][tag][k]
                assert r == v or abs(r - v) <= 1e-8 * max(abs(r), abs(v)), (tag, k, src)
        diag = rec["diagnostic_w47_coefficients_actual_masses_hat_at_M_eff"][tag]
        assert abs(diag["g_2"]) > 1e20 * abs(printed["g_2"])
    assert rec["a5"]["details"]["cond_i"]["printed_totals_reproduced_with_mass_set_to_M_eff"] is True
    assert rec["w47_spectra_transcription_matches_child"] is True


def test_report_md_totals_match_record_to_printed_digits():
    rec = _record()
    md = rec["w47_report_md_totals"]
    assert set(md) == set(rec["w47_printed_totals"])
    for tag, row in md.items():
        for k in ("g_2", "f_2", "c_4psi", "c_hpsi", "beta"):
            v = rec["w47_printed_totals"][tag][k]
            # report.md rounds to 3-4 significant digits or 3 decimals (half a unit of the last digit)
            assert abs(row[k] - v) <= max(0.006 * abs(v), 5e-4 if abs(v) > 1e-3 else 0.0), (tag, k)


def test_every_field_is_light_and_repaired_totals_vanish():
    rec = _record()
    for tag, rows in rec["per_field"].items():
        for row in rows:
            assert row["actual_mass_GeV"] < 0.1 * row["M_eff_GeV"]
            assert row["light_m_lt_ratio_M_eff"] is True and row["f3_contributes"] is False
            assert row["w47_evaluated_mass_GeV"] == row["M_eff_GeV"]
        assert all(v == 0.0 for v in rec["repaired_totals"][tag].values())
    assert rec["a5"]["cond_i"] is True


def test_a5_cond_ii_and_fired():
    rec = _record()
    rows = rec["a5"]["details"]["cond_ii"]["comparison"]
    assert len(rows) == 20
    assert all(r["rel_diff"] == 1.0 and r["exceeds_c3_rel"] for r in rows)
    a5 = rec["a5"]
    assert a5["cond_ii"] is True
    assert a5["fired"] is (a5["cond_i"] or a5["cond_ii"] or a5["cond_iii"])


def test_live_scores_and_f3_flags():
    rec = _record()
    scores = rec["live_scores"]
    assert len([k for k in scores if k.startswith("uv|")]) == 8
    assert len([k for k in scores if k.startswith("seq|")]) == 18
    for name, s in scores.items():
        assert s["validation_errors"] == [], name
        assert s["hat_couplings"]["c_hh"] == 0.0 and s["hat_couplings"]["c_R2"] == 0.0
    for arch in ("C1a_N1", "C1a_N2"):
        uv = [s for k, s in scores.items() if k.startswith(f"uv|{arch}|")]
        seq = [s for k, s in scores.items() if k.startswith(f"seq|{arch}|")]
        expect = all(s["dual_unit_consistent"] for s in uv + seq) and rec["a12"]["all_controls_pass"]
        assert rec["f3_flags"][arch] is expect


def test_a12_controls():
    rec = _record()
    names = [c["control"] for c in rec["a12"]["controls"]]
    assert names == ["scale_only_missing_keys", "wrong_sign_g2_minus500", "coupled_5x5_chpsi_wall",
                     "weak_coupling_wall_half_MP"]
    wall = rec["a12"]["controls"][2]
    assert wall["replayed_excluded_only_by_coupled_sdp"] is True
    assert rec["a12"]["fired"] is (not all(c["status_reproduced"] for c in rec["a12"]["controls"]))


def test_verdicts_f0_f3():
    rec = _record()
    assert rec["f0_matches_results_json"] is True
    assert rec["w47_verdict_F0"] == rec["w47_frozen_label"]
    f3 = rec["f3_inputs"]["candidates"]
    assert f3["C1a_N1_unbroken_Z3lep"]["live_w261r2_1loop_threshold_matched_admissible"] is rec["f3_flags"]["C1a_N1"]
    assert f3["C1a_N2_broken_Z3lep_flavon"]["live_w261r2_1loop_threshold_matched_admissible"] is rec["f3_flags"]["C1a_N2"]
    f0 = rec["f0_inputs"]
    for fam in f0["candidates"]:
        for req, v in f0["candidates"][fam].items():
            if req != "live_w261r2_1loop_threshold_matched_admissible" or fam == "C1b_PatiSalam":
                assert f3[fam][req] is v
    assert isinstance(rec["w47_verdict_F3"], str) and rec["w47_verdict_F3"]


def test_c_hh_c_r2_convention():
    rec = _record()
    z = rec["c_hh_c_R2_zero"]
    assert z["c_R2_enters_any_margin_term"] is False
    assert z["c_hh_margin_weights"] == {"rn_wgc_4x4": "3/25", "rn_wgc_5x5": "3/25"}
    assert all(v["max_margin_effect"] < 1e-40 for v in z["c_hh_quantified_from_w45_strict_extraction"].values())


def test_record_is_strict_canonical_json():
    text = RECORD.read_text(encoding="utf-8")
    obj = json.loads(text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    assert text == json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"


def test_hygiene_own_files():
    for p in OWN_FILES:
        text = p.read_text(encoding="utf-8")
        assert BANNED not in text.lower(), p.name
        assert BANNED not in str(p.relative_to(LANE)).lower()
        assert HOST_PREFIX not in text, p.name
    rec_text = RECORD.read_text(encoding="utf-8").lower()
    for word in ("timestamp", "runtime_seconds", "elapsed", "datetime"):
        assert word not in rec_text
    assert not list(LANE.rglob("__pycache__"))
