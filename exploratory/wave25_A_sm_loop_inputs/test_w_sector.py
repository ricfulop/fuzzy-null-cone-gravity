"""Wave 25 Lane A, Unit 3 tests: W-sector declaration (gate unit3_w_sector_design_gate.json).

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_w_sector.py
Each mutation test changes one input in memory and must be detected by the named check.
The checks are the same functions the builder and the real tests call.
"""
import hashlib
import json
import os
import re

import pytest

import build_w_sector as bw

HERE = os.path.dirname(os.path.abspath(__file__))
NEW_FILES = bw.MANIFEST_FILES + ["unit3_files.sha256.json"]
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally


def banned_hits(text):
    """Banned-token hits in a text, case-insensitive. An empty list means clean."""
    return [BANNED] if BANNED in text.lower() else []


def _ph18():
    return bw.read_text(bw.PH18_TEXT)


def _af24():
    return bw.read_text(bw.AF24_TEXT)


def _gate_obj():
    with open(bw.GATE, encoding="utf-8") as fh:
        return bw.strict_loads(fh.read())


def _current_checks(ph18=None, af24=None):
    ph18 = _ph18() if ph18 is None else ph18
    af24 = _af24() if af24 is None else af24
    return bw.run_checks(ph18, af24, bw.sha256_file(bw.GATE))


def _mutate(raw, pattern, repl):
    """Whitespace-tolerant regex mutation that must change the text exactly once."""
    out, n = re.subn(pattern, repl, raw, count=1)
    assert n == 1 and out != raw, "mutation did not apply: " + pattern
    return out


def _declaration_text():
    with open(bw.OUT, encoding="utf-8") as fh:
        return fh.read()


# ---- real tests --------------------------------------------------------------

def test_T1_gate_is_strict_json_with_six_tasks():
    gate = _gate_obj()
    assert [t["id"] for t in gate["tasks"]] == ["W1", "W2", "W3", "W4", "W5", "W6"]
    assert gate["status"] == "FROZEN_BEFORE_COMPUTATION"


def test_T2_stored_source_hashes_and_gate_binding():
    assert bw.sha256_file(bw.PH18_TEXT) == bw.PH18_TEXT_SHA
    assert bw.sha256_file(bw.AF24_TEXT) == bw.AF24_TEXT_SHA
    assert re.fullmatch(r"[0-9a-f]{64}", bw.PH18_PDF_SHA)
    assert bw.gate_problems(_gate_obj()) == []


def test_W1_unitary_gauge_yang_mills_and_eq30_locators():
    res = _current_checks()
    assert res["W1"]["status"] == "PASS", res["W1"]["locators"]
    assert all(res["W1"]["locators"].values())


def test_W2_spinor_row_equals_unit1_anchor_exactly():
    res = _current_checks()
    assert res["W2"]["status"] == "PASS"
    assert res["W2"]["ph18_spinor_row"] == {"c1": "1/90", "c2": "7/360"}
    assert res["W2"]["unit1_spinor_anchor"] == {"c1": "1/90", "c2": "7/360"}


def test_W3_af24_vector_pair_equals_ph18_vector_row_and_carries_eq_3_34():
    res = _current_checks()
    assert res["W3"]["status"] == "PASS"
    assert res["W3"]["af24_delta0_pair"] == {"c1": "29/160", "c2": "27/160"}
    assert res["W3"]["ph18_vector_row"] == {"c1": "29/160", "c2": "27/160"}
    assert res["W3"]["af24_eq_label"] == "(3.34)"


def test_W4_applicability_text_statements():
    res = _current_checks()
    assert res["W4"]["status"] == "PASS"
    assert all(res["W4"]["af24_delta_definitions"].values())
    assert res["W4"]["ph18_unitary_gauge"] is True
    assert res["W4"]["ph18_yang_mills_form"] is True


def test_W5_spin1_mixed_rff_is_open_with_a_search_log():
    res = _current_checks()
    assert res["W5"]["status"] == "OPEN"
    assert res["W5"]["spin1_mixed_rff_found"] is False
    assert len(res["W5"]["searches"]) >= 5
    assert all(s["spin1_mixed_rff_found"] is False for s in res["W5"]["searches"])


def test_declaration_passes_the_byte_identity_verifier():
    assert bw.verify_declaration_bytes(_declaration_text()) == []


def test_sha_record_matches_the_declaration_bytes():
    with open(bw.OUT, "rb") as fh:
        data = fh.read()
    with open(bw.OUT_SHA, encoding="utf-8") as fh:
        rec = bw.strict_loads(fh.read())
    assert rec["bytes"] == len(data)
    assert rec["sha256"] == hashlib.sha256(data).hexdigest()


def test_declared_w_row_is_sourced_cites_eq_3_34_and_rff_is_open():
    decl = bw.strict_loads(_declaration_text())
    w = decl["species"][0]
    assert (w["eh_c1_per_nc_q4_alpha2_over_m4"], w["eh_c2_per_nc_q4_alpha2_over_m4"]) == ("29/160", "27/160")
    assert w["eh_status"] == "SOURCED" and w["rff_status"] == "OPEN"
    assert "AF24 eq. (3.34)" in w["eh_source"] and "(3.33)" not in w["eh_source"]
    assert decl["verdict"]["W_EH"] == "PASS" and decl["verdict"]["W_RFF"] == "OPEN"


def test_numeric_w_value_at_declared_mass():
    import mpmath as mp
    val = mp.mpf(29) / 160 / mp.mpf(bw.M_W_GEV) ** 4
    got = mp.mpf(bw.w_numeric_c1_c2_per_gev4()["c1_per_alpha2_gev_minus4"])
    assert abs(got - val) / val < mp.mpf("1e-9")


def test_all_new_json_is_strict_rfc8259():
    for name in ["unit3_w_sector_design_gate.json", "w_sector_v1.json", "w_sector_v1.sha256.json", "unit3_files.sha256.json", "w5_handoff_v1.json"]:
        with open(os.path.join(HERE, name), encoding="utf-8") as fh:
            bw.strict_loads(fh.read())


def test_banned_token_absent_from_new_files_and_names():
    for name in NEW_FILES:
        assert BANNED not in name.lower(), name
        with open(os.path.join(HERE, name), encoding="utf-8") as fh:
            assert banned_hits(fh.read()) == [], name


def test_W6_file_manifest_matches_every_new_file_on_disk():
    with open(bw.MANIFEST, encoding="utf-8") as fh:
        assert bw.manifest_problems(fh.read()) == []


def test_voxel477_convention_tripwires_hold_for_unit1_and_unit3():
    with open(bw.UNIT1_JSON, encoding="utf-8") as fh:
        assert bw.unit1_convention_problems(bw.strict_loads(fh.read())) == []
    assert bw.curvature_key_problems(bw.strict_loads(_declaration_text())) == []


def test_W5_handoff_checks_pass_on_the_archived_producer_json():
    raw, lumen, unit1, decl = _w5_inputs()
    checks = bw.w5_handoff_checks(lumen, hashlib.sha256(raw).hexdigest(), unit1, decl)
    assert [c["id"] for c in checks] == ["V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9"]
    assert all(c["status"] == "PASS" for c in checks), [c for c in checks if c["status"] != "PASS"]


def test_W5_record_on_disk_stays_open_and_binds_the_archive():
    with open(bw.W5_OUT, encoding="utf-8") as fh:
        rec = bw.strict_loads(fh.read())
    assert rec["handoff_checks"] == "PASS"
    assert rec["W5_status"] == "OPEN" and rec["gate"]["criterion_met"] is False
    assert rec["source"]["json_sha256"] == bw.LUMEN_JSON_SHA
    with open(bw.LUMEN_JSON, "rb") as fh:
        assert hashlib.sha256(fh.read()).hexdigest() == bw.LUMEN_JSON_SHA


def test_W5_criterion_text_is_the_frozen_gate_wording():
    w5 = [t for t in _gate_obj()["tasks"] if t["id"] == "W5"][0]
    assert bw.W5_CRITERION in json.dumps(w5, ensure_ascii=False)


# ---- mutation tests: each must be detected by the named check ---------------------

def test_M1_changed_vector_row_is_detected_by_W3():
    ph18 = _mutate(_ph18(), r"vector\s+29/160\s+27/160", "vector 28/160 27/160")
    assert _current_checks(ph18=ph18)["W3"]["status"] == "FAIL"


def test_M2_dropped_unitary_gauge_phrase_is_detected_by_W1_and_W4():
    ph18 = _mutate(_ph18(), r"in the\s+unitary gauge", "in the R_xi gauge")
    res = _current_checks(ph18=ph18)
    assert res["W1"]["status"] == "FAIL"
    assert res["W4"]["status"] == "FAIL"


def test_M3_changed_spinor_anchor_is_detected_by_W2():
    ph18 = _mutate(_ph18(), r"spinor\s+1/90\s+7/360", "spinor 1/90 7/361")
    assert _current_checks(ph18=ph18)["W2"]["status"] == "FAIL"


def test_M4_changed_af24_vector_pair_is_detected_by_W3():
    af24 = _af24()
    start = af24.index(bw.AF24_VECTOR_PHRASE)
    m = re.search(r"29(\s+)160", af24[start:])
    assert m is not None
    pos = start + m.start()
    mutated = af24[:pos] + "28" + af24[pos + 2:]
    assert mutated != af24
    assert _current_checks(af24=mutated)["W3"]["status"] == "FAIL"


def test_M5_removed_dipole_definition_is_detected_by_W4():
    af24 = _af24()
    mutated = re.sub(r"dipole\s+coupling\s+is\s+proportional", "dipole coupling is scaled", af24, count=1)
    assert mutated != af24
    assert _current_checks(af24=mutated)["W4"]["status"] == "FAIL"


def test_M6_removed_vector_row_makes_the_parser_fail():
    ph18 = _mutate(_ph18(), r"vector\s+29/160\s+27/160", "")
    with pytest.raises(ValueError):
        bw.parse_ph18_rows(ph18)


def test_M7_mutated_declaration_text_is_detected_by_the_byte_verifier():
    raw = _declaration_text()
    assert bw.verify_declaration_bytes(raw) == []
    mutated = _mutate(raw, r'"eh_c1_per_nc_q4_alpha2_over_m4": "29/160"',
                      '"eh_c1_per_nc_q4_alpha2_over_m4": "28/160"')
    assert bw.verify_declaration_bytes(mutated) != []


def test_M8_gate_pdf_hash_mutation_is_detected_by_the_gate_binding():
    gate = _gate_obj()
    assert bw.gate_problems(gate) == []
    gate["sources"][0]["pdf_sha256"] = "0" * 64
    assert bw.gate_problems(gate) != []


def test_M8b_gate_task_id_mutation_is_detected_by_the_gate_binding():
    gate = _gate_obj()
    gate["tasks"][0]["id"] = "W9"
    assert bw.gate_problems(gate) != []


def test_M9_banned_token_insertion_is_detected_by_the_hygiene_scan():
    raw = _declaration_text()
    assert banned_hits(raw) == []
    mutated = _mutate(raw, r'"Unit 3', '"Unit 3 ' + BANNED)
    assert banned_hits(mutated) != []


def test_M10_nan_in_json_is_rejected_by_the_strict_loader():
    with pytest.raises(ValueError):
        bw.strict_loads('{"x": NaN}')


def test_M11_changed_af24_vector_label_is_detected_by_W3():
    af24 = _af24()
    i = af24.index(bw.AF24_VECTOR_PHRASE)
    j = af24.index(bw.AF24_VECTOR_LABEL, i)
    mutated = af24[:j] + "(3.33)" + af24[j + len(bw.AF24_VECTOR_LABEL):]
    assert mutated != af24
    res = _current_checks(af24=mutated)
    assert res["W3"]["af24_eq_label"] == "(3.33)"
    assert res["W3"]["status"] == "FAIL"


def test_M12_changed_manifest_sha_is_detected_by_the_manifest_check():
    with open(bw.MANIFEST, encoding="utf-8") as fh:
        raw = fh.read()
    assert bw.manifest_problems(raw) == []
    mutated = _mutate(raw, r'"sha256": "[0-9a-f]{64}"', '"sha256": "' + "0" * 64 + '"')
    assert bw.manifest_problems(mutated) != []


def test_M13_dropped_manifest_entry_is_detected_by_the_manifest_check():
    with open(bw.MANIFEST, encoding="utf-8") as fh:
        raw = fh.read()
    obj = bw.strict_loads(raw)
    obj["files"] = obj["files"][1:]
    mutated = bw.dumps_strict(obj)
    assert mutated != raw
    assert bw.manifest_problems(mutated) != []


def test_M14_changed_unit1_planck_mass_is_detected_by_the_convention_tripwire():
    with open(bw.UNIT1_JSON, encoding="utf-8") as fh:
        obj = bw.strict_loads(fh.read())
    assert bw.unit1_convention_problems(obj) == []
    obj["normalization"]["M_Pl_GeV_non_reduced"] = "2.43536e18"
    assert bw.unit1_convention_problems(obj) != []


def test_M15_removed_unit1_sign_convention_is_detected_by_the_convention_tripwire():
    with open(bw.UNIT1_JSON, encoding="utf-8") as fh:
        obj = bw.strict_loads(fh.read())
    del obj["dh_spinor_basis"]["sign_convention"]
    assert bw.unit1_convention_problems(obj) != []


def test_M16_curvature_key_in_the_declaration_is_detected_by_the_key_tripwire():
    decl = bw.strict_loads(_declaration_text())
    assert bw.curvature_key_problems(decl) == []
    decl["species"][0]["RiemFF_per_nc_q2"] = "1/360"
    assert bw.curvature_key_problems(decl) != []


def _w5_inputs():
    with open(bw.LUMEN_JSON, "rb") as fh:
        raw = fh.read()
    lumen = bw.strict_loads(raw.decode("utf-8"))
    unit1 = bw.strict_loads(bw.read_text(bw.UNIT1_JSON))
    return raw, lumen, unit1, bw.build_declaration()


def _w5_failed(lumen, raw_sha, unit1, decl):
    return [c["id"] for c in bw.w5_handoff_checks(lumen, raw_sha, unit1, decl) if c["status"] != "PASS"]


def test_M17_changed_w_riem_coefficient_is_detected_by_V4_and_V7():
    raw, lumen, unit1, decl = _w5_inputs()
    lumen["drummond_hathrell_a6"]["species"]["w_boson"]["alpha_over_pi_m2"]["RiemFF_equals_CFF"] = "1/241"
    failed = _w5_failed(lumen, hashlib.sha256(raw).hexdigest(), unit1, decl)
    assert "V4" in failed and "V7" in failed


def test_M18_flipped_dirac_ricci_sign_is_detected_by_V3():
    raw, lumen, unit1, decl = _w5_inputs()
    lumen["drummond_hathrell_a6"]["species"]["dirac_spinor"]["alpha_over_pi_m2"]["RicFF"] = "-13/360"
    assert "V3" in _w5_failed(lumen, hashlib.sha256(raw).hexdigest(), unit1, decl)


def test_M19_changed_xi_dependence_is_detected_by_V5():
    raw, lumen, unit1, decl = _w5_inputs()
    lumen["drummond_hathrell_a6"]["species"]["w_boson"]["xi_dependence_RF2_in_alpha_over_pi_m2"] = "-1/24"
    assert "V5" in _w5_failed(lumen, hashlib.sha256(raw).hexdigest(), unit1, decl)


def test_M20_changed_handoff_w_eh_is_detected_by_V8():
    raw, lumen, unit1, decl = _w5_inputs()
    lumen["euler_heisenberg"]["species"]["w_boson"]["alpha1_over_alpha2_m4"] = "28/160"
    assert "V8" in _w5_failed(lumen, hashlib.sha256(raw).hexdigest(), unit1, decl)


def test_M21_mutated_archive_bytes_are_detected_by_V1():
    raw, lumen, unit1, decl = _w5_inputs()
    text = _mutate(raw.decode("utf-8"), r'"RiemFF_equals_CFF"\s*:\s*"1/240"', '"RiemFF_equals_CFF": "1/241"')
    assert "V1" in _w5_failed(bw.strict_loads(text), hashlib.sha256(text.encode("utf-8")).hexdigest(), unit1, decl)


def test_M22_changed_declared_w_eh_is_detected_by_V8():
    raw, lumen, unit1, decl = _w5_inputs()
    decl["species"][0]["eh_c2_per_nc_q4_alpha2_over_m4"] = "26/160"
    assert "V8" in _w5_failed(lumen, hashlib.sha256(raw).hexdigest(), unit1, decl)


def test_M23_broken_spin_rule_is_detected_by_V6():
    raw, lumen, unit1, decl = _w5_inputs()
    lumen["drummond_hathrell_a6"]["species"]["w_boson"]["beta_Lag_over_alpha_pi_m2"] = "1/241"
    assert "V6" in _w5_failed(lumen, hashlib.sha256(raw).hexdigest(), unit1, decl)
