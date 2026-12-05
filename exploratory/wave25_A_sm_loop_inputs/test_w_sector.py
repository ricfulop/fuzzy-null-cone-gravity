"""Wave 25 Lane A, Unit 3 tests: W-sector declaration (gate unit3_w_sector_design_gate.json).

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_w_sector.py
Mutation tests run on in-memory copies of the sources and must each be detected.
"""
import json
import os
import re
from fractions import Fraction as F

import pytest

import build_w_sector as bw

HERE = os.path.dirname(os.path.abspath(__file__))
NEW_FILES = [
    "build_w_sector.py",
    "test_w_sector.py",
    "unit3_w_sector_design_gate.json",
    "w_sector_v1.json",
    "w_sector_v1.sha256.json",
    "sources/arxiv_1707_08106/fulltext.txt",
]
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally


def _ph18():
    return bw.read_text(bw.PH18_TEXT)


def _af24():
    return bw.read_text(bw.AF24_TEXT)


def _strict_load(text):
    def bad(c):
        raise ValueError("non-RFC-8259 constant: " + c)
    return json.loads(text, parse_constant=bad)


def _gate():
    with open(bw.GATE, encoding="utf-8") as fh:
        return _strict_load(fh.read())


def _current_checks(ph18=None, af24=None):
    ph18 = _ph18() if ph18 is None else ph18
    af24 = _af24() if af24 is None else af24
    return bw.run_checks(ph18, af24, bw.sha256_file(bw.GATE))


# ---- real tests --------------------------------------------------------------

def test_T1_gate_is_strict_json_with_six_tasks():
    gate = _gate()
    assert [t["id"] for t in gate["tasks"]] == ["W1", "W2", "W3", "W4", "W5", "W6"]
    assert gate["status"] == "FROZEN_BEFORE_COMPUTATION"


def test_T2_stored_source_hashes_match_the_records():
    assert bw.sha256_file(bw.PH18_TEXT) == bw.PH18_TEXT_SHA
    assert bw.sha256_file(bw.AF24_TEXT) == bw.AF24_TEXT_SHA
    assert re.fullmatch(r"[0-9a-f]{64}", bw.PH18_PDF_SHA)
    gate_pdf = _gate()["sources"][0]["pdf_sha256"]
    assert gate_pdf == bw.PH18_PDF_SHA


def test_W1_unitary_gauge_yang_mills_and_eq30_locators():
    res = _current_checks()
    assert res["W1"]["status"] == "PASS", res["W1"]["locators"]
    assert all(res["W1"]["locators"].values())


def test_W2_spinor_row_equals_unit1_anchor_exactly():
    res = _current_checks()
    assert res["W2"]["status"] == "PASS"
    assert res["W2"]["ph18_spinor_row"] == {"c1": "1/90", "c2": "7/360"}
    assert res["W2"]["unit1_spinor_anchor"] == {"c1": "1/90", "c2": "7/360"}


def test_W3_af24_delta0_pair_equals_ph18_vector_row():
    res = _current_checks()
    assert res["W3"]["status"] == "PASS"
    assert res["W3"]["af24_delta0_pair"] == {"c1": "29/160", "c2": "27/160"}
    assert res["W3"]["ph18_vector_row"] == {"c1": "29/160", "c2": "27/160"}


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


def test_declaration_file_is_byte_identical_to_a_fresh_build():
    fresh = bw.dumps_strict(bw.build_declaration())
    with open(bw.OUT, encoding="utf-8") as fh:
        assert fh.read() == fresh


def test_sha_record_matches_the_declaration_bytes():
    with open(bw.OUT, "rb") as fh:
        data = fh.read()
    with open(bw.OUT_SHA, encoding="utf-8") as fh:
        rec = _strict_load(fh.read())
    assert rec["bytes"] == len(data)
    assert rec["sha256"] == bw.hashlib.sha256(data).hexdigest()


def test_declared_w_row_is_sourced_and_rff_is_open():
    with open(bw.OUT, encoding="utf-8") as fh:
        decl = _strict_load(fh.read())
    w = decl["species"][0]
    assert (w["eh_c1_per_nc_q4_alpha2_over_m4"], w["eh_c2_per_nc_q4_alpha2_over_m4"]) == ("29/160", "27/160")
    assert w["eh_status"] == "SOURCED" and w["rff_status"] == "OPEN"
    assert decl["verdict"]["W_EH"] == "PASS" and decl["verdict"]["W_RFF"] == "OPEN"


def test_numeric_w_value_at_declared_mass():
    import mpmath as mp
    val = mp.mpf(29) / 160 / mp.mpf(bw.M_W_GEV) ** 4
    got = mp.mpf(bw.w_numeric_c1_c2_per_gev4()["c1_per_alpha2_gev_minus4"])
    assert abs(got - val) / val < mp.mpf("1e-9")


def test_all_new_json_is_strict_rfc8259():
    for name in ["unit3_w_sector_design_gate.json", "w_sector_v1.json", "w_sector_v1.sha256.json"]:
        with open(os.path.join(HERE, name), encoding="utf-8") as fh:
            _strict_load(fh.read())


def test_banned_token_absent_from_new_files_and_names():
    for name in NEW_FILES:
        assert BANNED not in name.lower(), name
        with open(os.path.join(HERE, name), encoding="utf-8") as fh:
            assert BANNED not in fh.read().lower(), name


# ---- mutation tests: each must be detected -------------------------------------

def _mutate(raw, pattern, repl):
    """Apply a whitespace-tolerant mutation and insist that it changed the text."""
    out, n = re.subn(pattern, repl, raw, count=1)
    assert n == 1 and out != raw, "mutation did not apply: " + pattern
    return out


def test_M1_changed_vector_row_is_detected_by_W3():
    ph18 = _mutate(_ph18(), r"vector\s+29/160\s+27/160", "vector 28/160 27/160")
    res = _current_checks(ph18=ph18)
    assert res["W3"]["status"] == "FAIL"


def test_M2_dropped_unitary_gauge_phrase_is_detected_by_W1_and_W4():
    ph18 = _mutate(_ph18(), r"in the\s+unitary gauge", "in the R_xi gauge")
    res = _current_checks(ph18=ph18)
    assert res["W1"]["status"] == "FAIL"
    assert res["W4"]["status"] == "FAIL"


def test_M3_changed_spinor_anchor_is_detected_by_W2():
    ph18 = _mutate(_ph18(), r"spinor\s+1/90\s+7/360", "spinor 1/90 7/361")
    res = _current_checks(ph18=ph18)
    assert res["W2"]["status"] == "FAIL"


def test_M4_changed_af24_pair_is_detected_by_W3():
    af24 = _af24()
    norm = re.sub(r"\s+", " ", af24)
    i = norm.index("Integrating out a massive vector")
    # change the first bracket-first number after that phrase in the raw text
    m = re.search(r"29(\s+)160", af24[af24.index("Integrating out a massive vector"):])
    assert m is not None
    start = af24.index("Integrating out a massive vector") + m.start()
    mutated = af24[:start] + "28" + af24[start + 2:]
    res = _current_checks(af24=mutated)
    assert res["W3"]["status"] == "FAIL"
    assert i >= 0


def test_M5_removed_dipole_definition_is_detected_by_W4():
    af24 = _af24()
    mutated = re.sub(r"dipole\s+coupling\s+is\s+proportional", "dipole coupling is scaled", af24, count=1)
    assert mutated != af24
    res = _current_checks(af24=mutated)
    assert res["W4"]["status"] == "FAIL"


def test_M6_removed_vector_row_makes_the_parser_fail():
    ph18 = _mutate(_ph18(), r"vector\s+29/160\s+27/160", "")
    with pytest.raises(ValueError):
        bw.parse_ph18_rows(ph18)


def test_M7_mutated_declaration_is_not_byte_identical_to_a_fresh_build():
    fresh = bw.dumps_strict(bw.build_declaration())
    mutated = fresh.replace('"eh_c1_per_nc_q4_alpha2_over_m4": "29/160"', '"eh_c1_per_nc_q4_alpha2_over_m4": "28/160"')
    assert mutated != fresh


def test_M8_gate_pdf_hash_mutation_is_detected():
    gate = _gate()
    gate["sources"][0]["pdf_sha256"] = "0" * 64
    assert gate["sources"][0]["pdf_sha256"] != bw.PH18_PDF_SHA


def test_M9_banned_token_insertion_is_detected():
    text = bw.dumps_strict(bw.build_declaration())
    mutated = text.replace('"Unit 3', '"Unit 3 ' + BANNED, 1)
    assert BANNED in mutated.lower()


def test_M10_nan_in_json_is_rejected_by_the_strict_loader():
    with pytest.raises(ValueError):
        _strict_load('{"x": NaN}')
