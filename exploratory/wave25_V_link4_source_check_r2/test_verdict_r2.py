"""Tests for verdict_r2.py, run_checks_r2.py and the round-2 inputs.

Run from this folder:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verdict_r2.py
Fixtures are test-only, non-science, copied from located quotes. They are
never written to checks_r2.json or sources_r2.json.
"""

import copy
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import verdict_r2 as v  # noqa: E402
from run_checks_r2 import load_strict, load_strict_text, nu_m1_meV, reproduction_checks, width_gev  # noqa: E402

EXPECTED = {
    "R2-01": "VERIFIED", "R2-02": "VERIFIED", "R2-03": "VERIFIED", "R2-04": "AMBIGUOUS",
    "R2-05": "VERIFIED", "R2-06": "VERIFIED", "R2-07": "VERIFIED", "R2-08": "AMBIGUOUS",
    "R2-09": "AMBIGUOUS", "R2-10": "AMBIGUOUS", "R2-11": "VERIFIED", "R2-12": "AMBIGUOUS",
    "R2-13": "AMBIGUOUS", "R2-14": "AMBIGUOUS", "R2-15": "AMBIGUOUS", "R2-16": "MISMATCH",
    "R2-17": "AMBIGUOUS", "R2-18": "UNSOURCED", "R2-19": "VERIFIED", "R2-20": "VERIFIED",
    "R2-21": "AMBIGUOUS", "R2-22": "AMBIGUOUS", "R2-23": "VERIFIED", "R2-24": "VERIFIED",
}


def fixture():
    """Test-only positive control: every identifier stated and equal on both sides."""
    return {
        "check_id": "T-POS",
        "claim": {"relation": "gt", "values": ["2.4e34"], "units": "yr",
                  "identifiers": {"channel": "p->e+pi0", "cl": "90%", "exposure": "450"}},
        "source": {"located": True, "primary": True, "source_id": "test fixture",
                   "relation": "gt", "values": ["2.4e34"], "units": "yr",
                   "identifiers": {"channel": "p->e+pi0", "cl": "90%", "exposure": "450"},
                   "journal_line": None, "locator": "test-only fixture copied from an abstract"},
    }


def verdict(rec):
    return v.classify(rec)[0]


def kinds(rec):
    return [item["kind"] for item in v.classify(rec)[1]]


def real_check(check_id):
    data = load_strict(HERE / "checks_r2_input.json")
    for rec in data["checks"]:
        if rec["check_id"] == check_id:
            return copy.deepcopy(rec)
    raise KeyError(check_id)


# --- positive control and identifier rules -------------------------------------

def test_positive_control_is_verified_with_no_findings():
    verdict_, findings = v.classify(fixture())
    assert verdict_ == "VERIFIED"
    assert findings == []


def test_last_printed_digit_change_is_mismatch():
    rec = fixture()
    rec["source"]["values"] = ["2.5e34"]
    assert verdict(rec) == "MISMATCH"


def test_channel_swap_on_builder_side_is_mismatch():
    rec = fixture()
    rec["claim"]["identifiers"]["channel"] = "p->nubarK+"
    assert verdict(rec) == "MISMATCH"
    assert "both_stated_differ" in kinds(rec)


def test_cl_change_is_mismatch():
    rec = fixture()
    rec["claim"]["identifiers"]["cl"] = "95%"
    assert verdict(rec) == "MISMATCH"


def test_exposure_change_is_mismatch():
    rec = fixture()
    rec["claim"]["identifiers"]["exposure"] = "460"
    assert verdict(rec) == "MISMATCH"


def test_relation_flip_gt_to_lt_is_mismatch():
    rec = fixture()
    rec["source"]["relation"] = "lt"
    assert verdict(rec) == "MISMATCH"
    assert "relation" in kinds(rec)


def test_units_change_is_mismatch():
    rec = fixture()
    rec["source"]["units"] = "Gyr"
    assert verdict(rec) == "MISMATCH"


def test_builder_omits_identifier_is_ambiguous():
    rec = fixture()
    del rec["claim"]["identifiers"]["exposure"]
    assert verdict(rec) == "AMBIGUOUS"
    assert "builder_omits" in kinds(rec)


def test_builder_states_identifier_source_silent_is_ambiguous():
    rec = fixture()
    rec["source"]["identifiers"].pop("cl")
    assert verdict(rec) == "AMBIGUOUS"
    assert "source_silent" in kinds(rec)


def test_builder_not_stated_against_stated_source_is_ambiguous():
    rec = fixture()
    rec["claim"]["identifiers"]["cl"] = "not_stated"
    assert verdict(rec) == "AMBIGUOUS"
    assert "builder_not_stated" in kinds(rec)


def test_both_not_stated_agree():
    rec = fixture()
    rec["claim"]["identifiers"]["cl"] = "not_stated"
    rec["source"]["identifiers"]["cl"] = "not_stated"
    assert verdict(rec) == "VERIFIED"


def test_builder_not_stated_and_source_silent_agree():
    rec = fixture()
    rec["claim"]["identifiers"]["cl"] = "not_stated"
    rec["source"]["identifiers"].pop("cl")
    assert verdict(rec) == "VERIFIED"


# --- pointers, UNSOURCED and precedence ----------------------------------------

def test_pointer_not_located_is_unsourced():
    rec = fixture()
    rec["source"]["located"] = False
    assert verdict(rec) == "UNSOURCED"


def test_pointer_not_primary_is_unsourced():
    rec = fixture()
    rec["source"]["primary"] = False
    assert verdict(rec) == "UNSOURCED"


def test_quantity_absent_from_passage_is_unsourced():
    rec = fixture()
    rec["source"]["values"] = None
    assert verdict(rec) == "UNSOURCED"


def test_precedence_ambiguous_beats_mismatch_and_both_are_listed():
    rec = fixture()
    rec["claim"]["identifiers"]["channel"] = "p->nubarK+"
    del rec["claim"]["identifiers"]["exposure"]
    assert verdict(rec) == "AMBIGUOUS"
    assert {"both_stated_differ", "builder_omits"} <= set(kinds(rec))


def test_precedence_unsourced_beats_mismatch():
    rec = fixture()
    rec["claim"]["identifiers"]["channel"] = "p->nubarK+"
    rec["source"]["located"] = False
    assert verdict(rec) == "UNSOURCED"


# --- value rules ----------------------------------------------------------------

def test_half_even_rounding_down_to_builder_figures():
    rec = fixture()
    rec["source"]["values"] = ["2.45e34"]
    assert verdict(rec) == "VERIFIED"


def test_half_even_rounding_up_to_builder_figures():
    rec = fixture()
    rec["source"]["values"] = ["2.35e34"]
    assert verdict(rec) == "VERIFIED"


def test_half_even_keeps_even_digit_so_builder_2_2_matches_2_25():
    rec = fixture()
    rec["claim"]["values"] = ["2.2e34"]
    rec["source"]["values"] = ["2.25e34"]
    assert verdict(rec) == "VERIFIED"


def test_rounded_source_that_differs_from_builder_is_mismatch():
    rec = fixture()
    rec["claim"]["values"] = ["2.5e34"]
    rec["source"]["values"] = ["2.45e34"]
    assert verdict(rec) == "MISMATCH"


@pytest.mark.parametrize("text,sig", [
    ("2.40e34", 3), ("1.0e35", 2), ("1e35", 1), ("120", 2), ("10", 1), ("1900", 2),
    ("0.0642", 3), ("0.020", 2), ("-2.484", 4), ("+0.021", 2), ("5.70", 3), ("400", 1),
])
def test_printed_significant_figures(text, sig):
    assert v.printed_sig_figs(text) == sig


def test_eq_unc_expansion_matches_gate():
    assert v.expand_eq_unc("5.70(6)(4)") == ["5.70", "0.06", "0.04"]
    assert v.expand_eq_unc("5.70(6)(4)") != ["5.70", "0.6", "0.4"]


def test_eq_unc_verified_on_correct_expansion():
    rec = {"check_id": "T-EQUNC",
           "claim": {"relation": "eq_unc", "values": ["5.70", "0.06", "0.04"], "units": "micro-eV",
                     "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "eq_unc",
                      "values": ["5.70(6)(4)"], "units": "micro-eV", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "VERIFIED"


def test_eq_unc_wrong_expansion_is_mismatch():
    rec = {"check_id": "T-EQUNC",
           "claim": {"relation": "eq_unc", "values": ["5.70", "0.6", "0.4"], "units": "micro-eV",
                     "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "eq_unc",
                      "values": ["5.70(6)(4)"], "units": "micro-eV", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "MISMATCH"


def test_pm_entry_count_differs_is_mismatch():
    rec = {"check_id": "T-PM",
           "claim": {"relation": "pm", "values": ["7.49", "0.19"], "units": "1e-5 eV^2", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "pm",
                      "values": ["7.49", "0.19", "0.19"], "units": "1e-5 eV^2", "identifiers": {},
                      "journal_line": None}}
    assert verdict(rec) == "MISMATCH"
    assert "entry_count" in kinds(rec)


def test_pm_asym_with_minus_glyph_is_verified():
    rec = {"check_id": "T-PMA",
           "claim": {"relation": "pm_asym", "values": ["2.513", "+0.021", "-0.019"], "units": "1e-3 eV^2",
                     "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "pm_asym",
                      "values": ["+2.513", "+0.021", "−0.019"], "units": "1e-3 eV^2", "identifiers": {},
                      "journal_line": None}}
    assert verdict(rec) == "VERIFIED"


def test_pm_asym_sign_flip_is_mismatch():
    rec = {"check_id": "T-PMA",
           "claim": {"relation": "pm_asym", "values": ["2.513", "+0.021", "-0.019"], "units": "1e-3 eV^2",
                     "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "pm_asym",
                      "values": ["+2.513", "+0.021", "+0.019"], "units": "1e-3 eV^2", "identifiers": {},
                      "journal_line": None}}
    assert verdict(rec) == "MISMATCH"


def test_range_verified_in_order():
    rec = {"check_id": "T-RANGE",
           "claim": {"relation": "range", "values": ["1e-32", "1e-24"], "units": "eV", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "range",
                      "values": ["1e-32", "1e-24"], "units": "eV", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "VERIFIED"


def test_range_endpoints_swapped_is_mismatch():
    rec = {"check_id": "T-RANGE",
           "claim": {"relation": "range", "values": ["1e-32", "1e-24"], "units": "eV", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "range",
                      "values": ["1e-24", "1e-32"], "units": "eV", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "MISMATCH"


def test_eq_value_mismatch_is_mismatch():
    rec = {"check_id": "T-EQ",
           "claim": {"relation": "eq", "values": ["5"], "units": "count", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "eq",
                      "values": ["1"], "units": "count", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "MISMATCH"
    assert "value" in kinds(rec)


def test_eq_count_mismatch_is_mismatch():
    rec = {"check_id": "T-EQ3",
           "claim": {"relation": "eq", "values": ["5", "2"], "units": "count", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "eq",
                      "values": ["5"], "units": "count", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "MISMATCH"
    assert "entry_count" in kinds(rec)


def test_eq_factor_not_in_passage_is_unsourced():
    rec = {"check_id": "T-EQ2",
           "claim": {"relation": "eq", "values": ["2"], "units": "dimensionless", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "eq",
                      "values": None, "units": "dimensionless", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "UNSOURCED"


# --- citations and relation classes ------------------------------------------------

def test_cite_tokens_present_is_verified():
    rec = {"check_id": "T-CITE",
           "claim": {"relation": "cite", "values": ["Phys. Rev. D 102", "112011"], "units": "citation",
                     "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "cite",
                      "values": None, "units": "citation", "identifiers": {},
                      "journal_line": "Phys. Rev. D 102, 112011 (2020)"}}
    assert verdict(rec) == "VERIFIED"


def test_cite_token_missing_is_mismatch():
    rec = {"check_id": "T-CITE",
           "claim": {"relation": "cite", "values": ["Phys. Rev. D 103"], "units": "citation", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "cite",
                      "values": None, "units": "citation", "identifiers": {},
                      "journal_line": "Phys. Rev. D 102, 112011 (2020)"}}
    assert verdict(rec) == "MISMATCH"


def test_cite_without_journal_line_is_unsourced():
    rec = {"check_id": "T-CITE",
           "claim": {"relation": "cite", "values": ["Phys. Rev. D 102"], "units": "citation", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "cite",
                      "values": None, "units": "citation", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "UNSOURCED"


def test_le_and_lt_share_one_upper_bound_class():
    rec = fixture()
    rec["claim"]["relation"] = "le"
    rec["source"]["relation"] = "lt"
    rec["claim"]["values"] = ["2.4e34"]
    assert verdict(rec) == "VERIFIED"


def test_approximate_source_bound_differs_from_exact_builder_bound():
    rec = {"check_id": "T-APPROX",
           "claim": {"relation": "le", "values": ["0.15"], "units": "dimensionless", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "approx_le",
                      "values": ["0.15"], "units": "dimensionless", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "MISMATCH"


def test_approximate_bound_with_regime_missing_is_ambiguous():
    rec = {"check_id": "T-APPROX2",
           "claim": {"relation": "le", "values": ["0.15"], "units": "dimensionless",
                     "identifiers": {"regime": "m1_perturbative"}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "approx_le",
                      "values": ["0.15"], "units": "dimensionless", "identifiers": {}, "journal_line": None}}
    assert verdict(rec) == "AMBIGUOUS"
    assert {"relation", "source_silent"} <= set(kinds(rec))


# --- validation: malformed records are refused, never guessed -----------------------

def test_validation_rejects_unknown_canonical_channel():
    rec = fixture()
    rec["claim"]["identifiers"]["channel"] = "p->mu+pi0"
    with pytest.raises(ValueError):
        v.classify(rec)


def test_validation_rejects_unknown_identifier_key():
    rec = fixture()
    rec["claim"]["identifiers"]["lifetime_units"] = "yr"
    with pytest.raises(ValueError):
        v.classify(rec)


def test_validation_rejects_missing_source_field():
    rec = fixture()
    del rec["source"]["values"]
    with pytest.raises(ValueError):
        v.classify(rec)


def test_validation_rejects_junk_decimal():
    rec = fixture()
    rec["claim"]["values"] = ["junk"]
    with pytest.raises(ValueError):
        v.classify(rec)


def test_validation_rejects_nan_value():
    rec = fixture()
    rec["source"]["values"] = ["NaN"]
    with pytest.raises(ValueError):
        v.classify(rec)


def test_validation_rejects_non_boolean_flag():
    rec = fixture()
    rec["source"]["located"] = "yes"
    with pytest.raises(ValueError):
        v.classify(rec)


def test_validation_rejects_exposure_with_units():
    rec = fixture()
    rec["claim"]["identifiers"]["exposure"] = "1.9 Mt-yr"
    with pytest.raises(ValueError):
        v.classify(rec)


def test_validation_rejects_builder_range_out_of_order():
    rec = {"check_id": "T-BAD",
           "claim": {"relation": "range", "values": ["1e-24", "1e-32"], "units": "eV", "identifiers": {}},
           "source": {"located": True, "primary": True, "source_id": "test", "relation": "range",
                      "values": ["1e-32", "1e-24"], "units": "eV", "identifiers": {}, "journal_line": None}}
    with pytest.raises(ValueError):
        v.classify(rec)


# --- loader and reproduction ------------------------------------------------------

def test_loader_rejects_nan_and_infinities():
    for text in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}'):
        with pytest.raises(ValueError):
            load_strict_text(text)


def test_loader_accepts_plain_json():
    assert load_strict_text('{"x": 1.5}') == {"x": 1.5}


def test_reproduction_widths_match_stated_values():
    assert abs(width_gev(5.9e33) / 3.535165811948e-66 - 1) < 1e-11
    assert abs(width_gev(3.2e34) / 6.517961965778e-67 - 1) < 1e-11


def test_reproduction_reach_factors_match_stated_values():
    assert abs((7.8e34 / 2.4e34) ** 0.25 - 1.3426748071) < 1e-9
    assert abs((1.0e35 / 2.4e34) ** 0.25 - 1.4287202149) < 1e-9


def test_reproduction_neutrino_ceilings_match_stated_values():
    assert round(nu_m1_meV(0.0642, 7.49e-5, 2.513e-3), 2) == 4.25
    assert round(nu_m1_meV(0.163, 7.49e-5, 2.513e-3), 1) == 46.8


# --- the real inputs: pinned verdicts, mutation controls and hygiene ----------------

def test_input_has_24_checks_with_the_reviewed_verdicts():
    data = load_strict(HERE / "checks_r2_input.json")
    assert len(data["checks"]) == 24
    got = {rec["check_id"]: v.classify(rec)[0] for rec in data["checks"]}
    assert got == EXPECTED


def test_mutation_flipping_a_source_digit_changes_r2_01():
    rec = real_check("R2-01")
    rec["source"]["values"] = ["2.5e34"]
    assert verdict(rec) == "MISMATCH"


def test_mutation_dropping_the_source_cl_changes_r2_01():
    rec = real_check("R2-01")
    rec["source"]["identifiers"].pop("cl")
    assert verdict(rec) == "AMBIGUOUS"


def test_mutation_swapping_the_builder_channel_changes_r2_07():
    rec = real_check("R2-07")
    rec["claim"]["identifiers"]["channel"] = "p->e+pi0"
    assert verdict(rec) == "MISMATCH"


def test_mutation_breaking_the_citation_token_changes_r2_23():
    rec = real_check("R2-23")
    rec["claim"]["values"] = ["Phys. Rev. D 103", "112011"]
    assert verdict(rec) == "MISMATCH"


def test_every_cited_retrieval_is_logged():
    data = load_strict(HERE / "checks_r2_input.json")
    log = load_strict(HERE / "sources_r2.json")
    known = {row["id"] for row in log["retrievals"]}
    for rec in data["checks"]:
        for rid in rec["retrieval_ids"]:
            assert rid in known, (rec["check_id"], rid)


def test_decisions_rows_are_unique_and_well_formed():
    lines = (HERE / "decisions_r2.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["check_id", "decision", "basis"]
    keys = []
    for line in lines[1:]:
        if not line.strip():
            continue
        cells = line.split("\t")
        assert len(cells) == 3, line
        keys.append((cells[0], cells[1]))
    assert len(keys) == len(set(keys))


def test_quote_check_has_no_unlocated_segments_and_every_check_is_ok():
    qc = load_strict(HERE / "quote_check_r2.json")
    summary = qc["summary"]
    assert summary["quote_segments_not_found"] == 0
    assert summary["quote_checks_flagged"] == 0
    assert summary["quote_checks_ok"] == 24
    assert all(row["status"] == "OK" for row in qc["quote_checks"])
    assert all(seg["status"] in ("FOUND", "INLINE") for row in qc["quote_checks"] for seg in row["segments"])
    assert all(item["status"] in ("LOCATED", "ABSENT_CONFIRMED") for item in qc["text_checks"])


def test_text_check_rows_follow_the_quote_check_and_drop_the_page_claim():
    rows = {row["id"]: row for row in reproduction_checks({"TC-14": "LOCATED", "TC-15": "LOCATED", "TC-16": "LOCATED"})}
    assert "TC-14" in rows["REP-07"]["status"] and "LOCATED" in rows["REP-07"]["status"]
    assert "TC-15" in rows["REP-08"]["status"] and "TC-16" in rows["REP-08"]["status"]
    assert "page" not in rows["REP-08"]["status"]
