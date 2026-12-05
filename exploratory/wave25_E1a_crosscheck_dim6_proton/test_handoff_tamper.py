"""Handoff tamper and replay tests for the Lane E1a cross-check, revision 5. Run through reproduce.py with -W error.

Each tamper test edits an in-memory copy of a committed output, or a string copy of a committed
text file, and checks that the replay reports the change. Nothing committed is written. The replay
into a temporary folder writes only there.
"""
import copy
import math
import re
import sys
from decimal import Decimal
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import handoff_check as hc  # noqa: E402
import verify_dim6_corridor as v  # noqa: E402

MSSM_ALPHA1_ALPHA2 = "anchors[MSSM_1TeV:alpha1=alpha2]"
HEADLINE_OLD = "- Flipped by the scaling correction: MSSM_1TeV:alpha1=alpha2."
HEADLINE_NEW = "- Flipped by the scaling correction: none."
WINDOW_HEADING = "## Normalization windows for HYPERK_10YR_FALSIFIABLE"


def _read(name):
    return (HERE / name).read_bytes().decode("utf-8")


def _committed():
    return v.strict_loads(_read("verification.json"))


def _committed_exact():
    # The committed numbers as exact decimals, the way check_directory reads them.
    return v.strict_loads(_read("verification.json"), parse_float=Decimal)


def _tampered_exact(mutate):
    data = copy.deepcopy(_committed_exact())
    mutate(data)
    return hc.validate_handoff(data)


def _tampered(mutate):
    data = copy.deepcopy(_committed())
    mutate(data)
    return hc.validate_handoff(data)


def test_committed_handoff_is_clean():
    assert hc.validate_handoff(_committed()) == []


def test_committed_decisions_are_clean():
    assert hc.validate_decisions(_read("decisions.tsv")) == []


def test_committed_report_is_clean():
    assert hc.validate_report(_read("report.md")) == []


def test_committed_directory_replays_clean():
    assert hc.check_directory(HERE) == []


def test_regenerated_outputs_replay_clean(tmp_path):
    # Regenerate into a scratch folder and replay that handoff: the writer and the replay must agree.
    assert v.main(["--out", str(tmp_path)]) == 0
    assert hc.check_directory(tmp_path) == []


def test_tampered_class_label_is_detected():
    problems = _tampered(lambda d: d["anchors"][3].__setitem__("class_physical", "EXCLUDED_NOW"))
    assert MSSM_ALPHA1_ALPHA2 + ".class_physical" in problems


def test_tampered_tau_by_one_part_in_a_thousand_is_detected():
    def mutate(d):
        d["anchors"][3]["tau_physical_yr"] *= 1.001
    assert MSSM_ALPHA1_ALPHA2 + ".tau_physical_yr" in _tampered(mutate)


def test_nan_tau_is_detected():
    def mutate(d):
        d["anchors"][3]["tau_physical_yr"] = float("nan")
    assert MSSM_ALPHA1_ALPHA2 + ".tau_physical_yr" in _tampered(mutate)


def test_tampered_scaling_flag_is_detected():
    problems = _tampered(lambda d: d["anchors"][3].__setitem__("flag_scaling", False))
    assert MSSM_ALPHA1_ALPHA2 + ".flag_scaling" in problems


def test_dropped_corridor_row_is_detected():
    assert "corridor.count" in _tampered(lambda d: d["corridor"].pop())


def test_dropped_anchor_is_detected():
    assert "anchors.count" in _tampered(lambda d: d["anchors"].pop())


def test_anchors_not_a_list_is_detected():
    assert "anchors.count" in _tampered(lambda d: d.__setitem__("anchors", "oops"))


def test_tampered_input_echo_is_detected():
    problems = _tampered(lambda d: d["inputs"].__setitem__("tau_superK_yr", 2.5e34))
    assert "inputs.tau_superK_yr" in problems


def test_tampered_gate_hash_is_detected():
    assert "design_gate_sha256" in _tampered(lambda d: d.__setitem__("design_gate_sha256", "0" * 64))


def test_extra_top_level_key_is_detected():
    assert "payload.unexpected.notes" in _tampered(lambda d: d.__setitem__("notes", "added"))


def test_tampered_corridor_value_is_detected():
    def mutate(d):
        d["corridor"][10]["M_superK_physical_GeV"] *= 0.5
    assert any(p.startswith("corridor[") for p in _tampered(mutate))


def test_erased_summary_field_is_detected():
    # Review case (board #204): erasing a summary field passed all v1 tests.
    assert "summary.within_tolerance" in _tampered(lambda d: d["summary"].pop("within_tolerance"))


def test_zeroed_hyperk20_mass_is_detected():
    # Review case (board #204): zeroing one Hyper-K 20-year mass passed all v1 tests.
    def mutate(d):
        row = next(r for r in d["corridor"] if r["alpha_G_inv"] == 26.0)
        row["M_hyperK20_physical_GeV"] = 0.0
    assert "corridor[26].M_hyperK20_physical_GeV" in _tampered(mutate)


def test_non_object_anchor_is_reported_not_crashed():
    problems = _tampered(lambda d: d["anchors"].__setitem__(0, "not an object"))
    assert problems


def test_non_object_payload_is_reported():
    assert hc.validate_handoff([1, 2]) == ["payload not an object"]


def test_duplicated_decisions_row_is_detected():
    lines = _read("decisions.tsv").splitlines()
    tampered = "\n".join(lines + [lines[1]]) + "\n"
    assert hc.validate_decisions(tampered)


def test_edited_decisions_row_is_detected():
    text = _read("decisions.tsv")
    tampered = text.replace("EXCLUDED_NOW", "BEYOND_HYPERK_10YR", 1)
    assert tampered != text
    assert hc.validate_decisions(tampered)


def test_decisions_trailing_text_is_detected():
    assert hc.validate_decisions(_read("decisions.tsv").rstrip("\n"))


def test_tampered_report_headline_is_detected():
    text = _read("report.md")
    tampered = text.replace(HEADLINE_OLD, HEADLINE_NEW)
    assert tampered != text
    assert hc.validate_report(tampered)


def test_report_trailing_text_is_detected():
    assert hc.validate_report(_read("report.md").rstrip("\n"))


def test_tampered_scale_gain_is_detected():
    problems = _tampered(lambda d: d["scale_gain"].__setitem__("hyperk_10yr_over_superK", 1.001))
    assert "scale_gain.hyperk_10yr_over_superK" in problems


def test_missing_scale_gain_is_detected():
    assert "scale_gain not an object" in _tampered(lambda d: d.pop("scale_gain"))


def test_tampered_window_factor_is_detected():
    def mutate(d):
        d["anchors"][3]["hyperk10_window_factor_hi"] *= 1.01
    assert MSSM_ALPHA1_ALPHA2 + ".hyperk10_window_factor_hi" in _tampered(mutate)


def test_tampered_triple_label_is_detected():
    problems = _tampered(lambda d: d["anchors"][3].__setitem__("triple_status", "GUT_CANDIDATE"))
    assert MSSM_ALPHA1_ALPHA2 + ".triple_status" in problems


def test_tampered_window_table_in_report_is_detected():
    text = _read("report.md")
    tampered = text.replace(WINDOW_HEADING, "## Normalisation windows for HYPERK_10YR_FALSIFIABLE")
    assert tampered != text
    assert hc.validate_report(tampered)


def test_nonstrict_handoff_file_is_reported(tmp_path):
    (tmp_path / "verification.json").write_text('{"x": NaN}', encoding="utf-8")
    problems = hc.check_directory(tmp_path)
    assert any("not strict JSON" in p for p in problems)


def test_nonfinite_constants_are_rejected_by_the_loader():
    for token in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}'):
        with pytest.raises(ValueError):
            v.strict_loads(token)


def test_dropped_reachability_control_is_detected():
    assert "reachability_controls.intervals.count" in _tampered(
        lambda d: d["reachability_controls"]["intervals"].pop())


def test_dropped_reachability_point_is_detected():
    assert "reachability_controls.points.count" in _tampered(
        lambda d: d["reachability_controls"]["points"].pop())


def test_tampered_reachability_outcome_is_detected():
    problems = _tampered(lambda d: d["reachability_controls"]["points"][3].__setitem__(
        "got", "HYPERK_10YR_FALSIFIABLE"))
    assert "reachability_controls.points[3].got" in problems


def test_tampered_reachability_flag_is_detected():
    assert "reachability_controls.all_ok" in _tampered(
        lambda d: d["reachability_controls"].__setitem__("all_ok", False))


def test_extra_reachability_key_is_detected():
    assert "reachability_controls.unexpected.notes" in _tampered(
        lambda d: d["reachability_controls"].__setitem__("notes", "added"))


def test_missing_reachability_controls_is_detected():
    assert "reachability_controls not an object" in _tampered(lambda d: d.pop("reachability_controls"))


def test_tampered_gate_pin_is_detected():
    assert "gate_pins.builder_commit" in _tampered(
        lambda d: d["gate_pins"].__setitem__("builder_commit", "0000000"))


def test_missing_gate_pins_is_detected():
    assert "gate_pins not an object" in _tampered(lambda d: d.pop("gate_pins"))


def test_tampered_decisions_control_row_is_detected():
    text = _read("decisions.tsv")
    tampered = text.replace("reproduced=yes", "reproduced=no", 1)
    assert tampered != text
    assert hc.validate_decisions(tampered)


def test_tampered_window_bracket_in_report_is_detected():
    text = _read("report.md")
    tampered = text.replace("(1.7051e+11, 5.5416e+11]", "[1.7051e+11, 5.5416e+11)")
    assert tampered != text
    assert hc.validate_report(tampered)


def test_tampered_controls_table_in_report_is_detected():
    text = _read("report.md")
    tampered = text.replace("| yes |", "| no |", 1)
    assert tampered != text
    assert hc.validate_report(tampered)


# Revision 5 (argon F02): inputs, controls and labels compare exactly; duplicate keys are rejected.

def test_superk_echo_shifted_by_2e22_yr_is_detected():
    # Revision 4 passed this shift at relative tolerance 1e-12 (relative size 8.3e-13).
    problems = _tampered(lambda d: d["inputs"].__setitem__(
        "tau_superK_yr", d["inputs"]["tau_superK_yr"] + 2.0e22))
    assert "inputs.tau_superK_yr" in problems


def test_superk_echo_one_ulp_away_is_detected():
    problems = _tampered(lambda d: d["inputs"].__setitem__(
        "tau_superK_yr", math.nextafter(2.4e34, math.inf)))
    assert "inputs.tau_superK_yr" in problems


def test_point_control_shifted_by_2e22_yr_is_detected():
    def mutate(d):
        row = d["reachability_controls"]["points"][3]
        assert row["tau_years"] == 2.4e34
        row["tau_years"] += 2.0e22
    assert "reachability_controls.points[3].tau_years" in _tampered(mutate)


def test_interval_control_one_ulp_away_is_detected():
    def mutate(d):
        row = d["reachability_controls"]["intervals"][2]   # [2.4e34, 2.4e34]
        row["interval_years"][1] = math.nextafter(row["interval_years"][1], math.inf)
    assert "reachability_controls.intervals[2].interval_years" in _tampered(mutate)


def test_derived_float_shifted_by_one_part_in_1e9_is_detected():
    def mutate(d):
        d["anchors"][3]["tau_physical_yr"] *= 1.0 + 1e-9
    assert MSSM_ALPHA1_ALPHA2 + ".tau_physical_yr" in _tampered(mutate)


def _duplicated_class_verification(tmp_path, forged_first):
    """Copy the committed folder with a repeated class_physical key; the replay must report it."""
    text = _read("verification.json")
    match = re.search(r'"class_physical": ("[A-Z_0-9]+")', text)
    assert match is not None
    true_label = match.group(1)
    forged = '"EXCLUDED_NOW"' if true_label != '"EXCLUDED_NOW"' else '"BEYOND_HYPERK_10YR"'
    first, second = (forged, true_label) if forged_first else (true_label, forged)
    doubled = '"class_physical": ' + first + ', "class_physical": ' + second
    (tmp_path / "verification.json").write_text(text[:match.start()] + doubled + text[match.end():], encoding="utf-8")
    (tmp_path / "decisions.tsv").write_text(_read("decisions.tsv"), encoding="utf-8")
    (tmp_path / "report.md").write_text(_read("report.md"), encoding="utf-8")
    return hc.check_directory(tmp_path)


def test_duplicate_key_with_forged_value_first_is_reported(tmp_path):
    # Revision 4 passed this: json keeps the last value, so the replay saw the true label.
    assert any("duplicate JSON key" in p for p in _duplicated_class_verification(tmp_path, forged_first=True))


def test_duplicate_key_with_forged_value_last_is_reported(tmp_path):
    assert any("duplicate JSON key" in p for p in _duplicated_class_verification(tmp_path, forged_first=False))


# A change below one binary64 ulp is also a change: the committed numbers are read as exact decimals.
# A float view cannot see a one-year shift at 2.4e34, since one ulp there is about 4.6e18 years.

def test_committed_exact_decimal_handoff_is_clean():
    assert hc.validate_handoff(_committed_exact()) == []


# The shifted value is built as an exact integer. Decimal + 1 would round at the default 28-digit
# context, since 2.4e34 has 35 digits, and the shift would vanish.
SUPERK_PLUS_ONE_YEAR = Decimal(24 * 10**33 + 1)


def test_superk_echo_one_year_away_is_detected():
    def mutate(d):
        assert d["inputs"]["tau_superK_yr"] == Decimal(24 * 10**33)
        d["inputs"]["tau_superK_yr"] = SUPERK_PLUS_ONE_YEAR
    assert "inputs.tau_superK_yr" in _tampered_exact(mutate)


def test_point_control_one_year_away_is_detected():
    def mutate(d):
        row = d["reachability_controls"]["points"][3]
        assert row["tau_years"] == Decimal(24 * 10**33)
        row["tau_years"] = SUPERK_PLUS_ONE_YEAR
    assert "reachability_controls.points[3].tau_years" in _tampered_exact(mutate)


def test_interval_control_one_year_away_is_detected():
    def mutate(d):
        row = d["reachability_controls"]["intervals"][2]   # [2.4e34, 2.4e34]
        assert row["interval_years"][1] == Decimal(24 * 10**33)
        row["interval_years"][1] = SUPERK_PLUS_ONE_YEAR
    assert "reachability_controls.intervals[2].interval_years" in _tampered_exact(mutate)


def test_superk_echo_one_year_in_committed_text_is_detected(tmp_path):
    # The file-level path: check_directory must read the committed text as exact decimals.
    text = _read("verification.json")
    old = '"tau_superK_yr": 2.4e+34,'
    assert text.count(old) == 1
    shifted = format(Decimal(24 * 10**33 + 1), "E").lower()   # 2.4e34 plus one year
    (tmp_path / "verification.json").write_text(text.replace(old, '"tau_superK_yr": %s,' % shifted), encoding="utf-8")
    (tmp_path / "decisions.tsv").write_text(_read("decisions.tsv"), encoding="utf-8")
    (tmp_path / "report.md").write_text(_read("report.md"), encoding="utf-8")
    assert "inputs.tau_superK_yr" in hc.check_directory(tmp_path)


# Revision 5.2 (argon #2055): the fixed grid keys of the scaling audit and the corridor compare exactly.
# A key moved by one part in 1e13, or by one binary64 ulp, is a change. Anchor alphas are computed and
# keep the relative tolerance, so they are not tested here.

def test_scaling_key_one_part_in_1e13_is_detected():
    def mutate(d):
        row = d["scaling_audit"][1]   # alpha_G^-1 = 38
        assert row["alpha_G_inv"] == Decimal("38.0")
        row["alpha_G_inv"] = Decimal("38.0000000000038")
    assert "scaling_audit[38].alpha_G_inv" in _tampered_exact(mutate)


def test_scaling_key_one_ulp_away_is_detected():
    def mutate(d):
        d["scaling_audit"][1]["alpha_G_inv"] = Decimal(repr(math.nextafter(38.0, math.inf)))
    assert "scaling_audit[38].alpha_G_inv" in _tampered_exact(mutate)


def test_corridor_key_one_part_in_1e13_is_detected():
    def mutate(d):
        row = d["corridor"][36]   # alpha_G^-1 = 20 + 0.5 * 36 = 38
        assert row["alpha_G_inv"] == Decimal("38.0")
        row["alpha_G_inv"] = Decimal("38.0000000000038")
    assert "corridor[38].alpha_G_inv" in _tampered_exact(mutate)


def test_corridor_key_one_ulp_away_is_detected():
    def mutate(d):
        d["corridor"][36]["alpha_G_inv"] = Decimal(repr(math.nextafter(38.0, math.inf)))
    assert "corridor[38].alpha_G_inv" in _tampered_exact(mutate)


def test_scaling_key_one_part_in_1e13_in_committed_text_is_detected(tmp_path):
    # The file-level path: check_directory must read the committed grid keys as exact decimals.
    text = _read("verification.json")
    old = '"alpha_G_inv": 38.0,'
    at = text.index(old, text.index('"scaling_audit"'))
    shifted = text[:at] + '"alpha_G_inv": 38.0000000000038,' + text[at + len(old):]
    (tmp_path / "verification.json").write_text(shifted, encoding="utf-8")
    (tmp_path / "decisions.tsv").write_text(_read("decisions.tsv"), encoding="utf-8")
    (tmp_path / "report.md").write_text(_read("report.md"), encoding="utf-8")
    assert "scaling_audit[38].alpha_G_inv" in hc.check_directory(tmp_path)


# Revision 5.3 (argon #2171): a change below one binary64 ulp is a change for the fixed grid keys too.
# 38 + 1e-20 rounds to the same binary64 value as 38.0, so only an exact comparison of the raw key
# separates them. Both controls edit the committed text, and check_directory must report exactly one mismatch.

def test_scaling_key_below_one_ulp_in_committed_text_is_detected(tmp_path):
    assert Decimal("38.00000000000000000001") != Decimal("38.0")
    assert float(Decimal("38.00000000000000000001")) == 38.0
    text = _read("verification.json")
    old = '"alpha_G_inv": 38.0,'
    at = text.index(old, text.index('"scaling_audit"'))
    shifted = text[:at] + '"alpha_G_inv": 38.00000000000000000001,' + text[at + len(old):]
    (tmp_path / "verification.json").write_text(shifted, encoding="utf-8")
    (tmp_path / "decisions.tsv").write_text(_read("decisions.tsv"), encoding="utf-8")
    (tmp_path / "report.md").write_text(_read("report.md"), encoding="utf-8")
    assert hc.check_directory(tmp_path) == ["scaling_audit[38].alpha_G_inv"]


def test_corridor_key_below_one_ulp_in_committed_text_is_detected(tmp_path):
    # The first 38.0 key after the corridor opens is the row with alpha_G^-1 = 20 + 0.5 * 36 = 38.
    assert Decimal("38.00000000000000000001") != Decimal("38.0")
    assert float(Decimal("38.00000000000000000001")) == 38.0
    text = _read("verification.json")
    old = '"alpha_G_inv": 38.0,'
    at = text.index(old, text.index('"corridor": ['))
    shifted = text[:at] + '"alpha_G_inv": 38.00000000000000000001,' + text[at + len(old):]
    (tmp_path / "verification.json").write_text(shifted, encoding="utf-8")
    (tmp_path / "decisions.tsv").write_text(_read("decisions.tsv"), encoding="utf-8")
    (tmp_path / "report.md").write_text(_read("report.md"), encoding="utf-8")
    assert hc.check_directory(tmp_path) == ["corridor[38].alpha_G_inv"]
