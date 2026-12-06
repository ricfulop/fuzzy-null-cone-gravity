"""Tests for the Lane E1a cross-check, revision 5. Run by reproduce.py with -W error and 0 skips."""
import hashlib
import json
import math
import re
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verify_dim6_corridor as v  # noqa: E402

# Built from code points so that this file never contains the banned token itself.
BANNED = "".join(chr(c) for c in (111, 114, 120))
ORACLE_POINTS = ((1.0e16, 26.0), (2.0e16, 50.0), (5.0e15, 42.0))
REV1_SHA256 = "1246a587e38ffa0f84c0dea467e27e9e70be427fa1046153ede7f83bfadac28a"
REV2_SHA256 = "01f113d92d3436898146e0eda7f19cecbf59e6f7a2d9a41afc4bb023b670dcf5"
REV3_SHA256 = "0e5d8e280bb0521407e7b26fb24c17ebc80fd12191dd7112871df361197f09a7"
REV4_SHA256 = "aad1c85892d317e83fdcd9c1871263a4db0aabff9a449e1ae556bea3dd35f0a1"
BUILDER_BLOB_SHA256 = "899817eb3065c8edc58caedf7003a09f23157e046e8a66a21f612589d682e93b"
CORRIDOR_BLOB_SHA256 = "85100942bd78e5fe82268226cba9c3cd861f1dce926f97113a0b07fa4f805c8d"
WINDOW_HEADING = "## Normalization windows for HYPERK_10YR_FALSIFIABLE"
WINDOW_CELL = re.compile(r"\((\d\.\d{4}e[+-]\d{2}), (\d\.\d{4}e[+-]\d{2})\] \|$")
POINT_ORDER = {"EXCLUDED_NOW": 0, "AT_THRESHOLD_NOT_EXCLUDED": 1,
               "HYPERK_10YR_FALSIFIABLE": 2, "BEYOND_HYPERK_10YR": 3}


def _load_strict(path):
    return v.strict_loads(path.read_text(encoding="utf-8"))


def _oracle(m, a):
    """Independent statement of the physical scaling: tau = 1e35 yr (M/1e16)^4 (a/38)^2."""
    return 1.0e35 * (m / 1.0e16) ** 4 * (a / 38.0) ** 2


def _mutant(m, a):
    """Inverted Pillar 4 form, used as a live mutation of the physical scaling."""
    return 1.0e35 * (m / 1.0e16) ** 4 * (38.0 / a) ** 2


def _rev3_point_class(tau):
    """Revision-3 labels kept as a live mutant: the limit itself reads HYPERK, the sensitivity itself reads BEYOND."""
    if tau < v.TAU_SK:
        return "EXCLUDED_NOW"
    if tau < v.TAU_HK10:
        return "HYPERK_10YR_FALSIFIABLE"
    return "BEYOND_HYPERK_10YR"


def _agrees(impl):
    return all(math.isclose(impl(m, a), _oracle(m, a), rel_tol=1e-12) for m, a in ORACLE_POINTS)


def test_gate_hash_recorded_in_outputs():
    data = _load_strict(HERE / "verification.json")
    gate_bytes = (HERE / "design_gate.json").read_bytes()
    assert data["design_gate_sha256"] == hashlib.sha256(gate_bytes).hexdigest()


def test_outputs_are_strict_json():
    data = _load_strict(HERE / "verification.json")
    json.dumps(data, allow_nan=False)


def test_report_header_names_revision_five_and_gate_sha():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    assert text.startswith("# E1a cross-check, revision 5:")
    assert hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest() in text


def test_physical_closed_form_reference():
    assert v.tau_physical(1.0e16, 38.0) == pytest.approx(1.0e35, rel=1e-12)


def test_physical_scaling_exponents():
    assert v.tau_physical(2.0e16, 38.0) / v.tau_physical(1.0e16, 38.0) == pytest.approx(16.0, rel=1e-12)
    assert v.tau_physical(1.0e16, 76.0) / v.tau_physical(1.0e16, 38.0) == pytest.approx(4.0, rel=1e-12)


def test_bounds_invert_both_forms():
    for a in (20.0, 26.0, 38.0, 50.0, 60.0):
        for form, fn in (("physical", v.tau_physical), ("inverted", v.tau_inverted)):
            for bound in (v.TAU_SK, v.TAU_HK10):
                m = v.mass_at_bound(bound, a, form)
                assert fn(m, a) == pytest.approx(bound, rel=1e-12)


def test_forms_agree_only_at_reference_alpha():
    assert v.tau_inverted(3.0e15, 38.0) == pytest.approx(v.tau_physical(3.0e15, 38.0), rel=1e-12)
    ratio = v.tau_inverted(1.0e16, 26.0) / v.tau_physical(1.0e16, 26.0)
    assert ratio == pytest.approx((38.0 / 26.0) ** 4, rel=1e-12)


def test_live_mutation_of_scaling_is_detected():
    assert _agrees(v.tau_physical)
    assert not _agrees(_mutant)
    assert _mutant(1.0e16, 38.0) == pytest.approx(_oracle(1.0e16, 38.0), rel=1e-12)


def test_one_loop_meetings_are_roots():
    anchors = _load_strict(HERE / "verification.json")["anchors"]
    b_sm = v.B_SM
    b_mssm = v.B_MSSM
    a_susy = [v.A_MZ[k] - b_sm[k] * math.log(v.M_SUSY / v.M_Z) / (2.0 * math.pi) for k in range(3)]
    starts = {
        "SM_nonSUSY": (v.M_Z, v.A_MZ, b_sm),
        "MSSM_1TeV": (v.M_SUSY, a_susy, b_mssm),
    }
    labels = {"alpha1=alpha2": (0, 1), "alpha1=alpha3": (0, 2), "alpha2=alpha3": (1, 2)}
    checked = 0
    for a in anchors:
        if "scale_GeV" not in a:
            continue
        s0, start_inv, b = starts[a["frame"]]
        i, j = labels[a["pair"]]
        log_ratio = math.log(a["scale_GeV"] / s0)
        alpha_i = start_inv[i] - b[i] * log_ratio / (2.0 * math.pi)
        alpha_j = start_inv[j] - b[j] * log_ratio / (2.0 * math.pi)
        assert abs(alpha_i - alpha_j) < 1e-9
        assert alpha_i == pytest.approx(a["alpha_G_inv"], rel=1e-9)
        checked += 1
    assert checked == 6


def test_sm_nonsusy_has_no_within_tolerance_anchor():
    summary = _load_strict(HERE / "verification.json")["summary"]
    assert summary["sm_nonsusy_within_tolerance"] == []


def test_mssm_anchors_are_within_tolerance_pairwise_only():
    anchors = [a for a in _load_strict(HERE / "verification.json")["anchors"] if a.get("frame") == "MSSM_1TeV"]
    assert len(anchors) == 3
    assert sum(1 for a in anchors if a["triple_status"] == "WITHIN_TOLERANCE") >= 2
    assert all(a["triple_status"] in ("WITHIN_TOLERANCE", "OUTSIDE_TOLERANCE") for a in anchors)


def test_mssm_third_coupling_mismatches_match_reviewer_values():
    anchors = [a for a in _load_strict(HERE / "verification.json")["anchors"] if a.get("frame") == "MSSM_1TeV"]
    got = sorted(a["third_coupling_mismatch"] for a in anchors)
    assert got == pytest.approx([0.351, 0.602, 0.843], abs=5e-4)


def test_recorded_classes_match_recomputed_classes():
    anchors = _load_strict(HERE / "verification.json")["anchors"]
    for a in anchors:
        if "tau_physical_yr" not in a:
            continue
        assert v.survival_class(a["tau_physical_yr"]) == a["class_physical"]
        assert v.survival_class(a["tau_inverted_yr"]) == a["class_inverted"]
        assert a["flag_scaling"] == (a["class_physical"] != a["class_inverted"])


def test_corridor_monotone_in_alpha():
    rows = _load_strict(HERE / "verification.json")["corridor"]
    for prev, nxt in zip(rows, rows[1:]):
        assert nxt["M_superK_physical_GeV"] < prev["M_superK_physical_GeV"]
        assert nxt["M_superK_inverted_GeV"] > prev["M_superK_inverted_GeV"]
    for row in rows:
        assert row["M_hyperK10_physical_GeV"] > row["M_superK_physical_GeV"]


def test_classification_monotone_in_mass():
    masses = [10.0 ** (14.0 + 0.05 * n) for n in range(60)]
    indices = [POINT_ORDER[v.survival_class(v.tau_physical(m, 26.0))] for m in masses]
    assert indices == sorted(indices)


def test_decisions_table_unique_and_well_formed():
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0] == "decision_id\tkind\tname\tvalue\tbasis"
    body = lines[1:]
    assert all(len(line.split("\t")) == 5 for line in body)
    ids = [line.split("\t")[0] for line in body]
    assert len(ids) == len(set(ids))
    assert len(body) == len(set(body))


def test_decisions_record_every_control_as_reproduced():
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    controls = [line for line in lines[1:] if line.split("\t")[1] == "control"]
    assert len(controls) == 10
    assert all("reproduced=yes" in line for line in controls)


def test_gate_inputs_carry_status_or_source():
    gate = _load_strict(HERE / "design_gate.json")
    for name, item in gate["inputs"].items():
        assert ("status" in item) or ("source" in item), name


def test_scale_gain_matches_builder_reference():
    ref = v.GATE["scale_gain_reference"]
    got = v.scale_gain()
    for key in ("hyperk_10yr_over_superK", "hyperk_20yr_over_superK"):
        assert got[key] == pytest.approx(float(ref[key]), rel=1e-12)


def test_normalization_window_brackets_class():
    # Window (lo, hi]: open at the lower end (the limit itself is AT_THRESHOLD), closed at the upper end.
    for a in _load_strict(HERE / "verification.json")["anchors"]:
        if "class_physical" not in a:
            continue
        tau = a["tau_physical_yr"]
        lo, hi = a["hyperk10_window_factor_lo"], a["hyperk10_window_factor_hi"]
        assert lo < hi
        assert v.survival_class(tau * lo * (1 + 1e-9)) == "HYPERK_10YR_FALSIFIABLE"
        assert v.survival_class(tau * lo * (1 - 1e-6)) == "EXCLUDED_NOW"
        assert v.survival_class(tau * hi * (1 - 1e-9)) == "HYPERK_10YR_FALSIFIABLE"
        assert v.survival_class(tau * hi * (1 + 1e-6)) == "BEYOND_HYPERK_10YR"


def test_window_rows_are_open_below_and_closed_above():
    lines = (HERE / "report.md").read_text(encoding="utf-8").splitlines()
    start = lines.index(WINDOW_HEADING)
    table = []
    for line in lines[start + 2:]:
        if not line.startswith("|"):
            break
        table.append(line)
    body = table[2:]  # header and rule line are skipped
    assert len(body) == 6
    for line in body:
        assert WINDOW_CELL.search(line), line


def test_class_vocabulary_covers_every_class():
    mapping = v.GATE["class_vocabulary_map"]
    assert set(mapping) == {
        "EXCLUDED_NOW", "AT_THRESHOLD_NOT_EXCLUDED", "HYPERK_10YR_FALSIFIABLE", "BEYOND_HYPERK_10YR",
        "ALREADY_EXCLUDED", "THRESHOLD_STRADDLING_UNRESOLVED", "NOT_EXCLUDED_BY_CURRENT_LIMIT", "incomplete",
    }
    assert set(v.POINT_CLASSES) | set(v.INTERVAL_CLASSES) <= set(mapping)


def test_gate_revision_five_supersedes_revision_four():
    gate = _load_strict(HERE / "design_gate.json")
    assert gate["revision"] == 5
    assert gate["status"] == "FROZEN_BEFORE_REVISION_5_OUTPUTS"
    assert gate["supersedes"]["revision"] == 4
    assert gate["supersedes"]["sha256"] == REV4_SHA256
    earlier = {row["revision"]: row["sha256"] for row in gate["earlier_revisions"]}
    assert earlier == {3: REV3_SHA256, 2: REV2_SHA256, 1: REV1_SHA256}


def test_no_banned_token_in_folder_names_or_contents():
    for path in HERE.rglob("*"):
        if not path.is_file():
            continue
        rel = path.relative_to(HERE).as_posix().lower().encode("utf-8")
        assert BANNED.encode("utf-8") not in rel, path
        with open(path, "rb") as handle:
            data = handle.read().lower()
        assert BANNED.encode("utf-8") not in data, path


def test_numeric_inputs_match_frozen_values():
    # Revisions 4 and 5 change labels, comparisons and scope, not these numbers.
    assert (v.TAU_SK, v.TAU_HK10, v.TAU_HK20) == (2.4e34, 7.8e34, 1.0e35)
    assert (v.TAU_REF, v.M_REF, v.A_REF) == (1.0e35, 1.0e16, 38.0)
    assert v.A_MZ == [59.020, 29.585, 8.475]
    assert v.B_SM == [4.1, -3.1666666666666665, -7.0]
    assert v.B_MSSM == [6.6, 1.0, -3.0]
    assert (v.M_SUSY, v.BAND, v.TRIPLE_TOL) == (1000.0, 3.0, 1.0)


def test_hyperk20_is_labelled_without_confidence_level():
    gate = _load_strict(HERE / "design_gate.json")
    assert gate["inputs"]["tau_hyperK_20yr_snowmass_yr"]["confidence_level"].startswith("not stated")
    assert "not like-for-like" in gate["scale_gain_reference"]["comparability"]
    assert "excluded from this statement" in gate["scope"]["channel_convention"]
    assert gate["scope"]["classification_scope"].startswith("point predictions against")
    assert "The 20-year reach is a reference only." in gate["scope"]["classification_scope"]


def test_report_carries_the_confidence_level_caveat():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    assert text.count("confidence level not stated") >= 2


def test_gate_pins_recorded_and_pinned():
    assert _load_strict(HERE / "verification.json")["gate_pins"] == v.gate_pins()
    pins = v.gate_pins()
    assert pins["builder_commit"] == "d6f2f64"
    assert pins["builder_blob_sha256"] == BUILDER_BLOB_SHA256
    assert pins["corridor_commit"] == "e23c9f2"
    assert pins["corridor_blob_sha256"] == CORRIDOR_BLOB_SHA256


def test_reachability_controls_are_reproduced_exactly():
    controls = v.reachability_controls()
    assert controls["all_ok"] is True
    assert len(controls["points"]) == 5
    assert len(controls["intervals"]) == 5
    provenance = [row["provenance"] for row in controls["points"]]
    assert provenance.count("builder control") == 3
    assert sum(1 for p in provenance if p.startswith("implied")) == 2
    assert all(row["provenance"] == "builder control" for row in controls["intervals"])


def test_reachability_controls_recorded_in_outputs():
    recorded = _load_strict(HERE / "verification.json")["reachability_controls"]
    assert recorded == v.reachability_controls()


@pytest.mark.parametrize("lo, hi, expected", [
    (1.0e34, 1.5e34, "ALREADY_EXCLUDED"),
    (1.0e34, 2.4e34, "THRESHOLD_STRADDLING_UNRESOLVED"),
    (2.3e34, 2.4e34, "THRESHOLD_STRADDLING_UNRESOLVED"),
    (2.3e34, 2.5e34, "THRESHOLD_STRADDLING_UNRESOLVED"),
    (2.4e34, 2.4e34, "AT_THRESHOLD_NOT_EXCLUDED"),
    (2.4e34, 3.0e34, "NOT_EXCLUDED_BY_CURRENT_LIMIT"),
    (3.0e34, 3.5e34, "NOT_EXCLUDED_BY_CURRENT_LIMIT"),
])
def test_interval_classes_follow_the_closed_rules(lo, hi, expected):
    assert v.interval_class(lo, hi) == expected


def test_interval_vocabulary_has_no_hyperk_reach_label():
    grid = [1.0e34, 2.3e34, 2.4e34, 2.5e34, 3.0e34, 7.8e34, 2.0e35]
    seen = {v.interval_class(lo, hi) for lo in grid for hi in grid if lo <= hi}
    assert seen <= set(v.INTERVAL_CLASSES)
    assert not any("HYPERK" in label or "BEYOND" in label for label in seen)


@pytest.mark.parametrize("lo, hi, error", [
    (3.0e34, 2.0e34, ValueError),
    (math.nan, 2.0e34, ValueError),
    (1.0e34, math.inf, ValueError),
    (0.0, 2.0e34, ValueError),
    (True, 2.0e34, TypeError),
    ("1e34", 2.0e34, TypeError),
])
def test_interval_rejects_invalid_input(lo, hi, error):
    with pytest.raises(error):
        v.interval_class(lo, hi)


def test_point_boundaries_of_float_inputs_are_decimal_comparisons():
    assert v.survival_class(v.TAU_SK) == "AT_THRESHOLD_NOT_EXCLUDED"
    assert v.survival_class(math.nextafter(v.TAU_SK, 0.0)) == "EXCLUDED_NOW"
    assert v.survival_class(math.nextafter(v.TAU_SK, math.inf)) == "HYPERK_10YR_FALSIFIABLE"
    assert v.survival_class(v.TAU_HK10) == "HYPERK_10YR_FALSIFIABLE"
    assert v.survival_class(math.nextafter(v.TAU_HK10, math.inf)) == "BEYOND_HYPERK_10YR"


def test_live_mutation_of_boundary_labels_is_detected():
    assert v.survival_class(v.TAU_SK) != _rev3_point_class(v.TAU_SK)
    assert v.survival_class(v.TAU_HK10) != _rev3_point_class(v.TAU_HK10)
    above = math.nextafter(v.TAU_HK10, math.inf)
    assert v.survival_class(above) == _rev3_point_class(above)


@pytest.mark.parametrize("bad", [math.nan, math.inf, -math.inf, 0.0, -1.0])
def test_survival_class_rejects_non_finite_or_non_positive(bad):
    with pytest.raises(ValueError):
        v.survival_class(bad)


@pytest.mark.parametrize("bad", [True, False, "1e35", None])
def test_survival_class_rejects_bool_and_non_numbers(bad):
    with pytest.raises(TypeError):
        v.survival_class(bad)


def test_survival_class_classifies_positive_finite_lifetimes():
    assert v.survival_class(1.0e34) == "EXCLUDED_NOW"
    assert v.survival_class(5.0e34) == "HYPERK_10YR_FALSIFIABLE"
    assert v.survival_class(1.0e35) == "BEYOND_HYPERK_10YR"


LIMIT_SK_INT = 24 * 10 ** 33    # 2.4e34 as an exact integer
LIMIT_HK10_INT = 78 * 10 ** 33  # 7.8e34 as an exact integer


def test_exact_limits_are_the_gate_decimals():
    assert v.LIMIT_SK == Fraction(LIMIT_SK_INT)
    assert v.LIMIT_HK10 == Fraction(LIMIT_HK10_INT)
    assert v.LIMIT_HK20 == Fraction(10 ** 35)


def test_integer_limits_are_classified_exactly():
    # Revision 4 gave HYPERK_10YR_FALSIFIABLE for the integer 2.4e34 (argon F01, kill criterion 8).
    assert v.survival_class(LIMIT_SK_INT) == "AT_THRESHOLD_NOT_EXCLUDED"
    assert v.survival_class(LIMIT_SK_INT - 1) == "EXCLUDED_NOW"
    assert v.survival_class(LIMIT_SK_INT + 1) == "HYPERK_10YR_FALSIFIABLE"
    assert v.survival_class(LIMIT_HK10_INT) == "HYPERK_10YR_FALSIFIABLE"
    assert v.survival_class(LIMIT_HK10_INT + 1) == "BEYOND_HYPERK_10YR"


def test_integer_bands_that_binary64_limits_misplaced_are_classified_exactly():
    # Revision 4 put 1.306e18 yr below 2.4e34 in HYPERK, and 3.825e18 yr above 7.8e34 in HYPERK.
    assert v.survival_class(LIMIT_SK_INT - 10 ** 18) == "EXCLUDED_NOW"
    assert v.survival_class(LIMIT_SK_INT - 2 * 10 ** 18) == "EXCLUDED_NOW"
    assert v.survival_class(LIMIT_HK10_INT + 10 ** 18) == "BEYOND_HYPERK_10YR"
    assert v.survival_class(LIMIT_HK10_INT + 4 * 10 ** 18) == "BEYOND_HYPERK_10YR"


def test_binary64_limit_is_not_the_decimal_limit():
    # float(2.4e34) lies 1.306e18 yr below the decimal 2.4e34, so as an exact integer it is excluded.
    assert int(v.TAU_SK) == 23999999999999998693805543689027584
    assert LIMIT_SK_INT - int(v.TAU_SK) == 1306194456310972416
    assert v.survival_class(int(v.TAU_SK)) == "EXCLUDED_NOW"


def test_huge_integers_are_classified_without_overflow():
    assert v.survival_class(10 ** 310) == "BEYOND_HYPERK_10YR"
    assert v.interval_class(10 ** 310, 10 ** 311) == "NOT_EXCLUDED_BY_CURRENT_LIMIT"


def test_integer_intervals_at_and_across_the_limit_are_exact():
    assert v.interval_class(LIMIT_SK_INT, LIMIT_SK_INT) == "AT_THRESHOLD_NOT_EXCLUDED"
    assert v.interval_class(LIMIT_SK_INT - 2 * 10 ** 18, LIMIT_SK_INT - 10 ** 18) == "ALREADY_EXCLUDED"
    assert v.interval_class(LIMIT_SK_INT - 10 ** 18, LIMIT_SK_INT) == "THRESHOLD_STRADDLING_UNRESOLVED"


def test_decimal_and_fraction_inputs_are_exact():
    assert v.survival_class(Decimal("2.4e34")) == "AT_THRESHOLD_NOT_EXCLUDED"
    assert v.survival_class(Decimal("7.8e34")) == "HYPERK_10YR_FALSIFIABLE"
    assert v.survival_class(Decimal("2.39999999999999999999e34")) == "EXCLUDED_NOW"
    assert v.survival_class(Fraction(LIMIT_SK_INT)) == "AT_THRESHOLD_NOT_EXCLUDED"


def test_float_inputs_are_read_as_their_shortest_decimal():
    assert v.survival_class(2.4e34) == "AT_THRESHOLD_NOT_EXCLUDED"
    assert v.survival_class(v.TAU_HK10) == "HYPERK_10YR_FALSIFIABLE"


@pytest.mark.parametrize("bad", [Decimal("NaN"), Decimal("Infinity"), Decimal("-1e34")])
def test_decimal_non_finite_or_non_positive_is_rejected(bad):
    with pytest.raises(ValueError):
        v.survival_class(bad)


def test_strict_loader_rejects_duplicate_keys():
    with pytest.raises(ValueError, match="duplicate JSON key"):
        v.strict_loads('{"class_physical": "EXCLUDED_NOW", "class_physical": "HYPERK_10YR_FALSIFIABLE"}')


@pytest.mark.parametrize("token", ["NaN", "Infinity", "-Infinity"])
def test_strict_loader_rejects_nonfinite_constants(token):
    with pytest.raises(ValueError):
        v.strict_loads('{"x": %s}' % token)


def test_gate_file_reads_without_duplicate_keys():
    gate = v.strict_loads(v.GATE_PATH.read_text(encoding="utf-8"), parse_float=Decimal)
    assert gate["inputs"]["tau_superK_yr"]["value"] == Decimal("2.4e34")
