"""Tests for the Lane E1a cross-check. Run by run.sh with -W error and 0 skips."""
import hashlib
import json
import math
import sys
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


def _reject(token):
    raise ValueError("non-finite constant " + token)


def _load_strict(path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _oracle(m, a):
    """Independent statement of the physical scaling: tau = 1e35 yr (M/1e16)^4 (a/38)^2."""
    return 1.0e35 * (m / 1.0e16) ** 4 * (a / 38.0) ** 2


def _mutant(m, a):
    """Inverted Pillar 4 form, used as a live mutation of the physical scaling."""
    return 1.0e35 * (m / 1.0e16) ** 4 * (38.0 / a) ** 2


def _agrees(impl):
    return all(math.isclose(impl(m, a), _oracle(m, a), rel_tol=1e-12) for m, a in ORACLE_POINTS)


def test_gate_hash_recorded_in_outputs():
    data = _load_strict(HERE / "verification.json")
    gate_bytes = (HERE / "design_gate.json").read_bytes()
    assert data["design_gate_sha256"] == hashlib.sha256(gate_bytes).hexdigest()


def test_outputs_are_strict_json():
    data = _load_strict(HERE / "verification.json")
    json.dumps(data, allow_nan=False)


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
    order = {"EXCLUDED_NOW": 0, "HYPERK_10YR_FALSIFIABLE": 1, "BEYOND_HYPERK_10YR": 2}
    masses = [10.0 ** (14.0 + 0.05 * n) for n in range(60)]
    indices = [order[v.survival_class(v.tau_physical(m, 26.0))] for m in masses]
    assert indices == sorted(indices)


def test_decisions_table_unique_and_well_formed():
    lines = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0] == "decision_id\tkind\tname\tvalue\tbasis"
    body = lines[1:]
    assert all(len(line.split("\t")) == 5 for line in body)
    ids = [line.split("\t")[0] for line in body]
    assert len(ids) == len(set(ids))
    assert len(body) == len(set(body))


def test_gate_inputs_carry_status_or_source():
    gate = _load_strict(HERE / "design_gate.json")
    for name, item in gate["inputs"].items():
        assert ("status" in item) or ("source" in item), name


def test_scale_gain_matches_builder_reference():
    ref = v.GATE["scale_gain_reference"]
    got = v.scale_gain()
    for key in ("hyperk_10yr_over_superK", "hyperk_20yr_over_superK"):
        assert got[key] == pytest.approx(ref[key], rel=1e-12)


def test_normalization_window_brackets_class():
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


def test_class_vocabulary_covers_every_class():
    mapping = v.GATE["class_vocabulary_map"]
    assert set(mapping) == {"EXCLUDED_NOW", "HYPERK_10YR_FALSIFIABLE", "BEYOND_HYPERK_10YR", "incomplete"}


def test_gate_revision_three_supersedes_revision_two():
    gate = _load_strict(HERE / "design_gate.json")
    assert gate["revision"] == 3
    assert gate["supersedes"]["revision"] == 2
    assert gate["supersedes"]["sha256"] == REV2_SHA256
    assert gate["earlier_revisions"][0]["sha256"] == REV1_SHA256


def test_no_banned_token_in_folder_names_or_contents():
    for path in HERE.rglob("*"):
        if not path.is_file():
            continue
        rel = path.relative_to(HERE).as_posix().lower().encode("utf-8")
        assert BANNED.encode("utf-8") not in rel, path
        with open(path, "rb") as handle:
            data = handle.read().lower()
        assert BANNED.encode("utf-8") not in data, path


def test_no_bytecode_or_pytest_cache_left_behind():
    assert not (HERE / "__pycache__").exists()
    assert not (HERE / ".pytest_cache").exists()


def test_numeric_inputs_match_frozen_values():
    # Revision 3 changed labels and scope only (board #471); these are the frozen numbers.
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
    assert gate["scope"]["classification_scope"].startswith("point predictions only")


def test_report_carries_the_confidence_level_caveat():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    assert text.count("confidence level not stated") >= 2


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
