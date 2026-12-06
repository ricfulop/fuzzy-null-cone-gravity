"""Tests for the E-cosmo reproduce step (gate v2.9; decisions D57 to D124).

Run from this folder, writing no bytecode and no pytest cache:

    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_e_cosmo_v2.py

Importing reproduce_v2 writes nothing. The cross-checks below use decimal arithmetic at high
precision, which does not depend on Rule E, so a sign error in Rule E cannot hide in both places.
"""
import contextvars
import copy
import math
import pathlib
import re
import sys
from decimal import Decimal, localcontext
from fractions import Fraction

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reproduce_v2 as rp  # noqa: E402

BANNED = "o" + "r" + "x"  # assembled here so that this file never contains the token
F = Fraction


@pytest.fixture(scope="module")
def gates():
    return rp.strict_load(rp.GATE28_PATH, rp.PIN28), rp.strict_load(rp.GATE29_PATH, rp.PIN29)


def _ref(gate, rid):
    return next(r for r in gate["boundary_references"] if r["id"] == rid)


def _dec(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


def _decimal_edge(e):
    """x + sqrt(A) + sqrt(B) in decimal arithmetic at 120 places (independent of Rule E)."""
    with localcontext() as ctx:
        ctx.prec = 120
        return _dec(e.lightest) + _dec(e.A).sqrt() + _dec(e.B).sqrt()


# ---------------------------------------------------------------- reading the gates

def test_pins_are_the_frozen_gates():
    import hashlib
    assert hashlib.sha256(rp.GATE28_PATH.read_bytes()).hexdigest() == rp.PIN28
    assert hashlib.sha256(rp.GATE29_PATH.read_bytes()).hexdigest() == rp.PIN29


def test_parse_rejects_nonfinite_duplicates_and_non_ascii():
    with pytest.raises(ValueError):
        rp.parse_strict('{"a": NaN}')
    with pytest.raises(ValueError):
        rp.parse_strict('{"a": Infinity}')
    with pytest.raises(ValueError):
        rp.parse_strict('{"a": 1, "a": 2}')
    with pytest.raises(ValueError):
        rp.parse_strict('{"a": "é"}')
    assert isinstance(rp.parse_strict('{"x": 0.0225}')["x"], Decimal)


def test_tampered_copy_fails_the_pin(tmp_path):
    copy = tmp_path / "design_gate_v2_9.json"
    raw = rp.GATE29_PATH.read_bytes()
    copy.write_bytes(raw.replace(b"FROZEN_BEFORE_V2_9_CODE", b"FROZEN_BEFORE_V2_9_CODX", 1))
    with pytest.raises(ValueError):
        rp.strict_load(copy, rp.PIN29)


# ---------------------------------------------------------------- Rule E

RULE_E_CASES = [
    (F(1, 2), F(1), F(0), F(0), -1),     # T < 0
    (F(1), F(0), F(1), F(1), -1),        # Q < 0: 1 < sqrt(1) + sqrt(1)
    (F(2), F(0), F(1), F(3), -1),        # Q = 0 and AB > 0: 2 < 1 + sqrt(3)
    (F(2), F(0), F(0), F(4), 0),         # Q = 0 and AB = 0: 2 = 0 + 2
    (F(5, 2), F(0), F(1), F(1), 1),      # Q > 0, Q^2 - 4AB > 0: 2.5 > 2
    (F(9, 5), F(0), F(1), F(1), -1),     # Q > 0, Q^2 - 4AB < 0: 1.8 < 2
    (F(2), F(0), F(1), F(1), 0),         # Q^2 - 4AB = 0: 2 = 1 + 1
    (F(1), F(0), F(1), F(4), -1),        # 1 < 1 + 2
    (F(4), F(1), F(0), F(0), 1),         # x = 1: 4 > 1 + 0 + 0
]


@pytest.mark.parametrize("s, x, A, B, want", RULE_E_CASES)
def test_rule_e_branches(s, x, A, B, want):
    assert rp.rule_e(s, x, A, B) == want


def test_rule_e_refuses_floats_and_negatives():
    with pytest.raises(TypeError):
        rp.rule_e(0.5, F(0), F(1), F(1))
    with pytest.raises(ValueError):
        rp.rule_e(F(1), F(0), F(-1), F(1))


def test_rule_e_agrees_with_decimal_at_the_edges(gates):
    _, gate29 = gates
    offsets = [F(k, 10 ** rp.PLACES) for k in (0, 1, 5, 1000)]
    for ref in gate29["boundary_references"]:
        e = rp.edge_from_ref(ref)
        total = _decimal_edge(e)
        lo, hi = rp.enclosure(e.lightest, e.A, e.B)
        for base in (lo, hi):
            for off in offsets:
                for s in (base - off, base + off):
                    with localcontext() as ctx:
                        ctx.prec = 120
                        diff = _dec(s) - total
                        want = (diff > 0) - (diff < 0)
                    assert rp.rule_e(s, e.lightest, e.A, e.B) == want, (ref["id"], s)


# ---------------------------------------------------------------- Rule B and the references

def test_constants_quoted_in_the_gate(gates):
    _, gate29 = gates
    assert rp.check_constants_in_gate(gate29) == []


def test_rule_b_radicands_match_the_gate(gates):
    _, gate29 = gates
    assert rp.check_rule_b(gate29["boundary_references"]) == []


@pytest.mark.parametrize("rid, want", [
    ("S_min(IO, 0.0225)", ["11709/4000000", "11387/4000000"]),
    ("S_max(NO, 0.022)", ["1129/2000000", "1531/500000"]),
    ("S_max(IO, 0.0225)", ["12213/4000000", "59681/20000000"]),
])
def test_three_new_radicands(gates, rid, want):
    _, gate29 = gates
    assert _ref(gate29, rid)["radicands_with_x2"] == want
    e = rp.edge_from_ref(_ref(gate29, rid))
    assert [str(e.A), str(e.B)] == want


@pytest.mark.parametrize("rid", [
    "S_min(IO, 0.0225)", "S_max(NO, 0.022)", "S_max(IO, 0.0225)", "S_min(NO, 0.0225)", "S_max(NO, 0.0225)",
    "NO box3 floor", "NO central floor", "IO box3 floor", "IO central floor",
])
def test_each_edge_value_matches_an_independent_decimal_sum(gates, rid):
    gate28, gate29 = gates
    e = rp.edge_from_ref(_ref(gate29, rid))
    total = _decimal_edge(e)
    if e.corner == "best":
        table = Decimal(gate29["thresholds"][e.ordering]["floor_central_report_F60"])
    elif e.lightest == 0 and e.corner == "min":
        table = Decimal(gate29["thresholds"][e.ordering]["floor_box3_report_F60"])
    else:
        table = Decimal(gate29["derived_expected"]["box_edges_decimal"][e.ordering][_ref(gate29, rid)["lightest_eV"]]
                        ["S_" + e.corner])
    assert abs(total - table) < Decimal("1e-40")


# ---------------------------------------------------------------- T31, T32, T33

def test_T31_no_0225_brackets(gates):
    _, gate29 = gates
    refs_by_id = {r["id"]: r for r in gate29["boundary_references"]}
    assert rp.check_T31(refs_by_id, gate29) == []
    probes = {p["id"]: Decimal(p["sum_eV"]) for p in gate29["subregion_probes"]}
    for rid, ids in (("S_min(NO, 0.0225)", ("I19.p2", "I19.p3")), ("S_max(NO, 0.0225)", ("I43.p8", "I43.p9"))):
        total = _decimal_edge(rp.edge_from_ref(refs_by_id[rid]))
        lo, hi = sorted(probes[i] for i in ids)
        assert lo < total < hi, rid
        assert hi - lo == Decimal("1e-41")


def test_T32_and_T33_edges_and_neighbours(gates):
    gate28, gate29 = gates
    th = rp.thresholds(gate29)
    fails, records = rp.check_edges(gate28, gate29, gate29["boundary_references"], th, {})
    assert fails == {"T32": [], "T33": []}
    by = {r["id"]: r for r in records}
    assert by["S_min(IO, 0.0225)"]["edge_label"] == "SURVIVES_OSC_LCDM"
    assert by["S_max(NO, 0.022)"]["edge_label"] == "UNRESOLVED_CONVENTION"
    assert by["S_max(IO, 0.0225)"]["edge_label"] == "SURVIVES_OSC_LCDM"
    assert by["NO box3 floor"]["edge_label"] == "MARGINAL_OSC"
    assert by["IO box3 floor"]["edge_label"] == "MARGINAL_OSC"
    assert by["NO central floor"]["edge_label"] == "SURVIVES_OSC_LCDM"
    assert by["IO central floor"]["edge_label"] == "SURVIVES_OSC_LCDM"
    for r in records:
        assert r["in_box_label"] == r["edge_label"], r["id"]


def test_points_box_fixtures_and_probes(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fails, n = rp.check_points(gate29, th)
    assert fails == []
    assert n == len(gate29["box_fixtures"]) + len(gate29["subregion_probes"]) == 44


def test_guard_raises_below_three_times_the_lightest():
    th = {"NO": {"survival": F(101, 1000), "kill_sum": F(105, 1000), "kill_lightest": F(23, 1000)}}
    with pytest.raises(ValueError):
        rp.label(F(50, 1000), "NO", F(20, 1000), th)                           # 0.050 < 3 x 0.020
    with pytest.raises(ValueError):
        rp.label(F(67, 1000), "NO", F(225, 10000), th)                         # 0.067 < 3 x 0.0225
    assert rp.label(F(675, 10000), "NO", F(225, 10000), th) == "FAIL_OSC"     # equality passes the guard


# ---------------------------------------------------------------- T34

def test_T34_footprint_is_the_nine_named_edges(gates):
    gate28, gate29 = gates
    footprint_fails, claim_fails, rows = rp.check_T34(gate29, gate29["boundary_references"])
    assert footprint_fails == []
    names = sorted(e.name for e, hit, _, _, _ in rows if hit)
    assert names == sorted(r["id"] for r in gate29["boundary_references"]) and len(names) == 9


def test_T34_crossings_and_near_ties_as_the_gate_names_them(gates):
    _, gate29 = gates
    spans_ids = set()
    for e in rp.candidate_edges(gate29):
        spans, pts = rp.fixture_group(gate29, e.ordering, e.lightest, e.corner)
        crossing, near = rp.footprint_evidence(e, spans, pts)
        spans_ids.update(crossing)
        if e.name == "S_min(IO, 0.0225)":
            assert near == ["B05", "B06"] and crossing == []
    assert sorted(spans_ids) == sorted(rp.EXPECTED_CROSSINGS) and len(spans_ids) == 10


def test_T34_b05_and_b06_distances_are_as_the_gate_says(gates):
    _, gate29 = gates
    box = {b["id"]: Decimal(b["sum_eV"]) for b in gate29["box_fixtures"]}
    total = _decimal_edge(rp.box_edge("IO", "min", F(225, 10000)))
    below = box["B05"] - total
    above = box["B06"] - total
    assert below < 0 < above
    assert abs(-below - Decimal("2.7455e-25")) < Decimal("1e-29")
    assert abs(above - Decimal("7.2545e-25")) < Decimal("1e-29")


def test_T34_printed_gap_bound_is_a_finding_not_a_pass(gates):
    gate28, gate29 = gates
    res, rec = rp.run_checks(gate28, gate29)
    assert res["T34"] == []
    assert len(res["T34_gap_claim"]) == 1
    assert "S_max(NO, 0.0231)" in res["T34_gap_claim"][0] and "B12" in res["T34_gap_claim"][0]
    # Independent decimal check of the closest non-footprint sum: it is below the printed 1.6305e-4.
    b12 = next(b for b in gate29["box_fixtures"] if b["id"] == "B12")
    assert b12["lightest_eV"] == "0.0231"
    with localcontext() as ctx:
        ctx.prec = 80
        edge = _dec(F(231, 10000)) + (_dec(F(231, 10000)) ** 2 + _dec(F(805, 10000000))).sqrt() \
            + (_dec(F(231, 10000)) ** 2 + _dec(F(2578, 1000000))).sqrt()
        gap = abs(Decimal(b12["sum_eV"]) - edge)
    assert abs(gap - Decimal("0.000163049977")) < Decimal("1e-12")
    assert gap < Decimal("0.00016305")


# ---------------------------------------------------------------- candidates, reached set, pair counts (D58)

def test_candidate_set_is_the_thirty_fixture_edges(gates):
    _, gate29 = gates
    keys = [e.key() for e in rp.candidate_edges(gate29)]
    assert len(keys) == len(set(keys)) == 30
    assert ("NO", "min", F(21, 1000)) not in keys                  # in the table only; no expectation names it
    assert ("NO", "max", F(21, 1000)) in keys
    assert ("NO", "max", F(225, 10000) + F(4, 10 ** 30)) in keys   # the phantom: I42's upper mass


def test_reached_set_leaves_only_the_phantom_unreached(gates):
    _, gate29 = gates
    reached = rp.reached_keys(gate29)
    cands = rp.candidate_edges(gate29)
    assert sorted(e.name for e in cands if e.key() not in reached) == ["S_max(NO, 0.022500000000000000000000000004)"]
    assert sum(1 for e in cands if e.key() in reached) == 29


def test_fixture_group_takes_a_joint_endpoint_only_at_its_own_bound(gates):
    _, gate29 = gates
    _, low = rp.fixture_group(gate29, "NO", F(225, 10000), "min")
    _, high = rp.fixture_group(gate29, "NO", F(225, 10000), "max")
    low_ids = {i for _, i in low}
    high_ids = {i for _, i in high}
    assert "I37" in low_ids and "I37" not in high_ids     # I37 spans 0.0225 to 0.0230: sum_hi meets the min corner
    assert "I16" in high_ids and "I16" not in low_ids     # I16 spans 0.0222 to 0.0225: sum_lo meets the max corner
    assert not ({"I38", "I18"} & (low_ids | high_ids))    # raising entries are never compared
    _, at_020 = rp.fixture_group(gate29, "NO", F(20, 1000), "min")
    assert "I18" not in {i for _, i in at_020}


def test_pair_counts_reproduce_218_and_232_and_name_the_other_readings(gates):
    gate28, gate29 = gates
    counts = rp.pair_counts(gate29, [r["id"] for r in gate28["boundary_references"]])
    assert counts["six"] == {"raw": 218, "exact": 214, "exact_plus_joint_reached": 216, "exact_plus_joint_static": 216}
    assert counts["nine"] == {"raw": 232, "exact": 228, "exact_plus_joint_reached": 230, "exact_plus_joint_static": 231}
    per = counts["per_reference"]
    assert per["S_min(NO, 0.0225)"] == {"raw": 42, "exact": 40, "joint_static": 1, "joint_reached": 1}
    assert per["S_max(NO, 0.0225)"] == {"raw": 42, "exact": 40, "joint_static": 1, "joint_reached": 1}
    assert per["S_max(NO, 0.022)"] == {"raw": 2, "exact": 2, "joint_static": 1, "joint_reached": 0}
    assert per["NO box3 floor"]["raw"] == per["NO central floor"]["raw"] == 39     # 2 x 39 + 2 x 28 + 2 x 42 = 218
    assert per["IO box3 floor"]["raw"] == per["IO central floor"]["raw"] == 28
    # the T33 breakdown: 6 pairs at IO S_min(0.0225), 2 at NO S_max(0.022), 6 at IO S_max(0.0225)
    assert (per["S_min(IO, 0.0225)"]["raw"], per["S_max(NO, 0.022)"]["raw"], per["S_max(IO, 0.0225)"]["raw"]) == (6, 2, 6)


def test_pair_check_passes_and_catches_a_dropped_fixture(gates):
    gate28, gate29 = gates
    assert rp.check_pairs(gate28, gate29) == []
    broken = copy.deepcopy(gate29)
    broken["box_fixtures"] = [b for b in broken["box_fixtures"] if b["id"] != "B05"]
    # B05 is one field at IO 0.0225, and both IO 0.0225 edges count every field at their own mass: 232 - 2 = 230
    fails = rp.check_pairs(gate28, broken)
    assert len(fails) == 1 and "nine" in fails[0] and "230" in fails[0]


def test_non_raising_expectations_by_gate_list_are_108_not_the_109_in_t34(gates):
    _, gate29 = gates
    counts = {g: sum(1 for x in gate29[g] if x.get("expect") != rp.RAISE)
              for g in ("box_fixtures", "rows", "subregion_probes", "interval_fixtures")}
    assert counts == {"box_fixtures": 28, "rows": 29, "subregion_probes": 14, "interval_fixtures": 37}
    assert sum(counts.values()) == 108


def test_huge_exponent_reads_as_a_finite_decimal():
    big = rp.parse_strict('{"big": 1e400, "tiny": 1e-400}')
    assert isinstance(big["big"], Decimal) and big["big"].is_finite()
    assert isinstance(big["tiny"], Decimal) and big["tiny"].is_finite()


def test_table_coverage_names_only_masses_a_reached_comparison_uses(gates):
    _, gate29 = gates
    assert rp.uncovered_lightests(gate29) == [("NO", "0.022500000000000000000000000003"), ("NO", "0.0231")]


# ---------------------------------------------------------------- T28, the joint rule (D60)

JOINT_LABELS = {"I06": "FAIL_OSC", "I07": "UNRESOLVED_INTERVAL", "I08": "FAIL_OSC", "I09": "UNRESOLVED_INTERVAL",
                "I16": "UNRESOLVED_INTERVAL", "I18": rp.RAISE, "I34": rp.RAISE, "I35": "FAIL_OSC", "I37": "FAIL_OSC",
                "I38": rp.RAISE, "I39": rp.RAISE, "I40": rp.RAISE, "I42": "FAIL_OSC"}


def test_T28_every_joint_gets_the_label_or_raise_the_gate_names(gates):
    _, gate29 = gates
    fails, outcomes = rp.check_T28(gate29)
    assert fails == []
    assert {k: v["label"] for k, v in outcomes.items()} == JOINT_LABELS


def test_T28_raise_messages_name_the_check_that_fires(gates):
    _, gate29 = gates
    _, outcomes = rp.check_T28(gate29)
    assert {k: v["reason"] for k, v in outcomes.items() if v["label"] == rp.RAISE} == {
        "I18": "3x guard on lightest_lo", "I34": "3x guard on lightest_lo", "I38": "sum_lo above sum_hi",
        "I39": "lightest_lo above lightest_hi", "I40": "missing lightest bound"}


def test_T28_guard_on_lightest_hi_changes_exactly_I42(gates):
    _, gate29 = gates
    fails, outcomes = rp.check_T28(gate29)
    assert fails == []
    assert sorted(k for k, v in outcomes.items() if v["M34_label"] != v["label"]) == ["I42"]
    i42 = next(f for f in gate29["interval_fixtures"] if f["id"] == "I42")
    assert rp.joint_outcome(i42, guard_bound="hi") == (rp.RAISE, "3x guard on lightest_hi")


def test_T28_input_checks_raise_before_any_label():
    with pytest.raises(ValueError, match="missing lightest bound"):
        rp.classify_joint("NO", "LCDM", F(6, 100), F(7, 100), None, F(22, 1000))
    with pytest.raises(ValueError, match="lightest_lo above lightest_hi"):
        rp.classify_joint("NO", "LCDM", F(6, 100), F(7, 100), F(24, 1000), F(20, 1000))
    with pytest.raises(ValueError, match="sum_lo above sum_hi"):
        rp.classify_joint("NO", "LCDM", F(8, 100), F(7, 100), F(20, 1000), F(22, 1000))
    with pytest.raises(ValueError, match="3x guard on lightest_lo"):
        rp.classify_joint("NO", "LCDM", F(5, 100), F(5, 100), F(20, 1000), F(22, 1000))


def test_T28_hull_tests_name_the_edge_that_fails():
    assert rp.classify_joint("NO", "LCDM", F(60, 1000), F(70, 1000), F(20, 1000), F(22, 1000)) == "FAIL_OSC"      # I06: lower
    assert rp.classify_joint("NO", "LCDM", F(100, 1000), F(1005, 10000), F(20, 1000), F(21, 1000)) == "FAIL_OSC"  # I08: upper
    assert rp.classify_joint("NO", "LCDM", F(100, 1000), F(102, 1000), F(20, 1000), F(24, 1000)) == "UNRESOLVED_INTERVAL"


def test_T28_guard_reads_lightest_lo_only_and_equality_passes():
    assert rp.classify_joint("NO", "LCDM", F(60, 1000), F(61, 1000), F(20, 1000), F(100, 1000)) == "FAIL_OSC"
    lo, hi = F(225, 10000) + F(3, 10 ** 30), F(225, 10000) + F(4, 10 ** 30)
    assert rp.classify_joint("NO", "LCDM", F(6, 100), 3 * lo, lo, hi) == "FAIL_OSC"                  # I42: sum_hi = 3 x lo
    with pytest.raises(ValueError, match="3x guard"):
        rp.classify_joint("NO", "LCDM", F(6, 100), 3 * lo - F(3, 10 ** 30), lo, hi)                  # 3e-30 below the guard


def test_T28_equal_bounds_use_the_interval_rule_at_that_mass(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    i35 = next(f for f in gate29["interval_fixtures"] if f["id"] == "I35")
    assert rp.joint_outcome(i35, th=th) == ("FAIL_OSC", None)
    # inside the box at 0.0225 eV: 0.1010 is the NO survival contact (UNRESOLVED_CONTACT) and 0.1015 is
    # UNRESOLVED_CONVENTION, so steps (ii) and (iii) give UNRESOLVED_INTERVAL (D73)
    got = rp.classify_joint("NO", "LCDM", F(1010, 10000), F(1015, 10000), F(225, 10000), F(225, 10000), th=th)
    assert got == "UNRESOLVED_INTERVAL"
    with pytest.raises(TypeError):   # equal bounds are the interval rule, which needs the thresholds
        rp.classify_joint("NO", "LCDM", F(1010, 10000), F(1015, 10000), F(225, 10000), F(225, 10000))


def test_T28_a_malformed_fixture_number_stops_the_check_and_is_not_a_RAISE_label(gates):
    """D65: joint_outcome reads all four fixture numbers before its try. Before D65 a malformed sum came back as the
    RAISE label that I18, I34, I38, I39 and I40 expect, while a malformed lightest stopped the check."""
    _, gate29 = gates
    i18 = next(f for f in gate29["interval_fixtures"] if f["id"] == "I18")
    for field in ("sum_lo_eV", "sum_hi_eV", "lightest_lo_eV", "lightest_hi_eV"):
        with pytest.raises(ValueError, match="not a plain decimal"):
            rp.joint_outcome(dict(i18, **{field: "0.0.58"}))
    assert rp.joint_outcome(i18) == (rp.RAISE, "3x guard on lightest_lo")


# ---------------------------------------------------------------- input checks at every entry point (T6, T16; D63)

def test_T6_a_binary64_number_or_a_bool_raises_TypeError(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    with pytest.raises(TypeError):
        rp.label(0.1 + 0.001, "NO", None, th)                 # T16: the binary64 value 0.101 raises TypeError
    with pytest.raises(TypeError):
        rp.label(F(6, 100), "NO", 0.0225, th)
    with pytest.raises(TypeError):
        rp.label(F(6, 100), "NO", True, th)
    with pytest.raises(TypeError):
        rp.classify_joint("NO", "LCDM", 0.06, F(7, 100), F(20, 1000), F(22, 1000))
    with pytest.raises(TypeError):
        rp.classify_joint("NO", "LCDM", F(6, 100), F(7, 100), True, F(22, 1000))
    with pytest.raises(TypeError):
        rp.dec_fraction(0.06)
    with pytest.raises(TypeError):
        rp.dec_fraction(True)


def test_T6_nan_infinity_negative_and_nondecimal_raise_ValueError(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    for bad, why in ((Decimal("NaN"), "not finite"), (Decimal("Infinity"), "not finite"),
                     (Decimal("-Infinity"), "not finite"), ("NaN", "not a decimal string"),
                     ("Infinity", "not a decimal string"), ("1/3", "not a decimal string")):
        with pytest.raises(ValueError, match=why):
            rp.label(bad, "NO", None, th)
    with pytest.raises(ValueError, match="sum is negative"):
        rp.label(F(-1, 100), "NO", None, th)
    with pytest.raises(ValueError, match="lightest is negative"):
        rp.label(F(6, 100), "NO", F(-225, 10000), th)
    with pytest.raises(ValueError, match="sum_lo is negative"):
        rp.classify_joint("NO", "LCDM", F(-1, 100), F(102, 1000), F(20, 1000), F(24, 1000))
    with pytest.raises(ValueError, match="sum_hi is negative"):
        rp.classify_joint("NO", "LCDM", F(0), F(-1, 100), F(20, 1000), F(24, 1000))
    with pytest.raises(ValueError, match="lightest_hi is negative"):
        rp.classify_joint("NO", "LCDM", F(100, 1000), F(102, 1000), F(20, 1000), F(-24, 1000))


def test_T6_unknown_ordering_cosmology_or_guard_bound_raise(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    with pytest.raises(ValueError, match="ordering"):
        rp.label(F(6, 100), "XX", None, th)
    with pytest.raises(ValueError, match="cosmology"):
        rp.label(F(6, 100), "NO", None, th, cosmology="BAD")
    with pytest.raises(ValueError, match="ordering"):
        rp.classify_joint("XX", "LCDM", F(6, 100), F(7, 100), F(20, 1000), F(22, 1000))
    with pytest.raises(ValueError, match="cosmology"):
        rp.classify_joint("NO", "BAD", F(6, 100), F(7, 100), F(20, 1000), F(22, 1000))
    with pytest.raises(ValueError, match="cosmology"):      # equal bounds: checked before the interval step
        rp.classify_joint("NO", "BAD", F(1010, 10000), F(1015, 10000), F(225, 10000), F(225, 10000))
    with pytest.raises(ValueError, match="guard_bound must be one of lo, hi"):
        rp.classify_joint("NO", "LCDM", F(6, 100), F(7, 100), F(20, 1000), F(22, 1000), guard_bound="typo")


def test_T28_the_interval_step_repeats_the_interval_input_checks(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    with pytest.raises(ValueError, match="sum_lo above sum_hi"):
        rp.classify_interval("NO", "LCDM", F(8, 100), F(7, 100), F(225, 10000), th)
    with pytest.raises(ValueError, match="3x guard on lightest"):
        rp.classify_interval("NO", "LCDM", F(5, 100), F(5, 100), F(225, 10000), th)
    with pytest.raises(ValueError, match="cosmology"):
        rp.classify_interval("NO", "BAD", F(1010, 10000), F(1015, 10000), F(225, 10000), th)
    assert rp.classify_interval("NO", "DE", F(6, 100), F(7, 100), F(225, 10000), th) == "FAIL_OSC"
    # no lightest mass is a sum-only interval (D73), not a missing bound
    assert rp.classify_interval("NO", "LCDM", F(1010, 10000), F(1015, 10000), None, th) == "UNRESOLVED_INTERVAL"


def test_T28_the_joint_text_names_no_cosmology_label_so_a_DE_joint_keeps_the_joint_labels():
    assert rp.classify_joint("NO", "DE", F(6, 100), F(7, 100), F(20, 1000), F(22, 1000)) == "FAIL_OSC"
    assert rp.classify_joint("NO", "DE", F(100, 1000), F(102, 1000), F(20, 1000), F(24, 1000)) == "UNRESOLVED_INTERVAL"


# ---------------------------------------------------------------- T17, the interval fixtures I01 to I18 (D73)

INTERVAL_LABELS = {"I01": "FAIL_OSC", "I02": "UNRESOLVED_INTERVAL", "I03": "SURVIVES_OSC_LCDM", "I04": "FAIL_OSC",
                   "I05": "UNRESOLVED_INTERVAL", "I06": "FAIL_OSC", "I07": "UNRESOLVED_INTERVAL", "I08": "FAIL_OSC",
                   "I09": "UNRESOLVED_INTERVAL", "I10": "SURVIVES_OSC_LCDM", "I11": "UNRESOLVED_INTERVAL",
                   "I12": "UNRESOLVED_INTERVAL", "I13": "UNRESOLVED_INTERVAL", "I14": "UNRESOLVED_INTERVAL",
                   "I15": "FAIL_OSC", "I16": "UNRESOLVED_INTERVAL", "I17": "UNRESOLVED_CONVENTION", "I18": rp.RAISE}


def test_T17_I01_to_I18_hold_exactly(gates):
    _, gate29 = gates
    fails, outcomes = rp.check_T17(gate29, rp.thresholds(gate29))
    assert fails == []
    assert {k: v["label"] for k, v in outcomes.items()} == INTERVAL_LABELS


def test_T17_the_v22_draft_cases_and_the_I18_raise(gates):
    _, gate29 = gates
    _, outcomes = rp.check_T17(gate29, rp.thresholds(gate29))
    assert outcomes["I05"]["label"] == "UNRESOLVED_INTERVAL"     # (a) straddles the box top
    assert outcomes["I07"]["label"] == "UNRESOLVED_INTERVAL"     # (b)
    assert outcomes["I08"]["label"] == "FAIL_OSC"                # (c): the box top at 0.021 eV is below 0.100
    assert outcomes["I04"]["label"] == "FAIL_OSC"                # (d): wholly above the box at 0.020 eV
    assert outcomes["I18"] == {"label": rp.RAISE, "reason": "3x guard on lightest_lo"}


def test_T17_control_mutant_that_skips_the_endpoint_comparison_is_caught_by_I02_and_I13(gates):
    _, gate29 = gates
    fails, outcomes = rp.check_T17(gate29, rp.thresholds(gate29), compare_ends=False)
    # without the comparison, step (iii) returns SURVIVES at sum_lo for I02 and I13; I17 reads the same either way
    assert sorted(f.split(":")[0] for f in fails) == ["I02", "I13"]
    assert outcomes["I02"]["label"] == outcomes["I13"]["label"] == "SURVIVES_OSC_LCDM"
    assert outcomes["I17"]["label"] == "UNRESOLVED_CONVENTION"


def test_T17_sum_only_intervals_use_the_floor_and_have_no_upper_edge(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert rp.classify_interval("NO", "LCDM", F(1005, 10000), F(1009, 10000), None, th) == "SURVIVES_OSC_LCDM"
    assert rp.classify_interval("NO", "LCDM", F(50, 1000), F(70, 1000), None, th) == "UNRESOLVED_INTERVAL"
    assert rp.classify_interval("NO", "LCDM", F(40, 1000), F(50, 1000), None, th) == "FAIL_OSC"
    assert rp.classify_interval("NO", "LCDM", F(2, 10), F(3, 10), None, th) == "KILLED_OSC_95"


def test_T17_the_3x_guard_reads_sum_hi_and_equality_passes(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    lo = F(225, 10000)
    assert rp.classify_interval("NO", "LCDM", F(675, 10000), F(675, 10000), lo, th) == "FAIL_OSC"   # equal to 3 x lo
    with pytest.raises(ValueError, match="3x guard on lightest"):
        rp.classify_interval("NO", "LCDM", F(600, 10000), F(675, 10000) - F(1, 10 ** 30), lo, th)


# ---------------------------------------------------------------- T24, the straddles and the subregion probes (D74)

PROBE_COUNT = 14
# The edges each straddle's interval crosses (lo < edge < hi), worked out by hand from the fixture ends and then checked
# by Rule E. I24 and I30 cross the central floors and are UNRESOLVED_INTERVAL by step (iii); the rest by step (ii).
CROSSED = {
    "I05": {("NO", "max", F(11, 500))},
    "I11": {("IO", "max", F(9, 400))},
    "I12": {("NO", "min", F(9, 400))},
    "I14": {("NO", "min", F(0)), ("NO", "best", F(0))},
    "I19": {("NO", "min", F(9, 400))},
    "I21": {("NO", "min", F(0))},
    "I24": {("NO", "best", F(0))},
    "I27": {("IO", "min", F(0))},
    "I30": {("IO", "best", F(0))},
    "I43": {("NO", "min", F(9, 400)), ("NO", "max", F(9, 400))},
}
# The labels of the clip control of T24 (mutant M33): only the fixed-lightest straddles are clipped, so I14, I21, I24,
# I27 and I30 keep their sum-only verdicts.
CLIPPED = {"I05": "UNRESOLVED_INTERVAL", "I11": "SURVIVES_OSC_LCDM", "I12": "SURVIVES_OSC_LCDM",
           "I14": "UNRESOLVED_INTERVAL", "I19": "SURVIVES_OSC_LCDM", "I21": "UNRESOLVED_INTERVAL",
           "I24": "UNRESOLVED_INTERVAL", "I27": "UNRESOLVED_INTERVAL", "I30": "UNRESOLVED_INTERVAL",
           "I43": "UNRESOLVED_INTERVAL"}


def _crossed(fx):
    """The edges an interval fixture's interval crosses, as (ordering, corner, lightest) keys: the box floor, the central
    floor, and for a box mass the box top too. Rule E decides each crossing."""
    ordering = fx["ordering"]
    x = None if fx.get("lightest_eV") is None else rp.dec_fraction(fx["lightest_eV"])
    lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
    edges = [rp.box_edge(ordering, "min", rp.ZERO), rp.central_edge(ordering)]
    if x is not None:
        edges += [rp.box_edge(ordering, "min", x), rp.box_edge(ordering, "max", x)]
    return {e.key() for e in edges if rp.sign_diff(lo, e) < 0 and rp.sign_diff(hi, e) > 0}


def test_T24_the_ten_straddles_read_UNRESOLVED_INTERVAL_unclipped(gates):
    _, gate29 = gates
    fails, outcomes = rp.check_T24(gate29, rp.thresholds(gate29))
    assert fails == []
    assert sorted(outcomes["straddles"]) == sorted(rp.STRADDLES) == sorted(CROSSED)
    assert {v["label"] for v in outcomes["straddles"].values()} == {"UNRESOLVED_INTERVAL"}


def test_T24_the_straddle_list_is_the_one_the_gate_text_names(gates):
    _, gate29 = gates
    text = next(t for t in gate29["tests_planned"] if t.startswith("T24"))
    assert tuple(re.findall(r"\bI\d{2}\b", text)) == rp.STRADDLES


def test_T24_each_straddle_crosses_the_edges_worked_out_by_hand(gates):
    _, gate29 = gates
    by_id = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    assert {fid: _crossed(by_id[fid]) for fid in rp.STRADDLES} == CROSSED


def test_T24_clip_control_is_M33_and_moves_exactly_the_fixtures_the_gate_names(gates):
    _, gate29 = gates
    m33 = next(m for m in gate29["mutations_planned"] if m.startswith("M33"))
    named = re.findall(r"\bI\d{2}\b", m33)
    fails, outcomes = rp.check_T24(gate29, rp.thresholds(gate29), clip=True)
    moved = sorted(f.split(":")[0] for f in fails)
    assert moved == named == ["I11", "I12", "I19"]
    assert {k: v["label"] for k, v in outcomes["straddles"].items()} == CLIPPED


def test_T24_probes_give_the_gate_verdicts_and_lie_inside_their_parents(gates):
    _, gate29 = gates
    _, outcomes = rp.check_T24(gate29, rp.thresholds(gate29))
    probes = outcomes["probes"]
    assert len(probes) == PROBE_COUNT == len(gate29["subregion_probes"])
    assert {k: v["label"] for k, v in probes.items()} == {p["id"]: p["expect"] for p in gate29["subregion_probes"]}
    assert all(v["inside_parent"] for v in probes.values())


def test_T24_the_41_digit_probes_are_the_enclosures_of_the_two_box_edges(gates):
    _, gate29 = gates
    got = {p["id"]: rp.dec_fraction(p["sum_eV"]) for p in gate29["subregion_probes"]}
    smin, smax = rp.box_edge("NO", "min", F(9, 400)), rp.box_edge("NO", "max", F(9, 400))
    lo, hi = rp.enclosure(smin.lightest, smin.A, smin.B)
    assert hi - lo == F(1, 10 ** 41)
    assert got["I19.p2"] == got["I43.p2"] == lo
    assert got["I19.p3"] == got["I43.p3"] == hi
    lo2, hi2 = rp.enclosure(smax.lightest, smax.A, smax.B)
    assert hi2 - lo2 == F(1, 10 ** 41)
    assert got["I43.p8"] == lo2 and got["I43.p9"] == hi2


def test_T24_the_containment_check_is_not_vacuous(gates):
    _, gate29 = gates
    parent = next(fx for fx in gate29["interval_fixtures"] if fx["id"] == "I43")

    def probe(ordering="NO", cosmology="LCDM", lightest="0.0225", sum_eV="0.1005"):
        return {"ordering": ordering, "cosmology": cosmology, "lightest_eV": lightest, "sum_eV": sum_eV}

    assert rp.inside_parent(probe(), parent)                  # the lower endpoint itself
    assert rp.inside_parent(probe(sum_eV="0.1025"), parent)   # the upper endpoint itself
    assert not rp.inside_parent(probe(sum_eV="0.1026"), parent)
    assert not rp.inside_parent(probe(ordering="IO"), parent)
    assert not rp.inside_parent(probe(cosmology="DE"), parent)
    assert not rp.inside_parent(probe(lightest="0.022"), parent)


def test_T24_a_probe_outside_its_parent_with_the_wrong_verdict_fails_twice(gates):
    _, gate29 = gates
    bad = copy.deepcopy(gate29)
    next(p for p in bad["subregion_probes"] if p["id"] == "I43.p6")["sum_eV"] = "0.1030"
    fails, _ = rp.check_T24(bad, rp.thresholds(bad))
    assert "I43.p6: not inside its parent I43" in fails
    assert "I43.p6: the reference gives FAIL_OSC, the probe expects UNRESOLVED_CONVENTION" in fails


# ---------------------------------------------------------------- T25, the M15 flip set (D75)

def test_T25_the_row_flip_set_is_R06_R18_R19_and_each_reads_SURVIVES_under_M15(gates):
    _, gate29 = gates
    flips = rp.contact_flips(gate29, rp.thresholds(gate29))
    assert sorted(flips["rows"]) == ["R06", "R18", "R19"]
    for rid in ("R06", "R18", "R19"):
        assert flips["rows"][rid] == {"gate": "UNRESOLVED_CONTACT", "M15": "SURVIVES_OSC_LCDM",
                                      "expect": "UNRESOLVED_CONTACT"}


def test_T25_the_flip_set_is_exactly_the_rows_the_gate_labels_UNRESOLVED_CONTACT(gates):
    """M15 removes only the contact return of label, so the rows it changes are the rows the gate labels contact."""
    _, gate29 = gates
    th = rp.thresholds(gate29)
    contact_rows = {r["id"] for r in gate29["rows"] if rp.point_outcome(r, th)[0] == "UNRESOLVED_CONTACT"}
    assert set(rp.contact_flips(gate29, th)["rows"]) == contact_rows == {"R06", "R18", "R19"}


def test_T25_precondition_every_row_gives_its_expected_label_under_the_gate(gates):
    """The flip set is a set of expectations, so the labels it starts from must be the gate's own (labels only; flags
    are T14)."""
    _, gate29 = gates
    th = rp.thresholds(gate29)
    for r in gate29["rows"]:
        assert rp.point_outcome(r, th) == (r["expect"], None), r["id"]


def test_T25_R19_sits_on_both_contact_edges_and_M15_reads_SURVIVES_not_KILLED(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    r19 = next(r for r in gate29["rows"] if r["id"] == "R19")
    s, x = rp.dec_fraction(r19["sum_eV"]), rp.dec_fraction(r19["lightest_eV"])
    assert s == th["IO"]["survival"] and x == th["IO"]["kill_lightest"]   # the kill test is strict, so x does not kill
    assert rp.label(s, "IO", x, th, "LCDM") == "UNRESOLVED_CONTACT"
    assert rp.label(s, "IO", x, th, "LCDM", contact="v21") == "SURVIVES_OSC_LCDM"


def test_T25_the_interval_flip_set_is_empty_and_I41_stays_UNRESOLVED_INTERVAL_under_M15(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert rp.contact_flips(gate29, th)["intervals"] == {}
    i41 = next(fx for fx in gate29["interval_fixtures"] if fx["id"] == "I41")
    assert rp.interval_outcome(i41, th) == ("UNRESOLVED_INTERVAL", None)
    # under M15 the 0.1010 end reads SURVIVES and the 0.1015 end CONVENTION, so the two ends still differ
    assert rp.interval_outcome(i41, th, contact="v21") == ("UNRESOLVED_INTERVAL", None)


def test_T25_M15_is_the_pinned_v21_rules_on_every_point_the_contact_rule_reaches(gates):
    """The v2.1 gate's rules 4 to 7 (design_gate_v2_1.json, pinned) give the label that M15 gives on each row, box fixture
    and probe that the floors (rules 2 and 3) do not decide. The thresholds of v2.9 and v2.1 are equal."""
    _, gate29 = gates
    gate21 = rp.strict_load(rp.GATE21_PATH, rp.PIN21)
    th, th21 = rp.thresholds(gate29), rp.thresholds(gate21)
    assert th == th21
    checked = 0
    for p in gate29["rows"] + gate29["box_fixtures"] + gate29["subregion_probes"]:
        base, _ = rp.point_outcome(p, th)
        if base in ("FAIL_OSC", "MARGINAL_OSC", rp.RAISE):
            continue
        s = rp.dec_fraction(p["sum_eV"])
        x = None if p["lightest_eV"] is None else rp.dec_fraction(p["lightest_eV"])
        m15, _ = rp.point_outcome(p, th, contact="v21")
        assert m15 == rp.v21_rules(s, x, p["ordering"], p["cosmology"], th21), p["id"]
        checked += 1
    assert checked == 40   # 29 rows, 30 box fixtures and 14 probes, less 21 FAIL_OSC, 10 MARGINAL_OSC and 2 raises


def test_T25_points_outside_the_T25_scope_that_M15_changes_are_the_gate_CONTACT_points(gates):
    _, gate29 = gates
    flips = rp.contact_flips(gate29, rp.thresholds(gate29))["box_fixtures_and_probes"]
    contact = {p["id"] for p in gate29["box_fixtures"] + gate29["subregion_probes"]
               if p["expect"] == "UNRESOLVED_CONTACT"}
    assert set(flips) == contact == {"B11", "B13", "I43.p5"}
    assert flips["B11"]["M15"] == "UNRESOLVED_CONVENTION"    # NO 0.023 eV, sum 0.1030: above the survival edge
    assert flips["B13"]["M15"] == "SURVIVES_OSC_LCDM"        # IO 0.024 eV, sum 0.1330: on the survival edge
    assert flips["I43.p5"]["M15"] == "SURVIVES_OSC_LCDM"     # NO 0.0225 eV, sum 0.1010: on the survival edge


def test_T25_an_unknown_contact_rule_raises_before_any_label_is_returned(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    with pytest.raises(ValueError):
        rp.label(F(101, 1000), "NO", None, th, contact="v22")   # the sum is on the survival edge; still no label
    with pytest.raises(ValueError):
        rp.classify_interval("NO", "LCDM", F(1, 100), F(101, 1000), None, th, contact="v22")
    with pytest.raises(ValueError):
        rp.classify_joint("NO", "LCDM", F(1, 100), F(101, 1000), F(0), F(0), th=th, contact="v22")


def test_T25_the_default_is_the_gate_contact_rule_and_v21_is_the_other_reading(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    s = F(101, 1000)
    assert rp.label(s, "NO", None, th) == rp.label(s, "NO", None, th, "LCDM", True, "gate") == "UNRESOLVED_CONTACT"
    assert rp.label(s, "NO", None, th, contact="v21") == "SURVIVES_OSC_LCDM"


# ---------------------------------------------------------------- T14, the flags (D76)

def test_T14_flag_thresholds_are_the_definitions_and_agree_with_the_names(gates):
    _, gate29 = gates
    th = rp.flag_thresholds(gate29)
    assert sorted(th) == sorted(gate29["flags"]) and len(th) == 7
    assert th["flag_w0wa_desy5_fc_0p126"] == F(63, 500)
    assert th["flag_w0wa_fc_0p177"] == F(177, 1000)
    assert th["flag_lcdm_degenerate_0p0642"] == F(321, 5000)


def test_T14_every_flag_of_every_row_follows_the_strict_rule(gates):
    _, gate29 = gates
    th = rp.flag_thresholds(gate29)
    for r in gate29["rows"]:
        assert r["flags"] == rp.strict_flags(rp.dec_fraction(r["sum_eV"]), th), r["id"]
    fails, _ = rp.check_T14(gate29)
    assert fails == []


def test_T14_R24_to_R27_are_the_boundary_pairs_off_at_the_threshold_and_on_one_step_above(gates):
    _, gate29 = gates
    th = rp.flag_thresholds(gate29)
    rows = {r["id"]: r for r in gate29["rows"]}
    assert [rp.dec_fraction(rows[k]["sum_eV"]) for k in ("R24", "R25", "R26", "R27")] == [
        F("0.126"), F("0.1261"), F("0.177"), F("0.1771")]
    assert rows["R24"]["flags"]["flag_w0wa_desy5_fc_0p126"] is False
    assert rows["R25"]["flags"]["flag_w0wa_desy5_fc_0p126"] is True
    assert rows["R26"]["flags"]["flag_w0wa_fc_0p177"] is False
    assert rows["R27"]["flags"]["flag_w0wa_fc_0p177"] is True
    assert rp.strict_flags(F("0.126"), th)["flag_w0wa_desy5_fc_0p126"] is False
    assert rp.strict_flags(F("0.1261"), th)["flag_w0wa_desy5_fc_0p126"] is True
    assert rp.strict_flags(F("0.177"), th)["flag_w0wa_fc_0p177"] is False
    assert rp.strict_flags(F("0.1771"), th)["flag_w0wa_fc_0p177"] is True


def test_T14_the_non_strict_reading_of_the_two_named_flags_changes_exactly_R24_and_R26(gates):
    """M14 as a control: with >= in place of > for the two flags the gate names, only R24 and R26 change."""
    _, gate29 = gates
    _, record = rp.check_T14(gate29)
    assert record["M14_non_strict_changes"] == [["R24", "flag_w0wa_desy5_fc_0p126"], ["R26", "flag_w0wa_fc_0p177"]]


def test_T14_a_flag_that_breaks_the_strict_rule_is_caught(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    next(r for r in tampered["rows"] if r["id"] == "R24")["flags"]["flag_w0wa_desy5_fc_0p126"] = True
    fails, _ = rp.check_T14(tampered)
    assert "R24 flag_w0wa_desy5_fc_0p126: gate says True, the strict rule gives False" in fails


def test_T14_a_flag_definition_that_disagrees_with_its_name_is_refused(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    text = tampered["flags"]["flag_w0wa_desy5_fc_0p126"]
    tampered["flags"]["flag_w0wa_desy5_fc_0p126"] = text.replace("0.126", "0.127")
    with pytest.raises(ValueError):
        rp.flag_thresholds(tampered)


def test_T14_flipping_every_flag_leaves_every_label_unchanged(gates):
    """Flags are independent of the disposition and never kill: label reads no flag."""
    _, gate29 = gates
    th = rp.thresholds(gate29)
    flipped = copy.deepcopy(gate29)
    for r in flipped["rows"]:
        r["flags"] = {k: not v for k, v in r["flags"].items()}
    for before, after in zip(gate29["rows"], flipped["rows"]):
        assert rp.point_outcome(after, th) == rp.point_outcome(before, th), before["id"]


def test_T16_decimal_strings_give_the_exact_labels(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert rp.label("0.101", "NO", None, th) == "UNRESOLVED_CONTACT"      # T16: the decimal string 0.101, NO, LCDM
    assert rp.label(Decimal("0.101"), "NO", None, th) == "UNRESOLVED_CONTACT"
    assert rp.label("0.100", "NO", None, th) == "SURVIVES_OSC_LCDM"


# ---------------------------------------------------------------- the printed T34 bound and the readings (D61, D62)

def test_T34_rounded_down_bound_holds_and_the_printed_bound_does_not(gates):
    _, gate29 = gates
    _, _, rows = rp.check_T34(gate29, gate29["boundary_references"])
    gaps = [g for e, hit, g, _, _ in rows if not hit and g is not None]
    assert len(gaps) == 21
    assert F(16304, 10 ** 8) <= min(gaps) < F(16305, 10 ** 8)
    claim = rp.build_report()["claims"]["T34_printed_gap_bound"]
    assert claim["holds"] is False and claim["holds_rounded_down"] is True
    assert claim["printed_bound_eV"] == "1.6305e-4" and claim["rounded_down_bound_eV"] == "1.6304e-4"
    assert claim["reading"] == rp.T34_READING


def test_T34_minimum_is_an_own_lightest_comparison(gates):
    _, gate29 = gates
    _, _, rows = rp.check_T34(gate29, gate29["boundary_references"])
    e, _, gap, fid, _ = min((r for r in rows if not r[1] and r[2] is not None), key=lambda r: r[2])
    assert e.name == "S_max(NO, 0.0231)" and fid == "B12"
    b12 = next(b for b in gate29["box_fixtures"] if b["id"] == "B12")
    assert rp.lightest_of(b12) == e.lightest == F(231, 10000)


def test_I35_mass_matches_no_reference_edge_so_the_pair_counts_do_not_depend_on_its_label(gates):
    gate28, gate29 = gates
    i35 = next(f for f in gate29["interval_fixtures"] if f["id"] == "I35")
    lo = rp.dec_fraction(i35["lightest_lo_eV"])
    assert lo == rp.dec_fraction(i35["lightest_hi_eV"]) and lo != F(225, 10000)
    masses = {(e.ordering, e.lightest) for e in (rp.edge_from_ref(r) for r in gate29["boundary_references"])}
    assert ("NO", lo) not in masses
    pairs = rp.pair_counts(gate29, [r["id"] for r in gate28["boundary_references"]])
    assert pairs["six"]["raw"] == 218 and pairs["nine"]["raw"] == 232


def test_exact_drops_only_the_four_pairs_of_I38_and_says_so(gates):
    gate28, gate29 = gates
    pairs = rp.pair_counts(gate29, [r["id"] for r in gate28["boundary_references"]])
    gaps = {name: row["raw"] - row["exact"] for name, row in pairs["per_reference"].items() if row["raw"] != row["exact"]}
    assert gaps == {"S_min(NO, 0.0225)": 2, "S_max(NO, 0.0225)": 2}     # two sums of I38 at each NO 0.0225 edge
    assert (pairs["six"]["raw"], pairs["six"]["exact"]) == (218, 214)
    assert (pairs["nine"]["raw"], pairs["nine"]["exact"]) == (232, 228)
    assert "I38" in rp.PAIR_READING


def test_the_pair_count_item_is_closed_by_the_builder_sign_off():
    """D66: the gate's builder named the raw reading as intended (#4803). The item leaves the open list, and the
    reading records the sign-off."""
    report = rp.build_report()
    assert not any("T32/T33" in item for item in report["open_in_slice_1"])
    assert "#4803" in rp.PAIR_READING and "218" in rp.PAIR_READING
    assert (report["pairs"]["six"]["raw"], report["pairs"]["nine"]["raw"]) == (218, 232)


# ---------------------------------------------------------------- mutants M43 to M48

@pytest.mark.parametrize("mutant, kills", [
    ("M43", ["T34"]), ("M44", ["T34"]), ("M45", ["T34"]),
    ("M46", ["T33"]), ("M47", ["T33"]), ("M48", ["T33"]),
    ("M30", ["T22"]),
    ("M38", ["T32"]), ("M39", ["T32"]), ("M42", ["T32"]),
    ("M13", ["T17"]), ("M33", ["T24"]),
    ("M1", ["T17", "T22", "T24", "T31_partition", "T32", "T33", "points", "rows"]),
    ("M2", ["T17", "T22", "T24", "T31_partition", "T32", "T33", "points", "rows"]),
    ("M3", ["points", "rows"]),
    ("M4", ["T17", "T22", "T24", "T31_partition", "T32", "T33", "points", "rows"]),
    ("M5", ["T22", "T24", "T31_handoff", "T32", "T34", "points", "rule_b"]),
    ("M6", ["T22", "T24", "T32", "T34", "points", "rows"]),
    ("M7", ["T14"]),
    ("M8", ["T17", "T24", "T28", "T31_partition", "points", "rows"]),
    ("M9", ["points", "rows"]),
    ("M10", ["T6"]),
    ("M11", ["T24", "T32", "points", "rows"]),
    ("M12", ["points", "rows"]),
    ("M15", ["T24", "T31_partition", "points", "rows"]),
    ("M16", ["T16", "T6"]),
    ("M17", ["T17", "T23", "T28"]),
    ("M18", ["T17", "T23", "T24", "T28"]),
    ("M19", ["T23", "T24", "T31_partition", "T32", "T33", "points"]),
    ("M20", ["T24", "T31_partition", "T32", "T33", "points"]),
    ("M21", ["T23", "T24", "T31_partition", "T32", "T33", "points", "rows"]),
    ("M22", ["T17", "T23", "T28"]),
    ("M23", ["T17", "T24"]),
    ("M24", ["T17", "T22", "T24", "T31_handoff", "T32", "T33", "T34", "points", "rows", "rule_b"]),
    ("M25", ["T24", "T32", "T34", "points"]),
    ("M26", ["T23", "T28", "points"]),
    ("M27", ["T17", "T24"]),
    ("M28", ["T23", "T28", "T31_partition", "points"]),
    ("M29", ["T23", "T24", "T28"]),
    ("M31", ["T17", "T24"]),
    ("M32", ["T28", "T6"]),
    ("M34", ["T28"]),
    ("M35", ["points"]),
    ("M36", ["T17", "T24", "T31_partition", "T32", "T33", "points", "rows"]),
    ("M37", ["T24", "T31_partition", "T32", "T33", "points"]),
    ("M40", ["T17", "T23", "T28"]),
    ("M41", ["T17", "T24"]),
    ("M14", ["T14"]),
])
def test_mutants_are_killed_by_the_check_the_gate_names(gates, mutant, kills):
    gate28, gate29 = gates
    res, _ = rp.run_checks(gate28, gate29, mutant)
    assert sorted(k for k in rp.KILL_CHECKS if res[k]) == kills


def test_base_run_has_no_kill(gates):
    gate28, gate29 = gates
    res, _ = rp.run_checks(gate28, gate29)
    assert [k for k in rp.KILL_CHECKS if res[k]] == []


# ---------------------------------------------------------------- M1, the kill sum at the survival edge (D81)

def test_rows_check_is_clean_on_the_gate(gates):
    _, gate29 = gates
    assert rp.check_rows(gate29, rp.thresholds(gate29)) == []


def _m1_thresholds(gate):
    return {o: dict(t, kill_sum=t["survival"]) for o, t in rp.thresholds(gate).items()}


def _names(items):
    return sorted(item.split(":")[0] for item in items)


def test_M1_moves_exactly_the_four_rows_the_gate_names_each_to_KILLED_OSC_95(gates):
    _, gate29 = gates
    th, th1 = rp.thresholds(gate29), _m1_thresholds(gate29)
    moved = [(r["id"], rp.point_outcome(r, th)[0], rp.point_outcome(r, th1)[0]) for r in gate29["rows"]
             if rp.point_outcome(r, th)[0] != rp.point_outcome(r, th1)[0]]
    assert moved == [(rid, "UNRESOLVED_CONVENTION", "KILLED_OSC_95") for rid in ("R07", "R08", "R12", "R20")]


def test_M1_strict_edge_probes_move_only_above_the_survival_edge(gates):
    _, gate29 = gates
    th, th1 = rp.thresholds(gate29), _m1_thresholds(gate29)
    eps = F(1, 10 ** 24)
    for o in ("NO", "IO"):
        s0 = th[o]["survival"]
        probes = (s0 - eps, s0, s0 + eps)
        assert [rp.label(s, o, None, th) for s in probes] == [
            "SURVIVES_OSC_LCDM", "UNRESOLVED_CONTACT", "UNRESOLVED_CONVENTION"]
        assert [rp.label(s, o, None, th1) for s in probes] == [
            "SURVIVES_OSC_LCDM", "UNRESOLVED_CONTACT", "KILLED_OSC_95"]


def test_M1_also_moves_five_points_one_interval_and_two_edges_the_row_list_does_not_name(gates):
    """The gate's M1 line names the four rows. The kill sum is a threshold that every check reads, so M1 also moves
    B03, B11 and I43.p6 to I43.p8 (points, and T24 for the probes), I17 (T17), the edges S_max(NO, 0.0225) and
    S_max(NO, 0.022) (T32 and T33) and the reported kill sums (T22). This control names each one (D81)."""
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M1")
    assert _names(fails["rows"]) == ["R07", "R08", "R12", "R20"]
    assert _names(fails["points"]) == ["B03", "B11", "I43.p6", "I43.p7", "I43.p8"]
    assert _names(fails["T17"]) == ["I17"]
    assert _names(fails["T24"]) == ["I43.p6", "I43.p7", "I43.p8"]
    assert _names(fails["T32"] + fails["T33"]) == ["S_max(NO, 0.022)", "S_max(NO, 0.0225)"]
    assert _names(fails["T22"]) == ["IO kill_sum", "NO kill_sum"]


# ---------------------------------------------------------------- M2, the survival edge at the kill sum (D82)

def _m2_thresholds(gate):
    return {o: dict(t, survival=t["kill_sum"]) for o, t in rp.thresholds(gate).items()}


def test_M2_moves_exactly_the_six_rows_the_gate_names_to_the_labels_it_names(gates):
    _, gate29 = gates
    th, th2 = rp.thresholds(gate29), _m2_thresholds(gate29)
    moved = [(r["id"], rp.point_outcome(r, th)[0], rp.point_outcome(r, th2)[0]) for r in gate29["rows"]
             if rp.point_outcome(r, th)[0] != rp.point_outcome(r, th2)[0]]
    assert moved == [("R06", "UNRESOLVED_CONTACT", "SURVIVES_OSC_LCDM"),
                     ("R07", "UNRESOLVED_CONVENTION", "SURVIVES_OSC_LCDM"),
                     ("R08", "UNRESOLVED_CONVENTION", "UNRESOLVED_CONTACT"),
                     ("R12", "UNRESOLVED_CONVENTION", "SURVIVES_OSC_LCDM"),
                     ("R18", "UNRESOLVED_CONTACT", "SURVIVES_OSC_LCDM"),
                     ("R20", "UNRESOLVED_CONVENTION", "SURVIVES_OSC_LCDM")]


def test_M2_strict_edge_probes_at_the_kill_sums_move_only_below_and_at_them(gates):
    _, gate29 = gates
    th, th2 = rp.thresholds(gate29), _m2_thresholds(gate29)
    eps = F(1, 10 ** 24)
    for o in ("NO", "IO"):
        k0 = th[o]["kill_sum"]
        probes = (k0 - eps, k0, k0 + eps)
        assert [rp.label(s, o, None, th) for s in probes] == [
            "UNRESOLVED_CONVENTION", "UNRESOLVED_CONVENTION", "KILLED_OSC_95"]
        assert [rp.label(s, o, None, th2) for s in probes] == [
            "SURVIVES_OSC_LCDM", "UNRESOLVED_CONTACT", "KILLED_OSC_95"]


def test_M2_also_moves_the_named_points_intervals_edges_and_reported_survival_edges(gates):
    """The gate's M2 line names the six rows. The survival edge is a threshold that every check reads, so M2 also moves
    B03 and I43.p5 to I43.p8 (points, and T24 for the probes), I17 with I02 and I13 (T17), the edges S_max(NO, 0.0225)
    and S_max(NO, 0.022) (T32 and T33) and the reported survival edges (T22). This control names each one (D82).
    T34_gap_claim fails at baseline with the same message, so it is not a kill."""
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M2")
    base, _ = rp.run_checks(gate28, gate29)
    assert _names(fails["rows"]) == ["R06", "R07", "R08", "R12", "R18", "R20"]
    assert _names(fails["points"]) == ["B03", "I43.p5", "I43.p6", "I43.p7", "I43.p8"]
    assert _names(fails["T17"]) == ["I02", "I13", "I17"]
    assert _names(fails["T24"]) == ["I43.p5", "I43.p6", "I43.p7", "I43.p8"]
    assert _names(fails["T32"] + fails["T33"]) == ["S_max(NO, 0.022)", "S_max(NO, 0.0225)"]
    assert _names(fails["T22"]) == ["IO survival_edge", "NO survival_edge"]
    assert fails["T34_gap_claim"] == base["T34_gap_claim"] != []


def test_M2_moves_I41_and_no_run_check_reads_its_label(gates):
    """I41 is UNRESOLVED_INTERVAL on the gate and SURVIVES_OSC_LCDM under M2, but no run_checks check reads its label:
    T17 covers I01 to I18, T24 the ten straddles, and T28 the joints and I38. Its label is pinned only by the T25 test
    under M15. This control records that gap and leaves T17, a verified check, as it is (D82)."""
    gate28, gate29 = gates
    th, th2 = rp.thresholds(gate29), _m2_thresholds(gate29)
    i41 = next(fx for fx in gate29["interval_fixtures"] if fx["id"] == "I41")
    assert rp.interval_outcome(i41, th)[0] == "UNRESOLVED_INTERVAL"
    assert rp.interval_outcome(i41, th2)[0] == "SURVIVES_OSC_LCDM"
    fails, _ = rp.run_checks(gate28, gate29, "M2")
    assert "I41" not in {item.split(":")[0] for items in fails.values() for item in items}


# ---------------------------------------------------------------- M3, the lightest-mass kill and contact predicates (D83)

def _m3_thresholds(gate):
    return {o: dict(t, lightest_kill=False, lightest_contact=False) for o, t in rp.thresholds(gate).items()}


def _moved_point_ids(gate, th_b, th_m):
    """The IDs of the rows, box fixtures and subregion probes whose label changes between two threshold maps."""
    moved = []
    for group in ("rows", "box_fixtures", "subregion_probes"):
        for fx in gate[group]:
            if rp.point_outcome(fx, th_b)[0] != rp.point_outcome(fx, th_m)[0]:
                moved.append(fx["id"])
    return sorted(moved)


def test_M3_moves_exactly_R11_and_R22_from_KILLED_OSC_95_to_CONVENTION_among_the_rows(gates):
    _, gate29 = gates
    th, th3 = rp.thresholds(gate29), _m3_thresholds(gate29)
    moved = [(r["id"], rp.point_outcome(r, th)[0], rp.point_outcome(r, th3)[0]) for r in gate29["rows"]
             if rp.point_outcome(r, th)[0] != rp.point_outcome(r, th3)[0]]
    assert moved == [("R11", "KILLED_OSC_95", "UNRESOLVED_CONVENTION"),
                     ("R22", "KILLED_OSC_95", "UNRESOLVED_CONVENTION")]


def test_M3_also_moves_B11_and_B12_and_no_interval_probe_edge_or_reported_value(gates):
    """The gate's M3 line names the rows R11 and R22. Both predicates are read by every label, so M3 also moves B11 (the
    contact predicate) and B12 (the kill predicate) in points. No interval, joint, subregion probe, edge or reported
    value moves, so T17, T24, T28, T32, T33 and T22 stay clean (D83)."""
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M3")
    assert _names(fails["rows"]) == ["R11", "R22"]
    assert _names(fails["points"]) == ["B11", "B12"]
    for check in ("T17", "T24", "T28", "T32", "T33", "T22"):
        assert fails[check] == [], check


def test_M3_splits_into_the_kill_predicate_and_the_contact_predicate_and_the_union_is_their_union(gates):
    """Each predicate alone, with one flag set: the kill predicate moves R11, R22 and B12, and the contact predicate moves
    B11 alone. The union moves exactly those two sets together (D83)."""
    _, gate29 = gates
    th = rp.thresholds(gate29)
    kill_only = {o: dict(t, lightest_kill=False) for o, t in th.items()}
    contact_only = {o: dict(t, lightest_contact=False) for o, t in th.items()}
    moved_kill = _moved_point_ids(gate29, th, kill_only)
    moved_contact = _moved_point_ids(gate29, th, contact_only)
    assert moved_kill == ["B12", "R11", "R22"]
    assert moved_contact == ["B11"]
    assert _moved_point_ids(gate29, th, _m3_thresholds(gate29)) == sorted(moved_kill + moved_contact)


# ---------------------------------------------------------------- M4, the degenerate 0.0642 eV bound as the kill sum (D84)

def _m4_thresholds(gate):
    bound = rp.dec_fraction("0.0642")
    return {o: dict(t, kill_sum=bound) for o, t in rp.thresholds(gate).items()}


def _moved_interval_ids(gate, th_b, th_m):
    """The IDs of the interval and joint fixtures whose label changes between two threshold maps."""
    moved = []
    for fx in gate["interval_fixtures"]:
        if fx.get("kind") == "joint":
            a, _ = rp.joint_outcome(fx, th=th_b)
            b, _ = rp.joint_outcome(fx, th=th_m)
        else:
            a, _ = rp.interval_outcome(fx, th_b)
            b, _ = rp.interval_outcome(fx, th_m)
        if a != b:
            moved.append(fx["id"])
    return sorted(moved)


def test_M4_moves_exactly_the_eleven_rows_the_gate_names_to_KILLED_OSC_95(gates):
    _, gate29 = gates
    th, th4 = rp.thresholds(gate29), _m4_thresholds(gate29)
    moved = [(r["id"], rp.point_outcome(r, th)[0], rp.point_outcome(r, th4)[0]) for r in gate29["rows"]
             if rp.point_outcome(r, th)[0] != rp.point_outcome(r, th4)[0]]
    assert moved == [("R04", "SURVIVES_OSC_LCDM", "KILLED_OSC_95"),
                     ("R05", "SURVIVES_OSC_LCDM", "KILLED_OSC_95"),
                     ("R06", "UNRESOLVED_CONTACT", "KILLED_OSC_95"),
                     ("R07", "UNRESOLVED_CONVENTION", "KILLED_OSC_95"),
                     ("R08", "UNRESOLVED_CONVENTION", "KILLED_OSC_95"),
                     ("R10", "SURVIVES_OSC_LCDM", "KILLED_OSC_95"),
                     ("R12", "UNRESOLVED_CONVENTION", "KILLED_OSC_95"),
                     ("R17", "SURVIVES_OSC_LCDM", "KILLED_OSC_95"),
                     ("R18", "UNRESOLVED_CONTACT", "KILLED_OSC_95"),
                     ("R19", "UNRESOLVED_CONTACT", "KILLED_OSC_95"),
                     ("R20", "UNRESOLVED_CONVENTION", "KILLED_OSC_95")]


def test_M4_sum_only_probes_at_the_bound_read_SURVIVES_SURVIVES_KILLED_for_NO_LCDM_and_the_other_cells_do_not_move(gates):
    _, gate29 = gates
    th, th4 = rp.thresholds(gate29), _m4_thresholds(gate29)
    bound = rp.dec_fraction("0.0642")
    eps = F(1, 10 ** 24)
    probes = (bound - eps, bound, bound + eps)
    assert [rp.label(s, "NO", None, th4, "LCDM") for s in probes] == [
        "SURVIVES_OSC_LCDM", "SURVIVES_OSC_LCDM", "KILLED_OSC_95"]
    # NO DE stays UNRESOLVED_DE (rule 4 returns before the kill check); IO fails the oscillation floor in both cosmologies.
    for ordering, cosmology, expected in (("NO", "DE", "UNRESOLVED_DE"), ("IO", "LCDM", "FAIL_OSC"),
                                          ("IO", "DE", "FAIL_OSC")):
        assert [rp.label(s, ordering, None, th, cosmology) for s in probes] == [expected] * 3
        assert [rp.label(s, ordering, None, th4, cosmology) for s in probes] == [expected] * 3


def test_M4_names_the_failing_fixtures_of_each_check_and_leaves_I31_and_I41_unread_by_every_check(gates):
    """The gate's M4 line names the eleven rows. The bound is the kill sum of both orderings, which every check reads, so
    M4 also moves 15 points, 8 T24 items, 5 T17 intervals, 3 + 3 edges and the two reported kill sums (D84). Two interval
    fixtures move too, I31 and I41, and no run_checks check reads their labels: both are on the open label list (D77, D82).
    This control names each one."""
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M4")
    th, th4 = rp.thresholds(gate29), _m4_thresholds(gate29)
    assert _names(fails["rows"]) == ["R04", "R05", "R06", "R07", "R08", "R10", "R12", "R17", "R18", "R19", "R20"]
    assert _names(fails["points"]) == ["B02", "B03", "B06", "B09", "B11", "B13", "B24",
                                       "I19.p3", "I19.p4", "I43.p3", "I43.p4", "I43.p5", "I43.p6", "I43.p7", "I43.p8"]
    assert _names(fails["T17"]) == ["I02", "I03", "I10", "I13", "I17"]
    assert _names(fails["T24"]) == ["I19.p3", "I19.p4", "I43.p3", "I43.p4", "I43.p5", "I43.p6", "I43.p7", "I43.p8"]
    assert _names(fails["T32"]) == ["IO central floor", "S_max(NO, 0.0225)", "S_min(NO, 0.0225)"]
    assert _names(fails["T33"]) == ["S_max(IO, 0.0225)", "S_max(NO, 0.022)", "S_min(IO, 0.0225)"]
    assert _names(fails["T22"]) == ["IO kill_sum", "NO kill_sum"]
    moved = _moved_interval_ids(gate29, th, th4)
    assert moved == ["I02", "I03", "I10", "I13", "I17", "I31", "I41"]
    assert [i for i in moved if i not in _names(fails["T17"])] == ["I31", "I41"]
    named = {item.split(":")[0] for items in fails.values() for item in items}
    assert "I31" not in named and "I41" not in named


# ---------------------------------------------------------------- M5, the central floors from the IC19 best fits (D85)

def _under_m5(fn):
    """Calls fn with the M5 switch on, and switches it off again."""
    rp.CENTRAL_IC19 = True
    try:
        return fn()
    finally:
        rp.CENTRAL_IC19 = False


def _floor(edge):
    """The central floor of an edge, sqrt(A) + sqrt(B), at 80 digits."""
    with localcontext() as ctx:
        ctx.prec = 80
        a, b = (Decimal(x.numerator) / Decimal(x.denominator) for x in (edge.A, edge.B))
        return a.sqrt() + b.sqrt()


def test_M5_moves_the_two_central_edges_and_no_box_edge():
    assert not rp.CENTRAL_IC19
    base = {o: rp.central_edge(o) for o in ("NO", "IO")}
    mut = {o: _under_m5(lambda o=o: rp.central_edge(o)) for o in ("NO", "IO")}
    assert (base["NO"].A, base["NO"].B) == (rp.A_BEST, rp.B_BEST)
    assert (base["IO"].A, base["IO"].B) == (rp.C_BEST, rp.C_BEST - rp.A_BEST)
    assert (mut["NO"].A, mut["NO"].B) == (rp.A_BEST, rp.B_IC19_BEST)
    assert (mut["IO"].A, mut["IO"].B) == (rp.C_IC19_BEST, rp.C_IC19_BEST - rp.A_BEST)
    for o in ("NO", "IO"):
        for corner in ("min", "max"):
            plain = rp.box_edge(o, corner, rp.ZERO)
            under = _under_m5(lambda o=o, corner=corner: rp.box_edge(o, corner, rp.ZERO))
            assert (plain.A, plain.B) == (under.A, under.B)
    assert not rp.CENTRAL_IC19


def test_M5_floors_move_by_the_amounts_the_preflight_reported():
    """#6841 and #6870 report +0.0002090203566 eV (NO) and +0.0005243059675 eV (IO) on the central floors (D85)."""
    base = {o: _floor(rp.central_edge(o)) for o in ("NO", "IO")}
    mut = {o: _floor(_under_m5(lambda o=o: rp.central_edge(o))) for o in ("NO", "IO")}
    assert abs((mut["NO"] - base["NO"]) - Decimal("0.0002090203566")) < Decimal("1e-13")
    assert abs((mut["IO"] - base["IO"]) - Decimal("0.0005243059675")) < Decimal("1e-13")


def test_M5_kills_by_the_seven_registered_checks_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M5")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert not rp.CENTRAL_IC19                    # the switch is off again after the run
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == ["T22", "T24", "T31_handoff", "T32", "T34", "points", "rule_b"]
    assert fails["rows"] == []                    # the row check stays clean under M5


def test_M5_names_the_fixtures_each_registered_check_reports(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M5")
    assert _names(fails["rule_b"]) == ["IO central floor", "NO central floor"]   # the references still quote IC24
    assert _names(fails["T32"]) == ["IO central floor", "NO central floor"]
    assert sorted(set(_names(fails["T22"]))) == ["IO floor_central", "NO floor_central"]
    assert _names(fails["T24"]) == ["I24", "I30"]        # both now MARGINAL_OSC, where the gate expects UNRESOLVED_INTERVAL
    assert _names(fails["points"]) == ["B20", "B24"]     # the only point flips
    t34 = fails["T34"]
    assert len(t34) == 2
    assert t34[0].startswith("footprint ['IO box3 floor', 'NO box3 floor', 'NO central floor', ")   # no IO central floor
    assert t34[1].startswith("crossing intervals ['I05', 'I11', 'I12', 'I14', 'I19', 'I21', 'I27', 'I43']")   # no I24, I30


def test_M5_reports_the_floor_brackets_outside_the_roster_and_the_gate_T1_is_not_in_the_lane(gates):
    """The gate's line for M5 says 'T1 fails'. The lane has no T1 (the gate's T1 recomputes 16 derived values, 6 strings and
    the box edges and roots from the v1 inputs). The floor brackets that T21 reads fail under M5, and T21 is reported but is
    not a kill (D85, open item)."""
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M5")
    assert len(fails["T21"]) == 4
    assert sorted(set(_names(fails["T21"]))) == ["IO floor_central", "NO floor_central"]
    assert "T21" not in rp.KILL_CHECKS
    assert "T1" not in fails


# ---------------------------------------------------------------- M6, the central floors without square roots (D86)

def _under_m6(fn):
    """Calls fn with the M6 switch on, and switches it off again."""
    rp.CENTRAL_LINEAR = True
    try:
        return fn()
    finally:
        rp.CENTRAL_LINEAR = False


def test_M6_switches_only_the_two_central_floors_and_no_box_edge():
    assert not rp.CENTRAL_LINEAR
    for o in ("NO", "IO"):
        assert not rp.linear_floor(rp.central_edge(o))
        assert _under_m6(lambda o=o: rp.linear_floor(rp.central_edge(o)))
        for corner in ("min", "max"):
            box = rp.box_edge(o, corner, rp.ZERO)
            assert not _under_m6(lambda box=box: rp.linear_floor(box))
            assert _under_m6(lambda box=box: rp.floor_enclosure(box)) == rp.enclosure(box.lightest, box.A, box.B)
    assert not rp.CENTRAL_LINEAR


def test_M6_central_floors_are_the_sums_without_square_roots_and_the_square_root_floors_are_unchanged():
    """#6841 and #6855: under M6 the central floors are A + B, NO 0.0025879 eV and IO 0.0048931 eV. Off the switch they
    are the square-root sums, NO 0.0587843 eV and IO 0.0989223 eV (D86)."""
    no, io = rp.central_edge("NO"), rp.central_edge("IO")
    assert (no.A, no.B) == (rp.A_BEST, rp.B_BEST)
    assert (io.A, io.B) == (rp.C_BEST, rp.C_BEST - rp.A_BEST)
    assert no.A + no.B == F("0.0025879") and io.A + io.B == F("0.0048931")
    assert abs(_floor(no) - Decimal("0.058784310047344650058868771197")) < Decimal("1e-30")
    assert abs(_floor(io) - Decimal("0.098922326646596544784353714532")) < Decimal("1e-30")
    for edge in (no, io):
        lo, hi = _under_m6(lambda edge=edge: rp.floor_enclosure(edge))
        assert lo < edge.A + edge.B <= hi and hi - lo == rp.GRID
        t = _under_m6(lambda edge=edge: rp.floor_truncation(edge, 60))
        assert t < edge.A + edge.B <= t + rp.SIXTY
        assert t == edge.A + edge.B - rp.SIXTY    # A + B is on the 60-place grid, so the strict truncation sits one place below


def test_M6_floor_sign_compares_exactly_with_the_sum_and_off_the_switch_with_the_square_root_sum():
    no = rp.central_edge("NO")
    v = no.A + no.B
    probes = (v - F(1, 10 ** 30), v, v + F(1, 10 ** 30))
    assert [_under_m6(lambda s=s: rp.floor_sign(s, no)) for s in probes] == [-1, 0, 1]
    assert _under_m6(lambda: rp.sign_diff(v, no)) == 0
    assert [rp.floor_sign(s, no) for s in probes] == [-1, -1, -1]   # the square-root sum is about 0.0588 eV


def test_M6_kills_by_the_six_registered_checks_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M6")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert not rp.CENTRAL_LINEAR                  # the switch is off again after the run
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == ["T22", "T24", "T32", "T34", "points", "rows"]
    assert fails["rule_b"] == [] and fails["T31"] == []   # the frozen radicands and their Rule E certificates are unchanged
    assert fails["T17"] == [] and fails["T28"] == []      # the box-floor prescreen and T28 are unchanged


def test_M6_names_the_fixtures_each_registered_check_reports(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M6")
    assert _names(fails["points"]) == ["B18", "B19", "B22", "B23", "B28", "B30"]   # MARGINAL_OSC to SURVIVES_OSC_LCDM
    assert _names(fails["rows"]) == ["R02", "R16", "R28", "R29"]                   # R28 and R29 are DE rows
    assert _names(fails["T24"]) == ["I24", "I30"]
    assert len(fails["T32"]) == 8                 # the two central references (F60 and labels) and the two box-floor labels
    assert sorted(set(_names(fails["T32"]))) == ["IO box3 floor", "IO central floor", "NO box3 floor", "NO central floor"]
    assert sorted(set(_names(fails["T22"]))) == ["IO floor_central", "NO floor_central"]
    t34 = fails["T34"]
    assert len(t34) == 2
    assert t34[0].startswith("footprint ['IO box3 floor', 'NO box3 floor', 'S_max(IO, 0.0225)', 'S_max(NO, 0.022)', ")
    assert t34[1].startswith("crossing intervals ['I05', 'I11', 'I12', 'I14', 'I19', 'I21', 'I27', 'I43']")   # no I24, I30


def test_M6_reports_the_floor_brackets_outside_the_roster_and_the_gate_T1_is_not_in_the_lane(gates):
    """The gate's line for M6 says 'T1 fails', and the lane has no T1 (D85, open item). T21 reads the four sum-only floors:
    under M6 the two central brackets fail and the two box brackets pass. T21 is reported but is not a kill (D86)."""
    gate28, gate29 = gates
    base, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M6")
    assert len(fails["T21"]) == 4
    assert sorted(set(_names(fails["T21"]))) == ["IO floor_central", "NO floor_central"]
    assert "T21" not in rp.KILL_CHECKS
    assert "T1" not in fails
    assert fails["T34_gap_claim"] == base["T34_gap_claim"]   # the printed gap claim is the same as the baseline's


# ---------------------------------------------------------------- M7, the Feldman-Cousins 0.053 eV flag at 0.0588 eV (D87)

def test_M7_moves_one_threshold_and_flips_exactly_R02_and_R28(gates):
    _, gate29 = gates
    assert rp.flag_thresholds(gate29)[rp.M7_FLAG] == F("0.053")
    fails, _ = rp.check_T14(gate29, {rp.M7_FLAG: F("0.0588")})
    assert sorted(item.split(":")[0] for item in fails) == ["R02 flag_fc_0p053", "R28 flag_fc_0p053"]
    with pytest.raises(KeyError):
        rp.check_T14(gate29, {"flag_fc_0p0588": F("0.0588")})    # an unknown flag name is refused, not added


def test_M7_kills_only_by_T14_and_leaves_the_gate_and_every_label_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M7")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == ["T14"]
    assert fails["rows"] == [] and fails["points"] == []   # no label reads a flag


def test_M7_strict_probes_at_the_moved_threshold_read_off_off_on():
    eps = F(1, 10 ** 24)
    probes = (F("0.0588") - eps, F("0.0588"), F("0.0588") + eps)
    assert [rp.strict_flags(s, {rp.M7_FLAG: F("0.0588")})[rp.M7_FLAG] for s in probes] == [False, False, True]


def test_T14_joins_the_roster_at_D87_and_no_other_registered_mutant_moves_a_flag(gates):
    """#6991 (calcite): on the D85 head T14 fails on none of the registered mutants, and an M7 injection trips only T14.
    D87 adds T14 to KILL_CHECKS, so the roster grows by one check and no other kill set changes. D124 registers M14, the
    non-strict 0.126 and 0.177 eV flags, which trips T14 by design, so the two mutants that move a flag are M7 and M14."""
    gate28, gate29 = gates
    assert "T14" in rp.KILL_CHECKS
    for name in rp.MUTANTS:
        fails, _ = rp.run_checks(gate28, gate29, name)
        assert (fails["T14"] == []) == (name not in ("M7", "M14")), name


# ---------------------------------------------------------------- the floor mode of a run, nested and copied calls (D88)

def _before_T24_once(monkeypatch, body):
    """Calls body() once, just before the first check_T24 of the next run. The check itself still runs and returns."""
    original = rp.check_T24
    done = []

    def hooked(*args, **kwargs):
        if not done:
            done.append(True)
            body()
        return original(*args, **kwargs)

    monkeypatch.setattr(rp, "check_T24", hooked)


def test_D88_a_nested_M5_run_inside_an_M6_run_leaves_both_kill_sets_as_in_serial_runs(gates, monkeypatch):
    gate28, gate29 = gates
    serial_m6, _ = rp.run_checks(gate28, gate29, "M6")
    serial_m5, _ = rp.run_checks(gate28, gate29, "M5")
    inner = {}
    _before_T24_once(monkeypatch, lambda: inner.update(rp.run_checks(gate28, gate29, "M5")[0]))
    outer, _ = rp.run_checks(gate28, gate29, "M6")
    assert inner == serial_m5
    assert outer == serial_m6                      # the inner run restores the outer M6 pair on return
    assert rp.floor_mode() == (False, False)       # outside any run the readers see the module pair


def test_D88_a_run_in_a_copied_context_inside_an_M5_run_leaves_both_kill_sets_as_in_serial_runs(gates, monkeypatch):
    gate28, gate29 = gates
    serial_m5, _ = rp.run_checks(gate28, gate29, "M5")
    serial_m6, _ = rp.run_checks(gate28, gate29, "M6")
    inner = {}
    # copy_context copies the running context, so the M6 run sets its pair in the copy and not in the outer M5 run
    _before_T24_once(monkeypatch,
                     lambda: inner.update(contextvars.copy_context().run(rp.run_checks, gate28, gate29, "M6")[0]))
    outer, _ = rp.run_checks(gate28, gate29, "M5")
    assert outer == serial_m5
    assert inner == serial_m6


def test_D88_an_exception_inside_a_run_restores_the_module_pair_and_the_baseline_is_unchanged(gates, monkeypatch):
    gate28, gate29 = gates
    baseline, _ = rp.run_checks(gate28, gate29)
    original = rp.check_T24

    def raises(*args, **kwargs):
        raise RuntimeError("injected at T24")

    monkeypatch.setattr(rp, "check_T24", raises)
    with pytest.raises(RuntimeError):
        rp.run_checks(gate28, gate29, "M6")
    monkeypatch.setattr(rp, "check_T24", original)
    assert rp._FLOOR_MODE.get() is None
    assert rp.floor_mode() == (False, False)
    again, _ = rp.run_checks(gate28, gate29)
    assert again == baseline


def test_D88_run_checks_does_not_write_the_module_pair(gates):
    gate28, gate29 = gates
    rp.run_checks(gate28, gate29, "M5")
    rp.run_checks(gate28, gate29, "M6")
    assert (rp.CENTRAL_IC19, rp.CENTRAL_LINEAR) == (False, False)


# ---------------------------------------------------------------- M8, the NO and IO labels swapped at the fixture dispatch (D89)

# The gate's M8 line (design_gate_v2_9.json, line 1471) names these 18 rows. R22 changes too: the replays (#6896, #6924,
# #7037) and this lane flip it, so the M8 record names 19 rows.
M8_GATE_ROWS = ["R02", "R03", "R04", "R06", "R07", "R08", "R09", "R10", "R11", "R12", "R14", "R15", "R16", "R18", "R19",
                "R20", "R28", "R29"]
M8_ROWS = sorted(M8_GATE_ROWS + ["R22"])


def test_M8_the_dispatch_is_the_identity_outside_a_run_and_the_other_ordering_inside_one():
    assert [rp.dispatch_ordering(o) for o in ("NO", "IO")] == ["NO", "IO"]
    token = rp._ORDERING_SWAP.set(True)
    try:
        assert [rp.dispatch_ordering(o) for o in ("NO", "IO")] == ["IO", "NO"]
        assert rp.dispatch_ordering("XX") == "XX"    # an ordering that is neither NO nor IO is left for step 1
    finally:
        rp._ORDERING_SWAP.reset(token)
    assert rp.dispatch_ordering("NO") == "NO"


def test_M8_gives_each_point_and_interval_fixture_the_label_of_the_other_ordering(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    other = rp.OTHER_ORDERING
    points = gate29["box_fixtures"] + gate29["rows"] + gate29["subregion_probes"]
    intervals = [fx for fx in gate29["interval_fixtures"] if fx["kind"] == "interval"]
    token = rp._ORDERING_SWAP.set(True)
    try:
        swapped_points = [rp.point_outcome(p, th)[0] for p in points]
        swapped_intervals = [rp.interval_outcome(fx, th)[0] for fx in intervals]
    finally:
        rp._ORDERING_SWAP.reset(token)
    direct_points, direct_intervals = [], []
    for p in points:
        lightest = None if p.get("lightest_eV") is None else rp.dec_fraction(p["lightest_eV"])
        try:
            direct_points.append(rp.label(rp.dec_fraction(p["sum_eV"]), other[p["ordering"]], lightest, th,
                                          p["cosmology"]))
        except ValueError:
            direct_points.append(rp.RAISE)
    for fx in intervals:
        lightest = None if fx.get("lightest_eV") is None else rp.dec_fraction(fx["lightest_eV"])
        sum_lo, sum_hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        try:
            direct_intervals.append(rp.classify_interval(other[fx["ordering"]], fx["cosmology"], sum_lo, sum_hi,
                                                         lightest, th))
        except ValueError:
            direct_intervals.append(rp.RAISE)
    assert swapped_points == direct_points
    assert swapped_intervals == direct_intervals


def test_M8_flips_the_counts_the_replays_measured_and_names_exactly_the_nineteen_rows(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M8")
    assert len(fails["points"]) == 25      # 17 box fixtures and 8 subregion probes (#6924, #6964, #7213)
    assert len(fails["rows"]) == 19
    assert len(fails["T17"]) == 12         # #6964, #7213
    assert len(fails["T24"]) == 18
    assert len(fails["T28"]) == 3
    assert sorted(item.split(":")[0] for item in fails["rows"]) == M8_ROWS
    assert set(M8_ROWS) - set(M8_GATE_ROWS) == {"R22"}   # the gate's M8 line omits R22 (#6896, #6924, #7007, #7037)


def test_M8_leaves_the_gate_the_box_edges_the_floors_and_T14_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M8")
    assert gate29 == before                 # the mutant writes nothing into the gate
    for name in ("constants", "rule_b", "T31", "T32", "T33", "T34", "T21", "T22", "T14"):
        assert fails[name] == [], name
    assert rp._ORDERING_SWAP.get() is False  # run_checks resets the swap on return


# ---------------------------------------------------------------- M9, the DE fixtures classified with the LCDM ceilings (D90)

# The gate's M9 line (design_gate_v2_9.json, line 1472) names these six rows, and the measured record is the same six.
M9_ROWS = ["R14", "R23", "R24", "R25", "R26", "R27"]
# The labels of the DE fixtures under M9: the box fixtures B14 and B15, and the rows R13 to R29 (DE rows only).
M9_DE_LABELS = {"B14": "FAIL_OSC", "B15": "UNRESOLVED_CONVENTION", "R13": "FAIL_OSC", "R14": "SURVIVES_OSC_LCDM",
                "R23": "KILLED_OSC_95", "R24": "KILLED_OSC_95", "R25": "KILLED_OSC_95", "R26": "KILLED_OSC_95",
                "R27": "KILLED_OSC_95", "R28": "MARGINAL_OSC", "R29": "MARGINAL_OSC"}


def test_M9_the_dispatch_is_the_identity_outside_a_run_and_LCDM_for_a_DE_fixture_inside_one():
    assert [rp.dispatch_cosmology(c) for c in ("LCDM", "DE")] == ["LCDM", "DE"]
    token = rp._DE_LCDM.set(True)
    try:
        assert [rp.dispatch_cosmology(c) for c in ("LCDM", "DE")] == ["LCDM", "LCDM"]
        assert rp.dispatch_cosmology("XX") == "XX"    # a cosmology that is neither LCDM nor DE is left for step 1
    finally:
        rp._DE_LCDM.reset(token)
    assert rp.dispatch_cosmology("DE") == "DE"


def test_M9_labels_each_DE_point_as_the_LCDM_path_does_and_leaves_each_LCDM_point_alone(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    points = gate29["box_fixtures"] + gate29["rows"] + gate29["subregion_probes"]
    token = rp._DE_LCDM.set(True)
    try:
        swapped = [rp.point_outcome(p, th)[0] for p in points]
    finally:
        rp._DE_LCDM.reset(token)
    baseline = [rp.point_outcome(p, th)[0] for p in points]
    direct = []
    for p in points:
        cosmology = "LCDM" if p["cosmology"] == "DE" else p["cosmology"]
        lightest = None if p.get("lightest_eV") is None else rp.dec_fraction(p["lightest_eV"])
        try:
            direct.append(rp.label(rp.dec_fraction(p["sum_eV"]), p["ordering"], lightest, th, cosmology))
        except ValueError:
            direct.append(rp.RAISE)
    assert swapped == direct
    assert {p["id"]: out for p, out in zip(points, swapped) if p["cosmology"] == "DE"} == M9_DE_LABELS
    for p, under, plain in zip(points, swapped, baseline):
        if p["cosmology"] == "LCDM":
            assert under == plain, p["id"]


def test_M9_flips_exactly_B15_and_the_six_rows_the_gate_names(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M9")
    assert fails["points"] == ["B15: label UNRESOLVED_CONVENTION, gate says UNRESOLVED_DE"]
    assert len(fails["rows"]) == 6
    assert _names(fails["rows"]) == M9_ROWS


def test_M9_leaves_the_gate_the_box_edges_the_floors_and_the_other_checks_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M9")
    assert gate29 == before                  # the mutant writes nothing into the gate
    for name in ("constants", "rule_b", "T31", "T32", "T33", "T34", "T28", "T17", "T24", "T21", "T22", "T14"):
        assert fails[name] == [], name
    assert rp._DE_LCDM.get() is False        # run_checks resets the switch on return


# ---------------------------------------------------------------- T6 as a check, and M10, a bool and a NaN accepted (D91)

def test_T6_the_battery_is_clean_on_the_gate_and_has_the_inputs_and_rules_the_gate_names(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert rp.check_T6(gate29, th) == []
    assert [name for name, *_ in rp.T6_INPUTS] == ["bool", "binary64", "NaN", "+inf", "-inf", "non-decimal string",
                                                  "negative"]
    assert len(rp.t6_battery(th)) == 7 * 6 + 6            # 7 inputs in 6 entry point slots, then 6 rules


def test_M10_the_guard_is_the_identity_outside_a_run_and_takes_a_bool_and_a_NaN_inside_one():
    with pytest.raises(TypeError):
        rp.checked_input("sum", True)
    with pytest.raises(ValueError, match="is not finite"):
        rp.checked_input("sum", Decimal("NaN"))
    token = rp._LAX_GUARDS.set(True)
    try:
        assert rp.checked_input("sum", True) == F(1)
        assert rp.checked_input("sum", Decimal("NaN")) == F(0)
        assert rp.checked_input("sum", "0.06") == F(6, 100)     # an ordinary decimal is unchanged
        with pytest.raises(ValueError, match="is not finite"):
            rp.checked_input("sum", Decimal("Infinity"))        # only a bool and a NaN are let through
        with pytest.raises(TypeError):
            rp.checked_input("sum", 0.06)
    finally:
        rp._LAX_GUARDS.reset(token)
    assert rp._LAX_GUARDS.get() is False


def test_M10_fails_exactly_the_bool_and_NaN_items_of_the_battery(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    token = rp._LAX_GUARDS.set(True)
    try:
        fails = rp.check_T6(gate29, th)
    finally:
        rp._LAX_GUARDS.reset(token)
    assert len(fails) == 12                                  # a bool and a NaN in each of the six entry point slots
    assert sorted(item.split(":")[0] for item in fails) == sorted(
        name for name, *_ in rp.t6_battery(th) if name.startswith(("bool as ", "NaN as ")))


def test_M10_kills_only_by_T6_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M10")
    assert gate29 == before                  # the mutant writes nothing into the gate
    assert fails["T6"] != []
    for name in rp.KILL_CHECKS:
        if name != "T6":
            assert fails[name] == [], name
    assert rp._LAX_GUARDS.get() is False     # run_checks resets the switch on return


# ---------------------------------------------------------------- M11, MARGINAL_OSC given survival credit (D92)

# The gate's M11 line names these four rows. Each is MARGINAL_OSC on the gate: R02 and R16 are LCDM, R28 and R29 DE.
M11_ROWS = ["R02", "R16", "R28", "R29"]
# The measured record (the counts of the preflight replay, #6923): the six box fixtures at the central floors, the two
# straddles that cross a central floor (I24 and I30), and the four edges at or below a floor that read MARGINAL_OSC.
M11_POINTS = ["B18", "B19", "B22", "B23", "B28", "B30"]
M11_STRADDLES = ["I24", "I30"]
M11_EDGES = ["IO box3 floor", "IO central floor", "NO box3 floor", "NO central floor"]


def test_M11_the_switch_is_the_identity_outside_a_run_and_gives_survival_credit_inside_one(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    below, above = F("0.058"), F("0.099")    # NO below its central floor; IO above its central floor
    assert rp.label(below, "NO", None, th) == "MARGINAL_OSC"
    plain_above = rp.label(above, "IO", None, th)
    token = rp._MARGINAL_CREDIT.set(True)
    try:
        assert rp.label(below, "NO", None, th) == "SURVIVES_OSC_LCDM"
        assert rp.label(below, "NO", None, th, cosmology="DE") == "UNRESOLVED_DE"
        assert rp.label(above, "IO", None, th) == plain_above    # a sum above the central floor is not changed
    finally:
        rp._MARGINAL_CREDIT.reset(token)
    assert rp.label(below, "NO", None, th) == "MARGINAL_OSC"


def test_M11_relabels_exactly_the_points_the_gate_expects_MARGINAL_OSC_and_no_other(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    points = gate29["box_fixtures"] + gate29["rows"] + gate29["subregion_probes"]
    plain = [rp.point_outcome(p, th)[0] for p in points]
    token = rp._MARGINAL_CREDIT.set(True)
    try:
        credited = [rp.point_outcome(p, th)[0] for p in points]
    finally:
        rp._MARGINAL_CREDIT.reset(token)
    changed = [p for p, a, b in zip(points, plain, credited) if a != b]
    assert [p["id"] for p in changed] == [p["id"] for p in points if p["expect"] == "MARGINAL_OSC"]
    assert sorted(p["id"] for p in changed if p["id"].startswith("B")) == M11_POINTS
    assert sorted(p["id"] for p in changed if p["id"].startswith("R")) == M11_ROWS
    for p, a, b in zip(points, plain, credited):
        if a != b:
            assert a == "MARGINAL_OSC", p["id"]
            assert b == ("UNRESOLVED_DE" if p["cosmology"] == "DE" else "SURVIVES_OSC_LCDM"), p["id"]


def test_M11_fails_exactly_the_points_rows_straddles_and_edges_the_gate_names(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M11")
    assert _names(fails["points"]) == M11_POINTS
    assert _names(fails["rows"]) == M11_ROWS
    assert _names(fails["T24"]) == M11_STRADDLES
    assert _names(fails["T32"]) == M11_EDGES


def test_M11_kills_by_the_four_checks_it_names_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M11")
    assert gate29 == before                  # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == ["T24", "T32", "points", "rows"]
    for name in ("constants", "rule_b", "T6", "T31", "T33", "T34", "T28", "T17", "T22", "T14"):
        assert fails[name] == [], name
    assert rp._MARGINAL_CREDIT.get() is False  # run_checks resets the switch on return


# ---------------------------------------------------------------- M12, the kill comparisons made non-strict (D93)

# The gate's M12 line names these two rows: R08 at a sum equal to the NO kill sum (0.105 eV), and R19 at a lightest mass
# equal to the IO kill lightest (0.024 eV). The lightest comparison also reaches the box fixtures B11 (NO, at the NO kill
# lightest 0.023 eV) and B13 (IO, at the IO kill lightest 0.024 eV), which sit on those kill lightests.
M12_ROWS = ["R08", "R19"]
M12_POINTS = ["B11", "B13"]


def test_M12_the_comparisons_are_strict_outside_a_run_and_non_strict_inside_one(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    at_kill_sum = F("0.105")                 # the NO kill sum, with no lightest mass
    inside_box = F("0.103")                  # NO at the kill lightest 0.023: inside the box, below the kill sum
    at_kill_lightest = F("0.023")            # the NO kill lightest mass
    assert rp.label(at_kill_sum, "NO", None, th) == "UNRESOLVED_CONVENTION"
    assert rp.label(inside_box, "NO", at_kill_lightest, th) == "UNRESOLVED_CONTACT"
    token = rp._NONSTRICT_KILL.set(True)
    try:
        assert rp.label(at_kill_sum, "NO", None, th) == "KILLED_OSC_95"
        assert rp.label(inside_box, "NO", at_kill_lightest, th) == "KILLED_OSC_95"
        assert rp.label(F("0.09"), "NO", None, th) == "SURVIVES_OSC_LCDM"    # strictly inside both edges: unchanged
    finally:
        rp._NONSTRICT_KILL.reset(token)
    assert rp.label(at_kill_sum, "NO", None, th) == "UNRESOLVED_CONVENTION"


def test_M12_relabels_exactly_the_two_points_and_two_rows_the_gate_names(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    points = gate29["box_fixtures"] + gate29["rows"] + gate29["subregion_probes"]
    plain = [rp.point_outcome(p, th)[0] for p in points]
    token = rp._NONSTRICT_KILL.set(True)
    try:
        killed = [rp.point_outcome(p, th)[0] for p in points]
    finally:
        rp._NONSTRICT_KILL.reset(token)
    changed = [p for p, a, b in zip(points, plain, killed) if a != b]
    assert sorted(p["id"] for p in changed if p["id"].startswith("B")) == M12_POINTS
    assert sorted(p["id"] for p in changed if p["id"].startswith("R")) == M12_ROWS
    for p, a, b in zip(points, plain, killed):
        if a != b:
            assert a == p["expect"] and b == "KILLED_OSC_95", p["id"]


def test_M12_fails_exactly_the_two_points_and_two_rows_the_gate_names(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M12")
    assert _names(fails["points"]) == M12_POINTS
    assert _names(fails["rows"]) == M12_ROWS


def test_M12_kills_by_the_two_checks_it_names_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M12")
    assert gate29 == before                  # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == ["points", "rows"]
    for name in ("constants", "rule_b", "T6", "T31", "T32", "T33", "T34", "T28", "T17", "T24", "T22", "T14"):
        assert fails[name] == [], name
    assert rp._NONSTRICT_KILL.get() is False  # run_checks resets the switch on return


# ---------------------------------------------------------------- M15, the v2.1 contact rule restored in full (D94)

# The T25 flip set (D75), read as points. The rows R06, R18 and R19 and the box fixtures B11 and B13 are the rows and box
# fixtures that M15 moves. The subregion probe I43.p5 moves too; the points check and T24 both read it. No interval moves.
M15_ROWS = ["R06", "R18", "R19"]
M15_POINTS = ["B11", "B13", "I43.p5"]
M15_PROBES = ["I43.p5"]


def test_M15_the_switch_is_off_outside_a_run_and_restores_the_v21_contact_rule_inside_one(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    on_survival_edge = F(101, 1000)                                    # the NO survival edge, sum only
    s19, x19 = th["IO"]["survival"], th["IO"]["kill_lightest"]         # R19: on both contact edges (T25)
    assert rp.label(on_survival_edge, "NO", None, th) == "UNRESOLVED_CONTACT"
    assert rp.label(s19, "IO", x19, th) == "UNRESOLVED_CONTACT"
    token = rp._V21_CONTACT.set(True)
    try:
        assert rp.label(on_survival_edge, "NO", None, th) == "SURVIVES_OSC_LCDM"
        assert rp.label(s19, "IO", x19, th) == "SURVIVES_OSC_LCDM"
        assert rp.label(F("0.103"), "NO", None, th) == "UNRESOLVED_CONVENTION"    # above the survival edge: unchanged
        assert rp.label(F("0.09"), "NO", None, th) == "SURVIVES_OSC_LCDM"         # strictly inside: unchanged
    finally:
        rp._V21_CONTACT.reset(token)
    assert rp.label(on_survival_edge, "NO", None, th) == "UNRESOLVED_CONTACT"


def test_M15_relabels_exactly_the_flip_set_points_and_matches_the_v21_parameter_on_every_point(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    points = gate29["box_fixtures"] + gate29["rows"] + gate29["subregion_probes"]
    intervals = gate29["interval_fixtures"]
    plain = [rp.point_outcome(p, th)[0] for p in points]
    plain_intervals = [rp.fixture_outcome(fx, th)[0] for fx in intervals]
    token = rp._V21_CONTACT.set(True)
    try:
        switched = [rp.point_outcome(p, th)[0] for p in points]
        switched_intervals = [rp.fixture_outcome(fx, th)[0] for fx in intervals]
    finally:
        rp._V21_CONTACT.reset(token)
    changed = [p["id"] for p, a, b in zip(points, plain, switched) if a != b]
    assert sorted(changed) == sorted(M15_ROWS + M15_POINTS)
    for p, a, b in zip(points, plain, switched):
        if a != b:
            assert a == p["expect"], p["id"]    # each changed point starts from the gate's own label
    assert switched == [rp.point_outcome(p, th, contact="v21")[0] for p in points]
    assert switched_intervals == [rp.fixture_outcome(fx, th, contact="v21")[0] for fx in intervals]
    assert switched_intervals == plain_intervals    # the T25 interval flip set is empty


def test_M15_fails_exactly_the_rows_and_points_the_flip_set_names_and_T24_the_probe(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M15")
    assert _names(fails["rows"]) == M15_ROWS
    assert _names(fails["points"]) == M15_POINTS
    assert _names(fails["T24"]) == M15_PROBES


def test_M15_kills_by_T24_points_and_rows_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M15")
    assert gate29 == before                  # the mutant writes nothing into the gate
    kills = ["T24", "T31_partition", "points", "rows"]
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == kills
    for name in rp.KILL_CHECKS:
        if name not in kills:
            assert fails[name] == [], name
    assert rp._V21_CONTACT.get() is False    # run_checks resets the switch on return


# ---------------------------------------------------------------- T16, the numerics, as a check (D95)

def test_T16_the_numerics_check_passes_on_the_gate(gates):
    _, gate29 = gates
    assert rp.check_T16(gate29, rp.thresholds(gate29)) == []


# ---------------------------------------------------------------- M16, the binary64 number inputs accepted (D95)

# The gate's M16 line names T6 and T16. Under M16 a finite binary64 number is accepted as its binary64 value instead of
# rejected. The binary64 value of 0.1 + 0.001 is the binary64 value of 0.101, which lies above the decimal 0.101, so under
# M16 it reads UNRESOLVED_CONVENTION where the decimal string reads UNRESOLVED_CONTACT.
M16_KILLS = ["T16", "T6"]


def test_M16_the_switch_is_off_outside_a_run_and_accepts_a_finite_binary64_number_inside_one(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    binary_sum = 0.1 + 0.001
    with pytest.raises(TypeError):
        rp.label(binary_sum, "NO", None, th)
    token = rp._BINARY64_INPUTS.set(True)
    try:
        assert rp.label(binary_sum, "NO", None, th) == "UNRESOLVED_CONVENTION"
        assert rp.label(F(101, 1000), "NO", None, th) == "UNRESOLVED_CONTACT"    # the decimal reading is unchanged
        with pytest.raises(ValueError, match="3x guard"):
            rp.label(F(6, 100), "NO", 0.0225, th)     # the accepted binary64 lightest mass trips the 3x guard
        with pytest.raises(TypeError):
            rp.label(math.nan, "NO", None, th)        # a non-finite binary64 number is still rejected
    finally:
        rp._BINARY64_INPUTS.reset(token)
    with pytest.raises(TypeError):
        rp.label(binary_sum, "NO", None, th)


def test_M16_fails_the_six_T6_battery_entries_and_the_two_T16_numerics_and_no_other_check(gates):
    gate28, gate29 = gates
    fails, _ = rp.run_checks(gate28, gate29, "M16")
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M16_KILLS
    assert len(fails["T6"]) == 6     # the six slots of the binary64 entry of T6_INPUTS
    assert len(fails["T16"]) == 2    # the binary64 sum and the binary64 lightest mass


def test_M16_kills_by_T16_and_T6_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M16")
    assert gate29 == before                       # the mutant writes nothing into the gate
    for name in rp.KILL_CHECKS:
        if name not in M16_KILLS:
            assert fails[name] == [], name
    assert rp._BINARY64_INPUTS.get() is False     # run_checks resets the switch on return


# ---------------------------------------------------------------- M17, the corner reading of a joint (D98)

# The gate's M17 line reads each raw corner of an unequal-bounds joint with the box rule removed, and takes the consensus of
# the feasible corners after the joint's own guard (calcite #8116, which revises #8092 and supersedes the D97 scope). The
# five joints below change under M17, the live kill set is T17 and T28 at D98, and T23 joins at D101 with I37; the point rule is unchanged: the point-box
# change is M19's, and the 19-flip replay is the composition of the two. The gate's freeze list (B01, B04, B05, B07, B08,
# B10, B14, I06, I08, I16) is provenance only. The malformed joints still raise, and a corner below 3 x its lightest mass
# is skipped.
M17_KILLS = ["T17", "T23", "T28"]
M17_JOINT_FLIPS = ["I06", "I08", "I16", "I37", "I42"]


def _all_outcomes(gate, th):
    """The label of every fixture as the checks read it: the point rule for the box, row and probe fixtures, and the
    joint or interval rule for the interval fixtures."""
    out = {}
    for group in ("box_fixtures", "rows", "subregion_probes"):
        for p in gate[group]:
            out[p["id"]] = rp.point_outcome(p, th)[0]
    for fx in gate["interval_fixtures"]:
        if fx.get("kind") == "joint":
            out[fx["id"]] = rp.joint_outcome(fx, th=th)[0]
        else:
            out[fx["id"]] = rp.interval_outcome(fx, th)[0]
    return out


def _m17_on():
    return rp._CORNER_CONSENSUS.set(True)


def _m17_off(token):
    rp._CORNER_CONSENSUS.reset(token)


def test_M17_the_switch_is_off_outside_a_run_and_inside_one_only_the_joint_corners_are_box_free(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fx = next(f for f in gate29["interval_fixtures"] if f["id"] == "I06")
    assert rp._CORNER_CONSENSUS.get() is False
    assert rp.label(F(6, 100), "NO", F(2, 100), th) == "FAIL_OSC"      # the box check, outside a run
    assert rp.joint_outcome(fx, th=th)[0] == "FAIL_OSC"                 # the hull check, outside a run
    token = _m17_on()
    try:
        assert rp.label(F(6, 100), "NO", F(2, 100), th) == "FAIL_OSC"   # the point rule keeps its box check under M17
        assert rp.label(F(6, 100), "NO", F(2, 100), th, box=False) == "SURVIVES_OSC_LCDM"   # a corner read is box-free
        assert rp.joint_outcome(fx, th=th)[0] == "SURVIVES_OSC_LCDM"    # the corners, inside a run
        with pytest.raises(ValueError, match="3x guard"):
            rp.label(F(6, 100), "NO", F(3, 100), th, box=False)         # the 3x guard is kept on a corner read
    finally:
        _m17_off(token)
    assert rp._CORNER_CONSENSUS.get() is False


def test_M17_moves_I06_I08_I16_I37_and_I42_keeps_the_M34_raise_and_the_malformed_joints_still_raise(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {f["id"]: f for f in gate29["interval_fixtures"]}
    token = _m17_on()
    try:
        got = {i: rp.joint_outcome(fixtures[i], th=th)[0] for i in M17_JOINT_FLIPS}
        assert got == {"I06": "SURVIVES_OSC_LCDM", "I08": "SURVIVES_OSC_LCDM", "I16": "UNRESOLVED_CONVENTION",
                       "I37": "UNRESOLVED_INTERVAL", "I42": "SURVIVES_OSC_LCDM"}
        # the M34 control reads I42 with the high guard, which still raises; T28 names I42 only
        assert rp.joint_outcome(fixtures["I42"], guard_bound="hi", th=th) == (
            "RAISE_ValueError", "3x guard on lightest_hi")
        assert rp.joint_outcome(fixtures["I35"], th=th)[0] == "FAIL_OSC"   # equal bounds: the interval rule, unchanged
        for i, reason in (("I18", "3x guard on lightest_lo"), ("I34", "3x guard on lightest_lo"),
                          ("I39", "lightest_lo above lightest_hi"), ("I40", "missing lightest bound")):
            assert rp.joint_outcome(fixtures[i], th=th) == ("RAISE_ValueError", reason), i
    finally:
        _m17_off(token)


def test_M17_changes_exactly_the_five_joint_labels_and_no_point_or_interval(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m17_on()
    try:
        m17 = _all_outcomes(gate29, th)
    finally:
        _m17_off(token)
    assert sorted(i for i in base if base[i] != m17[i]) == sorted(M17_JOINT_FLIPS)


def test_M17_the_off_gate_controls_survive_when_the_invalid_corner_is_skipped(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    controls = [
        {"ordering": "NO", "cosmology": "LCDM", "sum_lo_eV": "0.067", "sum_hi_eV": "0.069",
         "lightest_lo_eV": "0.022", "lightest_hi_eV": "0.025"},
        {"ordering": "NO", "cosmology": "LCDM", "sum_lo_eV": "0.067", "sum_hi_eV": "0.072",
         "lightest_lo_eV": "0.022", "lightest_hi_eV": "0.025"},
    ]
    token = _m17_on()
    try:
        assert [rp.joint_outcome(fx, th=th)[0] for fx in controls] == ["SURVIVES_OSC_LCDM", "SURVIVES_OSC_LCDM"]
    finally:
        _m17_off(token)


def test_M17_fails_T17_T23_and_T28_only_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M17")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M17_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M17_KILLS:
            assert fails[name] == [], name
    assert len(fails["T17"]) == 3                 # I06, I08 and I16 among I01 to I18
    assert len(fails["T28"]) == 5                 # the five joints
    assert len(fails["T23"]) == 1                 # I37, the joint that moves
    assert rp._CORNER_CONSENSUS.get() is False    # run_checks resets the switch


# ---------------------------------------------------------------- M19, the point rule without the box check (D99)

# The gate's M19 line is the point rule without the box check, with the floor kept; its freeze list (B01, B04, B05, B07, B08,
# B10, B14) is provenance only. calcite #8263 fixes the scope as the global point-label reading: label skips the lightest-mass
# box step for every call in the M19 run, the boundary-reference callers included, and the 3x guard, the sum-only floor, the
# input guards and the joint and interval rules are unchanged. The measured change set is the 14 point and probe labels
# below, with kills points 14, T24 6, T32 2 and T33 3, and T17, T28 and the rows clean. M19 is independent of M17 (D98).
# D101 (calcite #8499) adds T23 1: B26, the box fixture whose label moves to SURVIVES_OSC_LCDM.
M19_KILLS = ["T23", "T24", "T31_partition", "T32", "T33", "points"]
M19_FLIPS = ["B01", "B04", "B05", "B07", "B08", "B10", "B14", "B26", "I19.p1", "I19.p2",
             "I43.p1", "I43.p2", "I43.p9", "I43.p10"]
M19_FREEZE_FLIPS = ["B01", "B04", "B05", "B07", "B08", "B10", "B14"]


def _m19_on():
    return rp._POINT_BOXFREE.set(True)


def _m19_off(token):
    rp._POINT_BOXFREE.reset(token)


def test_M19_the_switch_is_off_outside_a_run_and_inside_one_the_box_step_goes_and_the_floor_and_guards_stay(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert rp._POINT_BOXFREE.get() is False
    assert rp.label(F(6, 100), "NO", F(2, 100), th) == "FAIL_OSC"                # the box step, outside a run
    token = _m19_on()
    try:
        assert rp.label(F(6, 100), "NO", F(2, 100), th) == "SURVIVES_OSC_LCDM"   # the box step is off for every call
        assert rp.label(F(1, 100), "NO", None, th) == "FAIL_OSC"                  # the sum-only floor is kept
        with pytest.raises(ValueError, match="3x guard"):
            rp.label(F(6, 100), "NO", F(3, 100), th)                              # the 3x guard is kept
        with pytest.raises(ValueError, match="ordering must be one of"):
            rp.label(F(6, 100), "XX", None, th)                                   # the input guards are kept
    finally:
        _m19_off(token)
    assert rp._POINT_BOXFREE.get() is False


def test_M19_changes_exactly_the_14_point_and_probe_labels_and_no_joint_or_interval(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m19_on()
    try:
        m19 = _all_outcomes(gate29, th)
    finally:
        _m19_off(token)
    assert sorted(i for i in base if base[i] != m19[i]) == sorted(M19_FLIPS)


def test_M19_the_seven_freeze_fixtures_are_among_the_fourteen_flips():
    assert set(M19_FREEZE_FLIPS) <= set(M19_FLIPS)     # the gate's freeze list is provenance; the measured set is wider


def test_M19_fails_points_T23_T24_T32_and_T33_only_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M19")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M19_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M19_KILLS:
            assert fails[name] == [], name
    assert len(fails["points"]) == 14
    assert len(fails["T24"]) == 6
    assert len(fails["T32"]) == 2
    assert len(fails["T33"]) == 3
    assert len(fails["T23"]) == 1                 # B26, the box fixture that moves
    assert rp._POINT_BOXFREE.get() is False       # run_checks resets the switch


# ---------------------------------------------------------------- M20, the box and floor comparisons in binary64 (D106)

# The gate's M20 line is the box-edge and floor comparisons in binary64; its freeze list (B01, B04, B05) is provenance only.
# calcite #8947 fixes the scope: the classifier's box-edge and decision-floor comparisons (S_min(0), the central floors, the
# fixed-lightest edges and the joint hull edges) read the sum and the edge in binary64, while the 3x guard, the input checks,
# the cosmology thresholds and the reported values stay exact. The pinned convention (calcite #9062) casts the exact Edge
# inputs and the sum to binary64 and evaluates x + sqrt(A) + sqrt(B) left to right. calcite #9082 rules the registration:
# the kill set is T24, T31_partition, T32, T33 and points, and the 21 live flips below are pinned, with the freeze list kept
# as provenance. The four interval flips that no check reads (I20, I23, I28, I29) are the D77 coverage gap, recorded
# separately (calcite #9126); no label check is added here.
M20_KILLS = ["T24", "T31_partition", "T32", "T33", "points"]
M20_POINT_FLIPS = ["B01", "B04", "B05", "B17", "B19", "B22", "B23", "B27", "B28", "B30", "I19.p2", "I43.p2", "I43.p9"]
M20_INTERVAL_FLIPS = ["I20", "I21", "I23", "I24", "I27", "I28", "I29", "I30"]
M20_FLIPS = sorted(M20_POINT_FLIPS + M20_INTERVAL_FLIPS)
M20_FREEZE_FLIPS = ["B01", "B04", "B05"]
M20_UNREAD = {"I20": ("FAIL_OSC", "MARGINAL_OSC"), "I23": ("MARGINAL_OSC", "SURVIVES_OSC_LCDM"),
              "I28": ("MARGINAL_OSC", "FAIL_OSC"), "I29": ("MARGINAL_OSC", "SURVIVES_OSC_LCDM")}


def _m20_on():
    return rp._BINARY64_COMPARE.set(True)


def _m20_off(token):
    rp._BINARY64_COMPARE.reset(token)


def test_M20_the_switch_is_off_outside_a_run_and_inside_one_the_input_checks_and_the_3x_guard_stay_exact(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert rp._BINARY64_COMPARE.get() is False
    token = _m20_on()
    try:
        with pytest.raises(ValueError, match="3x guard"):
            rp.label(F(6, 100), "NO", F(3, 100), th)                    # the 3x guard is exact under M20
        with pytest.raises(TypeError):
            rp.label(0.06, "NO", None, th)                              # a binary64 sum is still rejected
        with pytest.raises(ValueError, match="ordering must be one of"):
            rp.label(F(6, 100), "XX", None, th)                         # the input guards are kept
    finally:
        _m20_off(token)
    assert rp._BINARY64_COMPARE.get() is False


def test_M20_the_3x_guard_is_exact_one_step_below_three_lightest_raises_and_equality_passes(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    just_below = F(6, 100) - F(1, 10 ** 30)
    assert float(just_below) == float(F(6, 100))                        # a binary64 comparison could not tell them apart
    with pytest.raises(ValueError, match="3x guard"):
        rp.label(just_below, "NO", F(2, 100), th)                       # outside a run
    token = _m20_on()
    try:
        with pytest.raises(ValueError, match="3x guard"):
            rp.label(just_below, "NO", F(2, 100), th)                   # under M20 the guard stays exact
        rp.label(F(6, 100), "NO", F(2, 100), th)                        # equality passes
    finally:
        _m20_off(token)
    assert rp._BINARY64_COMPARE.get() is False


def test_M20_the_binary64_edge_is_the_pinned_float_formula_on_every_candidate_edge_and_both_central_floors(gates):
    _, gate29 = gates
    edges = list(rp.candidate_edges(gate29)) + [rp.central_edge("NO"), rp.central_edge("IO")]
    assert len(edges) == 32
    for e in edges:
        assert rp.edge_binary64(e) == float(e.lightest) + math.sqrt(float(e.A)) + math.sqrt(float(e.B)), e.name


def test_M20_changes_exactly_the_21_pinned_labels_and_no_joint(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m20_on()
    try:
        m20 = _all_outcomes(gate29, th)
    finally:
        _m20_off(token)
    flips = sorted(i for i in base if base[i] != m20[i])
    assert flips == M20_FLIPS
    joints = {fx["id"] for fx in gate29["interval_fixtures"] if fx.get("kind") == "joint"}
    assert not joints & set(flips)                                      # none of the twelve joints moves
    assert set(M20_FREEZE_FLIPS) <= set(M20_FLIPS)                     # the gate's freeze list is provenance; the measured set is wider


def test_M20_the_four_unread_interval_labels_move_as_measured_and_are_recorded_separately(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m20_on()
    try:
        m20 = _all_outcomes(gate29, th)
    finally:
        _m20_off(token)
    for iid, labels in M20_UNREAD.items():
        assert (base[iid], m20[iid]) == labels, iid                     # the D77 coverage gap: no check reads these labels
    assert set(M20_UNREAD) <= set(M20_INTERVAL_FLIPS)


def test_M20_fails_points_T24_T31_partition_T32_and_T33_only_and_leaves_the_gates_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before28, before29 = copy.deepcopy(gate28), copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M20")
    assert gate28 == before28 and gate29 == before29                   # the mutant writes nothing into either gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M20_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M20_KILLS:
            assert fails[name] == [], name
    assert len(fails["points"]) == 13
    assert len(fails["T24"]) == 7
    assert len(fails["T32"]) == 6
    assert len(fails["T31_partition"]) == 5
    assert len(fails["T33"]) == 3
    assert rp._BINARY64_COMPARE.get() is False                          # run_checks resets the switch


# ---------------------------------------------------------------- M21, point rule 2 raises ValueError (D107)

# calcite #9098 scopes the mutation: a ValueError in point rule 2 only, which the v2.9 gate defines to include the fixed-mass box
# rejection and the sum-only rejection below floor_box3. The point guard, the central-floor disposition and the interval and joint
# rejection branches are not touched. The static inventory predicted 12 box points, 6 subregion probes and 3 rows moving from
# FAIL_OSC to RAISE_ValueError; the measured run moves exactly those 21 labels. The outside neighbour of seven of the nine
# references then raises inside check_edges, and T32 and T33 record the exception as their failure. The measured kill set is
# T23, T24, T31_partition, T32, T33, points and rows: T23 reads B26, T24 reads the six probes, and T31_partition reads the probes
# and the outside neighbours of its edges, so each fails through the same moved labels.
M21_BOX_FLIPS = ["B01", "B04", "B05", "B07", "B08", "B10", "B14", "B17", "B21", "B26", "B27", "B29"]
M21_PROBE_FLIPS = ["I19.p1", "I19.p2", "I43.p1", "I43.p2", "I43.p9", "I43.p10"]
M21_ROW_FLIPS = ["R01", "R13", "R15"]
M21_KILLS = ["T23", "T24", "T31_partition", "T32", "T33", "points", "rows"]
M21_EDGE_RAISES = {"S_min(NO, 0.0225)": "sum outside the fixed-mass box", "S_max(NO, 0.0225)": "sum outside the fixed-mass box",
                   "NO box3 floor": "sum below floor_box3", "IO box3 floor": "sum below floor_box3",
                   "S_min(IO, 0.0225)": "sum outside the fixed-mass box", "S_max(NO, 0.022)": "sum outside the fixed-mass box",
                   "S_max(IO, 0.0225)": "sum outside the fixed-mass box"}
M21_T32_RAISES = ["IO box3 floor", "NO box3 floor", "S_max(NO, 0.0225)", "S_min(NO, 0.0225)"]
M21_T33_RAISES = ["S_max(IO, 0.0225)", "S_max(NO, 0.022)", "S_min(IO, 0.0225)"]


def _m21_on():
    return rp._POINT_RULE2_RAISE.set(True)


def _m21_off(token):
    rp._POINT_RULE2_RAISE.reset(token)


def test_M21_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert rp._POINT_RULE2_RAISE.get() is False
    assert rp.label(F(1, 10 ** 6), "NO", None, th) == "FAIL_OSC"        # below floor_box3, outside a run
    assert rp.label(F(6, 100), "NO", F(2, 100), th) == "FAIL_OSC"       # below the fixed-mass box, outside a run
    token = _m21_on()
    try:
        with pytest.raises(ValueError, match="M21 point rule 2 raises: sum below floor_box3"):
            rp.label(F(1, 10 ** 6), "NO", None, th)
        with pytest.raises(ValueError, match="M21 point rule 2 raises: sum outside the fixed-mass box"):
            rp.label(F(6, 100), "NO", F(2, 100), th)
    finally:
        _m21_off(token)
    assert rp._POINT_RULE2_RAISE.get() is False


def test_M21_the_3x_guard_the_input_checks_and_the_central_floor_disposition_are_unchanged(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    centres = [(o, rp.central_edge(o)) for o in ("NO", "IO")]
    base = {(o, cc): rp.label(e, o, None, th, central_closed=cc) for o, e in centres for cc in (False, True)}
    token = _m21_on()
    try:
        with pytest.raises(ValueError, match="3x guard"):
            rp.label(F(6, 100) - F(1, 10 ** 30), "NO", F(2, 100), th)  # the guard is not rule 2
        with pytest.raises(ValueError, match="ordering must be one of"):
            rp.label(F(6, 100), "XX", None, th)                         # the input checks are not rule 2
        under = {(o, cc): rp.label(e, o, None, th, central_closed=cc) for o, e in centres for cc in (False, True)}
    finally:
        _m21_off(token)
    assert under == base


def test_M21_changes_exactly_the_21_predicted_labels_and_no_interval_or_joint(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m21_on()
    try:
        m21 = _all_outcomes(gate29, th)
    finally:
        _m21_off(token)
    flips = sorted(i for i in base if base[i] != m21[i])
    assert flips == sorted(M21_BOX_FLIPS + M21_PROBE_FLIPS + M21_ROW_FLIPS)
    assert {base[i] for i in flips} == {"FAIL_OSC"}                    # every flip is FAIL_OSC to RAISE_ValueError
    assert {m21[i] for i in flips} == {rp.RAISE}


def test_M21_B25_keeps_the_3x_guard_exception_and_B26_is_the_rule_2_raise_that_T23_reads(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fx25 = next(p for p in gate29["box_fixtures"] if p["id"] == "B25")   # sum - 3 x lightest = -3e-30: the guard raises first
    fx26 = next(p for p in gate29["box_fixtures"] if p["id"] == "B26")   # sum = 3 x lightest exactly: the guard passes
    base25, base26 = rp.point_outcome(fx25, th), rp.point_outcome(fx26, th)
    token = _m21_on()
    try:
        m25, m26 = rp.point_outcome(fx25, th), rp.point_outcome(fx26, th)
    finally:
        _m21_off(token)
    assert base25 == m25 == (rp.RAISE, "3x guard: sum below 3 x lightest")  # the guard precedes rule 2, so M21 leaves it
    assert base26 == ("FAIL_OSC", None)
    assert m26 == (rp.RAISE, "M21 point rule 2 raises: sum outside the fixed-mass box")


def test_M21_the_seven_outside_neighbours_raise_and_T32_and_T33_record_the_message(gates):
    gate28, gate29 = gates
    fails, rec = rp.run_checks(gate28, gate29, "M21")
    raised = {r["id"]: r["outside_label"] for r in rec["edges"] if r["outside_label"].startswith(rp.RAISE)}
    assert sorted(raised) == sorted(M21_EDGE_RAISES)
    for rid, reason in M21_EDGE_RAISES.items():
        assert raised[rid] == "%s (M21 point rule 2 raises: %s)" % (rp.RAISE, reason), rid
    assert sorted(line.split(":", 1)[0] for line in fails["T32"]) == M21_T32_RAISES
    assert sorted(line.split(":", 1)[0] for line in fails["T33"]) == M21_T33_RAISES
    assert all(": outside neighbour %s (" % rp.RAISE in line for line in fails["T32"] + fails["T33"])


def test_M21_check_edges_records_only_the_M21_exception_and_lets_any_other_ValueError_propagate(gates, monkeypatch):
    gate28, gate29 = gates
    refs = list(gate29["boundary_references"])[:1]
    th = rp.thresholds(gate29)
    real = rp.label
    calls = []

    def label_with_an_unrelated_outside_failure(s, ordering, lightest, th_, *args, **kwargs):
        calls.append(s)
        if len(calls) == 3:                                             # the outside neighbour, third label call of check_edges
            raise ValueError("unrelated outside failure")
        return real(s, ordering, lightest, th_, *args, **kwargs)

    monkeypatch.setattr(rp, "label", label_with_an_unrelated_outside_failure)
    token = _m21_on()
    try:
        with pytest.raises(ValueError, match="unrelated outside failure"):
            rp.check_edges(gate28, gate29, refs, th, {})
    finally:
        _m21_off(token)
    assert len(calls) == 3


def test_M21_fails_T23_T24_T31_partition_T32_T33_points_and_rows_only_and_leaves_the_gates_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before28, before29 = copy.deepcopy(gate28), copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M21")
    assert gate28 == before28 and gate29 == before29                   # the mutant writes nothing into either gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M21_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M21_KILLS:
            assert fails[name] == [], name
    assert len(fails["points"]) == 18                                  # 12 box points and 6 probes
    assert len(fails["rows"]) == 3
    assert len(fails["T24"]) == 6
    assert len(fails["T23"]) == 1 and fails["T23"][0].startswith("B26:")
    assert len(fails["T31_partition"]) == 14
    assert len(fails["T32"]) == 4
    assert len(fails["T33"]) == 3
    assert rp._POINT_RULE2_RAISE.get() is False                        # run_checks resets the switch


def test_M21_reaches_rule_2_only_from_the_point_and_edge_callers_and_never_from_an_interval_or_joint(gates):
    gate28, gate29 = gates
    reaches = []
    original = rp._rule2_box_reject

    def spy(reason):
        frame = sys._getframe(1)                                       # the label() frame that reached rule 2
        chain = []
        while frame is not None and len(chain) < 6:
            chain.append(frame.f_code.co_name)
            frame = frame.f_back
        reaches.append(tuple(chain[1:]))
        return original(reason)

    rp._rule2_box_reject = spy
    try:
        rp.run_checks(gate28, gate29, "M21")
    finally:
        rp._rule2_box_reject = original
    assert rp._rule2_box_reject is original
    assert len(reaches) == 49                                          # 7 edges, 18 points, 6 partition, 14 partition-cell reads, ...
    assert {c[0] for c in reaches} == {"check_edges", "check_points", "point_outcome"}
    interval_or_joint = ("classify_interval", "classify_joint", "interval_outcome", "joint_outcome",
                         "clipped_interval_outcome", "fixture_outcome")
    assert not any(name in c for c in reaches for name in interval_or_joint)


def test_M21_leaves_the_interval_joint_flag_sum_only_and_reported_records_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M21")
    for key in ("intervals", "joints", "flags", "sum_only_floors", "reported", "handoff"):
        assert under[key] == base[key], key


# ---------------------------------------------------------------- M22, the joint hull exits removed (D108)

# calcite #9789 scopes the mutation: both hull FAIL_OSC exits of classify_joint are suppressed, and nothing else. An unequal-bounds
# joint that passes the input checks, the lower-end 3x guard and the equal-bound interval delegation returns UNRESOLVED_INTERVAL
# instead of FAIL_OSC. The upper-end 3x guard, the malformed-input checks, the equal-bound rule (I35), the corner reading of M17
# and the point and interval rules are not touched. Replayed on e31f9cee, exactly four joint labels move: I06, I08, I37 and I42,
# each from FAIL_OSC to UNRESOLVED_INTERVAL. The measured kill set is T17 (I06 and I08), T23 (I37) and T28 (all four). M22 adds
# no check, and T31_partition and T31_handoff measure nothing new. The run-level record moves only at the intervals I06 and I08,
# the four joints and T23's I37; its base blocks are the base run's, so the record differs from D107 only in the decision, the
# open list and the M22 entry.
M22_JOINT_FLIPS = ["I06", "I08", "I37", "I42"]
M22_KILLS = ["T17", "T23", "T28"]


def _m22_on():
    return rp._JOINT_HULL_OFF.set(True)


def _m22_off(token):
    rp._JOINT_HULL_OFF.reset(token)


def test_M22_the_switch_is_off_outside_a_run_and_on_only_inside_one_and_leaves_the_point_rule_and_M17_alone(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fx = next(f for f in gate29["interval_fixtures"] if f["id"] == "I06")
    assert rp._JOINT_HULL_OFF.get() is False
    assert rp.joint_outcome(fx, th=th)[0] == "FAIL_OSC"                  # the hull exit, outside a run
    token = _m22_on()
    try:
        assert rp.joint_outcome(fx, th=th)[0] == "UNRESOLVED_INTERVAL"  # the hull exits are off, inside a run
        assert rp.label(F(6, 100), "NO", F(2, 100), th) == "FAIL_OSC"   # the point rule keeps its box check under M22
        assert rp._CORNER_CONSENSUS.get() is False                       # M22 does not switch M17 on
    finally:
        _m22_off(token)
    assert rp._JOINT_HULL_OFF.get() is False


def test_M22_keeps_the_input_checks_the_3x_guards_and_the_equal_bound_delegation(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {f["id"]: f for f in gate29["interval_fixtures"]}
    malformed = dict(fixtures["I06"], sum_lo_eV="0.0.58")                # read before the joint rule, so M22 leaves it alone
    with pytest.raises(ValueError) as base_exc:
        rp.joint_outcome(malformed, th=th)
    token = _m22_on()
    try:
        with pytest.raises(ValueError) as m22_exc:
            rp.joint_outcome(malformed, th=th)
        assert rp.joint_outcome(fixtures["I42"], guard_bound="hi", th=th) == (rp.RAISE, "3x guard on lightest_hi")
        assert rp.joint_outcome(fixtures["I35"], th=th)[0] == "FAIL_OSC"  # equal bounds: the interval rule, unchanged
        for i, reason in (("I18", "3x guard on lightest_lo"), ("I34", "3x guard on lightest_lo"),
                          ("I39", "lightest_lo above lightest_hi"), ("I40", "missing lightest bound")):
            assert rp.joint_outcome(fixtures[i], th=th) == (rp.RAISE, reason), i
    finally:
        _m22_off(token)
    assert str(m22_exc.value) == str(base_exc.value)


def test_M22_changes_exactly_I06_I08_I37_and_I42_from_FAIL_OSC_to_UNRESOLVED_INTERVAL(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m22_on()
    try:
        m22 = _all_outcomes(gate29, th)
    finally:
        _m22_off(token)
    assert sorted(i for i in base if base[i] != m22[i]) == sorted(M22_JOINT_FLIPS)
    assert {base[i] for i in M22_JOINT_FLIPS} == {"FAIL_OSC"}
    assert {m22[i] for i in M22_JOINT_FLIPS} == {"UNRESOLVED_INTERVAL"}


def test_M22_fails_T17_T23_and_T28_only_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M22")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M22_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M22_KILLS:
            assert fails[name] == [], name
    assert sorted(line.split(":", 1)[0] for line in fails["T17"]) == ["I06", "I08"]
    assert [line.split(":", 1)[0] for line in fails["T23"]] == ["I37"]
    assert sorted(line.split(":", 1)[0] for line in fails["T28"]) == M22_JOINT_FLIPS
    assert rp._JOINT_HULL_OFF.get() is False      # run_checks resets the switch


def test_M22_is_independent_of_M17_and_under_both_switches_the_corner_reading_decides_every_label(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {f["id"]: f for f in gate29["interval_fixtures"]}
    token17 = _m17_on()
    try:
        m17 = _all_outcomes(gate29, th)
        token22 = _m22_on()
        try:
            both = _all_outcomes(gate29, th)
            assert rp.joint_outcome(fixtures["I06"], th=th)[0] == "SURVIVES_OSC_LCDM"   # the corner reading, inside both runs
        finally:
            _m22_off(token22)
    finally:
        _m17_off(token17)
    assert both == m17                                                   # the corner reading comes before the hull exits


def test_M22_changes_only_the_four_joint_labels_their_interval_records_and_T23_I37(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M22")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["intervals", "joints", "t23"]
    assert sorted(i for i in base["intervals"] if base["intervals"][i] != under["intervals"][i]) == ["I06", "I08"]
    assert sorted(i for i in base["joints"] if base["joints"][i] != under["joints"][i]) == M22_JOINT_FLIPS
    assert sorted(i for i in base["t23"]["outcomes"] if base["t23"]["outcomes"][i] != under["t23"]["outcomes"][i]) == ["I37"]


# ---------------------------------------------------------------- M23, a straddle takes its in-box endpoint (D109)

# calcite #9921 sets the scope: proceed to M23 alone under the gate-order ruling of #9789, and keep its in-box endpoint disposition
# distinct from the boundary-clipping control M33. The gate's M23 line reads "a straddling interval takes the disposition of its
# in-box endpoint (implicit clipping)". The switch _STRADDLE_INBOX is on for the M23 run only. A straddle (step (ii) of
# classify_interval, UNRESOLVED_INTERVAL in the base run) with exactly one endpoint in the box returns the point label of that
# endpoint, unclipped: sum_lo when the top edge is the one crossed, sum_hi when the floor is. A straddle with no endpoint in the
# box (I43, which crosses both edges) stays UNRESOLVED_INTERVAL. Seven straddles move: I05, I11, I12, I14 and I19 to
# SURVIVES_OSC_LCDM, and I21 and I27 to MARGINAL_OSC. The gate's M23 line names I05, I11, I12 and I14 as changed at freeze and
# omits I19, I21 and I27, which the mutant also moves. M33 agrees with M23 on I11, I12 and I19 and differs on I05, I14, I21 and I27, which M33 leaves
# UNRESOLVED_INTERVAL. The kill set is T17 (I05, I11, I12, I14) and T24 (the seven straddles). M23 adds no check, and
# T31_partition and T31_handoff measure nothing new.
M23_FLIPS = ["I05", "I11", "I12", "I14", "I19", "I21", "I27"]
M23_IN_BOX = {"I05": "sum_lo", "I11": "sum_lo", "I12": "sum_hi", "I14": "sum_hi", "I19": "sum_hi", "I21": "sum_hi",
              "I27": "sum_hi"}
M23_KILLS = ["T17", "T24"]


def _m23_on():
    return rp._STRADDLE_INBOX.set(True)


def _m23_off(token):
    rp._STRADDLE_INBOX.reset(token)


def test_M23_the_switch_is_off_outside_a_run_and_on_only_inside_one_and_leaves_the_point_rule_alone(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fx = next(f for f in gate29["interval_fixtures"] if f["id"] == "I05")
    assert rp._STRADDLE_INBOX.get() is False
    assert rp.interval_outcome(fx, th) == ("UNRESOLVED_INTERVAL", None)           # the straddle, outside a run
    token = _m23_on()
    try:
        assert rp.interval_outcome(fx, th) == ("SURVIVES_OSC_LCDM", None)         # the in-box endpoint, inside a run
        assert rp.label(F(6, 100), "NO", F(2, 100), th) == "FAIL_OSC"             # the point rule keeps its box check
        assert rp._JOINT_HULL_OFF.get() is False                                  # M23 does not switch M22 on
    finally:
        _m23_off(token)
    assert rp._STRADDLE_INBOX.get() is False


def test_M23_takes_the_label_of_the_one_in_box_endpoint_of_each_straddle(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {f["id"]: f for f in gate29["interval_fixtures"]}
    token = _m23_on()
    try:
        for fid, end in M23_IN_BOX.items():
            fx = fixtures[fid]
            lightest = None if fx["lightest_eV"] is None else rp.dec_fraction(fx["lightest_eV"])
            expected = rp.label(rp.dec_fraction(fx[end + "_eV"]), rp.dispatch_ordering(fx["ordering"]), lightest, th,
                                rp.dispatch_cosmology(fx["cosmology"]))
            assert rp.interval_outcome(fx, th) == (expected, None), fid
    finally:
        _m23_off(token)


def test_M23_leaves_the_straddle_with_no_in_box_endpoint_and_the_step_iii_intervals_unchanged(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {f["id"]: f for f in gate29["interval_fixtures"]}
    token = _m23_on()
    try:
        assert rp.interval_outcome(fixtures["I43"], th) == ("UNRESOLVED_INTERVAL", None)   # crosses both edges: no in-box endpoint
        assert rp.interval_outcome(fixtures["I24"], th) == ("UNRESOLVED_INTERVAL", None)   # step (iii): the endpoints differ
        assert rp.interval_outcome(fixtures["I30"], th) == ("UNRESOLVED_INTERVAL", None)   # step (iii)
        assert rp.interval_outcome(fixtures["I02"], th) == ("UNRESOLVED_INTERVAL", None)   # step (iii)
        assert rp.interval_outcome(fixtures["I01"], th) == ("FAIL_OSC", None)              # step (i), not a straddle
    finally:
        _m23_off(token)


def test_M23_changes_exactly_the_seven_straddle_labels_and_no_point_joint_or_other_interval(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m23_on()
    try:
        m23 = _all_outcomes(gate29, th)
    finally:
        _m23_off(token)
    assert sorted(i for i in base if base[i] != m23[i]) == M23_FLIPS
    assert {base[i] for i in M23_FLIPS} == {"UNRESOLVED_INTERVAL"}
    assert {i: m23[i] for i in M23_FLIPS} == {
        "I05": "SURVIVES_OSC_LCDM", "I11": "SURVIVES_OSC_LCDM", "I12": "SURVIVES_OSC_LCDM", "I14": "SURVIVES_OSC_LCDM",
        "I19": "SURVIVES_OSC_LCDM", "I21": "MARGINAL_OSC", "I27": "MARGINAL_OSC"}


def test_M23_is_not_the_M33_clip_and_the_clip_control_leaves_I05_I14_I21_and_I27_unchanged(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {f["id"]: f for f in gate29["interval_fixtures"]}
    token = _m23_on()
    try:
        m23 = {i: rp.interval_outcome(fixtures[i], th)[0] for i in M23_FLIPS}
    finally:
        _m23_off(token)
    clip = {i: rp.clipped_interval_outcome(fixtures[i], th)[0] for i in M23_FLIPS}
    assert clip == {"I05": "UNRESOLVED_INTERVAL", "I11": "SURVIVES_OSC_LCDM", "I12": "SURVIVES_OSC_LCDM",
                    "I14": "UNRESOLVED_INTERVAL", "I19": "SURVIVES_OSC_LCDM", "I21": "UNRESOLVED_INTERVAL",
                    "I27": "UNRESOLVED_INTERVAL"}                                                  # M33, D80
    assert sorted(i for i in M23_FLIPS if m23[i] != clip[i]) == ["I05", "I14", "I21", "I27"]
    assert all(m23[i] == clip[i] for i in ("I11", "I12", "I19"))


def test_M23_fails_T17_and_T24_only_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M23")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M23_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M23_KILLS:
            assert fails[name] == [], name
    assert sorted(line.split(":", 1)[0] for line in fails["T17"]) == ["I05", "I11", "I12", "I14"]
    assert sorted(line.split(":", 1)[0] for line in fails["T24"]) == M23_FLIPS
    assert rp._STRADDLE_INBOX.get() is False      # run_checks resets the switch


def test_M23_and_M22_are_independent_their_flips_are_the_union_with_both_switches_on(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token23 = _m23_on()
    try:
        m23 = _all_outcomes(gate29, th)
    finally:
        _m23_off(token23)
    token22 = rp._JOINT_HULL_OFF.set(True)
    try:
        m22 = _all_outcomes(gate29, th)
        token23 = _m23_on()
        try:
            both = _all_outcomes(gate29, th)
        finally:
            _m23_off(token23)
    finally:
        rp._JOINT_HULL_OFF.reset(token22)
    assert sorted(i for i in base if base[i] != both[i]) == sorted(M23_FLIPS + M22_JOINT_FLIPS)
    assert all(both[i] == m23[i] for i in M23_FLIPS)     # the straddles move as under M23 alone
    assert all(both[i] == m22[i] for i in M22_JOINT_FLIPS)   # the joints move as under M22 alone


def test_M23_changes_only_the_interval_record_of_I05_I11_I12_I14_and_the_straddle_record_of_the_seven(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M23")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["intervals", "subregions"]
    assert sorted(i for i in base["intervals"] if base["intervals"][i] != under["intervals"][i]) == ["I05", "I11", "I12", "I14"]
    moved = [i for i in base["subregions"]["straddles"]
             if base["subregions"]["straddles"][i] != under["subregions"]["straddles"][i]]
    assert sorted(moved) == M23_FLIPS


# ---------------------------------------------------------------- M24, the IO box corners exchanged (D110)

# calcite #10039 proceeds to M24 alone, in gate order. The gate's M24 line reads "IO box corners exchanged (S_min uses the upper
# corner and S_max the lower); changed at freeze: fixtures B06, B13, I10, I11; rows R16, R17, R19, R22, R29". The switch
# _IO_CORNER_SWAP is on for the M24 run only. box_edge then gives an IO edge the other corner's radicands: S_min takes the upper
# corner (C_HI, A_LO) and S_max the lower corner (C_LO, A_HI). Each edge keeps its corner name, and the NO edges are unchanged.
# The swap is global, because the box is: every reader of an IO box edge sees it, the reference records included. Measured on
# 42362007 with the switch added: 18 label flips, all to FAIL_OSC. They are the nine freeze fixtures and B22, B23, B24, B30, I27,
# I28, I29, I30 and I31. The kill set is T17 (I10, I11), T22 (the IO reported edges and floor), T24 (I11, I27, I30), T31_handoff
# (the IO box3 floor and the two 0.0225 edges), T32, T33, T34, points (B06, B13, B22, B23, B24, B30), rows (R16, R17, R19, R22,
# R29) and rule_b. T21 also fails, on the IO floor bracket, and is outside KILL_CHECKS, as under M5 and M6. I28, I29 and I31 are
# read by no check (the D77 gap). M24 adds no check, and T31_partition and T23 measure nothing new.
M24_FREEZE = ["B06", "B13", "I10", "I11", "R16", "R17", "R19", "R22", "R29"]
M24_FLIPS = sorted(M24_FREEZE + ["B22", "B23", "B24", "B30", "I27", "I28", "I29", "I30", "I31"])
M24_KILLS = ["T17", "T22", "T24", "T31_handoff", "T32", "T33", "T34", "points", "rows", "rule_b"]


def _m24_on():
    return rp._IO_CORNER_SWAP.set(True)


def _m24_off(token):
    rp._IO_CORNER_SWAP.reset(token)


def test_M24_the_switch_is_off_outside_a_run_and_swaps_the_IO_corners_only_inside_one(gates):
    _, gate29 = gates
    assert rp._IO_CORNER_SWAP.get() is False
    lightest = F(9, 400)                                             # 0.0225 eV
    base = {c: rp.box_edge("IO", c, lightest, "") for c in ("min", "max")}
    no_base = {c: rp.box_edge("NO", c, lightest, "") for c in ("min", "max")}
    token = _m24_on()
    try:
        swapped = {c: rp.box_edge("IO", c, lightest, "") for c in ("min", "max")}
        no_swapped = {c: rp.box_edge("NO", c, lightest, "") for c in ("min", "max")}
        assert rp._STRADDLE_INBOX.get() is False and rp._JOINT_HULL_OFF.get() is False   # M24 leaves the other switches alone
    finally:
        _m24_off(token)
    assert (swapped["min"].A, swapped["min"].B) == (base["max"].A, base["max"].B)     # S_min takes the upper corner's radicands
    assert (swapped["max"].A, swapped["max"].B) == (base["min"].A, base["min"].B)     # S_max takes the lower corner's
    assert swapped["min"].A == F(9, 400) ** 2 + rp.C_HI and swapped["min"].B == F(9, 400) ** 2 + rp.C_HI - rp.A_LO
    assert swapped["min"].corner == "min" and swapped["max"].corner == "max"          # each edge keeps its corner name
    for c in ("min", "max"):
        assert (no_swapped[c].A, no_swapped[c].B) == (no_base[c].A, no_base[c].B)   # the NO edges are unchanged
    assert rp._IO_CORNER_SWAP.get() is False


def test_M24_changes_exactly_the_eighteen_labels_and_each_moves_to_FAIL_OSC(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m24_on()
    try:
        m24 = _all_outcomes(gate29, th)
    finally:
        _m24_off(token)
    assert sorted(i for i in base if base[i] != m24[i]) == M24_FLIPS
    assert len(M24_FLIPS) == 18
    assert {m24[i] for i in M24_FLIPS} == {"FAIL_OSC"}
    assert set(M24_FREEZE) <= set(M24_FLIPS)                        # the gate's freeze fixtures all flip


def test_M24_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M24")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M24_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M24_KILLS:
            assert fails[name] == [], name
    assert sorted(line.split(":", 1)[0] for line in fails["T17"]) == ["I10", "I11"]
    assert sorted(line.split(":", 1)[0] for line in fails["T24"]) == ["I11", "I27", "I30"]
    assert sorted(line.split(":", 1)[0] for line in fails["points"]) == ["B06", "B13", "B22", "B23", "B24", "B30"]
    assert sorted(line.split(":", 1)[0] for line in fails["rows"]) == ["R16", "R17", "R19", "R22", "R29"]
    assert sorted(line.split(":", 1)[0] for line in fails["T31_handoff"]) == [
        "IO box3 floor", "IO box3 floor", "S_max(IO, 0.0225)", "S_min(IO, 0.0225)"]
    assert rp._IO_CORNER_SWAP.get() is False     # run_checks resets the switch


def test_M24_also_fails_T21_on_the_IO_floor_bracket_which_stays_outside_KILL_CHECKS_as_under_M5_and_M6(gates):
    gate28, gate29 = gates
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M24")
    assert base_fails["T21"] == []
    assert "T21" not in rp.KILL_CHECKS
    assert sorted(line.split(":", 1)[0] for line in fails["T21"]) == ["IO floor_box3", "IO floor_box3"]


def test_M24_moves_the_interval_straddle_and_reported_records_and_no_other_block(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M24")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == [
        "edges", "intervals", "reported", "subregions", "sum_only_floors", "t34_rows"]
    assert sorted(i for i in base["intervals"] if base["intervals"][i] != under["intervals"][i]) == ["I10", "I11"]
    straddles = base["subregions"]["straddles"]
    assert sorted(i for i in straddles if straddles[i] != under["subregions"]["straddles"][i]) == ["I11", "I27", "I30"]
    boxes = base["reported"]["box_edges_41"]
    moved = [k for k in boxes if boxes[k] != under["reported"]["box_edges_41"][k]]
    assert len(moved) == 8 and all(k.startswith("IO ") for k in moved)


# ---------------------------------------------------------------- M25, the sum-only floors as binary64 literals (D111)

# calcite #10129 proceeds to M25 alone, in gate order, and asks for the four v2.3 sum-only floor literals to be compared as exact
# decimals, with the fixed-mass box edges and M30's reporting path left separate. The gate's M25 line reads "the four sum-only
# floors are the v2.3 binary64 literals (0.057826228915180425, 0.05878431004734465, 0.09758237272825773, 0.09892232664659655),
# compared as if exact. Changed at freeze: B18, B19, B22, B24, I21, I22, I23, I24, I27, I28, I30, I31." The switch _SUM_LITERAL is on
# for the M25 run only. floor_sign and floor_enclosure then read the literal of a sum-only floor (lightest mass 0, corner min for the
# 3-sigma box floor and best for the central floor). floor_truncation, the T22 rendering, and the fixed-mass edges do not read it.
# Measured on 84479eb7 with the switch added: 13 label flips, the twelve freeze fixtures and B28. The gate's M25 prose line names the
# twelve; its structured changed_at_freeze_v2_6 to v2_8 lists name B28 too (D113 corrects the D111 wording, which said the gate does
# not name it). The kill set is T24 (I21, I24, I27, I30), T32 (the four floors' 60-place values), T34 (the crossings and the IO footprint) and points
# (B18, B19, B22, B24, B28). T21 also fails and stays outside KILL_CHECKS, as under M5, M6 and M24. T22 and the fixed-mass edges
# measure nothing new, and M25 adds no check.
M25_FREEZE = ["B18", "B19", "B22", "B24", "I21", "I22", "I23", "I24", "I27", "I28", "I30", "I31"]
M25_FLIPS = sorted(M25_FREEZE + ["B28"])
M25_KILLS = ["T24", "T32", "T34", "points"]
M25_LITERAL = {("NO", "min"): "0.057826228915180425", ("NO", "best"): "0.05878431004734465",
               ("IO", "min"): "0.09758237272825773", ("IO", "best"): "0.09892232664659655"}
M25_KIND = {"min": "floor_box3", "best": "floor_central"}
M25_NEW_LABEL = {"B18": "FAIL_OSC", "B19": "SURVIVES_OSC_LCDM", "B22": "FAIL_OSC", "B24": "MARGINAL_OSC",
                 "B28": "SURVIVES_OSC_LCDM", "I21": "FAIL_OSC", "I22": "FAIL_OSC", "I23": "SURVIVES_OSC_LCDM",
                 "I24": "SURVIVES_OSC_LCDM", "I27": "FAIL_OSC", "I28": "FAIL_OSC", "I30": "MARGINAL_OSC", "I31": "MARGINAL_OSC"}


def _m25_on():
    return rp._SUM_LITERAL.set(True)


def _m25_off(token):
    rp._SUM_LITERAL.reset(token)


def test_M25_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._SUM_LITERAL.get() is False
    token = _m25_on()
    try:
        assert rp._SUM_LITERAL.get() is True
        assert rp._IO_CORNER_SWAP.get() is False and rp._STRADDLE_INBOX.get() is False   # M25 leaves the other switches alone
        assert rp.sum_only_literal(rp.sum_only_edge("NO", "floor_box3")) == F("0.057826228915180425")
        assert rp.sum_only_literal(rp.box_edge("NO", "min", F(9, 400), "")) is None      # a fixed-mass edge is not a floor
    finally:
        _m25_off(token)
    assert rp._SUM_LITERAL.get() is False
    assert rp.sum_only_literal(rp.sum_only_edge("NO", "floor_box3")) is None


def test_M25_the_four_literals_are_the_binary64_floors_within_2e17_of_the_floor_and_the_gate_quotes_them(gates):
    _, gate29 = gates
    line = next(t for t in gate29["mutations_planned"] if t.startswith("M25 "))
    sd = gate29["derived_expected"]["sum_only_floors_decimal"]
    for (ordering, corner), text in M25_LITERAL.items():
        kind = M25_KIND[corner]
        edge = rp.sum_only_edge(ordering, kind)
        assert repr(rp.edge_binary64(edge)) == text                          # the binary64 value of 0.0 + sqrt(a) + sqrt(b)
        assert text in line                                                  # quoted by the gate's M25 line
        assert rp.SUM_ONLY_LITERAL[(ordering, corner)] == F(text)
        assert abs(F(text) - F(sd[ordering][kind]["F60"])) < F(2, 10 ** 17)   # within 2e-17 of the 60-place floor


def test_M25_changes_exactly_the_thirteen_labels_and_the_twelve_freeze_fixtures_all_flip(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m25_on()
    try:
        m25 = _all_outcomes(gate29, th)
    finally:
        _m25_off(token)
    assert sorted(i for i in base if base[i] != m25[i]) == M25_FLIPS
    assert len(M25_FLIPS) == 13
    assert set(M25_FREEZE) <= set(M25_FLIPS)                                 # the gate's freeze fixtures all flip
    assert {i: m25[i] for i in M25_FLIPS} == M25_NEW_LABEL


def test_M25_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M25")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M25_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M25_KILLS:
            assert fails[name] == [], name
    assert sorted(line.split(":", 1)[0] for line in fails["T24"]) == ["I21", "I24", "I27", "I30"]
    assert sorted(line.split(":", 1)[0] for line in fails["points"]) == ["B18", "B19", "B22", "B24", "B28"]
    assert sorted(line.split(":", 1)[0] for line in fails["T32"]) == [
        "IO box3 floor", "IO central floor", "NO box3 floor", "NO central floor"]
    assert len(fails["T34"]) == 2
    assert rp._SUM_LITERAL.get() is False         # run_checks resets the switch


def test_M25_also_fails_T21_on_the_four_floors_which_stays_outside_KILL_CHECKS_as_under_M5_M6_and_M24(gates):
    gate28, gate29 = gates
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M25")
    assert base_fails["T21"] == []
    assert "T21" not in rp.KILL_CHECKS
    assert sorted(line.split(":", 1)[0] for line in fails["T21"]) == [
        "IO floor_box3", "IO floor_box3", "IO floor_central", "IO floor_central",
        "NO floor_box3", "NO floor_box3", "NO floor_central", "NO floor_central"]


def test_M25_leaves_the_fixed_mass_edges_the_T22_truncations_and_the_reported_record_unchanged(gates):
    gate28, gate29 = gates
    lightest = F(9, 400)                                                     # 0.0225 eV

    def snapshot():
        boxes = {}
        for o in ("NO", "IO"):
            for c in ("min", "max"):
                e = rp.box_edge(o, c, lightest, "")
                boxes[(o, c)] = (e.A, e.B)
        floors = {(o, k): rp.floor_truncation(rp.sum_only_edge(o, k), 60) for o in ("NO", "IO")
                  for k in ("floor_box3", "floor_central")}
        return boxes, floors

    base_boxes, base_floors = snapshot()
    token = _m25_on()
    try:
        m25_boxes, m25_floors = snapshot()
    finally:
        _m25_off(token)
    assert m25_boxes == base_boxes                                           # the fixed-mass edges are unchanged
    assert m25_floors == base_floors                                         # the T22 truncations are unchanged
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M25")
    assert base["reported"] == under["reported"]                             # M30's reporting path is not touched


def test_M25_moves_the_four_floor_edges_the_straddles_the_sum_only_floor_record_and_the_T34_rows_and_no_other_block(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M25")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == [
        "edges", "subregions", "sum_only_floors", "t34_rows"]
    assert sum(1 for a, b in zip(base["edges"], under["edges"]) if a != b) == 4   # the four floors, and no fixed-mass edge
    straddles = base["subregions"]["straddles"]
    assert sorted(i for i in straddles if straddles[i] != under["subregions"]["straddles"][i]) == ["I21", "I24", "I27", "I30"]


# ---------------------------------------------------------------- M26, the 3x guard as the historical Decimal product (D112)

# calcite #10253 closes D111 at 708b931b and proceeds to M26 alone, in gate order: the 3x guard is the gate's historical Decimal
# product at context precision 28, rounded half-even, in place of the exact Fraction. The gate's M26 line reads "the 3x guard is a
# Decimal product at context precision 28 (the E-Matrix behaviour). Changed at freeze: B25, B26, I32, I33, I34, I35." The switch
# _DECIMAL_3X is on for the M26 run only, and three_x reads it at each 3x threshold: the label guard, the fixed-lightest interval
# guard and its endpoint max(sum_lo, 3 x lightest), the joint guard, and the corner consensus skip. The strict comparisons and the
# other guard operands are unchanged. The M29 window check of T23 reads the gate's exact values and does not call three_x. The Matrix
# at b25dba1a reads Fraction, so M26 is the historical behaviour.
# Measured on 708b931b with the switch added: 7 label flips, the six freeze fixtures and I42. The gate's M26 prose line names the
# six; its structured changed_at_freeze_v2_6 to v2_8 lists name I42 too (D113 corrects the D112 wording, which said the gate does
# not name it). I42's sum_hi equals 3 x lightest_lo exactly (0.067500000000000000000000000009 at 0.022500000000000000000000000003),
# an equality control of the kind that B26, I33 and I35 are. The kill set is T23 (the six freeze fixtures), T28 (I34, I35, I42, and
# the M34 control's line for I34) and points (B25, B26). T21, T24 and T34 measure nothing new, and M26 adds no check.
M26_FREEZE = ["B25", "B26", "I32", "I33", "I34", "I35"]
M26_FLIPS = sorted(M26_FREEZE + ["I42"])
M26_KILLS = ["T23", "T28", "points"]
M26_BASE_LABEL = {"B25": "RAISE_ValueError", "B26": "FAIL_OSC", "I32": "RAISE_ValueError", "I33": "FAIL_OSC",
                  "I34": "RAISE_ValueError", "I35": "FAIL_OSC", "I42": "FAIL_OSC"}
M26_NEW_LABEL = {"B25": "FAIL_OSC", "B26": "RAISE_ValueError", "I32": "FAIL_OSC", "I33": "RAISE_ValueError",
                 "I34": "FAIL_OSC", "I35": "RAISE_ValueError", "I42": "RAISE_ValueError"}
M26_LIGHTEST_LO = F("0.022500000000000000000000000001")   # the lightest mass of B25, I32 and the lower bound of I34
M26_EQUAL = F("0.022500000000000000000000000003")         # the lightest mass of B26, I33 and I35, and the lower bound of I42


def _m26_on():
    return rp._DECIMAL_3X.set(True)


def _m26_off(token):
    rp._DECIMAL_3X.reset(token)


def test_M26_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._DECIMAL_3X.get() is False
    token = _m26_on()
    try:
        assert rp._DECIMAL_3X.get() is True
        assert rp._SUM_LITERAL.get() is False and rp._IO_CORNER_SWAP.get() is False   # M26 leaves the other switches alone
    finally:
        _m26_off(token)
    assert rp._DECIMAL_3X.get() is False


def test_M26_the_threshold_is_the_precision_28_decimal_product_and_exact_elsewhere(gates):
    assert rp.three_x(M26_LIGHTEST_LO) == 3 * M26_LIGHTEST_LO                # off: the exact Fraction
    assert rp.three_x(M26_EQUAL) == 3 * M26_EQUAL
    token = _m26_on()
    try:
        assert rp.three_x(M26_LIGHTEST_LO) == F("0.0675")                    # ...000003 rounds down to 0.0675
        assert rp.three_x(M26_EQUAL) == F(675 * 10 ** 25 + 1, 10 ** 29)  # ...000009 rounds up in the 29th place: 0.0675 + 1e-29
        assert rp.three_x(F(9, 400)) == 3 * F(9, 400)                        # a short mass is exact at 28 places
    finally:
        _m26_off(token)
    assert F(675 * 10 ** 25 + 1, 10 ** 29) > 3 * M26_EQUAL               # the Decimal threshold lies above the exact product
    assert isinstance(rp.exact_decimal(F(9, 400)), str)                      # the report's spelling helper is not shadowed


def test_M26_changes_exactly_the_seven_labels_the_six_freeze_fixtures_and_I42_all_flip(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m26_on()
    try:
        m26 = _all_outcomes(gate29, th)
    finally:
        _m26_off(token)
    assert sorted(i for i in base if base[i] != m26[i]) == M26_FLIPS
    assert set(M26_FREEZE) <= set(M26_FLIPS)                                 # the gate's freeze fixtures all flip
    assert {i: base[i] for i in M26_FLIPS} == M26_BASE_LABEL
    assert {i: m26[i] for i in M26_FLIPS} == M26_NEW_LABEL


def test_M26_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M26")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M26_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M26_KILLS:
            assert fails[name] == [], name
    assert sorted(line.split(":", 1)[0] for line in fails["points"]) == ["B25", "B26"]
    assert sorted(line.split(":", 1)[0] for line in fails["T23"]) == M26_FREEZE
    t28 = [line.split(":", 1)[0] for line in fails["T28"]]
    assert "I34" in t28 and "I35" in t28 and "I42" in t28
    assert rp._DECIMAL_3X.get() is False          # run_checks resets the switch


def test_M26_leaves_T21_T24_T34_and_the_sum_only_floors_and_the_edges_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    fails, under = rp.run_checks(gate28, gate29, "M26")
    assert fails["T21"] == [] and fails["T24"] == [] and fails["T34"] == []
    assert under["sum_only_floors"] == base["sum_only_floors"]
    assert under["edges"] == base["edges"]


def test_M26_moves_only_the_joints_and_the_t23_record_and_leaves_the_reported_record_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M26")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["joints", "t23"]
    assert base["reported"] == under["reported"]                             # M30's reporting path is not touched


# ---------------------------------------------------------------- M27, a sum-only straddle of a floor is labelled (D113)

# calcite #10410 closes D112 at 77f7e7c9 and proceeds to M27 alone, in gate order: on the sum-only branch of classify_interval
# (lightest None), a sum-only straddle of a floor returns UNRESOLVED_INTERVAL_STRADDLE, a label the gate names as a defect. The
# gate's M27 line reads "a sum-only interval that straddles a floor returns UNRESOLVED_INTERVAL_STRADDLE ... Changed at freeze: I14,
# I21, I24, I27, I30." The switch _SUM_STRADDLE_LABEL is on for the M27 run only. The check sits at the entry of step (ii), before the
# fixed-lightest box test, and reads Rule E: sum_lo < floor <= sum_hi for each of the two sum-only floors, the box floor S_min(0) and
# the central floor. Scope call for calcite: the central floor is read because the gate's sources name I24 and I30 as straddles of the
# NO and IO central floors, and T34 lists the central floors among the step (ii) crossings; the step (ii) text of rules.interval names
# only S_min(x). The base classifier takes I24 and I30 through step (iii), where their endpoint labels differ across the central floor,
# so the base labels are unchanged. Read on the box floor alone, M27 flips I14, I21 and I27 only (measured before the central check).
# Measured on 77f7e7c9 plus this change: 5 label flips, the gate's frozen five. The kill set is T17 (I14) and T24 (I14, I21, I24, I27,
# I30). T21, T23, T28, T34 and points measure nothing new, and M27 adds no check. Controls: the fixed-mass straddles I05, I11, I12,
# I19 and I43, and the step (iii) endpoint disagreements I02 (fixed mass) and I13 (sum-only), keep UNRESOLVED_INTERVAL.
M27_FREEZE = ["I14", "I21", "I24", "I27", "I30"]
M27_BOX = ("I14", "I21", "I27")            # straddle the box floor S_min(0) by Rule E
M27_CENTRAL_ONLY = ("I24", "I30")          # straddle the central floor only: the box floor lies below both endpoints
M27_KILLS = ["T17", "T24"]
M27_CONTROLS_FIXED = ("I05", "I11", "I12", "I19", "I43")   # fixed-lightest straddles of a box edge (step ii, not the sum-only branch)
M27_CONTROLS_STEP3 = ("I02", "I13")                        # endpoint labels disagree: step (iii) gives the canonical label


def _m27_on():
    return rp._SUM_STRADDLE_LABEL.set(True)


def _m27_off(token):
    rp._SUM_STRADDLE_LABEL.reset(token)


def _sum_only_floors(fx):
    ordering = rp.dispatch_ordering(fx["ordering"])
    return rp.sum_only_edge(ordering, "floor_box3"), rp.sum_only_edge(ordering, "floor_central")


def test_M27_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._SUM_STRADDLE_LABEL.get() is False
    token = _m27_on()
    try:
        assert rp._SUM_STRADDLE_LABEL.get() is True
        assert rp._DECIMAL_3X.get() is False and rp._STRADDLE_INBOX.get() is False   # M27 leaves the other switches alone
    finally:
        _m27_off(token)
    assert rp._SUM_STRADDLE_LABEL.get() is False


def test_M27_each_frozen_straddle_crosses_a_sum_only_floor_by_rule_E_and_the_central_two_miss_the_box_floor(gates):
    _, gate29 = gates
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    for fid in M27_FREEZE:
        fx = by[fid]
        assert fx["lightest_eV"] is None                                          # a sum-only interval
        lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        box, central = _sum_only_floors(fx)
        assert (rp.box_sign(lo, box) < 0 <= rp.box_sign(hi, box)) or (rp.box_sign(lo, central) < 0 <= rp.box_sign(hi, central)), fid
    for fid in M27_BOX:
        fx = by[fid]
        lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        box, _ = _sum_only_floors(fx)
        assert rp.box_sign(lo, box) < 0 <= rp.box_sign(hi, box), fid
    for fid in M27_CENTRAL_ONLY:
        fx = by[fid]
        lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        box, central = _sum_only_floors(fx)
        assert rp.box_sign(lo, box) >= 0 and rp.box_sign(hi, box) >= 0, fid       # both endpoints above S_min(0)
        assert rp.box_sign(lo, central) < 0 <= rp.box_sign(hi, central), fid      # the central floor is crossed


def test_M27_labels_exactly_the_five_frozen_sum_only_straddles_and_all_five_flip(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m27_on()
    try:
        m27 = _all_outcomes(gate29, th)
    finally:
        _m27_off(token)
    assert sorted(i for i in base if base[i] != m27[i]) == M27_FREEZE
    assert {i: base[i] for i in M27_FREEZE} == {i: "UNRESOLVED_INTERVAL" for i in M27_FREEZE}
    assert {i: m27[i] for i in M27_FREEZE} == {i: "UNRESOLVED_INTERVAL_STRADDLE" for i in M27_FREEZE}


def test_M27_keeps_the_canonical_label_on_the_fixed_mass_straddles_and_the_step_iii_disagreements(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    token = _m27_on()
    try:
        for fid in M27_CONTROLS_FIXED + M27_CONTROLS_STEP3:
            assert rp.interval_outcome(by[fid], th)[0] == "UNRESOLVED_INTERVAL", fid
    finally:
        _m27_off(token)
    for fid in M27_CONTROLS_FIXED:
        assert by[fid]["lightest_eV"] is not None, fid                            # a fixed mass: the box-edge path, not the sum-only one
    for fid in M27_CONTROLS_STEP3:                                                # the canonical label comes from step (iii)
        fx = by[fid]
        lightest = None if fx["lightest_eV"] is None else rp.dec_fraction(fx["lightest_eV"])
        ordering, cosmology = rp.dispatch_ordering(fx["ordering"]), rp.dispatch_cosmology(fx["cosmology"])
        lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        assert rp.label(lo, ordering, lightest, th, cosmology) != rp.label(hi, ordering, lightest, th, cosmology), fid


def test_M27_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M27")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M27_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M27_KILLS:
            assert fails[name] == [], name
    assert sorted(line.split(":", 1)[0] for line in fails["T17"]) == ["I14"]
    assert sorted(line.split(":", 1)[0] for line in fails["T24"]) == M27_FREEZE
    assert rp._SUM_STRADDLE_LABEL.get() is False  # run_checks resets the switch


def test_M27_leaves_T21_T34_and_the_sum_only_floors_and_the_edges_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    fails, under = rp.run_checks(gate28, gate29, "M27")
    assert fails["T21"] == [] and fails["T34"] == []
    assert under["sum_only_floors"] == base["sum_only_floors"]
    assert under["edges"] == base["edges"]


def test_M27_moves_only_the_interval_and_straddle_records_and_leaves_the_joints_and_the_reported_record(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M27")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["intervals", "subregions"]
    assert base["joints"] == under["joints"]
    assert base["reported"] == under["reported"]                                 # M30's reporting path is not touched


# ---------------------------------------------------------------- M28, the 3x guard is non-strict (D114)

# calcite #10603 clears D113 at fb974095 (keep both floors for M27) and proceeds to M28 alone, in gate order: the 3x guard rejects a sum
# equal to 3 x lightest as well as a sum below it, at the point guard (label), the fixed-lightest interval guard (classify_interval, on
# sum_hi) and the joint guard (classify_joint, on sum_hi against lightest_lo). The gate's M28 line reads "the 3x guard is non-strict: a
# sum equal to 3 x lightest raises ... Changed at freeze: B26, I33, I35"; the structured changed_at_freeze lists add I42, and calcite asks
# for all four equality cases. The product stays exact, and _NONSTRICT_3X is on for the M28 run only. Measured on fb974095 plus this
# change: four label flips (B26, I33, I35, I42), each FAIL_OSC to RAISE_ValueError. The kill set is T23 (B26, I33, I35), T28 (I35 and
# I42, and the M34 control's line, which goes empty), points (B26) and T31_partition (I19's lowest breakpoint, 0.0675, which is exactly
# 3 x lightest and is not a fixture endpoint). The records that move are joints (I35, I42), partition (I19) and t23 (outcomes).
M28_FREEZE = ["B26", "I33", "I35", "I42"]
M28_KILLS = ["T23", "T28", "T31_partition", "points"]
M28_CONTROLS_ABOVE = ("I19.p1", "I06", "I36", "I37", "B07")   # strictly above 3 x lightest, margins 0.0025 to 0.0225; I39 is malformed
# (lightest_lo above lightest_hi), so it expects RAISE_ValueError in every run and is not a control
M28_CONTROLS_BELOW = ("B25", "I32", "I34")                          # strictly below by about 3e-30: the base guard raises


def _m28_on():
    return rp._NONSTRICT_3X.set(True)


def _m28_off(token):
    rp._NONSTRICT_3X.reset(token)


def test_M28_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._NONSTRICT_3X.get() is False
    token = _m28_on()
    try:
        assert rp._NONSTRICT_3X.get() is True
        assert rp._SUM_STRADDLE_LABEL.get() is False and rp._DECIMAL_3X.get() is False   # M28 leaves the other switches alone
    finally:
        _m28_off(token)
    assert rp._NONSTRICT_3X.get() is False


def test_M28_the_four_freeze_fixtures_sit_exactly_at_three_times_their_lightest_mass_and_no_other_fixture_does(gates):
    _, gate29 = gates
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    margin = {}
    for p in gate29["box_fixtures"] + gate29["rows"] + gate29["subregion_probes"]:
        if p.get("sum_eV") is not None and p.get("lightest_eV") is not None:
            margin[p["id"]] = rp.dec_fraction(p["sum_eV"]) - 3 * rp.dec_fraction(p["lightest_eV"])
    for fid, fx in by.items():
        if fx.get("kind") == "joint":
            margin[fid] = rp.dec_fraction(fx["sum_hi_eV"]) - 3 * rp.dec_fraction(fx["lightest_lo_eV"])
        elif fx.get("lightest_eV") is not None:
            margin[fid] = rp.dec_fraction(fx["sum_hi_eV"]) - 3 * rp.dec_fraction(fx["lightest_eV"])
    assert sorted(i for i, m in margin.items() if m == 0) == M28_FREEZE
    for fid in M28_CONTROLS_ABOVE:
        assert margin[fid] > 0, fid
    for fid in M28_CONTROLS_BELOW:
        assert margin[fid] < 0, fid


def test_M28_labels_exactly_the_four_equality_fixtures_and_they_raise_instead_of_failing_osc(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m28_on()
    try:
        m28 = _all_outcomes(gate29, th)
    finally:
        _m28_off(token)
    assert sorted(i for i in base if base[i] != m28[i]) == M28_FREEZE
    assert {i: base[i] for i in M28_FREEZE} == {i: "FAIL_OSC" for i in M28_FREEZE}
    assert {i: m28[i] for i in M28_FREEZE} == {i: "RAISE_ValueError" for i in M28_FREEZE}


def test_M28_keeps_the_canonical_label_strictly_above_three_times_the_lightest_mass_and_the_base_raise_below(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m28_on()
    try:
        m28 = _all_outcomes(gate29, th)
    finally:
        _m28_off(token)
    for fid in M28_CONTROLS_ABOVE:
        assert m28[fid] == base[fid] and m28[fid] != "RAISE_ValueError", fid
    for fid in M28_CONTROLS_BELOW:
        assert base[fid] == "RAISE_ValueError" and m28[fid] == base[fid], fid


def test_M28_I19s_lowest_breakpoint_moves_from_fail_osc_to_a_raise_at_exactly_three_times_its_lightest_mass(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fx = {f["id"]: f for f in gate29["interval_fixtures"]}["I19"]
    light = rp.dec_fraction(fx["lightest_eV"])
    template = {"ordering": fx["ordering"], "cosmology": fx["cosmology"], "lightest_eV": fx["lightest_eV"]}
    first = next(bp for bp in rp.PARTITION_SPECS["I19"]["bp"] if bp[0] == "rat")
    assert rp.dec_fraction(first[1]) - 3 * light == 0
    assert rp._partition_label(first[1], template, th) == "FAIL_OSC"
    token = _m28_on()
    try:
        assert rp._partition_label(first[1], template, th) == "RAISE_ValueError"
    finally:
        _m28_off(token)


def test_M28_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M28")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M28_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M28_KILLS:
            assert fails[name] == [], name
    assert sorted(line.split(":", 1)[0] for line in fails["points"]) == ["B26"]
    assert sorted(line.split(":", 1)[0] for line in fails["T23"]) == ["B26", "I33", "I35"]
    assert sorted(line.split(":", 1)[0] for line in fails["T31_partition"]) == ["I19"]
    t28 = fails["T28"]
    assert sum(1 for line in t28 if line.startswith("I35:")) == 1 and sum(1 for line in t28 if line.startswith("I42:")) == 1
    assert any(line.startswith("the guard on lightest_hi changes []") for line in t28)
    assert rp._NONSTRICT_3X.get() is False       # run_checks resets the switch


def test_M28_leaves_T21_T34_and_the_sum_only_floors_and_the_edges_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    fails, under = rp.run_checks(gate28, gate29, "M28")
    assert fails["T21"] == [] and fails["T34"] == []
    assert under["sum_only_floors"] == base["sum_only_floors"]
    assert under["edges"] == base["edges"]


def test_M28_moves_only_the_joints_partition_and_t23_records_and_leaves_the_reported_record(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M28")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["joints", "partition", "t23"]
    assert sorted(k for k in base["joints"] if base["joints"][k] != under["joints"][k]) == ["I35", "I42"]
    assert base["reported"] == under["reported"]


# ---------------------------------------------------------------- M29, the window guard reads sum_lo (D115)

# calcite #10781 clears D114 at 27fde965 and proceeds to M29 alone, in gate order: the fixed-lightest interval guard (classify_interval)
# and the joint guard (classify_joint) read sum_lo, not sum_hi, in their 3x comparison. The comparison stays strict, and the exact product,
# the joint's lower-lightest operand and the point guard are unchanged. The gate's structured M29 list names I19, I33, I35, I36, I37 and I42
# (design_gate_v2_9.json lines 522 to 529). An exact scan of the interval fixtures gives the same six: sum_lo < 3 x lightest_lo <= sum_hi
# after the input checks. Measured on 27fde965 plus this change: six label flips, I19 from UNRESOLVED_INTERVAL and the other five from
# FAIL_OSC, each to RAISE_ValueError. The measured kill set is T23 (I33, I35, I36 and I37, and the no-raise window of I36 and I37), T24
# (I19's straddle) and T28 (I35, I37 and I42, and the M34 control's line, which gains I06). The records that move are joints, subregions
# (the straddle of I19) and t23 (outcomes and windows). Partition, the sum-only floors, the edges and the reported record do not move.
M29_WINDOW = ["I19", "I33", "I35", "I36", "I37", "I42"]
M29_KILLS = ["T23", "T24", "T28"]
M29_JOINTS_MOVED = ["I06", "I35", "I37", "I42"]


def _m29_on():
    return rp._SUM_LO_3X.set(True)


def _m29_off(token):
    rp._SUM_LO_3X.reset(token)


def _m29_window(gate29):
    """The interval fixtures whose sum_lo is below 3 x lightest_lo and whose sum_hi is not, after the input checks. A sum-only
    fixture has no lightest mass, and a joint with a missing or inverted bound fails the input checks, so neither is scanned."""
    out = []
    for fx in gate29["interval_fixtures"]:
        if fx.get("kind") == "joint" and ("lightest_lo_eV" in fx or "lightest_hi_eV" in fx):
            lo_m, hi_m = fx.get("lightest_lo_eV"), fx.get("lightest_hi_eV")
            if lo_m is None or hi_m is None or rp.dec_fraction(lo_m) > rp.dec_fraction(hi_m):
                continue
            mass = lo_m
        else:
            mass = fx.get("lightest_eV")
            if mass is None:
                continue
        lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        if lo <= hi and lo < 3 * rp.dec_fraction(mass) <= hi:
            out.append(fx["id"])
    return sorted(out)


def test_M29_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._SUM_LO_3X.get() is False
    token = _m29_on()
    try:
        assert rp._SUM_LO_3X.get() is True
        assert rp._NONSTRICT_3X.get() is False and rp._SUM_STRADDLE_LABEL.get() is False   # M29 leaves the other switches alone
    finally:
        _m29_off(token)
    assert rp._SUM_LO_3X.get() is False


def test_M29_the_window_fixtures_are_exactly_the_gates_six_and_each_has_sum_lo_below_three_times_its_mass(gates):
    _, gate29 = gates
    assert _m29_window(gate29) == M29_WINDOW
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    for fid in M29_WINDOW:
        fx = by[fid]
        mass_field = "lightest_lo_eV" if fx.get("kind") == "joint" and "lightest_lo_eV" in fx else "lightest_eV"
        mass = rp.dec_fraction(fx[mass_field])
        assert rp.dec_fraction(fx["sum_lo_eV"]) < 3 * mass <= rp.dec_fraction(fx["sum_hi_eV"]), fid


def test_M29_labels_exactly_the_six_window_fixtures_and_they_raise(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m29_on()
    try:
        m29 = _all_outcomes(gate29, th)
    finally:
        _m29_off(token)
    assert sorted(i for i in base if base[i] != m29[i]) == M29_WINDOW
    assert base["I19"] == "UNRESOLVED_INTERVAL"
    assert {i: base[i] for i in M29_WINDOW[1:]} == {i: "FAIL_OSC" for i in M29_WINDOW[1:]}
    assert {i: m29[i] for i in M29_WINDOW} == {i: "RAISE_ValueError" for i in M29_WINDOW}


def test_M29_keeps_the_strict_comparison_when_sum_lo_equals_three_times_the_lightest_mass(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    # sum_lo is exactly 3 x 0.0225 = 0.0675 in both calls: the strict comparison passes, so neither guard raises under M29
    cases = {
        "interval": lambda: rp.classify_interval("NO", "LCDM", "0.0675", "0.0800", "0.0225", th),
        "joint": lambda: rp.classify_joint("NO", "LCDM", "0.0675", "0.0800", "0.0225", "0.0300", th=th),
    }
    base = {k: f() for k, f in cases.items()}
    token = _m29_on()
    try:
        m29 = {k: f() for k, f in cases.items()}
    finally:
        _m29_off(token)
    assert m29 == base


def test_M29_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M29")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M29_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M29_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # the printed-bound line is the baseline's own, not a kill
    assert sorted(line.split(":", 1)[0] for line in fails["T23"]) == ["I33", "I35", "I36", "I36", "I37", "I37"]
    assert sorted(line.split(":", 1)[0] for line in fails["T24"]) == ["I19"]
    t28 = fails["T28"]
    assert sorted(line.split(":", 1)[0] for line in t28 if line.startswith(("I35:", "I37:", "I42:"))) == ["I35", "I37", "I42"]
    assert any(line.startswith("the guard on lightest_hi changes ['I06']") for line in t28)
    assert rp._SUM_LO_3X.get() is False          # run_checks resets the switch


def test_M29_leaves_T21_T34_and_the_sum_only_floors_and_the_edges_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    fails, under = rp.run_checks(gate28, gate29, "M29")
    assert fails["T21"] == [] and fails["T34"] == []
    assert under["sum_only_floors"] == base["sum_only_floors"]
    assert under["edges"] == base["edges"]


def test_M29_moves_only_the_joints_subregions_and_t23_records_and_leaves_the_reported_record(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M29")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["joints", "subregions", "t23"]
    assert sorted(k for k in base["joints"] if base["joints"][k] != under["joints"][k]) == M29_JOINTS_MOVED
    st_b, st_m = base["subregions"]["straddles"], under["subregions"]["straddles"]
    assert sorted(k for k in st_b if st_b[k] != st_m[k]) == ["I19"]
    assert sorted(k for k in base["subregions"] if k != "straddles" and base["subregions"][k] != under["subregions"][k]) == []
    t_b, t_m = base["t23"]["outcomes"], under["t23"]["outcomes"]
    assert sorted(k for k in t_b if t_b[k] != t_m[k]) == ["I33", "I35", "I36", "I37"]
    assert base["reported"] == under["reported"]
    assert base["partition"] == under["partition"]


# ---------------------------------------------------------------- M31, step (iii) returns UNRESOLVED_BOUNDARY_OR_STRADDLE (D116)

# calcite #10889 clears D115 at 2b74a20d and proceeds to M31 alone, in gate order: where the point dispositions at sum_lo and sum_hi
# differ, step (iii) of classify_interval returns UNRESOLVED_BOUNDARY_OR_STRADDLE, a label the gate names as a defect, not
# UNRESOLVED_INTERVAL. Both returns of that clause change (the base return and its M18 copy). Agreeing endpoints, steps (i) and (ii)
# and the joint rule are unchanged. The gate's structured M31 list names I02, I13 and I41 (design_gate_v2_9.json lines 530 to 534).
# Measured on 2b74a20d plus this change: five label flips, each from UNRESOLVED_INTERVAL. Three are the frozen list. I24 and I30 are
# beyond it: they straddle the central floor and reach step (iii) on the base path, with MARGINAL_OSC and SURVIVES_OSC_LCDM endpoints,
# and M27's central check intercepts them only under its own switch. The measured kill set is T17 (I02 and I13) and T24 (I24 and I30).
# I41 flips, but no check reads its label (the D77 and D82 open list). The records that move are the interval record (I02 and I13)
# and the straddle record (I24 and I30). The box-floor and box-edge straddles keep UNRESOLVED_INTERVAL: they return at step (ii).
M31_FROZEN = ["I02", "I13", "I41"]
M31_BEYOND = ["I24", "I30"]
M31_FLIPS = ["I02", "I13", "I24", "I30", "I41"]
M31_KEEP = ["I05", "I11", "I12", "I14", "I19", "I21", "I27", "I43"]   # the step (ii) straddles of a box edge or box floor
M31_KILLS = ["T17", "T24"]
M31_INTERVAL_MOVED = ["I02", "I13"]


def _m31_on():
    return rp._STEP3_BOUNDARY_LABEL.set(True)


def _m31_off(token):
    rp._STEP3_BOUNDARY_LABEL.reset(token)


def test_M31_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._STEP3_BOUNDARY_LABEL.get() is False
    token = _m31_on()
    try:
        assert rp._STEP3_BOUNDARY_LABEL.get() is True
        assert rp._SUM_LO_3X.get() is False and rp._SUM_STRADDLE_LABEL.get() is False   # M31 leaves the other switches alone
    finally:
        _m31_off(token)
    assert rp._STEP3_BOUNDARY_LABEL.get() is False


def test_M31_flips_exactly_the_five_step_iii_fixtures_and_three_of_them_are_the_frozen_list(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m31_on()
    try:
        m31 = _all_outcomes(gate29, th)
    finally:
        _m31_off(token)
    assert sorted(i for i in base if base[i] != m31[i]) == M31_FLIPS
    assert [i for i in M31_FLIPS if i in M31_FROZEN] == M31_FROZEN
    assert [i for i in M31_FLIPS if i not in M31_FROZEN] == M31_BEYOND
    assert {i: base[i] for i in M31_FLIPS} == {i: "UNRESOLVED_INTERVAL" for i in M31_FLIPS}
    assert {i: m31[i] for i in M31_FLIPS} == {i: "UNRESOLVED_BOUNDARY_OR_STRADDLE" for i in M31_FLIPS}


def test_M31_each_flip_has_differing_endpoints_and_I24_and_I30_straddle_the_central_floor(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    for fid in M31_FLIPS:
        fx = by[fid]
        assert fx["kind"] == "interval", fid
        ordering, cosmology = rp.dispatch_ordering(fx["ordering"]), rp.dispatch_cosmology(fx["cosmology"])
        lightest = None if fx["lightest_eV"] is None else rp.dec_fraction(fx["lightest_eV"])
        lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        assert rp.label(lo, ordering, lightest, th, cosmology) != rp.label(hi, ordering, lightest, th, cosmology), fid
    for fid in M31_BEYOND:
        fx = by[fid]
        assert fx["lightest_eV"] is None, fid                                    # a sum-only interval
        lo, hi = rp.dec_fraction(fx["sum_lo_eV"]), rp.dec_fraction(fx["sum_hi_eV"])
        _, central = _sum_only_floors(fx)
        assert rp.box_sign(lo, central) < 0 <= rp.box_sign(hi, central), fid     # the central floor is crossed
        ordering, cosmology = rp.dispatch_ordering(fx["ordering"]), rp.dispatch_cosmology(fx["cosmology"])
        ends = {rp.label(lo, ordering, None, th, cosmology), rp.label(hi, ordering, None, th, cosmology)}
        assert ends == {"MARGINAL_OSC", "SURVIVES_OSC_LCDM"}, fid


def test_M31_keeps_the_box_floor_and_box_edge_straddles_on_UNRESOLVED_INTERVAL(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m31_on()
    try:
        m31 = _all_outcomes(gate29, th)
    finally:
        _m31_off(token)
    assert {i: base[i] for i in M31_KEEP} == {i: "UNRESOLVED_INTERVAL" for i in M31_KEEP}
    assert {i: m31[i] for i in M31_KEEP} == {i: "UNRESOLVED_INTERVAL" for i in M31_KEEP}


def test_M31_with_M27_on_the_central_straddles_take_the_straddle_label_and_the_step_iii_disagreements_keep_M31(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    token27 = _m27_on()
    try:
        token31 = _m31_on()
        try:
            both = {fid: rp.interval_outcome(by[fid], th)[0] for fid in M31_BEYOND + ["I02", "I13"]}
        finally:
            _m31_off(token31)
    finally:
        _m27_off(token27)
    assert both == {"I02": "UNRESOLVED_BOUNDARY_OR_STRADDLE", "I13": "UNRESOLVED_BOUNDARY_OR_STRADDLE",
                    "I24": "UNRESOLVED_INTERVAL_STRADDLE", "I30": "UNRESOLVED_INTERVAL_STRADDLE"}


def test_M31_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M31")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M31_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M31_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert sorted(line.split(":", 1)[0] for line in fails["T17"]) == M31_INTERVAL_MOVED
    assert sorted(line.split(":", 1)[0] for line in fails["T24"]) == M31_BEYOND
    assert rp._STEP3_BOUNDARY_LABEL.get() is False  # run_checks resets the switch


def test_M31_flips_I41_and_no_run_check_reads_its_label(gates):
    """I41 is UNRESOLVED_INTERVAL on the gate and UNRESOLVED_BOUNDARY_OR_STRADDLE under M31, the gate's frozen M31 list, but no
    run_checks check reads its label: T17 covers I01 to I18, T24 the ten straddles, and T28 the joints and I38. Its label is pinned
    only by the T25 test under M15 (the open list of D77 and D82). This control records that gap and leaves the checks as they are."""
    gate28, gate29 = gates
    th = rp.thresholds(gate29)
    i41 = next(fx for fx in gate29["interval_fixtures"] if fx["id"] == "I41")
    assert rp.interval_outcome(i41, th)[0] == "UNRESOLVED_INTERVAL"
    token = _m31_on()
    try:
        assert rp.interval_outcome(i41, th)[0] == "UNRESOLVED_BOUNDARY_OR_STRADDLE"
    finally:
        _m31_off(token)
    fails, _ = rp.run_checks(gate28, gate29, "M31")
    assert "I41" not in {item.split(":")[0] for items in fails.values() for item in items}


def test_M31_leaves_T21_T34_and_the_sum_only_floors_and_the_edges_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    fails, under = rp.run_checks(gate28, gate29, "M31")
    assert fails["T21"] == [] and fails["T34"] == []
    assert under["sum_only_floors"] == base["sum_only_floors"]
    assert under["edges"] == base["edges"]


def test_M31_moves_only_the_interval_and_straddle_records_and_leaves_the_joints_and_the_reported_record(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M31")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["intervals", "subregions"]
    assert sorted(k for k in base["intervals"] if base["intervals"][k] != under["intervals"][k]) == M31_INTERVAL_MOVED
    st_b, st_m = base["subregions"]["straddles"], under["subregions"]["straddles"]
    assert sorted(k for k in st_b if st_b[k] != st_m[k]) == M31_BEYOND
    assert sorted(k for k in base["subregions"] if k != "straddles" and base["subregions"][k] != under["subregions"][k]) == []
    assert base["joints"] == under["joints"]
    assert base["reported"] == under["reported"]                                 # M30's reporting path is not touched
    assert base["partition"] == under["partition"]


# ---------------------------------------------------------------- M32, the malformed bound checks return UNRESOLVED_INTERVAL (D117)

# calcite #11026 clears M31 at fab79c12 and proceeds to M32 alone, in gate order, with M34 held for review: where the bounds are
# malformed, the checks return UNRESOLVED_INTERVAL instead of raising ValueError. These are reversed sum bounds in either route, and a
# missing or reversed lightest bound in the joint route. Scalar validation, the point rule, the exact 3x guards and every well-formed
# path are unchanged. The gate's structured M32 list names I38, I39 and I40 (design_gate_v2_9.json lines 535 to 539). Measured on
# fab79c12 plus this change: exactly those three flip, each from RAISE_ValueError to UNRESOLVED_INTERVAL. I18 keeps its joint 3x raise
# and B16 its point 3x raise. In the T6 battery only the row "sum_lo above sum_hi" changes. The measured kill set is T6 and T28 (the
# I38, I39 and I40 lines of T28). The only record that moves is the joints record: the label, M34_label and reason of those entries.
M32_FLIPS = ["I38", "I39", "I40"]
M32_ROW = "sum_lo above sum_hi"
M32_KILLS = ["T28", "T6"]
M32_JOINT_FIELDS = ["M34_label", "label", "reason"]


def _m32_on():
    return rp._MALFORMED_UNRESOLVED.set(True)


def _m32_off(token):
    rp._MALFORMED_UNRESOLVED.reset(token)


def test_M32_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._MALFORMED_UNRESOLVED.get() is False
    token = _m32_on()
    try:
        assert rp._MALFORMED_UNRESOLVED.get() is True
        assert rp._STEP3_BOUNDARY_LABEL.get() is False and rp._SUM_LO_3X.get() is False   # M32 leaves the other switches alone
    finally:
        _m32_off(token)
    assert rp._MALFORMED_UNRESOLVED.get() is False


def test_M32_flips_exactly_I38_I39_and_I40_from_RAISE_ValueError_to_UNRESOLVED_INTERVAL(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m32_on()
    try:
        m32 = _all_outcomes(gate29, th)
    finally:
        _m32_off(token)
    assert sorted(i for i in base if base[i] != m32[i]) == M32_FLIPS
    assert {i: base[i] for i in M32_FLIPS} == {i: rp.RAISE for i in M32_FLIPS}
    assert {i: m32[i] for i in M32_FLIPS} == {i: "UNRESOLVED_INTERVAL" for i in M32_FLIPS}


def test_M32_each_flip_is_a_malformed_bound_and_the_controls_I18_and_B16_keep_their_raises(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    pts = {p["id"]: p for p in gate29["box_fixtures"]}

    def interval_result(fid):
        fx = by[fid]
        if fx["kind"] == "joint":
            return tuple(rp.joint_outcome(fx, th=th))
        return tuple(rp.interval_outcome(fx, th))

    def point_result(pid):
        try:
            return tuple(rp.point_outcome(pts[pid], th))
        except ValueError as err:
            return (rp.RAISE, str(err))

    ids = M32_FLIPS + ["I18"]
    base = {fid: interval_result(fid) for fid in ids}
    base_b16 = point_result("B16")
    assert base == {"I38": (rp.RAISE, "sum_lo above sum_hi"),
                    "I39": (rp.RAISE, "lightest_lo above lightest_hi"),
                    "I40": (rp.RAISE, "missing lightest bound"),
                    "I18": (rp.RAISE, "3x guard on lightest_lo")}
    assert base_b16 == (rp.RAISE, "3x guard: sum below 3 x lightest")
    token = _m32_on()
    try:
        m32 = {fid: interval_result(fid) for fid in ids}
        m32_b16 = point_result("B16")
    finally:
        _m32_off(token)
    assert m32 == {"I38": ("UNRESOLVED_INTERVAL", None), "I39": ("UNRESOLVED_INTERVAL", None),
                   "I40": ("UNRESOLVED_INTERVAL", None), "I18": (rp.RAISE, "3x guard on lightest_lo")}
    assert m32_b16 == (rp.RAISE, "3x guard: sum below 3 x lightest")


def test_M32_changes_only_the_sum_bounds_row_of_the_T6_battery_and_every_other_row_still_raises(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    rows = rp.t6_battery(th)

    def result(call):
        try:
            return ("returned", call())
        except (TypeError, ValueError) as err:
            return ("raised", type(err).__name__, str(err))

    names = [name for name, _, _, _ in rows]
    base = {name: result(call) for name, call, _, _ in rows}
    token = _m32_on()
    try:
        m32 = {name: result(call) for name, call, _, _ in rows}
    finally:
        _m32_off(token)
    assert [n for n in names if base[n] != m32[n]] == [M32_ROW]
    assert base[M32_ROW] == ("raised", "ValueError", "sum_lo above sum_hi")
    assert m32[M32_ROW] == ("returned", "UNRESOLVED_INTERVAL")
    assert all(m32[n][0] == "raised" for n in names if n != M32_ROW)     # scalar validation and the 3x guards still raise


def test_M32_fails_the_measured_kill_set_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M32")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M32_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M32_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert fails["T6"] == ["sum_lo above sum_hi: no exception, the gate expects ValueError"]
    assert sorted(line.split(":", 1)[0] for line in fails["T28"]) == M32_FLIPS
    assert rp._MALFORMED_UNRESOLVED.get() is False  # run_checks resets the switch


def test_M32_leaves_T21_T34_and_the_sum_only_floors_and_the_edges_unchanged(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    fails, under = rp.run_checks(gate28, gate29, "M32")
    assert fails["T21"] == [] and fails["T34"] == []
    assert under["sum_only_floors"] == base["sum_only_floors"]
    assert under["edges"] == base["edges"]


def test_M32_moves_only_the_joints_record_and_only_three_fields_of_I38_I39_and_I40(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M32")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["joints"]
    assert sorted(k for k in base["joints"] if base["joints"][k] != under["joints"][k]) == M32_FLIPS
    for fid in M32_FLIPS:
        b, m = base["joints"][fid], under["joints"][fid]
        assert sorted(f for f in b if b[f] != m[f]) == M32_JOINT_FIELDS, fid
        assert (b["label"], m["label"], m["M34_label"], m["reason"]) == (
            rp.RAISE, "UNRESOLVED_INTERVAL", "UNRESOLVED_INTERVAL", None), fid
    assert base["intervals"] == under["intervals"]
    assert base["subregions"] == under["subregions"]
    assert base["reported"] == under["reported"]
    assert base["partition"] == under["partition"]


# ---------------------------------------------------------------- M34, the joint 3x guard reads lightest_hi for the default bound (D118)

# calcite #11196 rules that M34 runs alone on D117 64e442b2, as an operand-only change: the default joint 3x guard reads lightest_hi
# where it read lightest_lo. The diagnostic text keeps guard_bound, and the explicit guard_bound "hi" control is unchanged, so under
# the mutant the default and the control agree. Measured on 64e442b2 plus this change: exactly one fixture flips, I42, from FAIL_OSC to
# RAISE_ValueError with the text "3x guard on lightest_lo". I18, I34 and B16 keep their raises, the T6 battery is unchanged, and T28
# fails on two lines: the I42 mismatch and an empty changed set. The only record that moves is the joints record, for the label and
# reason of I42. M34 adds no check.
M34_FLIPS = ["I42"]
M34_KILLS = ["T28"]
M34_JOINT_FIELDS = ["label", "reason"]
M34_T28_LINES = ["I42: classify_joint gives RAISE_ValueError, the gate expects FAIL_OSC",
                 "the guard on lightest_hi changes [], the gate names I42 only"]


def _m34_on():
    return rp._JOINT_GUARD_HI.set(True)


def _m34_off(token):
    rp._JOINT_GUARD_HI.reset(token)


def test_M34_the_switch_is_off_outside_a_run_and_on_only_inside_one(gates):
    assert rp._JOINT_GUARD_HI.get() is False
    token = _m34_on()
    try:
        assert rp._JOINT_GUARD_HI.get() is True
        assert rp._MALFORMED_UNRESOLVED.get() is False and rp._SUM_LO_3X.get() is False   # M34 leaves the other switches alone
    finally:
        _m34_off(token)
    assert rp._JOINT_GUARD_HI.get() is False


def test_M34_flips_exactly_I42_from_FAIL_OSC_to_RAISE_ValueError(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m34_on()
    try:
        m34 = _all_outcomes(gate29, th)
    finally:
        _m34_off(token)
    assert sorted(i for i in base if base[i] != m34[i]) == M34_FLIPS
    assert base["I42"] == "FAIL_OSC"
    assert m34["I42"] == rp.RAISE


def test_M34_keeps_the_diagnostic_text_the_explicit_hi_control_and_the_I18_and_I34_raises(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    by = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    ids = ["I18", "I34", "I42"]

    def joint(fid, guard_bound="lo"):
        return tuple(rp.joint_outcome(by[fid], guard_bound=guard_bound, th=th))

    base_lo = {fid: joint(fid) for fid in ids}
    base_hi = {fid: joint(fid, "hi") for fid in ids}
    assert base_lo == {"I18": (rp.RAISE, "3x guard on lightest_lo"), "I34": (rp.RAISE, "3x guard on lightest_lo"),
                       "I42": ("FAIL_OSC", None)}
    assert base_hi["I42"] == (rp.RAISE, "3x guard on lightest_hi")
    token = _m34_on()
    try:
        m34_lo = {fid: joint(fid) for fid in ids}
        m34_hi = {fid: joint(fid, "hi") for fid in ids}
    finally:
        _m34_off(token)
    assert m34_lo == {"I18": (rp.RAISE, "3x guard on lightest_lo"), "I34": (rp.RAISE, "3x guard on lightest_lo"),
                      "I42": (rp.RAISE, "3x guard on lightest_lo")}
    assert m34_hi == base_hi                      # the explicit hi control reads lightest_hi under both


def test_M34_fails_the_measured_kill_set_T28_only_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M34")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M34_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M34_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert fails["T28"] == M34_T28_LINES
    assert rp._JOINT_GUARD_HI.get() is False      # run_checks resets the switch


def test_M34_leaves_the_T6_battery_T21_T34_the_sum_only_floors_and_the_edges_unchanged(gates):
    gate28, gate29 = gates
    th = rp.thresholds(gate29)

    def result(call):
        try:
            return ("returned", call())
        except (TypeError, ValueError) as err:
            return ("raised", type(err).__name__, str(err))

    rows = rp.t6_battery(th)
    base = {name: result(call) for name, call, _, _ in rows}
    token = _m34_on()
    try:
        m34 = {name: result(call) for name, call, _, _ in rows}
    finally:
        _m34_off(token)
    assert m34 == base                            # every T6 battery row, the joint 3x guard rows among them, is unchanged
    _, base_rec = rp.run_checks(gate28, gate29)
    fails, under = rp.run_checks(gate28, gate29, "M34")
    assert fails["T21"] == [] and fails["T34"] == []
    assert under["sum_only_floors"] == base_rec["sum_only_floors"]
    assert under["edges"] == base_rec["edges"]


def test_M34_moves_only_the_joints_record_and_only_the_label_and_reason_of_I42(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M34")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == ["joints"]
    assert sorted(k for k in base["joints"] if base["joints"][k] != under["joints"][k]) == M34_FLIPS
    b, m = base["joints"]["I42"], under["joints"]["I42"]
    assert sorted(f for f in b if b[f] != m[f]) == M34_JOINT_FIELDS
    assert (b["label"], b["reason"], m["label"], m["reason"], m["M34_label"]) == (
        "FAIL_OSC", None, rp.RAISE, "3x guard on lightest_lo", rp.RAISE)
    assert base["intervals"] == under["intervals"]
    assert base["subregions"] == under["subregions"]
    assert base["reported"] == under["reported"]
    assert base["partition"] == under["partition"]


# ---------------------------------------------------------------- M35, the decision floors at lightest mass 0 as F60 constants (D119)

# calcite #11434 rules that M35 runs alone on D118 4dc3c0b1, option (a): at lightest mass 0, the min and best floors that box_sign
# reads compare a Fraction sum with the pinned 60-decimal F60 string as an exact constant, not with Rule E. Edge arguments,
# floor_sign, the enclosures, T21, T22, the reporting and the handoff keep Rule E. Measured on 4dc3c0b1 plus this change: four
# fixtures flip, B27 and B29 from FAIL_OSC to MARGINAL_OSC, and B28 and B30 from MARGINAL_OSC to SURVIVES_OSC_LCDM. The only check
# that fails is points, and no record moves. T34_gap_claim fails at the baseline too, so it is not a kill. M35 adds no check.
M35_FLIPS = ["B27", "B28", "B29", "B30"]
M35_KILLS = ["points"]
M35_LINES = ["B27: label MARGINAL_OSC, gate says FAIL_OSC", "B28: label SURVIVES_OSC_LCDM, gate says MARGINAL_OSC",
             "B29: label MARGINAL_OSC, gate says FAIL_OSC", "B30: label SURVIVES_OSC_LCDM, gate says MARGINAL_OSC"]


def _m35_on():
    return rp._F60_DECISION.set(True)


def _m35_off(token):
    rp._F60_DECISION.reset(token)


def test_M35_the_switch_is_off_outside_a_run_and_the_pinned_constants_are_the_gate_strings(gates):
    _, gate29 = gates
    assert rp._F60_DECISION.get() is False
    token = _m35_on()
    try:
        assert rp._F60_DECISION.get() is True
        assert rp._JOINT_GUARD_HI.get() is False and rp._SUM_LO_3X.get() is False   # M35 leaves the other switches alone
    finally:
        _m35_off(token)
    assert rp._F60_DECISION.get() is False
    sd = gate29["derived_expected"]["sum_only_floors_decimal"]
    for ordering in ("NO", "IO"):
        assert rp.SUM_ONLY_F60[(ordering, "min")] == rp.dec_fraction(sd[ordering]["floor_box3"]["F60"])
        assert rp.SUM_ONLY_F60[(ordering, "best")] == rp.dec_fraction(sd[ordering]["floor_central"]["F60"])
        assert gate29["thresholds"][ordering]["floor_box3_report_F60"] == sd[ordering]["floor_box3"]["F60"]
        assert gate29["thresholds"][ordering]["floor_central_report_F60"] == sd[ordering]["floor_central"]["F60"]


def test_M35_the_decision_floor_is_the_constant_only_for_a_fraction_sum_at_lightest_zero_min_or_best(gates):
    s = rp.dec_fraction("0.0578")
    box = rp.box_edge("NO", "min", rp.ZERO)
    central = rp.central_edge("IO")
    assert rp.f60_decision_floor(s, box) is None and rp.f60_decision_floor(s, central) is None   # off outside a run
    token = _m35_on()
    try:
        assert rp.f60_decision_floor(s, box) == rp.SUM_ONLY_F60[("NO", "min")]
        assert rp.f60_decision_floor(s, central) == rp.SUM_ONLY_F60[("IO", "best")]
        assert rp.f60_decision_floor(box, box) is None                                    # an Edge sum keeps Rule E
        assert rp.f60_decision_floor(s, rp.box_edge("NO", "min", rp.dec_fraction("0.01"))) is None   # a fixed-mass edge too
    finally:
        _m35_off(token)


def test_M35_flips_exactly_B27_to_B30_from_FAIL_OSC_and_MARGINAL_OSC(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m35_on()
    try:
        m35 = _all_outcomes(gate29, th)
    finally:
        _m35_off(token)
    assert sorted(i for i in base if base[i] != m35[i]) == M35_FLIPS
    assert (base["B27"], m35["B27"]) == ("FAIL_OSC", "MARGINAL_OSC")
    assert (base["B29"], m35["B29"]) == ("FAIL_OSC", "MARGINAL_OSC")
    assert (base["B28"], m35["B28"]) == ("MARGINAL_OSC", "SURVIVES_OSC_LCDM")
    assert (base["B30"], m35["B30"]) == ("MARGINAL_OSC", "SURVIVES_OSC_LCDM")


def test_M35_keeps_the_raises_and_reasons_of_the_other_points_and_the_flipped_points_have_no_reason(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    pts = {p["id"]: p for p in gate29["box_fixtures"]}
    ids = ["B16", "B25", "B26", "B27", "B28", "B29", "B30"]
    base = {i: rp.point_outcome(pts[i], th) for i in ids}
    token = _m35_on()
    try:
        m35 = {i: rp.point_outcome(pts[i], th) for i in ids}
    finally:
        _m35_off(token)
    assert base["B16"] == m35["B16"] == (rp.RAISE, "3x guard: sum below 3 x lightest")
    assert base["B25"] == m35["B25"] == (rp.RAISE, "3x guard: sum below 3 x lightest")
    assert base["B26"] == m35["B26"] == ("FAIL_OSC", None)
    for i in ("B27", "B28", "B29", "B30"):
        assert m35[i][1] is None


def test_M35_fails_the_measured_kill_set_points_only_and_no_other_check_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M35")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M35_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M35_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert fails["points"] == M35_LINES
    assert rp._F60_DECISION.get() is False        # run_checks resets the switch


def test_M35_leaves_floor_sign_T21_T22_the_edges_and_the_edge_labels_unchanged(gates):
    gate28, gate29 = gates
    th = rp.thresholds(gate29)
    box = rp.box_edge("NO", "min", rp.ZERO)
    f60 = rp.SUM_ONLY_F60[("NO", "min")]
    _, base_rec = rp.run_checks(gate28, gate29)
    base_edge_label = rp.label(box, "NO", None, th)
    fails, under = rp.run_checks(gate28, gate29, "M35")
    assert fails["T21"] == [] and fails["T22"] == []
    for field in ("edges", "sum_only_floors", "reported", "handoff"):
        assert under[field] == base_rec[field], field
    token = _m35_on()
    try:
        assert rp.floor_sign(f60, box) == -1                          # floor_sign stays Rule E: the F60 string lies below the edge
        assert rp.label(box, "NO", None, th) == base_edge_label       # an Edge argument keeps Rule E
    finally:
        _m35_off(token)


def test_M35_moves_no_record_and_its_mutant_entry_is_the_points_kill(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M35")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == []
    assert rp.MUTANTS["M35"][0] == "f60_decision" and rp.KILLED_BY["M35"] == M35_KILLS


# ---------------------------------------------------------------- M36, the blanket survival of in-box survival points (D120)

# calcite #11605 approves D120: M36 alone on D119 52e90d60, with the global label() switch for the M36 run only. The two in-box
# survival branches of label, UNRESOLVED_CONTACT (an exact survival edge, or a lightest contact) and UNRESOLVED_CONVENTION (above the
# survival edge), return SURVIVES_OSC_LCDM for every caller: point and interval endpoints, exact edges and partition probes. The
# guards, the floor and box checks, the DE return and the strict kill are unchanged. Measured: the gate's 18 changed-at-freeze
# fixtures flip, I41 included. The kill set is T17, T24, T31_partition, T32, T33, points and rows; T32 and T33 each see an NO S_max
# edge flip, at 0.0225 and 0.022 eV. The changed blocks are edges, intervals, partition and subregions. T34_gap_claim fails at the
# baseline too, so it is not a kill. No check is added. I41 is read by no runner check, so a direct outcome assertion captures it.
M36_FLIPS = ["B03", "B11", "B13", "I02", "I13", "I17", "I41", "I43.p5", "I43.p6", "I43.p7", "I43.p8",
             "R06", "R07", "R08", "R12", "R18", "R19", "R20"]
M36_KILLS = ["T17", "T24", "T31_partition", "T32", "T33", "points", "rows"]
M36_BLOCKS = ["edges", "intervals", "partition", "subregions"]


def _m36_on():
    return rp._BLANKET_SURVIVAL.set(True)


def _m36_off(token):
    rp._BLANKET_SURVIVAL.reset(token)


def test_M36_the_switch_is_off_outside_a_run_and_the_branch_mapping_is_the_identity_when_off():
    assert rp._BLANKET_SURVIVAL.get() is False
    assert rp.blanket_survival("UNRESOLVED_CONTACT") == "UNRESOLVED_CONTACT"
    assert rp.blanket_survival("UNRESOLVED_CONVENTION") == "UNRESOLVED_CONVENTION"
    token = _m36_on()
    try:
        assert rp._BLANKET_SURVIVAL.get() is True
        assert rp._F60_DECISION.get() is False and rp._JOINT_GUARD_HI.get() is False   # M36 leaves the other switches alone
        assert rp.blanket_survival("UNRESOLVED_CONTACT") == "SURVIVES_OSC_LCDM"
        assert rp.blanket_survival("UNRESOLVED_CONVENTION") == "SURVIVES_OSC_LCDM"
    finally:
        _m36_off(token)
    assert rp._BLANKET_SURVIVAL.get() is False


def test_M36_maps_the_two_in_box_survival_branches_and_keeps_the_other_returns(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    d = F(1, 10 ** 6)
    e = F(1, 10 ** 9)
    # (name, verdict under the gate, verdict under M36): the sums sit at the survival edge, just above and below it, at the kill
    # sum, and just below the central and box floors at lightest mass 0
    cases = [("survival", "UNRESOLVED_CONTACT", "SURVIVES_OSC_LCDM"),
             ("survival+d", "UNRESOLVED_CONVENTION", "SURVIVES_OSC_LCDM"),
             ("survival-d", "SURVIVES_OSC_LCDM", "SURVIVES_OSC_LCDM"),
             ("kill_sum+d", "KILLED_OSC_95", "KILLED_OSC_95"),
             ("central_floor-e", "MARGINAL_OSC", "MARGINAL_OSC"),
             ("box_floor-e", "FAIL_OSC", "FAIL_OSC")]
    for o in ("NO", "IO"):
        t = th[o]
        sums = {"survival": t["survival"], "survival+d": t["survival"] + d, "survival-d": t["survival"] - d,
                "kill_sum+d": t["kill_sum"] + d, "central_floor-e": rp.SUM_ONLY_F60[(o, "best")] - e,
                "box_floor-e": rp.SUM_ONLY_F60[(o, "min")] - e}
        for name, want_base, want_m36 in cases:
            assert rp.label(sums[name], o, None, th) == want_base, (o, name)
            token = _m36_on()
            try:
                assert rp.label(sums[name], o, None, th) == want_m36, (o, name)
            finally:
                _m36_off(token)
        assert rp.label(t["survival"], o, None, th, cosmology="DE") == "UNRESOLVED_DE"   # DE returns before the two branches
        token = _m36_on()
        try:
            assert rp.label(t["survival"], o, None, th, cosmology="DE") == "UNRESOLVED_DE"
        finally:
            _m36_off(token)


def test_M36_flips_exactly_the_gate_18_fixtures_with_I41_included(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert sorted(gate29["changed_at_freeze_v2_7"]["M36"]) == M36_FLIPS
    assert sorted(gate29["changed_at_freeze_v2_8"]["M36"]) == M36_FLIPS   # the gate's own lists name the same 18 fixtures
    base = _all_outcomes(gate29, th)
    token = _m36_on()
    try:
        m36 = _all_outcomes(gate29, th)
    finally:
        _m36_off(token)
    assert sorted(i for i in base if base[i] != m36[i]) == M36_FLIPS
    assert all(m36[i] == "SURVIVES_OSC_LCDM" for i in M36_FLIPS)


def test_M36_maps_the_convention_point_B03_and_the_lightest_contacts_B11_and_B13(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    pts = {p["id"]: p for p in gate29["box_fixtures"]}
    ids = ("B03", "B11", "B13")
    base = {i: rp.point_outcome(pts[i], th)[0] for i in ids}
    token = _m36_on()
    try:
        m36 = {i: rp.point_outcome(pts[i], th)[0] for i in ids}
    finally:
        _m36_off(token)
    assert base == {"B03": "UNRESOLVED_CONVENTION", "B11": "UNRESOLVED_CONTACT", "B13": "UNRESOLVED_CONTACT"}
    assert m36 == {"B03": "SURVIVES_OSC_LCDM", "B11": "SURVIVES_OSC_LCDM", "B13": "SURVIVES_OSC_LCDM"}


def test_M36_captures_I41_by_a_direct_outcome_assertion_because_no_runner_check_reads_it(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fx = next(f for f in gate29["interval_fixtures"] if f["id"] == "I41")
    assert rp.interval_outcome(fx, th)[0] == "UNRESOLVED_INTERVAL"
    token = _m36_on()
    try:
        assert rp.interval_outcome(fx, th)[0] == "SURVIVES_OSC_LCDM"
    finally:
        _m36_off(token)
    assert rp.interval_outcome(fx, th)[0] == "UNRESOLVED_INTERVAL"


def test_M36_fails_the_measured_kill_set_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M36")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M36_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M36_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert fails["T32"] == ["S_max(NO, 0.0225): edge label SURVIVES_OSC_LCDM, gate says UNRESOLVED_CONVENTION"]
    assert fails["T33"] == ["S_max(NO, 0.022): edge label SURVIVES_OSC_LCDM, gate says UNRESOLVED_CONVENTION"]
    assert rp._BLANKET_SURVIVAL.get() is False    # run_checks resets the switch


def test_M36_changes_only_the_edges_intervals_partition_and_subregion_blocks_and_its_mutant_entry_is_the_kill_set(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M36")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == M36_BLOCKS
    assert rp.MUTANTS["M36"][0] == "blanket_survival" and rp.KILLED_BY["M36"] == M36_KILLS


# ---------------------------------------------------------------- M37, the upper box edge untested in label (D121)

# calcite #11710 approves D121: M37 alone on D120 58ce09ef, with the global run-local label() switch. Only the strictly above-S_max
# rejection of label's fixed-mass box step (c_hi > 0) is suppressed. The lower-edge rejection, the open-edge control, the sum-only
# floor, the input and 3x guards, the later cosmology and kill logic, and the interval classifier's own rejection and straddle
# comparisons are unchanged. Measured: the gate's six changed-at-freeze fixtures flip (B10 to KILLED_OSC_95, B14 to UNRESOLVED_DE,
# and B04, B08, I43.p9 and I43.p10 to UNRESOLVED_CONVENTION). The kill set is T24, T31_partition, T32, T33 and points. T32 and T33
# each see an S_max outside neighbour flip, at NO 0.0225, NO 0.022 and IO 0.0225 eV; the gate's T32 and T33 lists do not name M37,
# so these are recorded as measured effects and the gate stays frozen. The changed blocks are edges, partition and subregions.
# T34_gap_claim fails at the baseline too, so it is not a kill. No check is added.
M37_FLIPS = ["B04", "B08", "B10", "B14", "I43.p10", "I43.p9"]
M37_VERDICTS = {"B04": "UNRESOLVED_CONVENTION", "B08": "UNRESOLVED_CONVENTION", "B10": "KILLED_OSC_95", "B14": "UNRESOLVED_DE",
                "I43.p9": "UNRESOLVED_CONVENTION", "I43.p10": "UNRESOLVED_CONVENTION"}
M37_KILLS = ["T24", "T31_partition", "T32", "T33", "points"]
M37_COUNTS = {"T24": 2, "T31_partition": 5, "T32": 1, "T33": 2, "points": 6}
M37_BLOCKS = ["edges", "partition", "subregions"]


def _m37_on():
    return rp._UPPER_EDGE_UNTESTED.set(True)


def _m37_off(token):
    rp._UPPER_EDGE_UNTESTED.reset(token)


def test_M37_the_switch_is_off_outside_a_run_and_the_upper_edge_test_is_the_identity_when_off():
    assert rp._UPPER_EDGE_UNTESTED.get() is False
    assert [rp.above_upper_edge(c) for c in (-1, 0, 1)] == [False, False, True]
    token = _m37_on()
    try:
        assert rp._UPPER_EDGE_UNTESTED.get() is True
        assert rp._BLANKET_SURVIVAL.get() is False and rp._F60_DECISION.get() is False   # M37 leaves the other switches alone
        assert [rp.above_upper_edge(c) for c in (-1, 0, 1)] == [False, False, False]
    finally:
        _m37_off(token)
    assert rp._UPPER_EDGE_UNTESTED.get() is False


def test_M37_keeps_the_exact_edges_the_open_edge_control_the_sum_only_floor_and_the_3x_guard(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    lightest = rp.checked_input("lightest", "0.0225")
    for o in ("NO", "IO"):
        lo, hi = rp.box_edge(o, "min", lightest), rp.box_edge(o, "max", lightest)

        def verdicts():
            return (rp.label(lo, o, lightest, th), rp.label(hi, o, lightest, th),
                    rp.label(lo, o, lightest, th, closed=False), rp.label(hi, o, lightest, th, closed=False),
                    rp.label(F(5, 100), o, None, th))

        base = verdicts()
        assert base[2:] == ("FAIL_OSC", "FAIL_OSC", "FAIL_OSC")   # the open edges and the sum-only floor reject, as the gate says
        token = _m37_on()
        try:
            assert verdicts() == base                                # exact edges, open-edge control and sum-only floor are unchanged
            with pytest.raises(ValueError):
                rp.label("0.01", o, "0.0225", th)                    # the 3x guard raises before the box step, under the switch too
        finally:
            _m37_off(token)


def test_M37_flips_exactly_the_gate_six_fixtures_and_gives_each_its_measured_verdict(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert sorted(gate29["changed_at_freeze_v2_7"]["M37"]) == M37_FLIPS
    assert sorted(gate29["changed_at_freeze_v2_8"]["M37"]) == M37_FLIPS   # the gate's own lists name the same six fixtures
    base = _all_outcomes(gate29, th)
    token = _m37_on()
    try:
        m37 = _all_outcomes(gate29, th)
    finally:
        _m37_off(token)
    assert sorted(i for i in base if base[i] != m37[i]) == M37_FLIPS
    assert all(base[i] == "FAIL_OSC" for i in M37_FLIPS)
    assert {i: m37[i] for i in M37_FLIPS} == M37_VERDICTS


def test_M37_fails_the_measured_kill_set_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M37")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M37_KILLS
    assert {k: len(fails[k]) for k in M37_KILLS} == M37_COUNTS
    for name in rp.KILL_CHECKS:
        if name not in M37_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert fails["T32"] == ["S_max(NO, 0.0225): outside neighbour UNRESOLVED_CONVENTION, gate says FAIL_OSC"]
    assert fails["T33"] == ["S_max(NO, 0.022): outside neighbour UNRESOLVED_CONVENTION, gate says FAIL_OSC",
                            "S_max(IO, 0.0225): outside neighbour SURVIVES_OSC_LCDM, gate says FAIL_OSC"]
    assert rp._UPPER_EDGE_UNTESTED.get() is False    # run_checks resets the switch


def test_M37_changes_only_the_edges_partition_and_subregion_blocks_and_its_mutant_entry_is_the_kill_set(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M37")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == M37_BLOCKS
    assert rp.MUTANTS["M37"][0] == "upper_edge_untested" and rp.KILLED_BY["M37"] == M37_KILLS


# ---------------------------------------------------------------- M40, the wholly-outside exits return UNRESOLVED_INTERVAL (D122)

# calcite #11830 approves D122: option B, M40 alone on D121 f0938655, with a run-local switch at the two wholly-outside exits of
# classify_interval and the two hull exits of classify_joint. The equal-bounds delegation, the comparisons, the input and 3x guards, the
# straddle and endpoint logic and M22's separate switch are unchanged, and the explicit M34 guard control still raises. Measured: the
# gate's twelve changed-at-freeze fixtures move from FAIL_OSC to UNRESOLVED_INTERVAL, and no other fixture moves. On the four unequal-bound
# joints (I06, I08, I37 and I42) the move is M22's effect exactly. The kill set is T17 (5), T23 (4) and T28 (5); the changed record blocks
# are intervals, joints and t23. T34_gap_claim fails at the baseline too, so it is not a kill. No check is added.
M40_FLIPS = ["I01", "I04", "I06", "I08", "I15", "I20", "I26", "I33", "I35", "I36", "I37", "I42"]
M40_JOINT_FLIPS = ["I06", "I08", "I37", "I42"]
M40_KILLS = ["T17", "T23", "T28"]
M40_COUNTS = {"T17": 5, "T23": 4, "T28": 5}
M40_BLOCKS = ["intervals", "joints", "t23"]


def _m40_on():
    return rp._OUTSIDE_UNRESOLVED.set(True)


def _m40_off(token):
    rp._OUTSIDE_UNRESOLVED.reset(token)


def test_M40_the_switch_is_off_outside_a_run_and_the_exit_label_is_fail_osc_when_off():
    assert rp._OUTSIDE_UNRESOLVED.get() is False
    assert rp.outside_exit_label() == "FAIL_OSC"
    token = _m40_on()
    try:
        assert rp._OUTSIDE_UNRESOLVED.get() is True
        assert rp.outside_exit_label() == "UNRESOLVED_INTERVAL"
        assert rp._UPPER_EDGE_UNTESTED.get() is False and rp._JOINT_HULL_OFF.get() is False   # M40 leaves the other switches alone
    finally:
        _m40_off(token)
    assert rp._OUTSIDE_UNRESOLVED.get() is False


def test_M40_keeps_the_straddles_the_points_the_input_and_3x_guards_and_the_m34_control(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    points = {p["id"]: p for p in gate29["box_fixtures"]}
    base_points = {i: rp.point_outcome(p, th)[0] for i, p in points.items()}
    token = _m40_on()
    try:
        assert {i: rp.point_outcome(p, th)[0] for i, p in points.items()} == base_points   # points never reach the exits
        assert rp.interval_outcome(fixtures["I05"], th)[0] == "UNRESOLVED_INTERVAL"        # a straddle keeps its own label
        assert rp.joint_outcome(fixtures["I42"], guard_bound="hi", th=th)[0] == rp.RAISE  # the M34 control still raises
        with pytest.raises(ValueError):
            rp.classify_interval("NO", "LCDM", "0.04", "0.05", "0.0225", th)              # the 3x guard raises before the exits
    finally:
        _m40_off(token)


def test_M40_flips_exactly_the_gate_twelve_fixtures_and_its_joints_are_the_m22_flips(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert sorted(gate29["changed_at_freeze_v2_8"]["M40"]) == M40_FLIPS   # the gate's own list names the same twelve fixtures
    base = _all_outcomes(gate29, th)
    token = _m40_on()
    try:
        m40 = _all_outcomes(gate29, th)
    finally:
        _m40_off(token)
    assert sorted(i for i in base if base[i] != m40[i]) == M40_FLIPS
    assert all(base[i] == "FAIL_OSC" and m40[i] == "UNRESOLVED_INTERVAL" for i in M40_FLIPS)
    hull_token = rp._JOINT_HULL_OFF.set(True)   # M22's joints, measured with its own switch
    try:
        m22 = _all_outcomes(gate29, th)
    finally:
        rp._JOINT_HULL_OFF.reset(hull_token)
    assert sorted(i for i in base if base[i] != m22[i]) == M40_JOINT_FLIPS   # M22 flips the four unequal-bound joints and nothing else
    assert {i: m40[i] for i in M40_JOINT_FLIPS} == {i: m22[i] for i in M40_JOINT_FLIPS}


def test_M40_fails_the_measured_kill_set_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M40")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M40_KILLS
    assert {k: len(fails[k]) for k in M40_KILLS} == M40_COUNTS
    for name in rp.KILL_CHECKS:
        if name not in M40_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert fails["T17"][:2] == ["I01: the rule gives UNRESOLVED_INTERVAL, the gate expects FAIL_OSC",
                                "I04: the rule gives UNRESOLVED_INTERVAL, the gate expects FAIL_OSC"]
    assert fails["T28"][:2] == ["I06: classify_joint gives UNRESOLVED_INTERVAL, the gate expects FAIL_OSC",
                                "I08: classify_joint gives UNRESOLVED_INTERVAL, the gate expects FAIL_OSC"]
    assert rp._OUTSIDE_UNRESOLVED.get() is False   # run_checks resets the switch


def test_M40_changes_only_the_interval_joint_and_t23_blocks_and_its_mutant_entry_is_the_kill_set(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M40")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == M40_BLOCKS
    assert rp.MUTANTS["M40"][0] == "outside_unresolved" and rp.KILLED_BY["M40"] == M40_KILLS


# ---------------------------------------------------------------- M41, the fixed-lightest straddle raw label (D123)

# The gate's M41 line (v2.8, D51): an interval of rules.interval step (ii) at a fixed lightest mass, with a box edge inside it, returns
# the AMD-07 raw label UNRESOLVED_BOUNDARY_OR_STRADDLE instead of UNRESOLVED_INTERVAL. calcite #11894 approves option A on D122 07708fa5,
# M41 alone: a run-local switch at the step (ii) straddle return of classify_interval, labelled only when lightest is not None. Measured:
# the gate's five changed-at-freeze fixtures I05, I11, I12, I19 and I43 move from UNRESOLVED_INTERVAL to UNRESOLVED_BOUNDARY_OR_STRADDLE,
# and no other fixture moves. The sum-only straddles I14, I21 and I27 keep UNRESOLVED_INTERVAL; option B would move them, and it was not
# approved. The kill set is T17 (3) and T24 (5); the changed record blocks are intervals (I05, I11, I12) and subregions (the straddles
# I05, I11, I12, I19 and I43). T34_gap_claim fails at the baseline too, so it is not a kill. No check is added.
M41_FLIPS = ["I05", "I11", "I12", "I19", "I43"]
M41_KILLS = ["T17", "T24"]
M41_COUNTS = {"T17": 3, "T24": 5}
M41_BLOCKS = ["intervals", "subregions"]


def _m41_on():
    return rp._RAW_BOUNDARY_STRADDLE.set(True)


def _m41_off(token):
    rp._RAW_BOUNDARY_STRADDLE.reset(token)


def test_M41_the_switch_is_off_outside_a_run_and_the_fixed_lightest_straddle_keeps_its_label_when_off(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    assert rp._RAW_BOUNDARY_STRADDLE.get() is False
    assert rp.interval_outcome(fixtures["I05"], th)[0] == "UNRESOLVED_INTERVAL"
    token = _m41_on()
    try:
        assert rp._RAW_BOUNDARY_STRADDLE.get() is True
        assert rp.interval_outcome(fixtures["I05"], th)[0] == "UNRESOLVED_BOUNDARY_OR_STRADDLE"
        assert rp._OUTSIDE_UNRESOLVED.get() is False and rp._STEP3_BOUNDARY_LABEL.get() is False   # M41 leaves the other switches alone
    finally:
        _m41_off(token)
    assert rp._RAW_BOUNDARY_STRADDLE.get() is False


def test_M41_keeps_the_sum_only_straddles_the_outside_exits_the_points_and_the_3x_and_m34_guards(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fixtures = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    points = {p["id"]: p for p in gate29["box_fixtures"]}
    base_points = {i: rp.point_outcome(p, th)[0] for i, p in points.items()}
    token = _m41_on()
    try:
        assert {i: rp.point_outcome(p, th)[0] for i, p in points.items()} == base_points   # points never reach the straddle return
        for fid in ("I14", "I21", "I27"):                                                   # sum-only straddles: lightest None, label kept
            assert rp.interval_outcome(fixtures[fid], th)[0] == "UNRESOLVED_INTERVAL", fid
        assert rp.interval_outcome(fixtures["I01"], th)[0] == "FAIL_OSC"                  # wholly outside stays FAIL_OSC
        assert rp.joint_outcome(fixtures["I42"], guard_bound="hi", th=th)[0] == rp.RAISE  # the M34 control still raises
        with pytest.raises(ValueError):
            rp.classify_interval("NO", "LCDM", "0.04", "0.05", "0.0225", th)              # the 3x guard raises before the straddle return
    finally:
        _m41_off(token)


def test_M41_flips_exactly_the_gate_five_fixtures_and_gives_each_its_measured_verdict(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    assert sorted(gate29["changed_at_freeze_v2_8"]["M41"]) == M41_FLIPS   # the gate's own list names the same five fixtures
    base = _all_outcomes(gate29, th)
    token = _m41_on()
    try:
        m41 = _all_outcomes(gate29, th)
    finally:
        _m41_off(token)
    assert sorted(i for i in base if base[i] != m41[i]) == M41_FLIPS
    assert all(base[i] == "UNRESOLVED_INTERVAL" and m41[i] == "UNRESOLVED_BOUNDARY_OR_STRADDLE" for i in M41_FLIPS)


def test_M41_fails_the_measured_kill_set_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M41")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M41_KILLS
    assert {k: len(fails[k]) for k in M41_KILLS} == M41_COUNTS
    for name in rp.KILL_CHECKS:
        if name not in M41_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]   # T34_gap_claim fails at the baseline too, so it is not a kill
    assert fails["T17"] == [f"{i}: the rule gives UNRESOLVED_BOUNDARY_OR_STRADDLE, the gate expects UNRESOLVED_INTERVAL"
                            for i in ("I05", "I11", "I12")]
    assert fails["T24"] == [f"{i}: the rule gives UNRESOLVED_BOUNDARY_OR_STRADDLE, the gate expects UNRESOLVED_INTERVAL"
                            for i in M41_FLIPS]
    assert rp._RAW_BOUNDARY_STRADDLE.get() is False   # run_checks resets the switch


def test_M41_changes_only_the_interval_and_subregion_blocks_and_its_mutant_entry_is_the_kill_set(gates):
    gate28, gate29 = gates
    _, base = rp.run_checks(gate28, gate29)
    _, under = rp.run_checks(gate28, gate29, "M41")
    assert sorted(k for k in set(base) | set(under) if base.get(k) != under.get(k)) == M41_BLOCKS
    assert sorted(i for i in base["intervals"] if base["intervals"][i] != under["intervals"][i]) == ["I05", "I11", "I12"]
    straddles = base["subregions"]["straddles"]
    assert sorted(i for i in straddles if straddles[i] != under["subregions"]["straddles"][i]) == M41_FLIPS
    assert rp.MUTANTS["M41"][0] == "raw_boundary_straddle" and rp.KILLED_BY["M41"] == M41_KILLS


# ---------------------------------------------------------------- M18, the fixed-lightest box-range checks removed (D100)

# The gate's M18 line is classify_interval with no box-range check, and the endpoints read without the box. calcite #8375
# confirms the #8134 preflight: after the interval validation and the upper 3x guard, a fixed-lightest interval reads its
# endpoints max(sum_lo, 3 x lightest) and sum_hi with the lightest-mass box step off. The sum-only path is unchanged, and
# I35 reaches the rule through its equal-bound delegation. The measured change set is the seven fixtures below, with kills
# T17 3, T24 2 and T28 1. The gate's freeze list (B01, B04, B05, B07, B08, B10, B14, I01, I04, I12) is provenance only.
# D101 (calcite #8499) adds T23 3: I33, I35 and I36 read SURVIVES_OSC_LCDM where the guard expects FAIL_OSC.
M18_KILLS = ["T17", "T23", "T24", "T28"]
M18_FLIPS = ["I01", "I04", "I12", "I19", "I33", "I35", "I36"]


def _m18_on():
    return rp._INTERVAL_BOXFREE.set(True)


def _m18_off(token):
    rp._INTERVAL_BOXFREE.reset(token)


def test_M18_the_switch_is_off_outside_a_run_and_inside_one_the_lower_endpoint_is_three_lightest(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    fx = next(f for f in gate29["interval_fixtures"] if f["id"] == "I36")
    assert rp._INTERVAL_BOXFREE.get() is False
    assert rp.interval_outcome(fx, th)[0] == "FAIL_OSC"                  # the box-range check, outside a run
    token = _m18_on()
    try:
        assert rp.interval_outcome(fx, th)[0] == "SURVIVES_OSC_LCDM"     # the lower endpoint is max(0.06, 0.0675) = 0.0675
        assert rp.classify_interval("NO", "LCDM", F(6, 100), F(8, 100), F(225, 10000), th) == "SURVIVES_OSC_LCDM"
        with pytest.raises(ValueError, match="3x guard"):
            rp.classify_interval("NO", "LCDM", F(6, 100), F(6, 100), F(3, 100), th)    # the upper 3x guard is kept
        with pytest.raises(ValueError, match="sum_lo above sum_hi"):
            rp.classify_interval("NO", "LCDM", F(8, 100), F(6, 100), F(225, 10000), th)   # the validation is kept
    finally:
        _m18_off(token)
    assert rp._INTERVAL_BOXFREE.get() is False


def test_M18_changes_exactly_the_seven_interval_and_joint_labels_and_no_point(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    base = _all_outcomes(gate29, th)
    token = _m18_on()
    try:
        m18 = _all_outcomes(gate29, th)
    finally:
        _m18_off(token)
    assert sorted(i for i in base if base[i] != m18[i]) == sorted(M18_FLIPS)
    assert all(m18[i] == "SURVIVES_OSC_LCDM" for i in M18_FLIPS)


def test_M18_reads_I36_and_I37_without_a_raise_as_T23_requires(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    token = _m18_on()
    try:
        got = _all_outcomes(gate29, th)
    finally:
        _m18_off(token)
    assert not str(got["I36"]).startswith("RAISE") and not str(got["I37"]).startswith("RAISE")


def test_M18_leaves_the_sum_only_path_unchanged(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    cases = [("NO", F(1, 100), F(2, 100)), ("NO", F(6, 100), F(8, 100)), ("IO", F(5, 100), F(12, 100))]
    base = [rp.classify_interval(o, "LCDM", lo, hi, None, th) for o, lo, hi in cases]
    token = _m18_on()
    try:
        got = [rp.classify_interval(o, "LCDM", lo, hi, None, th) for o, lo, hi in cases]
    finally:
        _m18_off(token)
    assert got == base


def test_M18_fails_T17_T23_T24_and_T28_only_and_leaves_the_gate_and_the_switch_unchanged(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M18")
    assert gate29 == before                       # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M18_KILLS
    for name in rp.KILL_CHECKS:
        if name not in M18_KILLS:
            assert fails[name] == [], name
    assert len(fails["T17"]) == 3                 # I01, I04 and I12 among I01 to I18
    assert len(fails["T24"]) == 2                 # the straddles I12 and I19
    assert len(fails["T28"]) == 1                 # I35, the equal-bound joint
    assert len(fails["T23"]) == 3                 # I33, I35 and I36
    assert rp._INTERVAL_BOXFREE.get() is False    # run_checks resets the switch


# ---------------------------------------------------------------- T23, the guard on the eight fixtures (D101)

# The gate's T23 is "B25, B26, I32 to I37 hold exactly; I36 and I37 require no raise when sum_lo < 3 x lightest <= sum_hi
# (M29)". calcite #8499 rules it executable as its own decision. The reference rule gives the eight labels below, each equal
# to its expect field. M17, M18 and M19 each move some of them, and no other mutant moves any of the eight.
T23_EXPECT = {"B25": "RAISE_ValueError", "B26": "FAIL_OSC", "I32": "RAISE_ValueError", "I33": "FAIL_OSC",
              "I34": "RAISE_ValueError", "I35": "FAIL_OSC", "I36": "FAIL_OSC", "I37": "FAIL_OSC"}
T23_PATH = {"B25": "point", "B26": "point", "I32": "interval", "I33": "interval", "I34": "joint", "I35": "joint",
            "I36": "interval", "I37": "joint"}


def test_T23_is_in_the_kill_roster_and_passes_on_the_base_run(gates):
    gate28, gate29 = gates
    assert "T23" in rp.KILL_CHECKS
    fails, _ = rp.run_checks(gate28, gate29)
    assert fails["T23"] == []


def test_T23_the_eight_fixtures_hold_their_expect_values_exactly_on_the_base_run(gates):
    _, gate29 = gates
    fails, record = rp.check_T23(gate29, rp.thresholds(gate29))
    assert fails == []
    assert {k: v["label"] for k, v in record["outcomes"].items()} == T23_EXPECT
    assert {k: v["expect"] for k, v in record["outcomes"].items()} == T23_EXPECT
    assert all(v["holds"] for v in record["outcomes"].values())


def test_T23_reads_each_fixture_through_the_path_its_kind_names(gates):
    _, gate29 = gates
    _, record = rp.check_T23(gate29, rp.thresholds(gate29))
    assert {k: v["path"] for k, v in record["outcomes"].items()} == T23_PATH
    boxes = {p["id"] for p in gate29["box_fixtures"]}
    intervals = {fx["id"]: fx for fx in gate29["interval_fixtures"]}
    for fid, path in T23_PATH.items():
        if path == "point":
            assert fid in boxes, fid
        else:
            assert intervals[fid]["kind"] == path, fid


def test_T23_the_window_holds_on_I36_and_I37_and_neither_raises(gates):
    _, gate29 = gates
    _, record = rp.check_T23(gate29, rp.thresholds(gate29))
    win = record["windows"]
    assert sorted(win) == ["I36", "I37"]
    assert win["I36"]["guard_field"] == "lightest_eV"
    assert win["I37"]["guard_field"] == "lightest_lo_eV"
    for fid in ("I36", "I37"):
        assert (win[fid]["sum_lo_eV"], win[fid]["guard_mass_eV"], win[fid]["sum_hi_eV"]) == ("0.0600", "0.0225", "0.0800")
        assert win[fid]["in_window"] and win[fid]["no_raise"], fid
    assert F(6, 100) < 3 * F(225, 10000) <= F(8, 100)            # the window, by hand: 0.0600 < 0.0675 <= 0.0800


def test_T23_fails_when_a_window_fixture_leaves_the_window_or_raises_and_writes_nothing(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    before = copy.deepcopy(gate29)
    moved = copy.deepcopy(gate29)
    next(f for f in moved["interval_fixtures"] if f["id"] == "I36")["sum_hi_eV"] = "0.0670"   # below 3 x 0.0225 = 0.0675
    next(f for f in moved["interval_fixtures"] if f["id"] == "I37")["sum_lo_eV"] = "0.0700"   # not below 0.0675
    fails, record = rp.check_T23(moved, th)
    assert record["outcomes"]["I36"]["label"] == rp.RAISE          # the 3x guard raises on I36
    assert record["windows"]["I36"]["in_window"] is False
    assert record["windows"]["I37"]["in_window"] is False
    assert any(f.startswith("I36") for f in fails) and any(f.startswith("I37") for f in fails)
    assert gate29 == before                                         # the check reads the gate and writes nothing


def test_T23_each_switch_breaks_exactly_the_fixtures_it_moves_and_no_window_raises(gates):
    _, gate29 = gates
    th = rp.thresholds(gate29)
    for name, switch, broken in (("M17", rp._CORNER_CONSENSUS, ["I37"]),
                                 ("M18", rp._INTERVAL_BOXFREE, ["I33", "I35", "I36"]),
                                 ("M19", rp._POINT_BOXFREE, ["B26"])):
        token = switch.set(True)
        try:
            _, record = rp.check_T23(gate29, th)
        finally:
            switch.reset(token)
        assert sorted(k for k, v in record["outcomes"].items() if not v["holds"]) == broken, name
        assert all(w["in_window"] and w["no_raise"] for w in record["windows"].values()), name
        assert switch.get() is False, name


# ---------------------------------------------------------------- T31_partition, the straddles as a partition (D102)

# Calcite's partition invariant (board 2494, D53) on the v2.8 gate: I19 and I43 are cut at their breakpoints into the cells
# below, each with its verdict. The edges S_min and S_max have no decimal of their own, so each is read at its certified
# 41-place bracket (floor and ceiling). The check is measured per mutant; calcite made it a kill check on #8709 (D104).
PARTITION_CELLS = {
    "I19": [(0, True, 0, True, "FAIL_OSC"), (0, False, 1, False, "FAIL_OSC"), (1, True, 1, True, "SURVIVES_OSC_LCDM"),
            (1, False, 2, False, "SURVIVES_OSC_LCDM"), (2, True, 2, True, "SURVIVES_OSC_LCDM")],
    "I43": [(0, True, 0, True, "FAIL_OSC"), (0, False, 1, False, "FAIL_OSC"), (1, True, 1, True, "SURVIVES_OSC_LCDM"),
            (1, False, 2, False, "SURVIVES_OSC_LCDM"), (2, True, 2, True, "UNRESOLVED_CONTACT"),
            (2, False, 3, False, "UNRESOLVED_CONVENTION"), (3, True, 3, True, "UNRESOLVED_CONVENTION"),
            (3, False, 4, False, "FAIL_OSC"), (4, True, 4, True, "FAIL_OSC")],
}
PARTITION_BRACKETS = {
    "min": ("0.10086914208966330987304629862038733917569", "0.10086914208966330987304629862038733917570"),
    "max": ("0.10225894737214260193995442347856075932398", "0.10225894737214260193995442347856075932399"),
}
# The subregion probes that sit on the two edge brackets, and the one cell each selects.
PARTITION_PROBE_CELLS = {"I19.p2": 1, "I19.p3": 3, "I43.p2": 1, "I43.p3": 3, "I43.p8": 5, "I43.p9": 7}
# The only mutants whose labels move at a breakpoint or a probe, measured at D102, with M20 added at D106 (I19.p2, I43.p2 and
# I43.p9 move under it) and M21 at D107 (its probes I19.p1 to I43.p10 and the outside neighbours of its edges move under it).
# M28 (D114) joins at D114: its non-strict 3x guard raises at I19's lowest breakpoint, 0.0675, which is exactly 3 x lightest.
# M36 (D120) joins: its blanket survival moves the I43 cells and the S_max edge neighbour that the partition check reads.
# M37 (D121) joins: its upper-edge skip moves the S_max ceiling neighbour and the I43 cell 7 verdict that the partition check reads.
# Every other mutant passes this check.
PARTITION_MEASURED_FAILS = ["M1", "M15", "M19", "M2", "M20", "M21", "M28", "M36", "M37", "M4", "M8"]


def _partition_record(gate28, th=None):
    return rp.check_T31_partition(gate28, rp.thresholds(gate28) if th is None else th)


def test_T31_partition_is_a_kill_check_from_D104_and_passes_on_the_base_run(gates):
    gate28, gate29 = gates
    assert "T31_partition" in rp.KILL_CHECKS          # calcite ruled it a kill check on #8709 (D104)
    fails, rec = rp.run_checks(gate28, gate29)
    assert fails["T31_partition"] == []
    assert rec["partition"]["probes"] == PROBE_COUNT == rec["partition"]["probes_holding"]


def test_T31_partition_edge_brackets_are_certified_and_bracket_the_edges_in_decimal(gates):
    gate28, _ = gates
    fails, record = _partition_record(gate28)
    assert fails == []
    for corner, (floor, ceiling) in PARTITION_BRACKETS.items():
        assert (record["edges"][corner]["floor"], record["edges"][corner]["ceiling"]) == (floor, ceiling), corner
        edge = rp.edge_from_ref(_ref(gate28, "S_%s(NO, 0.0225)" % corner))
        assert Decimal(floor) < _decimal_edge(edge) < Decimal(ceiling), corner     # independent of Rule E
    assert record["edges"]["min"]["in_box_side"] == "ceiling"
    assert record["edges"]["min"]["in_box_label"] == "SURVIVES_OSC_LCDM"
    assert record["edges"]["max"]["in_box_side"] == "floor"
    assert record["edges"]["max"]["in_box_label"] == "UNRESOLVED_CONVENTION"
    assert {e["outside_label"] for e in record["edges"].values()} == {"FAIL_OSC"}


def test_T31_partition_cells_are_the_D53_cells_and_each_holds_its_reference_verdict(gates):
    gate28, _ = gates
    _, record = _partition_record(gate28)
    got = {k: [(c["lo"], c["lo_closed"], c["hi"], c["hi_closed"], c["verdict"]) for c in v["cells"]]
           for k, v in record["intervals"].items()}
    assert got == PARTITION_CELLS
    assert all(c["holds"] and c["inside"] for v in record["intervals"].values() for c in v["cells"])
    assert F("0.0675") == 3 * F("0.0225")                  # the lower breakpoint of I19 is the 3x guard
    assert [c["sample"] for c in record["intervals"]["I19"]["cells"] if c["sample"]] == ["0.07", "0.10088"]
    assert [c["sample"] for c in record["intervals"]["I43"]["cells"] if c["sample"]] == ["0.1007", "0.10087", "0.1015", "0.1024"]
    assert [b["reference"] for b in record["intervals"]["I19"]["breakpoints"]] == [
        "FAIL_OSC", "SURVIVES_OSC_LCDM", "SURVIVES_OSC_LCDM"]
    assert [b["reference"] for b in record["intervals"]["I43"]["breakpoints"]] == [
        "FAIL_OSC", "SURVIVES_OSC_LCDM", "UNRESOLVED_CONTACT", "UNRESOLVED_CONVENTION", "FAIL_OSC"]


def test_T31_partition_every_subregion_probe_selects_one_cell_with_its_expect(gates):
    gate28, _ = gates
    _, record = _partition_record(gate28)
    probes = {}
    for v in record["intervals"].values():
        probes.update(v["probes"])
    assert len(probes) == PROBE_COUNT == 14
    assert all(p["holds"] and len(p["cells"]) == 1 for p in probes.values())
    assert {k: probes[k]["cells"] for k in PARTITION_PROBE_CELLS} == {k: [v] for k, v in PARTITION_PROBE_CELLS.items()}


def test_T31_partition_every_single_inclusion_flip_breaks_the_one_cell_rule(gates):
    gate28, _ = gates
    _, record = _partition_record(gate28)
    assert record["intervals"]["I19"]["flips"] == {"total": 7, "caught": 7}
    assert record["intervals"]["I43"]["flips"] == {"total": 13, "caught": 13}
    assert record["flips"] == {"total": 20, "caught": 20}


def test_T31_partition_coverage_rejects_the_hand_made_breaks(gates):
    cells19, cells43 = PARTITION_CELLS["I19"], PARTITION_CELLS["I43"]
    assert rp.partition_coverage_ok(cells19, 3) and rp.partition_coverage_ok(cells43, 5)
    no_point = [c for c in cells19 if c != (0, True, 0, True, "FAIL_OSC")]              # drop the point at 0.0675
    assert not rp.partition_coverage_ok(no_point, 3)
    closed = [(0, True, 1, False, "FAIL_OSC") if c == (0, False, 1, False, "FAIL_OSC") else c for c in cells19]
    assert not rp.partition_coverage_ok(closed, 3)                                       # close the open cell at 0.0675
    no_mid = [c for c in cells43 if c != (2, True, 2, True, "UNRESOLVED_CONTACT")]       # drop the point at 0.101
    assert not rp.partition_coverage_ok(no_mid, 5)


def test_T31_partition_fails_when_an_expect_moves_and_writes_nothing(gates):
    gate28, _ = gates
    th = rp.thresholds(gate28)
    before = copy.deepcopy(gate28)
    moved = copy.deepcopy(gate28)
    next(p for p in moved["subregion_probes"] if p["id"] == "I43.p5")["expect"] = "SURVIVES_OSC_LCDM"    # the point 0.1010
    next(p for p in moved["subregion_probes"] if p["id"] == "I19.p3")["expect"] = "FAIL_OSC"           # the edge ceiling
    fails, _ = rp.check_T31_partition(moved, th)
    assert any(f.startswith("I43: probe I43.p5") for f in fails)
    assert any(f.startswith("I19: probe I19.p3") for f in fails)
    assert gate28 == before                                                             # the check reads and writes nothing


def test_T31_partition_kills_exactly_the_eleven_mutants_it_measures(gates):
    gate28, gate29 = gates
    measured = sorted(m for m in rp.MUTANTS if rp.run_checks(gate28, gate29, m)[0]["T31_partition"])
    assert measured == PARTITION_MEASURED_FAILS
    mutants = rp.build_report()["mutants"]
    assert sorted(m for m in mutants if mutants[m]["T31_partition_fails"]) == PARTITION_MEASURED_FAILS
    assert all(("T31_partition" in mutants[m]["kills"]) == (m in PARTITION_MEASURED_FAILS) for m in mutants)
    assert all(mutants[m]["as_expected"] for m in mutants)


# ---------------------------------------------------------------- M38, M39 and M42, the closure mutants (D79)

@pytest.mark.parametrize("rid", ["NO box3 floor", "S_min(NO, 0.0225)", "S_max(NO, 0.0225)"])
def test_M38_M39_an_open_box_edge_reads_FAIL_at_equality_and_the_closed_one_does_not(gates, rid):
    th = rp.thresholds(gates[1])
    e = rp.edge_from_ref(_ref(gates[1], rid))
    lt = None if e.lightest == 0 else e.lightest
    assert rp.label(e, e.ordering, lt, th) != "FAIL_OSC"
    assert rp.label(e, e.ordering, lt, th, closed=False) == "FAIL_OSC"


@pytest.mark.parametrize("rid", ["NO central floor", "IO central floor"])
def test_M42_a_sum_on_a_central_floor_is_MARGINAL_only_when_the_threshold_is_closed(gates, rid):
    th = rp.thresholds(gates[1])
    e = rp.edge_from_ref(_ref(gates[1], rid))
    assert rp.label(e, e.ordering, None, th) != "MARGINAL_OSC"
    assert rp.label(e, e.ordering, None, th, central_closed=True) == "MARGINAL_OSC"


# ---------------------------------------------------------------- T21, the sum-only floors (D77)

def test_T21_each_floor_bracket_is_certified_by_rule_E(gates):
    _, gate29 = gates
    fails, record = rp.check_T21(gate29)
    assert fails == []
    assert sorted(record["floors"]) == ["IO floor_box3", "IO floor_central", "NO floor_box3", "NO floor_central"]
    for name, floor in record["floors"].items():
        assert floor["sign_F60"] == -1, name
        assert floor["sign_F60_plus_1e-60"] >= 0, name
        assert floor["sign_L24"] == -1, name
        assert floor["sign_H24"] >= 0, name


def test_T21_the_brackets_are_the_high_precision_truncations_without_rule_E(gates):
    _, gate29 = gates
    sd = gate29["derived_expected"]["sum_only_floors_decimal"]
    with localcontext() as ctx:
        ctx.prec = 120
        for ordering in ("NO", "IO"):
            for kind in ("floor_box3", "floor_central"):
                edge = rp.sum_only_edge(ordering, kind)
                root = rp._dec(edge.A).sqrt() + rp._dec(edge.B).sqrt()
                block = sd[ordering][kind]
                assert int(root.scaleb(60)) == int(Decimal(block["F60"]).scaleb(60)), (ordering, kind)
                assert int(root.scaleb(24)) == int(Decimal(block["bracket_24_below"]).scaleb(24)), (ordering, kind)
                width = Decimal(block["bracket_24_above"]) - Decimal(block["bracket_24_below"])
                assert width == Decimal("1e-24"), (ordering, kind)


def test_T21_the_box_and_interval_fixtures_are_the_bracket_points_by_name(gates):
    _, gate29 = gates
    fails, record = rp.check_T21(gate29)
    assert fails == []
    assert len(record["box_fixtures"]) == 8 and len(record["interval_fixtures"]) == 12
    assert record["box_fixtures"]["B17"] == "NO floor_box3 L24"
    assert record["box_fixtures"]["B24"] == "IO floor_central H24"
    assert record["interval_fixtures"]["I20"] == ["NO floor_box3 L24 - 1e-24", "NO floor_box3 L24"]
    assert record["interval_fixtures"]["I22"] == ["NO floor_box3 H24", "NO floor_box3 H24 + 1e-24"]
    assert record["interval_fixtures"]["I31"] == ["IO floor_central H24", "IO floor_central H24 + 1e-24"]


def test_T21_a_tampered_F60_is_caught(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    block = tampered["derived_expected"]["sum_only_floors_decimal"]["NO"]["floor_box3"]
    block["F60"] = block["bracket_24_below"] + "0" * 36     # 60 places, far below F: F60 + 1e-60 is still below F
    fails, _ = rp.check_T21(tampered)
    assert any(f.startswith("NO floor_box3: F60 is not a strict lower bound") for f in fails)


def test_T21_a_bracket_that_does_not_have_L24_below_F_is_caught(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    block = tampered["derived_expected"]["sum_only_floors_decimal"]["IO"]["floor_central"]
    shifted = F(block["bracket_24_below"]) + F(1, 10 ** 24)
    block["bracket_24_below"] = rp.fixed_decimal(shifted, 24)
    block["bracket_24_above"] = rp.fixed_decimal(shifted + F(1, 10 ** 24), 24)
    fails, _ = rp.check_T21(tampered)
    assert any(f.startswith("IO floor_central: the 24-place bracket is not L24 < F <= H24") for f in fails)


def test_T21_a_fixture_that_is_not_its_bracket_point_is_caught(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    box = {fx["id"]: fx for fx in tampered["box_fixtures"]}
    box["B19"]["sum_eV"] = box["B20"]["sum_eV"]             # the upper end where the lower end belongs
    intervals = {fx["id"]: fx for fx in tampered["interval_fixtures"]}
    intervals["I25"]["sum_lo_eV"] = intervals["I24"]["sum_lo_eV"]
    fails, _ = rp.check_T21(tampered)
    assert any(f.startswith("B19:") for f in fails)
    assert any(f.startswith("I25:") for f in fails)


def test_T21_a_missing_interval_fixture_is_caught(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    tampered["interval_fixtures"] = [fx for fx in tampered["interval_fixtures"] if fx["id"] != "I31"]
    fails, _ = rp.check_T21(tampered)
    assert fails == ["I31: missing from interval_fixtures"]


def test_T21_is_a_pass_in_the_slice_run(gates):
    gate28, gate29 = gates
    fails, records = rp.run_checks(gate28, gate29)
    assert fails["T21"] == []
    assert records["sum_only_floors"]["box_fixtures"]["B24"] == "IO floor_central H24"


# ---------------------------------------------------------------- T22, the reported values (D78)

def test_T22_exact_rendering_shows_every_reported_value_as_the_gate_writes_it(gates):
    _, gate29 = gates
    fails, record = rp.check_T22(gate29)
    assert fails == []
    assert record["floors_F60"]["NO floor_box3"] == gate29["thresholds"]["NO"]["floor_box3_report_F60"]
    assert record["floors_F60"]["IO floor_central"] == gate29["thresholds"]["IO"]["floor_central_report_F60"]
    assert len(record["floors_F60"]) == 4 and len(record["thresholds_60"]) == 6 and len(record["box_edges_41"]) == 26


def test_T22_the_certified_truncations_match_high_precision_decimals_without_rule_E(gates):
    with localcontext() as ctx:
        ctx.prec = 120
        for ordering in ("NO", "IO"):
            for kind in ("floor_box3", "floor_central"):
                e = rp.sum_only_edge(ordering, kind)
                root = rp._dec(e.A).sqrt() + rp._dec(e.B).sqrt()
                assert rp.certified_truncation(rp.ZERO, e.A, e.B, 60) == F(int(root.scaleb(60)), 10 ** 60)


def test_T22_the_certified_nearest_values_match_high_precision_rounding_without_rule_E(gates):
    _, gate29 = gates
    table = gate29["derived_expected"]["box_edges_decimal"]
    with localcontext() as ctx:
        ctx.prec = 120
        for ordering in table:
            for lightest_text, corners in table[ordering].items():
                x = rp.dec_fraction(lightest_text)
                for corner_key in corners:
                    e = rp.box_edge(ordering, rp.BOX_CORNERS[corner_key], x)
                    root = rp._dec(e.lightest) + rp._dec(e.A).sqrt() + rp._dec(e.B).sqrt()
                    want = F(int(root.scaleb(41) + Decimal("0.5")), 10 ** 41)
                    assert rp.certified_nearest(e.lightest, e.A, e.B, 41) == want, (ordering, lightest_text, corner_key)


def test_T22_the_binary64_helper_agrees_with_python_binary64_on_sample_values():
    for q in (F(1, 10), F(133, 1000), F(101, 1000), F(3, 7), F(1, 3)):
        assert rp.binary64_value(q) == F(float(q))     # an outside oracle; the lane itself never names binary64 numbers


def test_T22_a_binary64_rendering_is_caught_in_every_category(gates):
    _, gate29 = gates
    fails, record = rp.check_T22(gate29, "binary64")
    assert record["rendering"] == "binary64"
    assert any(f.startswith("NO floor_box3: shown") for f in fails)
    assert any(f.startswith("IO survival_edge: shown") for f in fails)
    assert any(f.startswith("IO 0 S_max: shown") for f in fails)


def test_T22_a_tampered_report_string_in_thresholds_is_caught(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    text = tampered["thresholds"]["NO"]["floor_box3_report_F60"]
    tampered["thresholds"]["NO"]["floor_box3_report_F60"] = text[:-1] + ("2" if text[-1] != "2" else "3")
    fails, _ = rp.check_T22(tampered)
    assert any(f.startswith("NO floor_box3: shown") and "thresholds give" in f for f in fails)


def test_T22_a_tampered_box_edge_string_is_caught(gates):
    _, gate29 = gates
    tampered = copy.deepcopy(gate29)
    corners = tampered["derived_expected"]["box_edges_decimal"]["IO"]["0"]
    text = corners["S_min"]
    corners["S_min"] = text[:-1] + ("0" if text[-1] != "0" else "1")
    fails, _ = rp.check_T22(tampered)
    assert any(f.startswith("IO 0 S_min: shown") for f in fails)


# ---------------------------------------------------------------- T31_handoff, the handoff by reference (D103)

HANDOFF_MEASURED_FAILS = ["M24", "M5"]   # measured at D103 under M5 alone; M24 (D110) also fails it, since the IO edges it rebuilds by reference move


def _handoff(gates):
    return rp.handoff_object(gates[0], gates[1])


def _rec(handoff, gate_name, name):
    return next(r for r in handoff[gate_name] if r["name"] == name)


def test_T31_handoff_is_a_kill_check_from_D105_and_passes_on_the_base_run(gates):
    fails, record = rp.run_checks(gates[0], gates[1])
    assert fails["T31_handoff"] == []
    assert "T31_handoff" in rp.KILL_CHECKS          # calcite ruled it a kill check on #8813 (D105)
    assert record["handoff"] == _handoff(gates)


def test_T31_handoff_carries_each_gate_boundary_by_reference_and_nothing_else(gates):
    gate28, gate29 = gates
    handoff = _handoff(gates)
    assert [r["name"] for r in handoff["design_gate_v2_8.json"]] == [r["id"] for r in gate28["boundary_references"]]
    assert len(handoff["design_gate_v2_8.json"]) == 6 and len(handoff["design_gate_v2_9.json"]) == 9
    for rec in handoff["design_gate_v2_9.json"]:
        ref = next(r for r in gate29["boundary_references"] if r["id"] == rec["name"])
        if rec["rule"] == "rules.box_range":
            assert set(rec) == set(rp.HANDOFF_BOX_KEYS) and rec["inclusion"] == "closed"
            assert ref["in_box_side"].startswith("closed:") and ref["FAIL_side"].startswith("open:")
        else:
            assert set(rec) == set(rp.HANDOFF_FLOOR_KEYS) and rec["kind"] == ref["kind"]
        assert (rec["ordering"], rec["lightest_eV"], rec["corner"]) == (ref["ordering"], ref["lightest_eV"], ref["corner"])


def test_T31_handoff_names_the_two_T31_edges_by_ordering_lightest_corner_and_inclusion(gates):
    named = {r["name"]: r for r in _handoff(gates)["design_gate_v2_8.json"]}
    assert named["S_min(NO, 0.0225)"] == {"name": "S_min(NO, 0.0225)", "rule": "rules.box_range", "ordering": "NO",
                                          "lightest_eV": "0.0225", "corner": "min", "inclusion": "closed"}
    assert named["S_max(NO, 0.0225)"] == {"name": "S_max(NO, 0.0225)", "rule": "rules.box_range", "ordering": "NO",
                                          "lightest_eV": "0.0225", "corner": "max", "inclusion": "closed"}


def test_T31_handoff_record_alone_rebuilds_the_gate_radicands_and_a_certified_bracket(gates):
    gate29 = gates[1]
    for rec in _handoff(gates)["design_gate_v2_9.json"]:
        ref = next(r for r in gate29["boundary_references"] if r["id"] == rec["name"])
        e = rp.edge_from_ref({"id": rec["name"], "corner": rec["corner"], "ordering": rec["ordering"],
                              "lightest_eV": rec["lightest_eV"]})
        texts = ref["radicands_with_x2"] if rp._is_box(ref) else ref["splittings"]
        assert [e.A, e.B] == [F(t) for t in texts]
        assert e.lightest == F(rec["lightest_eV"])
        lo, hi = rp.enclosure(e.lightest, e.A, e.B)
        assert hi - lo == F(1, 10 ** rp.PLACES)
        assert rp.rule_e(lo, e.lightest, e.A, e.B) == -1 and rp.rule_e(hi, e.lightest, e.A, e.B) == 1


def test_T31_handoff_rejects_a_decimal_endpoint_and_a_long_decimal(gates):
    gate28, gate29 = gates
    handoff = copy.deepcopy(_handoff(gates))
    rec = _rec(handoff, "design_gate_v2_9.json", "S_min(NO, 0.0225)")
    e = rp.edge_from_ref(next(r for r in gate29["boundary_references"] if r["id"] == rec["name"]))
    lo, _ = rp.enclosure(e.lightest, e.A, e.B)
    rec["sum_eV"] = rp.fixed_decimal(lo, rp.PLACES)
    fails = rp.check_T31_handoff(handoff, gate28, gate29)
    assert any("not its gate boundary by reference" in f for f in fails)
    assert any("41-place bracket" in f for f in fails)
    handoff = copy.deepcopy(_handoff(gates))
    _rec(handoff, "design_gate_v2_9.json", "S_min(NO, 0.0225)")["lightest_eV"] = "0.10086914208966"
    assert any("13 or more places" in f for f in rp.check_T31_handoff(handoff, gate28, gate29))


def test_T31_handoff_rejects_a_changed_field_and_a_missing_key(gates):
    gate28, gate29 = gates
    base = _handoff(gates)
    for key, value in (("corner", "max"), ("ordering", "IO"), ("lightest_eV", "0.022"), ("inclusion", "open"),
                       ("rule", "rules.interval")):
        handoff = copy.deepcopy(base)
        _rec(handoff, "design_gate_v2_9.json", "S_min(NO, 0.0225)")[key] = value
        assert rp.check_T31_handoff(handoff, gate28, gate29) != [], key
    handoff = copy.deepcopy(base)
    del _rec(handoff, "design_gate_v2_9.json", "S_min(NO, 0.0225)")["inclusion"]
    assert rp.check_T31_handoff(handoff, gate28, gate29) != []


def test_T31_handoff_carries_exactly_the_gate_boundaries(gates):
    gate28, gate29 = gates
    base = _handoff(gates)
    handoff = copy.deepcopy(base)
    handoff["design_gate_v2_9.json"] = [r for r in handoff["design_gate_v2_9.json"] if r["name"] != "S_max(IO, 0.0225)"]
    assert any("exactly its boundaries" in f for f in rp.check_T31_handoff(handoff, gate28, gate29))
    handoff = copy.deepcopy(base)
    handoff["design_gate_v2_8.json"].append(dict(handoff["design_gate_v2_8.json"][0], name="S_min(NO, 0.0226)"))
    assert any("exactly its boundaries" in f for f in rp.check_T31_handoff(handoff, gate28, gate29))
    handoff = copy.deepcopy(base)
    del handoff["design_gate_v2_8.json"]
    assert any("exactly the two gates" in f for f in rp.check_T31_handoff(handoff, gate28, gate29))


def test_T31_handoff_gives_a_shared_boundary_one_record_in_both_gates(gates):
    gate28, gate29 = gates
    changed = copy.deepcopy(gate29)
    next(r for r in changed["boundary_references"] if r["id"] == "S_min(NO, 0.0225)")["rule"] = "rules.box_range (amended)"
    handoff = rp.handoff_object(gate28, changed)
    assert any("two gates give different records" in f for f in rp.check_T31_handoff(handoff, gate28, changed))


def test_T31_handoff_kills_exactly_the_mutant_it_measures(gates):
    gate28, gate29 = gates
    measured = sorted(m for m in rp.MUTANTS if rp.run_checks(gate28, gate29, m)[0]["T31_handoff"])
    assert measured == HANDOFF_MEASURED_FAILS
    mutants = rp.build_report()["mutants"]
    assert sorted(m for m in mutants if mutants[m]["T31_handoff_fails"]) == HANDOFF_MEASURED_FAILS
    assert all(("T31_handoff" in mutants[m]["kills"]) == (m in HANDOFF_MEASURED_FAILS) for m in mutants)
    assert all(mutants[m]["as_expected"] for m in mutants)


# ---------------------------------------------------------------- hygiene

def test_module_has_no_binary64_word():
    source = (HERE / "reproduce_v2.py").read_text(encoding="ascii")
    assert re.search(r"\bfloat\b", source) is None


def test_no_banned_token_anywhere_in_the_lane():
    for path in HERE.rglob("*"):
        if path.is_dir() or "__pycache__" in path.parts or ".pytest_cache" in path.parts:
            continue
        rel = path.relative_to(HERE).as_posix()
        assert BANNED not in rel.lower(), rel
        assert BANNED.encode("ascii") not in path.read_bytes().lower(), rel


# ---------------------------------------------------------------- M14, the non-strict 0.126 and 0.177 eV flags (D124)

# The gate's M14 line (design_gate_v2_9.json, line 1477): the 0.126 and 0.177 eV flags use a non-strict comparison, and the flag
# changes are R24 and R26. calcite #12306 approves option A on D123 5689ee78: M14 alone, a run-local switch that strict_flags reads for
# the two named flags, in both the per-row and the boundary evaluations of check_T14. Measured: T14 alone fails, four times, the
# per-row flags of R24 and R26 and the boundary records of R24 and R26 at 0.126 and 0.177 eV. The baseline T14 is clean and the control
# still names R24 and R26. No check is added, and the gate and the ordinary strict rule are unchanged.
M14_KILLS = ["T14"]
M14_COUNTS = {"T14": 4}
M14_DIAGNOSTICS = [
    "R24 flag_w0wa_desy5_fc_0p126: gate says False, the strict rule gives True",
    "R26 flag_w0wa_fc_0p177: gate says False, the strict rule gives True",
    "R24 flag_w0wa_desy5_fc_0p126 at 0.126: the gate says False, the rule gives True, the table says False",
    "R26 flag_w0wa_fc_0p177 at 0.177: the gate says False, the rule gives True, the table says False",
]
M14_ROSTER = ["M%d" % i for i in range(1, 49)]


def _m14_on():
    return rp._NONSTRICT_FLAGS.set(True)


def _m14_off(token):
    rp._NONSTRICT_FLAGS.reset(token)


def test_M14_the_switch_is_off_outside_a_run_and_the_ordinary_strict_rule_is_unchanged(gates):
    _, gate29 = gates
    th = rp.flag_thresholds(gate29)
    assert rp._NONSTRICT_FLAGS.get() is False
    assert rp.strict_flags(Fraction("0.126"), th)["flag_w0wa_desy5_fc_0p126"] is False   # the ordinary rule: strictly above only
    token = _m14_on()
    try:
        assert rp._NONSTRICT_FLAGS.get() is True
        on = rp.strict_flags(Fraction("0.126"), th)
        assert on["flag_w0wa_desy5_fc_0p126"] is True                                   # the named flag reads >= under M14
        assert on["flag_w0wa_fc_0p177"] is False
        assert rp.strict_flags(Fraction("0.177"), th)["flag_w0wa_fc_0p177"] is True
        for name in th:
            if name not in rp.M14_FLAGS:
                assert on[name] == (Fraction("0.126") > th[name])                       # every other flag keeps the strict rule
    finally:
        _m14_off(token)
    assert rp._NONSTRICT_FLAGS.get() is False
    assert rp.strict_flags(Fraction("0.126"), th)["flag_w0wa_desy5_fc_0p126"] is False


def test_M14_fails_T14_with_exactly_the_four_pinned_diagnostics_and_nothing_else(gates):
    gate28, gate29 = gates
    before = copy.deepcopy(gate29)
    base_fails, _ = rp.run_checks(gate28, gate29)
    fails, _ = rp.run_checks(gate28, gate29, "M14")
    assert gate29 == before                                                              # the mutant writes nothing into the gate
    assert sorted(k for k in rp.KILL_CHECKS if fails[k]) == M14_KILLS
    assert {k: len(fails[k]) for k in M14_KILLS} == M14_COUNTS
    assert fails["T14"] == M14_DIAGNOSTICS
    for name in rp.KILL_CHECKS:
        if name not in M14_KILLS:
            assert fails[name] == [], name
    assert fails["T34_gap_claim"] == base_fails["T34_gap_claim"]                         # T34_gap_claim fails at the baseline too
    assert rp._NONSTRICT_FLAGS.get() is False                                            # run_checks resets the switch


def test_M14_the_baseline_T14_is_clean_and_the_control_still_names_R24_and_R26(gates):
    _, gate29 = gates
    fails, record = rp.check_T14(gate29)
    assert fails == []
    assert record["M14_non_strict_changes"] == [["R24", "flag_w0wa_desy5_fc_0p126"], ["R26", "flag_w0wa_fc_0p177"]]
    assert record["M14_gate_rows"] == rp.M14_GATE_ROWS == ["R24", "R26"]


def test_M14_the_roster_is_the_48_mutations_and_the_record_holds_each_as_expected(gates):
    assert sorted(rp.MUTANTS, key=lambda s: int(s[1:])) == M14_ROSTER
    assert sorted(rp.KILLED_BY, key=lambda s: int(s[1:])) == M14_ROSTER
    assert rp.MUTANTS["M14"][0] == "flag_nonstrict" and rp.KILLED_BY["M14"] == M14_KILLS
    report = rp.build_report()
    assert report["decision"] == "D124" and report["open_in_slice_1"] == []
    assert sorted(report["mutants"], key=lambda s: int(s[1:])) == M14_ROSTER
    assert all(v["as_expected"] for v in report["mutants"].values())
    assert report["mutants"]["M14"]["kills"] == M14_KILLS and report["mutants"]["M14"]["expected"] == M14_KILLS


def test_output_file_is_the_regenerated_report(gates):
    report = rp.build_report()
    want = rp.canonical(report)
    got = (HERE / "results" / "reproduce_v2_slice1.json").read_bytes().decode("ascii")
    assert got == want
