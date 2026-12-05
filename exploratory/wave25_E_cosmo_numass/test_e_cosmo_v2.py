"""Tests for the E-cosmo reproduce step, slice 1 (gate v2.9; decision D57).

Run from this folder, writing no bytecode and no pytest cache:

    PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_e_cosmo_v2.py

Importing reproduce_v2 writes nothing. The cross-checks below use decimal arithmetic at high
precision, which does not depend on Rule E, so a sign error in Rule E cannot hide in both places.
"""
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
        spans, pts = rp.fixture_group(gate29, e.ordering, e.lightest)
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


# ---------------------------------------------------------------- mutants M43 to M48

@pytest.mark.parametrize("mutant, kills", [
    ("M43", ["T34"]), ("M44", ["T34"]), ("M45", ["T34"]),
    ("M46", ["T33"]), ("M47", ["T33"]), ("M48", ["T33"]),
])
def test_mutants_are_killed_by_the_check_the_gate_names(gates, mutant, kills):
    gate28, gate29 = gates
    res, _ = rp.run_checks(gate28, gate29, mutant)
    assert sorted(k for k in rp.KILL_CHECKS if res[k]) == kills


def test_base_run_has_no_kill(gates):
    gate28, gate29 = gates
    res, _ = rp.run_checks(gate28, gate29)
    assert [k for k in rp.KILL_CHECKS if res[k]] == []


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


def test_output_file_is_the_regenerated_report(gates):
    report = rp.build_report()
    want = rp.canonical(report)
    got = (HERE / "results" / "reproduce_v2_slice1.json").read_bytes().decode("ascii")
    assert got == want
