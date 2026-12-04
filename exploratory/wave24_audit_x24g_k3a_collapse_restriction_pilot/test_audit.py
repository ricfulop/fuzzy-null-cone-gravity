"""Hygiene, headline, handoff-mutation and grade-flip tests for the X24G audit."""

import copy
import csv
import hashlib
import json
from pathlib import Path

import pytest

from build_outputs import (DECISIONS, OUT, TASK_SHA256, det_ok, expected_handoff, pairs_24g, pairs_mine,
                           validate_handoff)
from verdict_x import (SEVERITIES, exclusion_verdict, finding_tally, generalized_grade, k3a_verdict,
                       rank_routes, recommendation, strike_count)

HERE = Path(__file__).resolve().parent
TOKEN = (chr(111) + chr(114) + chr(120)).encode()
TEXT_SUFFIXES = {".py", ".md", ".tsv", ".json", ".lean", ".txt"}
HANDOFF = json.loads((HERE / "wave24_handoff.json").read_text())
VERDICTS = json.loads((OUT / "verdicts.json").read_text())


def deliverables():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def strict_json(path):
    def bad(token):
        raise ValueError(f"non-RFC constant {token} in {path}")
    return json.loads(path.read_text(), parse_constant=bad)


def tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# ------------------------------------------------------------------ hygiene
def test_banned_token_absent_everywhere():
    for path in deliverables():
        assert TOKEN not in path.read_bytes().lower(), path
        assert TOKEN.decode() not in path.name.lower(), path


def test_no_control_bytes_in_text_files():
    allowed = {9, 10}
    for path in deliverables():
        if path.suffix in TEXT_SUFFIXES:
            data = path.read_bytes()
            assert not [b for b in data if b < 32 and b not in allowed], path


def test_every_json_is_strict():
    files = [p for p in deliverables() if p.suffix == ".json"]
    assert len(files) >= 20
    for path in files:
        strict_json(path)


def test_no_figures_per_decision_d12_and_no_source_data():
    assert not [p for p in deliverables() if p.suffix in {".png", ".pdf", ".svg"}]
    assert any(d[0] == "D12" and d[1] == "No figure" for d in DECISIONS)
    assert not [p for p in deliverables() if p.suffix in {".gz", ".tar", ".p", ".pkl", ".npz"}]
    rows = tsv(HERE / "sources.tsv")
    assert {r["key"] for r in rows} == {"dkmmr", "mmns"} and all(r["committed"] == "no" for r in rows)


def test_decisions_have_no_duplicate_rows():
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(rows) == len(set(rows))
    ids = [r["id"] for r in tsv(HERE / "decisions.tsv")]
    assert len(ids) == len(set(ids)) >= 10


def test_ledger_respects_light_load_rules():
    rows = tsv(HERE / "compute_ledger.tsv")
    assert rows
    for r in rows:
        assert float(r["load_1min_at_launch"]) <= 16.0, r
        assert r["over_cap"] == "no" and float(r["cpu_s"]) < 1800, r
    assert sum(float(r["cpu_s"]) for r in rows) / 3600 <= 5.0


# ------------------------------------------------------------ handoff
def test_handoff_matches_outputs():
    validate_handoff(HANDOFF)
    assert HANDOFF["task_sha256"] == TASK_SHA256


def _mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value + 0.5
    if isinstance(value, str):
        return value + " (changed)"
    if isinstance(value, dict):
        return {**value, "mutated": 1}
    if isinstance(value, list):
        return value + ["mutated"]
    return "mutated"


@pytest.mark.parametrize("key", sorted(expected_handoff()))
def test_each_handoff_field_mutation_is_caught(key):
    altered = copy.deepcopy(HANDOFF)
    altered[key] = _mutate(altered[key])
    with pytest.raises(ValueError, match=key):
        validate_handoff(altered)


def test_handoff_field_removal_is_caught():
    altered = copy.deepcopy(HANDOFF)
    altered.pop("k3a_verdict")
    with pytest.raises(ValueError):
        validate_handoff(altered)


# --------------------------------------------------------- headline numbers
def test_inventory_agrees_with_24g_on_every_mark():
    cmp_ = strict_json(OUT / "comparison_24g.json")
    t = cmp_["totals"]
    assert t["marks"] == 1804 and t["mismatch_count"] == 0
    for key in ("gram", "rank", "S3", "split", "d_pub", "d_all"):
        assert t[key] == 1804, key
    assert t["histograms_equal"] == 14
    assert HANDOFF["marks_agree_with_24g"] == 1804


def test_every_mark_has_rank_two_and_a_checked_minor():
    summ = strict_json(OUT / "phase_summary.json")
    assert len(summ) == 15 and sum(1 for r in summ if not r["alias_of"]) == 14
    assert all(r["hodge_match"] and r["nonintegral_rays"] == 0 and r["chi_vs_braun_mismatch"] == 0 for r in summ)
    assert all(r["rank_min"] >= 2 and r["inertia_violations"] == 0 and r["kernel_violations"] == 0 for r in summ)
    for path in sorted((OUT / "phases").glob("phase_*.json")):
        for m in strict_json(path)["marks"]:
            assert m["rank"] >= 2 and det_ok(m["minor"])


def test_sample_has_100_random_plus_extremal_marks():
    rows = tsv(OUT / "sample_marks.tsv")
    assert sum("random" in r["reasons"] for r in rows) == 100
    assert any("min_rank" in r["reasons"] for r in rows) and any("split" in r["reasons"] for r in rows)
    assert any(r["reasons"].endswith("24G_example") or "24G_example" in r["reasons"] for r in rows)
    assert all(r["minor_det_rechecked"] == "True" and int(r["rank"]) >= 2 for r in rows)
    assert all(r["rank"] == r["rank_24g"] and r["gram_equal_24g"] == "True" for r in rows)
    assert len({r["label"].split("/")[0] for r in rows}) >= 3


def test_engine_controls():
    assert VERDICTS["controls_pass"] and all(VERDICTS["controls"].values())
    c = strict_json(OUT / "controls.json")
    assert c["quintic"]["hodge_recomputed"] == [1, 101] and c["P11169"]["hodge_recomputed"] == [2, 272]


def test_split_components_and_budgets():
    summ = strict_json(OUT / "phase_summary.json")
    k1 = next(r for r in summ if r["slot"] == "D2")
    assert k1["split_rays"] == {"50": 2, "51": 2, "52": 2} and k1["split_divisibility_ok"]
    budgets = {r["slot"]: r["L_budget"] for r in summ}
    assert budgets == {"D1": "60", "D2": "30", "D3": "44", "D4": "110", "M1": "50", "M2": "50", "M3": "80"}


def test_minor_mutation_is_detected():
    rows = tsv(OUT / "sample_marks.tsv")
    r = rows[0]
    minor = {"entries": json.loads(r["minor_entries"]), "det": int(r["minor_det"])}
    assert det_ok(minor)
    minor["det"] += 1
    assert not det_ok(minor)


def test_gram_mutation_is_detected():
    m = next(iter(strict_json(next(iter(sorted((OUT / "phases").glob("phase_*.json")))))["marks"]))
    triples = [[a, b, v] for (a, b), v in pairs_mine(m).items()]
    assert pairs_24g(triples) == pairs_mine(m)
    triples[0][2] += 1
    assert pairs_24g(triples) != pairs_mine(m)


# ------------------------------------------------------ probe and screens
def _phase(label):
    return strict_json(OUT / "phases" / f"phase_{label.replace('/', '_')}.json")


def test_probe_outcomes_on_margin_ok_candidates():
    rows = {(r["label"], r["ray"]): r for r in strict_json(OUT / "contraction_probe.json")}
    assert set(rows) == {("5-113-4627-alternative/corrected", 115), ("4-214-647/corrected", 195)}
    alt = rows[("5-113-4627-alternative/corrected", 115)]
    assert alt["forced_curves_outside_S_exact"] == 6 and [10, 108] in alt["forced_curve_examples"]
    d4 = rows[("4-214-647/corrected", 195)]
    assert d4["status"] == "NOT_BIG" and d4["forced_curves_outside_S_exact"] == 0
    assert len(d4["killed_surfaces"]) == 158 and not d4["forced_surfaces_exact"]
    gen = {(r["label"], r["ray"]): r for r in strict_json(OUT / "generalized_stencil.json")}
    assert gen[("5-113-4627-alternative/corrected", 115)]["isolated_obstructed"]
    assert not gen[("4-214-647/corrected", 195)]["isolated_obstructed"]


def test_orome_certified_rho_r_marks_and_their_o7_neighbours():
    gen = strict_json(OUT / "generalized_stencil.json")
    live = sorted((r["label"], r["ray"]) for r in gen if r["contraction"] == "CERTIFIED"
                  and r["deficit_generalized"] <= 0 and r["weak_dP"] and not r["isolated_obstructed"])
    assert live == [(lab, ray) for lab in ("orome/AdS", "orome/dS") for ray in (82, 86, 87)]
    assert all(r["margin"] == "-1" and not r["margin_ok"] for r in gen if (r["label"], r["ray"]) in live)
    expected_o7 = {82: [39, 70], 86: [3, 70], 87: [10, 32]}
    for label in ("orome/AdS", "orome/dS"):
        ph = _phase(label)
        o7 = set(ph["lefschetz"]["o7_rays"])
        for m in ph["marks"]:
            if m["ray"] in expected_o7:
                assert m["ray"] not in o7 and sorted(set(m["gram_rays"]) & o7) == expected_o7[m["ray"]]


def test_hull_strategies_are_recorded_and_tulkas_needs_affine_reduction():
    for path in sorted((OUT / "phases").glob("phase_*.json")):
        fan = strict_json(path)["fan"]
        assert sum(fan["hull_strategy_facets"].values()) >= 1, path
    assert _phase("tulkas/AdS")["fan"]["hull_strategy_facets"].get("affine_reduced", 0) >= 1


def test_chamber_lefschetz_mismatches_are_in_lean():
    text = (HERE / "Audit.lean").read_text()
    for r in strict_json(OUT / "phase_summary.json"):
        impl, lst = r["lefschetz_N_O3_implied"], r["lefschetz_N_O3_published_list"]
        if impl is not None and lst is not None and impl != lst:
            name = "lefschetz_" + r["label"].replace("/", "_")
            assert f"theorem {name} :" in text and f"+ {impl} = 2 * (2 + {r['h11']} + {r['h21']})" in text, name


# --------------------------------------------------------------- erratum 51
def test_stored_verdicts_follow_from_grades():
    assert exclusion_verdict(VERDICTS["exclusion_grades"]) == VERDICTS["exclusion_verdict"]
    assert k3a_verdict(VERDICTS["k3a_grades"]) == (VERDICTS["k3a_verdict"], VERDICTS["k3a_variant"])
    s = strike_count(VERDICTS["strike_inputs"])
    assert s == (VERDICTS["strikes_strict"], VERDICTS["strikes_inclusive"],
                 VERDICTS["stop_strict"], VERDICTS["stop_inclusive"])


def test_exclusion_grade_flips():
    g = dict(VERDICTS["exclusion_grades"])
    base = exclusion_verdict(g)
    assert base in ("CONFIRMED", "CONFIRMED-WITH-SCOPE")
    for key in ("rank_recompute", "explicit_minors", "kernel_lemma"):
        assert exclusion_verdict({**g, key: "FAIL"}) == "REFUTED"
        assert exclusion_verdict({**g, key: "OPEN"}) == "UNDETERMINED"
    assert exclusion_verdict({**g, "scope_limits": "NONE"}) == "CONFIRMED"
    assert exclusion_verdict({**g, "scope_limits": "PRESENT"}) == "CONFIRMED-WITH-SCOPE"


def test_k3a_grade_flips_reach_every_verdict():
    g = {"exclusion": "CONFIRMED-WITH-SCOPE", "generalized_variant": "FAIL", "other_phase_p2": "FAIL"}
    assert k3a_verdict(g)[0] == "STRIKE-ONE (scoped)"
    assert k3a_verdict({**g, "generalized_variant": "PASS"})[0] == "GO on named variant"
    assert k3a_verdict({**g, "other_phase_p2": "PASS"})[1].startswith("K3a-P2")
    assert k3a_verdict({**g, "generalized_variant": "OPEN"})[0] == "STRIKE-ONE (scoped)"
    assert k3a_verdict({**g, "exclusion": "UNDETERMINED"})[0] == "INCOMPLETE"


def test_generalized_grade_flips():
    m = {"deficit_generalized": 0, "weak_dP": True, "contraction": "CERTIFIED", "margin_ok": True,
         "isolated_obstructed": False}
    assert generalized_grade([m]) == "PASS"
    assert generalized_grade([{**m, "isolated_obstructed": True}]) == "FAIL"
    assert generalized_grade([{**m, "isolated_obstructed": True}, {**m, "contraction": "NOT_BIG"}]) == "OPEN"
    assert generalized_grade([{**m, "margin_ok": False}]) == "OPEN"
    assert generalized_grade([{**m, "contraction": "INFEASIBLE"}]) == "OPEN"
    assert generalized_grade([{**m, "weak_dP": False}]) == "FAIL"
    assert generalized_grade([{**m, "deficit_generalized": 1}]) == "FAIL"


def test_strike_rule_flips():
    e = [{"track": "A", "outcome": "NARROWED"}, {"track": "B", "outcome": "LITERAL_FLUX_SPECIFIC"},
         {"track": "C", "outcome": "CERTIFIED_STRUCTURAL"}]
    assert strike_count(e) == (1, 2, False, True)
    e[1]["outcome"] = "CERTIFIED_STRUCTURAL"
    assert strike_count(e) == (2, 2, True, True)
    e[1]["outcome"] = "OPEN"
    assert strike_count(e) == (1, 1, False, False)


def test_route_order_flips_with_inputs():
    rows = tsv(HERE / "routes.tsv")
    ranked = sorted((r for r in rows if r["rank"] != "-"), key=lambda r: int(r["rank"]))
    rebuilt = rank_routes([{"id": r["id"], "cost_core_h": float(r["cost_core_h"]), "p_kill": float(r["p_kill_judgment"]),
                            "reach": int(r["reach"]), "blocked": r["blocked"] == "True"} for r in ranked])
    assert [r["id"] for r in rebuilt] == [r["id"] for r in ranked]
    top, second = rebuilt[0], rebuilt[1]
    flipped = rank_routes([{**top, "p_kill": 0.999}] + [r for r in rebuilt[1:]])
    assert flipped[0]["id"] == second["id"]
    assert HANDOFF["top_route"] == top["id"]


def test_recommendation_classes_reachable():
    assert recommendation(("STRIKE-ONE (scoped)", None), "CONFIRMED", "x").startswith("HOLD")
    assert recommendation(("GO on named variant", "v"), "CONFIRMED", "x").startswith("HOLD strict")
    assert recommendation(("INCOMPLETE", None), "REFUTED", "x").startswith("KILL")


def test_findings_severities_and_tally():
    rows = tsv(HERE / "findings.tsv")
    assert all(r["severity"] in SEVERITIES for r in rows)
    assert len({r["id"] for r in rows}) == len(rows) >= 15
    assert finding_tally(rows) == HANDOFF["severity_tally"]
    assert HANDOFF["severity_tally"]["CRITICAL"] == 0


# ------------------------------------------------------------------- Lean
def test_lean_status():
    st = strict_json(OUT / "lean_status.json")
    assert st["sha256"] == hashlib.sha256((HERE / "Audit.lean").read_bytes()).hexdigest()
    assert st["exit"] == 0 and st["warnings"] == 0 and st["sorry"] == 0 and st["native_decide"] == 0
    assert st["imports"] == [] and st["axioms_permitted"] and not st["other_output"]
    assert set(st["axioms_used"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert st["axiom_reports"] == st["print_axioms_lines"] >= st["theorems"] >= 12
    assert st["mutations_rejected"] == len(st["mutations"]) >= 3


def test_lean_minors_match_outputs():
    minors = strict_json(OUT / "lean_minors.json")
    text = (HERE / "Audit.lean").read_text()
    for m in minors:
        a, b, c, d = m["entries"]
        assert f"theorem {m['theorem']} : det2 ({a}) ({b}) ({c}) ({d}) = {m['det']} := by decide" in text
        assert a * d - b * c == m["det"] != 0


# ------------------------------------------------------------------ report
def test_report_states_verdicts_and_ends_with_limits():
    text = (HERE / "report.md").read_text()
    heads = [line for line in text.splitlines() if line.startswith("## ")]
    assert heads[-1].strip() == "## Honest Open Limits"
    for needle in (HANDOFF["exclusion_verdict"], HANDOFF["k3a_verdict"], "Certified", "Numerical"):
        assert needle in text, needle
    for sev in SEVERITIES:
        assert sev in text


def test_report_headline_numbers_match_handoff():
    text = (HERE / "report.md").read_text()
    t = HANDOFF["severity_tally"]
    tally = (f"{t['CRITICAL']} CRITICAL / {t['MAJOR']} MAJOR / {t['MINOR']} MINOR / "
             f"{t['VERIFIED_PASS']} VERIFIED_PASS / {t['OPEN']} OPEN")
    assert tally in text
    for key in ("marks_recomputed", "p2_triangles", "certified_point_contractions"):
        assert f"{HANDOFF[key]:,}" in text, key
    for key in ("p2_strict_ready", "zero_generalized_deficit_marks", "weak_dP_zero_deficit_marks", "lean_theorems"):
        assert f"{HANDOFF[key]:,}" in text, key
    assert f"route **{HANDOFF['top_route']}**" in text
    assert f"{len(tsv(HERE / 'findings.tsv'))} findings" in text
