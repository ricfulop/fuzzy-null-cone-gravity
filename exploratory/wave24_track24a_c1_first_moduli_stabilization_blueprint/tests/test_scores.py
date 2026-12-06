"""Scores, verdicts and the erratum-51 grade-flip tests (all from committed result files)."""
import csv
import json
import re

import pytest

import scores
import verdict as vd
from conftest import FOLDER

ROWS, SUMMARY, RANKED, MECH = scores.finalize(scores.candidates())
RUBRIC = json.loads((FOLDER / "rubric.json").read_text())


def _tsv():
    with (FOLDER / "scores.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_scores_tsv_matches_scores_py():
    tsv = _tsv()
    assert len(tsv) == len(ROWS) == 8 * len(SUMMARY)
    for a, b in zip(tsv, ROWS):
        assert a["candidate"] == b["candidate"] and a["gate"] == b["gate"] and a["grade"] == b["grade"]


def test_every_candidate_has_every_gate_and_required_fields():
    req = RUBRIC["required_record_fields"]
    tsv = _tsv()
    assert set(tsv[0]) == set(req)
    for cid in SUMMARY:
        assert sorted(r["gate"] for r in tsv if r["candidate"] == cid) == list(vd.GATES)
    for r in tsv:
        assert r["grade"] in vd.GRADES
        assert r["certified_or_numerical"] in ("certified", "numerical", "literature", "estimate")
        if r["grade"] in ("CONDITIONAL", "OPEN"):  # rubric record rule 1
            assert r["missing_computation"].strip(), (r["candidate"], r["gate"])
        if r["grade"] == "FAIL":  # rubric record rule 2
            assert (r["number"] + r["evidence"]).strip(), (r["candidate"], r["gate"])


def test_summary_json_matches():
    s = json.loads((FOLDER / "results" / "summary.json").read_text())
    assert s["mechanism"] == MECH and s["ranked"] == RANKED
    for k, v in SUMMARY.items():
        assert s["summary"][k]["verdict"] == v["verdict"] and s["summary"][k]["grades"] == v["grades"]


def test_headline_verdicts():
    assert MECH == {"KKLT": "HOLD", "HET": "HOLD", "IIA_NG": "HOLD"}
    exp = {"K1": "NO-GO (scoped)", "K1x": "HOLD", "K2": "NO-GO (scoped)", "K3": "HOLD", "H1": "HOLD", "H2": "HOLD",
           "H3": "HOLD", "A1": "NO-GO (scoped)", "A2": "NO-GO (scoped)", "A3": "NO-GO (scoped)", "A4": "HOLD",
           "L0": "NO-GO (scoped)"}
    assert {k: v["verdict"] for k, v in SUMMARY.items()} == exp
    assert not any(v["verdict"] == "GO" for v in SUMMARY.values())


def test_cross_check_and_control_excluded_from_mechanisms():
    assert "K1x" not in RANKED and "L0" not in RANKED
    assert not SUMMARY["K1x"]["scored"] and not SUMMARY["L0"]["scored"]


def test_scores_use_rubric():
    for v in SUMMARY.values():
        assert v["score"] == vd.weighted_score(v["grades"])
    assert SUMMARY["H1"]["score"] == 29 and SUMMARY["A1"]["score"] == 33


def test_grades_g1_g4_come_from_numbers():
    k1 = json.loads((FOLDER / "results" / "k1_7-51-13590.json").read_text())
    assert vd.grade_g1(k1["g_s"]) == SUMMARY["K1"]["grades"]["G1"] == "PASS"
    k2 = json.loads((FOLDER / "results" / "k2_aule.json").read_text())
    assert k2["N_D3_mobile"] == -1.0 and vd.grade_g3(k2["N_D3_mobile"], True) == SUMMARY["K2"]["grades"]["G3"] == "FAIL"
    assert SUMMARY["K1"]["grades"]["G4"] == "FAIL"  # flat_unlifted D51 relative modulus


def _flip(cid, gate, to):
    g = dict(SUMMARY[cid]["grades"])
    g[gate] = to
    return vd.verdict_for_grades(g)[0]


@pytest.mark.parametrize("cid,gate,to,before,after", [
    ("K2", "G3", "CONDITIONAL", "NO-GO (scoped)", "HOLD"),          # erratum 51 flip: anti-D3 counted
    ("H1", "G2", "FAIL", "HOLD", "NO-GO (scoped)"),                 # B = 0 (Beasley-Witten)
    ("A1", "G5", "CONDITIONAL", "NO-GO (scoped)", "GO"),            # chirality is load-bearing
    ("K1", "G4", "CONDITIONAL", "NO-GO (scoped)", "HOLD"),          # D51 modulus lifted
])
def test_item_grade_flip_changes_verdict(cid, gate, to, before, after):
    assert SUMMARY[cid]["verdict"] == before
    assert _flip(cid, gate, to) == after


def test_h1_g4_alone_does_not_reach_go():
    # G1-G5 all PASS/CONDITIONAL, but the downstream G7 FAIL keeps H1 at HOLD, named by G7
    g = dict(SUMMARY["H1"]["grades"], G4="CONDITIONAL")
    v, named = vd.verdict_for_grades(g)
    assert v == "HOLD" and named.startswith("G7")


def test_flip_that_does_not_change_verdict():
    assert _flip("H1", "G1", "CONDITIONAL") == "HOLD"


def test_lean_scored_list_matches_summary():
    text = (FOLDER / "lean" / "W24A_exact.lean").read_text()
    block = text.split("def scored")[1].split("theorem verdicts_match")[0]
    found = re.findall(r'\("(\w+)", \[([PCFO, ]+)\], \.(\w+)\)', block)
    vmap = {"nogo": "NO-GO (scoped)", "hold": "HOLD", "go": "GO"}
    gmap = {"P": "PASS", "C": "CONDITIONAL", "F": "FAIL", "O": "OPEN"}
    assert len(found) == len(SUMMARY)
    for cid, gs, v in found:
        grades = [gmap[x.strip()] for x in gs.split(",")]
        assert grades == [SUMMARY[cid]["grades"][g] for g in vd.GATES]
        assert vmap[v] == SUMMARY[cid]["verdict"]


def test_heterotic_flip_metadata():
    assert "B_i = 0" in SUMMARY["H1"]["flip_if"]
    assert SUMMARY["H1"]["assumption_point"] == {"W0": -0.01, "A": 10.0, "B": 1.0}
