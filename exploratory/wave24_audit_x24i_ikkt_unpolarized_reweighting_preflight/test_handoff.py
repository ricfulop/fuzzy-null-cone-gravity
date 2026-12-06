"""Handoff, findings and verdict consistency: every handoff field and every key input is mutated."""
import copy
import csv
import hashlib
import json
from pathlib import Path

import pytest

import handoff as H
import verdict as V

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="module")
def inputs():
    a, lean, ledger = H.load_inputs()
    h = json.loads((HERE / "wave24_handoff.json").read_text())
    return a, lean, ledger, h


def leaves(d, path=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaves(v, path + (k,))
    elif isinstance(d, list) and d:
        for i, v in enumerate(d):
            yield from leaves(v, path + (i,))
    else:
        yield path


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, float)):
        return value + 1 if value == 0 else value * 1.5
    if isinstance(value, str):
        return value + "-x"
    if value is None:
        return 1.0
    if isinstance(value, list):
        return value + ["x"]
    return {"x": 1}


def set_path(d, path, value):
    for p in path[:-1]:
        d = d[p]
    d[path[-1]] = value


def get_path(d, path):
    for p in path:
        d = d[p]
    return d


def test_handoff_matches_sources(inputs):
    a, lean, ledger, h = inputs
    assert H.validate(h, a, lean, ledger)


def test_every_handoff_field_mutation_detected(inputs):
    a, lean, ledger, h = inputs
    paths = list(leaves(h))
    assert len(paths) >= 40
    for path in paths:
        m = copy.deepcopy(h)
        set_path(m, path, mutate(get_path(h, path)))
        with pytest.raises(ValueError):
            H.validate(m, a, lean, ledger)
    for key in h:
        m = copy.deepcopy(h)
        del m[key]
        with pytest.raises(ValueError):
            H.validate(m, a, lean, ledger)


KEY_INPUTS = [
    ("verdicts", "reweight_go"), ("verdicts", "recommendation"), ("verdicts", "su3_calibration"),
    ("verdicts", "change_6ff03d8"),
    ("frozen_recomputation", "grades_pre", "cutoffs"), ("frozen_recomputation", "grades_aligned", "cutoffs"),
    ("frozen_recomputation", "verdict_pre"), ("frozen_recomputation", "reproduction", "ok"),
    ("su4_24i_pooled", "abs"), ("su4_24i_pooled", "se"), ("su3_24i", "mean_sign"), ("su3_24i", "flips"),
    ("grades", "su3", "z_24i_vs_indep"), ("grades", "cost", "named_changes"), ("grades", "go", "scope_flags"),
    ("cost", "F2_N2m4_fit_N3_N4", "5", "central", "core_h_snr5_q16_50_84", 1),
    ("cost", "F2_N2m4_fit_N3_N4", "8", "central", "core_h_snr5_q16_50_84", 1),
    ("cost", "F1_predicted_m4"), ("cost", "inputs", "timing_ratio"),
    ("ward_blindness", "su4", "blind"), ("shape", "rank_ok"), ("shape", "dod_uv_gate_sentence"),
    ("complete",), ("audited_commit",),
]


@pytest.mark.parametrize("path", KEY_INPUTS, ids=["/".join(map(str, p)) for p in KEY_INPUTS])
def test_key_input_mutation_propagates(inputs, path):
    a, lean, ledger, h = inputs
    m = copy.deepcopy(a)
    set_path(m, path, mutate(get_path(a, path)))
    with pytest.raises((ValueError, KeyError, AssertionError, TypeError)):
        H.validate(h, m, lean, ledger)


@pytest.mark.parametrize("field", ["ok", "theorems", "warnings"])
def test_lean_input_mutation_propagates(inputs, field):
    a, lean, ledger, h = inputs
    m = copy.deepcopy(lean)
    m[field] = mutate(m[field])
    with pytest.raises(ValueError):
        H.validate(h, a, m, ledger)


def test_ledger_input_mutation_propagates(inputs):
    a, lean, ledger, h = inputs
    m = copy.deepcopy(ledger)
    m[0]["cpu_s"] += 100.0
    with pytest.raises(ValueError):
        H.validate(h, a, lean, m)


def test_verdicts_recomputed_from_measured_grades(inputs):
    a = inputs[0]
    assert V.all_verdicts(a["grades"]) == a["verdicts"]


def test_grade_flip_on_measured_grades(inputs):
    a = inputs[0]
    g = copy.deepcopy(a["grades"])
    g["go"]["indep_phase"] = "BAD"
    assert V.all_verdicts(g)["reweight_go"] == "REFUTED"
    g = copy.deepcopy(a["grades"])
    other = "FAIL" if g["change"]["grades_pre"]["cutoffs"] != "FAIL" else "PASS"
    g["change"]["grades_pre"] = dict(g["change"]["grades_pre"], cutoffs=other)
    assert V.all_verdicts(g)["change_6ff03d8"] == "GRADE-CHANGING"
    g = copy.deepcopy(a["grades"])
    g["cost"]["su5_hours_snr5"] = 1e6
    assert V.all_verdicts(g)["recommendation"] in ("c", "d")


def test_findings_tsv_matches_rules(inputs):
    a = inputs[0]
    with (HERE / "findings.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    exp = H.findings(a)
    assert [r["id"] for r in rows] == [f["id"] for f in exp]
    assert [r["severity_audit"] for r in rows] == [f["severity_audit"] for f in exp]
    assert len([f for f in exp if f["source"] == "24I"]) == 16


def test_report_structure(inputs):
    a, lean, ledger, h = inputs
    text = (HERE / "report.md").read_text()
    heads = [ln for ln in text.splitlines() if ln.startswith("## ")]
    assert heads[-1].strip() == "## Honest Open Limits"
    assert h["verdict_line"] in text
    for f in H.findings(a):
        assert f"| {f['id']} |" in text
    for sev in H.SEVERITIES:
        assert sev in text
    assert "[certified]" in text and "[numerical]" in text


def test_reproduction_and_kernel(inputs):
    a = inputs[0]
    rep = a["frozen_recomputation"]["reproduction"]
    assert rep["ok"] and rep["su4_max_rel"] <= 1e-9 and rep["calibration_max_rel"] <= 1e-9
    assert rep["su4_numbers_compared"] > 500
    assert a["grades"]["go"]["kernel"] == "PASS" and a["grades"]["go"]["winding"] == "PASS"


def test_lean_status(inputs):
    lean = inputs[1]
    assert lean["ok"] and lean["warnings"] == 0 and lean["sorry"] == 0 and lean["native_decide"] == 0
    assert set(lean["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert sum(m["killed"] for m in lean["mutations"].values()) >= 3


def test_chain_hashes():
    table = json.loads((HERE / "results" / "chain_sha256.json").read_text())
    assert len(table) >= 6
    for rel, digest in table.items():
        assert hashlib.sha256((HERE / rel).read_bytes()).hexdigest() == digest
