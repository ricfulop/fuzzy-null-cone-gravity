"""Audit X22E tests: hygiene, headline numbers, rescoring, Lean, and every handoff field."""
import copy
import csv
import io
import json
import math
import re
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
FOLDER = Path(__file__).resolve().parent
sys.path.insert(0, str(FOLDER))
sys.path.insert(0, str(FOLDER / "rge"))

import audit_tables  # noqa: E402
import build_handoff  # noqa: E402
import rescore  # noqa: E402
import rge_spotcheck  # noqa: E402
import verify_lean  # noqa: E402

TOKEN = bytes([111, 114, 120])
SEVERITIES = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"}
IDS_22E = ["V01", "V02", "M01", "C01", "O01", "M02", "M03", "V03", "O02", "V04", "M04", "O03", "O04",
           "V05", "O05", "M05", "V06", "m01"]


def deliverables():
    return sorted(p for p in FOLDER.rglob("*") if p.is_file() and "__pycache__" not in p.parts
                  and not p.name.endswith(".pyc"))


def strict_load(path):
    def bad(value):
        raise ValueError(f"non-finite constant {value} in {path}")
    return json.loads(path.read_text(), parse_constant=bad)


RGE = strict_load(FOLDER / "rge" / "rge_spotcheck_results.json")["results"]
HANDOFF = strict_load(FOLDER / "wave23_handoff.json")


# ---------------------------------------------------------------- hygiene
def test_banned_token_absent_in_bytes_and_paths():
    for path in deliverables():
        assert TOKEN not in str(path.relative_to(FOLDER)).lower().encode()
        assert TOKEN not in path.read_bytes().lower(), path


def test_no_control_bytes():
    for path in deliverables():
        data = path.read_bytes()
        assert not [b for b in data if (b < 32 and b not in (9, 10)) or b == 127], path


def test_json_strict_everywhere():
    files = [p for p in deliverables() if p.suffix == ".json"]
    assert len(files) >= 6
    for path in files:
        obj = strict_load(path)
        json.dumps(obj, allow_nan=False)


def test_tsv_rows_unique_and_rectangular():
    files = [p for p in deliverables() if p.suffix == ".tsv"]
    assert {p.name for p in files} >= {"findings.tsv", "decisions.tsv", "literature.tsv", "verdicts_22e.tsv"}
    for path in files:
        rows = list(csv.reader(path.read_text().splitlines(), delimiter="\t"))
        assert len({tuple(r) for r in rows}) == len(rows), path
        assert len({len(r) for r in rows}) == 1, path


def render(fields, rows):
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(fields)
    writer.writerows(rows)
    return buffer.getvalue()


@pytest.mark.parametrize("name,fields,rows", [
    ("findings.tsv", audit_tables.FINDING_FIELDS, audit_tables.FINDINGS),
    ("decisions.tsv", audit_tables.DECISION_FIELDS, audit_tables.DECISIONS),
    ("literature.tsv", audit_tables.LIT_FIELDS, audit_tables.LITERATURE),
    ("verdicts_22e.tsv", audit_tables.VERDICT_FIELDS, audit_tables.VERDICTS_22E),
])
def test_tables_match_their_source(name, fields, rows):
    assert (FOLDER / name).read_text() == render(fields, rows)


def test_findings_labels_ids_and_probe_coverage():
    ids = [f[0] for f in audit_tables.FINDINGS]
    assert len(ids) == len(set(ids))
    assert all(f[1] in SEVERITIES for f in audit_tables.FINDINGS)
    probes = {p for f in audit_tables.FINDINGS for p in f[3].split(";")}
    assert probes == {"1", "2", "3", "4", "5", "6", "7"}
    assert [v[0] for v in audit_tables.VERDICTS_22E] == IDS_22E
    assert all(v[2] in SEVERITIES for v in audit_tables.VERDICTS_22E)


def test_literature_at_least_ten_alphaxiv_ids():
    ids = [row[0] for row in audit_tables.LITERATURE]
    assert len(set(ids)) >= 10
    assert {"1407.4081", "1404.2767", "2604.07950", "2106.11964"} <= set(ids)


def test_report_structure_and_labels():
    text = (FOLDER / "report.md").read_text()
    headings = re.findall(r"^## (.+)$", text, flags=re.M)
    assert headings[-1].strip() == "Honest Open Limits"
    for fid, severity, *_ in audit_tables.FINDINGS:
        assert f"[{severity} {fid}" in text, fid
    for fid in IDS_22E:
        assert f"| {fid} |" in text, fid
    assert "Certified" in text and "Numerical" in text
    assert "Core Link" in text


# ---------------------------------------------------------------- rescoring
def test_rescore_reproduces_22e_and_results_file():
    built = rescore.build()
    assert built["mismatches_vs_22e_architectures_tsv"] == []
    assert built["top6_22e"] == [["CICY-GS", 17], ["asymmetric-Het", 17], ["IIB-dP5-global", 16],
                                 ["IIB-dP0-global", 13], ["PS-Het-smooth", 12], ["SS-super-no-scale", 12]]
    assert (built["synthetic_first_score"], built["synthetic_last_score"]) == (75, -62)
    assert built == strict_load(FOLDER / "rescore_results.json")


def test_rescore_mutation_changes_score():
    rows = {r["id"]: r for r in rescore.load_22e_rows()}
    assert rescore.score(rows["CICY-GS"]) == 17
    assert rescore.score(dict(rows["CICY-GS"], C4="open")) == 12
    assert rescore.score(dict(rows["asymmetric-Het"], C1="obstructed")) == 1


def test_reachability_sort_does_not_isolate_eligibility():
    assert rescore.build()["synthetic_order_unchanged_without_eligibility_key"] is True


# ---------------------------------------------------------------- RGE headline numbers
def rel(a, b):
    return abs(a / b - 1)


def test_rge_matches_22e_headlines():
    c = RGE["tanb1_central"]["X22E_loops2"]
    assert len(c["high"]) == 1 and rel(c["high"][0], 9.4583e10) < 1e-4
    assert len(c["split"]) == 1 and rel(c["split"][0], 1.2046e8) < 1e-2
    assert rel(RGE["X22E_two_loop_variants"]["split_without_two_loop_stop_term"][0], 1.2046e8) < 1e-3
    assert rel(c["SM_lambda_zero_GeV"][0], 2.64e10) < 5e-3
    tb = RGE["X22E_two_loop_tanb_table"]
    assert rel(tb["2.0"]["high"][0], 1.89e7) < 1e-2 and rel(tb["3.0"]["high"][0], 4.59e5) < 1e-2


def test_rge_bands_and_bgss_calibration():
    s = RGE["X22E_two_loop_one_sigma"]["mt_22E"]
    assert s["1"]["high"][0] < 2e10 < 1e12 < s["-1"]["high"][0]
    b = RGE["tanb1_central"]["BGSS2014_loops3"]
    assert b["high"][0] < 2e10 and 6e7 < b["split"][0] < 8e7
    assert RGE["dlog10MS_dmt_per_GeV"]["2"]["high"] < -1.8


def test_unification_and_proton_numbers():
    u = RGE["unification_tanb1"]
    assert rel(u["high_at_crossing"]["M12_GeV"], 5.58e13) < 5e-3 and rel(u["high_at_crossing"]["delta3"], -3.79) < 5e-3
    assert rel(u["split_at_crossing"]["M12_GeV"], 1.498e16) < 5e-3 and rel(u["split_at_crossing"]["delta3"], -0.331) < 5e-3
    d6 = RGE["d6_proton_illustration"]
    assert d6["high_at_crossing"]["tau_years_A2"] < 2.4e34 * 1e-6
    assert d6["split_at_crossing"]["tau_years_A3p5"] > 6.3e34 * 30


def test_gluino_benchmark_is_excluded():
    g = RGE["gluino_lifetime"]
    assert g["split_1TeV_inos"]["tau_seconds_N1"] > 200e-9
    assert g["split_1TeV_inos"]["m_gluino_GeV"] < g["ATLAS_2502_06694_stable_Rhadron_limit_GeV"]
    assert rel(RGE["X22E_two_loop_variants"]["split_all_inos_2p3TeV"][0], RGE["tanb1_central"]["X22E_loops2"]["split"][0]) < 0.05


def test_rge_recompute_and_input_mutation():
    base = rge_spotcheck.INPUTS["X22E"]
    root = rge_spotcheck.Model(base).roots("high", 1.0)
    assert len(root) == 1 and rel(root[0], RGE["tanb1_central"]["X22E_loops2"]["high"][0]) < 1e-6
    moved = rge_spotcheck.Model(dict(base, mt=173.34)).roots("high", 1.0)
    assert moved[0] < root[0] / 5


# ---------------------------------------------------------------- Lean
def test_lean_compiles_and_mutations_are_live():
    status = verify_lean.check()
    assert status["warnings"] == 0 and status["sorry"] == 0 and status["native_decide"] == 0
    assert set(status["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert status["mutations_total"] >= 3 and all(v != 0 for v in status["live_mutations"].values())
    assert status == strict_load(FOLDER / "lean_status.json")


# ---------------------------------------------------------------- handoff
def leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for key in sorted(obj):
            yield from leaf_paths(obj[key], prefix + (key,))
    elif isinstance(obj, list) and obj:
        for i, item in enumerate(obj):
            yield from leaf_paths(item, prefix + (i,))
    else:
        yield prefix


def get(obj, path):
    for key in path:
        obj = obj[key]
    return obj


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value * 1.01 + 1e-9
    if isinstance(value, str):
        return value + " x"
    if isinstance(value, list):
        return [0]
    if isinstance(value, dict):
        return {"x": 0}
    return 0


def validate(handoff):
    """Return the list of leaf paths where the handoff differs from a fresh rebuild."""
    fresh = build_handoff.build()
    bad = [p for p in leaf_paths(fresh) if _safe_get(handoff, p) != get(fresh, p)]
    extra = [p for p in leaf_paths(handoff) if _safe_get(fresh, p) is _MISSING]
    return bad + extra


_MISSING = object()


def _safe_get(obj, path):
    try:
        return get(obj, path)
    except (KeyError, IndexError, TypeError):
        return _MISSING


PATHS = list(leaf_paths(HANDOFF))


def test_handoff_equals_rebuild():
    assert validate(HANDOFF) == []
    assert HANDOFF == build_handoff.build()
    assert len(PATHS) > 100


@pytest.mark.parametrize("path", PATHS, ids=["/".join(map(str, p)) for p in PATHS])
def test_handoff_field_mutation_detected(path):
    broken = copy.deepcopy(HANDOFF)
    parent = get(broken, path[:-1])
    parent[path[-1]] = mutate(parent[path[-1]])
    assert path in validate(broken)


def test_handoff_semantics_independent():
    rows = list(csv.DictReader((FOLDER / "findings.tsv").read_text().splitlines(), delimiter="\t"))
    counts = {s: sum(r["severity"] == s for r in rows) for s in SEVERITIES}
    assert HANDOFF["severity_tally"] == counts
    assert sorted(HANDOFF["per_22e_finding"]) == sorted(IDS_22E)
    assert set(HANDOFF["track_verdicts"].values()) <= {"GO", "GO WITH CORRECTIONS", "NO-GO"}
    assert HANDOFF["blueprint_verdict"] in {"ENDORSED", "AMENDED", "REJECTED"}
    assert rel(HANDOFF["pillar1"]["high_tb1_2loop_GeV"], 9.4583e10) < 1e-4
    assert abs(HANDOFF["modal"]["total_exact_usd"] - 511.76) < 0.1
    assert HANDOFF["remote_spend_usd"] == 0 and HANDOFF["push"] is False and HANDOFF["pull_request"] is False
    theorems = re.findall(r"^theorem ", (FOLDER / "Audit.lean").read_text(), flags=re.M)
    assert HANDOFF["lean"]["theorems"] == len(theorems)
    assert math.isclose(HANDOFF["pillar1"]["bhop_unity_TeV"], 64.45, rel_tol=1e-4)
