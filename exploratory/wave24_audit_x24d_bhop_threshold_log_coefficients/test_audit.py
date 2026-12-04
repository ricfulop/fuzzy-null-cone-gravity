"""Tests for the X24D audit: reproduction, handoff field mutations, erratum-51 grade flips,
key-input mutations, headline numbers, Lean linkage and mutations, and deliverable hygiene."""
import ast
import copy
import json
import re
import struct
import subprocess
from fractions import Fraction as Q
from math import pi

import pytest

import equivariant
import matching as M
import reproduce as R
import verdict as V
import verify_lean
from common import HERE, OUT, read_json

RES = read_json(OUT / "results.json")
HAND = read_json(HERE / "wave24_handoff.json")
GRADES = read_json(HERE / "grades.json")
REPLAY = read_json(OUT / "replay_24d.json")
BAD = bytes([111, 114, 120])
PDFFONTS = "/opt/homebrew/bin/pdffonts"
TEXT_SUFFIXES = {".py", ".json", ".md", ".tsv", ".lean"}


def _files():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts
                  and not p.name.endswith(".pyc"))


def _mechanisms(value):
    return {m: value for m in V.MECHANISMS}


# ---------------------------------------------------------------- reproduction

@pytest.fixture(scope="module")
def rerun():
    return R.run()[0]


def test_results_reproduce_exactly(rerun):
    assert rerun == RES


def test_handoff_equals_build_from_results():
    assert HAND == R.build_handoff(RES)


def test_findings_tsv_matches_grades():
    assert (HERE / "findings.tsv").read_text(encoding="utf-8") == R.findings_tsv(RES)
    rows = (HERE / "findings.tsv").read_text(encoding="utf-8").splitlines()[1:]
    assert len(rows) == 34
    ids = [r.split("\t")[0] for r in rows]
    assert len(set(ids)) == 34


def test_severity_tally_computed_from_tsv():
    tally = {k: 0 for k in V.FINDING_GRADES}
    for line in (HERE / "findings.tsv").read_text(encoding="utf-8").splitlines()[1:]:
        tally[line.split("\t")[2]] += 1
    assert tally == HAND["severity_tally"] == RES["verdicts"]["decision"]["tally"]
    assert tally == {"CRITICAL": 0, "MAJOR": 4, "MINOR": 5, "OPEN": 5, "VERIFIED_PASS": 20}


# ---------------------------------------------------------------- handoff mutations

def _leaves(o, path=()):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from _leaves(v, path + (k,))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from _leaves(v, path + (i,))
    else:
        yield path, o


def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v * 1.01 + 1e-6
    if isinstance(v, str):
        return v + " (mutated)"
    if v is None:
        return 0
    raise TypeError(type(v))


def _set(o, path, val):
    for k in path[:-1]:
        o = o[k]
    o[path[-1]] = val


def test_every_handoff_field_mutation_detected():
    expected = R.build_handoff(RES)
    paths = list(_leaves(HAND))
    assert len(paths) >= 60
    for path, val in paths:
        h = copy.deepcopy(HAND)
        _set(h, path, _mutate(val))
        assert h != expected, path


def test_handoff_semantic_fields():
    v = HAND["verdicts"]
    assert v["adjoint_volume_law_F12_F14"] == "CONFIRMED-WITH-CORRECTIONS"
    assert v["bhop_m02_gauge_gate"] == "UNDECIDED"
    assert v["gauge_gate_by_scope"] == {"design_gate_gs_le_1": "UNDECIDED", "control_24A_gs_le_0p3": "UNDECIDED"}
    assert v["recommendation"] == "(c)"
    assert v["recommended_cost"] == {"local_core_hours": 0, "remote_USD": 0}
    assert HAND["remote_spend_USD"] == 0
    assert HAND["audited_commit"].startswith("8c59db6") and HAND["base"].startswith("35f67a9")
    for f in HAND["files"]:
        assert (HERE / f).is_file(), f


# ---------------------------------------------------------------- erratum 51: grade flips

def test_committed_verdicts_recomputed_from_grades():
    scopes = RES["verdicts"]["mechanism_grades"]
    d = V.decide(scopes, GRADES["law_parts"], GRADES["pilot"], GRADES["findings_24d"] + GRADES["audit_findings"])
    assert d == RES["verdicts"]["decision"]


def test_flip_all_excluded_certified_gives_fail_and_b():
    scopes = {"design_gate_gs_le_1": _mechanisms("EXCLUDED_CERTIFIED"),
              "control_24A_gs_le_0p3": _mechanisms("EXCLUDED_CERTIFIED")}
    d = V.decide(scopes, GRADES["law_parts"], GRADES["pilot"], GRADES["audit_findings"])
    assert d["gauge_primary"] == "FAIL (scoped)" and d["recommendation"] == "(b)"


def test_flip_one_heuristic_blocks_fail():
    g = _mechanisms("EXCLUDED_CERTIFIED")
    g["string_remainder"] = "EXCLUDED_HEURISTIC"
    assert V.gauge_verdict(g) == "UNDECIDED"


def test_flip_match_derived_gives_feasible():
    g = copy.deepcopy(RES["verdicts"]["mechanism_grades"]["design_gate_gs_le_1"])
    g["multi_region_log"] = "MATCH_DERIVED"
    assert V.gauge_verdict(g) == "FEASIBLE"
    assert V.recommendation("FEASIBLE", GRADES["pilot"]) == "(c)"


def test_flip_decisive_unblocked_pilot_gives_a():
    pilot = dict(GRADES["pilot"], decisive=True, policy_blocked=False)
    assert V.recommendation("UNDECIDED", pilot) == "(a)"
    assert V.recommendation("UNDECIDED", dict(pilot, policy_blocked=True)) == "(c)"
    assert V.recommendation("UNDECIDED", dict(pilot, decisive=False)) == "(c)"


def test_flip_law_parts():
    parts = dict(GRADES["law_parts"])
    assert V.adjoint_law_verdict(parts) == "CONFIRMED-WITH-CORRECTIONS"
    assert V.adjoint_law_verdict({k: "PASS" for k in parts}) == "CONFIRMED"
    parts["h00_only"] = "FAIL"
    assert V.adjoint_law_verdict(parts) == "REFUTED"


def test_flip_finding_grade_moves_tally():
    findings = copy.deepcopy(GRADES["findings_24d"] + GRADES["audit_findings"])
    base = V.tally(findings)
    findings[0]["grade"] = "CRITICAL"
    t = V.tally(findings)
    assert t["CRITICAL"] == base["CRITICAL"] + 1 and t["VERIFIED_PASS"] == base["VERIFIED_PASS"] - 1


def test_verdict_rejects_unknown_labels():
    with pytest.raises(ValueError):
        V.gauge_verdict(dict(_mechanisms("OPEN"), extra="OPEN"))
    with pytest.raises(ValueError):
        V.gauge_verdict(dict(_mechanisms("OPEN"), adjoint_kahler="PROBABLY"))
    with pytest.raises(ValueError):
        V.adjoint_law_verdict(dict(GRADES["law_parts"], h00_only="MAYBE"))
    with pytest.raises(ValueError):
        V.tally([{"grade": "SEVERE"}])


# ---------------------------------------------------------------- key-input mutations

def test_key_input_kappa_moves_mechanism_grade(monkeypatch):
    cert, pat = RES["certificates"], RES["patterns"]
    lemma = {"max_vector_powerlaw_projection": pat["lemma"]["max_vector_powerlaw_projection"]}
    exact = {"exact": {k: Q(v) if isinstance(v, str) else v for k, v in cert["exact"].items()
                       if k in ("adjoint_deficit", "needed_after_splits")}}
    exact["exact"]["single_pattern_min_log"] = {"common": Q(cert["exact"]["single_pattern_min_log"]["common"])}
    base = R.mechanism_grades(R.supplies(1.0), exact, lemma)
    assert base["single_region_log"] == "EXCLUDED_HEURISTIC" and base["multi_region_log"] == "OPEN"
    monkeypatch.setattr(R, "KAPPA", 1.0)
    moved = R.mechanism_grades(R.supplies(1.0), exact, lemma)
    assert moved["single_region_log"] == "OPEN"


def test_key_input_envelope_moves_adjoint_certificate(monkeypatch):
    assert Q(RES["certificates"]["exact"]["adjoint_deficit"]) == Q(7621, 250)
    monkeypatch.setattr(M, "ENVELOPE_LOWER", Q(14))
    cert = M.exact_certificates()
    assert cert["adjoint_deficit"] < 0
    lemma = {"max_vector_powerlaw_projection": RES["patterns"]["lemma"]["max_vector_powerlaw_projection"]}
    grades = R.mechanism_grades(R.supplies(1.0), {"exact": cert}, lemma)
    assert grades["adjoint_kahler"] == "OPEN"


def test_key_input_separator_moves_split_support(monkeypatch):
    monkeypatch.setattr(M, "Y_SEP", (Q(-1), Q(1, 2)))
    assert M.exact_certificates()["split_support"] != Q(1152, 125)


# ---------------------------------------------------------------- headline numbers

def test_matching_headlines():
    m = RES["matching"]
    assert abs(m["legacy_min"]["minmax"] - 3.1709955784) < 1e-8
    assert m["legacy_min"]["MS_GeV"] == 1e11 and m["legacy_min"]["g_str"] == 0.5
    assert abs(m["grid_min"]["minmax"] - 2.902) < 5e-4
    assert m["grid_points"] == 81 and m["grid_inside_box"]
    assert m["max_solver_gap"] < 1e-7
    assert m["dense_P_min"] > 44.5 and m["top_route_P_min"] > 44.5
    assert abs(m["legacy_22B_lXY"] - 6.11005) < 1e-4
    assert max(abs(x) for x in m["rk4_step_check"]) < 1e-9


def test_exact_certificates():
    e = RES["certificates"]["exact"]
    assert Q(e["split_support"]) == Q(1152, 125)
    assert Q(e["grid_box_lower"]) == 46
    assert Q(e["uniform_upper"]) == Q(1098, 25)
    assert Q(e["uniform_margin_continuous"]) == Q(29, 50) and Q(e["uniform_margin_grid"]) == Q(52, 25)
    assert Q(e["adjoint_growth_upper"]) == Q(1752, 125) and Q(e["adjoint_deficit"]) == Q(7621, 250)
    assert Q(e["needed_after_splits"]) == Q(8821, 250)
    s = e["single_pattern_min_log"]
    assert Q(s["common"]) == Q(s["XY"]) == Q(8821, 1800)
    assert Q(s["U3"]) == Q(s["WR"]) == Q(8821, 900) and s["XpYp"] is None
    assert Q(RES["certificates"]["farkas_22B_lXY"]) == Q(107431, 18000)
    env = RES["certificates"]["envelope"]
    assert env["certified_89_over_2"] and Q(env["P_lower"]) > Q(89, 2)
    assert 45.487 < env["P_lower_float"] < 45.488
    assert HAND["gauge_numbers"]["own_envelope_bound_floor_1e-6"] <= Q(env["P_lower"])


def test_pattern_and_sign_lemmas():
    lem = RES["patterns"]["lemma"]
    assert lem["light_set_sizes"] == [0, 1, 4]
    assert [Q(r["vector_powerlaw_projection_per_unit"]) for r in lem["rows"]] == \
        [0, 0, Q(-18, 5), Q(-72, 5), Q(-18, 5), Q(-36, 5)]
    assert Q(lem["max_vector_powerlaw_projection"]) == 0
    assert [r["triplets_light"] for r in lem["rows"]] == [True, False, False, False, True, False]
    assert RES["patterns"]["triplets"]["class_with_same_kernel"] == ["U3"]


def test_supply_headlines():
    s1 = RES["patterns"]["supplies"]["design_gate_gs_le_1"]
    s3 = RES["patterns"]["supplies"]["control_24A_gs_le_0p3"]
    assert abs(s1["real_1D_single_arm"] - 4.368) < 1e-3
    assert abs(s1["two_real_1D_arms"] - 7.35) < 5e-3
    assert abs(s1["multi_arm"]["best_total_log"] - 29.0) < 0.05 and s1["multi_arm"]["arms"] == 29
    assert abs(s3["multi_arm"]["best_total_log"] - 2.58) < 5e-3
    assert s1["adjoint_kahler_common_shift"] < 2 / 3
    r = RES["patterns"]["x24c_ratio"]
    assert r["common_demand_over_adjoint_kahler_gs1"] > 7.5 and r["common_demand_over_flat_reference"] > 7 / 3


def test_torsion_analog():
    t = RES["torsion_analog"]
    assert abs(t["short_twist_slope_per_tau2"] - 4 * pi / 9) < 1e-9
    assert t["max_route_mismatch"] < 1e-12
    d = RES["dkl_control"]
    assert abs(d["modular_pair_difference"]) < 1e-12 and abs(d["asymptote_error_at_10"]) < 1e-12


def test_equivariant_and_d5_headlines():
    sch, sp = RES["equivariant"]["schoen"], RES["equivariant"]["spin10"]
    assert sch["free"] and not sch["eq111_printed_preserves_B"]
    assert [Q(x) for x in sp["broken_T"]] == [8, 6, 5] and sp["broken_roots"] == 32
    assert [sp["ten_sector_modes"][k]["paired_with_inverse"] for k in ("T", "Tbar", "Hu", "Hd")] == [0, 0, 1, 1]
    d5 = RES["d5"]
    assert d5["counts"] == {"QQQL": 24, "QQQL_enumeration": 24, "ucucdcec": 27}
    assert all(row["allowed"] for row in d5["screen"].values())
    ref = {"e_pi": (0.06979, 0.76092, 8.22958), "nu_K": (0.21931, 2.39109, 25.86038)}
    for ch, vals in ref.items():
        for row, v in zip(d5["caps"], vals):
            assert abs(row[ch] / v - 1) < 1e-4


# ---------------------------------------------------------------- Lean linkage and mutations

LEAN_SRC = (HERE / "AuditX24D.lean").read_text(encoding="utf-8")


def _lean_def(name):
    m = re.search(rf"^def {name}\s*:[^=]*:= (.+)$", LEAN_SRC, flags=re.M)
    assert m, name
    return m.group(1).strip()


def _nums(text):
    return [Q(x) for x in re.findall(r"-?\d+(?:/\d+)?", text)]


def test_lean_constants_linked_to_python():
    sp = equivariant.spin10_data()
    chars = {"cXY": "XY", "cXpYp": "XpYp", "cU3": "U3", "cWR": "WR"}
    for lean_name, py in chars.items():
        assert _nums(_lean_def(lean_name)) == [Q(x) for x in sp["classes"][py]["characters"][0]]
    tees = {"tXY": "XY", "tXpYp": "XpYp", "tU3": "U3", "tWR": "WR"}
    for lean_name, py in tees.items():
        assert _nums(_lean_def(lean_name)) == list(sp["classes"][py]["T"])
    assert _nums(_lean_def("chiT")) == [Q(x) for x in sp["vector"]["T"]]
    assert _nums(_lean_def("chiTbar")) == [Q(x) for x in sp["vector"]["Tbar"]]
    proj = RES["certificates"]["exact"]["projections"]
    assert _nums(_lean_def("proj5")) == [5 * Q(proj[k]) for k in ("XY", "XpYp", "U3", "WR")]
    spin_chars = {"spQ": "Q", "spU": "u", "spD": "d", "spL": "L", "spE": "e", "spN": "N"}
    for lean_name, py in spin_chars.items():
        assert _nums(_lean_def(lean_name))[2:] == [Q(x) for x in sp["spinor"][py]]
    splits, _ = equivariant.split_columns()
    lean_w = {k: _nums(_lean_def(k)) for k in ("wQ", "wU", "wD", "wL", "wE", "wGluino", "wWino",
                                                 "wHiggsino", "wHeavyH")}
    order = ["wQ", "wU", "wD", "wL", "wE"] * 3 + ["wGluino", "wWino", "wHiggsino", "wHeavyH"]
    assert [lean_w[k] for k in order] == [[30 * x for x in w] for w in splits]
    assert _nums(_lean_def("h1Wedge2")) == [Q(x) for pair in ((0, 1), (0, 2), (1, 2), (2, 1)) for x in pair]


def test_lean_compiles_clean_with_live_mutations():
    r = verify_lean.check()
    committed = read_json(HERE / "lean_results.json")
    assert r == committed
    assert r["returncode"] == 0 and r["output_empty"] and r["warnings"] == 0 and r["errors"] == 0
    assert r["sorry"] == 0 and r["native_decide"] == 0 and r["imports"] == []
    assert r["axioms_ok"] and "UNPARSED" not in r["axioms_used"]
    assert all(m["applied"] and m["rejected"] for m in r["mutations"]) and r["mutations_live"] >= 3
    assert r["theorems"] >= 40


# ---------------------------------------------------------------- 24D replay record

def test_replay_record_consistent_with_A10():
    steps = {s["step"]: s for s in REPLAY["steps"]}
    clean = (all(s["returncode"] == 0 for s in steps.values())
             and steps["pytest"]["counts"]["passed"] == 175
             and steps["pytest"]["counts"]["failed"] == 0 and steps["pytest"]["counts"]["skipped"] == 0
             and REPLAY["lean"]["theorems"] == 15 and REPLAY["lean_mutations_live"] == 3
             and REPLAY["base_is_ancestor"] and REPLAY["quarantined_ancestors"] == []
             and all(set(v) <= {"ArialMT", "Arial-BoldMT"} for v in REPLAY["figure_fonts"].values())
             and REPLAY["tracked_pdfs"] == ["figures/gauge_demand_and_flat_supply.pdf"]
             and all(REPLAY["changed_pdf_metadata_only"].get(f, False) for f in REPLAY["files_changed_by_replay"]))
    a10 = next(f for f in GRADES["audit_findings"] if f["id"] == "A10")
    assert (a10["grade"] == "VERIFIED_PASS") == clean


# ---------------------------------------------------------------- hygiene

def test_banned_token_absent_everywhere():
    for p in _files():
        rel = str(p.relative_to(HERE.parent)).lower().encode()
        assert BAD not in rel, rel
        assert BAD not in p.read_bytes().lower(), p.name


def test_no_control_bytes_in_text_files():
    for p in _files():
        if p.suffix in TEXT_SUFFIXES:
            raw = p.read_bytes()
            assert not any((b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F for b in raw), p.name
            raw.decode("utf-8")


def test_strict_json():
    def bad_const(c):
        raise ValueError(c)
    for p in _files():
        if p.suffix == ".json":
            obj = json.loads(p.read_text(encoding="utf-8"), parse_constant=bad_const)
            json.dumps(obj, allow_nan=False)


def test_report_contract():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    heads = re.findall(r"^## (.+)$", text, flags=re.M)
    assert heads[-1].strip() == "Honest Open Limits"
    for n in range(1, 8):
        assert re.search(rf"^### Probe {n}\b.*Verdict", text, flags=re.M | re.S), n
    for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert lab in text
    assert "Certified results" in text and "Numerical results" in text
    for row in GRADES["findings_24d"] + GRADES["audit_findings"]:
        assert row["id"] in text, row["id"]
    for v in ("CONFIRMED-WITH-CORRECTIONS", "UNDECIDED", "(c)"):
        assert v in text


def test_report_arxiv_ids_are_in_sources():
    text = (HERE / "report.md").read_text(encoding="utf-8")
    cited = set(re.findall(r"\b(?:hep-(?:th|ph)/\d{7}|\d{4}\.\d{4,5})\b", text))
    sources = (HERE / "sources.tsv").read_text(encoding="utf-8")
    listed = set(re.findall(r"\b(?:hep-(?:th|ph)/\d{7}|\d{4}\.\d{4,5})\b", sources))
    assert cited and cited <= listed, cited - listed


def test_decisions_tsv_unique():
    rows = (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == len(set(rows)) and len(rows) >= 10
    n = rows[0].count("\t")
    assert all(r.count("\t") == n for r in rows)
    ids = [r.split("\t")[0] for r in rows[1:]]
    choices = [r.split("\t")[1] for r in rows[1:]]
    assert len(ids) == len(set(ids)) and len(choices) == len(set(choices))


def test_no_foreign_pdfs_or_data():
    allowed = {".py", ".json", ".md", ".tsv", ".lean", ".png", ".pdf"}
    for p in _files():
        assert p.suffix in allowed, p.name
        if p.suffix in (".pdf", ".png"):
            assert p.parent.name == "figures" and p.stem == "x24d_audit", p.name


def test_own_code_imports_only():
    own = {p.stem for p in HERE.glob("*.py")}
    ok = {"ast", "cmath", "copy", "json", "math", "os", "re", "resource", "struct", "subprocess", "sys",
          "time", "fractions", "pathlib", "itertools", "decimal", "numpy", "scipy", "matplotlib", "pytest"}
    for p in HERE.glob("*.py"):
        text = p.read_text(encoding="utf-8")
        assert ("sys.path." + "insert") not in text or p.name == "conftest.py", p.name
        tree = ast.parse(text)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                names = [(node.module or "").split(".")[0]]
            else:
                continue
            for n in names:
                assert n in ok or n in own, (p.name, n)


def test_figure_fonts_and_dpi():
    pdf = HERE / "figures" / "x24d_audit.pdf"
    png = HERE / "figures" / "x24d_audit.png"
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
    names = {ln.split()[0].split("+")[-1] for ln in out.splitlines()[2:] if ln.strip()}
    assert names and names <= {"ArialMT", "Arial-BoldMT"}
    data = png.read_bytes()
    i = data.index(b"pHYs")
    ppx, ppy, unit = struct.unpack(">IIB", data[i + 4:i + 13])
    assert unit == 1 and abs(ppx * 0.0254 - 300) < 0.5 and abs(ppy * 0.0254 - 300) < 0.5
