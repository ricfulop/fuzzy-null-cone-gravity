"""Track 24E tests: hygiene, headline numbers, exact replays, C5 rules, erratum-51 grade flip,
one mutation per handoff field, figures and Lean.

Run: ./py.sh -m pytest -p no:cacheprovider -W error -v test_wave24e.py
"""
import copy
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
from pathlib import Path

import pytest

import common24e as c
import verdict

ROOT = c.ROOT
Q = c.Q
BANNED = bytes([111, 114, 120])
REPO = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True,
                           text=True, check=True).stdout.strip())
REL = ROOT.relative_to(REPO)


@pytest.fixture(scope="session", autouse=True)
def _cleanup_pyc():
    c.wait_for_load()  # light-load rule before the replays and Lean compiles
    yield
    for d in list(ROOT.rglob("__pycache__")):
        for f in d.iterdir():
            f.unlink()
        d.rmdir()


def read(rel):
    with (ROOT / rel).open() as fh:
        return json.load(fh)


def deliverable_files():
    return [p for p in ROOT.rglob("*") if p.is_file() and "__pycache__" not in p.parts
            and p.suffix != ".pyc"]


# ------------------------------------------------------------------ hygiene

def test_no_banned_token_in_files_or_paths():
    for p in deliverable_files():
        assert BANNED not in str(p.relative_to(ROOT)).lower().encode(), p
        with p.open("rb") as fh:
            assert BANNED not in fh.read().lower(), p


def test_json_is_strict_rfc8259():
    def bad(x):
        raise ValueError(x)
    for p in deliverable_files():
        if p.suffix == ".json":
            with p.open() as fh:
                json.loads(fh.read(), parse_constant=bad)


def test_decisions_no_duplicates():
    with (ROOT / "decisions.tsv").open() as fh:
        rows = [tuple(r) for r in csv.reader(fh, delimiter="\t")]
    assert len(rows) == len(set(rows))
    ids = [r[0] for r in rows[1:]]
    assert len(ids) == len(set(ids))


def test_design_gate_and_verdict_frozen_at_gate_commit():
    for f in ("design_gate.json", "verdict.py"):
        frozen = subprocess.run(["git", "show", f"{c.GATE_COMMIT}:{REL}/{f}"], cwd=REPO,
                                capture_output=True, check=True).stdout
        with (ROOT / f).open("rb") as fh:
            assert fh.read() == frozen, f


def test_constants_match_design_gate():
    g = read("design_gate.json")
    rows = {r["id"]: r for r in g["model"]["rows"]["family"]}
    for rid, (mom, a, b, _) in c.ROWS.items():
        assert rows[rid]["moment"] == mom and Q(rows[rid]["a"]) == a and Q(rows[rid]["b"]) == b
    assert [tuple(map(Q, p)) for p in g["windows"]["lambda_pieces"]] == list(c.LAMBDA_PIECES)
    assert tuple(map(Q, g["windows"]["L_window"])) == c.L_WINDOW
    assert tuple(map(Q, g["controls"]["positive"]["PC1_T6"]["point"])) == c.T6
    assert tuple(verdict.FROZEN_L) == tuple(g["windows"]["L_window"])


def test_vendor_manifest_matches_git():
    with (ROOT / "vendor" / "MANIFEST.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) >= 8
    for r in rows:
        with (ROOT / r["file"]).open("rb") as fh:
            data = fh.read()
        assert hashlib.sha256(data).hexdigest() == r["sha256"]
        src = subprocess.run(["git", "show", f"{r['commit']}:{r['path']}"], cwd=REPO,
                             capture_output=True, check=True).stdout
        assert src == data, r["file"]


def test_gap_ledger_commits_and_files_exist():
    with (ROOT / "gap_ledger.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["criterion"] for r in rows} == set(verdict.CRITERIA)
    for r in rows:
        if r["commit"] != "n/a":
            ok = subprocess.run(["git", "cat-file", "-e", f"{r['commit']}:{r['file']}"], cwd=REPO)
            assert ok.returncode == 0, r


# ------------------------------------------------------------------ L1-c one loop

def test_one_loop_enclosures_and_crosschecks():
    ol = read("certificates/one_loop_ab.json")
    x = read("vendor/x21g/one_loop.json")
    for r, rec in ol["rows"].items():
        for name, parts in rec.items():
            for p in ("A", "B"):
                lo, hi, mid = Q(parts[p]["lo"]), Q(parts[p]["hi"]), parts[p]["mid"]
                assert lo <= Q(mid) <= hi and float(hi - lo) < 1e-7
                assert abs(mid - parts[p]["float_check"]) < 1e-9
    r1 = ol["rows"]["R1"]
    assert abs(r1["source"]["A"]["mid"] - x["cf3"]["S_A_per_lambda"]) < 1e-9
    assert abs(r1["source"]["B"]["mid"] - x["cf3"]["S_B_per_lambda"]) < 1e-9
    ell = 2 * math.log(1 / 100)
    g0 = r1["g0"]["A"]["mid"] + ell * r1["g0"]["B"]["mid"]
    assert abs(g0 - x["g0_dressing_per_lambda"]) < 1e-9
    nominal = r1["source"]["A"]["mid"] + ell * r1["source"]["B"]["mid"]
    assert abs(nominal - x["cf3"]["S_nominal_per_lambda"]) < 1e-9
    assert ol["n8_identity"] == ["0", "0", "0"]
    assert all(abs(ol["float_crosscheck"][r]["hard_plus_N8_matter"]) < 1e-14 for r in c.ROW_IDS)
    assert ol["max_float_diff"] < 1e-11


# ------------------------------------------------------------------ L1-a support and boxes

def test_support_bounds():
    sp = read("certificates/support.json")
    assert sp["crosscheck_21g_R1"]["equal"] is True
    assert Q(sp["rows"]["R1"]["N_upper"]) == Q(40512868429, 2000000000)
    for r in c.ROW_IDS:
        assert sp["rows"][r]["method"] == verdict.SUPPORT_METHOD
        assert float(Q(sp["rows"][r]["N_upper"])) > sp["rows"][r]["numerical_estimate"] > 0


def test_bounding_boxes_certified():
    bb = read("certificates/bounding_boxes.json")["boxes"]
    assert len(bb) == 4
    for (lo, hi), rec in zip(c.LAMBDA_PIECES, bb.values()):
        assert [Q(x) for x in rec["lambda"]] == [lo, hi]
        assert [Q(x) for x in rec["L"]] == list(c.L_WINDOW)
        assert rec["tiled"] and rec["exact_facet_checks"]
        assert rec["worst_rho_bound"] <= 0.25
        assert all(Q(h) > 0 for h in rec["half_widths"])


def test_bounding_box_replay_first_piece():
    import island24e
    import support24e
    rec = island24e.piece_box(island24e.load_model(), support24e.load(), c.LAMBDA_PIECES[0], c.ELL_WINDOW)
    stored = read("certificates/bounding_boxes.json")["boxes"]["P1"]
    assert rec["half_widths"] == stored["half_widths"] and rec["sub_boxes"] == stored["sub_boxes"]


# ------------------------------------------------------------------ L1-b inner box

def test_inner_box_exact_replay():
    import witness24e
    data = read("certificates/inner_box.json")
    _, V = witness24e.matrix()
    r = [Q(x) for x in data["r"]]
    assert data["exact_replay"] is True
    assert witness24e.verify_box(V, data["vertex_certificates"], r)
    bad = copy.deepcopy(data["vertex_certificates"])
    k = next(iter(bad[0]["theta_basic"]))
    bad[0]["theta_basic"][k] = c.fstr(Q(bad[0]["theta_basic"][k]) + Q(1, 10**9))
    assert not witness24e.verify_box(V, bad, r)


# ------------------------------------------------------------------ L1-e interface

def test_c5_controls_rerun_and_reachability():
    import run_c5
    res = run_c5.run()
    stored = read("results/c5_runs.json")
    assert {k: v["got"] for k, v in res["runs"].items()} == {k: v["got"] for k, v in stored["runs"].items()}
    assert res["all_as_expected"] and all(res["reachable"].values())
    for name in verdict.POSITIVE:
        assert res["runs"][name]["got"] == "PASS"
    for name in verdict.NEGATIVE:
        assert res["runs"][name]["got"] == "REJECT"
    assert res["runs"]["U1"]["got"] == "UNDECIDED"


@pytest.fixture(scope="module")
def iface():
    from c5_interface import Interface
    return Interface()


@pytest.mark.parametrize("mutate,reason", [
    (lambda r: r.pop("lambda"), "lambda"),
    (lambda r: r.update(lnE=["-3", "-3"]), "W1"),
    (lambda r: r.update(lnE=["-81", "-5"], **{"lambda": ["1/100", "1/100"]}), "W2"),
    (lambda r: r.update(**{"lambda": ["1/50", "1/50"]}), "lambda outside"),
    (lambda r: r.update(cap_normalization="x^-4"), "cap"),
    (lambda r: r["light_content"].update(label="SM"), "light content"),
    (lambda r: r["slice"].update(f0="1/7"), "slice"),
    (lambda r: r["normalization"].update(mass_powers=[6, 10, 12, 16]), "normalization"),
    (lambda r: r["scheme"].update(tolerance=["0", "0", "-1/10", "0"]), "scheme"),
    (lambda r: r.update(coefficients=[[0.5, 0.5]] * 4), "coefficients"),
])
def test_c5_invalid_rules(iface, mutate, reason):
    from c5_interface import make_record
    rec = make_record(list(c.T6), Q(1, 800))
    assert iface.classify(rec)["class"] == "PASS"
    mutate(rec)
    out = iface.classify(rec)
    assert out["class"] == "INVALID" and any(reason.split()[0].lower() in x.lower() for x in out["reasons"])


def test_c5_scheme_tolerance_can_flip_pass(iface):
    from c5_interface import make_record
    rec = make_record(list(c.T6), Q(1, 800), tol=[1000, 0, 0, 0])
    assert iface.classify(rec)["class"] == "UNDECIDED"


# ------------------------------------------------------------------ L1-d, L1-f

def test_matching_and_budget():
    mt = read("results/matching.json")
    assert mt["delta"] == {"g0": "ANALYTIC_ZERO", "g2": "ANALYTIC_ZERO", "g3": "HYPOTHESIS_BOUND",
                           "g4": "HYPOTHESIS_BOUND"}
    assert mt["propagated"] and mt["T6_with_hypothesized_tolerance"] == "PASS"
    assert Q(mt["certified_tolerance_budget_g3_g4"]) >= Q(1, 4)
    assert all(Q(t) < Q(mt["certified_tolerance_budget_g3_g4"]) for t in mt["hypothesis"]["tolerance"])


def test_observable_map_recomputes():
    import observable24e
    assert observable24e.run() == read("observable_map.json")
    ob = read("observable_map.json")
    assert ob["X21G_statement_confirmed"] and ob["largest_gap_any_link1_coefficient_could_be_tested_GeV"] < 1e-18
    assert ob["LVK_GW230627_limits_km"] == {"cubic_I1_beta1_6PN": 17.1, "cubic_G3_beta2_5PN": 11.1,
                                            "quartic_C2_beta3_8PN": 18.3}
    assert set(verdict.REQUIRED_SOURCES) <= set(ob["sources"])


# ------------------------------------------------------------------ erratum 51

def test_verdict_computed_by_code_from_evidence():
    import results24e
    res = read("results.json")
    assert verdict.evaluate(res["evidence"]) == res["verdict"]
    fresh = results24e.run()
    assert fresh["evidence"] == res["evidence"] and fresh["verdict"] == res["verdict"]


def test_grade_flip_erratum51():
    res = read("results.json")
    grades = dict(res["verdict"]["grades"])
    assert res["verdict"]["verdict"] == "LINK1-CONDITIONAL"
    flipped = {k: "CERTIFIED" for k in grades}
    assert verdict.link1_verdict(flipped)["verdict"] == "LINK1-PASS"
    for k in grades:
        g = dict(grades)
        g[k] = "OBSTRUCTED"
        assert verdict.link1_verdict(g)["verdict"] == "LINK1-FAIL"
    # flipping only the non-certified criteria is what moves the verdict
    missing = [m["criterion"] for m in res["verdict"]["missing"]]
    g = dict(grades)
    for k in missing:
        g[k] = "CERTIFIED"
    assert verdict.link1_verdict(g)["verdict"] == "LINK1-PASS"
    for k in missing:
        g2 = dict(g)
        g2[k] = grades[k]
        assert verdict.link1_verdict(g2)["verdict"] == "LINK1-CONDITIONAL"


def test_evidence_mutation_moves_grades():
    ev = copy.deepcopy(read("results.json")["evidence"])
    ev["L1-b"]["positive"]["PC1_T6"].update({"class": "REJECT", "exact": True})
    assert verdict.evaluate(ev)["verdict"] == "LINK1-FAIL"
    ev = copy.deepcopy(read("results.json")["evidence"])
    ev["L1-g"] = {"a3_f0_rows": True, "general_light_content": True, "nonmaximal_susy_basis": True}
    ev["L1-d"]["delta"] = {k: "COMPUTED" for k in ev["L1-d"]["delta"]}
    assert verdict.evaluate(ev)["verdict"] == "LINK1-PASS"
    ev = copy.deepcopy(read("results.json")["evidence"])
    ev["L1-a"]["bounding_boxes"]["P4"]["exact_facet_checks"] = False
    assert verdict.grade_criteria(ev)["L1-a"] == "NUMERICAL"


HANDOFF_KEYS = sorted(read("wave24_handoff.json"))


def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, (int, float)):
        return v * 2 + 1
    if isinstance(v, str):
        return v + "x"
    if isinstance(v, list):
        return v[:-1] if v else ["x"]
    if isinstance(v, dict):
        out = dict(v)
        k = sorted(out)[0]
        out[k] = _mutate(out[k])
        return out
    return "x"


@pytest.mark.parametrize("key", HANDOFF_KEYS)
def test_handoff_field_mutation_detected(key):
    import results24e
    h = read("wave24_handoff.json")
    assert results24e.check_handoff(h) == []
    h[key] = _mutate(h[key])
    assert key in results24e.check_handoff(h)


# ------------------------------------------------------------------ figures

def test_figures_arial_only():
    pdffonts = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    from PIL import Image
    figs = sorted((ROOT / "figures").glob("*.pdf"))
    assert len(figs) >= 3
    for pdf in figs:
        out = subprocess.run([pdffonts, str(pdf)], capture_output=True, text=True, check=True).stdout
        names = {line.split()[0].split("+")[-1] for line in out.splitlines()[2:] if line.strip()}
        assert names and names <= {"ArialMT", "Arial-BoldMT"}, (pdf, names)
        png = pdf.with_suffix(".png")
        with Image.open(png) as im:
            assert round(im.info["dpi"][0]) == 300


# ------------------------------------------------------------------ Lean

def test_lean_file_is_generated_from_certificates():
    import lean_gen24e
    with (ROOT / "lean" / "Link1.lean").open() as fh:
        assert fh.read() == lean_gen24e.build()


def test_lean_compiles_clean_with_live_mutations():
    import lean_check24e
    st = lean_check24e.run()
    assert st["exit"] == 0 and st["warnings"] == 0 and st["errors"] == 0
    assert st["sorry"] == 0 and st["native_decide"] == 0
    assert st["axioms_ok"] and st["axioms_reported_for"] == len(lean_check24e.THEOREMS)
    assert st["live_mutations"] >= 3 and all(m["live"] for m in st["mutations"])
    stored = read("lean/status.json")
    assert stored["theorems"] == st["theorems"] and stored["live_mutations"] == st["live_mutations"]


# ------------------------------------------------------------------ report

def test_report_structure():
    with (ROOT / "report.md").open() as fh:
        text = fh.read()
    for label in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN"):
        assert label in text
    assert "## Honest Open Limits" in text
    assert text.rstrip().split("## ")[-1].startswith("Honest Open Limits")
    res = read("results.json")
    assert res["verdict"]["verdict"] in text
    assert not re.search(r"\$\s*\d", text.replace("\\$", ""))
