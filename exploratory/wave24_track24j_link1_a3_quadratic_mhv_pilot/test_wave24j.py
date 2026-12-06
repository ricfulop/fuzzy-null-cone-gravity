"""Track 24J tests: hygiene, headline numbers, handoff mutations, grade flips (erratum 51), C5 v2.1, Lean.

Run from this folder:  ./py.sh -m pytest -p no:cacheprovider -W error -v test_wave24j.py
"""
from copy import deepcopy
import csv
import filecmp
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys

import pytest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common24j as c  # noqa: E402
import verdict  # noqa: E402

BANNED = chr(111) + chr(114) + chr(120)
GATE_COMMIT = "4424097df18f6f40ae33ff6b90c94d8a8cc8087e"
REL = "exploratory/wave24_track24j_link1_a3_quadratic_mhv_pilot"
MIRROR = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
              "wave24-track24j-link1-a3-quadratic-mhv-pilot-2026-12-04")
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def load(rel):
    return c.read_json(rel)


def deliverable_files():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts
                  and p.suffix != ".pyc")


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for p in sorted(HERE.rglob("*.pyc")):
        p.unlink()
    for d in sorted(HERE.rglob("__pycache__"), reverse=True):
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()


# ------------------------------------------------------------------ hygiene

def test_banned_token_absent_from_names_and_bytes():
    hits = []
    for p in deliverable_files():
        rel = str(p.relative_to(HERE)).lower()
        with open(p, "rb") as fh:
            data = fh.read().lower()
        if BANNED in rel or BANNED.encode() in data:
            hits.append(rel)
    assert hits == []


def test_every_json_is_strict():
    def reject(value):
        raise ValueError(value)
    files = [p for p in deliverable_files() if p.suffix == ".json"]
    assert len(files) >= 15
    for p in files:
        with open(p) as fh:
            json.load(fh, parse_constant=reject)


@pytest.mark.parametrize("stem", ["fig_h10_enclosure", "fig_a3_conditional", "fig_null_ray"])
def test_figures_arial_only_and_300dpi(stem):
    pdf, png = HERE / "figures" / f"{stem}.pdf", HERE / "figures" / f"{stem}.png"
    out = subprocess.run([PDFFONTS, str(pdf)], capture_output=True, text=True, check=True).stdout
    fonts = {line.split()[0].split("+", 1)[-1] for line in out.splitlines()[2:] if line.strip()}
    assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}
    from PIL import Image
    with Image.open(png) as im:
        dpi = im.info["dpi"]
    assert abs(dpi[0] - 300) < 0.5 and abs(dpi[1] - 300) < 0.5


def test_figure_code_has_no_mathtext():
    with open(HERE / "figures.py") as fh:
        assert "$" not in fh.read()


def test_decisions_tsv_unique_rows_and_ids():
    with open(HERE / "decisions.tsv", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    body = [tuple(r) for r in rows[1:]]
    assert len(body) == len(set(body))
    ids = [r[0] for r in body]
    assert len(ids) == len(set(ids)) and len(ids) >= 15


def test_gate_files_unchanged_since_gate_commit():
    gate = load("design_gate.json")
    for name, digest in gate["gate_file_sha256"].items():
        assert c.sha256_file(name) == digest, name
    committed = subprocess.run(["git", "show", f"{GATE_COMMIT}:{REL}/design_gate.json"], cwd=HERE,
                               capture_output=True, check=True).stdout
    with open(HERE / "design_gate.json", "rb") as fh:
        assert fh.read() == committed


def test_inputs_match_manifest():
    with open(HERE / "inputs/manifest.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 30
    for r in rows:
        assert c.sha256_file(r["local_path"]) == r["sha256"], r["local_path"]


def test_mirror_is_byte_identical():
    cmp = filecmp.dircmp(HERE, MIRROR, ignore=["__pycache__"])

    def walk(d):
        diffs = list(d.left_only) + list(d.right_only) + list(d.diff_files) + list(d.funny_files)
        _, mismatch, errors = filecmp.cmpfiles(d.left, d.right, d.common_files, shallow=False)
        diffs += mismatch + errors
        for sub in d.subdirs.values():
            diffs += walk(sub)
        return diffs
    assert walk(cmp) == []


def test_cpu_budget_respected():
    ledger = load("results/cpu_ledger.json")
    assert ledger["total_cpu_s"] <= 7200
    assert all(e["cpu_s"] <= c.JOB_CPU_CAP_S for e in ledger["entries"])
    tot = ledger["totals_cpu_s"]
    assert tot.get("A", 0) <= 900 and tot.get("B", 0) <= 3600 and tot.get("C", 0) <= 900
    assert all(e["load_1min_at_start"] is None or e["load_1min_at_start"] <= c.LOAD_LIMIT
               for e in ledger["entries"] if e["part"] in ("A", "B", "C"))


# ------------------------------------------------------------------ headline numbers

def test_g0_headline():
    h = load("h10/enclosure.json")
    assert h["rigorous"] is True
    slack = {p: Q(v["min_slack"]) for p, v in h["pieces"].items()}
    assert slack == {"P1": Q(10611081453, 200000000), "P2": Q(2643652653, 100000000),
                     "P3": Q(13035909061, 1000000000), "P4": Q(3076623061, 500000000)}
    assert min(slack.values()) > c.MARGIN
    for f, v in h["float_crosscheck"].items():
        assert v["primary_inside_enclosure"] and v["diagnostic_inside_enclosure"], f
    for f, v in h["x24h_table_reproduction"].items():
        assert v["abs_diff"] < 1e-12, f
    # same integrand: cf3 row with kernel s^-3 equals the cf5 row on the same q interval
    assert h["H_diagnostic_kernel_plus_2"]["R1"]["lo"] == h["H_primary"]["R3"]["lo"]
    assert h["H_diagnostic_kernel_plus_2"]["R2"]["hi"] == h["H_primary"]["R4"]["hi"]


def test_g1_g2_headline():
    t = load("pilot/transcription.json")
    assert t["G2"]["coefficients"] == {"R1": "313/2500", "R2": "629/20000", "R3": "0", "R4": "0"}
    for r in ("R1", "R2"):
        _, a, b, _ = c.ROWS[r]
        assert Q(t["G2"]["coefficients"][r]) == c.beta_moment(1, a, b) == (a + b) / 2
    assert t["G1"]["checks"]["bkz_612_a3sq_coefficient"] == "-1"
    assert Q(t["G1"]["checks"]["bosonic_613_slack_lower"]) > 4
    sw = t["G2"]["x24h_x01_pattern_recomputed_under_swapped_map"]
    assert abs(sw["R3"]["smeared_float"] - 9.95) < 0.01 and abs(sw["R4"]["smeared_float"] - 39.29) < 0.01


def test_g3_headline():
    g3 = load("pilot/g3_replay.json")
    assert sum(v["sub_boxes_replayed"] for v in g3["boxes"].values()) == 83234
    assert all(v["equal"] and v["tiled"] and v["regular_C_certified"] for v in g3["boxes"].values())
    assert g3["widths_24h"]["equal"] is True
    assert g3["n8_control"]["observed"] == "RECOVERED" and g3["n8_control"]["corner_targets_checked"] > 0


def test_g4_headline():
    g4 = load("pilot/g4.json")
    for p, v in g4["pieces"].items():
        assert v["unbounded_ray_certified"] is True and v["finite_joint_bound"] is None, p
        assert all(cn["certified"] for cn in v["null_direction_corners"]), p
        d = v["diagnostics_conditional"]
        assert Q(d["slice_g0_inner_abs_a3_reach"]) <= Q(d["slice_g0_outer_abs_a3_upper"])
        assert d["slice_g0_outer_row"] in ("R1", "R2")


def test_results_labels_recomputed():
    res = load("results.json")
    assert res["pilot_label"] == verdict.pilot_label(verdict.pilot_verdict(res["grades"], "G2"))
    assert res["pilot_label"] == "PILOT-FAIL [G2-structural, G4-structural]"
    assert res["sensitivity_label"] == "PILOT-FAIL [G4-structural]"
    assert res["l1g"]["grade"] == "OPEN"
    assert res["link1_verdict"]["verdict"] == "LINK1-CONDITIONAL"
    assert res["c5_v21"]["grade"] == "READY" and res["c5_v21"]["records"] == 85
    assert res["next_step"]["name"].startswith("R5 lift")
    assert all(v == "PASS" or v == "NOT-APPLICABLE" for v in res["controls"].values())
    assert res["cpu"]["remote_usd"] == 0


# ------------------------------------------------------------------ handoff: rebuild and one mutation per field

@pytest.fixture(scope="module")
def rebuilt():
    import results_build
    res = results_build.build()
    return res, results_build.handoff(res)


def test_handoff_and_results_match_rebuild(rebuilt):
    res, hand = rebuilt
    assert load("wave24_handoff.json") == json.loads(c.dumps(hand))
    assert load("results.json") == json.loads(c.dumps(res))


HANDOFF_FIELDS = sorted(load("wave24_handoff.json"))


@pytest.mark.parametrize("field", HANDOFF_FIELDS)
def test_handoff_field_mutation_detected(rebuilt, field):
    _, hand = rebuilt
    truth = json.loads(c.dumps(hand))
    mutated = deepcopy(load("wave24_handoff.json"))
    value = mutated[field]
    mutated[field] = ({"mutated": True} if isinstance(value, dict) else
                      [*value, "mutated"] if isinstance(value, list) else
                      (not value) if isinstance(value, bool) else
                      (value + 1) if isinstance(value, (int, float)) else f"{value}-mutated")
    assert mutated != truth


# ------------------------------------------------------------------ grade flips (erratum 51)

def grades_from_files():
    h = load("h10/enclosure.json")
    t = load("pilot/transcription.json")
    g3 = load("pilot/g3_replay.json")
    g4 = load("pilot/g4.json")
    return h, t, g3, g4


def test_flip_g0():
    h, *_ = grades_from_files()
    assert verdict.grade_g0(h)["grade"] == "PASS"
    m = deepcopy(h); m["pieces"]["P4"]["min_slack"] = "0"
    assert verdict.grade_g0(m)["grade"] == "FAIL"
    m = deepcopy(h); m["rigorous"] = False
    assert verdict.grade_g0(m)["grade"] == "FAIL"


def test_flip_g1():
    _, t, *_ = grades_from_files()
    assert verdict.grade_g1(t["G1"])["grade"] == "PASS"
    assert verdict.grade_g1(t["G1_negative_control_factor_2"])["grade"] == "FAIL"
    m = deepcopy(t["G1"]); m["checks"]["n8_slice_a3_zero"] = False
    assert verdict.grade_g1(m)["grade"] == "FAIL"


def test_flip_g2():
    _, t, *_ = grades_from_files()
    g = verdict.grade_g2_literal(t["G2"])
    assert (g["grade"], g["kind"]) == ("FAIL", "structural")
    m = deepcopy(t["G2"]); m["coefficients"] = {"R1": "0", "R2": "0", "R3": "199/20", "R4": "393/10"}
    assert verdict.grade_g2_literal(m)["grade"] == "PASS"
    assert verdict.grade_g2_channel(t["G2"])["grade"] == "PASS"
    m = deepcopy(t["G2"]); m["coefficients"] = {r: "0" for r in c.ROW_IDS}
    assert verdict.grade_g2_channel(m)["grade"] == "FAIL"


def test_flip_g3():
    *_, g3, _ = grades_from_files()
    assert verdict.grade_g3(g3)["grade"] == "PASS"
    m = deepcopy(g3); m["boxes"]["P2"]["equal"] = False
    assert verdict.grade_g3(m)["grade"] == "FAIL"


def test_flip_g4_and_pilot():
    res = load("results.json")
    grades = deepcopy(res["grades"])
    *_, g4 = grades_from_files()
    assert all(v["grade"] == "OPEN" and v["kind"] == "structural" for v in verdict.grade_g4(g4).values())
    m = deepcopy(g4)
    for p in m["pieces"].values():
        p.update(finite_joint_bound="100", exclusion_margin="1", unbounded_ray_certified=False)
    flipped = verdict.grade_g4(m)
    assert all(v["grade"] == "PASS" for v in flipped.values())
    grades["G4"] = flipped
    assert verdict.pilot_verdict(grades, "G2_channel")["verdict"] == "A3-BOUND-CERTIFIED"
    assert verdict.pilot_verdict(grades, "G2")["verdict"] == "PILOT-FAIL"
    m["pieces"]["P1"]["exclusion_margin"] = "0"
    grades["G4"] = verdict.grade_g4(m)
    assert verdict.pilot_verdict(grades, "G2_channel")["verdict"] == "A3-BOUND-PARTIAL"
    grades["G0"] = {"grade": "FAIL", "kind": "data", "reason": ""}
    v = verdict.pilot_verdict(grades)
    assert v["stop_rule"] is True and v["failures"] == [("G0", "data")]


def test_flip_link1_and_l1g():
    res = load("results.json")
    base = res["link1_grades_input"]
    assert verdict.link1(base)["verdict"] == "LINK1-CONDITIONAL"
    assert verdict.link1(dict(base, **{"L1-g": "OBSTRUCTED"}))["verdict"] == "LINK1-FAIL"
    pf = {"verdict": "A3-BOUND-PARTIAL", "failures": [], "stop_rule": False, "g4_pass_pieces": ["P1"]}
    assert verdict.l1g_grade(pf)["progress"].startswith("PARTIAL-PROGRESS")


def test_flip_c5():
    rep = load("c5/replay_v21.json")
    assert verdict.c5_grade(rep)["grade"] == "READY"
    m = deepcopy(rep); m["groups"]["V_series"][0]["got"] = "PASS"
    assert verdict.c5_grade(m)["grade"] == "NOT-READY"
    m = deepcopy(rep); m["fixes"]["X03"] = False
    assert verdict.c5_grade(m)["grade"] == "NOT-READY"
    m = deepcopy(rep); m["expected_count"] = 84
    assert verdict.c5_grade(m)["grade"] == "NOT-READY"


def test_flip_next_step():
    res = load("results.json")
    pilot = res["pilot_verdict"]
    cands = [dict(x) for x in load("design_gate.json")["next_step_candidates"]]
    for i, x in enumerate(cands):
        x["precondition_met"] = i in (0, 1, 2)
    assert verdict.next_step(pilot, cands)["name"].startswith("R5 lift")
    cands[0]["precondition_met"] = False
    assert verdict.next_step(pilot, cands)["name"].startswith("24H route (a)")


# ------------------------------------------------------------------ C5 v2.1

def test_c5_replay_classes():
    rep = load("c5/replay_v21.json")
    exp = load("design_gate.json")["c5_v21"]["expected"]
    assert rep["counts"] == {"24E": 17, "X24E": 20, "24H_adversarial": 15, "X24H_adversarial": 25, "V_series": 8}
    for grp, rows in rep["groups"].items():
        for r in rows:
            assert r["got"] == r["expected"] and not r["crashed"], (grp, r["name"])
    assert {r["name"]: r["got"] for r in rep["groups"]["V_series"]} == exp["V_series"]
    assert all(rep["fixes"][k] is True for k in ("X02", "X03", "X04", "X06"))
    for r in rep["raw_unreviewed"]:
        assert r["got"] == r["expected"], r["name"]


def test_c5_v_series_reclassified_live():
    import c5_interface_v21 as v21
    import c5_replay_v21 as rp
    own = v21.Classifier()
    exp = load("design_gate.json")["c5_v21"]["expected"]["V_series"]
    rows = rp.classify_all(own, own, rp.v_series(), exp)
    assert all(r["got"] == r["expected"] for r in rows)


# ------------------------------------------------------------------ Lean

def test_lean_status():
    s = load("lean/status.json")
    assert s["file_sha256"] == c.sha256_file("lean/Pilot24J.lean")
    assert s["lean_version"].startswith("Lean (version 4.36.0")
    assert s["exit_code"] == 0 and s["warnings"] == 0 and s["errors"] == 0
    assert s["sorry_free"] and s["native_decide_free"] and s["imports"] == []
    assert s["axioms_ok"] and s["axioms_printed_for_every_theorem"]
    assert s["mutations_killed"] == len(s["mutations"]) >= 3
