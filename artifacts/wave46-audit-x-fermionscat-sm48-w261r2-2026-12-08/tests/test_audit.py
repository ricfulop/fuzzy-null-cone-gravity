"""Audit-stage tests of the W46-XFERMIONSCAT deliverables (run with pytest -W error -p no:cacheprovider).

They check the committed records rather than recomputing the probes: the Task-0 freeze, the import policy,
hygiene, the verdict and its recount, the W45 reducer replay, strict JSON without timings, the Lean status and
its literals against the records, the figure audit, and the file/line references of report.md.
"""
from __future__ import annotations

import ast
import copy
import hashlib
import importlib.util
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
ROOT = LANE.parents[1]
RES = LANE / "results"
LANE_REL = "exploratory/wave46_audit_x_fermionscat_sm48_w261r2"
W45_REL = "exploratory/wave45_fermionscat_sm48_chiral_w261r2"
W43_REL = "exploratory/wave43_w26_1r2_uv_gate_patch"
TASK0 = "552534e57aed4d9fe8bc3a59ed97470a2e5e4cab"
AUDITED = "6578ac8c9a83c7c8027b67e0bb4f1df08a04161e"
COMMITTED_PAIR = ["SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE", "POLE_FREE_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING"]

if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))


def _reject(token: str):
    raise ValueError(f"non-finite JSON constant {token}")


def strict(path: Path):
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def git_bytes(spec: str) -> bytes:
    return subprocess.run(["git", "show", spec], cwd=ROOT, capture_output=True, check=True).stdout


def _module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


V = _module("w46_audit_verdict", LANE / "verdict.py")


@pytest.fixture(scope="module")
def inputs():
    return strict(RES / "verdict_inputs.json")


@pytest.fixture(scope="module")
def verdict():
    return strict(RES / "verdict.json")


# ---------------------------------------------------------------------------
@pytest.mark.parametrize("rel", ["design_gate.json", "verdict.py", "tests/test_gate.py"])
def test_task0_files_unchanged(rel):
    assert git_bytes(f"{TASK0}:{LANE_REL}/{rel}") == (LANE / rel).read_bytes()


def test_task0_commit_precedes_probe_records():
    files = subprocess.run(["git", "show", "--name-only", "--format=", TASK0], cwd=ROOT, capture_output=True,
                           text=True, check=True).stdout.split()
    assert sorted(files) == sorted(f"{LANE_REL}/{r}" for r in ("design_gate.json", "verdict.py", "tests/test_gate.py"))


def test_import_policy_and_harness_launches():
    A = _module("w46_audit_assemble", LANE / "a_assemble_verdict.py")
    scan = A.import_policy_scan()
    assert scan["findings"] == {}
    assert scan["harness_launches"], "the child harness must be launched somewhere"
    assert all(x["isolated_flags"] for x in scan["harness_launches"])
    # The harness itself imports audited modules only inside functions.
    tree = ast.parse((LANE / "w45_child_replay.py").read_text(encoding="utf-8"))
    top = {n.names[0].name.split(".")[0] for n in tree.body if isinstance(n, ast.Import)}
    top |= {n.module.split(".")[0] for n in tree.body if isinstance(n, ast.ImportFrom) and n.module}
    assert not (top & A.w45_module_stems() - {p.stem for p in A.lane_py_files()})


def test_hygiene_clean():
    H = _module("w46_audit_hygiene", LANE / "hygiene.py")
    res = H.run_check()
    assert res["clean"], res
    assert res["lane"]["files"] > 0


def test_no_bytecode_in_lane():
    assert not [p for p in LANE.rglob("*") if p.suffix == ".pyc" or p.name == "__pycache__"]


# ---------------------------------------------------------------------------
def test_verdict_rederived_byte_for_byte(inputs):
    assert V.dump_strict_json(V.evaluate(inputs)) == (RES / "verdict.json").read_text(encoding="utf-8")


def test_verdict_recount(inputs, verdict):
    assert verdict["audited_final_commit"] == AUDITED
    assert verdict["refute_triggers_fired"] == sorted(k for k, v in inputs["refute_triggers"].items() if v)
    assert verdict["amend_triggers_fired"] == sorted(k for k, v in inputs["amend_triggers"].items() if v)
    assert verdict["notes_raised"] == sorted(k for k, v in inputs["notes"].items() if v)
    assert all(inputs["scope_invariants"].values())
    assert verdict["verdict"] == "REFUTED" and verdict["rule_applied"] == "1:any_refute_trigger"
    assert verdict["refute_triggers_fired"] == ["R.frozen_verdict_flip"]
    assert len(verdict["amend_triggers_fired"]) == 9 and len(verdict["notes_raised"]) == 6
    assert not any(verdict["honest_scope_policy"].values())


def test_verdict_tamper_probes(inputs):
    t = copy.deepcopy(inputs)
    t["refute_triggers"]["R.frozen_verdict_flip"] = False
    assert V.evaluate(t)["verdict"] == "AMENDED"
    for k in t["amend_triggers"]:
        t["amend_triggers"][k] = False
    assert V.evaluate(t)["verdict"] == "VERIFIED_PASS"
    t["scope_invariants"]["S.file_scope"] = False
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(t)
    t = copy.deepcopy(inputs)
    t["audited_final_commit"] = "0" * 40
    with pytest.raises(V.IncompleteAuditError):
        V.evaluate(t)


def test_w45_reducer_replay(inputs):
    rep = strict(RES / "w45_verdict_replay.json")
    assert rep["committed_pair"] == COMMITTED_PAIR
    fs, ss = rep["frozen_sets"], rep["sensitivity_sets"]
    assert [fs["F1"]["verdict"], fs["F1"]["sub_verdict"]] == COMMITTED_PAIR
    assert [fs["F3"]["verdict"], fs["F3"]["sub_verdict"]] == COMMITTED_PAIR
    assert fs["F2"]["verdict"] == "REFUTED"
    assert any("P3.live_w261r2_all_4_sectors_scored" in r for r in fs["F2"]["reasons"])
    assert ss["S_c_hh_repair_only"]["verdict"] == "REFUTED"
    assert [ss["S_gamma_psi_repair_only"]["verdict"], ss["S_gamma_psi_repair_only"]["sub_verdict"]] == COMMITTED_PAIR
    nc = ss["S_F2_without_strict_improvement_clause"]
    assert [nc["verdict"], nc["sub_verdict"]] == COMMITTED_PAIR
    flip = any(fs[k]["pair_differs_from_committed"] for k in ("F1", "F2", "F3"))
    assert inputs["refute_triggers"]["R.frozen_verdict_flip"] is flip is True
    assert rep["reducer_blobs_match_audited_commit"] is True
    for name, rec in rep["reducer_files"].items():
        blob = subprocess.run(["git", "rev-parse", f"{AUDITED}:{W45_REL}/{name}"], cwd=ROOT, capture_output=True,
                              text=True, check=True).stdout.strip()
        assert rec["blob"] == blob
        assert rec["sha256"] == hashlib.sha256(git_bytes(f"{AUDITED}:{W45_REL}/{name}")).hexdigest()


def test_custody_and_w45_replay_record():
    c = strict(RES / "c_custody_replay.json")
    assert c["audited_final_commit"] == AUDITED
    cu = c["custody"]
    for k in ("C1_frozen_files_identical", "C2_ancestry_ok", "C3_freeze_tree_without_outputs",
              "C4_lane_unchanged_on_main", "C5_lane_mirror_parity", "C6_no_quarantined_ancestor"):
        assert cu[k] is True, k
    assert cu["custody_breach"] is False
    r = c["replay"]
    assert r["reproduce_check"]["exit"] == 0 and r["hygiene_check"]["exit"] == 0
    assert r["pytest"]["passed"] == 15 and r["pytest"]["other_outcomes"] is False
    assert r["lean"]["theorem_count"] == 34
    assert r["lean"]["mutations_rejected"] == r["lean"]["mutations_total"] == 22
    assert r["replay_breach"] is False


# ---------------------------------------------------------------------------
TIMING_KEY = re.compile(r"(^|_)(runtime|elapsed|seconds|duration|timestamp|wall_?clock|date|timing|time_s)(_|$)",
                        re.IGNORECASE)


def _keys(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield k
            yield from _keys(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _keys(v)


@pytest.mark.parametrize("path", sorted(RES.glob("*.json")), ids=lambda p: p.name)
def test_records_strict_json_without_timings(path):
    doc = strict(path)
    assert isinstance(doc.get("schema_version"), str)
    for key in ("audited_final_commit", "audited_commit"):
        if key in doc:
            assert doc[key] == AUDITED, key
    assert not [k for k in _keys(doc) if TIMING_KEY.search(str(k))]
    assert path.read_text(encoding="utf-8").endswith("\n")


def test_static_evidence_lines_verified():
    s = strict(RES / "s_static_evidence.json")
    assert s["all_evidence_lines_verified"] is True
    assert len(s["report_statements"]["contradicted_statements"]) == 5


# ---------------------------------------------------------------------------
def _lean_source() -> str:
    return (LANE / "lean" / "W46XFermionScat.lean").read_text(encoding="utf-8")


def test_lean_status_record():
    st = strict(RES / "lean_status.json")
    src = re.sub(r"/-.*?-/", "", re.sub(r"--[^\n]*", "", _lean_source()), flags=re.DOTALL)
    assert st["lean_version"].startswith("4.36.0 ")
    assert st["compile_exit"] == 0 and st["warning_lines"] == 0 and st["error_lines"] == 0
    assert st["forbidden_tokens"] == [] and "sorry" not in src and "import " not in src
    assert st["theorem_count"] == len(re.findall(r"^\s*theorem\s", src, flags=re.MULTILINE)) == len(st["theorems"])
    assert st["mutations_rejected"] == st["mutations_total"] >= 30
    assert all(m["target_unique"] and m["rejected"] for m in st["mutations"])
    assert set(st["axioms_seen"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert st["axiom_reports"] == st["theorem_count"] and st["lean_clean"] is True


def _rat(src: str, pattern: str) -> Fraction:
    m = re.search(pattern, src)
    assert m, pattern
    return Fraction(int(m.group(1)), int(m.group(2)))


def test_lean_literals_match_records():
    src = _lean_source()
    p1 = strict(RES / "p1_rebuild.json")
    p2 = strict(RES / "p2_species_audit.json")
    p3 = strict(RES / "p3_taylor_gate_audit.json")
    row = p1["child_replay"]["mech_c_sm48_hybrid"]["dense_linear_violation_window"]["rows"][0]
    q = _rat(src, r"\(-(\d+) : Rat\) / (\d+)\n")
    assert -q == Fraction(repr(row["audit_lin"]))
    err = _rat(src, r"10 \* \(\((\d+) : Rat\) / (\d+)\)\) :=")
    assert err == Fraction(repr(row["audit_err_lin"]))
    slack = _rat(src, r"-\(\((\d+) : Rat\) / (\d+) \+")
    w45_gate = json.loads(git_bytes(f"{AUDITED}:{W45_REL}/design_gate.json"))
    assert -slack == Fraction(repr(w45_gate["pillar_P1_chiral_5channel_smatrix"]["thresholds"]["uv_linear_min_pw_ge"]))
    m = re.search(r"\(\(40099 : Rat\) \* 10000000000000 - (\d+) \* (\d+)\)", src)
    assert Fraction(int(m.group(1)) * int(m.group(2))) == Fraction(
        repr(p2["extensions"]["horizon_full"]["alpha_max_100_5"]["lambda_GeV"]))
    claim = _rat(src, r"10 \* \(\((\d+) : Rat\) / (\d+)\)\n")
    ex = p3["extraction"]["mech_c_sm48_hybrid"]
    assert claim == Fraction(repr(ex["w45_claimed_max_cauchy_rel_err"]))
    obs = _rat(src, r"< \((\d+) : Rat\) / (\d+) :=")
    assert obs == Fraction(repr(ex["max_w45_rel_dev_vs_reference"]))
    wall = p3["wall"]["mech_c_sm48_hybrid"]
    assert Fraction(wall["coef_c_4psi"]) == Fraction(1, 25) and Fraction(wall["coef_abs_c_hpsi"]) == Fraction(-1, 19500)
    assert Fraction(wall["slope_exact"]) == 780
    assert p2["hw"]["c_W_SM48"] == p3["proton_decay"]["c_W"] == "73/30"
    # c_hh enters rn_wgc_5x5 with +3/25: the recorded matched-minus-strict shift equals (3/25) g0 per mechanism.
    for mech in ("mech_b_sm48_pole_free", "mech_c_sm48_hybrid"):
        live = p3["live"][mech]["audit_inputs"]
        k5 = "W26_1R_witness_rn_wgc_5x5"
        d = (live["Lambda_SMG|matched|dimensionless_M"]["coupled_multichannel_margins"][k5]
             - live["Lambda_SMG|strict|dimensionless_M"]["coupled_multichannel_margins"][k5])
        g0 = float(p3["extraction"][mech]["rows"]["g0_R4"]["audit_reference_closed_form"])
        assert abs(d - 0.12 * g0) < 1e-8
        assert (live["Lambda_SMG|repaired|dimensionless_M"]["coupled_multichannel_margins"][k5]
                == live["Lambda_SMG|strict|dimensionless_M"]["coupled_multichannel_margins"][k5])


# ---------------------------------------------------------------------------
def test_figures_audit_record():
    rec = strict(RES / "figures_audit.json")
    assert rec["arial_only"] and rec["all_png_300_dpi"] and rec["all_banned_token_free"] and rec["layout_clean"]
    assert len(rec["figures"]) == 4
    for stem, f in rec["figures"].items():
        for kind in ("pdf", "png"):
            assert hashlib.sha256((LANE / f[kind]).read_bytes()).hexdigest() == f[f"{kind}_sha256"], stem
        assert f["case"] and f["resolution"] and f["slope_rule"]
        assert f["axes_titles"] == 0 and not f["text_overlaps"] and not f["text_off_canvas"]
        assert b"CreationDate" not in (LANE / f["pdf"]).read_bytes()


# ---------------------------------------------------------------------------
REF = re.compile(r"(?<![\w/.-])(W45/|W43/)?((?:lean/|tests/|results/)?[A-Za-z0-9_.-]+\.(?:py|lean|json|md|tsv)):"
                 r"(\d+)(?:-(\d+))?")


def _line_count(prefix: str | None, rel: str) -> int:
    if prefix == "W45/":
        data = git_bytes(f"{AUDITED}:{W45_REL}/{rel}")
    elif prefix == "W43/":
        data = git_bytes(f"HEAD:{W43_REL}/{rel}")
    else:
        data = (LANE / rel).read_bytes()
    return data.count(b"\n") + (0 if data.endswith(b"\n") else 1)


def test_report_file_line_references_exist():
    text = (LANE / "report.md").read_text(encoding="utf-8")
    refs = REF.findall(text)
    assert len(refs) >= 30
    bad = []
    for prefix, rel, a, b in refs:
        n = _line_count(prefix or None, rel)
        if not (1 <= int(a) <= n and (not b or int(a) <= int(b) <= n)):
            bad.append(f"{prefix}{rel}:{a}{'-' + b if b else ''} (file has {n} lines)")
    assert not bad, bad


def test_report_states_the_frozen_verdict(verdict):
    text = (LANE / "report.md").read_text(encoding="utf-8")
    assert f"**{verdict['verdict']}**" in text
    assert AUDITED[:8] in text and TASK0[:8] in text
    for trig in verdict["refute_triggers_fired"] + verdict["amend_triggers_fired"] + verdict["notes_raised"]:
        assert trig in text, trig
