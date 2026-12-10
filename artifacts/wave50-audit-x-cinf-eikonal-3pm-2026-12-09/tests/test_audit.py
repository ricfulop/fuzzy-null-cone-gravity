"""W50-XCINF-EIKONAL audit records: schema, frozen reduction, Spark custody, repair sets, hygiene, manifest.

Run: pytest -W error -p no:cacheprovider exploratory/wave50_audit_x_cinf_eikonal_3pm/tests
"""
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
RES = LANE / "results"
REPO = LANE.parents[1]
FREEZE = "ccbb33ecafa41fa7b3a7240327b67898fac14045"


def _load(name):
    spec = importlib.util.spec_from_file_location(f"w50_{name}", LANE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _json(name):
    with open(RES / name) as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def frozen():
    return _load("verdict")


@pytest.fixture(scope="module")
def evidence():
    return _json("evidence.json")


@pytest.fixture(scope="module")
def ledger():
    return _json("spark_ledger.json")


def test_task0_files_equal_freeze_commit():
    lane_rel = json.loads((LANE / "design_gate.json").read_text())["lane"]
    for name in ("design_gate.json", "verdict.py", "tests/test_gate.py"):
        frozen_bytes = subprocess.run(["git", "-C", str(REPO), "show", f"{FREEZE}:{lane_rel}/{name}"],
                                      capture_output=True, check=True).stdout
        assert (LANE / name).read_bytes() == frozen_bytes, name


def test_evidence_matches_frozen_schema(frozen, evidence):
    assert frozen.validate(frozen.DESIGN["evidence_schema"], evidence) == []


def test_committed_verdict_is_the_frozen_reduction(frozen, evidence):
    committed = _json("verdict.json")
    out = frozen.evaluate(evidence)
    for key in ("verdict", "invalid", "refute", "amend", "schema_errors"):
        assert committed[key] == out[key], key
    assert committed["evidence_sha256"] == sha256((RES / "evidence.json").read_bytes()).hexdigest()
    assert committed["verdict_py_sha256"] == sha256((LANE / "verdict.py").read_bytes()).hexdigest()
    assert committed["design_gate_sha256"] == sha256((LANE / "design_gate.json").read_bytes()).hexdigest()
    assert out["verdict"] in frozen.DESIGN["verdicts"]


def test_analysis_check_reproduces_outputs():
    p = subprocess.run([sys.executable, "-I", "-B", str(LANE / "analysis.py"), "--check"],
                       capture_output=True, text=True, cwd=str(LANE))
    assert p.returncode == 0, p.stdout + p.stderr


def test_spark_payloads_rehash_to_ledger(ledger):
    harvest = _load("harvest")
    assert harvest.verify()
    assert ledger["payload_sha_ok"] and not ledger["problems"]
    assert all(ledger["identity"].values())
    assert set(ledger["payload_checks"]) == {f"{k}.json" for k in harvest.KINDS}


def test_spark_compute_contract(ledger):
    spark = json.loads((LANE / "design_gate.json").read_text())["spark"]
    led = ledger["ledger"]
    assert led["host"].split(".")[0] == spark["host"] and led["arch"] == spark["arch"]
    assert 1 <= led["max_workers"] <= spark["max_workers"]
    assert led["omp_threads"] == spark["omp_threads"] and led["openblas_threads"] == spark["openblas_threads"]
    assert led["mem_available_kib"] >= spark["min_mem_available_kib"]
    assert 0 < led["peak_rss_sum_mb"] <= spark["max_peak_rss_sum_mb"]
    assert led["paid_usd"] == 0 and not led["task_errors"]


def test_repair_sets_record():
    rs = _json("repair_sets.json")
    labels = {"UNIFIED_EIKONAL_CINF_3PM_VERIFIED", "PARTIAL_SUB_CEILING_ONLY", "CINF_EIKONAL_3PM_NOT_VERIFIED"}
    assert all(rs[k] in labels for k in ("F0", "F1", "F2", "F3", "F123"))
    assert rs["F0"] == "UNIFIED_EIKONAL_CINF_3PM_VERIFIED" and rs["F0_matches_committed"]
    assert rs["child_isolated"] and not rs["isolation"]["parent_loaded_w49_modules"]
    for name in ("F0", "F1", "F2", "F3", "F123"):
        assert rs["failed"][name] == [k for k, v in rs["flags"][name].items() if not v]


def test_custody_and_static_records():
    cu = _json("custody.json")
    assert cu["origin_main_sha"] == "731667c77a853149b5156509b66de45c74ccb138"
    assert cu["merged_tree_equals_lane_tree"] and cu["task0_bytes_identical"] and cu["mirror_identical"]
    assert cu["pytest_passed"] == 22 and cu["lean_theorems"] == 14 == cu["lean_mutations_killed"]
    st = _json("static.json")
    kinds = json.loads((LANE / "design_gate.json").read_text())["static_kinds"]
    assert st["tautological_fields"] and all(r["kind"] in kinds for r in st["tautological_fields"])
    rn = _json("report_numbers.json")
    assert rn["checked"] == len(rn["records"]) >= 60


def test_p1_records_within_frozen_tolerances():
    design = json.loads((LANE / "design_gate.json").read_text())
    rb = _json("p1_rebuild.json")
    for key, tol in design["p1"]["rebuild_tolerances"].items():
        assert 0 <= rb["rebuild"][key] <= tol["refute"], key
    assert rb["c_hh_extracted_abs"] <= design["p1"]["c_hh_structural_zero_tol"]
    am = _json("p1_amd01.json")
    assert am["bounds_sha_ok"] and am["gate_sha_ok"] and am["status_matches"] and am["margin_max_rel"] == 0.0


def test_w48_control_validates_the_box_harness():
    w = _json("w48_control.json")
    assert w["replay_matches_archived"] and w["harness_matches_w48"] and w["composite_nodes_identical"]
    assert max(w["kernel_replica_rel"].values()) <= 1e-12


def test_literature_record():
    lit = _json("p2_lit.json")
    assert lit["checked"] and lit["matches_w49"]


def test_hygiene_clean():
    hygiene = _load("hygiene")
    token = chr(111) + chr(114) + chr(120)
    assert hygiene.TOKEN == token.encode()
    findings, stats = hygiene.scan(LANE)
    assert findings == [], findings
    assert stats["files"] > 0


def test_hygiene_scanner_catches_planted_findings(tmp_path):
    hygiene = _load("hygiene")
    token = chr(111) + chr(114) + chr(120)
    (tmp_path / "a.json").write_text('{"x": NaN}')
    (tmp_path / "b.txt").write_text("see " + token.upper() + " here")
    (tmp_path / "c.md").write_text("path " + "/" + "Users" + "/someone/file")
    (tmp_path / ("d_" + token + ".txt")).write_text("clean")
    findings, _ = hygiene.scan(tmp_path)
    text = "\n".join(findings)
    assert "a.json: not RFC 8259 JSON" in text
    assert "b.txt: token in raw bytes" in text
    assert "c.md: host path" in text
    assert "token in path" in text


def test_integrity_manifest_matches_folder():
    reproduce = _load("reproduce")
    with open(LANE / "integrity.json") as fh:
        recorded = json.load(fh)["files"]
    assert recorded == reproduce.manifest_record(LANE)


def _report_text():
    with open(LANE / "report.md", encoding="utf-8") as fh:
        return fh.read()


def _tex(v, digits):
    """Format v the way report.md prints it: 3.41\\times10^{-5}, or a plain number when |v| is in [0.01, 1e4)."""
    import math

    a = abs(v)
    if 0.01 <= a < 1e4:
        return f"{v:.{digits}f}"
    exp = int(math.floor(math.log10(a)))
    mant = v / 10 ** exp
    if round(abs(mant), digits) >= 10.0:
        exp, mant = exp + 1, mant / 10.0
    return f"{mant:.{digits}f}\\times10^{{{exp}}}"


def test_report_headline_numbers_trace_to_records():
    """Every headline number printed in report.md is regenerated here from the committed records."""
    text = _report_text()
    ev, det = _json("evidence.json"), _json("analysis_details.json")
    p2, p3, box = ev["p2"], ev["p3"], det["p2"]["box"]
    w48 = {(a["alpha"], a["b_over_rs"]): a for a in box["w48_anchors"]}
    reg = p2["regulator"]["variants"]
    expect = [
        _tex(w48[(1000.0, 1.0)]["min_delay_iter_sub"], 1),
        _tex(w48[(1000.0, 1.0)]["min_delay_unsubtracted"], 1),
        _tex(w48[(1000.0, 1.0)]["min_delay_w49"], 2),
        _tex(box["remainder_vs_2pm_rel_min"], 2),
        _tex(p2["box"]["remainder_vs_2pm_rel_max"], 1),
        _tex(p2["box"]["im_remainder_scaled_max"], 3),
        _tex(box["im_remainder_scaled_min"], 3),
        _tex(reg["ir_mu2_1e-4"]["min_delay_plus_err"], 3),
        _tex(reg["nonuniversal"]["min_delay_plus_err"], 2),
        _tex(p2["regulator"]["v0_min_delay_minus_err"], 2),
        _tex(p2["dense_e2"]["heavy_min_delay_minus_err"], 2),
        _tex(p2["tp"]["min_delay_minus_err"], 4),
        _tex(p3["coupled"]["wigner_smith_min_plus_err"], 2),
        _tex(p3["pm_scope_max_ratio"], 3),
        _tex(p3["saddle"]["coeff_bJ"], 7),
        f"{ev['p1']['species_horizon']['root_1000_over_mp']:.5f}",
        _tex(ev["p1"]["c_hh_extracted_abs"], 1),
        f"{p2['box']['anchors_resolved']}",
        f"{box['resolved_iter_sub_negative']}",
        f"{ev['report_numbers']['checked']}",
        f"{len(ev['static']['tautological_fields'])}",
        f"{p2['dense_e2']['points']:,}",
        f"{p2['tp']['points']:,}",
        f"{p3['coupled']['points']:,}",
    ]
    missing = [s for s in expect if s not in text]
    assert not missing, missing
    assert f"**Frozen audit verdict: `{_json('verdict.json')['verdict']}`.**" in text
    for trig in _json("verdict.json")["amend"]:
        assert trig.split("_")[0] in text


def test_report_and_readme_scope_language():
    text = _report_text()
    with open(LANE / "README.md", encoding="utf-8") as fh:
        readme = fh.read()
    assert "## Honest Open Limits" in text
    banned_claims = ("we prove", "proves that", "certif", "guarantee", "fully consistent")
    quoted = '("These results certify …")'  # W49's own words, quoted as the A9 finding
    assert quoted in text
    for doc in (text.replace(quoted, ""), readme):
        low = doc.lower()
        assert not [b for b in banned_claims if b in low]
    assert "ab0ae252" not in text and "W26-1" not in text
