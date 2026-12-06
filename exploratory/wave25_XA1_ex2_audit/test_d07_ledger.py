"""Tests for d07_reaudit_ledger.py: byte-exact regeneration and fail-closed mutations (@swift-vertex #9391,
@calcite #9384, @pumice #9396). Run: uv run -q --isolated --no-project --with pytest python -B -m pytest
-p no:cacheprovider -W error -q test_d07_ledger.py
"""
import functools
import hashlib
import importlib.util
import json
import shutil
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
LEDGER = HERE / "d07_reaudit_ledger.json"
HANDOFF_D07 = "907d22a55990ea5b1e0869f9c60fdbd7a636e9bef1c73a2121c2bf53692e8a84"


def _module():
    spec = importlib.util.spec_from_file_location("d07_ledger_under_test", HERE / "d07_reaudit_ledger.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def ledger_bytes():
    raw = LEDGER.read_bytes()
    yield raw
    LEDGER.write_bytes(raw)


def _run(mod, mutate=None, capsys=None):
    if mutate:
        orig = mod.load

        def load(name):
            d = orig(name)
            mutate(name, d)
            return d
        mod.load = load
    mod.main()
    return json.loads(LEDGER.read_text())


def test_regenerates_byte_identical(ledger_bytes, capsys):
    _run(_module())
    assert LEDGER.read_bytes() == ledger_bytes
    out = json.loads(ledger_bytes)
    assert out["verdict_at_d07"] == "AUDIT_CONFIRMED_WITH_NOTES"
    assert out["open_findings"] == []
    assert out["handoff_sha256"] == HANDOFF_D07
    assert all(v is True for v in out["checks"].values())


@pytest.mark.parametrize("name,key,val,verdict,open_", [
    ("p5c_results_8d28dc9d.json", "f03_closed", False, "AUDIT_FINDINGS_MAJOR", ["F03"]),
    ("p5d_results_8d28dc9d.json", "P5d_pass", False, "AUDIT_FINDINGS_MAJOR", ["F03"]),
    ("p5d_results_8d28dc9d.json", "handoff_sha256", "65341448" + "0" * 56, "AUDIT_FINDINGS_MAJOR", ["F03"]),
    ("p5b_results_8d28dc9d.json", "undetected", ["5404_double_pi_bhmrv"], "AUDIT_CONFIRMED_WITH_NOTES", ["F05"]),
    ("p5b_results_8d28dc9d.json", "issue_3625_inward_decimal_still_shipped", True, "AUDIT_CONFIRMED_WITH_NOTES", ["F06"]),
    ("p5c_results_8d28dc9d.json", "tail_ir_closed", False, "AUDIT_CONFIRMED_WITH_NOTES", ["F05"]),
])
def test_mutation_fails_closed(ledger_bytes, capsys, name, key, val, verdict, open_):
    def mutate(n, d):
        if n == name:
            d[key] = val
    out = _run(_module(), mutate)
    assert out["verdict_at_d07"] == verdict
    assert out["open_findings"] == open_
    assert out["handoff_sha256"] == HANDOFF_D07


def test_wrong_target_commit_raises(tmp_path, capsys):
    mod = _module()
    mod.HERE = tmp_path
    for f in ("p5c_results_8d28dc9d.json", "p5d_results_8d28dc9d.json", "p5b_results_8d28dc9d.json"):
        d = json.loads((HERE / f).read_text())
        if f.startswith("p5c"):
            d["target_commit"] = "6503cf13"
        (tmp_path / f).write_text(json.dumps(d))
    with pytest.raises(ValueError, match="not a D07 results file"):
        mod.main()
    assert not (tmp_path / "d07_reaudit_ledger.json").exists()


def test_committed_ledger_hash_recorded_in_report():
    sha = hashlib.sha256(LEDGER.read_bytes()).hexdigest()
    assert sha[:8] in (HERE / "report.md").read_text()


def test_vendored_producer_blobs_match_pins():
    mod = _module()
    for rel, sha in mod.PRODUCER_PINS.items():
        assert hashlib.sha256((HERE / "d07_inputs" / rel).read_bytes()).hexdigest() == sha
    assert mod.PRODUCER_PINS["wave25_handoff.json"] == HANDOFF_D07


def test_regenerates_from_vendored_blobs_without_git(ledger_bytes, capsys):
    mod = _module()
    mod.blob_bytes = functools.partial(mod.blob_bytes, use_git=False)
    mod.main()
    assert LEDGER.read_bytes() == ledger_bytes


def test_tampered_vendored_blob_raises(tmp_path, capsys):
    mod = _module()
    mod.HERE = tmp_path
    shutil.copytree(HERE / "d07_inputs", tmp_path / "d07_inputs")
    for f in ("p5c_results_8d28dc9d.json", "p5d_results_8d28dc9d.json", "p5b_results_8d28dc9d.json"):
        shutil.copy(HERE / f, tmp_path / f)
    h = tmp_path / "d07_inputs" / "wave25_handoff.json"
    h.write_bytes(h.read_bytes() + b" ")
    mod.blob_bytes = functools.partial(mod.blob_bytes, use_git=False)
    with pytest.raises(ValueError, match="does not match its 8d28dc9d pin"):
        mod.main()
    assert not (tmp_path / "d07_reaudit_ledger.json").exists()


# P5 evidence records (@swift-boron #9556, @calcite #9526/#9625): the ledger reads P5d_pass as recorded, so these
# tests pin the three committed P5 records (#9466) and re-derive P5d_pass from P5d's own fields, using the producer
# rule in p5d_d07_isolated_checks.py. The ledger bytes (33807fbc) are unchanged.
P5_RECORD_PINS = {
    "p5c_results_8d28dc9d.json": "38031f18657817daef2edd146abe1093c53d2fef3fc1b49d556155a35174d745",
    "p5d_results_8d28dc9d.json": "4db14eb7f0f80f2ec8fc99897c7004ec554052d4877253d13be1fabd7a0ea822",
    "p5b_results_8d28dc9d.json": "0b68a6020a41bc803431849ed25a648a17959e1742ce4c7061ad2ffa77f2677a",
}


def _p5d_rederived(d):
    rc = d["ancestry_rc"]
    anc = all(rc[c] == 0 for c in ("70cee3ff", "d8fe83d7", "6503cf13")) and all(
        rc[c] == 1 for c in ("c3c4dca", "a0a5f68", "417c8be"))
    s = d["pytest_summary"]
    return bool(anc and d["ancestry_ok"] is True and all(v is True for v in d["frozen_byte_identical_to_base"].values())
                and set(d["frozen_byte_identical_to_base"]) == {"design_gate.json", "verdict.py"}
                and d["design_gate_amendment01_sha_ok"] is True and d["changed_outside_target"] == []
                and d["pytest_rc"] == 0 and "passed" in s and "skipped" not in s and "failed" not in s
                and d["reproduce_check_rc"] == 0 and d["copy_unchanged_after_runs"] is True
                and d["handoff_overall_verdict"] == "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS")


def test_p5_records_match_pins():
    for name, sha in P5_RECORD_PINS.items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == sha


def test_committed_p5d_record_is_self_consistent():
    d = json.loads((HERE / "p5d_results_8d28dc9d.json").read_text())
    assert d["P5d_pass"] is True and _p5d_rederived(d) is True
    assert d["pytest_summary"].startswith("17 passed")  # the ledger's I02 note quotes this count


@pytest.mark.parametrize("field,value", [
    ("pytest_rc", 1), ("pytest_summary", "16 passed, 1 skipped in 1.8s"), ("pytest_summary", "1 failed, 16 passed"),
    ("reproduce_check_rc", 1), ("changed_outside_target", ["paper1/main.tex"]), ("copy_unchanged_after_runs", False),
    ("ancestry_rc", {"70cee3ff": 0, "d8fe83d7": 0, "6503cf13": 0, "c3c4dca": 0, "a0a5f68": 1, "417c8be": 1}),
    ("frozen_byte_identical_to_base", {"design_gate.json": True, "verdict.py": False}),
    ("design_gate_amendment01_sha_ok", False), ("handoff_overall_verdict", "EX2_CONDITIONAL"),
])
def test_contradictory_p5d_record_is_detected(field, value):
    d = json.loads((HERE / "p5d_results_8d28dc9d.json").read_text())
    d[field] = value  # P5d_pass stays true: the record now contradicts itself
    assert d["P5d_pass"] is True and _p5d_rederived(d) is False
    raw = (json.dumps(d, indent=1, sort_keys=True, allow_nan=False) + "\n").encode()
    assert hashlib.sha256(raw).hexdigest() != P5_RECORD_PINS["p5d_results_8d28dc9d.json"]
