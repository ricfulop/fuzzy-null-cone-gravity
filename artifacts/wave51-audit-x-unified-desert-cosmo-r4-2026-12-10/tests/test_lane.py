"""Lane-level checks: Task-0 custody, source binding, assembly, verdict, hygiene, records."""
import csv
import hashlib
import importlib.util
import json
import subprocess
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
LANE_REL = "exploratory/wave51_audit_x_unified_desert_cosmo_r4"
MIRROR_REL = "artifacts/wave51-audit-x-unified-desert-cosmo-r4-2026-12-10"
GATE = json.loads((LANE / "design_gate.json").read_text())


def _module(name):
    spec = importlib.util.spec_from_file_location(f"lane_test_{name}", LANE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


REPRO = _module("reproduce")


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _reject(name):
    raise ValueError(name)


def test_task0_digests_unchanged():
    for name, digest in REPRO.TASK0_SHA256.items():
        assert _sha(LANE / name) == digest, name


def test_task0_bytes_equal_freeze_commit():
    for name in REPRO.TASK0_SHA256:
        frozen = subprocess.run(["git", "-C", str(REPO), "show", f"{REPRO.TASK0_FREEZE_COMMIT}:{LANE_REL}/{name}"],
                                capture_output=True, check=True).stdout
        assert frozen == (LANE / name).read_bytes(), name


def test_manifest_binds_exactly_the_sources():
    manifest = json.loads((LANE / GATE["manifest"]).read_text())
    assert manifest["baseline"] == GATE["baseline"]
    assert set(manifest["files"]) == set(GATE["sources"].values())
    for rel, digest in manifest["files"].items():
        assert _sha(LANE / rel) == digest, rel


def test_sources_hold_exactly_the_gate_keys():
    for source, rel in GATE["sources"].items():
        obj = json.loads((LANE / rel).read_text(), parse_constant=_reject)
        assert obj["schema"] == 1 and obj["baseline"] == GATE["baseline"], rel
        keys = {c["key"] for c in GATE["criteria"] if c["source"] == source}
        assert set(obj["measurements"]) == keys, rel


def test_assembly_reproduces_committed_bytes():
    files = _module("assemble").build_all()
    for rel, text in files.items():
        assert (LANE / rel).read_text() == text, rel


def test_verdict_file_matches_frozen_reducer():
    frozen = _module("verdict")
    assert frozen.reduce_dir(LANE) == json.loads((LANE / "results/verdict.json").read_text())


def test_spark_payloads_bound_by_ledger():
    assert REPRO.check_spark_payloads() == []


def test_spark_code_equals_the_executed_snapshot():
    files = json.loads((LANE / GATE["sources"]["spark"]).read_text())["run"]["snapshot_files_sha256"]
    assert {n for n in files if n.startswith(LANE_REL + "/")} == {
        f"{LANE_REL}/{f}" for f in ("angular.py", "sm_backward.py", "spark/run.sh", "spark/sweep.py")}
    assert REPRO.check_snapshot_code() == []


def test_probe_a_tamper_recount():
    assert REPRO.check_probe_a_recount() == []


def test_every_result_json_is_rfc8259():
    for path in sorted((LANE / "results").rglob("*.json")):
        json.loads(path.read_text(), parse_constant=_reject)


def test_parts_carry_schema_and_baseline():
    for path in sorted((LANE / "results/parts").glob("*.json")):
        obj = json.loads(path.read_text())
        assert obj["schema"] == 1 and obj["baseline"] == GATE["baseline"], path.name


def test_hygiene_scan_is_clean():
    assert _module("hygiene").scan(LANE) == []


def test_decisions_log_is_well_formed():
    with (LANE / "decisions.tsv").open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert rows[0] == ["id", "date", "decision", "rationale"]
    body = rows[1:]
    assert body and all(len(r) == 4 for r in body)
    assert len({r[0] for r in body}) == len(body)
    assert len({tuple(r) for r in body}) == len(body)
    assert all(r[1].startswith("2026-12-") for r in body)


def test_report_has_honest_open_limits():
    text = (LANE / "report.md").read_text()
    assert "## Honest Open Limits" in text
    assert json.loads((LANE / "results/verdict.json").read_text())["verdict"] in text


def test_lane_and_mirror_are_byte_identical():
    peer = REPO / (LANE_REL if LANE.resolve() == (REPO / MIRROR_REL).resolve() else MIRROR_REL)

    def files(root):
        return {p.relative_to(root).as_posix(): p.read_bytes() for p in root.rglob("*")
                if p.is_file() and "__pycache__" not in p.parts}

    assert files(LANE) == files(peer)
