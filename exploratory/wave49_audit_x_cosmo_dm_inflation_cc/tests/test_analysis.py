"""Tests for the W49-XCOSMO final records: Spark custody, recounts and the verdict document.

The slow byte-identity check (analysis.py --check runs W48's verdict.py in child processes)
is one test; the rest read committed JSON only.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from verdict import AMEND_KEYS, AMENDED, REFUTE_KEYS, verdict  # noqa: E402

RES = LANE / "results"
SPARK = RES / "spark"
FROZEN_W48 = "COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED"


def _load(path: Path) -> dict:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def ledger() -> dict:
    return _load(RES / "spark_ledger.json")


@pytest.fixture(scope="module")
def analysis() -> dict:
    return _load(RES / "analysis.json")


@pytest.fixture(scope="module")
def vdoc() -> dict:
    return _load(RES / "verdict.json")


def test_spark_files_match_ledger(ledger: dict) -> None:
    names = sorted(p.name for p in SPARK.glob("*.json"))
    assert names == sorted(ledger["files"])
    assert len(names) == 13
    for n in names:
        assert hashlib.sha256((SPARK / n).read_bytes()).hexdigest() == ledger["files"][n]["sha256"], n


def test_ledger_contract(ledger: dict) -> None:
    assert ledger["host"] == "spark-0808" and ledger["host_ip"] == "100.76.107.42"
    assert ledger["arch"] == "aarch64" and ledger["paid_usd"] == 0 and ledger["gpu_used"] is False
    assert ledger["summary"] == "complete" and ledger["task_errors"] == 0
    assert ledger["workers"] <= 3 and ledger["peak_rss_mb"] < 3072
    assert all(v == "4" for v in ledger["admission"]["thread_caps"].values())
    assert ledger["snapshot_gzip_bytes"] < 5_000_000
    assert ledger["experiment_commit"] == "9c52feaaf512102aa5b9cff4521e0b0bdfc96eba"


def test_dense_totals_recount(ledger: dict) -> None:
    dense = _load(SPARK / "p1b_dense_scan.json")
    cols = None
    tally: dict[str, dict[str, int]] = {}
    for rec in dense["records"]:
        assert not rec["invalid_reasons"], rec["invalid_reasons"]
        n, rows = rec["columns"], rec["rows"]
        cols = cols or n
        assert n == cols
        ix = {c: i for i, c in enumerate(n)}
        t = tally.setdefault(rec["arch"], dict.fromkeys(("evaluated", "planck_ms", "species_ms"), 0))
        t["evaluated"] += len(rows)
        t["planck_ms"] += sum(1 for r in rows if r[ix["planck_ms"]])
        t["species_ms"] += sum(1 for r in rows if r[ix["species_ms"]])
        assert all(not r[ix["species_ms"]] or r[ix["planck_ms"]] for r in rows)
    for arch in ("N1", "N2"):
        want = dense["totals"]["by_arch"][arch]["all"]
        assert {k: want[k] for k in tally[arch]} == tally[arch]
    assert sum(t["evaluated"] for t in tally.values()) == dense["totals"]["grid_points_evaluated_total"] == 9408
    assert min(t["evaluated"] for t in tally.values()) >= 2000


def test_axion_trajectory_count() -> None:
    grid = _load(SPARK / "p2c_axion_relic.json")["grid"]
    assert grid["ode_trajectories_main_grid"] >= 2000
    assert grid["n_f_a"] == 61 and grid["gauss_legendre_hi_lo"] == [10, 6]


def test_trigger_maps_are_strict_and_reduce_to_label(vdoc: dict) -> None:
    ref, amd = vdoc["refute_triggers"], vdoc["amend_triggers"]
    assert set(ref) == set(REFUTE_KEYS) and set(amd) == set(AMEND_KEYS)
    assert all(type(v) is bool for v in (*ref.values(), *amd.values()))
    assert vdoc["controls_resolved"] is True
    assert verdict(ref, amd, vdoc["controls_resolved"]) == vdoc["label"] == AMENDED
    assert vdoc["label_error"] is None
    assert vdoc["fired_refute"] == sorted(k for k, v in ref.items() if v) == []
    assert vdoc["fired_amend"] == sorted(k for k, v in amd.items() if v)
    assert {k.split("_")[0] for k in vdoc["fired_amend"]} == {"A3", "A4", "A5", "A6", "A7", "A8", "A9", "A12", "A13"}


def test_w48_reducer_never_flips_on_frozen_repair_sets(vdoc: dict) -> None:
    labels = vdoc["w48_reducer_on_repair_sets"]
    assert sorted(labels) == ["F0", "F1", "F123", "F2", "F3"]
    for name, rec in labels.items():
        assert rec["error"] is None and rec["flips"] is False and rec["label"] == FROZEN_W48, name


def test_diagnostics_kept_out_of_the_trigger_map(vdoc: dict) -> None:
    diag = vdoc["w48_reducer_on_diagnostics"]
    assert diag["D1_F2_broad_domain_wall_reading"]["flips"] is True
    assert diag["D3_F1_full_declared_spectrum"]["flips"] is False
    assert vdoc["refute_triggers"]["R3_w48_reducer_flips_under_F2"] is False


def test_controls_and_a8_comparator(analysis: dict) -> None:
    parts = analysis["audit_controls"]["parts"]
    assert all(parts.values()) and analysis["audit_controls"]["controls_resolved"] is True
    a8 = analysis["amend_detail"]["A8_axion_relic_not_reproduced"]
    assert a8["local_fullgrid"]["same_grid_as_spark"] is True
    assert max(a8["local_fullgrid"]["a8_rel_dev"].values()) < 1e-6
    assert a8["local_fullgrid"]["whole_file_other_mismatches"] == []
    assert a8["local_agrees"] is True
    small = a8["local_reduced_grid_info_only"]
    assert small["trigger_bools_agree"] is True and small["n_f_a"] == 9


def test_spark_provenance_block(analysis: dict) -> None:
    prov = analysis["spark_provenance"]
    assert prov["ok"] is True and prov["lane_code_mismatches"] == []
    for lane, blk in prov["snapshot_lanes"].items():
        assert blk["ok"] and blk["file_count"] == blk["baseline_file_count"] and not blk["mismatched_files"], lane
    assert "wall_s" not in json.dumps(analysis)


def test_quantitative_triggers_against_frozen_tolerances(analysis: dict) -> None:
    tol = _load(LANE / "design_gate.json")["tolerances"]
    ad = analysis["amend_detail"]
    a1 = ad["A1_corridor_running_claim_not_reproduced"]["per_arch"]
    for arch in ("N1", "N2"):
        for conv in ("hf", "ms", "sr"):
            blk = a1[arch][conv]
            assert blk["i_rel_dev_vs_5p34e-7"] <= tol["lambda_S_running_rel"]
            assert blk["ii_rel_dev_vs_1p55e-6"] <= tol["corridor_ceiling_rel"]
    a8 = ad["A8_axion_relic_not_reproduced"]["spark"]
    assert a8["i_rel_dev_from_w48"] > tol["axion_fa_rel"] and a8["ii_factor_vs_w48"] > tol["axion_hinf_factor"]
    a13 = ad["A13_vl_decay_window_not_reproduced"]["per_arch"]
    for arch in ("N1", "N2"):
        qd = a13[arch]["at_p2sigma_mt"]["rotation_QD"]
        assert qd["y_max"] < 0.40 and qd["fires"] is True
        assert a13[arch]["at_p2sigma_mt"]["rotation_D_only"]["fires"] is False


def test_analysis_byte_identical() -> None:
    cp = subprocess.run([sys.executable, "-I", "-B", str(LANE / "analysis.py"), "--check"], cwd=LANE,
                        capture_output=True, check=False)
    assert cp.returncode == 0, cp.stderr.decode("utf-8", "replace")[-2000:]
