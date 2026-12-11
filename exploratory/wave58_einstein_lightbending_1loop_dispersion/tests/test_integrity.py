"""Non-frozen integration and artifact-integrity test suite for Wave 58 Track 2.

Note: tests/test_gate.py is Task-0 frozen and untouched; this module adds live artifact,
provenance, type-strictness, and physics regression tests without modifying frozen files.
"""
from __future__ import annotations

import os
from pathlib import Path
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from assemble import strict_equal
import klt_mixed_l1
from verdict import PARTIAL, parse, read_verdict, verify_hygiene_tree, verify_local_sources


def test_strict_equal_distinguishes_bool_from_numeric():
    assert not strict_equal(0, False)
    assert not strict_equal(0.0, False)
    assert not strict_equal(1, True)
    assert not strict_equal(1.0, True)
    assert strict_equal(0, 0)
    assert strict_equal(False, False)


def test_disk_evidence_classifies_to_partially_closed():
    res = read_verdict(LANE / "results/evidence.json", repo_root=REPO)
    assert res["verdict"] == PARTIAL
    assert res["l1_kernel_fix_pass"] is True
    assert res["l1_klt_crossing_pass"] is True
    assert res["ir_lensing_benchmark_pass"] is True
    assert res["heavy_uv_dispersion_converged_pass"] is True
    assert res["ews_causal_observables_pass"] is True
    assert res["r1_r4_non_conflation_preserved"] is True
    assert res["c2_uniquely_fixed"] is False
    assert res["massless_2grav_nonfactorized_closed"] is False


def test_hygiene_and_local_baseline_provenance():
    verify_hygiene_tree(LANE)
    verify_local_sources(REPO)


def test_live_klt_mixed_species_identities():
    rk = klt_mixed_l1.run_klt_verification()
    assert rk["klt_crossed_channels_count"] == 6
    assert rk["klt_gauge_ward_max_rel_err"] < 1e-13
    assert rk["klt_soft_weinberg_max_rel_err"] < 1e-13
    assert rk["klt_crossing_s_u_max_rel_err"] < 1e-13
    assert rk["klt_little_group_scaling_max_rel_err"] < 1e-13


def test_archived_results_and_manifest_present():
    ev = parse((LANE / "results/evidence.json").read_bytes())
    manifest = parse((LANE / "results/provenance_manifest.json").read_bytes())
    assert len(manifest["archived_artifacts"]) >= 15
    assert ev["l3_boundary_ledger"]["lean_theorems"] >= 24
    assert ev["l3_boundary_ledger"]["lean_mutations_killed"] == ev["l3_boundary_ledger"]["lean_theorems"]
    assert ev["l3_boundary_ledger"]["gigalean_vbm_writes"] == 0
    assert ev["l3_boundary_ledger"]["paid_usd"] == 0
