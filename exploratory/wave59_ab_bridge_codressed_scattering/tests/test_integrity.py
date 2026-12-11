"""Non-frozen integration, counterfactual, and artifact-integrity tests for Wave 59 Track 2.

Note: tests/test_gate.py is Task-0 frozen and untouched; this module adds live artifact,
provenance, Track 2A/3A steering regression, and counterfactual tests.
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
from verdict import CLOSED, OBSTRUCTED, SCOPED, parse, read_verdict, verify_hygiene_tree, verify_local_sources


def test_strict_equal_distinguishes_bool_from_numeric():
    assert not strict_equal(0, False)
    assert not strict_equal(0.0, False)
    assert not strict_equal(1, True)
    assert not strict_equal(1.0, True)
    assert strict_equal(0, 0)
    assert strict_equal(False, False)


def test_disk_evidence_classifies_to_partially_scoped():
    res = read_verdict(LANE / "results/evidence.json", repo_root=REPO)
    assert res["verdict"] == SCOPED
    assert res["ab1_lorentz_scaling_pass"] is True
    assert res["ab1_k_separation_pass"] is True
    assert res["ab1_microcausality_decay_pass"] is True
    assert res["ab1_scope_walls_measured_pass"] is True
    assert res["ab2_ir_lorentz_decay_pass"] is True
    assert res["ab2_smooth_regge_pass"] is True
    assert res["ab2_smooth_ews_causal_pass"] is True
    assert res["ab3_undressed_control_pass"] is True
    assert res["ab3_sharp_vs_smooth_pass"] is True
    assert res["r1_r4_non_conflation_preserved"] is True
    assert res["fixed_k_flat_space_limit_unobstructed"] is False
    assert res["physical_q_ge0_and_opnorm_closure_holds"] is False
    assert res["microscopic_hamiltonian_bridge_closed"] is False
    assert res["c2_and_massless_2grav_closed"] is False


def test_hygiene_and_local_baseline_provenance():
    verify_hygiene_tree(LANE)
    verify_local_sources(REPO)


def test_counterfactuals_and_scope_walls_archived():
    ev = parse((LANE / "results/evidence.json").read_bytes())
    cf = parse((LANE / "results/counterfactuals.json").read_bytes())
    ab23 = parse((LANE / "results/pillar_ab2_ab3.json").read_bytes())
    manifest = parse((LANE / "results/provenance_manifest.json").read_bytes())

    assert cf["counterfactuals"] == {
        "F0_baseline": SCOPED,
        "F1_all_scope_closed": CLOSED,
        "F2_undressed_only": OBSTRUCTED,
        "F3_sharp_truncation_only": OBSTRUCTED,
        "F4_microcausality_nondecay": OBSTRUCTED,
        "F5_r_conflated": OBSTRUCTED,
    }
    t2a = ab23["track2a_energy_dependent_codressing_ews"]
    assert t2a["static_codressed_causal"]["both_positive"] is True
    assert t2a["energy_dependent_real_axis_rotation"]["induces_negative_elastic_delay"] is True
    assert t2a["signed_base_with_weak_uhp_dressing"]["pel_positive_but_ws_negative"] is True

    assert len(manifest["archived_artifacts"]) >= 18
    assert ev["ledger_and_verification"]["lean_theorems"] >= 24
    assert ev["ledger_and_verification"]["lean_mutations_killed"] == ev["ledger_and_verification"]["lean_theorems"]
    assert ev["ledger_and_verification"]["gigalean_pins"] >= 4
    assert ev["ledger_and_verification"]["gigalean_vbm_writes"] == 0
    assert ev["ledger_and_verification"]["tamper_kills"] >= 25
    assert ev["ledger_and_verification"]["paid_usd"] == 0
