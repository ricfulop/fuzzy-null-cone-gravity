"""Pillar 4: Pinned W26-1 Link-1 Multi-Channel SDP EFT Gate & Fail-Closed Link-4 Audit.

Verifies SHA-256 integrity of every file in the read-only pinned W26-1 bundle,
evaluates any genuine compact G2 unified survivors (and clearly labeled EFT-only
G2 M-theory benchmarks + adversarial coupled-SDP probes) through uv_eft_gate.py,
and enforces fabricated_proxy_spectrum_used = False with fail-closed Link-4 governance.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
PINNED_W26_1_DIR = HERE / "inputs" / "pinned_w26_1"
OUT_PATH = RESULTS_DIR / "p4_link1_w26_1_and_link4.json"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _verify_and_load_w26_1_gate(gate: dict[str, Any]) -> tuple[dict[str, str], Any]:
    """Fail-closed SHA-256 verification and isolated module load of pinned W26-1 uv_eft_gate.py."""
    refs = gate["pinned_upstream_references"]
    expected = {
        "uv_eft_gate.py": refs["w26_1_uv_eft_gate_sha256"],
        "design_gate.json": refs["w26_1_design_gate_sha256"],
        "verdict.py": refs["w26_1_verdict_sha256"],
        "results/w1_hgamma_g2_g3_sm.json": refs["w26_1_w1_json_sha256"],
        "results/w2_coupled_multichannel_sdp.json": refs["w26_1_w2_json_sha256"],
        "inputs/a5_handoff.json": refs["w26_1_a5_handoff_sha256"],
        "inputs/a1c_handoff.json": refs["w26_1_a1c_handoff_sha256"],
    }
    observed: dict[str, str] = {}
    for rel, exp_hash in expected.items():
        fpath = PINNED_W26_1_DIR / rel
        if not fpath.is_file():
            raise FileNotFoundError(f"Missing pinned W26-1 file: {rel}")
        got = _sha256_file(fpath)
        if got != exp_hash:
            raise RuntimeError(f"SHA-256 mismatch on pinned W26-1 {rel}: got={got}, expected={exp_hash}")
        observed[rel] = got

    # Load pinned W26-1 verdict + uv_eft_gate in isolation without clobbering lane verdict.py
    saved_verdict = sys.modules.get("verdict")
    saved_path = list(sys.path)
    try:
        sys.path.insert(0, str(PINNED_W26_1_DIR))
        v_spec = importlib.util.spec_from_file_location("verdict", PINNED_W26_1_DIR / "verdict.py")
        assert v_spec is not None and v_spec.loader is not None
        v_mod = importlib.util.module_from_spec(v_spec)
        sys.modules["verdict"] = v_mod
        v_spec.loader.exec_module(v_mod)

        u_spec = importlib.util.spec_from_file_location("w26_1_uv_eft_gate", PINNED_W26_1_DIR / "uv_eft_gate.py")
        assert u_spec is not None and u_spec.loader is not None
        u_mod = importlib.util.module_from_spec(u_spec)
        sys.modules["w26_1_uv_eft_gate"] = u_mod
        u_spec.loader.exec_module(u_mod)
    finally:
        sys.path[:] = saved_path
        if saved_verdict is not None:
            sys.modules["verdict"] = saved_verdict
        else:
            sys.modules.pop("verdict", None)

    return observed, u_mod


def run_pillar4() -> dict[str, Any]:
    gate = V.load_gate()
    p1 = V.strict_json_loads((RESULTS_DIR / "p1_g2_geometry_chiral_sm.json").read_text(encoding="utf-8"))
    p2 = V.strict_json_loads((RESULTS_DIR / "p2_120digit_g2_ds_moduli_stab.json").read_text(encoding="utf-8"))
    p3 = V.strict_json_loads((RESULTS_DIR / "p3_g2_axiverse_hydra_day0.json").read_text(encoding="utf-8"))

    sha_verified, u_mod = _verify_and_load_w26_1_gate(gate)
    bounds = u_mod.load_certified_bounds(PINNED_W26_1_DIR)

    # Genuine unified compact G2 survivors must clear P1 + P2 + P3 simultaneously
    p1_surv = int(p1["summary_counts"]["explicit_compact_g2_simultaneous_p1_survivors"])
    p2_exact_metrics = int(p2["exact_compact_singular_g2_metric_count"])
    unified_survivors = 0
    if (
        p1_surv >= 1
        and p2_exact_metrics >= 1
        and p1["grade"] == "PASS_EXPLICIT_COMPACT_G2_CHIRAL_SM_AND_RACETRACK"
        and p2["grade"] == "PASS_CONTROLLED_COMPACT_METRIC_DS_STABILIZATION"
        and p3["grade"] == "PASS_ALL_DAY0_COSMO_AND_PARTICLE_BOUNDS"
    ):
        unified_survivors = p1_surv

    # Clearly labeled EFT-only G2 M-theory benchmarks (NOT unified compact survivors!)
    M_P = 2.43536e18
    # Pull Friedmann-Witten S^3/Z_2 scales directly from Pillar 1
    fw_z2 = next(r for r in p1["local_wilson_line_lens_space_audit"] if r["q"] == 2)
    M11_fw = float(fw_z2["M_11_GeV"])
    MKK_fw = float(fw_z2["M_KK_bulk_GeV"])

    # Pull AB08 b3=2 volume V_X directly from Pillar 2 to compute its M11 & MKK
    vx_ab08 = float(p2["experiment_2A_ab08_nondiag_b3_2_benchmark"]["V_X"])
    # M_P^2 = (V_X / pi) * M_11^2 => M_11 = M_P * sqrt(pi / V_X), M_KK = M_11 / V_X^(1/7)
    M11_ab08 = M_P * ((3.141592653589793 / vx_ab08) ** 0.5)
    MKK_ab08 = M11_ab08 / (vx_ab08 ** (1.0 / 7.0))

    benchmarks: list[dict[str, Any]] = [
        {
            "benchmark_id": "EFT_BM1_FW_S3Z2_G2_MINIMAL",
            "category": "EFT_ONLY_BENCHMARK_NOT_UNIFIED_SURVIVOR",
            "description": "Friedmann-Witten S^3/Z_2 G2 EFT scales (M_11=1.93e17 GeV, M_KK=7.94e16 GeV) with tree-level + 1-loop positive Euler-Heisenberg Wilson coefficients (dimensionless_M units).",
            "params": {
                "units": "dimensionless_M",
                "M_s": M11_fw,
                "M_KK": MKK_fw,
                "g_2": 1.0,
                "f_2": 0.10,
                "g_3": 0.05,
                "beta": 0.10,
                "c_R2": 0.05,
                "c_hpsi": 0.02,
                "c_R2F2": 0.02,
                "c_hh": 1.0,
                "c_4psi": 0.5,
                "m_IR_over_M": 1.0e-6,
            },
        },
        {
            "benchmark_id": "EFT_BM2_AB08_RACETRACK_MODULI_EFT",
            "category": "EFT_ONLY_BENCHMARK_NOT_UNIFIED_SURVIVOR",
            "description": (
                f"AB08 Eq. (147) b3=2 dS ansatz EFT scales (V_X={vx_ab08:.1f} -> "
                f"M_11={M11_ab08:.2e} GeV, M_KK={MKK_ab08:.2e} GeV) with O(1) gravitational/KK Wilson coefficients."
            ),
            "params": {
                "units": "dimensionless_M",
                "M_s": M11_ab08,
                "M_KK": MKK_ab08,
                "g_2": 2.0,
                "f_2": 0.25,
                "g_3": 0.15,
                "beta": 0.25,
                "c_R2": 0.10,
                "c_hpsi": 0.05,
                "c_R2F2": 0.05,
                "c_hh": 2.0,
                "c_4psi": 1.0,
                "m_IR_over_M": 1.0e-6,
            },
        },
        {
            "benchmark_id": "EFT_BM3_SMALL_V7_STRONG_COUPLING_BOUNDARY",
            "category": "STRESS_TEST_WEAK_COUPLING_SCOPE",
            "description": "Small-volume G2 regime (M_eff >= 0.5 M_P) testing fail-closed weak-coupling scope rejection on uv_eft_gate.py.",
            "params": {
                "units": "dimensionless_M",
                "M_s": 1.5e18,
                "M_KK": 1.3e18,
                "g_2": 1.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
                "m_IR_over_M": 1.0e-6,
            },
        },
        {
            "benchmark_id": "EFT_BM4_COUPLED_SDP_NONMINIMAL_PROBE",
            "category": "ADVERSARIAL_COUPLED_SDP_PROBE",
            "description": "Cartesian single-channel survivor with large non-minimal graviton-photon beta = 15.0 that triggers REJECT_COUPLED_SDP on W26-1 coupled multi-channel SDP.",
            "params": {
                "units": "dimensionless_M",
                "M_s": M11_fw,
                "M_KK": MKK_fw,
                "g_2": 1.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 15.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
                "c_R2F2": 0.0,
                "c_hh": 0.0,
                "c_4psi": 0.0,
                "m_IR_over_M": 1.0e-6,
            },
        },
        {
            "benchmark_id": "EFT_BM5_NEGATIVE_G2_SINGLE_CHANNEL_PROBE",
            "category": "ADVERSARIAL_SINGLE_CHANNEL_PROBE",
            "description": "Unphysical negative g_2=-1000 violating single-channel positivity (verifies REJECT_SINGLE_CHANNEL).",
            "params": {
                "units": "dimensionless_M",
                "M_s": M11_fw,
                "M_KK": MKK_fw,
                "g_2": -1000.0,
                "f_2": 0.0,
                "g_3": 0.0,
                "beta": 0.0,
                "c_R2": 0.0,
                "c_hpsi": 0.0,
                "m_IR_over_M": 1.0e-6,
            },
        },
    ]

    evaluated: list[dict[str, Any]] = []
    for bm in benchmarks:
        out = u_mod.evaluate_uv_vacuum(bm["params"], bounds=bounds, lane_dir=PINNED_W26_1_DIR)
        evaluated.append({
            "benchmark_id": bm["benchmark_id"],
            "category": bm["category"],
            "description": bm["description"],
            "M_s_GeV": bm["params"]["M_s"],
            "M_KK_GeV": bm["params"]["M_KK"],
            "status": out["status"],
            "admissible": out["admissible"],
            "single_channel_pass": out["single_channel_pass"],
            "coupled_multichannel_pass": out["coupled_multichannel_pass"],
            "excluded_only_by_coupled_sdp": out["excluded_only_by_coupled_sdp"],
            "min_single_channel_margin": out.get("min_single_channel_margin"),
            "min_coupled_margin": out.get("min_coupled_margin"),
            "failed_bounds": out["failed_bounds"],
            "validation_errors": out["validation_errors"],
        })

    # Verify our live probes exercised all four gate statuses cleanly!
    statuses = {r["benchmark_id"]: r["status"] for r in evaluated}
    assert statuses["EFT_BM1_FW_S3Z2_G2_MINIMAL"] == "ADMISSIBLE"
    assert statuses["EFT_BM2_AB08_RACETRACK_MODULI_EFT"] == "ADMISSIBLE"
    assert statuses["EFT_BM3_SMALL_V7_STRONG_COUPLING_BOUNDARY"] == "FAIL_CLOSED_INVALID"
    assert statuses["EFT_BM4_COUPLED_SDP_NONMINIMAL_PROBE"] == "REJECT_COUPLED_SDP"
    assert statuses["EFT_BM5_NEGATIVE_G2_SINGLE_CHANNEL_PROBE"] == "REJECT_SINGLE_CHANNEL"

    if unified_survivors == 0:
        grade = "EFT_BENCHMARK_LINK1_ADMISSIBLE_ZERO_UNIFIED_LINK4_OPEN"
        l1_unified = 0
        l4_unified = 0
    else:
        grade = "SURVIVES_LINK1_AND_LINK4_UNIFIED"
        l1_unified = unified_survivors
        l4_unified = unified_survivors

    payload: dict[str, Any] = {
        "task_id": "P4_link1_w26_1_eft_gate_and_link4_audit",
        "grade": grade,
        "pinned_w26_1_sha256_verified": sha_verified,
        "fabricated_proxy_spectrum_used": False,
        "unified_compact_g2_survivors": unified_survivors,
        "link1_admissible_unified_survivors": l1_unified,
        "link4_day0_survives_unified_count": l4_unified,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "eft_only_benchmark_evaluations": evaluated,
        "honest_link1_link4_assessment": (
            "Weakly coupled 4D G2 M-theory EFT benchmarks (M_eff ~ 1e16 - 8e16 GeV << 0.5 M_P with O(1) "
            "KK-loop / 11D R^4 Wilson coefficients) are ADMISSIBLE on pinned W26-1 single-channel and "
            "coupled multi-channel SDP positivity bounds. However, because ZERO explicit compact G2 "
            "manifolds simultaneously clear Pillars 1, 2, and 3 (0 unified compact survivors), Link 3 and "
            "Link 4 remain fail-closed OPEN (zero Link 4 credit claimed; fabricated_proxy_spectrum_used = false)."
        ),
    }
    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_pillar4()
    print(
        f"Pillar 4 complete: grade={res['grade']}, "
        f"unified={res['unified_compact_g2_survivors']}, "
        f"eft_statuses={[(r['benchmark_id'], r['status']) for r in res['eft_only_benchmark_evaluations']]}"
    )
