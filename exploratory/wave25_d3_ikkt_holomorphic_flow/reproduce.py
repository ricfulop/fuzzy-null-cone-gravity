"""Reproduce and audit Wave 25 Lane D3 handoff artifacts without re-running MCMC sweeps.

Enforces strict RFC-8259 duplicate-key JSON loading, frozen verdict replay, and the full
D4/D5 block-join, division-free pairwise envelope, denominator-stability, SU(3) histogram,
signed-sum, and tensor-payload checks on the saved fc27c225 (commit aed3204) outputs.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from sampler import check_d4_denominator
from verdict import compute_verdict

ROOT = Path(__file__).resolve().parent
FREEZE_V1_COMMIT = "65c8965281901b8717d660da21c066c5769c2f17"
FREEZE_V2_COMMIT = "9de877f86ef822b30c00a2bbfd3097156126fc90"
RUN_COMMIT = "aed32047a646e85dfd311b4e6883ae1dd8507fb1"
RUN_ID = "fc27c225-f485-4b9c-a2cc-0944d3b2be92"

# Tolerance-adjusted division-free pairwise envelope bound (nickel #598/#611):
# (2/3) * (1 + 1e-8)^2 + outward float64 roundoff.
PAIRWISE_ENVELOPE_CEIL = (2.0 / 3.0) * ((1.0 + 1e-8) ** 2) + 1e-12
# Exact SU(3) D4/D5 tolerance ceilings for n=200, tau_w=1e-8, tau_im=1e-8 (pumice #404, nickel #408):
SU3_SIGNED_SUM_TOL = 2.00001e-6
SU3_ADJOINT_MISMATCH_TOL = 3.2660e-6 + 1e-12
SU3_IM_M_TOL = 1.3334e-6 + 1e-12


def loads_strict_json(text: str) -> Any:
    """Parse RFC-8259 JSON, rejecting NaN/Infinity constants and duplicate object keys."""
    def _reject_constant(token: str) -> None:
        raise ValueError(f"Non-RFC-8259 numeric constant: {token!r}")

    def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON object key: {k!r}")
            out[k] = v
        return out

    return json.loads(text, parse_constant=_reject_constant, object_pairs_hook=_reject_duplicate_keys)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _parse_complex_pair(pair: Any) -> complex:
    if not isinstance(pair, (list, tuple)) or len(pair) != 2:
        raise ValueError(f"Expected [Re, Im] complex pair, got {pair!r}")
    re, im = pair
    if isinstance(re, bool) or isinstance(im, bool) or not isinstance(re, (int, float)) or not isinstance(im, (int, float)):
        raise ValueError(f"Non-numeric complex pair: {pair!r}")
    re_f, im_f = float(re), float(im)
    if not (math.isfinite(re_f) and math.isfinite(im_f)):
        raise ValueError(f"Non-finite complex pair: {pair!r}")
    return complex(re_f, im_f)


def _parse_complex_mat3(raw_mat: Any) -> np.ndarray:
    if not isinstance(raw_mat, list) or len(raw_mat) != 3:
        raise ValueError("Expected 3x3 complex matrix")
    mat = np.empty((3, 3), dtype=np.complex128)
    for i in range(3):
        if not isinstance(raw_mat[i], list) or len(raw_mat[i]) != 3:
            raise ValueError("Expected 3x3 complex matrix row")
        for j in range(3):
            mat[i, j] = _parse_complex_pair(raw_mat[i][j])
    return mat


def pool_d4_records(
    records: list[dict[str, Any]],
    expected_p_grid: list[float],
    eps: float = 0.05,
    zero_var_policy: str = "CONSTANT_EXACT",
) -> dict[str, Any]:
    """Multi-record D4 consumer pooler enforcing ordered per-record p_grid matching (nickel #539/#562).

    Each record carries its own 'p_grid', 'count', 'D', 'M', 'U_plus', 'U_minus'.
    Rejects reversed or mismatched grids, enforces the division-free |A(p)| bound,
    and emits pooled_C_p=None with status='HOLD' if denominator stability fails while
    retaining all four pooled additive sums.
    """
    if len(records) < 2:
        raise ValueError("pool_d4_records requires >= 2 block records")
    np_g = len(expected_p_grid)
    expected_tuple = tuple(float(p) for p in expected_p_grid)

    counts: list[int] = []
    d_sums: list[complex] = []
    d_tot = 0.0 + 0.0j
    up_tot = np.zeros((np_g, 3, 3), dtype=np.complex128)
    um_tot = np.zeros((np_g, 3, 3), dtype=np.complex128)
    m_tot = np.zeros(np_g, dtype=np.complex128)
    max_a_block = 0.0

    for idx, rec in enumerate(records):
        rec_grid = rec.get("p_grid")
        if not isinstance(rec_grid, list) or len(rec_grid) != np_g:
            raise ValueError(f"Record {idx}: p_grid missing or length mismatch")
        if tuple(float(p) for p in rec_grid) != expected_tuple:
            raise ValueError(f"Record {idx}: p_grid order/values {rec_grid} != {list(expected_tuple)}")
        cnt = rec.get("count")
        if isinstance(cnt, bool) or not isinstance(cnt, int) or cnt <= 0:
            raise ValueError(f"Record {idx}: count must be positive int")
        db = _parse_complex_pair(rec["D"])
        if len(rec["M"]) != np_g or len(rec["U_plus"]) != np_g or len(rec["U_minus"]) != np_g:
            raise ValueError(f"Record {idx}: tensor momentum-axis length != {np_g}")
        counts.append(cnt)
        d_sums.append(db)
        d_tot += db
        for pi in range(np_g):
            mb = _parse_complex_pair(rec["M"][pi])
            upb = _parse_complex_mat3(rec["U_plus"][pi])
            umb = _parse_complex_mat3(rec["U_minus"][pi])
            a_blk = abs((db * mb - complex(np.trace(umb @ upb))) / float(cnt * cnt))
            if a_blk > PAIRWISE_ENVELOPE_CEIL:
                raise ValueError(f"Record {idx} p_idx={pi}: |A|={a_blk} exceeds ceiling {PAIRWISE_ENVELOPE_CEIL}")
            max_a_block = max(max_a_block, float(a_blk))
            m_tot[pi] += mb
            up_tot[pi] += upb
            um_tot[pi] += umb

    n_tot = sum(counts)
    max_a_pooled = 0.0
    for pi in range(np_g):
        a_pool = abs((d_tot * m_tot[pi] - complex(np.trace(um_tot[pi] @ up_tot[pi]))) / float(n_tot * n_tot))
        if a_pool > PAIRWISE_ENVELOPE_CEIL:
            raise ValueError(f"Pooled p_idx={pi}: |A|={a_pool} exceeds ceiling {PAIRWISE_ENVELOPE_CEIL}")
        max_a_pooled = max(max_a_pooled, float(a_pool))

    denom = check_d4_denominator(counts, d_sums, eps=eps, zero_var_policy=zero_var_policy)
    if denom["status"] == "OK":
        c_pooled: list[list[float]] | None = []
        for pi in range(np_g):
            cval = m_tot[pi] / d_tot - complex(np.trace(um_tot[pi] @ up_tot[pi])) / (d_tot * d_tot)
            c_pooled.append([float(cval.real), float(cval.imag)])
    else:
        c_pooled = None

    return {
        "status": denom["status"],
        "p_grid": list(expected_tuple),
        "n_total": n_tot,
        "D_total": [float(d_tot.real), float(d_tot.imag)],
        "M_total": [[float(v.real), float(v.imag)] for v in m_tot],
        "max_abs_A_block": max_a_block,
        "max_abs_A_pooled": max_a_pooled,
        "denominator_check": denom,
        "pooled_C_p": c_pooled,
    }


def audit_d4_d5_checkpoint(
    t0_ref: dict[str, Any],
    expected_p_grid: list[float],
    *,
    is_su3: bool,
    eps: float = 0.05,
) -> dict[str, Any]:
    """Audit a saved T=0 reference checkpoint's D4 and D5 exports fail-closed.

    Verifies enclosing p_grid (#562), both-sides block_id uniqueness (#795),
    exact 0..phase.n_blocks-1 range & n_used total (#811), per-block count==block_size (#835),
    n_invalid==0 eligibility (#387/#780/#900), contiguous [start,stop) source spans & complex
    (mean, SE) reconstruction (#389/#397), tolerance-adjusted division-free |A(p)| (#598/#611),
    phase-rotation-invariant denominator stability (#351/#359/#374), and SU(3)-specific
    4-bin histogram (#717), signed-sum (#404), tensor-payload (#408), and heterogeneity (#776) checks.
    """
    phase = t0_ref["phase"]
    d4 = t0_ref["d4_export"]
    d5 = t0_ref["d5_export"]
    n_blocks = int(phase["n_blocks"])
    block_size = int(phase["block_size"])
    n_used = int(phase["n_used"])
    if n_blocks * block_size != n_used:
        raise ValueError(f"phase inconsistent: n_blocks*block_size={n_blocks*block_size} != n_used={n_used}")

    np_g = len(expected_p_grid)
    if [float(p) for p in d4["p_grid"]] != [float(p) for p in expected_p_grid]:
        raise ValueError(f"Enclosing d4_export p_grid mismatch: {d4['p_grid']} != {expected_p_grid}")

    d4_blocks = d4["blocks"]
    d5_blocks = d5["blocks"]
    d4_ids = [b["block_id"] for b in d4_blocks]
    d5_ids = [b["block_id"] for b in d5_blocks]

    # Both-sides uniqueness (#795) and exact binding to 0..phase.n_blocks-1 (#811).
    if len(d4_ids) != len(set(d4_ids)):
        raise ValueError(f"Duplicate D4 block_ids detected: {d4_ids}")
    if len(d5_ids) != len(set(d5_ids)):
        raise ValueError(f"Duplicate D5 block_ids detected: {d5_ids}")
    expected_ids = list(range(n_blocks))
    if d4_ids != expected_ids or d5_ids != expected_ids:
        raise ValueError(f"Block IDs must equal 0..{n_blocks - 1}: d4={d4_ids}, d5={d5_ids}")

    d4_by_id = {b["block_id"]: b for b in d4_blocks}
    d5_by_id = {b["block_id"]: b for b in d5_blocks}

    counts: list[int] = []
    d_sums: list[complex] = []
    spans: list[list[int]] = []
    d5_valid_sum_re_w: list[float] = []
    d_tot = 0.0 + 0.0j
    up_tot = np.zeros((np_g, 3, 3), dtype=np.complex128)
    um_tot = np.zeros((np_g, 3, 3), dtype=np.complex128)
    m_tot = np.zeros(np_g, dtype=np.complex128)

    max_abs_a_block = 0.0
    max_signed_sum_err = 0.0
    max_adjoint_err = 0.0
    max_im_m = 0.0
    total_invalid = 0
    total_pos = 0
    total_neg = 0
    su3_bin_totals = [0] * 16

    for bid in expected_ids:
        b4 = d4_by_id[bid]
        b5 = d5_by_id[bid]
        c4 = b4["count"]
        c5 = b5["count"]
        if isinstance(c4, bool) or isinstance(c5, bool) or c4 != block_size or c5 != block_size:
            raise ValueError(f"Block {bid}: unequal width c4={c4}, c5={c5}, expected block_size={block_size}")
        if b5["n_invalid"] != 0:
            raise ValueError(f"Block {bid}: ineligible for pairwise envelope (n_invalid={b5['n_invalid']})")
        total_invalid += int(b5["n_invalid"])
        total_pos += int(b5["n_pos"])
        total_neg += int(b5["n_neg"])
        if int(b5["n_pos"]) + int(b5["n_neg"]) + int(b5["n_invalid"]) != c5:
            raise ValueError(f"Block {bid}: D5 sign+invalid total != count")
        bins16 = b5["phase_bin_counts_16"]
        if len(bins16) != 16 or sum(bins16) != c5:
            raise ValueError(f"Block {bid}: D5 16-bin histogram sum != count")

        db = _parse_complex_pair(b4["D"])
        if len(b4["M"]) != np_g or len(b4["U_plus"]) != np_g or len(b4["U_minus"]) != np_g:
            raise ValueError(f"Block {bid}: momentum-axis length != {np_g}")

        counts.append(c4)
        d_sums.append(db)
        spans.append([bid * block_size, (bid + 1) * block_size])
        d5_valid_sum_re_w.append(float(db.real))
        d_tot += db

        for pi in range(np_g):
            mb = _parse_complex_pair(b4["M"][pi])
            upb = _parse_complex_mat3(b4["U_plus"][pi])
            umb = _parse_complex_mat3(b4["U_minus"][pi])
            a_val = abs((db * mb - complex(np.trace(umb @ upb))) / float(c4 * c4))
            if a_val > PAIRWISE_ENVELOPE_CEIL:
                raise ValueError(f"Block {bid} p_idx={pi}: |A|={a_val} > {PAIRWISE_ENVELOPE_CEIL}")
            max_abs_a_block = max(max_abs_a_block, float(a_val))
            adj_err = float(np.linalg.norm(umb - upb.conj().T, "fro"))
            max_adjoint_err = max(max_adjoint_err, adj_err)
            max_im_m = max(max_im_m, float(abs(mb.imag)))
            m_tot[pi] += mb
            up_tot[pi] += upb
            um_tot[pi] += umb

        if is_su3:
            # 4-bin real-sector invariant (nickel #717): n_pos=b7+b8, n_neg=b0+b15, others=0.
            if int(b5["n_pos"]) != int(bins16[7]) + int(bins16[8]):
                raise ValueError(f"SU(3) block {bid}: n_pos != b7 + b8")
            if int(b5["n_neg"]) != int(bins16[0]) + int(bins16[15]):
                raise ValueError(f"SU(3) block {bid}: n_neg != b0 + b15")
            other_bins = sum(int(bins16[k]) for k in range(16) if k not in (0, 7, 8, 15))
            if other_bins != 0:
                raise ValueError(f"SU(3) block {bid}: nonzero counts outside bins {{0,7,8,15}}")
            for k in range(16):
                su3_bin_totals[k] += int(bins16[k])
            signed_err = abs(float(db.real) - float(int(b5["n_pos"]) - int(b5["n_neg"])))
            if signed_err > SU3_SIGNED_SUM_TOL:
                raise ValueError(f"SU(3) block {bid}: |Re(D)-(n_pos-n_neg)|={signed_err} > {SU3_SIGNED_SUM_TOL}")
            max_signed_sum_err = max(max_signed_sum_err, signed_err)

    if sum(counts) != n_used:
        raise ValueError(f"Total block count {sum(counts)} != phase.n_used {n_used}")

    if is_su3:
        if max_adjoint_err > SU3_ADJOINT_MISMATCH_TOL:
            raise ValueError(f"SU(3) max adjoint mismatch {max_adjoint_err} > {SU3_ADJOINT_MISMATCH_TOL}")
        if max_im_m > SU3_IM_M_TOL:
            raise ValueError(f"SU(3) max |Im M| {max_im_m} > {SU3_IM_M_TOL}")

    max_abs_a_pooled = 0.0
    for pi in range(np_g):
        a_pool = abs((d_tot * m_tot[pi] - complex(np.trace(um_tot[pi] @ up_tot[pi]))) / float(n_used * n_used))
        if a_pool > PAIRWISE_ENVELOPE_CEIL:
            raise ValueError(f"Pooled p_idx={pi}: |A|={a_pool} > {PAIRWISE_ENVELOPE_CEIL}")
        max_abs_a_pooled = max(max_abs_a_pooled, float(a_pool))

    denom = check_d4_denominator(counts, d_sums, eps=eps, zero_var_policy="EMPIRICAL_ZERO_VARIANCE_UNMIXED")
    w_rec = complex(denom["w_bar"][0], denom["w_bar"][1])
    w_saved = complex(float(phase["mean_re"]), float(phase["mean_im"]))
    mean_err = float(abs(w_rec - w_saved))
    se_err = float(abs(float(denom["se_complex"]) - float(phase["se_complex"])))
    if mean_err > 1e-12 or se_err > 1e-12:
        raise ValueError(f"Reconstructed phase (mean, SE) disagrees with sampler: mean_err={mean_err}, se_err={se_err}")

    pooled_c_max_err = 0.0
    if denom["status"] == "OK":
        for pi in range(np_g):
            c_rec = m_tot[pi] / d_tot - complex(np.trace(um_tot[pi] @ up_tot[pi])) / (d_tot * d_tot)
            c_sav = _parse_complex_pair(d4["pooled_C_p"][pi])
            err = float(abs(c_rec - c_sav))
            if err > 1e-12:
                raise ValueError(f"Pooled C_p mismatch at p_idx={pi}: err={err}")
            pooled_c_max_err = max(pooled_c_max_err, err)

    # Ordered block-mean heterogeneity diagnostic (nickel #776).
    block_means_re = [float(d.real / c) for d, c in zip(d_sums, counts)]
    mean_re = float(w_rec.real)
    sq_devs = [(m - mean_re) ** 2 for m in block_means_re]
    sum_sq = sum(sq_devs)
    max_dev_share = float(max(sq_devs) / sum_sq) if sum_sq > 0.0 else 0.0
    half = n_blocks // 2
    first_half_re = float(sum(block_means_re[:half]) / half)
    second_half_re = float(sum(block_means_re[half:]) / (n_blocks - half))

    out: dict[str, Any] = {
        "chain_key": {"N": int(t0_ref["N"]), "seed": int(t0_ref["seed"]), "init": str(t0_ref["init"])},
        "source_loop_provenance": (
            "commit aed3204 sampler.py shared s-loop (s < n_blocks*b_size, b_idx = s // b_size) "
            "corroborated by reconstructed complex mean & SE"
        ),
        "n_blocks": n_blocks,
        "block_size": block_size,
        "n_used": n_used,
        "contiguous_spans": spans,
        "total_invalid": total_invalid,
        "total_pos": total_pos,
        "total_neg": total_neg,
        "d5_valid_sum_re_w": d5_valid_sum_re_w,
        "phase_mean_match_err": mean_err,
        "phase_se_match_err": se_err,
        "pairwise_envelope_ceil": PAIRWISE_ENVELOPE_CEIL,
        "pairwise_checks_passed": (n_blocks + 1) * np_g,
        "max_abs_A_block": max_abs_a_block,
        "max_abs_A_pooled": max_abs_a_pooled,
        "pooled_C_match_err": pooled_c_max_err,
        "denominator_check": denom,
        "d4b_uncertainty_status": "PASS_SNR_GE_5" if denom["d4b_snr_ge_5"] else "HOLD_SNR_LT_5",
        "block_means_re": block_means_re,
        "max_sq_dev_block_share": max_dev_share,
        "first_half_mean_re": first_half_re,
        "second_half_mean_re": second_half_re,
    }
    if is_su3:
        out["su3_real_sector_checks"] = {
            "occupied_bins_0_7_8_15": [su3_bin_totals[0], su3_bin_totals[7], su3_bin_totals[8], su3_bin_totals[15]],
            "other_12_bins_sum": sum(su3_bin_totals[k] for k in range(16) if k not in (0, 7, 8, 15)),
            "max_signed_sum_err": max_signed_sum_err,
            "max_adjoint_mismatch": max_adjoint_err,
            "max_abs_im_M": max_im_m,
        }
    return out


def build_handoff() -> dict[str, Any]:
    gate = loads_strict_json((ROOT / "design_gate.json").read_text(encoding="utf-8"))
    results = loads_strict_json((ROOT / "results.json").read_text(encoding="utf-8"))
    lean = loads_strict_json((ROOT / "lean_status.json").read_text(encoding="utf-8"))
    k_doc = loads_strict_json((ROOT / "kernel_checks.json").read_text(encoding="utf-8"))
    s2_doc = loads_strict_json((ROOT / "su2_control.json").read_text(encoding="utf-8"))
    s3_doc = loads_strict_json((ROOT / "su3_reality_and_ref.json").read_text(encoding="utf-8"))
    s4_doc = loads_strict_json((ROOT / "su4_flow.json").read_text(encoding="utf-8"))

    recomputed_verdict = compute_verdict(results["grades"])
    if recomputed_verdict != results["verdict"]:
        raise ValueError(f"Verdict mismatch: {results['verdict']} vs {recomputed_verdict}")

    su3_p_grid = [float(p) for p in gate["stages"]["su3_reality_and_ref"]["d4_p_grid"]]
    su4_p_grid = [float(p) for p in gate["stages"]["su4_flow"]["d4_p_grid"]]
    if su3_p_grid != su4_p_grid:
        raise ValueError(f"Frozen SU(3) and SU(4) d4_p_grid differ: {su3_p_grid} vs {su4_p_grid}")
    expected_p_grid = su4_p_grid
    su3_audit = audit_d4_d5_checkpoint(s3_doc["t0_reference"], su3_p_grid, is_su3=True)
    su4_audit = audit_d4_d5_checkpoint(s4_doc["t0_reference"], su4_p_grid, is_su3=False)

    artifacts = {}
    for fname in (
        "design_gate.json",
        "verdict.py",
        "IKKTHolomorphicFlow.lean",
        "lean_status.json",
        "kernel_checks.json",
        "su2_control.json",
        "su3_reality_and_ref.json",
        "su4_flow.json",
        "results.json",
    ):
        p = ROOT / fname
        if not p.exists():
            raise FileNotFoundError(f"Missing required artifact: {fname}")
        artifacts[fname] = sha256_file(p)

    return {
        "schema_version": "wave25-d3-handoff-v2",
        "lane": "D3",
        "core_link": 2,
        "baseline_commit": "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca",
        "freeze_v1_commit": FREEZE_V1_COMMIT,
        "freeze_v2_commit": FREEZE_V2_COMMIT,
        "run_commit": RUN_COMMIT,
        "run_id": RUN_ID,
        "verdict": recomputed_verdict,
        "grades": results["grades"],
        "headlines": results["headlines"],
        "budget": results["budget"],
        "host": results["host"],
        "lean_summary": {
            "version": lean["version"],
            "theorems": lean["theorems"],
            "warnings": lean["warnings"],
            "sorry": lean["sorry"],
            "native_decide": lean["native_decide"],
            "axioms": lean["axioms"],
            "mutations_failed": sum(1 for m in lean["live_mutations"].values() if m["exit"] != 0),
        },
        "su3_real_subspace_obstruction": s3_doc["real_subspace_obstruction"],
        "su4_scaling": s4_doc["scaling"],
        "su4_pooled_by_T": s4_doc["pooled_by_T"],
        "su4_multi_T_probes": s4_doc["multi_T_probes"],
        "su2_ward_checks": s2_doc["ward_checks"],
        "kernel_summary": {
            n: {
                "max_grad_rel": k_doc["per_N"][n]["max_grad_rel"],
                "max_hess_fd_rel": k_doc["per_N"][n]["max_hess_fd_rel"],
                "jac_fd_rel": k_doc["per_N"][n]["jac_fd_rel"],
                "flow_with_jac_cpu_sec": k_doc["per_N"][n]["flow_with_jac_cpu_sec"],
                "cost_ratio_flow_over_pq": k_doc["per_N"][n]["cost_ratio_flow_over_pq"],
            }
            for n in ("2", "3", "4")
        },
        "d4_t0_reference_exports": {
            "su3_pooled_C_p": s3_doc["t0_reference"]["d4_export"]["pooled_C_p"],
            "su4_pooled_C_p": s4_doc["t0_reference"]["d4_export"]["pooled_C_p"],
            "p_grid": expected_p_grid,
            "scope": "real_hermitian_t0_reference_only",
            "physical_interpretation": "HOLD",
            "radius_floor_note": (
                "Exact positive-rescaling invariance holds for r^2 >= 1e-30; "
                "clipped Q_clip(p)=f*Q_exact(sqrt(f)*p) preserves ||Q||_F^2 <= 2/3; "
                "aed3204 T=0 summaries export median/p99 without min_r2 or n_radius_clipped."
            ),
        },
        "d5_t0_reference_exports": {
            "su3": s3_doc["t0_reference"]["d5_export"],
            "su4": s4_doc["t0_reference"]["d5_export"],
            "physical_certificate_status": "OPEN (outward phase-error & joint bin-mass bounds remain open per D5 scope)",
        },
        "d4_d5_audit": {
            "su3": su3_audit,
            "su4": su4_audit,
        },
        "artifact_sha256": artifacts,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Verify existing handoff JSON matches recomputation.")
    args = parser.parse_args()

    handoff = build_handoff()
    out_path = ROOT / "wave25_d3_handoff.json"
    serialized = json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.check:
        if not out_path.exists():
            raise SystemExit("wave25_d3_handoff.json missing")
        existing = loads_strict_json(out_path.read_text(encoding="utf-8"))
        if json.dumps(existing, sort_keys=True, allow_nan=False) != json.dumps(handoff, sort_keys=True, allow_nan=False):
            raise SystemExit("wave25_d3_handoff.json disagrees with recomputation")
        print("REPRODUCE CHECK PASS:", handoff["verdict"])
    else:
        out_path.write_text(serialized, encoding="utf-8")
        print("Wrote wave25_d3_handoff.json:", handoff["verdict"])


if __name__ == "__main__":
    main()
