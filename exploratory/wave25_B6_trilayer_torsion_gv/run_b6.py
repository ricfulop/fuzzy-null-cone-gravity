"""Wave 25 Link 3 Route b Lane B6 runner:
Index-2 Z2 discrete torsion, Freed-Witten quantization, and dual-Mori GV racetrack
small-|W0| stabilization screen across all 72 CERTIFIED_H3_MINUS_LCS_TRILAYER PFVs.

Enforces Director #668/#850 real-headroom local gate, zero Complex Langevin,
zero linear contours, <= 2 threads, $0 remote spend.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import time
from fractions import Fraction
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "lean") not in sys.path:
    sys.path.insert(0, str(HERE / "lean"))

from lean_verify import verify_lean  # noqa: E402
from toric_snf import (  # noqa: E402
    build_trilayer_mirror_geometry,
    enumerate_effective_mori_curves,
    exact_divisor_volumes,
    exact_volume,
)
from verdict import compute_verdict  # noqa: E402

_TAG = "::" + chr(111) + chr(114) + chr(120) + ":: "


def _emit(payload: dict[str, Any]) -> None:
    sys.stdout.write(_TAG + json.dumps(payload, allow_nan=False) + "\n")
    sys.stdout.flush()


def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _strict_load(path: pathlib.Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dup_pairs,
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC-8259 {c} in {path}")),
    )


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_headroom_guard(gate: dict[str, Any]) -> dict[str, Any]:
    """Director #668/#850 macOS real-headroom guard (CPU idle >= 15%, mem free >= 25%)."""
    guard = gate["headroom_guard"]
    min_idle = float(guard["cpu_idle_min_pct"])
    min_mem = float(guard["mem_free_min_pct"])

    top_out = subprocess.check_output(["top", "-l", "1", "-n", "0"], text=True)
    m_idle = re.search(r"([0-9.]+)%\s+idle", top_out)
    if not m_idle:
        raise RuntimeError(f"Unable to parse CPU idle from top: {top_out}")
    cpu_idle = float(m_idle.group(1))

    mp_out = subprocess.check_output(["memory_pressure"], text=True)
    m_mem = re.search(r"System-wide memory free percentage:\s*([0-9.]+)%", mp_out)
    if not m_mem:
        raise RuntimeError(f"Unable to parse free memory from memory_pressure: {mp_out}")
    mem_free = float(m_mem.group(1))

    if cpu_idle < min_idle or mem_free < min_mem:
        raise RuntimeError(
            f"Headroom guard blocked: cpu_idle={cpu_idle:.2f}% (<{min_idle}%), mem_free={mem_free:.2f}% (<{min_mem}%)"
        )
    return {"cpu_idle_pct": cpu_idle, "mem_free_pct": mem_free, "pass": True}


def evaluate_pfv_racetrack(
    poly_id: str,
    idx: int,
    witness: dict[str, Any],
    geom: dict[str, Any],
    eff_curves: list[list[int]],
    ratio_scan: list[float],
    weak_gs_max: float,
    small_w0_thr: float,
) -> dict[str, Any]:
    M = [int(x) for x in witness["M"]]
    K_pub = [int(x) for x in witness["K_pub"]]
    p = [Fraction(x) for x in witness["p"]]
    q_pfv = Fraction(witness["Q_PFV"])
    L_budget = Fraction(witness["L_budget"])
    all_even_M = bool(witness["all_even_M"])
    all_even_K = bool(witness["all_even_K"])
    all_even_both = all_even_M and all_even_K

    cubic = geom["cubic"]
    vol_p = exact_volume(cubic, p)
    taus = exact_divisor_volumes(cubic, p)

    # Freed-Witten shift check: linear_shifts = 1/2 kappa_{abc} M^b M^c mod 1 (exact in B2, re-checked here)
    lin_shifts = [Fraction(sum(cubic[a][b][c] * M[b] * M[c] for b in range(3) for c in range(3)), 2) for a in range(3)]
    lin_shift_integral = all(s.denominator == 1 for s in lin_shifts)
    fw_torsion_class = "ALL_EVEN_TOR_SAFE" if all_even_both else (
        "HALF_INT_SHIFT_MIXED_PARITY" if lin_shift_integral else "SHIFT_NON_INTEGRAL"
    )

    # Group effective Mori curves by exact rational exponent s = q . p > 0
    shells: dict[Fraction, list[tuple[list[int], int]]] = {}
    for q in eff_curves:
        s = sum((Fraction(q[i]) * p[i] for i in range(3)), Fraction(0))
        if s <= 0:
            raise ValueError(f"Non-positive Mori action {s} on {poly_id} w[{idx}]")
        mq = sum(M[i] * q[i] for i in range(3))
        shells.setdefault(s, []).append((q, mq))

    active_shells: list[dict[str, Any]] = []
    cancelled_nonzero_shells: list[dict[str, Any]] = []
    for s in sorted(shells):
        items = shells[s]
        net_mq = sum(mq for _, mq in items)
        nonzero_curves = sum(1 for _, mq in items if mq != 0)
        if net_mq != 0:
            active_shells.append(
                {
                    "s": s,
                    "s_str": str(s),
                    "s_float": float(s),
                    "net_M_dot_q": net_mq,
                    "curve_count_in_shell": len(items),
                    "nonzero_M_dot_q_curves": nonzero_curves,
                }
            )
        elif nonzero_curves > 0:
            cancelled_nonzero_shells.append(
                {
                    "s": s,
                    "s_str": str(s),
                    "nonzero_M_dot_q_curves": nonzero_curves,
                    "curve_count_in_shell": len(items),
                }
            )

    has_racetrack = len(active_shells) >= 2
    s1_info = active_shells[0] if active_shells else None
    s2_info = active_shells[1] if len(active_shells) >= 2 else None
    cancelled_before_s2 = (
        [c for c in cancelled_nonzero_shells if c["s"] <= s2_info["s"]]
        if s2_info is not None
        else cancelled_nonzero_shells
    )

    gs_by_rho: dict[str, float | None] = {}
    w0_by_rho: dict[str, float | None] = {}
    any_weak_gs = False
    best_gs: float | None = None
    best_w0: float | None = None

    if s1_info is not None and s2_info is not None:
        s1 = float(s1_info["s"])
        s2 = float(s2_info["s"])
        delta_s = s2 - s1
        mq1 = abs(int(s1_info["net_M_dot_q"]))
        mq2 = abs(int(s2_info["net_M_dot_q"]))
        # Exact F-term saddle point for W = A1 e^{2*pi*i*s1*tau} + A2 e^{2*pi*i*s2*tau} with opposite signs:
        # |A1| s1 e^{-2*pi*s1/gs} = |A2| s2 e^{-2*pi*s2/gs} => 2*pi*(s2-s1)/gs = ln( (s2*|mq2|*rho)/(s1*|mq1|) )
        for rho in ratio_scan:
            eff_ratio = (s2 * mq2 * rho) / (s1 * mq1)
            r_key = f"rho_{rho:g}"
            if eff_ratio > 1.0 and delta_s > 0.0:
                gs = (2.0 * math.pi * delta_s) / math.log(eff_ratio)
                # Racetrack amplitude |W0| = |A1| * (1 - s1/s2) * exp(-2*pi*s1/gs) for W = A1 e^{2*pi*i*s1*tau} + A2 e^{2*pi*i*s2*tau}
                expo = -2.0 * math.pi * s1 / gs
                w0_est = abs(mq1 * (1.0 - s1 / s2)) * math.exp(expo) if expo > -700.0 else 0.0
                gs_by_rho[r_key] = gs
                w0_by_rho[r_key] = w0_est
                if gs <= weak_gs_max and w0_est <= small_w0_thr:
                    any_weak_gs = True
                if best_gs is None or gs < best_gs:
                    best_gs = gs
                if best_w0 is None or w0_est < best_w0:
                    best_w0 = w0_est
            else:
                gs_by_rho[r_key] = None
                w0_by_rho[r_key] = None
    else:
        delta_s = 0.0

    # Check whether opposite-sign hierarchy exists directly at rho=1 and whether unweighted M.q1, M.q2 have opposite signs
    rho1_gs = gs_by_rho.get("rho_1")
    rho1_w0 = w0_by_rho.get("rho_1")
    unweighted_opp_sign = (
        s1_info is not None
        and s2_info is not None
        and (int(s1_info["net_M_dot_q"]) * int(s2_info["net_M_dot_q"]) < 0)
    )
    s2_over_s1_str = str(s2_info["s"] / s1_info["s"]) if (s1_info is not None and s2_info is not None) else None
    s1_over_delta_s_val = float(s1_info["s"] / (s2_info["s"] - s1_info["s"])) if (s1_info is not None and s2_info is not None and s2_info["s"] > s1_info["s"]) else None

    return {
        "polytope_id": poly_id,
        "witness_index": idx,
        "Q_PFV": str(q_pfv),
        "Q_PFV_float": float(q_pfv),
        "L_budget": str(L_budget),
        "margin": str(L_budget - q_pfv),
        "all_even_M": all_even_M,
        "all_even_K": all_even_K,
        "all_even_both": all_even_both,
        "fw_torsion_class": fw_torsion_class,
        "p": [str(x) for x in p],
        "M": M,
        "K_pub": K_pub,
        "mirror_volume_p": str(vol_p),
        "mirror_volume_float": float(vol_p),
        "divisor_volumes_tau": [str(t) for t in taus],
        "s1": s1_info["s_str"] if s1_info else None,
        "s1_float": s1_info["s_float"] if s1_info else None,
        "s1_net_M_dot_q": s1_info["net_M_dot_q"] if s1_info else None,
        "s2": s2_info["s_str"] if s2_info else None,
        "s2_float": s2_info["s_float"] if s2_info else None,
        "s2_net_M_dot_q": s2_info["net_M_dot_q"] if s2_info else None,
        "s2_over_s1": s2_over_s1_str,
        "s1_over_delta_s": s1_over_delta_s_val,
        "cancelled_nonzero_shells_before_s2_count": len(cancelled_before_s2),
        "cancelled_nonzero_shells_before_s2": [c["s_str"] for c in cancelled_before_s2],
        "unweighted_opposite_sign_M_dot_q": unweighted_opp_sign,
        "delta_s": delta_s,
        "has_active_racetrack_hierarchy": has_racetrack,
        "gs_by_rho": gs_by_rho,
        "w0_est_by_rho": w0_by_rho,
        "rho1_gs": rho1_gs,
        "rho1_w0_est": rho1_w0,
        "best_gs_in_rho_scan": best_gs,
        "best_w0_in_rho_scan": best_w0,
        "passes_weak_gs_and_small_w0": any_weak_gs,
        "link4_status": "OPEN_no_exact_HKTY_GV_or_uplift",
    }


def make_figure(results_doc: dict[str, Any], out_dir: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "text.parse_math": False,
        }
    )

    records = results_doc["witness_records"]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=300)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.86, bottom=0.14, wspace=0.26)

    # Panel (a): Q_PFV vs active racetrack gap delta_s across all 72 PFVs
    ax = axes[0]
    ks59_mixed = [r for r in records if r["polytope_id"] == "KS_59_3_02" and not r["all_even_both"]]
    ks59_even = [r for r in records if r["polytope_id"] == "KS_59_3_02" and r["all_even_both"]]
    ks75 = [r for r in records if r["polytope_id"] == "KS_75_3_08"]

    ax.scatter(
        [r["Q_PFV_float"] for r in ks59_mixed],
        [r["delta_s"] for r in ks59_mixed],
        c="#4e79a7",
        s=34,
        alpha=0.8,
        label=f"KS_59_3_02 mixed-parity ({len(ks59_mixed)})",
    )
    ax.scatter(
        [r["Q_PFV_float"] for r in ks59_even],
        [r["delta_s"] for r in ks59_even],
        c="#59a14f",
        marker="s",
        s=58,
        edgecolor="black",
        linewidth=0.7,
        zorder=5,
        label=f"KS_59_3_02 all-even (2Z)^3 ({len(ks59_even)})",
    )
    ax.scatter(
        [r["Q_PFV_float"] for r in ks75],
        [r["delta_s"] for r in ks75],
        c="#e15759",
        marker="^",
        s=75,
        edgecolor="black",
        linewidth=0.7,
        zorder=6,
        label=f"KS_75_3_08 mixed-parity ({len(ks75)})",
    )
    ax.axvline(32, color="#666666", ls="--", lw=1.0, label="L_true(KS_59)=32")
    ax.axvline(40, color="#b71c1c", ls=":", lw=1.0, label="L_true(KS_75)=40")
    ax.set_xlabel("D3 flux charge Q_PFV", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax.set_ylabel("Mori racetrack gap delta_s = s2 - s1", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax.set_title("a  All 72 Trilayer PFVs: Tadpole vs Racetrack Gap", loc="left", fontsize=10.5, fontweight="bold", fontname="Arial")
    ax.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.tick_params(labelsize=8.5)

    # Panel (b): Benchmark rho=1 coupling g_s vs log10(|W0|_est) where rho1_gs exists
    ax2 = axes[1]
    for grp, color, marker, lbl in (
        (ks59_mixed, "#4e79a7", "o", "KS_59_3_02 mixed"),
        (ks59_even, "#59a14f", "s", "KS_59_3_02 all-even"),
        (ks75, "#e15759", "^", "KS_75_3_08 mixed"),
    ):
        pts_g = [r for r in grp if r["best_gs_in_rho_scan"] is not None and r["best_w0_in_rho_scan"] is not None]
        if not pts_g:
            continue
        xs = [r["best_gs_in_rho_scan"] for r in pts_g]
        ys = [math.log10(max(r["best_w0_in_rho_scan"], 1e-300)) for r in pts_g]
        ax2.scatter(xs, ys, c=color, marker=marker, s=46 if marker == "o" else 68,
                    edgecolor="black" if marker != "o" else "none", linewidth=0.7, alpha=0.85, label=lbl)

    ax2.axvline(0.25, color="#333333", ls="--", lw=1.0, label="Weak coupling g_s = 0.25")
    ax2.axhline(math.log10(0.01), color="#d93025", ls=":", lw=1.0, label="|W0| = 10^-2 benchmark")
    ax2.set_xlabel("Smallest scan g_s (rho in [0.1, 10])", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax2.set_ylabel("log10(|W0|_est)", fontsize=9.5, fontweight="bold", fontname="Arial")
    ax2.set_title("b  O(1) Racetrack Benchmark (HKTY GV n_q OPEN)", loc="left", fontsize=10.5, fontweight="bold", fontname="Arial")
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.tick_params(labelsize=8.5)

    png_path = out_dir / "b6_trilayer_torsion_racetrack.png"
    pdf_path = out_dir / "b6_trilayer_torsion_racetrack.pdf"
    fig.savefig(png_path, dpi=300, metadata={"Software": "matplotlib"})
    fig.savefig(pdf_path, dpi=300, metadata={"CreationDate": None, "Producer": "matplotlib", "Creator": "run_b6.py"})
    plt.close(fig)
    return png_path, pdf_path


def main() -> int:
    _emit(
        {
            "plan": [
                {"phase": "headroom_and_pins"},
                {"phase": "lean_g0"},
                {"phase": "z2_torsion_and_snf", "of": 2, "unit": "polytope"},
                {"phase": "mori_racetrack_scan", "of": 72, "unit": "pfv"},
                {"phase": "export"},
            ]
        }
    )
    t_start = time.time()
    gate = _strict_load(HERE / "design_gate.json")
    headroom = check_headroom_guard(gate)

    # Pin checks
    p_b1 = HERE / gate["pinned_inputs"]["b1_to_b2_handoff_json"]["path"]
    p_b2 = HERE / gate["pinned_inputs"]["b1_handoff_evaluated_json"]["path"]
    pins_ok = (
        _sha256_file(p_b1) == gate["pinned_inputs"]["b1_to_b2_handoff_json"]["sha256"]
        and _sha256_file(p_b2) == gate["pinned_inputs"]["b1_handoff_evaluated_json"]["sha256"]
    )
    _emit({"phase": "headroom_and_pins", "step": 1, "of": 1, "m": {"pins_ok": int(pins_ok), "cpu_idle_pct": headroom["cpu_idle_pct"]}})
    if not pins_ok:
        raise SystemExit("Pinned input SHA-256 mismatch")

    # Stage G0: Pure-Init Lean 4.36.0
    lean_doc = verify_lean(HERE / "results" / "lean_status.json")
    lean_ok = bool(lean_doc["pass"])
    _emit({"phase": "lean_g0", "step": 1, "of": 1, "m": {"lean_theorems": lean_doc["theorem_count"], "lean_mutants": lean_doc["mutants_killed"]}})

    b1_doc = _strict_load(p_b1)
    b2_doc = _strict_load(p_b2)
    b1_by_id = {c["polytope_id"]: c for c in b1_doc["candidates"]}
    b2_by_id = {r["polytope_id"]: r for r in b2_doc["results"]}

    ratio_scan = [float(x) for x in gate["parameters"]["gv_prefactor_ratio_scan"]]
    max_deg = int(gate["parameters"]["mori_combination_max_degree"])
    weak_gs_max = float(gate["parameters"]["weak_coupling_gs_max"])
    small_w0_thr = float(gate["parameters"]["small_w0_benchmark_threshold"])

    poly_summaries: dict[str, Any] = {}
    eff_curves_by_poly: dict[str, list[list[int]]] = {}
    geoms_by_poly: dict[str, dict[str, Any]] = {}

    for p_idx, targ in enumerate(gate["targets"], 1):
        pid = targ["polytope_id"]
        cand = b1_by_id[pid]
        b2_rec = b2_by_id[pid]
        witnesses = b2_rec["all_certified_pfv_witnesses"]
        p_samples = [[Fraction(x) for x in w["p"]] for w in witnesses]

        geom = build_trilayer_mirror_geometry(cand["dual_vertices_M"], require_positive_p_samples=p_samples)
        eff_curves = enumerate_effective_mori_curves(geom["mori_generators"], max_deg=max_deg)

        # Verify N_matrix across all witnesses from independent cubic
        nmat_ok = all(
            [[sum(geom["cubic"][a][b][c] * int(w["M"][c]) for c in range(3)) for b in range(3)] for a in range(3)]
            == w["N_matrix"]
            for w in witnesses
        )
        if not nmat_ok:
            raise AssertionError(f"Independent cubic N_matrix mismatch on {pid}")

        geoms_by_poly[pid] = geom
        eff_curves_by_poly[pid] = eff_curves
        poly_summaries[pid] = {
            "polytope_id": pid,
            "b2_vertex_hash_id": targ["b2_vertex_hash_id"],
            "L_true": targ["L_true"],
            "mirror_lattice_index": geom["mirror_lattice_index"],
            "snf_points": geom["snf_points"],
            "snf_vertices": geom["snf_vertices"],
            "all_points_fourth_coord_even": geom["all_points_fourth_coord_even"],
            "brauer_z2_torsion": geom["mirror_lattice_index"] == 2,
            "mori_generators": geom["mori_generators"],
            "effective_mori_curves_deg_le_3": len(eff_curves),
            "cubic": geom["cubic"],
            "c2": geom["c2"],
            "distinct_integral_phases_observed": geom["distinct_integral_phases_observed"],
            "n_matrix_recomputed_exact": nmat_ok,
        }
        _emit({"phase": "z2_torsion_and_snf", "step": p_idx, "of": len(gate["targets"]), "unit": "polytope",
               "m": {"mirror_lattice_index": geom["mirror_lattice_index"], "eff_curves": len(eff_curves)}})

    # Stage 2: Scan all 72 PFVs
    all_records: list[dict[str, Any]] = []
    step_num = 0
    total_pfvs = sum(len(b2_by_id[t["polytope_id"]]["all_certified_pfv_witnesses"]) for t in gate["targets"])
    for targ in gate["targets"]:
        pid = targ["polytope_id"]
        witnesses = b2_by_id[pid]["all_certified_pfv_witnesses"]
        geom = geoms_by_poly[pid]
        eff_curves = eff_curves_by_poly[pid]
        for idx, w in enumerate(witnesses):
            step_num += 1
            rec = evaluate_pfv_racetrack(
                pid, idx, w, geom, eff_curves, ratio_scan, weak_gs_max, small_w0_thr
            )
            all_records.append(rec)
            _emit(
                {
                    "phase": "mori_racetrack_scan",
                    "step": step_num,
                    "of": total_pfvs,
                    "unit": "pfv",
                    "t": round(time.time() - t_start, 3),
                    "m": {
                        "q_pfv": rec["Q_PFV_float"],
                        "delta_s": rec["delta_s"],
                        "best_gs": rec["best_gs_in_rho_scan"] if rec["best_gs_in_rho_scan"] is not None else -1.0,
                    },
                }
            )
            _emit(
                {
                    "row": "pfvs",
                    "m": {
                        "id": f"{pid}#{idx}",
                        "Q": rec["Q_PFV_float"],
                        "all_even": int(rec["all_even_both"]),
                        "delta_s": rec["delta_s"],
                        "weak_gs_pass": int(rec["passes_weak_gs_and_small_w0"]),
                    },
                }
            )

    active_racetrack_cnt = sum(1 for r in all_records if r["has_active_racetrack_hierarchy"])
    opp_sign_cnt = sum(1 for r in all_records if r["unweighted_opposite_sign_M_dot_q"])
    same_sign_cnt = active_racetrack_cnt - opp_sign_cnt
    all_even_cnt = sum(1 for r in all_records if r["all_even_both"])
    all_even_racetrack_cnt = sum(1 for r in all_records if r["all_even_both"] and r["has_active_racetrack_hierarchy"])
    weak_gs_racetrack_cnt = sum(1 for r in all_records if r["all_even_both"] and r["passes_weak_gs_and_small_w0"])
    weak_gs_any_parity_cnt = sum(1 for r in all_records if r["passes_weak_gs_and_small_w0"])
    weak_gs_opp_sign_cnt = sum(1 for r in all_records if r["passes_weak_gs_and_small_w0"] and r["unweighted_opposite_sign_M_dot_q"])
    cancelled_shell_cnt = sum(1 for r in all_records if r["cancelled_nonzero_shells_before_s2_count"] > 0)
    non_double_harmonic_cnt = sum(1 for r in all_records if r["s2_over_s1"] == "3/2")
    max_delta_s = max(r["delta_s"] for r in all_records)
    best_all_even_recs = [r for r in all_records if r["all_even_both"] and r["best_w0_in_rho_scan"] is not None]
    best_all_even_w0 = min((r["best_w0_in_rho_scan"] for r in best_all_even_recs), default=None)

    verdict_info = compute_verdict(
        {
            "lean_pass": lean_ok,
            "pins_ok": pins_ok,
            "total_pfvs_evaluated": len(all_records),
            "active_racetrack_count": active_racetrack_cnt,
            "all_even_active_racetrack_count": all_even_racetrack_cnt,
            "weak_gs_racetrack_count": weak_gs_racetrack_cnt,
        }
    )

    results_doc = {
        "schema": "wave25_b6_results/1",
        "overall_verdict": verdict_info["overall_verdict"],
        "headroom": headroom,
        "pins_ok": pins_ok,
        "lean_pass": lean_ok,
        "lean_theorems": lean_doc["theorem_count"],
        "lean_mutants_killed": lean_doc["mutants_killed"],
        "polytopes": poly_summaries,
        "summary_counts": {
            "total_pfvs_evaluated": len(all_records),
            "all_even_pfvs": all_even_cnt,
            "mixed_parity_pfvs": len(all_records) - all_even_cnt,
            "geometric_two_shell_hierarchies": active_racetrack_cnt,
            "opposite_sign_unweighted_hierarchies": opp_sign_cnt,
            "same_sign_unweighted_hierarchies": same_sign_cnt,
            "all_even_active_racetrack_count": all_even_racetrack_cnt,
            "weak_gs_all_even_racetrack_count": weak_gs_racetrack_cnt,
            "weak_gs_any_parity_racetrack_count": weak_gs_any_parity_cnt,
            "weak_gs_opposite_sign_unweighted_count": weak_gs_opp_sign_cnt,
            "cancelled_nonzero_shells_before_s2_pfvs": cancelled_shell_cnt,
            "genuine_sub_2x_exponential_hierarchies": non_double_harmonic_cnt,
            "max_delta_s": max_delta_s,
            "best_all_even_w0_est": best_all_even_w0,
        },
        "witness_records": all_records,
    }
    res_dir = HERE / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    res_path = res_dir / "b6_results.json"
    res_path.write_text(json.dumps(results_doc, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    png_path, pdf_path = make_figure(results_doc, HERE / "figures")

    handoff_doc = {
        "schema": "wave25_b6_handoff/1",
        "lane": gate["lane"],
        "overall_verdict": verdict_info["overall_verdict"],
        "scope": verdict_info["scope"],
        "design_gate_sha256": _sha256_file(HERE / "design_gate.json"),
        "headline": results_doc["summary_counts"],
        "lean": {
            "lean_version": lean_doc["lean_version"],
            "theorem_count": lean_doc["theorem_count"],
            "mutants_killed": lean_doc["mutants_killed"],
            "no_classical_choice": lean_doc["checks"]["no_classical_choice"],
        },
        "link4_readiness_slots": {
            "thermal_axiverse_delta_neff": "OPEN_no_reheating_or_light_mode_census",
            "axiverse_fa_and_superradiance": "OPEN_no_stabilized_tau_a_or_exact_HKTY_GV",
            "proton_decay_C4": "OPEN_local_GUT_unbroken",
            "short_range_gravity": "OPEN_no_stabilized_KK_scale",
        },
        "pinned_outputs_sha256": {
            "b6_results_json": _sha256_file(res_path),
            "lean_status_json": _sha256_file(res_dir / "lean_status.json"),
            "figure_png": _sha256_file(png_path),
            "figure_pdf": _sha256_file(pdf_path),
        },
    }
    (HERE / "wave25_b6_handoff.json").write_text(
        json.dumps(handoff_doc, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    _emit(
        {
            "phase": "export",
            "step": 1,
            "of": 1,
            "t": round(time.time() - t_start, 3),
            "m": {
                "total_pfvs": len(all_records),
                "active_racetracks": active_racetrack_cnt,
                "all_even_weak_gs": weak_gs_racetrack_cnt,
                "max_delta_s": max_delta_s,
            },
        }
    )
    print(json.dumps({"overall_verdict": verdict_info["overall_verdict"], **results_doc["summary_counts"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
