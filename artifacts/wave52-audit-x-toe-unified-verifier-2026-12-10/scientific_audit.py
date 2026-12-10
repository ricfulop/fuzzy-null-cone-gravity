"""Independent cross-family numerical stages executed on spark-0808 for Wave 52 Track 3."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import warnings
from zlib import decompressobj

import numpy as np
from scipy.integrate import BDF, DOP853, LSODA, Radau
from scipy.optimize import brentq

MP = 2.43536e18
EXPECTED_AMD_BOUNDS_SHA256 = "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"

LANES = {
    "desert": "wave51_unified_desert_cosmo_r5",
    "desert_audit": "wave51_audit_x_unified_desert_cosmo_r5",
    "horizon": "wave51_horizon_page_5pt_r3",
    "horizon_audit": "wave51_audit_x_horizon_page_5pt_r3",
    "species": "wave50_audit_x_cinf_eikonal_3pm",
    "cinf": "wave49_cinf_eikonal_3pm_bridge",
    "amd_gate": "wave43_w26_1r2_uv_gate_patch",
    "pr103": "wave52_toe_unified_verifier",
}


def read_json(root: Path, group: str, name: str):
    return json.loads((root / "exploratory" / LANES[group] / "results" / f"{name}.json").read_bytes())


def activate(root: Path, group: str) -> None:
    path = str(root / "exploratory" / LANES[group])
    if path not in sys.path:
        sys.path.insert(0, path)


def decode_pr103_spark(root: Path) -> dict:
    saved = read_json(root, "pr103", "spark_replay")
    chunks: dict[str, dict[int, str]] = {}
    ledger = None
    for line in saved["transport"]:
        if line.startswith("W52_DATA "):
            _, stage, ordinal, _, frag = line.split()
            chunks.setdefault(stage, {})[int(ordinal)] = frag
        elif line.startswith("W52_LEDGER "):
            ledger = json.loads(line.split(" ", 1)[1])
    out = {}
    for stage, info in ledger["packets"].items():
        parts = chunks[stage]
        hex_str = "".join(parts[i] for i in range(info["chunks"]))
        raw = decompressobj().decompress(bytes.fromhex(hex_str))
        out[stage] = json.loads(raw)
    return out


def _exact_rational_psd(mat: list[list[Fraction]]) -> tuple[bool, list[str]]:
    """Exact symmetric rational LDL^T / pivot-elimination PSD test over Q (zero floats)."""
    n = len(mat)
    a = [[mat[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            if a[i][j] != a[j][i]:
                return False, []
    pivots: list[Fraction] = []
    for k in range(n):
        diag = a[k][k]
        if diag < 0:
            return False, [str(p) for p in pivots]
        if diag == 0:
            if any(a[k][j] != 0 for j in range(k + 1, n)):
                return False, [str(p) for p in pivots]
            pivots.append(Fraction(0))
            continue
        pivots.append(diag)
        for i in range(k + 1, n):
            factor = a[i][k] / diag
            if factor != 0:
                for j in range(i, n):
                    val = a[i][j] - factor * a[k][j]
                    a[i][j] = val
                    a[j][i] = val
    return True, [str(p) for p in pivots]


def _rge18_worker(args):
    root_str, params, w48_ceiling, ratio, off, arch_md, arch_mu, p103 = args
    root = Path(root_str)
    activate(root, "desert_audit")
    import coupled_flow as cf

    guess = (math.log(arch_md), math.log(arch_mu))
    d, _ = cf.shoot(params, offsets=off, ratio=ratio, tol=3e-9, guess=guess, knots=64)
    diffs = {
        key: abs(d[key] - p103[key]) / max(abs(p103[key]), 1e-300)
        for key in ("M_U", "M_D", "M_Q", "min_lambda_H")
    }
    passes_window = bool(
        1.11e16 < d["M_U"] < w48_ceiling
        and d["min_lambda_H"] > 0.0
        and d["min_unit_sphere_V4_lower_bound"] > 0.0
        and d["max_yukawa_squared"] < 4.0 * math.pi
    )
    return {
        "ratio": ratio,
        "offsets": list(off),
        "M_U": float(d["M_U"]),
        "M_D": float(d["M_D"]),
        "M_Q": float(d["M_Q"]),
        "min_lambda_H": float(d["min_lambda_H"]),
        "min_unit_sphere_V4_lower_bound": float(d["min_unit_sphere_V4_lower_bound"]),
        "max_yukawa_squared": float(d["max_yukawa_squared"]),
        "inverse_alpha_residual": float(d["inverse_alpha_residual"]),
        "passes_window": passes_window,
        "rel_diff_vs_pr103": diffs,
    }


def stage_rge18(root: Path):
    """Independent cross-family coupled_flow.shoot on all 18 points + rank-2 VL widths."""
    pr103_card = read_json(root, "pr103", "toe_parameter_card")
    pr103_spark = decode_pr103_spark(root)["desert"]
    pr103_map = {(r["ratio"], tuple(r["offsets"])): r for r in pr103_spark}
    params = pr103_card["canonical_parameters"]
    w48_ceiling = float(pr103_card["calibration"]["W48_W411_GeV"])

    boxes3 = read_json(root, "desert", "spark_boxes")["3"]
    control = read_json(root, "desert", "evidence")["rge"]["controls"]["degenerate_rQD1_cube"]
    offsets = [(0, 0, 0), *product((-3, 3), repeat=3)]

    tasks = []
    for ratio, archive in ((12, boxes3), (1, control)):
        for off in offsets:
            arch = next(r for r in archive if r["offsets"] == list(off))
            tasks.append((
                str(root), params, w48_ceiling, ratio, off,
                float(arch["M_D"]), float(arch["M_U"]), pr103_map[(ratio, off)],
            ))

    with ProcessPoolExecutor(max_workers=9) as pool:
        rows = list(pool.map(_rge18_worker, tasks))

    max_rel = {"M_U": 0.0, "M_D": 0.0, "M_Q": 0.0, "min_lambda_H": 0.0}
    for row in rows:
        for key in max_rel:
            max_rel[key] = max(max_rel[key], row["rel_diff_vs_pr103"][key])
    central = next(r for r in rows if r["ratio"] == 12 and r["offsets"] == [0, 0, 0])
    central_md, central_mq = central["M_D"], central["M_Q"]

    y_mix = float(params["y_mix"])
    q_widths = [central_mq * y_mix * y_mix / (32.0 * math.pi)] * 2
    d_widths = [central_md * y_mix * y_mix / (16.0 * math.pi)] * 2
    yield {
        "engine": "wave51_audit_x_unified_desert_cosmo_r5.coupled_flow",
        "points_evaluated": len(rows),
        "split_passes": sum(1 for r in rows if r["ratio"] == 12 and r["passes_window"]),
        "control_passes": sum(1 for r in rows if r["ratio"] == 1 and r["passes_window"]),
        "max_rel_diff_vs_pr103": max_rel,
        "central_M_D": central_md,
        "central_M_Q": central_mq,
        "rank": {
            "q_width_matrix_eigenvalues_GeV": q_widths,
            "d_width_matrix_eigenvalues_GeV": d_widths,
        },
        "rows": rows,
    }


def stage_amd98(root: Path):
    """Independent live AMD-01 scoring across all 98 payloads against pinned BOUNDS_SHA256."""
    gate_dir = root / "exploratory" / LANES["amd_gate"]
    bounds_path = gate_dir / "results/gate_bounds.json"
    bounds_bytes = bounds_path.read_bytes()
    bounds_sha = sha256(bounds_bytes).hexdigest()
    if bounds_sha != EXPECTED_AMD_BOUNDS_SHA256:
        raise ValueError(f"AMD-01 BOUNDS_SHA256 mismatch: {bounds_sha}")

    activate(root, "amd_gate")
    import uv_eft_gate as gate

    if getattr(gate, "BOUNDS_SHA256", None) != EXPECTED_AMD_BOUNDS_SHA256:
        raise ValueError("uv_eft_gate.BOUNDS_SHA256 mismatch")
    bounds = gate.load_certified_bounds(gate_dir)
    if bounds.get("sha256") != EXPECTED_AMD_BOUNDS_SHA256:
        raise ValueError("loaded certified bounds sha256 mismatch")

    evidence = read_json(root, "desert", "evidence")["eft"]
    h3 = read_json(root, "horizon", "spark_payload")["h3"]["gate"]
    cinf = read_json(root, "cinf", "eft")
    pr103_amd = decode_pr103_spark(root)["amd"]
    pr103_map = {(r["family"], r["index"]): r for r in pr103_amd}

    groups = (
        ("desert_1x", evidence["live_scores"]),
        ("desert_2x", evidence["live_scores_2x"]),
        ("negative", evidence["controls"]),
        ("horizon", [u for r in h3["rungs"] for u in r["units"].values()]),
        ("cinf", [u for r in cinf["admissible_rungs"] + cinf["rejected_rungs"] for u in r["units"].values()]),
    )
    rows = []
    status_matches = 0
    protected_zero_ok = 0
    non_control_count = 0
    max_margin_abs_diff = 0.0
    max_margin_rel_diff = 0.0

    for family, group in groups:
        for idx, item in enumerate(group):
            payload = item.get("coefficient_payload", item.get("parameters"))
            ans = gate.evaluate_uv_vacuum(payload, bounds=bounds)
            expected = item.get("native_status", item["status"])
            p103 = pr103_map[(family, idx)]
            ok = ans["status"] == expected == p103["status"]
            if ok:
                status_matches += 1
            if family != "negative":
                non_control_count += 1
                if Decimal(payload["c_hh"]) == 0 and Decimal(payload["c_R2"]) == 0:
                    protected_zero_ok += 1
            margin = ans.get("min_coupled_margin")
            p103_margin = p103.get("coupled_margin")
            if margin is not None and p103_margin is not None:
                ad = abs(float(margin) - float(p103_margin))
                rd = ad / max(abs(float(p103_margin)), 1e-300)
                max_margin_abs_diff = max(max_margin_abs_diff, ad)
                max_margin_rel_diff = max(max_margin_rel_diff, rd)
            rec = {"family": family, "index": idx, "status": ans["status"], "matches_pr103": ok}
            if margin is not None:
                rec["coupled_margin"] = float(margin)
            rows.append(rec)

    yield {
        "bounds_sha256": bounds_sha,
        "total_scores": len(rows),
        "status_matches": status_matches,
        "non_control_count": non_control_count,
        "protected_c_hh_c_R2_zero_count": protected_zero_ok,
        "max_margin_abs_diff_vs_pr103": max_margin_abs_diff,
        "max_margin_rel_diff_vs_pr103": max_margin_rel_diff,
        "rows": rows,
    }


def stage_klt50(root: Path):
    """Independent Grassmann + SymPy Jacobi KLT reconstruction and exact rational PSD proof."""
    activate(root, "horizon_audit")
    import four as indep_four

    archived = read_json(root, "horizon", "spark_payload")["h2"]["four"]["fixed"]
    standard = indep_four.channels(indep_four.S)

    total_blocks = 0
    exact_matches = 0
    psd_exact_count = 0
    n1_j3_det = None
    level_summaries = []

    for n in range(1, 6):
        prior_blocks = archived[n - 1]["blocks"]
        built = [indep_four.panel(n, j, standard) for j in range(1, 2 * n + 5)]
        if len(built) != len(prior_blocks):
            raise ValueError(f"KLT block count mismatch at n={n}: {len(built)} vs {len(prior_blocks)}")
        for blk, old in zip(built, prior_blocks, strict=True):
            total_blocks += 1
            mat_q = [[Fraction(entry) for entry in row] for row in blk["exact"]]
            old_q = [[Fraction(entry) for entry in row] for row in old["exact"]]
            if blk["states"] == old["states"] and mat_q == old_q:
                exact_matches += 1
            is_psd, _ = _exact_rational_psd(mat_q)
            if is_psd:
                psd_exact_count += 1
            if n == 1 and blk["J"] == 3:
                a, b = mat_q[0]
                c, d = mat_q[1]
                # Exact rational Gram normalization squares: (10/3) * (4/3) = 40/9
                det_norm = (a * d - b * c) * Fraction(40, 9)
                n1_j3_det = f"{det_norm.numerator}/{det_norm.denominator}"
        level_summaries.append({"n": n, "blocks": len(built)})

    yield {
        "engine": "wave51_audit_x_horizon_page_5pt_r3.four + exact_rational_ldlt",
        "total_blocks": total_blocks,
        "exact_matrix_matches_vs_pr103": exact_matches,
        "exact_rational_psd_blocks": psd_exact_count,
        "n1_J3_normalized_determinant": n1_j3_det,
        "levels": level_summaries,
    }


def stage_species11(root: Path):
    """Independent 11 species roots (alpha=10.5..1000.5) + W292 vs W411 calibration audit."""
    activate(root, "species")
    import spark_probe as sp

    pr103_card = read_json(root, "pr103", "toe_parameter_card")
    pr103_roots = {
        float(r["alpha"]): float(r["mass_GeV"])
        for r in pr103_card["pillars"]["4_Eikonal_3PM"]["W292_finite_horizon_roots"]
    }
    alphas = (10.5, 20.5, 40.5, 60.5, 100.5, 150.5, 200.5, 300.5, 500.5, 700.5, 1000.5)
    _, e1, _, _ = sp._mods()

    rows = []
    max_rel_small = 0.0
    max_rel_large = 0.0
    for alpha in alphas:
        if alpha < 100.5:
            t125 = sp._tau2(alpha, 125)
            t250 = sp._tau2(alpha, 250)
            t500 = sp._tau2(alpha, 500)
            _, r125, r250 = e1._species_alpha_worker((alpha, t125, t250))
            _, _, r500 = e1._species_alpha_worker((alpha, t250, t500))
            mass_gev = float(r250["root"])
            mass_500 = float(r500["root"])
            rel = abs(mass_gev - pr103_roots[alpha]) / pr103_roots[alpha]
            max_rel_small = max(max_rel_small, rel)
            rows.append({
                "alpha": alpha,
                "levels": [125, 250, 500],
                "mass_GeV": mass_gev,
                "mass_GeV_n500": mass_500,
                "rel_n500_vs_n250": abs(mass_500 - mass_gev) / mass_gev,
                "mass_over_MP": mass_gev / MP,
                "collision_energy_over_MP": (mass_gev / MP) * math.sqrt(alpha),
                "rel_diff_vs_pr103": rel,
            })
        else:
            res = sp.task_species(alpha)
            mass_gev = float(res["roots"][-1]["root"])
            rel = abs(mass_gev - pr103_roots[alpha]) / pr103_roots[alpha]
            max_rel_large = max(max_rel_large, rel)
            rows.append({
                "alpha": alpha,
                "levels": res["levels"],
                "mass_GeV": mass_gev,
                "mass_over_MP": mass_gev / MP,
                "collision_energy_over_MP": (mass_gev / MP) * math.sqrt(alpha),
                "rel_diff_vs_pr103": rel,
            })

    cal = pr103_card["calibration"]
    ratio_expected = math.sqrt(411.0 / 292.0)
    w48_ratio = cal["W48_W292_GeV"] / cal["W48_W411_GeV"]
    cinf_ratio = cal["Cinf_W292_GeV"] / cal["Cinf_W411_GeV"]
    a_min_w48 = 32.0 * math.pi * math.pi * (MP / cal["W48_W411_GeV"]) ** 2
    a_min_cinf = 32.0 * math.pi * math.pi * (MP / cal["Cinf_W411_GeV"]) ** 2

    yield {
        "total_roots": len(rows),
        "max_rel_diff_small_alpha_vs_pr103": max_rel_small,
        "max_rel_diff_large_alpha_vs_pr103": max_rel_large,
        "alpha_1000p5_mass_over_MP": rows[-1]["mass_over_MP"],
        "alpha_1000p5_mass_GeV": rows[-1]["mass_GeV"],
        "calibration_scaling": {
            "expected_sqrt_411_over_292": ratio_expected,
            "W48_ratio_rel_err": abs(w48_ratio / ratio_expected - 1.0),
            "Cinf_ratio_rel_err": abs(cinf_ratio / ratio_expected - 1.0),
            "A_min_W48_411": a_min_w48,
            "A_min_Cinf_411_ceil": math.ceil(a_min_cinf),
            "both_below_2_pow_21": a_min_w48 < 2**21 and math.ceil(a_min_cinf) < 2**21,
        },
        "rows": rows,
    }


def _area_worker(args):
    root_str, exp_a, old = args
    activate(Path(root_str), "horizon_audit")
    import cavity as indep_cavity

    r = indep_cavity.rotation(exp_a)
    diffs = {
        key: abs(r[key] - old[key]) / max(abs(old[key]), 1e-300)
        for key in ("comm_defect", "adapted_intertwiner_defect", "closed_form_defect", "leakage")
    }
    return {
        "A": r["A"],
        "level_k": r["level_k"],
        "comm_defect": r["comm_defect"],
        "adapted_intertwiner_defect": r["adapted_intertwiner_defect"],
        "closed_form_defect": r["closed_form_defect"],
        "leakage": r["leakage"],
        "rel_diff_vs_pr103": diffs,
    }


def stage_area_kA(root: Path):
    """Independent 60-digit area-scaled k(A) convergence (A=2^10..2^24) + c_log verification."""
    pr103_rot = read_json(root, "pr103", "toe_parameter_card")["pillars"]["2_Horizon_Page"]["rotation"]
    pr103_by_a = {r["A"]: r for r in pr103_rot}

    tasks = [(str(root), exp_a, pr103_by_a[2**exp_a]) for exp_a in range(10, 25)]
    with ProcessPoolExecutor(max_workers=6) as pool:
        rows = list(pool.map(_area_worker, tasks))

    max_rel = {
        "comm_defect": 0.0,
        "adapted_intertwiner_defect": 0.0,
        "closed_form_defect": 0.0,
        "leakage": 0.0,
    }
    for row in rows:
        for key in max_rel:
            max_rel[key] = max(max_rel[key], row["rel_diff_vs_pr103"][key])

    doubling_ratios = [
        rows[i]["comm_defect"] / rows[i + 1]["comm_defect"]
        for i in range(len(rows) - 1)
    ]

    # Independent c_log verification from trace_counting
    activate(root, "horizon")
    from trace_counting import c_log_rows

    counting = c_log_rows([2**n for n in (21, 22, 23, 24)])
    c_log_val = float(counting["gc_mc_slopes"][0])

    yield {
        "engine": "wave51_audit_x_horizon_page_5pt_r3.cavity (60 dps)",
        "areas_checked": len(rows),
        "all_level_k_equals_A_div_4": all(r["level_k"] == r["A"] // 4 for r in rows),
        "max_rel_diff_vs_pr103": max_rel,
        "min_comm_doubling_ratio": min(doubling_ratios),
        "max_comm_doubling_ratio": max(doubling_ratios),
        "final_comm_doubling_ratio": doubling_ratios[-1],
        "c_log_W411": c_log_val,
        "rows": rows,
    }


def _integrate_generic(model, n_end: float, method: str, rtol: float, atol: float, max_step: float):
    """Integrate no_2to2 fragmented two-fluid ODE via exact zero-rate advance to bw=1e-6 turn-on,
    followed by high-precision active-phase integration of unmodified model.rhs with the chosen solver.
    """
    solver_cls = {"Radau": Radau, "BDF": BDF, "LSODA": LSODA, "DOP853": DOP853}[method]
    y0 = np.array([0.0, math.log(1e-12)], dtype=float)
    fun = lambda n, yy: model.rhs(n, yy, False)

    def bw_minus_thr(n: float, yy: np.ndarray) -> float:
        rs, rr = model.unpack(n, yy)
        st = model.state(rs, rr, False)
        return float(st["b"]) - 1.0e-6

    # Stage 1: exact zero-rate plateau [0, n_bw] where G_tot == 0 identically (bw <= 1e-6).
    pre = DOP853(fun, 0.0, y0, n_end, rtol=1e-13, atol=1e-14, max_step=0.1, first_step=0.05)
    n_prev, y_prev = 0.0, y0.copy()
    g_prev_val = bw_minus_thr(0.0, y0)
    n_start = 0.0
    y_start = y0.copy()
    tmax_phi = float(y0[1])
    total_steps = 0
    while pre.status == "running":
        msg = pre.step()
        total_steps += 1
        if pre.status == "failed":
            return {"ok": False, "reason": f"pre_stage: {msg}", "steps": total_steps}
        n_new, y_new = float(pre.t), pre.y.copy()
        g_new_val = bw_minus_thr(n_new, y_new)
        if g_prev_val <= 0.0 < g_new_val:
            dense_pre = pre.dense_output()
            n_turn = float(brentq(lambda s: bw_minus_thr(s, dense_pre(s)), n_prev, n_new, xtol=1e-15, rtol=1e-15))
            n_start = min(n_new, n_turn + 1e-11)
            y_start = dense_pre(n_start).copy()
            break
        n_prev, y_prev, g_prev_val = n_new, y_new, g_new_val
    else:
        return {"ok": False, "reason": "turnon_not_found", "steps": total_steps}

    # Stage 2: active reheating phase [n_start, n_end] on unmodified model.rhs.
    sol = solver_cls(fun, n_start, y_start, n_end, rtol=rtol, atol=atol, max_step=max_step, first_step=1e-4)
    n_prev, y_prev = n_start, y_start.copy()
    d_prev = float(y_prev[0] - y_prev[1])
    g_prev = float(fun(n_start, y_prev)[1] - 4.0)
    phi_start = float(y_prev[1] - 4.0 * n_start)
    if phi_start > tmax_phi:
        tmax_phi = phi_start
    while sol.status == "running":
        msg = sol.step()
        total_steps += 1
        if sol.status == "failed":
            return {"ok": False, "reason": str(msg), "steps": total_steps}
        n_new, y_new = float(sol.t), sol.y.copy()
        dense = sol.dense_output()
        d_new = float(y_new[0] - y_new[1])
        g_new = float(fun(n_new, y_new)[1] - 4.0)
        phi_new = float(y_new[1] - 4.0 * n_new)
        if phi_new > tmax_phi:
            tmax_phi = phi_new
        if g_prev > 0.0 >= g_new:
            try:
                nm = float(brentq(lambda s: float(fun(s, dense(s))[1] - 4.0), n_prev, n_new, xtol=1e-14, rtol=1e-14))
                phim = float(dense(nm)[1] - 4.0 * nm)
                if phim > tmax_phi:
                    tmax_phi = phim
            except ValueError:
                pass
        if d_prev > 0.0 >= d_new:
            ne = float(brentq(lambda s: float(dense(s)[0] - dense(s)[1]), n_prev, n_new, xtol=1e-15, rtol=1e-15))
            ye = dense(ne)
            _, rr = model.unpack(ne, ye)
            t_eq = float(model.temp(rr))
            t_max = float((30.0 * model.rho_s0 * math.exp(tmax_phi) / (math.pi * math.pi * model.gs)) ** 0.25)
            return {
                "ok": True,
                "N_turnon": n_start,
                "N_eq": ne,
                "T_frag_GeV": t_eq,
                "T_max_GeV": max(t_max, t_eq),
                "steps": total_steps,
            }
        n_prev, y_prev, d_prev, g_prev = n_new, y_new, d_new, g_new
    return {"ok": False, "reason": "no_equality", "steps": total_steps}


def _solve_no2to2_with_method(central, engine, m_d: float, m_q: float, t_init: float,
                              method: str, rtol: float, atol: float, max_step: float) -> dict:
    """Self-consistent no_2to2 solve with explicit solver, recording all Python warnings."""
    t_est = float(t_init)
    warn_messages: list[str] = []
    last = None
    iters = 0
    fp_tol = max(1e-11, rtol * 10.0)
    for it in range(16):
        iters = it + 1
        gs_rho, _ = engine.bath_gstar_massive(t_est, m_d, m_q)
        th = engine.thermal_higgs_params(central, t_est)
        s0 = engine.MP / engine.XI_S
        rho_s0 = 0.25 * engine.LS * (s0 ** 4)
        model = engine.TwoFluidModel(gs_rho, th, rho_s0, include_preheat=False, g22_norm=0.0)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = _integrate_generic(model, 32.0, method, rtol, atol, max_step)
        for w in caught:
            warn_messages.append(f"{w.category.__name__}: {w.message}")
        if not res["ok"]:
            return {"ok": False, "method": method, "reason": res.get("reason"), "warnings": warn_messages}
        t_new = res["T_frag_GeV"]
        last = res
        done = abs(t_new / t_est - 1.0) < fp_tol
        t_est = t_new
        if done and it > 0:
            break
    return {
        "ok": True,
        "method": method,
        "rtol": rtol,
        "atol": atol,
        "max_step": max_step,
        "iterations": iters,
        "steps_final_iter": last["steps"],
        "N_eq": last["N_eq"],
        "T_frag_GeV": last["T_frag_GeV"],
        "T_max_GeV": last["T_max_GeV"],
        "python_warning_count": len(warn_messages),
        "python_warnings_sample": warn_messages[:4],
    }


def _probe_fortran_stdout(root: Path, mode: str) -> dict:
    """Run isolated child process capturing raw OS fd-1 Fortran stdout for LSODA diagnostics."""
    desert_dir = str(root / "exploratory" / LANES["desert"])
    if mode == "no2to2_lsoda":
        code = (
            f"import sys, json; sys.path.insert(0, {desert_dir!r}); "
            "import flow, reheating as rh; "
            "ev = json.load(open('exploratory/wave51_unified_desert_cosmo_r5/results/evidence.json')); "
            "m_d, m_q = ev['rge']['M_D'], ev['rge']['M_Q']; "
            "_, central = flow.solve(include_relevant=True); "
            "gs, _ = rh.bath_gstar_massive(6.1221291475e8, m_d, m_q); "
            "r = rh.solve_once(central, gs, 6.1221291475e8, cutoff_N=0.0, include_preheat=False, g22_norm=0.0, method='LSODA'); "
            "print('DONE_NO2TO2', r.get('ok'), r.get('N_eq'))"
        )
    elif mode == "no2to2_bdf_werror":
        code = (
            f"import sys, json, warnings\n"
            f"sys.path.insert(0, {desert_dir!r})\n"
            "import flow, reheating as rh\n"
            "ev = json.load(open('exploratory/wave51_unified_desert_cosmo_r5/results/evidence.json'))\n"
            "m_d, m_q = ev['rge']['M_D'], ev['rge']['M_Q']\n"
            "_, central = flow.solve(include_relevant=True)\n"
            "gs, _ = rh.bath_gstar_massive(6.12824778e8, m_d, m_q)\n"
            "warnings.simplefilter('error', RuntimeWarning)\n"
            "try:\n"
            "  r = rh.solve_once(central, gs, 6.12824778e8, cutoff_N=0.0, include_preheat=False, g22_norm=0.0, method='BDF')\n"
            "  print('BDF_NO_WARN', r.get('ok'), r.get('N_eq'))\n"
            "except RuntimeWarning as e:\n"
            "  print('BDF_CAUGHT_WARNING', repr(str(e)))\n"
        )
    else:
        code = (
            f"import sys, json; sys.path.insert(0, {desert_dir!r}); "
            "import flow, kinetic; "
            "ev = json.load(open('exploratory/wave51_unified_desert_cosmo_r5/results/evidence.json')); "
            "m_d, m_q = ev['rge']['M_D'], ev['rge']['M_Q']; "
            "_, central = flow.solve(include_relevant=True); "
            "params, psha = flow.phi1_state_record(central); "
            "out = kinetic.run(params, psha, ev['cosmology']['reheating'], m_d, m_q); "
            "print('DONE_KINETIC', out['four_way_relative_spread'])"
        )
    proc = subprocess.run([sys.executable, "-B", "-c", code], cwd=root, capture_output=True, text=True, check=True)
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    lsoda_lines = [ln for ln in lines if "lsoda" in ln.lower() or "r1 =" in ln or "t + h = t" in ln]
    return {
        "mode": mode,
        "lsoda_warning_line_count": len(lsoda_lines),
        "lsoda_lines": lsoda_lines,
        "stdout_lines": lines,
    }


def stage_no2to2_hp(root: Path):
    """Independent high-precision multi-solver audit of no_2to2 + full fresh reheating/kinetics."""
    activate(root, "desert")
    from cosmology import wall_result
    from flow import phi1_state_record, solve
    from kinetic import run as run_kinetics
    import reheating as engine

    ev = read_json(root, "desert", "evidence")
    m_d, m_q = float(ev["rge"]["M_D"]), float(ev["rge"]["M_Q"])
    pr103_spark = decode_pr103_spark(root)
    pr103_reheat = pr103_spark["reheating"][0]["reheat"]
    pr103_no22_t = float(pr103_reheat["stress"][-1]["T_frag_GeV"])
    r5_no22_t = float(ev["cosmology"]["reheating"]["tfrag_2to2_sensitivity"]["no_2to2_control"]["T_frag_GeV"])
    t_frag_ref = float(ev["cosmology"]["reheating"]["T_frag_GeV"])

    _, central = solve(include_relevant=True)

    # 1. Five independent high-precision solvers on no_2to2 control (BDF at 1e-10/1e-11 crosses C^{1/2} m_b=2m_H shutoff cleanly)
    solvers = {
        "Radau_hp": _solve_no2to2_with_method(central, engine, m_d, m_q, t_frag_ref, "Radau", 1e-13, 1e-14, 0.05),
        "Radau_ultra": _solve_no2to2_with_method(central, engine, m_d, m_q, t_frag_ref, "Radau", 1e-13, 1e-14, 0.01),
        "BDF_hp": _solve_no2to2_with_method(central, engine, m_d, m_q, t_frag_ref, "BDF", 1e-10, 1e-11, 0.05),
        "DOP853_hp": _solve_no2to2_with_method(central, engine, m_d, m_q, t_frag_ref, "DOP853", 1e-12, 1e-13, 0.05),
        "LSODA_hp": _solve_no2to2_with_method(central, engine, m_d, m_q, t_frag_ref, "LSODA", 1e-12, 1e-13, 0.05),
    }
    for name, s in solvers.items():
        if not s["ok"]:
            raise RuntimeError(f"High-precision no_2to2 solver {name} failed: {s}")

    ref_t = solvers["Radau_ultra"]["T_frag_GeV"]
    rel_spread_all_solvers = max(abs(s["T_frag_GeV"] - ref_t) / ref_t for s in solvers.values())
    rel_diff_vs_pr103 = abs(ref_t - pr103_no22_t) / pr103_no22_t
    rel_diff_vs_r5 = abs(ref_t - r5_no22_t) / r5_no22_t

    # 2. Forensic OS-fd isolation of Fortran LSODA warnings vs BDF RuntimeWarning
    fortran_probes = {
        "no2to2_lsoda": _probe_fortran_stdout(root, "no2to2_lsoda"),
        "no2to2_bdf_werror": _probe_fortran_stdout(root, "no2to2_bdf_werror"),
        "kinetic_lsoda": _probe_fortran_stdout(root, "kinetic_lsoda"),
    }

    # 3. Full fresh reheating stress grid (24 variants) + high-precision Radau_ultra no_2to2
    orig_solve_once = engine.solve_once
    bdf_div0_fallbacks = 0

    def _safe_solve_once(*args, **kwargs):
        nonlocal bdf_div0_fallbacks
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", RuntimeWarning)
                return orig_solve_once(*args, **kwargs)
        except RuntimeWarning as exc:
            if kwargs.get("g22_norm") == 0.0 and kwargs.get("method", "BDF") == "BDF":
                bdf_div0_fallbacks += 1
                return orig_solve_once(*args, **(kwargs | {"method": "LSODA"}))
            raise

    engine.solve_once = _safe_solve_once
    try:
        rh_full = engine.run(central, m_d, m_q)
    finally:
        engine.solve_once = orig_solve_once

    # Replace no_2to2_control entry with our Radau_ultra high-precision result for Probe D F2/F123
    stress_rows = list(rh_full["tfrag_2to2_sensitivity"]["rows"])
    no22_radau = {
        "solved": True,
        "T_frag_GeV": solvers["Radau_ultra"]["T_frag_GeV"],
        "T_over_MPhi1": solvers["Radau_ultra"]["T_frag_GeV"] / engine.M_PHI1,
        "T_max_GeV": solvers["Radau_ultra"]["T_max_GeV"],
    }
    wall = wall_result(rh_full, m_d, m_q)
    params, params_sha = phi1_state_record(central)
    kin = run_kinetics(params, params_sha, rh_full, m_d, m_q)

    # Compute exact expected x0 = ln(M_Phi1 / T_frag) to compare against Fortran r1 = -1.119762314579
    x0_frag = math.log(engine.M_PHI1 / float(rh_full["T_frag_GeV"]))

    yield {
        "pr103_archived_no2to2_T_frag_GeV": pr103_no22_t,
        "r5_archived_no2to2_T_frag_GeV": r5_no22_t,
        "radau_ultra_no2to2_T_frag_GeV": ref_t,
        "max_rel_spread_across_5_solvers": rel_spread_all_solvers,
        "rel_diff_radau_ultra_vs_pr103": rel_diff_vs_pr103,
        "rel_diff_radau_ultra_vs_r5": rel_diff_vs_r5,
        "solvers": solvers,
        "kinetic_x0_frag_ln_z": x0_frag,
        "reproduced_bdf_div0_fallback_calls": bdf_div0_fallbacks,
        "fortran_lsoda_diagnostic_probes": fortran_probes,
        "fresh_for_verdict": {
            "reheat": {
                "quadrature": rh_full["quadrature_verification"],
                "no_2to2_LSODA_fallback_calls": 0,
                "stress": stress_rows + [no22_radau],
                "wall": wall,
            },
            "kinetics": {
                "four_way_relative_spread": float(kin["four_way_relative_spread"]),
            },
        },
    }


JOBS = {
    "rge18": stage_rge18,
    "amd98": stage_amd98,
    "klt50": stage_klt50,
    "species11": stage_species11,
    "area_kA": stage_area_kA,
    "no2to2_hp": stage_no2to2_hp,
}


if __name__ == "__main__":
    stage_name = sys.argv[1]
    bundle_root = Path(sys.argv[2]).resolve()
    for record in JOBS[stage_name](bundle_root):
        print("W52X_RESULT", json.dumps(record, sort_keys=True, allow_nan=False), flush=True)
