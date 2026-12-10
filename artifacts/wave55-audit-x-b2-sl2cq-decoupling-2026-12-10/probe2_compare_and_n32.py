"""Probe 2 analysis: cross-check all 100 base cells vs PR #112 and analyze N=32 stress test."""

from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from harvest import verify_archived, write_clean_json
from independent_sl2cq import IndependentPairExchange, IndependentShell, svd_norm

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGET_DIR = REPO / "exploratory/wave54_b2_sl2cq_decoupling_dynamical"
AREAS = [1024, 16384, 262144, 2097152, 8388608]
BASE_DEPTHS = [4, 8, 12, 16, 24]
PROFILES = ["sharp", "friedrichs", "tukey", "fejer"]


def fit_slope(samples, floor=1e-12, last_k=4):
    used = [(x, y) for x, y in samples if y is not None and math.isfinite(y) and y > floor]
    if len(used) < 2:
        return None
    used = used[-last_k:]
    lx = np.log(np.array([u[0] for u in used], dtype=float))
    ly = np.log(np.array([u[1] for u in used], dtype=float))
    sec = np.diff(ly) / np.diff(lx)
    return {
        "slope": float(np.polyfit(lx, ly, 1)[0]),
        "points": [u[0] for u in used],
        "secant_range": [float(np.min(sec)), float(np.max(sec))],
    }


def rel_err(a, b, floor=1e-12):
    return abs(a - b) / max(abs(b), floor)


def analyze_probe2():
    spark, receipt = verify_archived(
        HERE / "results/probe2_spark_sweep.json",
        HERE / "results/probe2_spark_sweep.receipt.json",
        HERE / "results/probe2_spark_sweep.json.gz",
    )
    t_sweep = json.loads((TARGET_DIR / "results/sweep.json").read_text())
    t_supp = json.loads((TARGET_DIR / "results/supplement.json").read_text())
    t_sum = json.loads((TARGET_DIR / "results/summary.json").read_text())

    ind_rows = {(r["area"], r["depth"], r["profile"]): r for r in spark["rows"]}
    tsw_rows = {(r["area"], r["depth"], r["profile"]): r for r in t_sweep["rows"]}
    tsup_rows = {(r["area"], r["depth"], r["profile"]): r for r in t_supp["rows"]}

    max_alg_abs = 0.0
    max_alg_rel_above_1e11 = 0.0
    max_band_abs = 0.0
    max_band_rel = 0.0
    rank_mismatches = 0
    max_exch_edge_rel = 0.0
    max_exch_fixed_abs = 0.0
    max_exch_fixed_rel_above_1e11 = 0.0
    max_exch_full_rel = 0.0
    max_upper_log1p_abs = 0.0

    for a, d, p in product(AREAS, BASE_DEPTHS, PROFILES):
        ir = ind_rows[(a, d, p)]
        tr = tsw_rows[(a, d, p)]
        sr = tsup_rows[(a, d, p)]

        for sp in ("g", "f"):
            for kind in ("cross", "boost"):
                for metric in (
                    "fixed_input",
                    "interior_inputs",
                    "edge_outputs",
                    "interior_outputs",
                    "edge_from_interior",
                    "full",
                ):
                    av = ir["algebra"][sp][kind][metric]
                    bv = tr["algebra"][sp][kind][metric]
                    diff = abs(av - bv)
                    max_alg_abs = max(max_alg_abs, diff)
                    if max(av, bv) > 1e-11:
                        max_alg_rel_above_1e11 = max(max_alg_rel_above_1e11, diff / max(bv, 1e-12))

            sb_i = ir["spectral_bands"][sp]
            sb_t = sr["spectral_bands"][sp]
            if sb_i["spectral_rank"] != sb_t["spectral_rank"]:
                rank_mismatches += 1
            for k in ("cross_spectral_band", "boost_spectral_band", "spectral_top_shell_overlap"):
                diff = abs(sb_i[k] - sb_t[k])
                max_band_abs = max(max_band_abs, diff)
                max_band_rel = max(max_band_rel, rel_err(sb_i[k], sb_t[k]))

        for word in ("gg", "gf", "ff", "ggg", "ggf", "gff"):
            ei = ir["exchange"][word]
            et = tr["exchange"][word]
            es = sr["exchange"][word]
            max_exch_edge_rel = max(
                max_exch_edge_rel,
                rel_err(ei["edge_block_lower_bound"], et["edge_block_lower_bound"]),
            )
            max_upper_log1p_abs = max(
                max_upper_log1p_abs,
                abs(ei["full_gram_upper_log1p"] - es["full_gram_upper_log1p"]),
            )
            if len(word) == 2:
                av = ei["fixed_gram_column"]
                bv = et["fixed_gram_column"]
                max_exch_fixed_abs = max(max_exch_fixed_abs, abs(av - bv))
                if max(av, bv) > 1e-11:
                    max_exch_fixed_rel_above_1e11 = max(
                        max_exch_fixed_rel_above_1e11, abs(av - bv) / max(bv, 1e-12)
                    )
                if d <= 8:
                    for k in ("full_gram", "lowest_type_gram", "growing_interior_gram"):
                        if max(ei[k], es[k]) > 1e-11:
                            max_exch_full_rel = max(max_exch_full_rel, rel_err(ei[k], es[k]))
            elif d <= 8:
                for k in ("lowest_type_seed_gram", "edge_seed_gram"):
                    if max(ei[k], es[k]) > 1e-11:
                        max_exch_full_rel = max(max_exch_full_rel, rel_err(ei[k], es[k]))

    # Landmark comparisons explicitly cited in PR #112 and the audit brief
    t_term = ind_rows[(8388608, 24, "sharp")]
    n24_boost_slope = fit_slope([(a, ind_rows[(a, 24, "sharp")]["algebra"]["g"]["boost"]["interior_inputs"]) for a in AREAS])
    n24_gf_slope_sharp = fit_slope([(a, ind_rows[(a, 24, "sharp")]["exchange"]["gf"]["edge_block_lower_bound"]) for a in AREAS])
    n24_ggf_slope_sharp = fit_slope([(a, ind_rows[(a, 24, "sharp")]["exchange"]["ggf"]["edge_block_lower_bound"]) for a in AREAS])
    n24_gf_slope_fried = fit_slope([(a, ind_rows[(a, 24, "friedrichs")]["exchange"]["gf"]["edge_block_lower_bound"]) for a in AREAS])
    n24_ggf_slope_fried = fit_slope([(a, ind_rows[(a, 24, "friedrichs")]["exchange"]["ggf"]["edge_block_lower_bound"]) for a in AREAS])

    landmarks_n24 = {
        "g_cross_growing_interior_A23_N24_sharp": {
            "independent": t_term["algebra"]["g"]["cross"]["interior_inputs"],
            "target": tsw_rows[(8388608, 24, "sharp")]["algebra"]["g"]["cross"]["interior_inputs"],
        },
        "g_cross_spectral_band_A23_N24_sharp": {
            "independent": t_term["spectral_bands"]["g"]["cross_spectral_band"],
            "target": tsup_rows[(8388608, 24, "sharp")]["spectral_bands"]["g"]["cross_spectral_band"],
        },
        "g_spectral_rank_A23_N24_sharp": {
            "independent": t_term["spectral_bands"]["g"]["spectral_rank"],
            "target": tsup_rows[(8388608, 24, "sharp")]["spectral_bands"]["g"]["spectral_rank"],
        },
        "g_boost_growing_area_slope_N24_sharp": {
            "independent": n24_boost_slope["slope"],
            "target": t_sum["finite_window_fits"]["algebra"]["g/boost/interior_inputs"]["area_at_fixed_depth"]["sharp/24"]["slope"],
        },
        "gf_edge_area_slope_N24_sharp": {
            "independent": n24_gf_slope_sharp["slope"],
            "target": t_sum["finite_window_fits"]["exchange"]["gf/edge_block_lower_bound"]["area_at_fixed_depth"]["sharp/24"]["slope"],
        },
        "ggf_edge_area_slope_N24_sharp": {
            "independent": n24_ggf_slope_sharp["slope"],
            "target": t_sum["finite_window_fits"]["exchange"]["ggf/edge_block_lower_bound"]["area_at_fixed_depth"]["sharp/24"]["slope"],
        },
        "gf_edge_area_slope_N24_friedrichs": {
            "independent": n24_gf_slope_fried["slope"],
            "target": t_sum["finite_window_fits"]["exchange"]["gf/edge_block_lower_bound"]["area_at_fixed_depth"]["friedrichs/24"]["slope"],
        },
        "ggf_edge_area_slope_N24_friedrichs": {
            "independent": n24_ggf_slope_fried["slope"],
            "target": t_sum["finite_window_fits"]["exchange"]["ggf/edge_block_lower_bound"]["area_at_fixed_depth"]["friedrichs/24"]["slope"],
        },
    }

    # --- Deeper Stress-Test Rung N = 32 Analysis ---
    n32_profiles = {}
    for prof in PROFILES:
        r10 = ind_rows[(1024, 32, prof)]
        r14 = ind_rows[(16384, 32, prof)]
        r18 = ind_rows[(262144, 32, prof)]
        r21 = ind_rows[(2097152, 32, prof)]
        r23 = ind_rows[(8388608, 32, prof)]

        # Fit slopes on both perturbative last-3 {2^18, 2^21, 2^23} and last-4 {2^14..2^23}
        # and explicit 2-point {2^18, 2^23} secant from the stress-test triple {2^10, 2^18, 2^23}.
        gf_last4 = fit_slope([(a, ind_rows[(a, 32, prof)]["exchange"]["gf"]["edge_block_lower_bound"]) for a in AREAS], last_k=4)
        ggf_last4 = fit_slope([(a, ind_rows[(a, 32, prof)]["exchange"]["ggf"]["edge_block_lower_bound"]) for a in AREAS], last_k=4)
        boost_last4 = fit_slope([(a, ind_rows[(a, 32, prof)]["algebra"]["g"]["boost"]["interior_inputs"]) for a in AREAS], last_k=4)

        gf_18_23 = math.log(
            r23["exchange"]["gf"]["edge_block_lower_bound"] / r18["exchange"]["gf"]["edge_block_lower_bound"]
        ) / math.log(8388608 / 262144)
        ggf_18_23 = math.log(
            r23["exchange"]["ggf"]["edge_block_lower_bound"] / r18["exchange"]["ggf"]["edge_block_lower_bound"]
        ) / math.log(8388608 / 262144)

        n32_profiles[prof] = {
            "A_2p10": {
                "h_J2": abs(-math.pi / (1024 / 4 + 2)) * (33.0 ** 2),
                "g_cross_interior": r10["algebra"]["g"]["cross"]["interior_inputs"],
                "g_band_cross": r10["spectral_bands"]["g"]["cross_spectral_band"],
                "gf_fixed_gram": r10["exchange"]["gf"]["fixed_gram_column"],
                "gf_edge": r10["exchange"]["gf"]["edge_block_lower_bound"],
                "ggf_edge": r10["exchange"]["ggf"]["edge_block_lower_bound"],
            },
            "A_2p14": {
                "h_J2": abs(-math.pi / (16384 / 4 + 2)) * (33.0 ** 2),
                "gf_fixed_gram": r14["exchange"]["gf"]["fixed_gram_column"],
                "gf_edge": r14["exchange"]["gf"]["edge_block_lower_bound"],
                "ggf_edge": r14["exchange"]["ggf"]["edge_block_lower_bound"],
            },
            "A_2p18": {
                "h_J2": abs(-math.pi / (262144 / 4 + 2)) * (33.0 ** 2),
                "g_cross_interior": r18["algebra"]["g"]["cross"]["interior_inputs"],
                "g_band_cross": r18["spectral_bands"]["g"]["cross_spectral_band"],
                "gf_fixed_gram": r18["exchange"]["gf"]["fixed_gram_column"],
                "gf_edge": r18["exchange"]["gf"]["edge_block_lower_bound"],
                "ggf_edge": r18["exchange"]["ggf"]["edge_block_lower_bound"],
            },
            "A_2p23": {
                "h_J2": abs(-math.pi / (8388608 / 4 + 2)) * (33.0 ** 2),
                "g_cross_interior": r23["algebra"]["g"]["cross"]["interior_inputs"],
                "g_band_cross": r23["spectral_bands"]["g"]["cross_spectral_band"],
                "g_spectral_rank": r23["spectral_bands"]["g"]["spectral_rank"],
                "g_top_shell_overlap": r23["spectral_bands"]["g"]["spectral_top_shell_overlap"],
                "gf_fixed_gram": r23["exchange"]["gf"]["fixed_gram_column"],
                "gf_edge": r23["exchange"]["gf"]["edge_block_lower_bound"],
                "ggf_edge": r23["exchange"]["ggf"]["edge_block_lower_bound"],
            },
            "slopes": {
                "boost_interior_last4": boost_last4,
                "gf_edge_last4": gf_last4,
                "ggf_edge_last4": ggf_last4,
                "gf_edge_secant_2p18_to_2p23": gf_18_23,
                "ggf_edge_secant_2p18_to_2p23": ggf_18_23,
            },
        }

    # Test N^4 perturbative edge scaling at A=2^23 vs exp(C |h| J^2) blowup at A=2^10
    n_seq = [4, 8, 12, 16, 24, 32]
    depth_scaling_sharp = {}
    for a in (1024, 262144, 8388608):
        gf_vals = [ind_rows[(a, n, "sharp")]["exchange"]["gf"]["edge_block_lower_bound"] for n in n_seq]
        ggf_vals = [ind_rows[(a, n, "sharp")]["exchange"]["ggf"]["edge_block_lower_bound"] for n in n_seq]
        j_vals = [n + 1.0 for n in n_seq]  # J_g = N + 1
        # Effective J exponent between N=24 (J=25) and N=32 (J=33)
        gf_j_exp = math.log(gf_vals[-1] / gf_vals[-2]) / math.log(33.0 / 25.0)
        ggf_j_exp = math.log(ggf_vals[-1] / ggf_vals[-2]) / math.log(33.0 / 25.0)
        # Effective exponential coefficient C in log(defect) ~ C * |h| * J_g^2 between N=24 and N=32
        h_abs = math.pi / (a / 4.0 + 2.0)
        d_hj2 = h_abs * (33.0 ** 2 - 25.0 ** 2)
        gf_exp_C = math.log(gf_vals[-1] / gf_vals[-2]) / d_hj2
        ggf_exp_C = math.log(ggf_vals[-1] / ggf_vals[-2]) / d_hj2
        depth_scaling_sharp[f"A_{a}"] = {
            "depths": n_seq,
            "J_g": j_vals,
            "gf_edge": gf_vals,
            "ggf_edge": ggf_vals,
            "gf_ratio_32_over_24": gf_vals[-1] / gf_vals[-2],
            "ggf_ratio_32_over_24": ggf_vals[-1] / ggf_vals[-2],
            "quartic_J_ratio_32_over_24": (33.0 / 25.0) ** 4,
            "gf_effective_J_exponent_24_to_32": gf_j_exp,
            "ggf_effective_J_exponent_24_to_32": ggf_j_exp,
            "gf_effective_exp_C_24_to_32": gf_exp_C,
            "ggf_effective_exp_C_24_to_32": ggf_exp_C,
        }

    # Conditioning diagnostic at coarse area A=1024 for N=16, 24, 32 (proves 1e-15 noise amplification)
    cond_diag = {}
    rng = np.random.default_rng(42)
    for n_chk in (16, 24, 32):
        sh_g = IndependentShell("g", n_chk, 1024, "sharp")
        sh_f = IndependentShell("f", n_chk, 1024, "sharp")
        pr = IndependentPairExchange(sh_g, sh_f)
        peak_val, peak_n, peak_w = 0.0, 0, 0
        for order_n in range(1, pr.ra.max_order + 1):
            c_n = abs(pr.ra.coeffs[order_n])
            for (w_k, k_ord), ml in pr.ra.pow_l.items():
                if k_ord != order_n or (5 - w_k, order_n) not in pr.ra.pow_r:
                    continue
                val = c_n * svd_norm(ml) * svd_norm(pr.ra.pow_r[(5 - w_k, order_n)])
                if val > peak_val:
                    peak_val, peak_n, peak_w = val, order_n, w_k
        tms = pr.weights_for_total(5)
        st = {
            tm: np.zeros((len(sh_g.j_grids[tm]), len(sh_f.j_grids[5 - tm])), np.complex128)
            for tm in tms
        }
        st[4] = np.outer(sh_g.kz_vecs[4][0, :].conj(), sh_f.kz_vecs[1][0, :].conj())
        noise = rng.normal(size=st[4].shape) + 1j * rng.normal(size=st[4].shape)
        noise = noise / np.linalg.norm(noise) * 1e-15
        st_pert = dict(st)
        st_pert[4] = st[4] + noise

        def _eval_g(s_dict):
            u = pr.rb.apply_block(5, s_dict, inverse=True)
            y = pr.ra.apply_block(5, u)
            v = pr.ra.apply_block(5, y, adjoint=True)
            gr = pr.rb.apply_block(5, v, inverse=True, adjoint=True)
            err = float(math.sqrt(sum(float(np.linalg.norm(gr[k] - s_dict[k]) ** 2) for k in tms)))
            return err, gr

        e_raw, gr_raw = _eval_g(st)
        e_pert, gr_pert = _eval_g(st_pert)
        delta_gr = float(math.sqrt(sum(float(np.linalg.norm(gr_pert[k] - gr_raw[k]) ** 2) for k in tms)))
        cond_diag[f"N{n_chk}_A1024_sharp_gf"] = {
            "peak_series_term_norm": peak_val,
            "peak_order_n": peak_n,
            "peak_weight_2m": peak_w,
            "local_raw_fixed_gram": e_raw,
            "perturbed_1e15_fixed_gram": e_pert,
            "delta_gram_norm_from_1e15_noise": delta_gr,
            "noise_amplification_factor": delta_gr / 1e-15,
            "spark_fixed_gram": ind_rows[(1024, n_chk, "sharp")]["exchange"]["gf"]["fixed_gram_column"],
            "target_fixed_gram": (
                tsw_rows[(1024, n_chk, "sharp")]["exchange"]["gf"]["fixed_gram_column"]
                if (1024, n_chk, "sharp") in tsw_rows
                else None
            ),
        }

    # Independent metrics for PR #112 counterfactual F1
    classical_edge_id = max(
        v["algebra"]["edge_identity_residual"]
        for d in BASE_DEPTHS
        for v in spark["classical"][str(d)].values()
    )
    ind_f1_metrics = {
        "classical_edge_identity": classical_edge_id,
        "terminal_commutator": max(
            t_term["algebra"][sp][k]["fixed_input"]
            for sp in ("g", "f")
            for k in ("cross", "boost")
        ),
        "terminal_exchange": max(
            t_term["exchange"][w]["fixed_gram_column"] for w in ("gg", "gf", "ff")
        ),
        "finite_counterexample": spark["classical"]["4"]["g"]["algebra"]["cross_top_diagonal"],
    }

    summary = {
        "spark_custody": {
            "run_id": "8a4ea243-abca-4d40-b974-99d45ceee6e6",
            "experiment_id": "4e920ea6-1417-41fb-8a70-d47b4e4fa398",
            "slim_snapshot_commit": "c3ad738a203b1ea3f4b4ec7ad4b4030d3afebf9c",
            "slim_snapshot_parent": "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
            "slim_snapshot_gzip_bytes": 27102,
            "execution": spark["execution"],
            "receipt": receipt,
        },
        "base_grid_100_cell_comparison": {
            "cells_compared": 100,
            "max_algebra_abs_diff": max_alg_abs,
            "max_algebra_rel_diff_above_1e11": max_alg_rel_above_1e11,
            "max_spectral_band_abs_diff": max_band_abs,
            "max_spectral_band_rel_diff": max_band_rel,
            "spectral_rank_mismatches": rank_mismatches,
            "max_exchange_edge_rel_diff": max_exch_edge_rel,
            "max_exchange_fixed_abs_diff": max_exch_fixed_abs,
            "max_exchange_fixed_rel_diff_above_1e11": max_exch_fixed_rel_above_1e11,
            "max_exchange_full_n8_rel_diff": max_exch_full_rel,
            "max_upper_log1p_abs_diff": max_upper_log1p_abs,
            "landmarks_n24": landmarks_n24,
        },
        "stress_test_n32": {
            "profiles": n32_profiles,
            "depth_scaling_sharp": depth_scaling_sharp,
            "n24_vs_n32_fixed_seed_A1024_sharp": {
                "N24_gf_fixed_gram": ind_rows[(1024, 24, "sharp")]["exchange"]["gf"]["fixed_gram_column"],
                "N32_gf_fixed_gram": ind_rows[(1024, 32, "sharp")]["exchange"]["gf"]["fixed_gram_column"],
                "blowup_factor": (
                    ind_rows[(1024, 32, "sharp")]["exchange"]["gf"]["fixed_gram_column"]
                    / ind_rows[(1024, 24, "sharp")]["exchange"]["gf"]["fixed_gram_column"]
                ),
            },
            "coarse_area_conditioning_diagnostic": cond_diag,
        },
        "independent_f1_metrics": ind_f1_metrics,
    }
    return summary


if __name__ == "__main__":
    out = analyze_probe2()
    write_clean_json(HERE / "results/probe2_analysis.json", out)
    c = out["base_grid_100_cell_comparison"]
    s32 = out["stress_test_n32"]
    print(
        f"Probe 2 analysis complete | 100-cell max_alg_rel={c['max_algebra_rel_diff_above_1e11']:.2e} "
        f"max_band_rel={c['max_spectral_band_rel_diff']:.2e} rank_mm={c['spectral_rank_mismatches']} "
        f"max_edge_rel={c['max_exchange_edge_rel_diff']:.2e} max_n8_rel={c['max_exchange_full_n8_rel_diff']:.2e}"
    )
    print("N=24 landmarks:")
    for k, v in c["landmarks_n24"].items():
        print(f"  {k}: ind={v['independent']} vs target={v['target']}")
    sh = s32["profiles"]["sharp"]
    print(
        f"N=32 sharp slopes: boost_last4={sh['slopes']['boost_interior_last4']['slope']:.5f} "
        f"gf_last4={sh['slopes']['gf_edge_last4']['slope']:.5f} "
        f"ggf_last4={sh['slopes']['ggf_edge_last4']['slope']:.5f} "
        f"gf(2^18->2^23)={sh['slopes']['gf_edge_secant_2p18_to_2p23']:.5f} "
        f"ggf(2^18->2^23)={sh['slopes']['ggf_edge_secant_2p18_to_2p23']:.5f}"
    )
    print(
        f"N=32 fixed-seed blowup at A=1024: N24={s32['n24_vs_n32_fixed_seed_A1024_sharp']['N24_gf_fixed_gram']:.3e} "
        f"-> N32={s32['n24_vs_n32_fixed_seed_A1024_sharp']['N32_gf_fixed_gram']:.3e} "
        f"(factor {s32['n24_vs_n32_fixed_seed_A1024_sharp']['blowup_factor']:.2e}x)"
    )
    for ak, dv in s32["depth_scaling_sharp"].items():
        print(
            f"  {ak}: gf_ratio(32/24)={dv['gf_ratio_32_over_24']:.3f} (J^4={dv['quartic_J_ratio_32_over_24']:.3f}, "
            f"J_exp={dv['gf_effective_J_exponent_24_to_32']:.2f}, expC={dv['gf_effective_exp_C_24_to_32']:.3f}) | "
            f"ggf_ratio={dv['ggf_ratio_32_over_24']:.3f} (J_exp={dv['ggf_effective_J_exponent_24_to_32']:.2f})"
        )
