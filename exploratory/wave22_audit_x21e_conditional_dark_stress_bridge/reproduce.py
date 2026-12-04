"""Recompute X21E's numerical checks from Track 21E's archived files and cache."""
import argparse
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path

from verify_archive import CACHE, FREEZE, HERE, RESULT, SCRATCH, THREADS, TRACK, git, verify_ancestry

os.environ.update(THREADS)

import numpy as np
from scipy.stats import beta


TRUTHS = ("T_Union3", "T_DES", "T_PantheonPlus")
SN = ("DES-SN5YR", "Pantheon+", "Union3")
ALL = tuple(f"C{i}|{sn}" for i in range(1, 7) for sn in SN)
DECISION = ALL[3:]
ALPHA = Fraction(27, 10_000 * 8 * 3 * 5)
SIZE_FIELDS = ("Q", "Q_Lambda", "both")
CALIBRATION_17F_SHA_PREFIX = "b6683195"


def strict_json(raw):
    def reject(token):
        raise ValueError(f"Invalid JSON constant {token}")
    return json.loads(raw, parse_constant=reject)


def git_file(repo, name, commit=RESULT, folder=TRACK):
    return git(repo, "show", f"{commit}:{folder}/{name}", check=True, capture_output=True).stdout


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def interval(k, n):
    return [float(beta.ppf(0.025, k, n - k + 1)) if k else 0.0,
            float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0]


def rank_at_alpha(n, alpha=ALPHA):
    return int(alpha * (n + 1))


def thresholds_from_cache(cache, cells):
    thresholds = {}
    for key in ALL:
        with np.load(cache / "cells" / f"cal_{key.replace('|', '_')}.npz", allow_pickle=False) as cal:
            n = int(cal["n"])
            assert n == cells[key]["calibration"]["n"] == 1_000_000
            index = rank_at_alpha(n) - 1
            scores = tuple(float(cal[name][index]) for name in ("top_q", "top_ql"))
        calibrated = cells[key]["calibration"]
        assert scores == tuple(calibrated[stat]["K8"]["q_crit"] for stat in SIZE_FIELDS[:2])
        thresholds[key] = scores
    return thresholds


def compare_joint(cache, mode, truth, thresholds, cells, joint, cache_record):
    path = cache / "joint" / f"{mode}_{truth}.npz"
    assert digest(path) == cache_record[f"{mode}|{truth}"]["sha256"]
    row = joint[mode][truth]["K8"]
    with np.load(path, allow_pickle=False) as draws:
        qs, qls = [], []
        band = [[[], []], [[], []]]
        for key in DECISION:
            label = key.replace("|", "_")
            q = draws[f"q_{label}"].astype(float)
            ql = draws[f"ql_{label}"].astype(float)
            assert q.shape == ql.shape == (joint["settings"][f"N_{mode}"],)
            assert np.isfinite(q).all() and np.isfinite(ql).all()
            qs.append(q > thresholds[key][0])
            qls.append(ql > thresholds[key][1])
            for idx in range(2):
                c = cells[key]["calibration"]
                band[idx][0].append(q > c["Q"]["K8"]["q_crit_95"][idx])
                band[idx][1].append(ql > c["Q_Lambda"]["K8"]["q_crit_95"][idx])
    any_q, any_l = np.any(qs, axis=0), np.any(qls, axis=0)
    n = len(any_q)
    killed = any_q & any_l
    n_kill = int(killed.sum())
    counts = {"Q": int(any_q.sum()), "Q_Lambda": int(any_l.sum()),
              "KILL_BRIDGE": n_kill, "KILL_LAMBDA_ONLY": int((any_l & ~any_q).sum())}
    assert all(abs(k - row["program"][stat]["k"]) <= 1 for stat, k in counts.items())
    c4 = [q for key, q in zip(DECISION, qs) if key.startswith("C4|")]
    others = [q for key, q in zip(DECISION, qs) if not key.startswith("C4|")]
    return {
        "draws": n, "counts": counts, "kill_rate": n_kill / n, "kill_cp95": interval(n_kill, n),
        "lambda_rejection_rate": counts["Q_Lambda"] / n,
        "lambda_only_rate": counts["KILL_LAMBDA_ONLY"] / n,
        "critical_band_kill_rates": [
            float((np.any(q, axis=0) & np.any(ql, axis=0)).mean()) for q, ql in reversed(band)
        ],
        "kill_without_C4_Q_witness": int((killed & ~np.any(c4, axis=0)).sum()),
        "kill_with_non_C4_Q_witness": int((killed & np.any(others, axis=0)).sum()),
        "q_by_cell": {key: int(mask.sum()) for key, mask in zip(DECISION, qs)},
    }


def all_fresh_bounds(cache, thresholds, cells):
    """Use per-cell marginals with no assumptions about cross-cell dependence."""
    q_rates, l_rates, both_rates = [], [], []
    for key in DECISION:
        q_crit, l_crit = thresholds[key]
        with np.load(cache / "cells" / f"U_{key.replace('|', '_')}_T_Union3.npz",
                     allow_pickle=False) as draws:
            q = draws["q"].astype(float) > q_crit
            l = draws["ql"].astype(float) > l_crit
        n = len(q)
        assert len(l) == n == 50_000
        for k, stat, rates in zip((q.sum(), l.sum(), (q & l).sum()), SIZE_FIELDS,
                                  (q_rates, l_rates, both_rates)):
            assert abs(k - cells[key]["U"]["T_Union3"][stat]["K8"]["k"]) <= 1
            rates.append(int(k) / n)
    q_bounds = [max(q_rates), min(1.0, sum(q_rates))]
    l_bounds = [max(l_rates), min(1.0, sum(l_rates))]
    kill_bounds = [max(max(both_rates), q_bounds[0] + l_bounds[0] - 1),
                   min(q_bounds[1], l_bounds[1])]
    return {"truth": "T_Union3", "Q_bounds": q_bounds, "lambda_bounds": l_bounds,
            "kill_bounds": kill_bounds, "draws_per_cell": 50_000}


def dr2_context(repo, dr2):
    folder = "exploratory/wave17_track17f_calibrated_echo_cosmo"
    published = git_file(repo, "cosmo_calibration_results.json", "7623682c05750d4c246947bbdcd9064ef79a4e57",
                         folder)
    assert hashlib.sha256(published).hexdigest().startswith(CALIBRATION_17F_SHA_PREFIX)
    data = strict_json(published)
    for key, record in dr2.items():
        assert record["Q_emulator_17f"] == data[key]["Q_emulator"]
        assert record["sup_p_20000_17f"] == data[key]["sup_p"]["p"]
    peak_diff = max(abs(r["Q_emulator_17f"] - r["Q_emulator_21e"]) for r in dr2.values())
    p = min(data[key]["sup_p"]["p"] for key in DECISION)
    return {"max_emulator_Q_error": peak_diff, "q_by_sample": {
        sn: dr2[f"C4|{sn}"]["Q_emulator_21e"] for sn in SN
    }, "program_p": min(1, 120 * p)}


def audit(repo, cache):
    verify_ancestry(repo)
    files = ("prereg_21e.json", "Prereg21E.lean")
    for name in files:
        assert git_file(repo, name, FREEZE) == git_file(repo, name)
    names = git(repo, "diff-tree", "--no-commit-id", "--name-only", "-r", FREEZE,
                check=True, capture_output=True, text=True).stdout.splitlines()
    assert sorted(names) == sorted(f"{TRACK}/{name}" for name in files)
    author_brief = SCRATCH / "wave21-briefs-2026-12-03/dispatched/task_21e.md"
    read = lambda name: strict_json(git_file(repo, name))
    prereg = read("prereg_21e.json")
    assert digest(author_brief) == prereg["frozen_brief"]["sha256"]
    stage = read("cells_results.json")
    cells, settings = stage["cells"], stage["settings"]
    plan = prereg["power_plan"]
    assert prereg["axioms"]["B2"]["variant"] == "separately_conserved"
    frozen = prereg["falsifier"]
    assert tuple(frozen["decision_family"]) == ("C2", "C3", "C4", "C5", "C6")
    assert tuple(frozen["sn_samples"]) == SN and "27/10000" in frozen["threshold"]
    assert prereg["program_multiplicity"]["K"] == len(prereg["program_multiplicity"]["counted"]) == 8
    expected_seeds = {"cal": 2026120421, "size": 2026120422, "other": 2026120423, "U": 2026120431,
                      "C": 2026120441, "F": 2026120451, "sens": 2026120461}
    joint = read("joint_results.json")
    assert settings["seeds"] == joint["settings"]["seeds"] == expected_seeds
    assert settings["levels"]["K8"] == float(ALPHA)
    assert settings["f"] == joint["settings"]["f"] == 0.6
    assert settings["N_cal"] == settings["N_size"] == 1_000_000
    assert settings["N_other"] == 100_000 and settings["N_U"] == plan["simulations"]["U_per_cell_per_truth"]
    assert all(joint["settings"][f"N_{mode}"] == plan["simulations"][f"{mode}_per_truth"] for mode in ("C", "F"))
    assert len(cells) == 18 and all(len(row["other_nulls"]) == 8 for row in cells.values())
    budget = read("budget_ledger.json")
    stamp = git(repo, "show", "-s", "--format=%cI", FREEZE,
                check=True, capture_output=True, text=True).stdout.strip()
    freeze = datetime.fromisoformat(stamp)
    cache_files = sorted(cache.glob("*/*.npz")) + [cache / "spline_weights.npz"]
    oldest = min(datetime.fromtimestamp(p.stat().st_mtime, timezone.utc) for p in cache_files)
    assert oldest > freeze
    entries = budget["entries"]
    assert all(datetime.fromisoformat(row["utc"]) > freeze for row in entries)
    thresholds = thresholds_from_cache(cache, cells)
    q_tail = [cells[key]["chibar_crit"]["K8"] - thresholds[key][0] for key in ALL]
    largest_other_tail = max(o["Q_above_corner_0.999_quantile"]["rate"] for row in cells.values()
                             for o in row["other_nulls"].values())
    smallest_corner_tail = min(row["size_corner"]["Q_above_corner_0.999_quantile"]["rate"]
                               for row in cells.values())
    total_size_draws = sum(cells[key]["size_corner"]["n"] for key in DECISION)
    size_counts = {stat: sum(cells[key]["size_corner"][stat]["K8"]["k"] for key in DECISION)
                   for stat in SIZE_FIELDS}
    marginal_sums = {stat: value / 1_000_000 for stat, value in size_counts.items()}
    records = read("power_results.json")["cache_record"]["files"]
    cases = {mode: {truth: compare_joint(cache, mode, truth, thresholds, cells, joint, records)
                    for truth in TRUTHS + ("N_Lambda",)} for mode in ("C", "F")}
    volume = read("sens_results.json")
    volume_rates = {ratio: {t: volume[f"V3_over_V2={ratio}"]["C"][t]["K8"]["program"]["KILL_BRIDGE"]["rate"]
                            for t in TRUTHS + ("N_Lambda",)} for ratio in ("1.4000", "1.6667", "2.0000")}
    return {
        "freeze": {"git_commit_utc": freeze.astimezone(timezone.utc).isoformat(),
                   "declared_utc": prereg["freeze_time_utc"], "oldest_cache_mtime_utc": oldest.isoformat(),
                   "earliest_ledger_utc": min(row["utc"] for row in entries), "cache_files": len(cache_files),
                   "prereg_sha256": hashlib.sha256(git_file(repo, files[0])).hexdigest()},
        "levels": {"program_threshold": 0.0027, "K": 8, "cell_alpha": float(ALPHA),
                   "track_nominal_alpha": 0.0027 / 8, "critical_rank_high_to_low": rank_at_alpha(1_000_000),
                   "nominal_corner_rank_size": rank_at_alpha(1_000_000) / 1_000_001},
        "size": {"draws": total_size_draws, "counts": size_counts,
                 "pooled_rates": {k: v / total_size_draws for k, v in size_counts.items()},
                 "empirical_sum_of_marginal_rates": marginal_sums,
                 "max_decision_q_rate": max(cells[key]["size_corner"]["Q"]["K8"]["rate"] for key in DECISION),
                 "corner_min_0999_tail": smallest_corner_tail, "other_null_max_0999_tail": largest_other_tail,
                 "max_calibration_corner_edge_rate": max(row["calibration"]["edge_fraction"]
                                                        for row in cells.values()),
                 "chi_bar_minus_mc_range": [min(q_tail), max(q_tail)],
                 "other_null_max_k8_count": max(o["Q"]["K8"]["k"] for row in cells.values()
                                                for o in row["other_nulls"].values())},
        "mode_C": cases["C"], "mode_F": cases["F"], "mode_U": all_fresh_bounds(cache, thresholds, cells),
        "archived_volume_sensitivity": volume_rates,
        "dr2": dr2_context(repo, read("dr2_check.json")["cells"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[1])
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--write", type=Path, help="optional output path for reproduced JSON")
    args = parser.parse_args()
    result = json.dumps(audit(args.repo, args.cache), indent=2, allow_nan=False) + "\n"
    if args.write:
        args.write.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
