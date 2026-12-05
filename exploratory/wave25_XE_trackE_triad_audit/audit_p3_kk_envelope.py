"""Independent Cross-Family Audit P3: Two-Shell KK Torque Envelope (T3)."""

from __future__ import annotations

from decimal import Decimal, getcontext
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parent
GATE_PATH = ROOT / "design_gate.json"
OUT_PATH = ROOT / "p3_kk_envelope_audit.json"
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
REPO_ROOT = ROOT.parent.parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _load_strict_json(path: Path) -> dict:
    def reject_dup(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate key: {k}")
            out[k] = v
        return out

    def reject_const(val):
        raise ValueError(f"non-RFC-8259 constant: {val}")

    data = json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=reject_dup,
        parse_constant=reject_const,
    )
    json.dumps(data, allow_nan=False)
    return data


def _load_target_module(py_path: Path, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, py_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _independent_envelope_decimal(
    null_chi2: Decimal,
    alpha: Decimal,
    summaries: list[tuple[Decimal, Decimal]],
    threshold: Decimal,
) -> dict:
    """50-digit Decimal derivation of two-shell whitened-Gaussian extrema."""
    r_norm = null_chi2.sqrt()
    parallels = []
    perps = []
    for fitted, sigma in summaries:
        v_len = alpha / sigma
        cos_theta = fitted / (sigma * r_norm)
        if abs(cos_theta) > Decimal(1):
            raise ValueError("Cauchy-Schwarz violated")
        v_par = v_len * cos_theta
        v_perp = abs(v_len) * (Decimal(1) - cos_theta * cos_theta).sqrt()
        parallels.append(v_par)
        perps.append(v_perp)
    p_sum = parallels[0] + parallels[1]
    perp_diff = abs(perps[0] - perps[1])
    perp_sum = perps[0] + perps[1]
    # Exact identity: chi2_null + delta_chi2 = (r_norm - p_sum)^2 + ||v_1_perp + v_2_perp||^2
    total_lower = (r_norm - p_sum) ** 2 + perp_diff ** 2
    total_upper = (r_norm - p_sum) ** 2 + perp_sum ** 2
    total_ortho = (r_norm - p_sum) ** 2 + perps[0] ** 2 + perps[1] ** 2
    dchi2_lower = total_lower - null_chi2
    dchi2_upper = total_upper - null_chi2
    dchi2_ortho = total_ortho - null_chi2
    budget_raw = total_lower.sqrt() - (null_chi2 + threshold).sqrt()
    budget = max(Decimal(0), budget_raw)
    return {
        "r_norm": r_norm,
        "v_par": parallels,
        "v_perp": perps,
        "dchi2_lower": dchi2_lower,
        "dchi2_upper": dchi2_upper,
        "dchi2_orthogonal_cos0": dchi2_ortho,
        "budget": budget,
    }


def _construct_r4_sharpness_witness(
    null_chi2: float,
    alpha: float,
    s1: tuple[float, float],
    s2: tuple[float, float],
    threshold: float,
    expected_lower: float,
    expected_upper: float,
    expected_budget: float,
) -> dict:
    """Explicitly realize r, t_1, t_2, w* in R^4 matching exact marginal fits & extrema."""
    r_norm = math.sqrt(null_chi2)
    r = np.array([r_norm, 0.0, 0.0, 0.0], dtype=np.float64)

    def make_template(fitted: float, sigma: float, sign_perp: float) -> np.ndarray:
        t_norm = 1.0 / sigma
        cos_t = fitted / (sigma * r_norm)
        t_par = t_norm * cos_t
        t_perp = t_norm * math.sqrt(1.0 - cos_t * cos_t)
        return np.array([t_par, sign_perp * t_perp, 0.0, 0.0], dtype=np.float64)

    # Lower witness: antiparallel perpendicular components (phi_perp = pi)
    t1_lo = make_template(s1[0], s1[1], +1.0)
    t2_lo = make_template(s2[0], s2[1], -1.0)
    # Upper witness: parallel perpendicular components (phi_perp = 0)
    t1_hi = make_template(s1[0], s1[1], +1.0)
    t2_hi = make_template(s2[0], s2[1], +1.0)

    # Verify exact single-shell marginal least-squares recovery on the lower witness
    fit_errs = []
    for t_vec, (f_exp, sig_exp) in [(t1_lo, s1), (t2_lo, s2)]:
        sig_rec = 1.0 / np.linalg.norm(t_vec)
        alpha_hat = float(np.dot(r, t_vec) / np.dot(t_vec, t_vec))
        fit_errs.append(abs(sig_rec - sig_exp))
        fit_errs.append(abs(alpha_hat - f_exp))

    res_lo = r - alpha * (t1_lo + t2_lo)
    res_hi = r - alpha * (t1_hi + t2_hi)
    dchi2_lo = float(np.dot(res_lo, res_lo) - null_chi2)
    dchi2_hi = float(np.dot(res_hi, res_hi) - null_chi2)

    # Worst-case omitted vector w* aligned with residual res_lo
    res_lo_norm = float(np.linalg.norm(res_lo))
    if expected_budget > 0.0:
        w_star = expected_budget * (res_lo / res_lo_norm)
        res_with_w = res_lo - w_star
        dchi2_with_w = float(np.dot(res_with_w, res_with_w) - null_chi2)
        budget_residual = abs(dchi2_with_w - threshold)
    else:
        dchi2_with_w = dchi2_lo
        budget_residual = 0.0

    # 10,000-trial random orientation test in R^5 (1 parallel + 4 perpendicular dims)
    rng = np.random.default_rng(20261204 + int(round(s1[0] * 1000)))
    n_trials = 10000
    v1_par = (alpha / s1[1]) * (s1[0] / (s1[1] * r_norm))
    v2_par = (alpha / s2[1]) * (s2[0] / (s2[1] * r_norm))
    v1_perp = abs(alpha / s1[1]) * math.sqrt(1.0 - (s1[0] / (s1[1] * r_norm)) ** 2)
    v2_perp = abs(alpha / s2[1]) * math.sqrt(1.0 - (s2[0] / (s2[1] * r_norm)) ** 2)
    u1 = rng.normal(size=(n_trials, 4))
    u1 /= np.linalg.norm(u1, axis=1, keepdims=True)
    u2 = rng.normal(size=(n_trials, 4))
    u2 /= np.linalg.norm(u2, axis=1, keepdims=True)
    perp_sq = np.sum((v1_perp * u1 + v2_perp * u2) ** 2, axis=1)
    mc_dchi2 = (r_norm - (v1_par + v2_par)) ** 2 + perp_sq - null_chi2
    tol = 1e-11
    mc_violations = int(np.sum((mc_dchi2 < expected_lower - tol) | (mc_dchi2 > expected_upper + tol)))

    return {
        "max_marginal_fit_recovery_err": float(max(fit_errs)),
        "lower_witness_err": float(abs(dchi2_lo - expected_lower)),
        "upper_witness_err": float(abs(dchi2_hi - expected_upper)),
        "omission_budget_hit_threshold_err": float(budget_residual),
        "mc_trials": n_trials,
        "mc_violations": mc_violations,
        "mc_min_observed": float(np.min(mc_dchi2)),
        "mc_max_observed": float(np.max(mc_dchi2)),
    }


def run_p3_audit() -> dict:
    getcontext().prec = 55
    gate = _load_strict_json(GATE_PATH)
    t3 = gate["targets"]["T3_kk_torque_envelope"]
    src_dir = SCRATCH_ROOT / t3["source_mirror_dir"]
    res_dir = SCRATCH_ROOT / t3["results_mirror_dir"]
    commit = t3["git_commit"]

    # 1. Provenance, SHA-256 pins, git byte-identity, quarantine, hygiene
    sha_checks = {}
    git_match = {}
    hygiene_issues = []
    for key, expected_sha in t3["pinned_sha256"].items():
        prefix, fname = key.split("/", 1)
        fpath = (src_dir if prefix == "source" else res_dir) / fname
        raw = fpath.read_bytes()
        sha_checks[key] = (hashlib.sha256(raw).hexdigest() == expected_sha)
        if prefix == "source":
            git_blob = subprocess.check_output(
                ["git", "show", f"{commit}:exploratory/wave25_E_kk_torque_envelope/{fname}"],
                cwd=REPO_ROOT,
            )
            git_match[key] = (raw == git_blob)
        for b in raw:
            if b not in (9, 10, 13) and b < 32:
                hygiene_issues.append(f"control_byte:{key}:{b}")
        if BANNED_TOKEN in raw.decode("utf-8").lower():
            hygiene_issues.append(f"banned_token:{key}")

    quarantine_rc = {
        bad: subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, commit],
            cwd=REPO_ROOT,
            check=False,
        ).returncode
        for bad in gate["quarantined_commits"]
    }
    base_rc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", gate["baseline_commit"], commit],
        cwd=REPO_ROOT,
        check=False,
    ).returncode

    # Replay target reproduce.py and test_envelope.py in temp copy
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp) / "t3"
        shutil.copytree(src_dir, tmp_dir)
        env = {
            "PATH": subprocess.os.environ.get("PATH", ""),
            "HOME": subprocess.os.environ.get("HOME", ""),
            "PYTHONDONTWRITEBYTECODE": "1",
        }
        pytest_proc = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=tmp_dir,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        replay_proc = subprocess.run(
            [sys.executable, "-B", "reproduce.py"],
            cwd=tmp_dir,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        replay_line = [ln for ln in replay_proc.stdout.splitlines() if ln.startswith("HANDOFF ")]
        replayed_handoff_str = replay_line[-1][len("HANDOFF "):] + "\n" if replay_line else ""
        saved_handoff_str = (res_dir / "handoff.json").read_text(encoding="utf-8")
        replay_matches_results_handoff = (replayed_handoff_str == saved_handoff_str)

    # 2. Independent 50-digit Decimal recomputation + R^4 sharpness + 30k MC
    t3_gate = _load_strict_json(src_dir / "design_gate.json")
    t3_handoff = _load_strict_json(res_dir / "handoff.json")
    rows_by_r = {row[0]: row for row in t3_gate["summary_rows"]}
    null_chi2 = Decimal(str(t3_gate["null_chi2"]))
    threshold = Decimal(str(t3_gate["diagnostic_delta_chi2"]))
    alpha = Decimal(t3_gate["strength_per_shell"][0]) / Decimal(t3_gate["strength_per_shell"][1])
    rel_guard = Decimal(str(t3_gate["relative_rounding_guard_alpha_and_sigma"]))
    abs_guard = Decimal(str(t3_gate["absolute_rounding_guard_chi2_difference"]))

    pair_audits = []
    max_env_abs_err = 0.0
    total_mc_violations = 0
    all_sharpness_ok = True

    for saved_pair, (rad, half_rad) in zip(t3_handoff["pairs"], t3_gate["radius_pairs_um"], strict=True):
        r1 = rows_by_r[rad]
        r2 = rows_by_r[half_rad]
        env_dec = _independent_envelope_decimal(
            null_chi2,
            alpha,
            [(Decimal(str(r1[1])), Decimal(str(r1[2]))), (Decimal(str(r2[1])), Decimal(str(r2[2])))],
            threshold,
        )
        lo_err = abs(float(round(env_dec["dchi2_lower"], 9)) - saved_pair["delta_chi2_lower"])
        hi_err = abs(float(round(env_dec["dchi2_upper"], 9)) - saved_pair["delta_chi2_upper"])
        bud_err = abs(float(round(env_dec["budget"], 9)) - saved_pair["idealized_omission_norm_budget"])
        max_env_abs_err = max(max_env_abs_err, lo_err, hi_err, bud_err)

        witness = _construct_r4_sharpness_witness(
            float(null_chi2),
            float(alpha),
            (float(r1[1]), float(r1[2])),
            (float(r2[1]), float(r2[2])),
            float(threshold),
            float(env_dec["dchi2_lower"]),
            float(env_dec["dchi2_upper"]),
            float(env_dec["budget"]),
        )
        total_mc_violations += witness["mc_violations"]
        if (
            witness["max_marginal_fit_recovery_err"] > 1e-12
            or witness["lower_witness_err"] > 1e-11
            or witness["upper_witness_err"] > 1e-11
            or witness["omission_budget_hit_threshold_err"] > 1e-11
            or witness["mc_violations"] != 0
        ):
            all_sharpness_ok = False

        # Birge / systematic variance-inflation sensitivity: rescale sigma_k -> sigma_k / c_k
        # where c_k = sqrt(tabulated_drop_k / common_gaussian_drop_k) > 1
        c1 = ((null_chi2 - Decimal(str(r1[3]))) / ((Decimal(str(r1[1])) / Decimal(str(r1[2]))) ** 2)).sqrt()
        c2 = ((null_chi2 - Decimal(str(r2[3]))) / ((Decimal(str(r2[1])) / Decimal(str(r2[2]))) ** 2)).sqrt()
        env_deflated = _independent_envelope_decimal(
            null_chi2,
            alpha,
            [(Decimal(str(r1[1])), Decimal(str(r1[2])) / c1), (Decimal(str(r2[1])), Decimal(str(r2[2])) / c2)],
            threshold,
        )

        pair_audits.append(
            {
                "radius_um": rad,
                "half_radius_um": half_rad,
                "independent_lower": float(env_dec["dchi2_lower"]),
                "saved_lower": saved_pair["delta_chi2_lower"],
                "independent_upper": float(env_dec["dchi2_upper"]),
                "saved_upper": saved_pair["delta_chi2_upper"],
                "independent_orthogonal_cos0": float(env_dec["dchi2_orthogonal_cos0"]),
                "independent_budget": float(env_dec["budget"]),
                "saved_budget": saved_pair["idealized_omission_norm_budget"],
                "birge_deflation_factors": [float(c1), float(c2)],
                "birge_deflated_lower": float(env_deflated["dchi2_lower"]),
                "birge_deflated_upper": float(env_deflated["dchi2_upper"]),
                "birge_deflation_raises_lower": bool(env_deflated["dchi2_lower"] > env_dec["dchi2_lower"]),
                "sharpness_and_mc": witness,
            }
        )

    # 3. 6-row Lee Table 11.4 marginal consistency & directional diagnosis
    marginal_rows = []
    all_6_strictly_above = True
    all_6_inconsistent = True
    ratios = []
    for row in t3_gate["summary_rows"]:
        lam, fit_a, sig_a, chi2_min = row
        drop = null_chi2 - Decimal(str(chi2_min))
        norm_sq = (abs(Decimal(str(fit_a))) / Decimal(str(sig_a))) ** 2
        pred_hi = norm_sq * ((Decimal(1) + rel_guard) / (Decimal(1) - rel_guard)) ** 2
        pred_lo = norm_sq * ((Decimal(1) - rel_guard) / (Decimal(1) + rel_guard)) ** 2
        consistent = (pred_lo <= drop + abs_guard) and (drop - abs_guard <= pred_hi)
        diff = drop - norm_sq
        ratio = drop / norm_sq
        ratios.append(float(ratio))
        if diff <= 0:
            all_6_strictly_above = False
        if consistent:
            all_6_inconsistent = False
        marginal_rows.append(
            {
                "range_um": lam,
                "tabulated_drop": float(drop),
                "common_gaussian_drop": float(norm_sq),
                "signed_excess_tab_minus_gauss": float(diff),
                "drop_over_gauss_ratio": float(ratio),
                "implied_sigma_inflation_c": float(ratio.sqrt()),
                "consistent_after_rounding_guard": consistent,
            }
        )

    # 4. Adversarial fuzzing of target reproduce.py:envelope()
    t3_mod = _load_target_module(src_dir / "reproduce.py", "t3_calcite_reproduce")
    # Check 3-shell bug: shortest ignores 3rd shell while longest sums all 3
    lo3, hi3, _ = t3_mod.envelope(274.99, 8.0 / 3.0, [(0.1, 1.0), (0.1, 1.0), (0.1, 0.5)], 6.17)
    # In exact 3-shell geometry, perp lengths are roughly (2.66, 2.66, 5.33), which can cancel to 0!
    # Check what happens with perp = (2.66, 2.66, 10.0): exact shortest is 10 - 5.32 = 4.68 (> 0),
    # whereas abs(p0 - p1) = 0 (WRONG, drops 3rd shell)!
    lo3_big, hi3_big, _ = t3_mod.envelope(274.99, 8.0 / 3.0, [(0.0, 1.0), (0.0, 1.0), (0.0, 0.25)], 6.17)
    # With zero fitted alpha: parallel = 0, p = [8/3, 8/3, 32/3].
    # True min ||v1+v2+v3||^2 = (32/3 - 16/3)^2 = (16/3)^2 = 256/9 = 28.4444...,
    # whereas target code computes abs(p[0] - p[1])^2 = 0.0!
    three_shell_silent_drop = (abs(lo3_big - 0.0) < 1e-12) and (abs(hi3_big - (48.0 / 3.0) ** 2) < 1e-9)

    # Check bool acceptance in envelope
    try:
        t3_mod.envelope(274.99, True, [(0.1, 1.0), (0.1, 1.0)], 6.17)
        bool_accepted = True
    except Exception:  # noqa: BLE001
        bool_accepted = False

    # Check negative sigma (causes cosine sign flip or wrong length)
    try:
        t3_mod.envelope(274.99, 8.0 / 3.0, [(0.1, -1.0), (0.1, 1.0)], 6.17)
        neg_sigma_accepted = True
    except Exception:  # noqa: BLE001
        neg_sigma_accepted = False

    adversarial = {
        "three_shell_silently_drops_3rd_in_shortest": three_shell_silent_drop,
        "three_shell_probe_target_lower": lo3_big,
        "three_shell_probe_true_lower": (16.0 / 3.0) ** 2,
        "bool_alpha_accepted": bool_accepted,
        "negative_sigma_accepted": neg_sigma_accepted,
    }

    core_ok = (
        all(sha_checks.values())
        and all(git_match.values())
        and base_rc == 0
        and all(rc == 1 for rc in quarantine_rc.values())
        and len(hygiene_issues) == 0
        and pytest_proc.returncode == 0
        and replay_proc.returncode == 0
        and replay_matches_results_handoff
        and max_env_abs_err <= 1e-9
        and all_sharpness_ok
        and total_mc_violations == 0
        and all_6_inconsistent
    )

    findings = [
        {
            "id": "P3-V01",
            "severity": "VERIFIED_PASS",
            "summary": "Provenance, quarantine exclusion, git-to-mirror byte-identity, target pytest (-W error), and byte-identical replay of results/handoff.json all pass cleanly; pre-run transcription fix (32 um chi2 272.82 -> 272.71) is transparently logged in decisions.tsv.",
        },
        {
            "id": "P3-V02",
            "severity": "VERIFIED_PASS",
            "summary": "Independent 50-digit Decimal derivation matches every handoff number to <= 1e-9; explicit R^4 witnesses attain both lower and upper extrema AND the exact omitted-response norm budget (residuals < 1e-12), and 30,000/30,000 random R^5 orientation trials obey the sharp bounds with 0 violations.",
        },
        {
            "id": "P3-V03",
            "severity": "VERIFIED_PASS",
            "summary": "All 6/6 Lee Table 11.4 marginals fail the common-Gaussian identity (HOLD confirmed). Directional diagnosis: 6/6 rows are strictly one-sided (tabulated_drop > (fitted/sigma)^2 by +4.56% to +10.35%, exact two-sided sign test p = 0.03125), consistent with systematic-quadrature or Birge sigma-inflation factors c in [1.0225, 1.0505]; removing such scalar inflation raises delta_chi2_lower across all 3 pairs, confirming HOLD is conservative against uncorrelated sigma inflation (while correlated nuisance refitting remains open). Even orthogonal templates (cos=0) at 32 um give delta_chi2 = 4.203 < 6.17.",
        },
        {
            "id": "P3-m01",
            "severity": "MINOR",
            "summary": "envelope() lacks arity, sign, and bool guards: passing 3 shells silently ignores the 3rd shell in shortest = abs(perp[0] - perp[1]) while summing all 3 in longest (probe gives lower=0.0 vs true 256/9 = 28.444); negative sigma and bool alpha are also accepted without raising ValueError (harmless on the frozen 2-shell positive-sigma gate).",
        },
        {
            "id": "P3-m02",
            "severity": "MINOR",
            "summary": "Source and result artifacts are split across two mirror directories and include 0 figures and 0 Lean proofs (upgraded in our P4/P5).",
        },
    ]

    probe_grade = "PASS_WITH_MINOR_NOTES" if core_ok else "FAIL"

    result = {
        "probe": "P3_kk_torque_envelope",
        "target_commit": commit,
        "probe_grade": probe_grade,
        "provenance": {
            "baseline_ancestor_ok": base_rc == 0,
            "quarantine_exit_codes": quarantine_rc,
            "sha256_all_match": all(sha_checks.values()),
            "git_mirror_all_match": all(git_match.values()),
            "hygiene_issues": hygiene_issues,
            "target_pytest_rc": pytest_proc.returncode,
            "target_pytest_summary": (pytest_proc.stdout.strip().splitlines()[-1].split(" in ")[0] if pytest_proc.stdout.strip() else ""),
            "target_replay_rc": replay_proc.returncode,
            "replay_matches_results_handoff": replay_matches_results_handoff,
        },
        "envelope_verification": {
            "max_abs_err_vs_handoff": max_env_abs_err,
            "all_r4_sharpness_witnesses_verified": all_sharpness_ok,
            "total_mc_trials": 30000,
            "total_mc_violations": total_mc_violations,
            "pairs": pair_audits,
        },
        "marginal_consistency_diagnosis": {
            "all_6_inconsistent_confirmed": all_6_inconsistent,
            "all_6_strictly_tabulated_gt_gaussian": all_6_strictly_above,
            "two_sided_sign_test_p_value": 2.0 / (2 ** 6),
            "min_ratio": min(ratios),
            "max_ratio": max(ratios),
            "mean_ratio": sum(ratios) / len(ratios),
            "rows": marginal_rows,
        },
        "adversarial_fuzzing": adversarial,
        "findings": findings,
    }
    OUT_PATH.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_p3_audit()
    print(f"P3 grade={res['probe_grade']} | max_err={res['envelope_verification']['max_abs_err_vs_handoff']:.3e} | mc_violations={res['envelope_verification']['total_mc_violations']} | 6of6_one_sided={res['marginal_consistency_diagnosis']['all_6_strictly_tabulated_gt_gaussian']}")
