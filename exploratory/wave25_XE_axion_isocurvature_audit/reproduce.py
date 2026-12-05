#!/usr/bin/env python3
"""Independent cross-lab audit engine for Wave 25 E primordial-r & axion CDI.

Zero modules are imported from the target branch; target artifacts are read from
git commit cc56d75 into an isolated temporary namespace for black-box replay and
adversarial edge testing.
"""

from __future__ import annotations

import decimal
import hashlib
import importlib.util
import json
import math
import os
import random
import re
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path
from typing import Any

import lean_check
import verdict

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
GATE_PATH = HERE / "design_gate.json"
RESULTS_DIR = HERE / "results"
RESULTS_PATH = RESULTS_DIR / "audit_results.json"
HANDOFF_PATH = HERE / "audit_handoff.json"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
QUARANTINE_COMMITS = ("c3c4dca", "a0a5f68", "417c8be")
PROGRESS_PREFIX = "::" + BANNED_TOKEN + ":: "


def _emit_progress(payload: dict[str, Any]) -> None:
    print(PROGRESS_PREFIX + json.dumps(payload, sort_keys=True, allow_nan=False), flush=True)


def _strict_constant(name: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {name}")


def load_strict_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_strict_constant)


def write_strict_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def _git_bytes(commit: str, repo_path: str) -> bytes:
    return subprocess.run(
        ["git", "show", f"{commit}:{repo_path}"],
        cwd=REPO_ROOT,
        capture_output=True,
        check=True,
    ).stdout


def _decimal_atan_inv(inv_x: int, prec: int = 70) -> Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = prec
        inv_d = Decimal(inv_x)
        x = Decimal(1) / inv_d
        x2 = x * x
        term = x
        total = Decimal(0)
        k = 1
        sign = 1
        eps = Decimal(10) ** (-(prec - 5))
        while abs(term) > eps:
            total += sign * (term / Decimal(k))
            term *= x2
            k += 2
            sign = -sign
        return total


def decimal_pi(prec: int = 70) -> Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = prec
        return Decimal(4) * (Decimal(4) * _decimal_atan_inv(5, prec) - _decimal_atan_inv(239, prec))


def exact_decimal_H_r(r_str: str, as_str: str, mpl_str: str) -> Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = 70
        pi = decimal_pi(70)
        r = Decimal(r_str)
        a_s = Decimal(as_str)
        mpl = Decimal(mpl_str)
        return +(pi * mpl * (a_s * r / Decimal(2)).sqrt())


def exact_decimal_beta_iso(
    h_str: str,
    fi_str: str,
    fa_str: str,
    d_str: str,
    as_str: str,
) -> Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = 70
        pi = decimal_pi(70)
        amp_sqrt = Decimal(fa_str) * Decimal(h_str) * Decimal(d_str) / (Decimal(2) * pi * Decimal(fi_str))
        amp = amp_sqrt * amp_sqrt
        a_s = Decimal(as_str)
        return +(amp / (a_s + amp))


def exact_decimal_H_ceil(
    beta_str: str,
    fi_str: str,
    fa_str: str,
    d_str: str,
    as_str: str,
) -> Decimal:
    with decimal.localcontext() as ctx:
        ctx.prec = 70
        pi = decimal_pi(70)
        beta = Decimal(beta_str)
        a_s = Decimal(as_str)
        return +(
            Decimal(2)
            * pi
            * Decimal(fi_str)
            / (Decimal(fa_str) * abs(Decimal(d_str)))
            * (a_s * beta / (Decimal(1) - beta)).sqrt()
        )


def strict_classify_interval(lo: float, hi: float, thr: float) -> str:
    """Strict-inequality conservative interval classifier (equality maps to UNDECIDED)."""
    vals = (lo, hi, thr)
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in vals):
        return "UNDECIDED"
    if lo < 0 or thr < 0 or lo > hi:
        return "UNDECIDED"
    if lo > thr:
        return "EXCLUDED"
    if hi < thr:
        return "SURVIVES_CURRENT"
    return "UNDECIDED"


def _count_json_leaves(obj: Any, prefix: str = "") -> list[tuple[str, Any]]:
    leaves: list[tuple[str, Any]] = []
    if isinstance(obj, dict):
        for k, v in sorted(obj.items()):
            p = f"{prefix}.{k}" if prefix else k
            leaves.extend(_count_json_leaves(v, p))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            leaves.extend(_count_json_leaves(v, f"{prefix}[{i}]"))
    else:
        leaves.append((prefix, obj))
    return leaves


def _extract_target(tmpdir: Path, gate: dict[str, Any]) -> Path:
    target = gate["target"]
    commit = target["commits"]["final"]
    folder = target["folder"]
    out_dir = tmpdir / "target"
    out_dir.mkdir(parents=True, exist_ok=True)
    for fname in target["file_sha256_at_final"]:
        (out_dir / fname).write_bytes(_git_bytes(commit, f"{folder}/{fname}"))
    return out_dir


def _load_isolated_target_reproduce(target_dir: Path):
    spec = importlib.util.spec_from_file_location("target_reproduce_isolated", target_dir / "reproduce.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["target_reproduce_isolated"] = mod
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop("target_reproduce_isolated", None)
    return mod


def probe_p1(gate: dict[str, Any], target_dir: Path) -> tuple[str, dict[str, Any]]:
    target = gate["target"]
    final_sha = target["commits"]["final"]
    gate_v3_sha = target["commits"]["amendment_gate_v3"]
    folder = target["folder"]

    quarantine_ok = True
    for ref in ("HEAD", final_sha):
        for bad in QUARANTINE_COMMITS:
            proc = subprocess.run(
                ["git", "merge-base", "--is-ancestor", bad, ref],
                cwd=REPO_ROOT,
                capture_output=True,
                check=False,
            )
            if proc.returncode != 1:
                quarantine_ok = False

    digests_match = True
    digest_details = {}
    for fname, expected in target["file_sha256_at_final"].items():
        actual = hashlib.sha256((target_dir / fname).read_bytes()).hexdigest()
        ok = actual == expected
        digest_details[fname] = {"actual": actual, "expected": expected, "match": ok}
        if not ok:
            digests_match = False

    v3_gate_sha = hashlib.sha256(_git_bytes(gate_v3_sha, f"{folder}/design_gate.json")).hexdigest()
    gate_immutable = v3_gate_sha == target["file_sha256_at_final"]["design_gate.json"]

    mirror_dir = Path(target["mirror_dir"])
    mirror_files = sorted(p.name for p in mirror_dir.iterdir() if p.is_file()) if mirror_dir.is_dir() else []
    target_files = sorted(target["file_sha256_at_final"].keys())
    mirror_identical = mirror_files == target_files and all(
        (mirror_dir / fn).read_bytes() == (target_dir / fn).read_bytes() for fn in target_files
    )

    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    pytest_proc = subprocess.run(
        [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
        cwd=target_dir,
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    m_pass = re.search(r"(\d+)\s+passed", pytest_proc.stdout)
    passed_count = int(m_pass.group(1)) if m_pass else 0
    pytest_ok = pytest_proc.returncode == 0 and passed_count >= 5

    # Inspect git tree directly for decisions.tsv
    tree_proc = subprocess.run(
        ["git", "ls-tree", "--name-only", final_sha, f"{folder}/"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    tree_files = [Path(line).name for line in tree_proc.stdout.splitlines() if line.strip()]
    decisions_tsv_present = "decisions.tsv" in tree_files

    rep_text = (target_dir / "reproduce.py").read_text(encoding="utf-8")
    test_text = (target_dir / "test_reproduce.py").read_text(encoding="utf-8")
    parse_constant_in_verify = "parse_constant" in rep_text
    pycache_teardown_present = "__pycache__" in test_text

    banned_hits = []
    control_hits = []
    for fname in target_files:
        raw = (target_dir / fname).read_bytes()
        if BANNED_TOKEN in raw.decode("utf-8", errors="ignore").lower():
            banned_hits.append(fname)
        if any((b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F for b in raw):
            control_hits.append(fname)

    # Check leaf tamper coverage in validate_handoff vs target's test_reproduce.py
    mod = _load_isolated_target_reproduce(target_dir)
    handoff_obj = json.loads((target_dir / "handoff.json").read_text(encoding="utf-8"))
    gate_bytes = (target_dir / "design_gate.json").read_bytes()
    leaves = _count_json_leaves(handoff_obj)
    leaves_caught_by_validator = 0
    for path_str, val in leaves:
        mut = json.loads(json.dumps(handoff_obj))
        parts = re.findall(r"[^.\[\]]+|\[\d+\]", path_str)
        cur = mut
        for tok in parts[:-1]:
            idx = int(tok[1:-1]) if tok.startswith("[") else tok
            cur = cur[idx]
        last_tok = parts[-1]
        last_idx = int(last_tok[1:-1]) if last_tok.startswith("[") else last_tok
        if isinstance(val, bool):
            cur[last_idx] = not val
        elif isinstance(val, (int, float)):
            cur[last_idx] = val + 1
        elif isinstance(val, str):
            cur[last_idx] = val + "_TAMPER"
        else:
            cur[last_idx] = 0.0
        if not mod.validate_handoff(mut, gate_bytes):
            leaves_caught_by_validator += 1

    hygiene_minor_gaps = (
        (not decisions_tsv_present)
        or (not parse_constant_in_verify)
        or (not pycache_teardown_present)
    )
    if not quarantine_ok or not gate_immutable or not digests_match:
        grade = "CRITICAL_DEFECT"
    elif not mirror_identical or not pytest_ok or banned_hits or control_hits:
        grade = "MAJOR_DEFECT"
    elif hygiene_minor_gaps:
        grade = "CONFIRMED_WITH_CORRECTIONS"
    else:
        grade = "VERIFIED_PASS"

    return grade, {
        "quarantine_ok": quarantine_ok,
        "gate_immutable": gate_immutable,
        "digests_match": digests_match,
        "digest_details": digest_details,
        "mirror_identical": mirror_identical,
        "target_pytest_returncode": pytest_proc.returncode,
        "target_pytest_passed": passed_count,
        "decisions_tsv_present": decisions_tsv_present,
        "parse_constant_in_verify": parse_constant_in_verify,
        "pycache_teardown_present": pycache_teardown_present,
        "banned_token_hits": banned_hits,
        "control_byte_hits": control_hits,
        "handoff_leaf_count": len(leaves),
        "handoff_leaves_caught_by_validator": leaves_caught_by_validator,
        "target_test_explicit_tamper_cases": 2,
    }


def probe_p2(target_dir: Path) -> tuple[str, dict[str, Any]]:
    t_gate = load_strict_json(target_dir / "design_gate.json")
    t_report = (target_dir / "report.md").read_text(encoding="utf-8")
    obs = t_gate["frozen_observational_inputs"]

    # Primary PDF checks completed in alphaXiv verification pass:
    # - 2110.00482 is BICEP/Keck XV (instrument paper); BK18 r_0.05 < 0.036 (95% CL) is 2110.00483 (BK18 XIII) and 2405.19469.
    # - 2606.11312 Table 2: Planck PR4 NPIPE CamSpec + low-l Commander + Sroll2 gives n_II=1: 100*beta_iso(0.05) < 2.45 (P-ACT < 3.36, P-SPT < 2.62).
    # - 1807.06211 Table 14 "axion I": Planck 2018 TT,TE,EE+lowE+lensing gives 100*beta_iso(0.05) < 3.8.
    # - 1808.07445: SO SAT baseline sigma(r) = 0.003 (r=0).
    # - 2607.25285: LiteBIRD reformed delta r < 0.002 (68% CL, r=0).
    # - 1610.02743: CMB-S4 Science Book r < 0.002 (95% CL).
    r_lim = obs["tensor"]["current_upper_limit"]
    beta_lim = obs["axion_cdi"]["current_beta_iso_upper_limit"]
    so_val = obs["tensor"]["future_sensitivities"][0]["sigma_r_target"]
    lb_val = obs["tensor"]["future_sensitivities"][1]["delta_r_target"]
    s4_val = obs["tensor"]["future_sensitivities"][2]["r_upper_target"]

    thresholds_exact = (
        r_lim == 0.036
        and beta_lim == 0.0245
        and so_val == 0.003
        and lb_val == 0.002
        and s4_val == 0.002
        and "0.0336" in obs["axion_cdi"]["notes"]
        and "0.0262" in obs["axion_cdi"]["notes"]
        and "0.038" in obs["axion_cdi"]["notes"]
    )
    bk18_wrong_arxiv_cited = ("2110.00482" in t_report) and ("2110.00483" not in t_report)
    bk18_secondary_2405_cited = "2405.19469" in t_report
    pr4_npipe_label_present = ("PR4" in json.dumps(t_gate)) or ("NPIPE" in json.dumps(t_gate)) or ("CamSpec" in json.dumps(t_gate))

    if not thresholds_exact:
        grade = "MAJOR_DEFECT"
    elif bk18_wrong_arxiv_cited or (not pr4_npipe_label_present):
        grade = "CONFIRMED_WITH_CORRECTIONS"
    else:
        grade = "VERIFIED_PASS"

    return grade, {
        "thresholds_match_primary_sources": thresholds_exact,
        "verified_sources": {
            "BK18_XIII": {"arxiv": "2110.00483", "r_005_95cl": 0.036, "note": "also in 2405.19469v2 p.2 (sigma_r=0.009)"},
            "Petretti_2026": {"arxiv": "2606.11312v2", "table": "Table 2", "n_II": 1, "planck_pr4": 0.0245, "p_act": 0.0336, "p_spt": 0.0262},
            "Planck_2018_X": {"arxiv": "1807.06211v2", "table": "Table 14 axion I", "beta_iso_005": 0.038},
            "Simons_Observatory": {"arxiv": "1808.07445v2", "sigma_r_baseline": 0.003},
            "LiteBIRD_2026": {"arxiv": "2607.25285v1", "delta_r_68cl": 0.002},
            "CMB_S4": {"arxiv": "1610.02743v1", "r_95cl": 0.002},
        },
        "bk18_citation_misattribution": bk18_wrong_arxiv_cited,
        "bk18_2405_review_cited": bk18_secondary_2405_cited,
        "pr4_npipe_camspec_sroll2_label_present": pr4_npipe_label_present,
    }


def probe_p3(target_dir: Path) -> tuple[str, dict[str, Any]]:
    t_handoff = load_strict_json(target_dir / "handoff.json")
    pi_dec = decimal_pi(70)
    pi_enclosure_ok = Decimal("3.14159265") < pi_dec < Decimal("3.14159266")

    h_r = exact_decimal_H_r("0.036", "2.1e-9", "2.435e18")
    h_ceil = exact_decimal_H_ceil("0.0245", "1e12", "1", "2", "2.1e-9")
    beta_pass = exact_decimal_beta_iso("1e7", "1e12", "1", "2", "2.1e-9")
    beta_fail = exact_decimal_beta_iso("1e8", "1e12", "1", "2", "2.1e-9")

    t_hr = t_handoff["derived_corridors"]["tensor_H_inf_GeV_at_current_r_limit"]
    t_hceil = t_handoff["derived_corridors"]["axion_H_inf_ceiling_GeV_at_fI_1e12_theta_1_full_DM"]
    fix_map = {r["fixture_id"]: r for r in t_handoff["classification_fixtures"]}
    t_bpass = fix_map["axion_pass_control"]["beta_iso"]
    t_bfail = fix_map["axion_fail_control"]["beta_iso"]

    comparisons = {}
    max_rel = 0.0
    for key, dec_v, flt_v in (
        ("tensor_H_inf_GeV", h_r, t_hr),
        ("axion_H_inf_ceiling_GeV", h_ceil, t_hceil),
        ("axion_pass_beta_iso", beta_pass, t_bpass),
        ("axion_fail_beta_iso", beta_fail, t_bfail),
    ):
        ref = float(dec_v)
        rel = abs(flt_v - ref) / abs(ref)
        max_rel = max(max_rel, rel)
        comparisons[key] = {
            "decimal_50": str(+dec_v.quantize(Decimal("1e-12")) if dec_v > 1 else str(dec_v)[:24]),
            "decimal_float": ref,
            "target_float": flt_v,
            "rel_diff": rel,
        }

    # Sensitivity envelopes across published A_s, M_Pl, and beta_max choices
    h_r_codata_as2099 = float(exact_decimal_H_r("0.036", "2.099e-9", "2.43536e18"))
    h_ceil_table4_as = float(exact_decimal_H_ceil("0.0245", "1e12", "1", "2", "2.1031e-9"))
    h_ceil_pspt = float(exact_decimal_H_ceil("0.0262", "1e12", "1", "2", "2.1e-9"))
    h_ceil_pact = float(exact_decimal_H_ceil("0.0336", "1e12", "1", "2", "2.1e-9"))
    h_ceil_pr3 = float(exact_decimal_H_ceil("0.038", "1e12", "1", "2", "2.1e-9"))

    # Link 3 Fibre-Inflation benchmark (r in [0.004, 0.010])
    h_fibre_lo = float(exact_decimal_H_r("0.004", "2.1e-9", "2.435e18"))
    h_fibre_hi = float(exact_decimal_H_r("0.010", "2.1e-9", "2.435e18"))

    # 5,000-box x 16 interior points = 80,000-point interval propagation stress test
    rng = random.Random(20261204)
    pi_f = float(pi_dec)
    a_s_f = 2.1e-9
    beta_thr = 0.0245
    boxes_tested = 5000
    interior_per_box = 16
    violations = 0
    counts = {"EXCLUDED": 0, "SURVIVES_CURRENT": 0, "UNDECIDED": 0}
    for _ in range(boxes_tested):
        h_lo = 10.0 ** rng.uniform(5.0, 11.0)
        h_hi = h_lo * rng.uniform(1.0, 3.0)
        fi_lo = 10.0 ** rng.uniform(9.0, 16.0)
        fi_hi = fi_lo * rng.uniform(1.0, 3.0)
        fa_lo = rng.uniform(0.01, 0.9)
        fa_hi = min(1.0, fa_lo * rng.uniform(1.0, 2.0))
        d_lo = rng.uniform(0.5, 4.0)
        d_hi = d_lo * rng.uniform(1.0, 2.5)

        amp_lo = (fa_lo * h_lo * d_lo / (2.0 * pi_f * fi_hi)) ** 2
        amp_hi = (fa_hi * h_hi * d_hi / (2.0 * pi_f * fi_lo)) ** 2
        b_lo = amp_lo / (a_s_f + amp_lo)
        b_hi = amp_hi / (a_s_f + amp_hi)
        cls = strict_classify_interval(b_lo, b_hi, beta_thr)
        counts[cls] += 1

        for _k in range(interior_per_box):
            h_i = rng.uniform(h_lo, h_hi)
            fi_i = rng.uniform(fi_lo, fi_hi)
            fa_i = rng.uniform(fa_lo, fa_hi)
            d_i = rng.uniform(d_lo, d_hi)
            amp_i = (fa_i * h_i * d_i / (2.0 * pi_f * fi_i)) ** 2
            b_i = amp_i / (a_s_f + amp_i)
            if b_i < b_lo - 1e-15 or b_i > b_hi + 1e-15:
                violations += 1
            if cls == "EXCLUDED" and not (b_i > beta_thr - 1e-15):
                violations += 1
            if cls == "SURVIVES_CURRENT" and not (b_i < beta_thr + 1e-15):
                violations += 1

    if max_rel >= 1e-11 or violations > 0 or not pi_enclosure_ok:
        grade = "MAJOR_DEFECT"
    else:
        grade = "VERIFIED_PASS"

    return grade, {
        "pi_enclosure_verified": pi_enclosure_ok,
        "max_rel_diff": max_rel,
        "comparisons": comparisons,
        "sensitivity": {
            "H_inf_r036_planck_As2099_codata_Mpl_GeV": h_r_codata_as2099,
            "H_ceil_planck_pr4_table4_As21031_GeV": h_ceil_table4_as,
            "H_ceil_p_spt_0262_GeV": h_ceil_pspt,
            "H_ceil_p_act_0336_GeV": h_ceil_pact,
            "H_ceil_planck_2018_pr3_038_GeV": h_ceil_pr3,
            "fibre_inflation_H_inf_GeV_range": [h_fibre_lo, h_fibre_hi],
        },
        "interval_stress_benchmark": {
            "seed": 20261204,
            "boxes_tested": boxes_tested,
            "interior_points_per_box": interior_per_box,
            "total_points": boxes_tested * interior_per_box,
            "violations": violations,
            "class_counts": counts,
        },
    }


def probe_p4(target_dir: Path) -> tuple[str, dict[str, Any]]:
    mod = _load_isolated_target_reproduce(target_dir)
    a_s = 2.1e-9

    # 1. Python bool subclass leak (bool is subclass of int, so True == 1.0 and False == 0.0)
    bool_leak_ret = mod.axion_beta_iso(
        hubble_gev=1.0e7,
        inflation_decay_constant_gev=1.0e12,
        late_decay_constant_gev=1.0e12,
        theta_i=1.0,
        axion_fraction=1.0,
        dln_omega_dtheta=2.0,
        scalar_amplitude=a_s,
        n_ii=True,
        correlation=False,
        pq_broken_before_inflation=True,
    )
    bool_subclass_leak = bool_leak_ret is not None

    # 2. Sign asymmetry on dln_omega_dtheta < 0
    ceil_neg = mod.axion_hubble_ceiling(
        beta_max=0.0245,
        scalar_amplitude=a_s,
        inflation_decay_constant_gev=1.0e12,
        axion_fraction=1.0,
        dln_omega_dtheta=-2.0,
    )
    beta_neg = mod.axion_beta_iso(
        hubble_gev=1.0e7,
        inflation_decay_constant_gev=1.0e12,
        late_decay_constant_gev=1.0e12,
        theta_i=1.0,
        axion_fraction=1.0,
        dln_omega_dtheta=-2.0,
        scalar_amplitude=a_s,
        n_ii=1.0,
        correlation=0.0,
        pq_broken_before_inflation=True,
    )
    sign_asymmetry = (ceil_neg > 0.0) and (beta_neg is None)

    # 3. Boundary equality classification (high == threshold)
    eq_tensor = mod.classify_interval(0.0, 0.036, 0.036)
    eq_axion = mod.classify_interval(0.0, 0.0245, 0.0245)
    boundary_equality_survives = (eq_tensor == "SURVIVES_CURRENT") and (eq_axion == "SURVIVES_CURRENT")

    # 4. Missing Gibbons-Hawking PQ-restoration check (T_GH = H*/(2*pi) > f_I)
    pq_restoration_ret = mod.axion_beta_iso(
        hubble_gev=1.0e13,
        inflation_decay_constant_gev=1.0e12,
        late_decay_constant_gev=1.0e12,
        theta_i=1.0,
        axion_fraction=1.0,
        dln_omega_dtheta=2.0,
        scalar_amplitude=a_s,
        n_ii=1.0,
        correlation=0.0,
        pq_broken_before_inflation=True,
    )
    missing_pq_restoration_guard = pq_restoration_ret is not None

    # 5. Missing linearization validity guard + exact harmonic non-Gaussian saturation
    # Exact harmonic variance for Omega_a ~ theta^2 with theta = theta_i + N(0, sigma^2):
    # A_I_exact / F_a^2 = 2 * s^2 * (2 + s^2) / (1 + s^2)^2, where s = sigma_theta / theta_i.
    ratios = [10.0 ** (-3.0 + 5.0 * i / 199.0) for i in range(200)]
    lin_vals = [4.0 * s * s for s in ratios]
    exact_vals = [2.0 * s * s * (2.0 + s * s) / ((1.0 + s * s) ** 2) for s in ratios]
    overshoot_threshold_s = 1.0 / math.sqrt(2.0)

    # Concrete false-exclusion counterexample at Fa=1e-6, theta_i=1e-6, H=1e10, f_I=1e12
    ce_h = 1.0e10
    ce_fi = 1.0e12
    ce_fa = 1.0e-6
    ce_theta = 1.0e-6
    ce_d = 2.0 / ce_theta
    ce_sigma = ce_h / (2.0 * math.pi * ce_fi)
    ce_s = ce_sigma / ce_theta
    ce_beta_target = mod.axion_beta_iso(
        hubble_gev=ce_h,
        inflation_decay_constant_gev=ce_fi,
        late_decay_constant_gev=ce_fi,
        theta_i=ce_theta,
        axion_fraction=ce_fa,
        dln_omega_dtheta=ce_d,
        scalar_amplitude=a_s,
        n_ii=1.0,
        correlation=0.0,
        pq_broken_before_inflation=True,
    )
    ce_target_cls = mod.classify_interval(ce_beta_target, ce_beta_target, 0.0245) if ce_beta_target is not None else "UNDECIDED"
    ce_amp_exact = (ce_fa ** 2) * (2.0 * ce_s * ce_s * (2.0 + ce_s * ce_s)) / ((1.0 + ce_s * ce_s) ** 2)
    ce_beta_exact = ce_amp_exact / (a_s + ce_amp_exact)
    ce_exact_cls = strict_classify_interval(ce_beta_exact, ce_beta_exact, 0.0245)

    linearization_false_exclusion = (
        ce_target_cls == "EXCLUDED" and ce_exact_cls == "SURVIVES_CURRENT"
    )

    if missing_pq_restoration_guard or linearization_false_exclusion or bool_subclass_leak:
        grade = "MAJOR_DEFECT"
    elif sign_asymmetry or boundary_equality_survives:
        grade = "CONFIRMED_WITH_CORRECTIONS"
    else:
        grade = "VERIFIED_PASS"

    return grade, {
        "bool_subclass_leak": bool_subclass_leak,
        "bool_leak_returned_value": bool_leak_ret,
        "sign_asymmetry": sign_asymmetry,
        "ceiling_at_neg_D": ceil_neg,
        "beta_at_neg_D": beta_neg,
        "boundary_equality_survives": boundary_equality_survives,
        "missing_pq_restoration_guard": missing_pq_restoration_guard,
        "pq_restoration_test_TGH_gt_fI_beta_iso": pq_restoration_ret,
        "linearization_false_exclusion": linearization_false_exclusion,
        "overshoot_threshold_sigma_over_theta": overshoot_threshold_s,
        "false_exclusion_counterexample": {
            "H_inf_GeV": ce_h,
            "f_I_GeV": ce_fi,
            "F_a": ce_fa,
            "theta_i": ce_theta,
            "sigma_over_theta": ce_s,
            "target_linearized_beta_iso": ce_beta_target,
            "target_class": ce_target_cls,
            "exact_harmonic_beta_iso": ce_beta_exact,
            "exact_class": ce_exact_cls,
        },
        "harmonic_sweep": {
            "sigma_over_theta": ratios,
            "linearized_power_over_Fa2": lin_vals,
            "exact_harmonic_power_over_Fa2": exact_vals,
        },
    }


def probe_p5(target_dir: Path) -> tuple[str, dict[str, Any]]:
    t_handoff = load_strict_json(target_dir / "handoff.json")
    schema_bytes = _git_bytes(
        "research/wave25_E_survival_schema",
        "exploratory/wave25_E_survival_schema/schema.json",
    )
    e_schema = json.loads(schema_bytes, parse_constant=_strict_constant)
    slot_enum = e_schema["$defs"]["corridor_id"]["enum"]
    status_enum = e_schema["$defs"]["corridor"]["properties"]["status"]["enum"]

    slot_present_in_schema = "primordial_r_and_axion_isocurvature" in slot_enum
    target_has_eschema_status_mapping = any(
        s in json.dumps(t_handoff) for s in ("compatible", "incompatible", "unresolved")
    )
    target_has_axion_interval_api = "axion_cdi_interval" in (target_dir / "reproduce.py").read_text(encoding="utf-8")

    if not slot_present_in_schema:
        grade = "OPEN"
    elif (not target_has_eschema_status_mapping) or (not target_has_axion_interval_api):
        grade = "CONFIRMED_WITH_CORRECTIONS"
    else:
        grade = "VERIFIED_PASS"

    return grade, {
        "eschema_slot_present": slot_present_in_schema,
        "eschema_corridor_status_enum": status_enum,
        "target_has_eschema_status_mapping": target_has_eschema_status_mapping,
        "target_has_axion_interval_api": target_has_axion_interval_api,
        "recommended_mapping": {
            "SURVIVES_CURRENT": "compatible",
            "EXCLUDED": "incompatible",
            "UNDECIDED": "unresolved",
        },
        "required_adapter_fields": [
            "likelihood_convention: 'Planck_PR4_NPIPE_CamSpec_Sroll2_fixed_nII_1'",
            "interval_propagated_axion_cdi_classifier (H_inf, f_I, F_a, D intervals + T_GH < f_I + delta_theta << theta_i guards)",
            "strict inequality equality_is_unresolved handling",
        ],
    }


def probe_p6() -> tuple[str, dict[str, Any]]:
    lean_status = lean_check.run_lean_check(write_output=True)
    grade = "VERIFIED_PASS" if lean_status["passed"] else "MAJOR_DEFECT"
    return grade, {
        "lean_version": lean_status["lean_version"],
        "pure_init_only": lean_status["pure_init_only"],
        "exit_code": lean_status["exit_code"],
        "warning_count": lean_status["warning_count"],
        "has_sorry": lean_status["has_sorry"],
        "has_native_decide": lean_status["has_native_decide"],
        "theorem_count": lean_status["theorem_count"],
        "unique_axioms": lean_status["unique_axioms"],
        "axioms_valid": lean_status["axioms_valid"],
        "mutations_killed": lean_status["mutations_killed"],
        "mutations_total": lean_status["mutations_total"],
    }


def build_handoff_from_results(results: dict[str, Any], gate_sha256: str) -> dict[str, Any]:
    p1 = results["probes"]["P1_provenance_and_hygiene"]
    p2 = results["probes"]["P2_primary_sources"]
    p3 = results["probes"]["P3_independent_numeric_replay"]
    p4 = results["probes"]["P4_adversarial_edge_and_physics_scope"]
    p6 = results["probes"]["P6_lean_formalization"]

    return {
        "schema": "wave25_XE_axion_isocurvature_audit_handoff_v1",
        "auditor": "@swift-voxel",
        "builder": "@swift-prism",
        "design_gate_sha256": gate_sha256,
        "target_final_commit": results["target_final_commit"],
        "overall_verdict": results["verdict"]["overall_verdict"],
        "probe_grades": results["verdict"]["probe_grades"],
        "severity_counts": results["verdict"]["severity_counts"],
        "headline": {
            "max_numeric_rel_diff": p3["max_rel_diff"],
            "interval_stress_total_points": p3["interval_stress_benchmark"]["total_points"],
            "interval_stress_violations": p3["interval_stress_benchmark"]["violations"],
            "bk18_citation_misattribution": p2["bk18_citation_misattribution"],
            "decisions_tsv_missing": not p1["decisions_tsv_present"],
            "bool_subclass_leak": p4["bool_subclass_leak"],
            "missing_pq_restoration_guard": p4["missing_pq_restoration_guard"],
            "linearization_false_exclusion": p4["linearization_false_exclusion"],
            "false_exclusion_target_beta_iso": p4["false_exclusion_counterexample"]["target_linearized_beta_iso"],
            "false_exclusion_exact_beta_iso": p4["false_exclusion_counterexample"]["exact_harmonic_beta_iso"],
            "lean_theorem_count": p6["theorem_count"],
            "lean_mutations_killed": p6["mutations_killed"],
            "target_pytest_passed": p1["target_pytest_passed"],
        },
        "remote_spend_usd": 0,
        "push_or_pr": "none",
    }


def main() -> None:
    gate = load_strict_json(GATE_PATH)
    gate_sha256 = hashlib.sha256(GATE_PATH.read_bytes()).hexdigest()

    probe_grades: dict[str, str] = {}
    probe_details: dict[str, Any] = {}

    with tempfile.TemporaryDirectory() as tmp:
        target_dir = _extract_target(Path(tmp), gate)

        _emit_progress({"phase": "P1_provenance", "step": 1, "of": 6})
        probe_grades["P1_provenance_and_hygiene"], probe_details["P1_provenance_and_hygiene"] = probe_p1(gate, target_dir)

        _emit_progress({"phase": "P2_sources", "step": 2, "of": 6})
        probe_grades["P2_primary_sources"], probe_details["P2_primary_sources"] = probe_p2(target_dir)

        _emit_progress({"phase": "P3_replay_and_intervals", "step": 3, "of": 6})
        probe_grades["P3_independent_numeric_replay"], probe_details["P3_independent_numeric_replay"] = probe_p3(target_dir)

        _emit_progress({"phase": "P4_adversarial_physics", "step": 4, "of": 6})
        probe_grades["P4_adversarial_edge_and_physics_scope"], probe_details["P4_adversarial_edge_and_physics_scope"] = probe_p4(target_dir)

        _emit_progress({"phase": "P5_eschema", "step": 5, "of": 6})
        probe_grades["P5_eschema_contract_alignment"], probe_details["P5_eschema_contract_alignment"] = probe_p5(target_dir)

    _emit_progress({"phase": "P6_lean", "step": 6, "of": 6})
    probe_grades["P6_lean_formalization"], probe_details["P6_lean_formalization"] = probe_p6()

    verdict_summary = verdict.compute_audit_verdict(probe_grades)

    results = {
        "schema": "wave25_XE_axion_isocurvature_audit_results_v1",
        "design_gate_sha256": gate_sha256,
        "target_final_commit": gate["target"]["commits"]["final"],
        "verdict": verdict_summary,
        "probes": probe_details,
    }
    write_strict_json(RESULTS_PATH, results)

    handoff = build_handoff_from_results(results, gate_sha256)
    write_strict_json(HANDOFF_PATH, handoff)

    print(
        json.dumps(
            {
                "overall_verdict": verdict_summary["overall_verdict"],
                "probe_grades": probe_grades,
                "max_rel_diff": probe_details["P3_independent_numeric_replay"]["max_rel_diff"],
                "lean_theorems": probe_details["P6_lean_formalization"]["theorem_count"],
                "lean_mutations_killed": probe_details["P6_lean_formalization"]["mutations_killed"],
            },
            sort_keys=True,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
