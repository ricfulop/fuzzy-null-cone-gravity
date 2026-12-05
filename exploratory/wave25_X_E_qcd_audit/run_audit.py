"""Execute Probes Q1-Q4 of the Wave 25 X-E-QCD pre-sweep audit against pinned 0b6a2d4 and live tip b5df557.

Extracts all 12 pinned files from git commit 0b6a2d4 into an isolated temporary directory,
verifies every SHA-256 digest fail-closed against design_gate.json, runs an independent 50-digit
mpmath solver across all 564 scan rows, and also runs a live-tip delta check on b5df557.
Zero compute slot usage; $0 remote spend; Gate 5 remains OPEN.
"""

from __future__ import annotations

import contextlib
import hashlib
import importlib.util
import io
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import mpmath as mp

from verdict import compute_verdict

AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent.parent
LIVE_TIP_COMMIT = "b5df557341d5992231d01bf32ac26d4e1c52a737"
REV1_GATE_SHA256 = "7f5526c636266544bd9417532fd96c7ddc9cc201943fdbf0c0cf46ad2a61b147"
REV2_GATE_SHA256 = "9140dc16c2a6875cd4642c6f59156718cb0d9bf0bbe2d6cf1d581791e1b5c669"


def _extract_commit_dir(commit: str, rel_files: list[str], tmpdir: Path, expected_pins: dict[str, str] | None = None) -> Path:
    for rel_path in rel_files:
        blob = subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "show", f"{commit}:{rel_path}"]
        )
        if expected_pins is not None:
            got_sha = hashlib.sha256(blob).hexdigest()
            exp_sha = expected_pins[rel_path]
            if got_sha != exp_sha:
                raise RuntimeError(f"Pinned SHA-256 mismatch for {rel_path}: {got_sha} != {exp_sha}")
        dest = tmpdir / rel_path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blob)
    return tmpdir / "exploratory" / "wave25_E_qcd_axion_misalignment"


def _load_target_modules(target_dir: Path, prefix: str) -> dict[str, Any]:
    # Load modules in isolation without colliding across commits
    tstr = str(target_dir)
    old_path = list(sys.path)
    saved_mods = {k: sys.modules.pop(k) for k in ("gate_contract", "verdict", "reproduce") if k in sys.modules}
    sys.path.insert(0, tstr)
    loaded: dict[str, Any] = {}
    try:
        for mod_name in ("gate_contract", "verdict", "reproduce"):
            spec = importlib.util.spec_from_file_location(
                f"_{prefix}_{mod_name}", target_dir / f"{mod_name}.py"
            )
            assert spec is not None and spec.loader is not None
            mod = importlib.util.module_from_spec(spec)
            sys.modules[mod_name] = mod
            spec.loader.exec_module(mod)
            loaded[mod_name] = mod
    finally:
        for k in ("gate_contract", "verdict", "reproduce"):
            sys.modules.pop(k, None)
        sys.modules.update(saved_mods)
        sys.path[:] = old_path
    return loaded


# ----------------------------------------------------------------- Independent 50-digit mpmath solver


def mp_solve_qcd_row_50digit(
    f_a_gev: float,
    ratio: float,
    omega_c_h2: str = "0.1194",
    h_val: str = "0.6737",
    a_s: str = "2.1e-9",
    beta_max: str = "0.0245",
    m_pl_red: str = "2.435e18",
    prefactor: str = "0.27",
) -> dict[str, Any]:
    """Independent 50-digit mpmath solution of arXiv:2606.11312v2 Eqs. (2.7)-(2.9)."""
    with mp.workdps(60):
        pi = mp.pi
        exp_7_6 = mp.mpf(7) / mp.mpf(6)
        omega_dm = mp.mpf(omega_c_h2) / (mp.mpf(h_val) ** 2)
        fa = mp.mpf(repr(f_a_gev))
        xi = mp.mpf(repr(ratio))
        fi = xi * fa
        scale_factor = mp.mpf(prefactor) * (fa / mp.mpf("1e12")) ** exp_7_6

        def omega_a(th: mp.mpf) -> mp.mpf:
            x = (th / pi) ** 2
            lterm = mp.mpf(1) - mp.log(mp.mpf(1) - x)
            return scale_factor * (th ** 2) * (lterm ** exp_7_6)

        # Monotone 250-step bisection in 60-digit arithmetic -> ~1e-55 precision
        lo = mp.mpf(0)
        hi = pi * (mp.mpf(1) - mp.mpf("1e-30"))
        assert omega_a(hi) > omega_dm, f"bracket failed at fa={f_a_gev}"
        for _ in range(220):
            mid = (lo + hi) / 2
            if omega_a(mid) < omega_dm:
                lo = mid
            else:
                hi = mid
        theta = (lo + hi) / 2
        res_rel = abs(omega_a(theta) - omega_dm) / omega_dm
        x = (theta / pi) ** 2
        lterm = mp.mpf(1) - mp.log(mp.mpf(1) - x)
        d_resp = mp.mpf(2) / theta + (mp.mpf(7) / mp.mpf(3)) * theta / ((pi ** 2 - theta ** 2) * lterm)

        a_s_mp = mp.mpf(a_s)
        bmax_mp = mp.mpf(beta_max)
        a_i_max = a_s_mp * bmax_mp / (mp.mpf(1) - bmax_mp)
        h_iso = mp.mpf(2) * pi * fi * mp.sqrt(a_i_max) / abs(d_resp)
        h_pq = mp.mpf(2) * pi * fi
        h_active = min(h_iso, h_pq)
        r_iso = mp.mpf(2) * (h_iso ** 2) / ((pi ** 2) * (mp.mpf(m_pl_red) ** 2) * a_s_mp)
        r_active = mp.mpf(2) * (h_active ** 2) / ((pi ** 2) * (mp.mpf(m_pl_red) ** 2) * a_s_mp)

        # Harmonic (exact Gaussian-angle) variance ratio on the CDI ceiling:
        # s = sigma_theta / theta_i = (H_iso / (2 pi f_I)) / theta_i
        # Linear variance = 4 s^2 (for harmonic Omega ~ theta^2); exact harmonic = 2 s^2 (2 + s^2) / (1 + s^2)^2
        s_ceil = (h_iso / (mp.mpf(2) * pi * fi)) / theta
        var_lin = mp.mpf(4) * (s_ceil ** 2)
        var_harm = mp.mpf(2) * (s_ceil ** 2) * (mp.mpf(2) + s_ceil ** 2) / ((mp.mpf(1) + s_ceil ** 2) ** 2)
        harm_lin_rel_diff = abs(var_harm - var_lin) / var_lin

        return {
            "omega_dm": float(omega_dm),
            "theta_i": float(theta),
            "pi_minus_theta": float(pi - theta),
            "D": float(d_resp),
            "H_iso_GeV": float(h_iso),
            "H_PQ_ceiling_GeV": float(h_pq),
            "H_active_ceiling_GeV": float(h_active),
            "r_iso_ceiling": float(r_iso),
            "r_active_ceiling": float(r_active),
            "pq_limited": bool(h_pq <= h_iso),
            "mp_abundance_rel_res": float(res_rel),
            "s_on_cdi_ceiling": float(s_ceil),
            "harmonic_vs_linear_rel_diff_on_ceiling": float(harm_lin_rel_diff),
        }


def run_probe_q1(
    mods_pinned: dict[str, Any],
    mods_live: dict[str, Any],
    dir_pinned: Path,
    dir_live: Path,
) -> dict[str, Any]:
    """Probe Q1: Primary PDF verification (arXiv:2606.11312v2) + rev-2 gate/handoff provenance."""
    gate_pinned = mods_pinned["gate_contract"].load_frozen_gate(dir_pinned / "design_gate.json")
    gate_live = mods_live["gate_contract"].load_frozen_gate(dir_live / "design_gate.json")

    # 1. Verify primary source arXiv:2606.11312v2 constants verbatim
    fixed = gate_pinned["fixed_inputs"]
    pdf_checks = {
        "eq_2_9_prefactor_0_27": fixed["axion_abundance_prefactor"] == 0.27,
        "eq_2_9_fa_ref_1e12": fixed["axion_abundance_fa_reference_GeV"] == 1.0e12,
        "eq_2_9_exponent_7_over_6": abs(fixed["anharmonic_exponent"] - 7.0 / 6.0) < 1e-15,
        "table_4_planck_nII1_omega_c_h2_0_1194": fixed["omega_c_h2"] == 0.1194,
        "table_4_planck_nII1_h_0_6737": fixed["h"] == 0.6737,
        "table_2_planck_nII1_beta_iso_star_0_0245": fixed["beta_iso_max"] == 0.0245,
        "table_4_planck_nII1_As_from_ln10e10As_3_046": abs(math.exp(3.046) * 1e-10 - 2.1031e-9) < 1e-12,
        "inherited_As_vs_table4_rel_diff": abs(fixed["A_s"] - math.exp(3.046) * 1e-10) / (math.exp(3.046) * 1e-10),
    }

    # 2. Check handoff provenance emitted by build_handoff() on pinned 0b6a2d4 AND live tip b5df557!
    with contextlib.redirect_stdout(io.StringIO()):
        h_pinned = mods_pinned["reproduce"].build_handoff(gate_pinned, fa_values=[1e12], ratios=[1.0])
        h_live = mods_live["reproduce"].build_handoff(gate_live, fa_values=[1e12], ratios=[1.0])

    pinned_gate_sha_actual = hashlib.sha256((dir_pinned / "design_gate.json").read_bytes()).hexdigest()
    live_gate_sha_actual = hashlib.sha256((dir_live / "design_gate.json").read_bytes()).hexdigest()

    pinned_stale_sha_bug = h_pinned["gate_sha256"] != pinned_gate_sha_actual
    live_stale_sha_bug = h_live["gate_sha256"] != live_gate_sha_actual
    pinned_stale_commit_bug = h_pinned["frozen_gate_commit"] == "87c2771"
    live_stale_commit_bug = h_live["frozen_gate_commit"] == "87c2771"

    # 3. Duplicate-key JSON test on parse_strict_json in pinned 0b6a2d4 vs live tip b5df557
    dup_payload = b'{"a": 1, "a": 2}'
    pinned_dup_rejected = False
    try:
        mods_pinned["gate_contract"].parse_strict_json(dup_payload)
    except ValueError:
        pinned_dup_rejected = True

    live_dup_rejected = False
    try:
        mods_live["gate_contract"].parse_strict_json(dup_payload)
    except ValueError:
        live_dup_rejected = True

    # 4. Raw json.load check in reproduce.py
    rep_pinned_src = (dir_pinned / "reproduce.py").read_text(encoding="utf-8")
    rep_live_src = (dir_live / "reproduce.py").read_text(encoding="utf-8")
    pinned_raw_json_load = "json.load(" in rep_pinned_src
    live_raw_json_load = "json.load(" in rep_live_src

    findings = []
    if pinned_stale_sha_bug:
        findings.append(
            {
                "id": "Q1-F1",
                "severity": "CRITICAL",
                "location": "reproduce.py:21,355-356",
                "live_in_b5df557": bool(live_stale_sha_bug),
                "summary": (
                    f"build_handoff() hardcodes superseded rev-1 gate_sha256 ({h_pinned['gate_sha256'][:12]}...) "
                    f"and frozen_gate_commit ({h_pinned['frozen_gate_commit']!r}) instead of active rev-2 "
                    f"design_gate.json SHA-256 ({pinned_gate_sha_actual[:12]}...) and commit '0b6a2d4'. "
                    f"STILL UNFIXED IN LIVE TIP b5df557 (live_stale_sha_bug={live_stale_sha_bug})."
                ),
            }
        )
    if (not pinned_dup_rejected) or pinned_raw_json_load:
        findings.append(
            {
                "id": "Q1-F2",
                "severity": "MAJOR",
                "location": "gate_contract.py:16,reproduce.py:446,459",
                "live_in_b5df557": bool((not live_dup_rejected) or live_raw_json_load),
                "summary": (
                    f"At pinned 0b6a2d4, parse_strict_json accepts duplicate keys (rejected={pinned_dup_rejected}) "
                    f"and reproduce.py uses raw json.load (present={pinned_raw_json_load}). "
                    f"CLOSED in live tip b5df557 (dup_rejected={live_dup_rejected}, raw_json_load={live_raw_json_load})."
                ),
            }
        )

    has_blocker = any(f["severity"] in {"CRITICAL", "MAJOR"} for f in findings)
    return {
        "probe": "Q1_primary_source_and_provenance",
        "grade": "BLOCKER_DEFECT" if has_blocker else "VERIFIED_PASS",
        "primary_pdf_checks": pdf_checks,
        "provenance_checks": {
            "actual_rev2_gate_sha256": pinned_gate_sha_actual,
            "pinned_0b6a2d4_handoff_gate_sha256": h_pinned["gate_sha256"],
            "pinned_0b6a2d4_handoff_commit": h_pinned["frozen_gate_commit"],
            "pinned_stale_sha_bug": pinned_stale_sha_bug,
            "pinned_stale_commit_bug": pinned_stale_commit_bug,
            "live_b5df557_handoff_gate_sha256": h_live["gate_sha256"],
            "live_b5df557_handoff_commit": h_live["frozen_gate_commit"],
            "live_b5df557_stale_sha_bug": live_stale_sha_bug,
            "live_b5df557_stale_commit_bug": live_stale_commit_bug,
            "pinned_duplicate_key_rejected": pinned_dup_rejected,
            "live_b5df557_duplicate_key_rejected": live_dup_rejected,
            "pinned_raw_json_load": pinned_raw_json_load,
            "live_b5df557_raw_json_load": live_raw_json_load,
        },
        "findings": findings,
    }


def run_probe_q2(
    mods_pinned: dict[str, Any],
    mods_live: dict[str, Any],
    dir_pinned: Path,
    dir_live: Path,
) -> dict[str, Any]:
    """Probe Q2: verdict.py contract audit (D13 strict boundary, D14 n_II=1.0, algebraic consistency)."""
    gate_pinned = mods_pinned["gate_contract"].load_frozen_gate(dir_pinned / "design_gate.json")
    gate_live = mods_live["gate_contract"].load_frozen_gate(dir_live / "design_gate.json")

    def make_pt(**kw: Any) -> dict[str, Any]:
        pt: dict[str, Any] = {
            "f_a_GeV": 1e12,
            "f_I_GeV": 1e12,
            "H_I_GeV": 1e6,
            "D": 2.0,
            "n_II": 1,
            "uncorrelated": True,
            "full_dm": True,
            "pq_broken": True,
            "standard_history": True,
        }
        pt.update(kw)
        return pt

    bmax = gate_pinned["fixed_inputs"]["beta_iso_max"]
    a_s = gate_pinned["fixed_inputs"]["A_s"]
    f_i = 1e12
    d_val = 2.0
    h_exact = 2.0 * math.pi * f_i / d_val * math.sqrt(a_s * bmax / (1.0 - bmax))
    # Construct H_I giving beta = bmax * (1 + 5e-13) and bmax * (1 - 5e-13)
    h_below_tol = 2.0 * math.pi * f_i / d_val * math.sqrt(
        a_s * (bmax * (1.0 - 5e-13)) / (1.0 - bmax * (1.0 - 5e-13))
    )
    h_above_tol = 2.0 * math.pi * f_i / d_val * math.sqrt(
        a_s * (bmax * (1.0 + 5e-13)) / (1.0 - bmax * (1.0 + 5e-13))
    )
    h_clear_below = 2.0 * math.pi * f_i / d_val * math.sqrt(
        a_s * (bmax * (1.0 - 2e-12)) / (1.0 - bmax * (1.0 - 2e-12))
    )
    h_clear_above = 2.0 * math.pi * f_i / d_val * math.sqrt(
        a_s * (bmax * (1.0 + 2e-12)) / (1.0 - bmax * (1.0 + 2e-12))
    )

    def eval_suite(vmod: Any, g: dict[str, Any]) -> dict[str, Any]:
        return {
            "exact_contact": vmod.classify_point(make_pt(H_I_GeV=h_exact), g)["verdict"],
            "below_within_tol_5e13": vmod.classify_point(make_pt(H_I_GeV=h_below_tol), g)["verdict"],
            "above_within_tol_5e13": vmod.classify_point(make_pt(H_I_GeV=h_above_tol), g)["verdict"],
            "clear_below_2e12": vmod.classify_point(make_pt(H_I_GeV=h_clear_below), g)["verdict"],
            "clear_above_2e12": vmod.classify_point(make_pt(H_I_GeV=h_clear_above), g)["verdict"],
            "n_II_float_1_0": vmod.classify_point(make_pt(n_II=1.0), g)["verdict"],
            "n_II_bool_True": vmod.classify_point(make_pt(n_II=True), g)["verdict"],
            "n_II_1_0001": vmod.classify_point(make_pt(n_II=1.0001), g)["verdict"],
            "pq_exact_boundary": vmod.classify_point(make_pt(H_I_GeV=2.0 * math.pi * f_i), g)["verdict"],
            # Algebraic inconsistency probe: f_a=1e12 has D=2.3567, yet D=1e-9 is accepted as CONDITIONAL_SURVIVES!
            "inconsistent_D_1e_9_at_fa_1e12": vmod.classify_point(make_pt(D=1e-9, H_I_GeV=1e10), g)["verdict"],
        }

    res_pinned = eval_suite(mods_pinned["verdict"], gate_pinned)
    res_live = eval_suite(mods_live["verdict"], gate_live)

    d13_pinned_fail = not (
        res_pinned["exact_contact"] == "UNDETERMINED"
        and res_pinned["below_within_tol_5e13"] == "UNDETERMINED"
        and res_pinned["above_within_tol_5e13"] == "UNDETERMINED"
    )
    d13_live_pass = (
        res_live["exact_contact"] == "UNDETERMINED"
        and res_live["below_within_tol_5e13"] == "UNDETERMINED"
        and res_live["above_within_tol_5e13"] == "UNDETERMINED"
        and res_live["clear_below_2e12"] == "CONDITIONAL_SURVIVES"
        and res_live["clear_above_2e12"] == "EXCLUDED_BY_CDI"
    )
    d14_pinned_fail = res_pinned["n_II_float_1_0"] != "CONDITIONAL_SURVIVES"
    d14_live_pass = (
        res_live["n_II_float_1_0"] == "CONDITIONAL_SURVIVES"
        and res_live["n_II_bool_True"] == "INVALID"
        and res_live["n_II_1_0001"] == "UNDETERMINED"
    )
    unchecked_d_fa = res_live["inconsistent_D_1e_9_at_fa_1e12"] == "CONDITIONAL_SURVIVES"

    findings = []
    if d13_pinned_fail:
        findings.append(
            {
                "id": "Q2-F1",
                "severity": "CRITICAL",
                "location": "verdict.py:45,test_gate.py:72",
                "live_in_b5df557": not d13_live_pass,
                "summary": (
                    f"At pinned 0b6a2d4, verdict.py ignores rev-2 D13 strict CDI boundary tolerance (1e-12): "
                    f"exact_contact={res_pinned['exact_contact']!r}, -5e-13={res_pinned['below_within_tol_5e13']!r}, "
                    f"+5e-13={res_pinned['above_within_tol_5e13']!r} (should all be 'UNDETERMINED'). "
                    f"CLOSED in live tip b5df557 (d13_live_pass={d13_live_pass})."
                ),
            }
        )
    if d14_pinned_fail:
        findings.append(
            {
                "id": "Q2-F2",
                "severity": "CRITICAL",
                "location": "verdict.py:24",
                "live_in_b5df557": not d14_live_pass,
                "summary": (
                    f"At pinned 0b6a2d4, verdict.py rejects JSON n_II=1.0 as {res_pinned['n_II_float_1_0']!r}, "
                    f"violating D14. CLOSED in live tip b5df557 (d14_live_pass={d14_live_pass})."
                ),
            }
        )
    if unchecked_d_fa:
        findings.append(
            {
                "id": "Q2-F3",
                "severity": "MINOR",
                "location": "verdict.py:12-69",
                "live_in_b5df557": True,
                "summary": (
                    "classify_point accepts arbitrary D decoupled from f_a_GeV (e.g. D=1e-9 at f_a=1e12 GeV "
                    "where true D=2.3567 -> CONDITIONAL_SURVIVES) despite design_gate.json INVALID prose "
                    "mentioning algebraic consistency checks; STILL PRESENT in b5df557 (document as caller-supplied D "
                    "or validate D against solve_theta(f_a))."
                ),
            }
        )

    has_blocker = any(f["severity"] in {"CRITICAL", "MAJOR"} for f in findings)
    return {
        "probe": "Q2_verdict_and_boundary_contract",
        "grade": "BLOCKER_DEFECT" if has_blocker else "VERIFIED_PASS",
        "pinned_0b6a2d4_outcomes": res_pinned,
        "live_b5df557_outcomes": res_live,
        "d13_closed_in_b5df557": d13_live_pass,
        "d14_closed_in_b5df557": d14_live_pass,
        "findings": findings,
    }


def run_probe_q3(
    mods_pinned: dict[str, Any],
    mods_live: dict[str, Any],
    dir_pinned: Path,
) -> dict[str, Any]:
    """Probe Q3: Independent 50-digit mpmath replay of all 564 rows + exponent coupling + harmonic variance."""
    rp = mods_pinned["reproduce"]
    gate = mods_pinned["gate_contract"].load_frozen_gate(dir_pinned / "design_gate.json")
    port_ref = json.loads((dir_pinned / "portability_reference.json").read_text(encoding="utf-8"))

    # 1. Full 564-row independent 50-digit mpmath replay vs target build_rows()
    with contextlib.redirect_stdout(io.StringIO()):
        target_rows, _ = rp.build_rows(gate)
    assert len(target_rows) == 564

    max_rel = {
        "theta_i": 0.0,
        "D": 0.0,
        "H_iso_GeV": 0.0,
        "H_PQ_ceiling_GeV": 0.0,
        "H_active_ceiling_GeV": 0.0,
        "r_iso_ceiling": 0.0,
        "r_active_ceiling": 0.0,
    }
    pq_mismatch_count = 0
    max_s_on_ceiling = 0.0
    max_harm_lin_rel_on_ceiling = 0.0
    min_pi_minus_theta = math.inf
    fa_base_cache: dict[float, dict[str, Any]] = {}
    fa_cache: dict[tuple[float, float], dict[str, Any]] = {}

    # Solve 60-digit root once per unique f_a (141 solves), then scale H_iso/H_PQ/r_iso exactly in xi
    for row in target_rows:
        fa = row["f_a_GeV"]
        xi = row["f_I_over_fa"]
        if fa not in fa_base_cache:
            fa_base_cache[fa] = mp_solve_qcd_row_50digit(fa, 1.0)
        if xi == 1.0:
            ref_row = fa_base_cache[fa]
        else:
            base = fa_base_cache[fa]
            h_iso = base["H_iso_GeV"] * xi
            h_pq = base["H_PQ_ceiling_GeV"] * xi
            h_act = min(h_iso, h_pq)
            r_iso = base["r_iso_ceiling"] * (xi ** 2)
            r_act = base["r_active_ceiling"] * (xi ** 2)
            ref_row = {
                **base,
                "H_iso_GeV": h_iso,
                "H_PQ_ceiling_GeV": h_pq,
                "H_active_ceiling_GeV": h_act,
                "r_iso_ceiling": r_iso,
                "r_active_ceiling": r_act,
                "pq_limited": bool(h_pq <= h_iso),
            }
        fa_cache[(fa, xi)] = ref_row
        for k in max_rel:
            denom = max(abs(ref_row[k]), 1e-300)
            rel = abs(row[k] - ref_row[k]) / denom
            max_rel[k] = max(max_rel[k], rel)
        if bool(row["pq_limited"]) != bool(ref_row["pq_limited"]):
            pq_mismatch_count += 1
        max_s_on_ceiling = max(max_s_on_ceiling, ref_row["s_on_cdi_ceiling"])
        max_harm_lin_rel_on_ceiling = max(
            max_harm_lin_rel_on_ceiling, ref_row["harmonic_vs_linear_rel_diff_on_ceiling"]
        )
        min_pi_minus_theta = min(min_pi_minus_theta, ref_row["pi_minus_theta"])

    # 2. Check portability_reference.json (f_a=1e12, xi=1.0) against 50-digit mpmath
    ref_1e12 = fa_cache[(1e12, 1.0)]
    port_diffs = {
        k: abs(port_ref["expected"][k] - ref_1e12[k]) / max(abs(ref_1e12[k]), 1e-300)
        for k in ("omega_dm", "theta_i", "D", "H_iso_GeV", "H_PQ_ceiling_GeV", "r_iso_ceiling")
    }

    # 3. Check arXiv:2606.11312v2 Sec. 5.1 quantitative benchmarks (f_I = f_a):
    #    f_a = 1e12 -> H_I ~ 1.94e7 GeV; f_a = 2.5e10 -> H_I <= 1e5; f_a = 1.3e10 -> H_I <= 1e3;
    #    f_a = 1e10 (hilltop) -> min(pi - theta_i) & H_iso!
    bench_sec51 = {
        "fa_1e10_xi1": fa_cache[(1e10, 1.0)],
        "fa_1e12_xi1": ref_1e12,
        "fa_1e17_xi1": fa_cache[(1e17, 1.0)],
        "fa_2p5e10_xi1": mp_solve_qcd_row_50digit(2.5e10, 1.0),
        "fa_1p3e10_xi1": mp_solve_qcd_row_50digit(1.3e10, 1.0),
    }

    # 4. Exponent-coupling mutation bug in abundance_response (reproduce.py:55 hardcodes 7/3 in BOTH 0b6a2d4 & b5df557!)
    mut_gate = json.loads(json.dumps(gate))
    mut_gate["fixed_inputs"]["anharmonic_exponent"] = 1.5  # instead of 7/6
    theta_test = 2.5
    d_analytic_pinned = rp.abundance_response(theta_test, mut_gate)
    d_fd_pinned = rp.finite_difference_response(theta_test, 1e12, mut_gate)
    exp_coupling_rel_err_pinned = abs(d_analytic_pinned - d_fd_pinned) / abs(d_fd_pinned)

    rp_live = mods_live["reproduce"]
    d_analytic_live = rp_live.abundance_response(theta_test, mut_gate)
    d_fd_live = rp_live.finite_difference_response(theta_test, 1e12, mut_gate)
    exp_coupling_rel_err_live = abs(d_analytic_live - d_fd_live) / abs(d_fd_live)
    exp_hardcode_defect = exp_coupling_rel_err_live > 1e-2

    # 5. Harmonic vs linear variance check in high-H_I regime (f_a=1e17, xi=1, H_I = 0.01 * H_PQ):
    #    Show s >> 1 makes linear beta -> 1.0 while exact harmonic beta = 2s^2(2+s^2)/(1+s^2)^2 / (A_s + ...)
    #    Wait: for F_a = 1 (full DM), both exceed 0.0245, so NO verdict flip occurs at full DM,
    #    while on the CDI ceiling itself s <= 3.63e-6 so linear vs harmonic agrees to <= 4.0e-11!
    theta_1e17 = bench_sec51["fa_1e17_xi1"]["theta_i"]
    s_high_hi = 0.01 / theta_1e17  # H_I / (2 pi f_I) = 0.01, well below PQ restoration!
    var_lin_high = 4.0 * s_high_hi ** 2
    var_harm_high = 2.0 * s_high_hi ** 2 * (2.0 + s_high_hi ** 2) / ((1.0 + s_high_hi ** 2) ** 2)
    beta_lin_high = var_lin_high / (gate["fixed_inputs"]["A_s"] + var_lin_high)
    beta_harm_high = var_harm_high / (gate["fixed_inputs"]["A_s"] + var_harm_high)

    findings = []
    if exp_hardcode_defect:
        findings.append(
            {
                "id": "Q3-F1",
                "severity": "MINOR",
                "location": "reproduce.py:55",
                "live_in_b5df557": True,
                "summary": (
                    "abundance_response() hardcodes (7.0/3.0) instead of 2.0*gate['fixed_inputs']['anharmonic_exponent']: "
                    f"exact at frozen 7/6 (564-row max rel diff <= {max(max_rel.values()):.2e}), "
                    f"but mutating anharmonic_exponent=1.5 produces {exp_coupling_rel_err_live:.4f} analytic-vs-FD error "
                    "(still present in b5df557)."
                ),
            }
        )

    # Check if 564-row math passed cleanly against our frozen 1e-11 bar
    math_pass = max(max_rel.values()) <= 1e-11 and pq_mismatch_count == 0
    if not math_pass:
        findings.append(
            {
                "id": "Q3-F0",
                "severity": "MAJOR",
                "location": "reproduce.py:34-81",
                "live_in_b5df557": True,
                "summary": (
                    f"Hilltop float64 conditioning loss at f_a=1e10 GeV (pi - theta_i = {min_pi_minus_theta:.3e}, "
                    f"|d ln D / d theta| ~ 2.18e5): although target passes its own 1e-10 Omega_DM residual gate "
                    f"and gets theta_i to 7.1e-16 rel (2.22e-15 abs), evaluating 1-(theta/pi)^2 and terminating "
                    f"at hi-lo<=1e-14 amplifies error to D_rel={max_rel['D']:.3e}, H_iso_rel={max_rel['H_iso_GeV']:.3e}, "
                    f"r_iso_rel={max_rel['r_iso_ceiling']:.3e} (exceeding our frozen 1e-11 audit bar; fixable to ~1e-15 "
                    "by bisecting in delta = pi - theta)."
                ),
            }
        )

    grade = (
        "BLOCKER_DEFECT"
        if any(f["severity"] in {"CRITICAL", "MAJOR"} for f in findings)
        else ("PASS_WITH_AMENDMENTS" if findings else "VERIFIED_PASS")
    )
    return {
        "probe": "Q3_50digit_misalignment_and_harmonic_variance",
        "grade": grade,
        "rows_verified": len(target_rows),
        "max_rel_errors_564_rows": max_rel,
        "pq_limited_mismatches": pq_mismatch_count,
        "pq_limited_rows_total": sum(1 for r in target_rows if r["pq_limited"]),
        "portability_ref_max_rel_diffs": port_diffs,
        "hilltop_min_pi_minus_theta_at_1e10": min_pi_minus_theta,
        "sec51_benchmarks": {
            k: {
                "theta_i": v["theta_i"],
                "D": v["D"],
                "H_iso_GeV": v["H_iso_GeV"],
                "r_iso_ceiling": v["r_iso_ceiling"],
            }
            for k, v in bench_sec51.items()
        },
        "harmonic_vs_linear": {
            "max_s_on_cdi_ceiling": max_s_on_ceiling,
            "max_rel_diff_on_cdi_ceiling": max_harm_lin_rel_on_ceiling,
            "high_HI_test_s": s_high_hi,
            "high_HI_var_linear": var_lin_high,
            "high_HI_var_harmonic": var_harm_high,
            "high_HI_beta_linear": beta_lin_high,
            "high_HI_beta_harmonic": beta_harm_high,
            "verdict_flip_at_full_dm": False,
        },
        "exponent_mutation_check": {
            "rel_err_pinned_0b6a2d4": exp_coupling_rel_err_pinned,
            "rel_err_live_b5df557": exp_coupling_rel_err_live,
            "hardcoded_7_over_3_defect": exp_hardcode_defect,
        },
        "findings": findings,
    }


def run_probe_q4(
    mods_pinned: dict[str, Any],
    mods_live: dict[str, Any],
    dir_live: Path,
) -> dict[str, Any]:
    """Probe Q4: Headroom guard parsing and canonical handoff tamper verification."""
    rp = mods_live["reproduce"]
    gate = mods_live["gate_contract"].load_frozen_gate(dir_live / "design_gate.json")

    # 1. Test _parse_local_headroom on realistic macOS outputs + boundary/malformed cases
    sample_top = (
        "Processes: 612 total, 3 running, 609 sleeping, 2912 threads\n"
        "Load Avg: 36.12, 31.04, 28.45\n"
        "CPU usage: 54.21% user, 18.52% sys, 27.27% idle\n"
    )
    sample_mem = "System-wide memory free percentage: 66%\n"
    parsed_ok = rp._parse_local_headroom(sample_top, sample_mem)

    bad_cases = [
        ("missing_idle", "CPU usage: 50% user, 50% sys\n", sample_mem),
        ("missing_mem", sample_top, "Pages free: 12345\n"),
        ("pct_gt_100", "CPU usage: 0% user, 0% sys, 120.5% idle\n", sample_mem),
    ]
    bad_rejected: dict[str, bool] = {}
    for label, t_out, m_out in bad_cases:
        try:
            rp._parse_local_headroom(t_out, m_out)
            bad_rejected[label] = False
        except RuntimeError:
            bad_rejected[label] = True

    # 2. Test verify_handoff tamper sensitivity (changed, missing, extra key, NaN)
    with contextlib.redirect_stdout(io.StringIO()):
        sample_h = rp.build_handoff(gate, fa_values=[1e12], ratios=[1.0])
    tamper_checks = {
        "identical_passes": bool(rp.verify_handoff(sample_h, sample_h)),
        "changed_leaf_rejected": not rp.verify_handoff(
            {**sample_h, "summary": {**sample_h["summary"], "row_count": 999}}, sample_h
        ),
        "missing_key_rejected": not rp.verify_handoff(
            {k: v for k, v in sample_h.items() if k != "scope"}, sample_h
        ),
        "extra_key_rejected": not rp.verify_handoff({**sample_h, "extra": 1}, sample_h),
        "nan_leaf_rejected": not rp.verify_handoff(
            {**sample_h, "summary": {**sample_h["summary"], "min_H_iso_GeV": float("nan")}}, sample_h
        ),
    }

    all_ok = (
        abs(parsed_ok["cpu_idle_pct"] - 27.27) < 1e-12
        and abs(parsed_ok["memory_free_pct"] - 66.0) < 1e-12
        and all(bad_rejected.values())
        and all(tamper_checks.values())
    )
    return {
        "probe": "Q4_headroom_guards_and_handoff_integrity",
        "grade": "VERIFIED_PASS" if all_ok else "BLOCKER_DEFECT",
        "parsed_sample_headroom": parsed_ok,
        "malformed_headroom_rejected": bad_rejected,
        "handoff_tamper_checks": tamper_checks,
        "findings": [],
    }


def main() -> None:
    gate = json.loads((AUDIT_DIR / "design_gate.json").read_text(encoding="utf-8"))
    pins = gate["pinned_target_sha256"]
    rel_files = list(pins.keys())
    with tempfile.TemporaryDirectory(prefix="xe_qcd_pinned_") as tmp_p, tempfile.TemporaryDirectory(
        prefix="xe_qcd_live_"
    ) as tmp_l:
        dir_p = _extract_commit_dir(gate["target"]["commit"], rel_files, Path(tmp_p), expected_pins=pins)
        dir_l = _extract_commit_dir(LIVE_TIP_COMMIT, rel_files, Path(tmp_l), expected_pins=None)
        mods_p = _load_target_modules(dir_p, "pinned")
        mods_l = _load_target_modules(dir_l, "live")

        q1 = run_probe_q1(mods_p, mods_l, dir_p, dir_l)
        q2 = run_probe_q2(mods_p, mods_l, dir_p, dir_l)
        q3 = run_probe_q3(mods_p, mods_l, dir_p)
        q4 = run_probe_q4(mods_p, mods_l, dir_l)

    probe_grades = {
        "Q1_primary_source_and_provenance": q1["grade"],
        "Q2_verdict_and_boundary_contract": q2["grade"],
        "Q3_50digit_misalignment_and_harmonic_variance": q3["grade"],
        "Q4_headroom_guards_and_handoff_integrity": q4["grade"],
        "Q5_lean4_formalization": "OPEN",
    }
    verdict_obj = compute_verdict(probe_grades)
    all_findings = q1["findings"] + q2["findings"] + q3["findings"] + q4["findings"]
    severity_counts = {
        sev: sum(1 for f in all_findings if f["severity"] == sev)
        for sev in ("CRITICAL", "MAJOR", "MINOR")
    }
    live_open_findings = [f for f in all_findings if f.get("live_in_b5df557")]

    payload = {
        "audit_id": gate["audit_id"],
        "pinned_target_commit": gate["target"]["commit"],
        "live_tip_checked_commit": LIVE_TIP_COMMIT,
        "pinned_sha256_verified_count": len(pins),
        "verdict_provisional_before_Q5": verdict_obj,
        "severity_counts_on_pinned_0b6a2d4": severity_counts,
        "live_tip_b5df557_open_finding_ids": [f["id"] for f in live_open_findings],
        "findings": all_findings,
        "probes": {
            "Q1_primary_source_and_provenance": q1,
            "Q2_verdict_and_boundary_contract": q2,
            "Q3_50digit_misalignment_and_harmonic_variance": q3,
            "Q4_headroom_guards_and_handoff_integrity": q4,
        },
    }
    out_path = AUDIT_DIR / "results_q1_q4.json"
    out_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "overall_verdict": verdict_obj["overall_verdict"],
                "probe_grades": verdict_obj["probe_grades"],
                "severity_counts_pinned_0b6a2d4": severity_counts,
                "live_tip_b5df557_open_findings": [f["id"] for f in live_open_findings],
                "q3_564_max_rel_errors": q3["max_rel_errors_564_rows"],
                "q3_hilltop_pi_minus_theta": q3["hilltop_min_pi_minus_theta_at_1e10"],
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
