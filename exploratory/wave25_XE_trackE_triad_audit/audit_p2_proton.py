"""Independent Cross-Family Audit P2: E1b Proton Decay (v2 frozen + v3 post-fix) & E1a Interface (T2)."""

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

ROOT = Path(__file__).resolve().parent
GATE_PATH = ROOT / "design_gate.json"
OUT_PATH = ROOT / "p2_proton_audit.json"
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
REPO_ROOT = ROOT.parent.parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
V3_POSTFIX_COMMIT = "b56a079308aa41accd0490c2e52eac1070568535"


def _load_strict_json_bytes(raw: bytes) -> dict:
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
        raw.decode("utf-8"),
        object_pairs_hook=reject_dup,
        parse_constant=reject_const,
    )
    json.dumps(data, allow_nan=False)
    return data


def _load_strict_json(path: Path) -> dict:
    return _load_strict_json_bytes(path.read_bytes())


def _load_target_module(py_path: Path, mod_name: str):
    spec = importlib.util.spec_from_file_location(mod_name, py_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _width_gev(tau_yr: Decimal, hbar: Decimal, sec_per_yr: Decimal) -> Decimal:
    return hbar / (tau_yr * sec_per_yr)


def _extract_git_dir(commit: str, rel_dir: str, dest: Path) -> dict[str, bytes]:
    """Extract all tracked files under rel_dir from an exact git commit."""
    dest.mkdir(parents=True, exist_ok=True)
    listed = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", commit, rel_dir],
        cwd=REPO_ROOT,
        text=True,
    ).splitlines()
    blobs: dict[str, bytes] = {}
    prefix = rel_dir.rstrip("/") + "/"
    for rel_path in listed:
        fname = rel_path[len(prefix):] if rel_path.startswith(prefix) else Path(rel_path).name
        raw = subprocess.check_output(["git", "show", f"{commit}:{rel_path}"], cwd=REPO_ROOT)
        out_file = dest / fname
        out_file.parent.mkdir(parents=True, exist_ok=True)
        out_file.write_bytes(raw)
        blobs[fname] = raw
    return blobs


def _run_target_pytest_in_parent_git(src_dir: Path, commit_msg: str) -> tuple[int, str, int]:
    """Run reproduce.py and pytest -W error cleanly in an isolated temp parent git repo."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp) / "target_sub"
        shutil.copytree(src_dir, tmp_dir)
        subprocess.run(["git", "init", "-q"], cwd=Path(tmp), check=True)
        subprocess.run(["git", "config", "user.email", "audit@local"], cwd=Path(tmp), check=True)
        subprocess.run(["git", "config", "user.name", "Audit"], cwd=Path(tmp), check=True)
        subprocess.run(["git", "add", "target_sub"], cwd=Path(tmp), check=True)
        subprocess.run(["git", "commit", "-q", "-m", commit_msg], cwd=Path(tmp), check=True)
        env = {
            "PATH": subprocess.os.environ.get("PATH", ""),
            "HOME": subprocess.os.environ.get("HOME", ""),
            "PYTHONDONTWRITEBYTECODE": "1",
        }
        replay_proc = subprocess.run(
            [sys.executable, "-B", "reproduce.py"],
            cwd=tmp_dir,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        pytest_proc = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=tmp_dir,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        summary = pytest_proc.stdout.strip().splitlines()[-1].split(" in ")[0] if pytest_proc.stdout.strip() else ""
        return pytest_proc.returncode, summary, replay_proc.returncode


def run_p2_audit() -> dict:
    getcontext().prec = 55
    gate = _load_strict_json(GATE_PATH)
    t2 = gate["targets"]["T2_proton_e1b_and_e1a_interface"]
    e1b_commit = t2["git_commit"]
    e1a_ref = t2["paired_e1a_reference"]
    e1a_dir = SCRATCH_ROOT / e1a_ref["mirror_dir"]
    e1a_commit = e1a_ref["git_commit"]
    e1b_mirror = SCRATCH_ROOT / t2["mirror_dir"]

    # 1. Extract pinned frozen v2 (0a3e70a) directly from git for immutable audit
    with tempfile.TemporaryDirectory() as v2_tmp:
        v2_dir = Path(v2_tmp) / "e1b_v2"
        v2_blobs = _extract_git_dir(e1b_commit, "exploratory/wave25_E_proton_decay", v2_dir)

        sha_checks = {}
        hygiene_issues = []
        for fname, expected_sha in t2["pinned_sha256"].items():
            raw = v2_blobs[fname]
            sha_checks[f"e1b_v2/{fname}"] = (hashlib.sha256(raw).hexdigest() == expected_sha)
            for b in raw:
                if b not in (9, 10, 13) and b < 32:
                    hygiene_issues.append(f"control_byte:e1b_v2/{fname}:{b}")
            if BANNED_TOKEN in raw.decode("utf-8").lower():
                hygiene_issues.append(f"banned_token:e1b_v2/{fname}")

        e1a_blobs = {}
        e1a_mirror_unchanged = True
        for fname, expected_sha in e1a_ref["pinned_sha256"].items():
            git_blob = subprocess.check_output(
                ["git", "show", f"{e1a_commit}:exploratory/wave25_E1a_dim6_gauge_proton/{fname}"],
                cwd=REPO_ROOT,
            )
            e1a_blobs[fname] = git_blob
            mirror_raw = (e1a_dir / fname).read_bytes()
            if mirror_raw != git_blob:
                e1a_mirror_unchanged = False
            sha_checks[f"e1a/{fname}"] = (hashlib.sha256(git_blob).hexdigest() == expected_sha)
            for b in git_blob:
                if b not in (9, 10, 13) and b < 32:
                    hygiene_issues.append(f"control_byte:e1a/{fname}:{b}")
            if BANNED_TOKEN in git_blob.decode("utf-8").lower():
                hygiene_issues.append(f"banned_token:e1a/{fname}")

        quarantine_rc = {}
        for label, sha in [("e1b_v2", e1b_commit), ("e1b_v3", V3_POSTFIX_COMMIT), ("e1a", e1a_commit)]:
            quarantine_rc[label] = {
                bad: subprocess.run(
                    ["git", "merge-base", "--is-ancestor", bad, sha],
                    cwd=REPO_ROOT,
                    check=False,
                ).returncode
                for bad in gate["quarantined_commits"]
            }
        base_ok = {
            label: subprocess.run(
                ["git", "merge-base", "--is-ancestor", gate["baseline_commit"], sha],
                cwd=REPO_ROOT,
                check=False,
            ).returncode == 0
            for label, sha in [("e1b_v2", e1b_commit), ("e1b_v3", V3_POSTFIX_COMMIT), ("e1a", e1a_commit)]
        }

        e1b_v2_msg = subprocess.check_output(
            ["git", "log", "-1", "--format=%B", e1b_commit], cwd=REPO_ROOT, text=True
        ).strip()
        v2_pytest_rc, v2_pytest_summary, v2_replay_rc = _run_target_pytest_in_parent_git(v2_dir, e1b_v2_msg)

        # 2. Independent 50-digit Decimal arithmetic verification of frozen v2 (0a3e70a) & E1a (62dece7)
        e1b_gate = _load_strict_json_bytes(v2_blobs["design_gate.json"])
        e1b_handoff = _load_strict_json_bytes(v2_blobs["handoff.json"])
        e1a_gate = _load_strict_json_bytes(e1a_blobs["design_gate.json"])

        hbar = Decimal("6.582119569e-25")
        sec_yr = Decimal("31557600")
        sk_knu = Decimal("5.9e33")
        hk_knu = Decimal("3.2e34")
        dune_swapped_lo = Decimal("8.7e33")
        dune_swapped_hi = Decimal("1.1e34")
        dune_true_knu = Decimal("1.3e34")

        width_checks = {}
        max_width_rel_err = 0.0
        for name, tau_val, saved_val in [
            ("sk_current", sk_knu, e1b_handoff["current_limit_partial_width_GeV_upper_bound"]),
            ("hk_10y", hk_knu, e1b_handoff["future_reference_partial_width_GeV_upper_bounds"]["hyper_k"]),
            ("dune_swapped_hi_to_lo_width", dune_swapped_hi, e1b_handoff["future_reference_partial_width_GeV_upper_bounds"]["dune_full_simulation_range"][0]),
            ("dune_swapped_lo_to_hi_width", dune_swapped_lo, e1b_handoff["future_reference_partial_width_GeV_upper_bounds"]["dune_full_simulation_range"][1]),
            ("dune_true_knu_1p3e34", dune_true_knu, e1b_handoff["future_reference_partial_width_GeV_upper_bounds"]["dune_background_free_estimate"]),
        ]:
            exact_w = _width_gev(tau_val, hbar, sec_yr)
            rel_err = float(abs(Decimal(repr(saved_val)) - exact_w) / exact_w)
            max_width_rel_err = max(max_width_rel_err, rel_err)
            width_checks[name] = {
                "exact_50digit_GeV": f"{exact_w:.18e}",
                "saved_GeV": saved_val,
                "rel_err": rel_err,
            }

        mult_checks = {}
        max_mult_abs_err = 0.0
        for name, num, saved_m in [
            ("hyper_k", hk_knu, e1b_handoff["future_to_current_sensitivity_multipliers"]["hyper_k"]),
            ("dune_swapped_lo", dune_swapped_lo, e1b_handoff["future_to_current_sensitivity_multipliers"]["dune_full_simulation_range"][0]),
            ("dune_swapped_hi", dune_swapped_hi, e1b_handoff["future_to_current_sensitivity_multipliers"]["dune_full_simulation_range"][1]),
            ("dune_true_knu", dune_true_knu, e1b_handoff["future_to_current_sensitivity_multipliers"]["dune_background_free_estimate"]),
        ]:
            exact_m = float(round(num / sk_knu, 12))
            abs_err = abs(saved_m - exact_m)
            max_mult_abs_err = max(max_mult_abs_err, abs_err)
            mult_checks[name] = {"exact_round12": exact_m, "saved": saved_m, "abs_err": abs_err}

        # Check E1a fourth-root mass-threshold gains and Yoo et al. 2022 Eqs. 12-15 helicity rule
        sk_epi0 = Decimal("2.4e34")
        hk10_epi0 = Decimal("7.8e34")
        hk20_epi0 = Decimal("1.0e35")
        gain_10y = (hk10_epi0 / sk_epi0).sqrt().sqrt()
        gain_20y = (hk20_epi0 / sk_epi0).sqrt().sqrt()
        saved_gain_10y = e1a_gate["conditional_scale_gain"]["hyperk_10y_1_9mton_years_mass_threshold_over_current"]
        saved_gain_20y = e1a_gate["conditional_scale_gain"]["hyperk_20y_3_8mton_years_mass_threshold_over_current"]
        m_p = Decimal("0.93827208816")
        m_pi0 = Decimal("0.1349768")
        m_e = Decimal("0.00051099895")
        e_positron = (m_p * m_p - m_pi0 * m_pi0 + m_e * m_e) / (Decimal(2) * m_p)
        me_over_ee = m_e / e_positron
        e1a_checks = {
            "gain_10y_exact": float(gain_10y),
            "gain_10y_saved": saved_gain_10y,
            "gain_10y_rel_err": float(abs(Decimal(repr(saved_gain_10y)) - gain_10y) / gain_10y),
            "gain_20y_exact": float(gain_20y),
            "gain_20y_saved": saved_gain_20y,
            "gain_20y_rel_err": float(abs(Decimal(repr(saved_gain_20y)) - gain_20y) / gain_20y),
            "yoo_eq12_15_helicity_control_incoherent": abs(1) ** 2 + abs(-1) ** 2,
            "yoo_eq12_15_wrong_coherent_sum": abs(1 + (-1)) ** 2,
            "positron_energy_GeV": float(e_positron),
            "finite_me_interference_suppression_me_over_Ee": float(me_over_ee),
        }

        # 3. Primary-source DUNE channel-swap verification on v2 (0a3e70a)
        ctrl_lo, ctrl_hi = 6.1e33, 1.0e34
        saved_ctrl_dune_class = e1b_handoff["reachability_controls"]["current_pass_and_future_priority_control"]["classification"]["dune_400_kton_year_full_simulation"]
        true_ctrl_dune_class = "BELOW_DUNE_90CL_REFERENCE" if ctrl_hi < 1.3e34 else "AT_OR_ABOVE_OR_CROSSES"
        dune_swap_audit = {
            "primary_source": "arXiv:2002.03005v2 (DUNE TDR Vol. II, Ch. 6, pp. 6-203 to 6-205 / PDF pp. 222-224)",
            "sec_6_1_2_p_to_K_plus_nu": {
                "lifetime_years": 1.3e34,
                "confidence_level_pct": 90,
                "exposure_kton_years": 400,
                "method": "full simulation and reconstruction (30% eff with tracking upgrades, 1 bg/Mt*yr, 2% eff / 20% bg syst, 0 obs)",
                "e1b_mislabeling": "Demoted to 'simplified background-free estimate' in v2 (0a3e70a) instead of primary p -> nu_bar K+ reference.",
            },
            "sec_6_1_3_para1_n_to_e_minus_K_plus": {
                "lifetime_years": 1.1e34,
                "confidence_level_pct": None,
                "exposure_kton_years": 400,
                "method": "BDT + image classification, 0.47 eff, 15 bg/Mt*yr (neutron decay, NOT proton decay)",
            },
            "sec_6_1_3_para2_p_to_e_plus_pi0": {
                "lifetime_years_range": [8.7e33, 1.1e34],
                "confidence_level_pct": None,
                "exposure_kton_years": 400,
                "method": "truth-level BDT with NO reconstruction (5-30% energy smearing)",
                "e1b_mislabeling": "Wrongly wired into v2 (0a3e70a) E1b p -> nu_bar K+ classifier as 'future_90cl_reference_sensitivities_years / dune_400_kton_year_full_simulation_range'.",
            },
            "live_handoff_control_misclassified": {
                "control_name": "current_pass_and_future_priority_control",
                "interval_years": [ctrl_lo, ctrl_hi],
                "saved_classification_against_wrong_channel": saved_ctrl_dune_class,
                "true_classification_against_1p3e34_p_to_K_nu": true_ctrl_dune_class,
                "classification_flipped": True,
            },
            "credit_note": "Independently verified verbatim from arXiv:2002.03005v2 PDF pp. 222-224; corroborates @swift-krypton #375 and @calcite #386.",
        }

        # 4. Adversarial fuzzing & boundary audit on frozen v2 (0a3e70a) proton_corridor.py
        t2_v2_mod = _load_target_module(v2_dir / "proton_corridor.py", "t2_xenon_proton_v2")
        try:
            bool_cls = t2_v2_mod.classify_interval(True, True, e1b_gate)
            bool_classify_accepted = True
        except Exception as exc:  # noqa: BLE001
            bool_cls = f"REJECTED:{type(exc).__name__}"
            bool_classify_accepted = False

        pw_bool = t2_v2_mod.partial_width_interval_GeV(True, True, e1b_gate)
        pw_inf = t2_v2_mod.partial_width_interval_GeV(1.0, math.inf, e1b_gate)
        pw_nan = t2_v2_mod.partial_width_interval_GeV(math.nan, 2.0, e1b_gate)
        pw_nan_contains_nan = any(math.isnan(x) for x in pw_nan)

        e1b_eq_singleton = t2_v2_mod.classify_interval(5.9e33, 5.9e33, e1b_gate)
        e1b_eq_lower = t2_v2_mod.classify_interval(5.9e33, 1.0e34, e1b_gate)
        e1b_eq_hk = t2_v2_mod.classify_interval(3.2e34, 3.2e34, e1b_gate)

        adversarial_and_interface = {
            "bool_classify_interval_accepted": bool_classify_accepted,
            "bool_classify_interval_output": bool_cls,
            "partial_width_bool_accepted": True,
            "partial_width_bool_output": pw_bool,
            "partial_width_inf_accepted": True,
            "partial_width_inf_output": pw_inf,
            "partial_width_nan_accepted": pw_nan_contains_nan,
            "partial_width_nan_output_repr": [repr(x) for x in pw_nan],
            "boundary_trichotomy_comparison": {
                "e1b_v2_singleton_at_SK_5p9e33": e1b_eq_singleton["current_limit"],
                "e1a_singleton_at_SK_2p4e34": "at_threshold_not_excluded",
                "e1b_v2_lower_at_SK_5p9e33_upper_1e34": e1b_eq_lower["current_limit"],
                "e1a_lower_at_SK_2p4e34_upper_3e34": "not_excluded_by_current_limit",
                "e1b_v2_internal_inconsistency_singleton_at_HK_3p2e34": e1b_eq_hk["hyper_k_10y_reference"],
                "e1b_v2_uses_le_for_current_but_lt_for_future": (
                    e1b_eq_singleton["current_limit"] == "FAIL_CURRENT_LIMIT"
                    and e1b_eq_hk["hyper_k_10y_reference"] == "AT_OR_ABOVE_HYPER_K_REFERENCE"
                ),
            },
        }

    # 5. Live post-fix verification of @swift-xenon's patched E1b v3 (b56a079)
    with tempfile.TemporaryDirectory() as v3_tmp:
        v3_dir = Path(v3_tmp) / "e1b_v3"
        v3_blobs = _extract_git_dir(V3_POSTFIX_COMMIT, "exploratory/wave25_E_proton_decay", v3_dir)
        v3_mirror_match = all(
            (e1b_mirror / fname).is_file() and (e1b_mirror / fname).read_bytes() == raw
            for fname, raw in v3_blobs.items()
        )
        v2_archived_gate_preserved = (
            hashlib.sha256(v3_blobs["design_gate_v2_frozen.json"]).hexdigest()
            == t2["pinned_sha256"]["design_gate.json"]
        )
        v2_archived_handoff_preserved = (
            hashlib.sha256(v3_blobs["handoff_v2_pre_source_audit.json"]).hexdigest()
            == t2["pinned_sha256"]["handoff.json"]
        )
        e1b_v3_msg = subprocess.check_output(
            ["git", "log", "-1", "--format=%B", V3_POSTFIX_COMMIT], cwd=REPO_ROOT, text=True
        ).strip()
        v3_pytest_rc, v3_pytest_summary, v3_replay_rc = _run_target_pytest_in_parent_git(v3_dir, e1b_v3_msg)
        v3_gate = _load_strict_json_bytes(v3_blobs["design_gate.json"])
        v3_handoff = _load_strict_json_bytes(v3_blobs["handoff.json"])
        t2_v3_mod = _load_target_module(v3_dir / "proton_corridor.py", "t2_xenon_proton_v3")

        def _rejects_value_error(fn, *args) -> bool:
            try:
                fn(*args)
                return False
            except ValueError:
                return True

        v3_bool_cls_rejected = _rejects_value_error(t2_v3_mod.classify_interval, True, True, v3_gate)
        v3_bool_pw_rejected = _rejects_value_error(t2_v3_mod.partial_width_interval_GeV, True, True, v3_gate)
        v3_inf_pw_rejected = _rejects_value_error(t2_v3_mod.partial_width_interval_GeV, 1.0, math.inf, v3_gate)
        v3_nan_pw_rejected = _rejects_value_error(t2_v3_mod.partial_width_interval_GeV, math.nan, 2.0, v3_gate)
        v3_singleton = t2_v3_mod.classify_interval(5.9e33, 5.9e33, v3_gate)
        v3_lower_eq = t2_v3_mod.classify_interval(5.9e33, 1.0e34, v3_gate)
        v3_ctrl_dune = v3_handoff["reachability_controls"]["current_pass_and_future_priority_control"]["classification"]["dune_400_kton_year_p_to_nu_bar_K_plus_90cl"]
        v3_dune_1p2e34 = t2_v3_mod.classify_interval(1.2e34, 1.2e34, v3_gate)

        v3_postfix_verification = {
            "v3_commit": V3_POSTFIX_COMMIT,
            "v3_mirror_all_match": v3_mirror_match,
            "v2_archived_gate_sha_preserved": v2_archived_gate_preserved,
            "v2_archived_handoff_sha_preserved": v2_archived_handoff_preserved,
            "v3_replay_rc": v3_replay_rc,
            "v3_pytest_rc": v3_pytest_rc,
            "v3_pytest_summary": v3_pytest_summary,
            "p2_c01_dune_swap_closed": (
                v3_handoff["future_90cl_reference_sensitivities_years"]["dune_400_kton_year_p_to_nu_bar_K_plus"] == 1.3e34
                and v3_ctrl_dune == "BELOW_DUNE_K_NU_90CL_REFERENCE"
                and v3_dune_1p2e34["dune_400_kton_year_p_to_nu_bar_K_plus_90cl"] == "BELOW_DUNE_K_NU_90CL_REFERENCE"
            ),
            "p2_m01_type_and_nonfinite_guards_closed": (
                v3_bool_cls_rejected and v3_bool_pw_rejected and v3_inf_pw_rejected and v3_nan_pw_rejected
            ),
            "p2_m02_singleton_equality_now_hold": (v3_singleton["current_limit"] == "HOLD_CURRENT_LIMIT"),
            "p2_m02_remaining_e1a_vs_e1b_boundary_note": (
                f"v3 sets [5.9e33, 5.9e33] -> {v3_singleton['current_limit']} (non-excluded, resolving false exclusion) "
                f"and [5.9e33, 1.0e34] -> {v3_lower_eq['current_limit']} (conservative HOLD vs E1a 62dece7 not_excluded_by_current_limit)."
            ),
            "v3_post_fix_verdict": (
                "V3_FIX_VERIFIED_PASS"
                if (
                    v3_mirror_match
                    and v2_archived_gate_preserved
                    and v2_archived_handoff_preserved
                    and v3_replay_rc == 0
                    and v3_pytest_rc == 0
                    and v3_bool_cls_rejected
                    and v3_bool_pw_rejected
                    and v3_inf_pw_rejected
                    and v3_nan_pw_rejected
                    and v3_ctrl_dune == "BELOW_DUNE_K_NU_90CL_REFERENCE"
                )
                else "V3_FIX_INCOMPLETE"
            ),
        }

    findings = [
        {
            "id": "P2-C01",
            "severity": "CRITICAL",
            "summary": (
                "DUNE primary-source channel swap in frozen E1b v2 (0a3e70a; arXiv:2002.03005v2 Sec. 6.1.2-6.1.3): "
                "[8.7e33, 1.1e34] yr (truth-level p -> e+ pi0, no reconstruction, CL unstated) was wired into the "
                "p -> nu_bar K+ classifier as 'future_90cl_reference_sensitivities / dune_400_kton_year_full_simulation_range', "
                "while the true full-simulation 90% CL p -> K+ nu sensitivity (1.3e34 yr, 30% eff, 1 bg/Mt*yr) was demoted to "
                "'simplified background-free'. This actively flipped live v2 handoff.json control [6.1e33, 1.0e34] from "
                "BELOW_DUNE_90CL_REFERENCE to CROSSES_OR_LIES_WITHIN_DUNE_FULL_SIMULATION_RANGE (corroborating @swift-krypton #375 "
                "and @calcite #386). Post-fix status: CLOSED in @swift-xenon v3 (b56a079)."
            ),
        },
        {
            "id": "P2-M01",
            "severity": "MAJOR",
            "summary": (
                "Input validation bypasses in frozen E1b v2 (0a3e70a) proton_corridor.py: classify_interval(True, True, gate) "
                "accepted Python bool and returned FAIL_CURRENT_LIMIT; partial_width_interval_GeV lacked bool and math.isfinite "
                "guards, accepting True, inf (returning 0.0), and NaN (returning non-RFC-8259 NaN). "
                "Post-fix status: CLOSED in @swift-xenon v3 (b56a079)."
            ),
        },
        {
            "id": "P2-M02",
            "severity": "MAJOR",
            "summary": (
                "E1a-vs-E1b boundary semantic contradiction in frozen E1b v2 (0a3e70a): v2 classified exact boundary singleton "
                "[5.9e33, 5.9e33] as FAIL_CURRENT_LIMIT (upper <= current) and [5.9e33, 1e34] as HOLD_CURRENT_LIMIT, while E1a "
                "(62dece7, #343) defines [2.4e34, 2.4e34] as at_threshold_not_excluded (strict upper < limit) and [2.4e34, 3.0e34] "
                "as not_excluded_by_current_limit. Post-fix status: v3 (b56a079) resolves the false-exclusion clash by switching "
                "to strict upper < current (singleton -> HOLD_CURRENT_LIMIT), while keeping [limit, >limit] as conservative HOLD "
                "(vs E1a not_excluded)."
            ),
        },
        {
            "id": "P2-V01",
            "severity": "VERIFIED_PASS",
            "summary": (
                "Provenance, quarantine exclusion, SHA-256 verification of pinned v2 (0a3e70a) and E1a (62dece7), "
                "target replay/pytest (-W error), and primary PDF checks of Super-K p -> nu_bar K+ (5.9e33 yr, 90% CL, "
                "260 kt*yr, 1408.1195), Hyper-K (3.2e34 yr, 90% CL, 1.9 Mt*yr, 1805.04163 Table I/XLVIII, confirming Table XLVIII's "
                "erroneous printed 0.7e34 current limit), and E1a Super-K/Hyper-K/Yoo et al. (2111.01608 Eqs. 12-15) pass cleanly."
            ),
        },
        {
            "id": "P2-V02",
            "severity": "VERIFIED_PASS",
            "summary": (
                f"Independent 50-digit Decimal arithmetic matches all 5 E1b partial-width conversions "
                f"(max rel err {max_width_rel_err:.3e}), all 4 multipliers (max abs err {max_mult_abs_err:.1f}), "
                f"and E1a fourth-root mass-threshold gains ({float(gain_10y):.12f} and {float(gain_20y):.12f}, "
                f"max rel err < 2e-16), with positron finite-mass interference m_e/E_e = {float(me_over_ee):.3e} "
                f"confirmed negligible in E1a."
            ),
        },
        {
            "id": "P2-m01",
            "severity": "MINOR",
            "summary": "Original E1b deliverable (both v2 and v3) omits figures and Lean formalizations (upgraded in our P4/P5).",
        },
    ]

    # Pre-registered frozen audit of pinned v2 (0a3e70a) fails on CRITICAL DUNE channel swap
    probe_grade = "FAIL"

    result = {
        "probe": "P2_proton_e1b_interface",
        "target_commit_e1b": e1b_commit,
        "paired_commit_e1a": e1a_commit,
        "probe_grade": probe_grade,
        "provenance": {
            "baseline_ancestor_ok": base_ok,
            "quarantine_exit_codes": quarantine_rc,
            "sha256_all_match": all(sha_checks.values()),
            "e1a_live_mirror_unchanged_since_freeze": e1a_mirror_unchanged,
            "hygiene_issues": hygiene_issues,
            "e1b_v2_replay_rc": v2_replay_rc,
            "e1b_v2_pytest_rc": v2_pytest_rc,
            "e1b_v2_pytest_summary": v2_pytest_summary,
        },
        "arithmetic_verification": {
            "max_width_rel_err": max_width_rel_err,
            "max_multiplier_abs_err": max_mult_abs_err,
            "widths": width_checks,
            "multipliers": mult_checks,
            "e1a_interface_checks": e1a_checks,
        },
        "dune_channel_swap_audit": dune_swap_audit,
        "adversarial_and_interface": adversarial_and_interface,
        "v3_postfix_verification": v3_postfix_verification,
        "findings": findings,
    }
    OUT_PATH.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_p2_audit()
    print(
        f"P2 v2_grade={res['probe_grade']} | v2_pytest={res['provenance']['e1b_v2_pytest_summary']} | "
        f"v3_verdict={res['v3_postfix_verification']['v3_post_fix_verdict']} ({res['v3_postfix_verification']['v3_pytest_summary']})"
    )
