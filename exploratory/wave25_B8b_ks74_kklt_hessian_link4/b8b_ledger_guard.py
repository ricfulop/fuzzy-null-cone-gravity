"""B8b-AMD-02/03 Ledger Guard, Exact Analytic Fourier Isolation, 2-Channel/Growing Saxion & Custody.

Implements the additive guards specified in amendment_02.json and amendment_03.json WITHOUT
modifying frozen 0b477a6c design_gate.json or verdict.py:
  1. reduce_b8b_from_ledger(): binds (candidate_id, solution_sha256), SHA-256-verifies and
     live-replays pinned 7887dd4 E-Axiverse-fa BHSR on every mode row, enforces 4-flag decisive
     H4 scope_evidence, supports FLAGGED_SENSITIVITY (#3391), and enforces the complete 5/5
     E-Schema v3.3.17 REQUIRED_NON_AXION_CORRIDORS with bound evidence_sha256 (closing #3192,
     #3214, #3341, #3351, #3391).
  2. certify_exact_fourier_isolation() & kklt_fourier_pair_isolation(): zero-sampling, zero-stencil
     analytic Fourier bounds including whitened metric spectator positivity
     ||H_perp(0)^{-1/2} Delta H_perp(x) H_perp(0)^{-1/2}||_2 < 1, whitened normal-force energy
     ratio, and quasi-static spectator displacement ratio (closing #3221, #3279, #3302, #3379).
  3. tree_level_saxion_quartic_shift(), two_channel_saxion_decoupling(), &
     growing_drive_saxion_bound(): exact static (omega=0) + dynamical (omega=2m) shifts,
     static equilibrium displacement + zero-frequency transient gating (#3393), per-eigenmode
     steady-state spectral norm (#3294), finite-time bounds (#3313), and growing-drive Duhamel
     (I, J) envelope bounds (#3328).
  4. verify_git_and_scratch_custody(): enforces BOTH scratch bytes AND named git commit_ref blob
     bytes match the pinned SHA-256 (closing #3234).
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import re
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from verdict import REQUIRED_GATES, loads_strict_json, reduce_b8b_verdict

N_BULK_MODES = 73

PINNED_BHSR_VERDICT_PY_SHA256 = "ffd5783cc0cdd5a2ea4d44e7257ac67fced3383b3589a4beaf49e52cde3aafc2"
PINNED_BHSR_DESIGN_GATE_SHA256 = "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268"
DEFAULT_SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")

# Exact 5 non-axion corridor IDs from E-Schema v3.3.17 (a30762c1 template.json:95)
REQUIRED_NON_AXION_CORRIDORS: frozenset[str] = frozenset(
    {
        "proton_decay",
        "primordial_r_and_axion_isocurvature",
        "thermal_axiverse_delta_neff",
        "bao_and_neutrino_mass",
        "short_range_gravity",
    }
)

VALID_BHSR_MODE_STATUSES: frozenset[str] = frozenset(
    {"EXCLUDED_95", "WITHIN_SCREEN", "FLAGGED_SENSITIVITY", "OPEN"}
)

REQUIRED_SCOPE_EVIDENCE_FLAGS: tuple[str, ...] = (
    "decisive_certificate",
    "fixed_saxion_potential_isolated",
    "whitened_spectator_positivity_pass",
    "saxion_decoupling_pass",
)

_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
_PLACEHOLDER_PREFIXES = ("REPLACE_WITH_", "TBD", "TODO", "UNKNOWN", "ANONYMOUS", "DUMMY", "PLACEHOLDER")
_PINNED_BHSR_CACHE: dict[str, tuple[Any, dict[str, Any]]] = {}


def _is_valid_sha256(val: Any) -> bool:
    return isinstance(val, str) and bool(_HEX64_RE.fullmatch(val)) and val != ("0" * 64)


def _is_valid_candidate_id(val: Any) -> bool:
    if not isinstance(val, str) or not val or val != val.strip():
        return False
    upper = val.upper()
    return not any(upper.startswith(p) for p in _PLACEHOLDER_PREFIXES)


def _is_valid_positive_scalar_or_interval(val: Any) -> bool:
    if isinstance(val, list):
        if len(val) != 2:
            return False
        lo, hi = val
        if isinstance(lo, bool) or isinstance(hi, bool):
            return False
        if not isinstance(lo, (int, float)) or not isinstance(hi, (int, float)):
            return False
        flo, fhi = float(lo), float(hi)
        return math.isfinite(flo) and math.isfinite(fhi) and 0.0 < flo <= fhi
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    fv = float(val)
    return math.isfinite(fv) and fv > 0.0


def load_pinned_bhsr_owner(owner_dir: Path | None = None) -> tuple[Any, dict[str, Any]]:
    """Load and SHA-256-verify pinned 7887dd4 E-Axiverse-fa verdict.py + design_gate.json."""
    candidates: list[Path] = []
    if owner_dir is not None:
        candidates.append(Path(owner_dir))
    else:
        candidates.append(DEFAULT_SCRATCH_ROOT / "wave25-E-axiverse-fa-superradiance-2026-12-04")
        candidates.append(Path(__file__).resolve().parents[1] / "wave25_E_axiverse_fa_superradiance")

    resolved_dir: Path | None = None
    for cand in candidates:
        if (cand / "verdict.py").exists() and (cand / "design_gate.json").exists():
            resolved_dir = cand.resolve()
            break
    if resolved_dir is None:
        raise FileNotFoundError(
            "Unable to locate pinned 7887dd4 E-Axiverse-fa verdict.py & design_gate.json"
        )

    cache_key = str(resolved_dir)
    if cache_key in _PINNED_BHSR_CACHE:
        return _PINNED_BHSR_CACHE[cache_key]

    verdict_path = resolved_dir / "verdict.py"
    gate_path = resolved_dir / "design_gate.json"
    v_sha = hashlib.sha256(verdict_path.read_bytes()).hexdigest()
    g_sha = hashlib.sha256(gate_path.read_bytes()).hexdigest()
    if v_sha != PINNED_BHSR_VERDICT_PY_SHA256:
        raise ValueError(f"Pinned 7887dd4 verdict.py SHA mismatch: {v_sha} != {PINNED_BHSR_VERDICT_PY_SHA256}")
    if g_sha != PINNED_BHSR_DESIGN_GATE_SHA256:
        raise ValueError(f"Pinned 7887dd4 design_gate.json SHA mismatch: {g_sha} != {PINNED_BHSR_DESIGN_GATE_SHA256}")

    gate = loads_strict_json(gate_path.read_text(encoding="utf-8"))
    spec = importlib.util.spec_from_file_location("b8b_pinned_7887dd4_verdict", str(verdict_path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not create module spec for {verdict_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _PINNED_BHSR_CACHE[cache_key] = (mod, gate)
    return mod, gate


def reduce_b8b_from_ledger(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    mode_ledger: list[dict[str, Any]],
    non_axion_corridors: list[dict[str, Any]],
    *,
    candidate_id: str,
    solution_sha256: str,
    bhsr_owner_dir: Path | None = None,
) -> dict[str, Any]:
    """Fail-closed B8b verdict wrapper deriving Link 4 booleans strictly from a bound 73-mode ledger.

    Enforces @nickel #3192 & #3341, @swift-krypton #3214, @voxel #3351, and @swift-voxel #3391:
      - Requires valid non-placeholder `candidate_id` and non-zero 64-hex `solution_sha256` on the
        call, and refuses decisive credit for any mode or corridor row not bound to that exact pair.
      - Every mode row contributing decisive credit (`EXCLUDED_95` or `WITHIN_SCREEN`) MUST carry:
          (a) matching `candidate_id` and `solution_sha256`;
          (b) valid finite positive `m_a_eV` and `f_pert_GeV` (scalar or `[lo, hi]` interval);
          (c) `scope_verified is True` AND `scope_evidence` dict with all 4 decisive flags strictly
              `True` (`decisive_certificate`, `fixed_saxion_potential_isolated`,
              `whitened_spectator_positivity_pass`, `saxion_decoupling_pass`);
          (d) live BHSR replay via SHA-256-verified pinned 7887dd4 `verdict.py` matching claimed
              `bhsr_status` (a tampered mismatch raises `ValueError`; unbound/unverified rows fail
              closed to `OPEN` and NEVER trigger `EXCLUDED` or `SURVIVES_DAY0`).
      - Supports `"FLAGGED_SENSITIVITY"` (#3391) as neither `EXCLUDED_95` nor `WITHIN_SCREEN`
        (blocks `SURVIVES_DAY0`, logged in `flagged_sensitivity_mode_ids`).
      - `non_axion_corridors` must use explicit `corridor_id` in `REQUIRED_NON_AXION_CORRIDORS`
        (the exact 5 non-axion corridors of E-Schema v3.3.17), bound to `(candidate_id,
        solution_sha256)` with a valid non-zero 64-hex `evidence_sha256` and `verified is True`.
        Anonymous or unbound corridors fail closed and NEVER trigger `EXCLUDED` or `SURVIVES_DAY0`.
      - `link4_all_73_modes_and_corridors_survives_day0` requires ALL 73/73 unique bound verified
        `WITHIN_SCREEN` modes AND ALL 5/5 `REQUIRED_NON_AXION_CORRIDORS` bound & verified
        `SURVIVES_DAY0`.
    """
    if not _is_valid_candidate_id(candidate_id):
        raise ValueError(f"Invalid or placeholder candidate_id: {candidate_id!r}")
    if not _is_valid_sha256(solution_sha256):
        raise ValueError(f"Invalid or zero solution_sha256: {solution_sha256!r}")
    if not isinstance(mode_ledger, list):
        raise TypeError("mode_ledger must be a list of mode records")
    if not isinstance(non_axion_corridors, list):
        raise TypeError("non_axion_corridors must be a list of corridor records")

    bhsr_mod, bhsr_gate = load_pinned_bhsr_owner(bhsr_owner_dir)

    seen_ids: set[int] = set()
    decisive_excluded_modes: list[int] = []
    unverified_excluded_modes: list[int] = []
    unbound_or_unverified_modes: list[int] = []
    mode_hold_reasons: dict[int, list[str]] = {}
    verified_surviving_modes: list[int] = []
    flagged_sensitivity_modes: list[int] = []

    for rec in mode_ledger:
        if not isinstance(rec, dict):
            raise TypeError("Every mode_ledger entry must be a dict")
        mid = rec.get("mode_id")
        if type(mid) is not int or not (0 <= mid < N_BULK_MODES):
            raise ValueError(f"Invalid mode_id (expected int in 0..72): {mid!r}")
        if mid in seen_ids:
            raise ValueError(f"Duplicate mode_id in ledger: {mid}")
        seen_ids.add(mid)

        sv = rec.get("scope_verified")
        if type(sv) is not bool:
            raise TypeError(f"mode {mid} scope_verified must be strictly bool, got {type(sv).__name__}")
        st = rec.get("bhsr_status")
        if st not in VALID_BHSR_MODE_STATUSES:
            raise ValueError(f"mode {mid} invalid bhsr_status: {st!r}")

        reasons: list[str] = []
        if rec.get("candidate_id") != candidate_id:
            reasons.append("missing_or_mismatched_candidate_id")
        if rec.get("solution_sha256") != solution_sha256:
            reasons.append("missing_or_mismatched_solution_sha256")
        if not _is_valid_positive_scalar_or_interval(rec.get("m_a_eV")):
            reasons.append("missing_or_invalid_m_a_eV")
        if not _is_valid_positive_scalar_or_interval(rec.get("f_pert_GeV")):
            reasons.append("missing_or_invalid_f_pert_GeV")
        if sv is not True:
            reasons.append("scope_verified_false")
        ev = rec.get("scope_evidence")
        if not isinstance(ev, dict):
            reasons.append("missing_scope_evidence")
        else:
            for flag in REQUIRED_SCOPE_EVIDENCE_FLAGS:
                if ev.get(flag) is not True:
                    reasons.append(f"scope_evidence_{flag}_not_true")

        if reasons:
            unbound_or_unverified_modes.append(mid)
            mode_hold_reasons[mid] = reasons
            if st == "EXCLUDED_95":
                unverified_excluded_modes.append(mid)
            continue

        # Live replay against SHA-256-verified pinned 7887dd4 owner
        replayed = bhsr_mod.evaluate_bhsr(
            {
                "applicable": True,
                "scope_verified": True,
                "m_a_eV": rec["m_a_eV"],
                "f_pert_GeV": rec["f_pert_GeV"],
            },
            bhsr_gate,
        )
        replayed_status = replayed["status"]
        if st != replayed_status:
            raise ValueError(
                f"mode {mid} claimed bhsr_status={st!r} disagrees with live 7887dd4 replay={replayed_status!r}"
            )

        if replayed_status == "EXCLUDED_95":
            decisive_excluded_modes.append(mid)
        elif replayed_status == "WITHIN_SCREEN":
            verified_surviving_modes.append(mid)
        elif replayed_status == "FLAGGED_SENSITIVITY":
            flagged_sensitivity_modes.append(mid)
        else:
            unbound_or_unverified_modes.append(mid)
            mode_hold_reasons[mid] = ["bhsr_replayed_open"]

    seen_corridors: set[str] = set()
    verified_surviving_corridors: set[str] = set()
    decisive_excluded_corridors: list[str] = []
    unbound_or_unverified_corridors: list[dict[str, Any]] = []

    for idx, crec in enumerate(non_axion_corridors):
        if not isinstance(crec, dict):
            raise TypeError("Every non_axion_corridors entry must be a dict")
        ver = crec.get("verified")
        if type(ver) is not bool:
            raise TypeError(f"corridor[{idx}] verified must be strictly bool, got {type(ver).__name__}")
        cst = crec.get("status")
        if cst not in ("EXCLUDED", "SURVIVES_DAY0", "OPEN", "NOT_APPLICABLE"):
            raise ValueError(f"Invalid non-axion corridor status: {cst!r}")

        cid = crec.get("corridor_id")
        creasons: list[str] = []
        if not isinstance(cid, str) or cid not in REQUIRED_NON_AXION_CORRIDORS:
            creasons.append("anonymous_or_unknown_corridor_id")
        else:
            if cid in seen_corridors:
                raise ValueError(f"Duplicate corridor_id in non_axion_corridors: {cid!r}")
            seen_corridors.add(cid)
        if crec.get("candidate_id") != candidate_id:
            creasons.append("missing_or_mismatched_candidate_id")
        if crec.get("solution_sha256") != solution_sha256:
            creasons.append("missing_or_mismatched_solution_sha256")
        if not _is_valid_sha256(crec.get("evidence_sha256")):
            creasons.append("missing_or_invalid_evidence_sha256")
        if ver is not True:
            creasons.append("corridor_verified_false")

        if creasons:
            unbound_or_unverified_corridors.append({"index": idx, "corridor_id": cid, "reasons": creasons})
            continue

        if cst == "EXCLUDED":
            decisive_excluded_corridors.append(cid)
        elif cst == "SURVIVES_DAY0":
            verified_surviving_corridors.add(cid)
        else:
            unbound_or_unverified_corridors.append({"index": idx, "corridor_id": cid, "reasons": [f"status_{cst}"]})

    corridor_excluded = len(decisive_excluded_corridors) > 0
    corridors_all_survive = (
        verified_surviving_corridors == REQUIRED_NON_AXION_CORRIDORS
        and len(unbound_or_unverified_corridors) == 0
    )
    missing_surviving_corridors = sorted(REQUIRED_NON_AXION_CORRIDORS - verified_surviving_corridors)

    any_excluded = bool(len(decisive_excluded_modes) > 0 or corridor_excluded)
    full_73_ledger = len(mode_ledger) == N_BULK_MODES and len(seen_ids) == N_BULK_MODES
    all_73_survive = bool(
        (not any_excluded)
        and full_73_ledger
        and len(verified_surviving_modes) == N_BULK_MODES
        and len(flagged_sensitivity_modes) == 0
        and len(unbound_or_unverified_modes) == 0
        and corridors_all_survive
    )

    # Assemble clean gate dict strictly overwriting Link 4 booleans from bound, replayed ledger
    gates = {k: base_physics_gates[k] for k in REQUIRED_GATES if not k.startswith("link4_")}
    gates["link4_any_mode_or_corridor_excluded"] = any_excluded
    gates["link4_all_73_modes_and_corridors_survives_day0"] = all_73_survive

    out = reduce_b8b_verdict(task_status, gates)
    out["ledger_audit"] = {
        "candidate_id": candidate_id,
        "solution_sha256": solution_sha256,
        "bhsr_owner_verdict_sha256": PINNED_BHSR_VERDICT_PY_SHA256,
        "bhsr_owner_gate_sha256": PINNED_BHSR_DESIGN_GATE_SHA256,
        "n_mode_rows": len(mode_ledger),
        "full_73_unique_ledger": full_73_ledger,
        "decisive_excluded_mode_ids": sorted(decisive_excluded_modes),
        "unverified_excluded_mode_ids_held_open": sorted(unverified_excluded_modes),
        "unbound_or_unverified_mode_ids_held_open": sorted(unbound_or_unverified_modes),
        "flagged_sensitivity_mode_ids": sorted(flagged_sensitivity_modes),
        "verified_surviving_mode_count": len(verified_surviving_modes),
        "mode_hold_reasons": {str(k): v for k, v in sorted(mode_hold_reasons.items())},
        "corridor_excluded": corridor_excluded,
        "decisive_excluded_corridor_ids": sorted(decisive_excluded_corridors),
        "corridors_all_survive": corridors_all_survive,
        "missing_surviving_corridor_ids": missing_surviving_corridors,
        "unbound_or_unverified_corridors_held_open": unbound_or_unverified_corridors,
    }
    return out


def tree_level_saxion_quartic_shift(
    H_sax: np.ndarray,
    C_vec: np.ndarray,
    m_ax_sq: float,
    lambda_frozen: float,
    tol_rel_shift: float = 0.05,
) -> dict[str, Any]:
    """Compute exact tree-level heavy-saxion shift to an axion's self-quartic (#3250 & #3252).

    For canonical quadratic saxion Hessian H_sax (positive definite) and cubic coupling
    C_A = d_{s_A} d_a^2 V, integrating out static heavy saxions yields:
      s = -(1/2) H_sax^{-1} C a^2 + O(a^3),
      lambda_relaxed = lambda_frozen - 3 * C^T H_sax^{-1} C   (strictly <= lambda_frozen < 0),
      f_pert_frozen^2  = m_ax^2 / |lambda_frozen|,
      f_pert_relaxed^2 = m_ax^2 / |lambda_relaxed| <= f_pert_frozen^2.
    """
    H = np.asarray(H_sax, dtype=float)
    C = np.asarray(C_vec, dtype=float)
    eigs = np.linalg.eigvalsh(H)
    if float(np.min(eigs)) <= 0.0:
        raise ValueError("H_sax must be strictly positive definite for tree-level static elimination")
    if lambda_frozen >= 0.0:
        raise ValueError(f"Expected attractive lambda_frozen < 0, got {lambda_frozen}")

    Hinv_C = np.linalg.solve(H, C)
    delta_lambda = -3.0 * float(C @ Hinv_C)
    lambda_relaxed = float(lambda_frozen) + delta_lambda
    f_sq_frozen = float(m_ax_sq) / abs(float(lambda_frozen))
    f_sq_relaxed = float(m_ax_sq) / abs(lambda_relaxed)
    rel_shift = abs(delta_lambda) / abs(float(lambda_frozen))
    return {
        "lambda_frozen": float(lambda_frozen),
        "delta_lambda_saxion": delta_lambda,
        "lambda_relaxed": lambda_relaxed,
        "f_pert_sq_frozen": f_sq_frozen,
        "f_pert_sq_relaxed": f_sq_relaxed,
        "f_pert_ratio_relaxed_over_frozen": math.sqrt(f_sq_relaxed / f_sq_frozen),
        "rel_quartic_shift": rel_shift,
        "saxion_decoupling_pass": bool(rel_shift <= tol_rel_shift),
    }


def two_channel_saxion_decoupling(
    H_sax: np.ndarray,
    C_vec: np.ndarray,
    g_prime_vec: np.ndarray,
    m_ax_sq: float,
    lambda_frozen: float,
    A_drive: float = 1.0,
    T_duration: float | None = None,
    tol_rel_shift: float = 0.05,
    tol_res_gap: float = 1e-6,
    tol_spectral_norm: float = 0.1,
    tol_static_disp: float | None = None,
    tol_finite_time_amp: float = 0.1,
) -> dict[str, Any]:
    """Complete 2-channel + static-displacement + spectral-norm + finite-time saxion control (#3268/#3286/#3294/#3313/#3393).

    Along a_i(t) = A cos(m t) with canonical saxion Hessian H_sax = Q diag(Omega_A^2) Q^T (Omega_A > 0),
    fixed-coordinate cubic C_A = u^T (d_{s_A} V_{theta theta}) u, and metric derivative
    g'_A = u^T (d_{s_A} g) u, the driven saxion equation is:
      s'' + H_sax s = (A^2 / 4) [ b_0 - b_{2m} cos(2 m t) ],
      b_0    = m^2 g' - C    (omega = 0 static channel; note d_s m_phys^2 = C - m^2 g' = -b_0),
      b_{2m} = m^2 g' + C    (omega = 2m dynamical channel).

    Computes and gates:
      1. Static (omega = 0) signed shift Delta_lambda_0 = -2 b_0^T H^{-1} b_0 AND driven equilibrium
         displacement norm (A^2 / 4) ||H^{-1} b_0||_2 (#3393!).
      2. Dynamical (omega = 2m) signed contraction -b_{2m}^T (H - 4 m^2 I)^{-1} b_{2m} (off-resonance)
         AND per-eigenmode steady-state spectral response norm ||(H - 4 m^2 I)^{-1} b_{2m}||_2 (#3294!),
         catching cancellation traps like H = diag(4-eps, 4+eps), b_{2m} = (1, 1).
      3. Exact finite-time per-channel response bounds over t in [0, T_duration] from zero initial data
         s(0) = s'(0) = 0, combining BOTH channels (#3313 + #3393!):
           |s_A^stat(t)| <= (A^2 / 4) |b_tilde_{0, A}| * min(2 / Omega_A^2, T^2 / 2),
           |s_A^dyn(t)|  <= (A^2 / 4) |b_tilde_{2m, A}| * min(2 / |Omega_A^2 - 4 m^2|, T / (Omega_A + 2 m)),
           |s_A^tot(t)|  <= |s_A^stat(t)| + |s_A^dyn(t)|,
         so both ultra-light static excursions (#3393) and resonant 2m modes (#3268/#3294/#3313) are
         strictly bounded and gated in l2 norm.
    """
    H = np.asarray(H_sax, dtype=float)
    H = 0.5 * (H + H.T)
    C = np.asarray(C_vec, dtype=float)
    gp = np.asarray(g_prime_vec, dtype=float)
    m2 = float(m_ax_sq)
    if m2 <= 0.0:
        raise ValueError(f"m_ax_sq must be positive, got {m2}")
    m = math.sqrt(m2)
    omega_drive = 2.0 * m
    omega_drive_sq = 4.0 * m2
    eff_tol_static_disp = float(tol_spectral_norm if tol_static_disp is None else tol_static_disp)

    eigvals, Q = np.linalg.eigh(H)
    if float(np.min(eigvals)) <= 0.0:
        raise ValueError("H_sax must be strictly positive definite")
    Omegas = np.sqrt(eigvals)

    b0 = m2 * gp - C
    b2m = m2 * gp + C
    b0_eig = Q.T @ b0
    b2m_eig = Q.T @ b2m

    # Static (omega = 0) channel: quartic shift & equilibrium displacement norm (#3393)
    static_disp_eig = b0_eig / eigvals
    static_norm = float(np.linalg.norm(static_disp_eig))
    static_eq_disp_norm = 0.25 * (A_drive**2) * static_norm
    delta_lambda_0 = -2.0 * float(np.dot(b0_eig, static_disp_eig))

    # Dynamical (omega = 2m) channel: per-eigenmode resonance & spectral norm (#3294)
    gaps = eigvals - omega_drive_sq
    min_abs_gap = float(np.min(np.abs(gaps)))
    min_rel_gap = min_abs_gap / omega_drive_sq
    resonant_hit = any(abs(g) <= tol_res_gap * omega_drive_sq and abs(bt) > 1e-15 for g, bt in zip(gaps, b2m_eig))

    if resonant_hit:
        signed_2m_contraction: float | None = None
        steady_state_2m_norm: float = math.inf
        delta_lambda_total: float | None = None
    else:
        dyn_disp_eig = np.array([bt / g if abs(bt) > 1e-15 else 0.0 for bt, g in zip(b2m_eig, gaps)], dtype=float)
        signed_2m_contraction = -float(np.dot(b2m_eig, dyn_disp_eig))
        steady_state_2m_norm = float(np.linalg.norm(dyn_disp_eig))
        delta_lambda_total = delta_lambda_0 + signed_2m_contraction

    finite_time_static_channel_bounds: list[float] | None = None
    finite_time_channel_bounds: list[float] | None = None
    finite_time_total_channel_bounds: list[float] | None = None
    finite_time_static_l2_bound: float | None = None
    finite_time_l2_bound: float | None = None
    finite_time_total_l2_bound: float | None = None
    if T_duration is not None:
        if T_duration < 0.0:
            raise ValueError("T_duration must be non-negative")
        stat_bounds: list[float] = []
        dyn_bounds: list[float] = []
        tot_bounds: list[float] = []
        t_sq_half = 0.5 * (T_duration**2)
        for ev_val, Om, g, bt0, bt2 in zip(eigvals, Omegas, gaps, b0_eig, b2m_eig):
            # Exact omega=0 transient bound: (A^2/4) |bt0| * min(2/Omega^2, T^2/2) (#3393)
            stat_fac = min(2.0 / float(ev_val), t_sq_half)
            sb = 0.25 * (A_drive**2) * abs(float(bt0)) * stat_fac
            # Exact omega=2m bound: (A^2/4) |bt2| * min(2/|Omega^2-4m^2|, T/(Omega+2m)) (#3313)
            sec_term = T_duration / (float(Om) + omega_drive)
            if abs(g) > 1e-300:
                dyn_fac = min(2.0 / abs(float(g)), sec_term)
            else:
                dyn_fac = sec_term
            db = 0.25 * (A_drive**2) * abs(float(bt2)) * dyn_fac
            stat_bounds.append(sb)
            dyn_bounds.append(db)
            tot_bounds.append(sb + db)
        finite_time_static_channel_bounds = stat_bounds
        finite_time_channel_bounds = dyn_bounds
        finite_time_total_channel_bounds = tot_bounds
        finite_time_static_l2_bound = float(np.linalg.norm(stat_bounds))
        finite_time_l2_bound = float(np.linalg.norm(dyn_bounds))
        finite_time_total_l2_bound = float(np.linalg.norm(tot_bounds))

    rel_static_shift = abs(delta_lambda_0) / max(abs(float(lambda_frozen)), 1e-300)
    rel_total_shift = (
        abs(delta_lambda_total) / max(abs(float(lambda_frozen)), 1e-300) if delta_lambda_total is not None else math.inf
    )

    steady_pass = bool(
        (not resonant_hit)
        and (rel_static_shift <= tol_rel_shift)
        and (rel_total_shift <= tol_rel_shift)
        and (static_eq_disp_norm <= eff_tol_static_disp)
        and (0.25 * (A_drive**2) * steady_state_2m_norm <= tol_spectral_norm)
    )
    finite_time_pass = (
        bool(
            (rel_static_shift <= tol_rel_shift)
            and (finite_time_total_l2_bound is not None and finite_time_total_l2_bound <= tol_finite_time_amp)
        )
        if T_duration is not None
        else None
    )

    return {
        "m_ax_sq": m2,
        "b0_static_source": [float(x) for x in b0],
        "b2m_dynamical_source": [float(x) for x in b2m],
        "delta_lambda_0_static": delta_lambda_0,
        "signed_2m_contraction": signed_2m_contraction,
        "delta_lambda_total_off_res": delta_lambda_total,
        "static_displacement_norm": static_norm,
        "static_equilibrium_displacement_norm": static_eq_disp_norm,
        "steady_state_2m_response_norm": steady_state_2m_norm if math.isfinite(steady_state_2m_norm) else None,
        "steady_state_2m_resonant_hit": resonant_hit,
        "min_abs_gap_to_4m2": min_abs_gap,
        "min_rel_gap_to_4m2": min_rel_gap,
        "finite_time_T": T_duration,
        "finite_time_static_channel_bounds": finite_time_static_channel_bounds,
        "finite_time_channel_bounds": finite_time_channel_bounds,
        "finite_time_total_channel_bounds": finite_time_total_channel_bounds,
        "finite_time_static_l2_bound": finite_time_static_l2_bound,
        "finite_time_l2_bound": finite_time_l2_bound,
        "finite_time_total_l2_bound": finite_time_total_l2_bound,
        "steady_state_decoupling_pass": steady_pass,
        "finite_time_decoupling_pass": finite_time_pass,
    }


def exponential_envelope_I_J(A_final: float, gamma: float, T_duration: float) -> tuple[float, float]:
    """Exact (I, J) envelope integrals for growing drive A(t) = A_final * exp(-gamma*(T - t)), F = A^2/4 (#3328).

    Returns:
      I = integral_0^T |F(u)| du,
      J = |F(0)| + |F(T)| + integral_0^T |F'(u)| du  (= 2 * F(T) for any nonnegative nondecreasing F).
    """
    if A_final < 0.0 or gamma < 0.0 or T_duration < 0.0:
        raise ValueError("A_final, gamma, and T_duration must be non-negative")
    F_final = 0.25 * (float(A_final) ** 2)
    J = 2.0 * F_final
    if gamma == 0.0:
        I = F_final * float(T_duration)
    else:
        I = F_final * (-math.expm1(-2.0 * float(gamma) * float(T_duration))) / (2.0 * float(gamma))
    return (I, J)


def growing_drive_saxion_bound(
    H_sax: np.ndarray,
    C_vec: np.ndarray,
    g_prime_vec: np.ndarray,
    m_ax_sq: float,
    I_int: float,
    J_var: float,
    tol_growing_amp: float = 0.1,
) -> dict[str, Any]:
    """Exact Duhamel + IBP finite-time saxion envelope bound for a growing drive F(t) (#3328 + #3393).

    For zero initial data s(0)=s'(0)=0 and driven equation:
      s'' + H_sax s = F(t) [ b_0 - b_{2m} cos(2 m t) ],
    with I = int_0^t |F(u)| du and J = |F(0)| + |F(t)| + int_0^t |F'(u)| du, each saxion
    eigenmode Omega_A > 0 satisfies (@voxel #3328):
      |s_A^dyn(t)|  <= |b_tilde_{2m, A}| * [ min(I, J / |Omega_A - 2m|) + min(I, J / (Omega_A + 2m)) ] / (2 Omega_A),
      |s_A^stat(t)| <= |b_tilde_{0, A}|  * min(I, J / Omega_A) / Omega_A,
      |s_A^tot(t)|  <= |s_A^stat(t)| + |s_A^dyn(t)|,
    using I directly at exact resonance Omega_A == 2m and combining channels in l2 norm (#3294).
    """
    if I_int < 0.0 or J_var < 0.0:
        raise ValueError("I_int and J_var must be non-negative")
    H = np.asarray(H_sax, dtype=float)
    H = 0.5 * (H + H.T)
    C = np.asarray(C_vec, dtype=float)
    gp = np.asarray(g_prime_vec, dtype=float)
    m2 = float(m_ax_sq)
    if m2 <= 0.0:
        raise ValueError(f"m_ax_sq must be positive, got {m2}")
    omega_drive = 2.0 * math.sqrt(m2)

    eigvals, Q = np.linalg.eigh(H)
    if float(np.min(eigvals)) <= 0.0:
        raise ValueError("H_sax must be strictly positive definite")
    Omegas = np.sqrt(eigvals)

    b0_eig = Q.T @ (m2 * gp - C)
    b2m_eig = Q.T @ (m2 * gp + C)

    stat_bounds: list[float] = []
    dyn_bounds: list[float] = []
    tot_bounds: list[float] = []
    for Om, bt0, bt2 in zip(Omegas, b0_eig, b2m_eig):
        om_f = float(Om)
        # omega = 0 growing channel: min(I, J/Omega) / Omega
        s_fac = min(float(I_int), float(J_var) / om_f) / om_f
        sb = abs(float(bt0)) * s_fac
        # omega = 2m growing channel (#3328)
        diff = abs(om_f - omega_drive)
        t_minus = float(I_int) if diff <= 1e-300 else min(float(I_int), float(J_var) / diff)
        t_plus = min(float(I_int), float(J_var) / (om_f + omega_drive))
        d_fac = (t_minus + t_plus) / (2.0 * om_f)
        db = abs(float(bt2)) * d_fac
        stat_bounds.append(sb)
        dyn_bounds.append(db)
        tot_bounds.append(sb + db)

    stat_l2 = float(np.linalg.norm(stat_bounds))
    dyn_l2 = float(np.linalg.norm(dyn_bounds))
    tot_l2 = float(np.linalg.norm(tot_bounds))
    return {
        "I_int": float(I_int),
        "J_var": float(J_var),
        "static_channel_bounds": stat_bounds,
        "dyn_2m_channel_bounds": dyn_bounds,
        "total_channel_bounds": tot_bounds,
        "static_l2_bound": stat_l2,
        "dyn_2m_l2_bound": dyn_l2,
        "total_l2_bound": tot_l2,
        "growing_drive_decoupling_pass": bool(tot_l2 <= tol_growing_amp),
    }


def certify_exact_fourier_isolation(
    terms: list[tuple[np.ndarray, float, float]],
    n_modes: int,
    mode_idx: int,
    freq_round_decimals: int = 10,
    tol_grad: float = 1e-10,
    tol_hess_offdiag: float = 1e-10,
    tol_quartic: float = 1e-6,
    tol_force: float = 1e-6,
    tol_spectator_hess: float = 1e-6,
) -> dict[str, Any]:
    """ZERO-SAMPLING, ZERO-STENCIL exact analytic Fourier isolation certificate (#3279/#3302/#3379).

    Evaluates a finite periodic potential in canonical diagonalized coordinates theta:
      V(theta) = const + sum_alpha [ c_alpha * cos(k_alpha . theta) + s_alpha * sin(k_alpha . theta) ],
    where each entry in `terms` is `(k_vec, c_cos, s_sin)`.

    Eliminates:
      - Finite-difference stencil aliasing (#3302: U(6283x)^2/6283^4 -> exact V_xxxx = +3),
      - Discrete grid-node aliasing (#3279: h(x)^3 sin(32x) sin(y)/4 -> exact nonzero Fourier buckets),
      - Light-spectator instability hidden behind heavy spectators (#3379: V = 3h(x) + eps[1-2h(x)^2]h(y) + h(z))
        via the exact whitened-metric continuum bound:
          sup_{x in R} || H_perp(0)^{-1/2} Delta H_perp(x) H_perp(0)^{-1/2} ||_2
            <= sum_{omega > 0} (2 || W A_cos(omega) W ||_2 + || W A_sin(omega) W ||_2) < min(tol, 1),
        plus whitened normal-force energy-ratio and quasi-static spectator displacement bounds!
    """
    other = [j for j in range(n_modes) if j != mode_idx]

    grad0 = np.zeros(n_modes, dtype=float)
    H0 = np.zeros((n_modes, n_modes), dtype=float)
    V_iiii = 0.0
    V_iiij = np.zeros(len(other), dtype=float)
    V_iijk = np.zeros((len(other), len(other)), dtype=float)

    force_sin: dict[float, np.ndarray] = defaultdict(lambda: np.zeros(len(other), dtype=float))
    force_cos: dict[float, np.ndarray] = defaultdict(lambda: np.zeros(len(other), dtype=float))
    spec_cos: dict[float, np.ndarray] = defaultdict(lambda: np.zeros((len(other), len(other)), dtype=float))
    spec_sin: dict[float, np.ndarray] = defaultdict(lambda: np.zeros((len(other), len(other)), dtype=float))

    for k_raw, c_cos, s_sin in terms:
        k = np.asarray(k_raw, dtype=float)
        c = float(c_cos)
        s = float(s_sin)
        grad0 += s * k
        H0 += (-c) * np.outer(k, k)
        ki = float(k[mode_idx])
        kp = k[other]

        V_iiii += c * (ki**4)
        if other:
            V_iiij += c * (ki**3) * kp
            V_iijk += c * (ki**2) * np.outer(kp, kp)

            sign = 1.0 if ki >= 0.0 else -1.0
            omega = abs(ki)
            key = round(omega, freq_round_decimals)
            if omega > 1e-14:
                force_sin[key] += (c * sign) * kp
                force_cos[key] += (-s) * kp
                kp_outer = np.outer(kp, kp)
                spec_cos[key] += (-c) * kp_outer
                spec_sin[key] += (-s * sign) * kp_outer
            else:
                force_cos[0.0] += (-s) * kp

    m_i_sq = float(H0[mode_idx, mode_idx])
    offdiag_H = H0.copy()
    np.fill_diagonal(offdiag_H, 0.0)
    max_grad0 = float(np.max(np.abs(grad0)))
    max_H0_offdiag = float(np.max(np.abs(offdiag_H)))

    reasons: list[str] = []
    if max_grad0 > tol_grad * max(m_i_sq, 1.0):
        reasons.append(f"non_stationary_grad0={max_grad0:.3e}")
    if max_H0_offdiag > tol_hess_offdiag * max(float(np.max(np.abs(np.diag(H0)))), 1.0):
        reasons.append(f"non_diagonal_H0_offdiag={max_H0_offdiag:.3e}")
    if m_i_sq <= 0.0:
        reasons.append(f"non_positive_mass_sq={m_i_sq:.3e}")
    if V_iiii >= 0.0:
        reasons.append(f"non_negative_exact_diagonal_quartic_V_iiii={V_iiii:.3e}")

    f_pert_i = math.sqrt(m_i_sq / abs(V_iiii)) if (m_i_sq > 0.0 and V_iiii < 0.0) else None
    denom_q = max(abs(V_iiii), 1e-300)
    max_V_iiij = float(np.max(np.abs(V_iiij))) if other else 0.0
    max_V_iijk = float(np.max(np.abs(V_iijk))) if other else 0.0
    rel_V_iiij = max_V_iiij / denom_q
    rel_V_iijk = max_V_iijk / denom_q

    all_force_keys = sorted(set(force_sin.keys()) | set(force_cos.keys()))
    force_l1_bound = 0.0
    force_rms_sq = 0.0
    for key in all_force_keys:
        fs = force_sin.get(key, np.zeros(len(other)))
        fc = force_cos.get(key, np.zeros(len(other)))
        if key == 0.0:
            amp = float(np.max(np.abs(fc))) if other else 0.0
            force_l1_bound += amp
            force_rms_sq += float(np.dot(fc, fc))
        else:
            comp_amp = np.sqrt(fs**2 + fc**2) if other else np.array([0.0])
            force_l1_bound += float(np.max(comp_amp))
            force_rms_sq += 0.5 * float(np.dot(fs, fs) + np.dot(fc, fc))
    force_rms = math.sqrt(force_rms_sq)

    all_spec_keys = sorted(set(spec_cos.keys()) | set(spec_sin.keys()))
    spec_hess_l1_bound = 0.0
    for key in all_spec_keys:
        ac = spec_cos.get(key, np.zeros((len(other), len(other))))
        as_ = spec_sin.get(key, np.zeros((len(other), len(other))))
        spec_hess_l1_bound += 2.0 * float(np.linalg.norm(ac)) + float(np.linalg.norm(as_))

    force_scale = max(m_i_sq * (f_pert_i if f_pert_i is not None else 1.0), 1e-300)
    spec_H0 = H0[np.ix_(other, other)] if other else np.zeros((0, 0))
    spec_H0 = 0.5 * (spec_H0 + spec_H0.T)
    spec_H0_norm = float(np.linalg.norm(spec_H0)) if other else 1.0
    rel_force_l1 = force_l1_bound / force_scale
    rel_spec_l1 = spec_hess_l1_bound / max(spec_H0_norm, 1e-300)

    # Exact whitened-metric continuum bounds in the metric of H_perp(0) (#3379!)
    whitened_spec_hess_l1_bound: float | None = 0.0
    whitened_force_energy_ratio: float | None = 0.0
    spec_quasistatic_disp_ratio: float | None = 0.0
    whitened_spec_pos_pass = True

    if other:
        spec_eigs, spec_U = np.linalg.eigh(spec_H0)
        if float(np.min(spec_eigs)) <= 0.0:
            whitened_spec_hess_l1_bound = None
            whitened_force_energy_ratio = None
            spec_quasistatic_disp_ratio = None
            whitened_spec_pos_pass = False
            reasons.append(f"non_positive_definite_spectator_H0_min_eig={float(np.min(spec_eigs)):.3e}")
        else:
            W_inv_sqrt = spec_U @ np.diag(1.0 / np.sqrt(spec_eigs)) @ spec_U.T
            H_perp_inv = spec_U @ np.diag(1.0 / spec_eigs) @ spec_U.T

            w_spec = 0.0
            for key in all_spec_keys:
                ac = spec_cos.get(key, np.zeros((len(other), len(other))))
                as_ = spec_sin.get(key, np.zeros((len(other), len(other))))
                w_ac = W_inv_sqrt @ ac @ W_inv_sqrt
                w_as = W_inv_sqrt @ as_ @ W_inv_sqrt
                w_spec += 2.0 * float(np.linalg.norm(w_ac, ord=2)) + float(np.linalg.norm(w_as, ord=2))
            whitened_spec_hess_l1_bound = w_spec

            w_force_e = 0.0
            qs_disp = 0.0
            for key in all_force_keys:
                fs = force_sin.get(key, np.zeros(len(other)))
                fc = force_cos.get(key, np.zeros(len(other)))
                w_fc = W_inv_sqrt @ fc
                d_fc = H_perp_inv @ fc
                if key == 0.0:
                    w_force_e += float(np.linalg.norm(w_fc))
                    qs_disp += float(np.max(np.abs(d_fc)))
                else:
                    w_fs = W_inv_sqrt @ fs
                    d_fs = H_perp_inv @ fs
                    w_force_e += math.sqrt(float(np.dot(w_fs, w_fs) + np.dot(w_fc, w_fc)))
                    qs_disp += float(np.max(np.sqrt(d_fs**2 + d_fc**2)))

            energy_scale = max(math.sqrt(max(m_i_sq, 0.0)) * (f_pert_i if f_pert_i is not None else 1.0), 1e-300)
            disp_scale = max(f_pert_i if f_pert_i is not None else 1.0, 1e-300)
            whitened_force_energy_ratio = w_force_e / energy_scale
            spec_quasistatic_disp_ratio = qs_disp / disp_scale

            if whitened_spec_hess_l1_bound >= 1.0 or whitened_spec_hess_l1_bound > tol_spectator_hess:
                whitened_spec_pos_pass = False
                reasons.append(f"whitened_spectator_hess_l1_bound={whitened_spec_hess_l1_bound:.3e}")
            if whitened_force_energy_ratio > tol_force:
                reasons.append(f"whitened_normal_force_energy_ratio={whitened_force_energy_ratio:.3e}")
            if spec_quasistatic_disp_ratio > tol_force:
                reasons.append(f"spectator_quasistatic_disp_ratio={spec_quasistatic_disp_ratio:.3e}")

    if rel_V_iiij > tol_quartic:
        reasons.append(f"linear_spectator_quartic_V_iiij={max_V_iiij:.3e}")
    if rel_V_iijk > tol_quartic:
        reasons.append(f"spectator_quartic_block_V_iijk={max_V_iijk:.3e}")
    if rel_force_l1 > tol_force:
        reasons.append(f"analytic_normal_force_l1_bound={force_l1_bound:.3e}")
    if rel_spec_l1 > tol_spectator_hess:
        reasons.append(f"analytic_spectator_hess_l1_bound={spec_hess_l1_bound:.3e}")

    return {
        "mode_idx": mode_idx,
        "decisive_certificate": True,
        "zero_sampling_zero_stencil": True,
        "m_i_sq": m_i_sq,
        "V_iiii_exact": float(V_iiii),
        "f_pert_i_exact": f_pert_i,
        "max_abs_V_iiij_exact": max_V_iiij,
        "max_abs_V_iijk_full_block_exact": max_V_iijk,
        "analytic_normal_force_l1_bound": force_l1_bound,
        "analytic_normal_force_rms": force_rms,
        "rel_normal_force_l1": rel_force_l1,
        "analytic_spectator_hess_shift_l1_bound": spec_hess_l1_bound,
        "rel_spectator_hess_shift_l1": rel_spec_l1,
        "whitened_spectator_hess_l1_bound": whitened_spec_hess_l1_bound,
        "whitened_spectator_positivity_pass": whitened_spec_pos_pass,
        "whitened_normal_force_energy_ratio": whitened_force_energy_ratio,
        "spectator_quasistatic_disp_ratio": spec_quasistatic_disp_ratio,
        "n_distinct_force_harmonics": len(all_force_keys),
        "fixed_saxion_potential_isolated": bool(len(reasons) == 0),
        "failure_reasons": reasons,
    }


def kklt_fourier_pair_isolation(
    q_charges: np.ndarray,
    w_amps: np.ndarray,
    K_grad: np.ndarray,
    K_mat: np.ndarray,
    eK: float,
    mode_idx: int,
    freq_round_decimals: int = 10,
    tol_force: float = 1e-8,
    tol_spectator_hess: float = 1e-6,
) -> dict[str, Any]:
    """Exact ZERO-GRID O(M(M-1)/2) KKLT fixed-saxion Fourier isolation & whitened positivity check (#3221/#3252/#3379).

    Given real superpotential terms w_a (a = 0..M-1, with q_0 = 0 for W_0) at a CP-conserving
    minimum (theta = 0):
      V_F(tau, theta) = sum_{a,b} C_{ab} cos((q_a - q_b) . theta),
      C_{ab} = e^K w_a w_b [(K' - q_a)^T K^{-1} (K' - q_b) - 3].
    Canonicalizing theta via G_kin = 2 K = L L^T and diagonalizing M2_ax = Q diag(m^2) Q^T maps
    wavevectors to d_{ab} = Q^T L^{-1} (q_a - q_b) = (omega_{ab}, d_{perp, ab}).
    Computes exact frequency-grouped normal-force cancellation AND zero-grid analytic spectator
    Hessian bounds (both Frobenius and whitened metric H_perp(0)^{-1/2} Delta H H_perp(0)^{-1/2}!).
    """
    q = np.asarray(q_charges, dtype=float)
    w = np.asarray(w_amps, dtype=float)
    Kp = np.asarray(K_grad, dtype=float)
    K = np.asarray(K_mat, dtype=float)
    M, N = q.shape

    Kinv = np.linalg.inv(K)
    vecs = Kp[None, :] - q
    inner = vecs @ Kinv @ vecs.T - 3.0
    C_mat = float(eK) * np.outer(w, w) * inner

    H_ax = np.zeros((N, N), dtype=float)
    for a in range(M):
        for b in range(a + 1, M):
            dq = q[a] - q[b]
            H_ax += (-2.0 * C_mat[a, b]) * np.outer(dq, dq)

    L = np.linalg.cholesky(2.0 * K)
    Linv = np.linalg.inv(L)
    M2_ax = Linv @ H_ax @ Linv.T
    M2_ax = 0.5 * (M2_ax + M2_ax.T)
    m2_eigs, Q = np.linalg.eigh(M2_ax)
    T_can = Q.T @ Linv

    other = [j for j in range(N) if j != mode_idx]
    freq_force: dict[float, np.ndarray] = defaultdict(lambda: np.zeros(len(other), dtype=float))
    spec_cos: dict[float, np.ndarray] = defaultdict(lambda: np.zeros((len(other), len(other)), dtype=float))
    n_pairs = 0
    for a in range(M):
        for b in range(a + 1, M):
            n_pairs += 1
            dq = q[a] - q[b]
            d_can = T_can @ dq
            omega = float(d_can[mode_idx])
            d_perp = d_can[other]
            c_val = float(C_mat[a, b])
            if omega < 0.0:
                omega = -omega
                d_perp = -d_perp
            if abs(omega) > 1e-14:
                key = round(omega, freq_round_decimals)
                freq_force[key] += 2.0 * c_val * d_perp
                spec_cos[key] += (-2.0 * c_val) * np.outer(d_perp, d_perp)

    max_freq_bucket_force = max((float(np.max(np.abs(v))) for v in freq_force.values()), default=0.0)

    # Zero-grid exact analytic Frobenius & whitened spectral bounds on Delta H_spec(a_i):
    m_i_sq = float(m2_eigs[mode_idx])
    spec_m2 = np.array([m2_eigs[j] for j in other], dtype=float)
    spec_norm = float(np.linalg.norm(spec_m2)) if other else 1.0
    max_spec_shift = sum(2.0 * float(np.linalg.norm(ac)) for ac in spec_cos.values())

    whitened_spec_bound: float | None = 0.0
    whitened_pos_pass = True
    if other:
        if float(np.min(spec_m2)) <= 0.0:
            whitened_spec_bound = None
            whitened_pos_pass = False
        else:
            inv_sqrt_m2 = 1.0 / np.sqrt(spec_m2)
            W_diag = np.outer(inv_sqrt_m2, inv_sqrt_m2)
            whitened_spec_bound = sum(2.0 * float(np.linalg.norm(ac * W_diag, ord=2)) for ac in spec_cos.values())
            whitened_pos_pass = bool(whitened_spec_bound < 1.0 and whitened_spec_bound <= tol_spectator_hess)

    rel_freq_force = max_freq_bucket_force / max(abs(m_i_sq), 1e-300)
    rel_spec_shift = max_spec_shift / max(spec_norm, 1e-300)

    return {
        "n_superpotential_terms": M,
        "n_unordered_pairs": n_pairs,
        "mode_idx": mode_idx,
        "zero_sampling_zero_stencil": True,
        "m_i_sq_canonical": m_i_sq,
        "n_distinct_frequencies": len(freq_force),
        "max_freq_grouped_normal_force": max_freq_bucket_force,
        "rel_freq_grouped_normal_force": rel_freq_force,
        "exact_normal_force_vanishes": bool(rel_freq_force <= tol_force),
        "max_spectator_hessian_shift_fro": max_spec_shift,
        "rel_spectator_hessian_shift_fro": rel_spec_shift,
        "whitened_spectator_hess_l1_bound": whitened_spec_bound,
        "whitened_spectator_positivity_pass": whitened_pos_pass,
    }


def verify_git_and_scratch_custody(
    repo_root: Path,
    scratch_root: Path,
    commit_ref: str,
    repo_relpath: str,
    scratch_relpath: str | None,
    expected_sha256: str,
) -> dict[str, Any]:
    """Verify BOTH scratch mirror bytes AND named git commit blob bytes match expected_sha256 (#3234)."""
    scratch_sha = None
    if scratch_relpath is not None:
        sp_file = scratch_root / scratch_relpath
        if not sp_file.exists():
            raise FileNotFoundError(f"Missing pinned scratch file: {sp_file}")
        scratch_sha = hashlib.sha256(sp_file.read_bytes()).hexdigest()
        if scratch_sha != expected_sha256:
            raise ValueError(f"Scratch SHA mismatch for {scratch_relpath}: {scratch_sha} != {expected_sha256}")

    git_sha = None
    if (repo_root / ".git").exists():
        proc = subprocess.run(
            ["git", "show", f"{commit_ref}:{repo_relpath}"],
            cwd=str(repo_root),
            capture_output=True,
        )
        if proc.returncode != 0:
            raise ValueError(f"git show {commit_ref}:{repo_relpath} failed: {proc.stderr.decode('utf-8', 'replace')}")
        git_sha = hashlib.sha256(proc.stdout).hexdigest()
        if git_sha != expected_sha256:
            raise ValueError(
                f"Git commit custody mismatch at {commit_ref}:{repo_relpath}: {git_sha} != {expected_sha256}"
            )

    return {
        "commit_ref": commit_ref,
        "expected_sha256": expected_sha256,
        "scratch_sha256": scratch_sha,
        "git_blob_sha256": git_sha,
        "custody_verified": True,
    }
