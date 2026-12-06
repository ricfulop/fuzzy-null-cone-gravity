"""Task E4: 105-Mode Exact-Rational BHSR Screen & Day-0 #9100/#9223/#9239 Trust-Boundary Gate Reduction.

Produces results/e4_105mode_link4_and_trust_boundary.json verifying:
  1. Exact-Fraction direct BHSR evaluation against pinned 036e2c03 (7887dd4) E-Axiverse-fa design_gate.json
     + verdict.py (separating binary64-indistinguishable Cyg_X1_Cnsrv 2*f_CD +- 1e-20 & 0.05*f_CD +- 1e-20).
  2. Non-uniform-Pfaffian benchmark 105-mode canonical axion screen on KS_106_4_17 R19 & R30 (explicitly
     tagged NOT physical vacuum; zero fabricated physical proxy spectra promoted to Gate 5!).
  3. Production fail-closed acyclic 3-layer ledger reducer `reduce_b8e_from_acyclic_manifest(...)` binding
     all 5 digest-verified physical records (E1, E2, E3, B8d D01 chambers_for_b8b, B8c C3 BBHL) with ZERO
     hardcoded gate booleans in `run_task_e4`, rejecting synthetic bundles, spoofed gates, unpinned scope
     certificates, and unpinned corridor fixtures -> OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL (Gate 5 OPEN).
  4. Separated non-production `reduce_b8e_synthetic_control_from_acyclic_manifest(...)` (`control_only=True`,
     `production_verdict_claimed=False`, no top-level `verdict`/`gate_5_credit`) testing 105-mod survive,
     single-mode EXCLUDED_95 veto, h11=105 header-spoof reject, and direct 104-of-105-row incomplete ledger
     held OPEN (#9143).
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from b8e_pins import (
    DEFAULT_SCRATCH_ROOT,
    eval_bbhl_kahler_metric_105,
    load_design_gate,
    load_verified_pin_bytes,
    load_verified_pin_json,
    parse_kappa_triples_float,
)
from verdict import (
    REQUIRED_GATES,
    REQUIRED_TASKS,
    dumps_strict_json,
    loads_strict_json,
    reduce_b8e_verdict,
)

MP_EV = 2.43536e27
MP_GEV = 2.43536e18

PHYSICAL_VACUUM_CLASSIFICATION = "PHYSICAL_VACUUM_CANDIDATE"
SYNTHETIC_CONTROL_CLASSIFICATION = "SYNTHETIC_PIPELINE_VERIFICATION_NOT_PHYSICAL_VACUUM"
BANNED_PHYSICAL_TOKENS: frozenset[str] = frozenset(
    {"SYNTHETIC", "CALIBRATION", "CONTROL", "MOCK", "PROXY", "FIXTURE", "PLACEHOLDER", "TEST", "DUMMY", "FAKE"}
)
BANNED_SCHEMA_TOKENS: frozenset[str] = frozenset(
    {"SYNTHETIC", "MOCK", "PROXY", "FIXTURE", "PLACEHOLDER", "TEST", "DUMMY", "FAKE"}
)
REQUIRED_PHYSICAL_EVIDENCE_SLOTS: frozenset[str] = frozenset(
    {
        "e1_b8d_intake_and_farkas_nogo",
        "e2_worldsheet_vs_pfaffian_frontier",
        "e3_210x210_hessian_and_218x218_schur",
        "b8d_chambers_for_b8b",
        "b8c_c3_bbhl_control",
    }
)
# Code-pinned immutable governance amendment B8e-AMD-02 pinning all 5 physical evidence digests
# AND the production Link-4 manifest/solution/corridor/owner trust root
# (#11423/#11439/#11451/#11456/#11467/#11471/#11472/#11476/#11480/#11490).
PINNED_AMD02_TRUST_ROOT_SHA256 = "582afba4e6ca41c3546cfe92d499e0367ca730869e0849a24e08a01caf5ebc4f"
PINNED_PHYSICAL_EVIDENCE_SHA256: dict[str, str] = {
    "e1_b8d_intake_and_farkas_nogo": "8476f6beb6f17a89b03e5b80612e0f9f656ce3f5a73b5199dd57b069d73af967",
    "e2_worldsheet_vs_pfaffian_frontier": "21d4dbb0c85c52c9fbc325f07567775592fdf3db46c5896d91cddc378b394c3c",
    "e3_210x210_hessian_and_218x218_schur": "2622b8053df55a0cf4f42e8a90b66e72f5c2baa23017cb7a57444fb871e6915e",
    "b8d_chambers_for_b8b": "e0a8eee8d0da769b3d4f4d176179547e9fab5cdaabf68833b3019b07e5906242",
    "b8c_c3_bbhl_control": "c60e402902717053c7496f460a06ad5a6435c72c1bbe4f40d8b8d95c0443d9f0",
}


def load_trusted_production_root(amendment_path: Path | None = None) -> dict[str, Any]:
    """Load and SHA-256-verify the frozen B8e-AMD-02 production trust-root governance amendment."""
    path = Path(amendment_path) if amendment_path is not None else (LANE_DIR / "amendment_02.json")
    if not path.is_file():
        raise FileNotFoundError(f"Missing required frozen trust-root amendment: {path}")
    raw = path.read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != PINNED_AMD02_TRUST_ROOT_SHA256:
        raise ValueError(
            f"Trusted production governance amendment SHA-256 mismatch: "
            f"{actual_sha} != {PINNED_AMD02_TRUST_ROOT_SHA256}"
        )
    doc = _loads_strict_decimal(raw.decode("utf-8"))
    if not isinstance(doc, dict) or doc.get("schema") != "wave25_B8e_amendment_02_v1":
        raise ValueError("Invalid B8e-AMD-02 governance amendment schema")
    root = doc.get("production_trust_root")
    if not isinstance(root, dict):
        raise ValueError("Missing production_trust_root in B8e-AMD-02")
    phys = root.get("physical_evidence_sha256")
    if not isinstance(phys, dict) or phys != PINNED_PHYSICAL_EVIDENCE_SHA256:
        raise ValueError("B8e-AMD-02 physical_evidence_sha256 disagrees with code-pinned constants")
    return root
REQUIRED_NON_AXION_CORRIDORS: frozenset[str] = frozenset(
    {
        "proton_decay",
        "primordial_r_and_axion_isocurvature",
        "thermal_axiverse_delta_neff",
        "bao_and_neutrino_mass",
        "short_range_gravity",
    }
)
REQUIRED_SCOPE_EVIDENCE_FLAGS: tuple[str, ...] = (
    "decisive_certificate",
    "fixed_saxion_potential_isolated",
    "whitened_spectator_positivity_pass",
    "saxion_decoupling_pass",
)
VALID_BHSR_MODE_STATUSES: frozenset[str] = frozenset(
    {"EXCLUDED_95", "WITHIN_SCREEN", "FLAGGED_SENSITIVITY", "OPEN"}
)


def _dump_canonical_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def _loads_strict_decimal(raw: str) -> Any:
    if "\x00" in raw or "\x7f" in raw:
        raise ValueError("NUL or DEL byte rejected")

    def _no_dup(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON object key rejected: {k!r}")
            out[k] = v
        return out

    def _reject_const(tok: str) -> Any:
        raise ValueError(f"Non-RFC-8259 constant rejected: {tok!r}")

    return json.loads(raw, object_pairs_hook=_no_dup, parse_constant=_reject_const, parse_float=Decimal)


def _to_exact_fraction(val: Any) -> Fraction:
    if type(val) is bool:
        raise TypeError("Bool rejected as numeric input")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, Decimal):
        if not val.is_finite():
            raise ValueError("Non-finite Decimal rejected")
        return Fraction(val)
    if isinstance(val, str):
        d = Decimal(val.strip())
        if not d.is_finite():
            raise ValueError(f"Non-finite numeric string rejected: {val!r}")
        return Fraction(d)
    if isinstance(val, float):
        if not math.isfinite(val):
            raise ValueError("Non-finite float rejected")
        return Fraction(Decimal(repr(val)))
    raise TypeError(f"Unsupported exact numeric type: {type(val).__name__}")


def _is_valid_sha256(val: Any) -> bool:
    return isinstance(val, str) and bool(re.fullmatch(r"[0-9a-f]{64}", val))


def _is_valid_commit_ref(val: Any) -> bool:
    return isinstance(val, str) and bool(re.fullmatch(r"[0-9a-f]{7,40}", val))


def _find_banned_token(text: str, token_set: frozenset[str]) -> str | None:
    for tok in re.split(r"[^A-Z0-9]+", text.upper()):
        if tok and tok in token_set:
            return tok
    return None


def _require_physical_classification(doc: dict[str, Any], label: str) -> None:
    cc = doc.get("control_classification")
    if cc != PHYSICAL_VACUUM_CLASSIFICATION:
        raise ValueError(
            f"Production reducer rejected {label}: control_classification must be "
            f"{PHYSICAL_VACUUM_CLASSIFICATION!r}, got {cc!r}"
        )
    for field, tset in (("classification", BANNED_PHYSICAL_TOKENS), ("schema", BANNED_SCHEMA_TOKENS)):
        if field in doc:
            val = doc[field]
            if not isinstance(val, str) or not val or _find_banned_token(val, tset) is not None:
                raise ValueError(f"Production reducer rejected {label}: invalid/non-physical {field}={val!r}")
    if "fabricated_proxy_spectrum_used" in doc and doc["fabricated_proxy_spectrum_used"] is not False:
        raise ValueError(f"Production reducer rejected {label}: fabricated_proxy_spectrum_used must be False")


def _reject_banned_artifact_markers(doc: dict[str, Any], label: str) -> None:
    for field, tset in (
        ("control_classification", BANNED_PHYSICAL_TOKENS),
        ("classification", BANNED_PHYSICAL_TOKENS),
        ("schema", BANNED_SCHEMA_TOKENS),
        ("schema_version", BANNED_SCHEMA_TOKENS),
    ):
        if field in doc:
            val = doc[field]
            if not isinstance(val, str) or _find_banned_token(val, tset) is not None:
                raise ValueError(f"Production reducer rejected {label}: non-physical {field}={val!r}")


def load_pinned_bhsr_gate_exact(scratch_root: Path = DEFAULT_SCRATCH_ROOT) -> dict[str, Any]:
    raw_g, _ = load_verified_pin_bytes("E_Axiverse_fa_design_gate", scratch_root=scratch_root)
    load_verified_pin_bytes("E_Axiverse_fa_verdict_py", scratch_root=scratch_root)
    return _loads_strict_decimal(raw_g.decode("utf-8"))


def _efold_corner_exceeds_exact(alpha: Fraction, spin: Fraction, amplitude: Fraction, requirement: Fraction) -> bool:
    if not (0 < alpha and 0 < spin < 1 and 0 < amplitude and requirement >= 0):
        return False
    b = amplitude * (spin - 2 * alpha) - requirement
    k = 2 * amplitude * alpha
    return b > 0 and b * b > k * k * (1 - spin * spin)


def _alpha_strict_lt_kerr_omega(alpha: Fraction, spin: Fraction) -> bool:
    rhs = spin - 2 * alpha
    return rhs > 0 and 4 * alpha * alpha * (1 - spin * spin) < rhs * rhs


def _alpha_le_kerr_omega(alpha: Fraction, spin: Fraction) -> bool:
    rhs = spin - 2 * alpha
    return rhs > 0 and 4 * alpha * alpha * (1 - spin * spin) <= rhs * rhs


def _parse_exact_positive_interval(val: Any, name: str) -> tuple[Fraction, Fraction]:
    if isinstance(val, list):
        if len(val) != 2:
            raise ValueError(f"{name} interval must have length 2")
        lo = _to_exact_fraction(val[0])
        hi = _to_exact_fraction(val[1])
        if lo <= 0 or hi < lo:
            raise ValueError(f"{name} interval invalid: [{lo}, {hi}]")
        return (lo, hi)
    s = _to_exact_fraction(val)
    if s <= 0:
        raise ValueError(f"{name} must be strictly positive, got {s}")
    return (s, s)


def evaluate_bhsr_exact_rational(
    m_a_eV: Any,
    f_pert_GeV: Any,
    gate: dict[str, Any],
) -> dict[str, Any]:
    """100% Exact-Fraction square-root-free BHSR evaluator matching pinned 036e2c03/7887dd4 E-Axiverse-fa rules."""
    m_lo, m_hi = _parse_exact_positive_interval(m_a_eV, "m_a_eV")
    f_lo, f_hi = _parse_exact_positive_interval(f_pert_GeV, "f_pert_GeV")

    constants = gate["physical_constants"]
    rules = gate["primary_sources"]["bhsr_physics_rules"]
    catalog = gate["primary_sources"]["bhsr_stellar_catalog"]

    e_sun = _to_exact_fraction(constants["solar_gravitational_energy_eV"])
    hbar = _to_exact_fraction(constants["hbar_eV_s"])
    sec_yr = _to_exact_fraction(constants["sec_per_julian_year"])
    t_sal = _to_exact_fraction(constants["salpeter_timescale_yr"])

    alpha_m1_cap = _to_exact_fraction(rules["m1_perturbative_alpha_max"])
    alpha_ext_cap = _to_exact_fraction(rules["extended_alpha_max"])
    efold_req = _to_exact_fraction(rules["efold_requirement"])
    bin_pref = _to_exact_fraction(rules["binary_disruption_prefactor"])
    safety_hi = _to_exact_fraction(rules["f_CD_safety_margin_factor"])
    quench_lo = _to_exact_fraction(rules["quenched_safety_factor_below_f_CD"])
    a_max_cap = _to_exact_fraction(rules["a_max_physical_cap"])
    f_ref = _to_exact_fraction(rules["f_CD_reference_GeV"])
    t_ref = _to_exact_fraction(rules["f_CD_t_ref_yr"])
    mu_ref = _to_exact_fraction(rules["f_CD_mu_ref_eV"])
    alpha_ref = _to_exact_fraction(rules["f_CD_alpha_ref"])
    a_ref = _to_exact_fraction(rules["f_CD_a_ref"])
    ext_f_floor = _to_exact_fraction(rules["stellar_extended_f_pert_sensitivity_floor_GeV"])

    conservative_bhs = sorted(
        (k, v) for k, v in catalog.items() if isinstance(v, dict) and v.get("role") == "conservative_day0_screen"
    )

    excluding_bhs: list[str] = []
    straddling_bhs: list[str] = []
    extended_m_bhs: list[str] = []
    all_quenched = True

    for bh_name, bh in conservative_bhs:
        m_c = _to_exact_fraction(bh["mass_Msun"])
        m_bh_lo = m_c - _to_exact_fraction(bh["mass_err_minus"])
        m_bh_hi = m_c + _to_exact_fraction(bh["mass_err_plus"])
        a_lo = _to_exact_fraction(bh.get("spin_lower_2sigma", bh.get("spin_lower_3sigma")))
        t_eff = min(_to_exact_fraction(bh["age_low_yr"]), t_sal)
        t_hi = min(_to_exact_fraction(bh["age_high_yr"]), t_sal)
        p_orb = _to_exact_fraction(bh["P_orb_days"])
        m_comp_hi = _to_exact_fraction(bh["M_comp_Msun"]) + _to_exact_fraction(bh.get("M_comp_err_plus", 0))

        alpha_box_lo = m_lo * m_bh_lo / e_sun
        alpha_box_hi = m_hi * m_bh_hi / e_sun

        bin_lo_p9 = (bin_pref**9) * (m_bh_lo**2) / (p_orb**2) / a_lo * (1 + m_comp_hi / m_bh_lo)
        bin_hi_any_p9 = (bin_pref**9) * (m_bh_hi**2) / (p_orb**2) / a_max_cap

        corner_ok = []
        for m_ax in (m_lo, m_hi):
            for m_bh in (m_bh_lo, m_bh_hi):
                al = m_ax * m_bh / e_sun
                amp = (al**8) * m_ax * t_eff * sec_yr / (24 * hbar)
                corner_ok.append(_efold_corner_exceeds_exact(al, a_lo, amp, efold_req))

        fcd_worst_p4 = (
            (f_ref**4)
            * ((t_ref / t_eff) ** 2)
            * ((mu_ref / m_lo) ** 2)
            * ((alpha_ref / alpha_box_lo) ** 10)
            * ((a_ref / a_lo) ** 3)
        )
        fcd_best_p4 = (
            (f_ref**4)
            * ((t_ref / t_hi) ** 2)
            * ((mu_ref / m_hi) ** 2)
            * ((alpha_ref / alpha_box_hi) ** 10)
            * ((a_ref / a_max_cap) ** 3)
        )

        if not ((f_hi**4) < (quench_lo**4) * fcd_best_p4):
            all_quenched = False

        in_full_m1 = (
            alpha_box_hi <= alpha_m1_cap
            and _alpha_strict_lt_kerr_omega(alpha_box_hi, a_lo)
            and (alpha_box_lo**9 >= bin_lo_p9)
            and all(corner_ok)
        )
        if in_full_m1 and ((f_lo**4) > (safety_hi**4) * fcd_worst_p4):
            excluding_bhs.append(bh_name)

        mass_overlaps_m1 = (
            (alpha_box_hi**9 >= bin_hi_any_p9)
            and (alpha_box_lo <= alpha_m1_cap)
            and _alpha_le_kerr_omega(alpha_box_lo, a_lo)
        )
        if mass_overlaps_m1 and any(corner_ok) and ((f_hi**4) >= (quench_lo**4) * fcd_best_p4):
            if bh_name not in excluding_bhs:
                straddling_bhs.append(bh_name)

        if alpha_box_lo > alpha_m1_cap and alpha_box_hi <= alpha_ext_cap and f_lo >= ext_f_floor:
            extended_m_bhs.append(bh_name)

    if excluding_bhs:
        return {
            "status": "EXCLUDED_95",
            "evaluation_method": "exact_rational_direct_bhsr_v1",
            "exact_excluding_bhs": sorted(excluding_bhs),
        }

    smbh_lo, smbh_hi = (_to_exact_fraction(x) for x in rules["smbh_reference_band_eV"])
    st_lo, st_hi = (_to_exact_fraction(x) for x in rules["stellar_full_sensitivity_band_eV"])
    smbh_f_floor = _to_exact_fraction(rules["smbh_f_pert_sensitivity_floor_GeV"])

    disjoint_smbh = m_hi < smbh_lo or m_lo > smbh_hi
    disjoint_stellar = m_hi < st_lo or m_lo > st_hi

    if disjoint_smbh and disjoint_stellar:
        return {"status": "WITHIN_SCREEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if disjoint_smbh and conservative_bhs and all_quenched:
        return {"status": "WITHIN_SCREEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if disjoint_stellar and f_hi < smbh_f_floor:
        return {"status": "WITHIN_SCREEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if straddling_bhs:
        return {
            "status": "OPEN",
            "evaluation_method": "exact_rational_direct_bhsr_v1",
            "exact_excluding_bhs": [],
            "straddling_bhs": sorted(straddling_bhs),
        }
    if m_lo >= smbh_lo and m_hi <= smbh_hi and f_lo >= smbh_f_floor:
        return {"status": "FLAGGED_SENSITIVITY", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}
    if extended_m_bhs:
        return {
            "status": "FLAGGED_SENSITIVITY",
            "evaluation_method": "exact_rational_direct_bhsr_v1",
            "exact_excluding_bhs": [],
            "extended_bhs": sorted(extended_m_bhs),
        }
    return {"status": "OPEN", "evaluation_method": "exact_rational_direct_bhsr_v1", "exact_excluding_bhs": []}


def load_ks106_geometry_registry(scratch_root: Path = DEFAULT_SCRATCH_ROOT) -> dict[tuple[str, str, str], dict[str, Any]]:
    """Load SHA-256-verified KS_106_4_17 geometry registry from pinned B1c_results."""
    b1c_doc, b1c_sha = load_verified_pin_json("B1c_results", scratch_root=scratch_root)
    reg: dict[tuple[str, str, str], dict[str, Any]] = {}
    for mark in b1c_doc["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]:
        mid = str(mark["mark_id"])
        fsha = str(mark["primal_fan_sha256"])
        stype = str(mark["S_type"])
        h11 = int(mark["h11"])
        reg[(mid, fsha, stype)] = {
            "mark_id": mid,
            "polytope_id": str(mark["polytope_id"]),
            "primal_fan_sha256": fsha,
            "S_type": stype,
            "h11": h11,
            "source_handoff_sha256": b1c_sha,
        }
    return reg


def _verify_physical_base_gates(
    candidate_id: str,
    bound_fan_sha: str,
    manifest: dict[str, Any],
    base_physics_gates: dict[str, Any],
    physical_evidence_blobs: dict[str, bytes] | None,
    *,
    pinned_physical_shas: dict[str, str] | None = None,
) -> dict[str, str]:
    exp_phys = manifest.get("expected_physical_evidence_sha256")
    if not isinstance(exp_phys, dict) or set(exp_phys.keys()) != REQUIRED_PHYSICAL_EVIDENCE_SLOTS:
        raise ValueError(
            f"Production reducer requires expected_physical_evidence_sha256 covering {sorted(REQUIRED_PHYSICAL_EVIDENCE_SLOTS)}"
        )
    if not isinstance(physical_evidence_blobs, dict) or set(physical_evidence_blobs.keys()) != REQUIRED_PHYSICAL_EVIDENCE_SLOTS:
        raise ValueError(
            f"Production reducer requires digest-bound physical_evidence_blobs covering {sorted(REQUIRED_PHYSICAL_EVIDENCE_SLOTS)}"
        )
    trusted_phys = (
        pinned_physical_shas
        if pinned_physical_shas is not None
        else load_trusted_production_root()["physical_evidence_sha256"]
    )

    docs: dict[str, dict[str, Any]] = {}
    shas: dict[str, str] = {}
    for slot in sorted(REQUIRED_PHYSICAL_EVIDENCE_SLOTS):
        pinned_sha = trusted_phys[slot]
        if not _is_valid_sha256(exp_phys[slot]):
            raise ValueError(f"Invalid expected SHA for {slot!r}")
        if exp_phys[slot] != pinned_sha:
            raise ValueError(
                f"Production reducer rejected unpinned/forged physical evidence SHA-256 on {slot!r}: "
                f"manifest declares {exp_phys[slot]} != trusted {pinned_sha} (#11423/#11456/#11476)"
            )
        blob = physical_evidence_blobs[slot]
        if not isinstance(blob, (bytes, bytearray)):
            raise TypeError(f"physical_evidence_blobs[{slot!r}] must be bytes")
        actual = hashlib.sha256(bytes(blob)).hexdigest()
        if actual != pinned_sha:
            raise ValueError(f"Physical evidence SHA mismatch on {slot!r}: {actual} != {pinned_sha}")
        doc = _loads_strict_decimal(bytes(blob).decode("utf-8"))
        if not isinstance(doc, dict):
            raise ValueError(f"Physical evidence {slot!r} must be JSON object")
        _reject_banned_artifact_markers(doc, f"physical evidence {slot}")
        docs[slot] = doc
        shas[slot] = actual

    non_l4 = [k for k in REQUIRED_GATES if not k.startswith("link4_")]
    for g in non_l4:
        if g not in base_physics_gates or type(base_physics_gates[g]) is not bool:
            raise TypeError(f"base_physics_gates[{g!r}] must be strictly bool")

    e1_ok = bool(docs["e1_b8d_intake_and_farkas_nogo"].get("e1_summary", {}).get("e1_b8d_intake_and_farkas_nogo_verified") is True)
    e2_s = docs["e2_worldsheet_vs_pfaffian_frontier"].get("e2_summary", {})
    e2_ok = bool(e2_s.get("e2_bbhl_metric_and_pareto_frontier_verified") is True)
    e2_ctrl_vac = bool(e2_s.get("b8e_controlled_worldsheet_and_pfaffian_vacuum_available") is True)

    b8d_ch = docs["b8d_chambers_for_b8b"].get("chambers", {})
    # Match B8d chamber EXCLUSIVELY by exact primal_fan_sha256 == bound_fan_sha (#11467/#11471/#11476/#11482)
    matched_b8d = [
        rec
        for rec in b8d_ch.values()
        if isinstance(rec, dict) and rec.get("primal_fan_sha256") == bound_fan_sha
    ]
    b8d_aligned = bool(matched_b8d and any(rec.get("stretched_aligned_feasible") is True for rec in matched_b8d))

    b8c_prev = docs["b8c_c3_bbhl_control"].get("chamber_verdicts_preview", {})
    b8c_ok = bool(
        isinstance(b8c_prev.get("KS_106_4_17"), dict)
        and b8c_prev["KS_106_4_17"].get("alpha_prime_gv_control_certified") is True
    )

    e3_s = docs["e3_210x210_hessian_and_218x218_schur"].get("e3_summary", {})
    e3_phys_vac = bool(e3_s.get("physical_controlled_vacuum_found") is True)
    e3_schur_phys = bool(e3_s.get("coupled_218x218_d7_position_schur_certified_for_physical_vacuum") is True)

    certified = {
        "e1_b8d_intake_and_farkas_nogo_verified": e1_ok,
        "e2_bbhl_metric_and_pareto_frontier_verified": e2_ok,
        "b8e_controlled_worldsheet_and_pfaffian_vacuum_available": bool(e2_ctrl_vac and (b8d_aligned or e3_phys_vac)),
        "b8c_alpha_prime_and_gv_control_certified": b8c_ok,
        "forward_105mod_diw_converged_and_x_gt_2": bool(e2_ctrl_vac and e3_phys_vac),
        "hessian_210x210_fd_verified_pos_def": bool(e2_ctrl_vac and e3_phys_vac),
        "coupled_218x218_d7_position_schur_certified": bool(e2_ctrl_vac and e3_schur_phys),
        "physical_19_k3_e3_pfaffians_and_local_S_ds_uplift_verified": bool(e2_ctrl_vac and e3_phys_vac and e3_schur_phys),
    }
    for g in non_l4:
        if base_physics_gates[g] is True and not certified[g]:
            raise ValueError(
                f"Production reducer rejected unproven base_physics_gates[{g!r}]=True: "
                f"contradicts digest-bound physical evidence for {candidate_id!r}"
            )
    return shas


def _reduce_b8e_acyclic_core(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    manifest_bytes: bytes,
    expected_manifest_sha256: str,
    solution_bytes: bytes,
    corridor_evidence_blobs: dict[str, bytes],
    *,
    synthetic_control_mode: bool,
    physical_evidence_blobs: dict[str, bytes] | None = None,
    scope_certificate_blobs: dict[str, bytes] | None = None,
    corridor_owner_blobs: dict[str, bytes] | None = None,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    _trusted_root: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if not _is_valid_sha256(expected_manifest_sha256):
        raise ValueError("Invalid expected_manifest_sha256")
    actual_man_sha = hashlib.sha256(manifest_bytes).hexdigest()
    if actual_man_sha != expected_manifest_sha256:
        raise ValueError("Manifest SHA mismatch")
    manifest = _loads_strict_decimal(manifest_bytes.decode("utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("Manifest must be JSON object")

    if synthetic_control_mode:
        if manifest.get("control_classification") != SYNTHETIC_CONTROL_CLASSIFICATION:
            raise ValueError("Synthetic control reducer requires SYNTHETIC_PIPELINE_VERIFICATION_NOT_PHYSICAL_VACUUM manifest")
    else:
        _require_physical_classification(manifest, "manifest")

    candidate_id = str(manifest.get("candidate_id", ""))
    fan_sha = manifest.get("primal_fan_sha256")
    s_type = manifest.get("S_type")
    src_sha = manifest.get("source_handoff_sha256")
    h11_man = manifest.get("h11")
    if type(h11_man) is not int or h11_man <= 1:
        raise ValueError(f"Manifest h11 must be native int > 1, got {h11_man!r}")
    if not _is_valid_sha256(fan_sha) or not isinstance(s_type, str) or not _is_valid_sha256(src_sha):
        raise ValueError("Manifest missing valid upstream geometry binding fields")

    reg = load_ks106_geometry_registry(scratch_root)
    reg_key = (candidate_id, fan_sha, s_type)
    if reg_key not in reg:
        raise ValueError(f"Candidate geometry key {reg_key!r} not in code-pinned B1c registry")
    reg_entry = reg[reg_key]
    if src_sha != reg_entry["source_handoff_sha256"]:
        raise ValueError("Manifest source_handoff_sha256 mismatch")
    h11 = int(reg_entry["h11"])
    if h11_man != h11:
        raise ValueError(f"Manifest h11 ({h11_man}) disagrees with pinned upstream h11 ({h11})")

    trusted_root: dict[str, Any] | None = None
    verified_phys_shas: dict[str, str] | None = None
    if not synthetic_control_mode:
        trusted_root = _trusted_root if _trusted_root is not None else load_trusted_production_root()
        verified_phys_shas = _verify_physical_base_gates(
            candidate_id=candidate_id,
            bound_fan_sha=fan_sha,
            manifest=manifest,
            base_physics_gates=base_physics_gates,
            physical_evidence_blobs=physical_evidence_blobs,
            pinned_physical_shas=trusted_root["physical_evidence_sha256"],
        )

    expected_bulk_modes = manifest.get("expected_bulk_modes")
    if type(expected_bulk_modes) is not int or expected_bulk_modes != h11 - 1:
        raise ValueError(f"Manifest expected_bulk_modes ({expected_bulk_modes!r}) != h11 - 1 ({h11 - 1})")

    exp_sol_sha = manifest.get("solution_sha256")
    actual_sol_sha = hashlib.sha256(solution_bytes).hexdigest()
    if not _is_valid_sha256(exp_sol_sha) or actual_sol_sha != exp_sol_sha:
        raise ValueError("Solution bytes SHA mismatch")
    solution = _loads_strict_decimal(solution_bytes.decode("utf-8"))
    if not isinstance(solution, dict):
        raise ValueError("Solution must be JSON object")
    if synthetic_control_mode:
        if solution.get("control_classification") != SYNTHETIC_CONTROL_CLASSIFICATION:
            raise ValueError("Synthetic control reducer requires SYNTHETIC_PIPELINE_VERIFICATION_NOT_PHYSICAL_VACUUM solution")
    else:
        _require_physical_classification(solution, "solution")
    if solution.get("candidate_id") != candidate_id or solution.get("expected_bulk_modes") != expected_bulk_modes:
        raise ValueError("Solution candidate_id or expected_bulk_modes mismatch")

    mode_certs = solution.get("mode_certificates")
    if not isinstance(mode_certs, list):
        raise ValueError("mode_certificates must be a list")

    bhsr_gate = load_pinned_bhsr_gate_exact(scratch_root)
    seen_ids: set[int] = set()
    excl_modes: list[dict[str, Any]] = []
    open_modes: list[int] = []
    surv_modes: list[int] = []
    flag_modes: list[int] = []

    for rec in mode_certs:
        if not isinstance(rec, dict):
            raise TypeError("mode certificate must be dict")
        mid = rec.get("mode_id")
        if type(mid) is not int or not (0 <= mid < expected_bulk_modes) or mid in seen_ids:
            raise ValueError(f"Invalid or duplicate mode_id: {mid!r}")
        seen_ids.add(mid)
        sv = rec.get("scope_verified")
        if type(sv) is not bool:
            raise TypeError("scope_verified must be strictly bool")
        ev = rec.get("scope_evidence")
        ev_ok = isinstance(ev, dict) and all(ev.get(flag) is True for flag in REQUIRED_SCOPE_EVIDENCE_FLAGS)
        if sv is not True or not ev_ok:
            open_modes.append(mid)
            continue
        if not synthetic_control_mode:
            assert isinstance(ev, dict)
            csha = ev.get("certificate_sha256")
            pref = ev.get("provenance_commit_ref")
            if not _is_valid_sha256(csha) or not _is_valid_commit_ref(pref):
                raise ValueError(f"Production mode {mid} missing digest-bound certificate_sha256/provenance_commit_ref")
            if not isinstance(scope_certificate_blobs, dict) or csha not in scope_certificate_blobs:
                raise ValueError(f"Production mode {mid} missing scope_certificate_blobs[{csha!r}]")
            cblob = bytes(scope_certificate_blobs[csha])
            if hashlib.sha256(cblob).hexdigest() != csha:
                raise ValueError(f"Mode {mid} scope certificate SHA mismatch")
            cdoc = _loads_strict_decimal(cblob.decode("utf-8"))
            _require_physical_classification(cdoc, f"mode {mid} scope certificate")
            if cdoc.get("candidate_id") != candidate_id or cdoc.get("mode_id") != mid or cdoc.get("provenance_commit_ref") != pref:
                raise ValueError(f"Mode {mid} scope certificate identity mismatch")

        rep = evaluate_bhsr_exact_rational(rec["m_a_eV"], rec["f_pert_GeV"], gate=bhsr_gate)
        st = rep["status"]
        if "bhsr_status" in rec and rec["bhsr_status"] != st:
            raise ValueError(f"Mode {mid} claimed status {rec['bhsr_status']!r} != replay {st!r}")
        if st == "EXCLUDED_95":
            excl_modes.append({"mode_id": mid, "exact_excluding_bhs": rep["exact_excluding_bhs"]})
        elif st == "WITHIN_SCREEN":
            surv_modes.append(mid)
        elif st == "FLAGGED_SENSITIVITY":
            flag_modes.append(mid)
        else:
            open_modes.append(mid)

    exp_corr = manifest.get("expected_corridor_evidence_sha256")
    if not isinstance(exp_corr, dict):
        raise ValueError("Manifest expected_corridor_evidence_sha256 must be dict")
    excl_corrs: list[str] = []
    surv_corrs: set[str] = set()
    open_corrs: list[str] = []
    verified_corridor_owner_shas: dict[str, str] = {}

    for cid, blob in corridor_evidence_blobs.items():
        if cid not in REQUIRED_NON_AXION_CORRIDORS or cid not in exp_corr:
            raise ValueError(f"Unknown or unpinned corridor {cid!r}")
        b_bytes = bytes(blob)
        if hashlib.sha256(b_bytes).hexdigest() != exp_corr[cid]:
            raise ValueError(f"Corridor {cid!r} SHA mismatch")
        cdoc = _loads_strict_decimal(b_bytes.decode("utf-8"))
        if not synthetic_control_mode:
            _require_physical_classification(cdoc, f"corridor {cid}")
        if cdoc.get("corridor_id") != cid or cdoc.get("candidate_id") != candidate_id or cdoc.get("solution_sha256") != actual_sol_sha:
            raise ValueError(f"Corridor {cid!r} binding mismatch")
        ver = cdoc.get("verified")
        if type(ver) is not bool:
            raise TypeError(f"Corridor {cid!r} verified must be bool")
        cst = cdoc.get("status")
        if cst not in ("EXCLUDED", "SURVIVES_DAY0", "OPEN", "NOT_APPLICABLE"):
            raise ValueError(f"Corridor {cid!r} invalid status {cst!r}")
        if ver is not True:
            open_corrs.append(cid)
            continue
        if not synthetic_control_mode:
            osha = cdoc.get("owner_evidence_sha256")
            oref = cdoc.get("owner_commit_ref")
            if not _is_valid_sha256(osha) or not _is_valid_commit_ref(oref):
                raise ValueError(f"Production corridor {cid!r} missing owner_evidence_sha256/owner_commit_ref")
            if not isinstance(corridor_owner_blobs, dict) or cid not in corridor_owner_blobs:
                raise ValueError(f"Production corridor {cid!r} missing corridor_owner_blobs[{cid!r}]")
            ob = bytes(corridor_owner_blobs[cid])
            actual_osha = hashlib.sha256(ob).hexdigest()
            if actual_osha != osha:
                raise ValueError(f"Corridor {cid!r} owner blob SHA mismatch")
            _reject_banned_artifact_markers(_loads_strict_decimal(ob.decode("utf-8")), f"corridor {cid} owner")
            verified_corridor_owner_shas[cid] = actual_osha
        if cst == "EXCLUDED":
            excl_corrs.append(cid)
        elif cst == "SURVIVES_DAY0":
            surv_corrs.add(cid)
        else:
            open_corrs.append(cid)

    # Production trust-root closure (#11423/#11456/#11476/#11480/#11490): bind manifest, solution,
    # corridor, and corridor-owner digests to frozen B8e-AMD-02 before computing Link-4 gates.
    if not synthetic_control_mode:
        assert trusted_root is not None
        pinned_sol_sha = trusted_root["solution_sha256"]
        pinned_corr_shas = trusted_root["expected_corridor_evidence_sha256"]
        pinned_owner_shas = trusted_root["expected_corridor_owner_evidence_sha256"]
        pinned_man_sha = trusted_root["expected_manifest_sha256"]
        if actual_sol_sha != pinned_sol_sha:
            raise ValueError(
                f"Production reducer rejected unpinned/forged solution SHA-256: "
                f"{actual_sol_sha} != trusted {pinned_sol_sha} (#11480/#11490)"
            )
        if exp_corr != pinned_corr_shas:
            raise ValueError(
                "Production reducer rejected unpinned/forged corridor evidence SHA-256 map (#11480/#11490)"
            )
        for cid, actual_osha in verified_corridor_owner_shas.items():
            if pinned_owner_shas.get(cid) != actual_osha:
                raise ValueError(
                    f"Production reducer rejected unpinned/forged corridor {cid!r} owner SHA-256: "
                    f"{actual_osha} != trusted {pinned_owner_shas.get(cid)!r} (#11480/#11490)"
                )
        if actual_man_sha != pinned_man_sha or expected_manifest_sha256 != pinned_man_sha:
            raise ValueError(
                f"Production reducer rejected unpinned/forged manifest SHA-256: "
                f"{actual_man_sha} != trusted {pinned_man_sha} (#11423/#11456/#11490)"
            )

    missing_corrs = sorted(set(exp_corr.keys()) - set(corridor_evidence_blobs.keys()))
    corrs_ok = surv_corrs == REQUIRED_NON_AXION_CORRIDORS and not open_corrs and not missing_corrs
    any_excl = bool(excl_modes or excl_corrs)
    full_ledger = len(mode_certs) == expected_bulk_modes and len(seen_ids) == expected_bulk_modes
    all_surv = bool((not any_excl) and full_ledger and len(surv_modes) == expected_bulk_modes and not flag_modes and not open_modes and corrs_ok)

    gates = {k: base_physics_gates[k] for k in REQUIRED_GATES if not k.startswith("link4_")}
    gates["link4_any_mode_or_corridor_excluded"] = any_excl
    gates["link4_all_105_modes_and_corridors_survives_day0"] = all_surv
    out = reduce_b8e_verdict(task_status, gates)

    audit = {
        "control_only": synthetic_control_mode,
        "candidate_id": candidate_id,
        "h11_derived": h11,
        "expected_bulk_modes": expected_bulk_modes,
        "n_mode_rows": len(mode_certs),
        "full_mode_ledger": full_ledger,
        "verified_surviving_mode_count": len(surv_modes),
        "decisive_excluded_modes": sorted(excl_modes, key=lambda x: x["mode_id"]),
        "corridors_all_survive": corrs_ok,
    }
    if verified_phys_shas is not None:
        audit["verified_physical_evidence_sha256"] = verified_phys_shas
        audit["trusted_governance_amendment_sha256"] = (
            PINNED_AMD02_TRUST_ROOT_SHA256 if _trusted_root is None else None
        )
        audit["trusted_root_override"] = _trusted_root is not None

    if synthetic_control_mode:
        return {
            "control_only": True,
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "production_verdict_claimed": False,
            "synthetic_control_verdict": out["verdict"],
            "synthetic_gate_5_credit": out["gate_5_credit"],
            "acyclic_manifest_audit": audit,
        }
    out["control_only"] = False
    out["control_classification"] = PHYSICAL_VACUUM_CLASSIFICATION
    out["acyclic_manifest_audit"] = audit
    return out


def reduce_b8e_from_acyclic_manifest(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    manifest_bytes: bytes,
    expected_manifest_sha256: str,
    solution_bytes: bytes,
    corridor_evidence_blobs: dict[str, bytes],
    *,
    physical_evidence_blobs: dict[str, bytes] | None = None,
    scope_certificate_blobs: dict[str, bytes] | None = None,
    corridor_owner_blobs: dict[str, bytes] | None = None,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    _trusted_root: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Production fail-closed acyclic Link 4 reducer for Lane B8e (#9100/#9223/#9239 hardened from Day 0)."""
    return _reduce_b8e_acyclic_core(
        task_status,
        base_physics_gates,
        manifest_bytes,
        expected_manifest_sha256,
        solution_bytes,
        corridor_evidence_blobs,
        synthetic_control_mode=False,
        physical_evidence_blobs=physical_evidence_blobs,
        scope_certificate_blobs=scope_certificate_blobs,
        corridor_owner_blobs=corridor_owner_blobs,
        scratch_root=scratch_root,
    )


def reduce_b8e_synthetic_control_from_acyclic_manifest(
    task_status: dict[str, str],
    base_physics_gates: dict[str, Any],
    manifest_bytes: bytes,
    expected_manifest_sha256: str,
    solution_bytes: bytes,
    corridor_evidence_blobs: dict[str, bytes],
    *,
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
) -> dict[str, Any]:
    """Explicitly separated non-production synthetic control reducer returning control_only=True."""
    return _reduce_b8e_acyclic_core(
        task_status,
        base_physics_gates,
        manifest_bytes,
        expected_manifest_sha256,
        solution_bytes,
        corridor_evidence_blobs,
        synthetic_control_mode=True,
        scratch_root=scratch_root,
    )


def _build_synthetic_105_bundle(
    mark_rec: dict[str, Any],
    h11_declared: int,
    n_rows: int,
    inject_excluded: bool = False,
) -> tuple[bytes, str, bytes, dict[str, bytes]]:
    scope_ev = {k: True for k in REQUIRED_SCOPE_EVIDENCE_FLAGS}
    modes = []
    for i in range(n_rows):
        if inject_excluded and i == 0:
            m_s, f_s = "6.5e-13", "1e16"
        else:
            m_s, f_s = "1e-6", "1e12"
        modes.append({"mode_id": i, "scope_verified": True, "scope_evidence": scope_ev, "m_a_eV": m_s, "f_pert_GeV": f_s})
    sol_b = _dump_canonical_bytes(
        {
            "schema": "b8e_synthetic_solution_v1",
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "candidate_id": mark_rec["mark_id"],
            "expected_bulk_modes": h11_declared - 1,
            "mode_certificates": modes,
        }
    )
    sol_sha = hashlib.sha256(sol_b).hexdigest()
    corr_b: dict[str, bytes] = {}
    corr_shas: dict[str, str] = {}
    for cid in sorted(REQUIRED_NON_AXION_CORRIDORS):
        cb = _dump_canonical_bytes(
            {
                "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
                "corridor_id": cid,
                "candidate_id": mark_rec["mark_id"],
                "solution_sha256": sol_sha,
                "verified": True,
                "status": "SURVIVES_DAY0",
            }
        )
        corr_b[cid] = cb
        corr_shas[cid] = hashlib.sha256(cb).hexdigest()
    man_b = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "candidate_id": mark_rec["mark_id"],
            "h11": h11_declared,
            "expected_bulk_modes": h11_declared - 1,
            "primal_fan_sha256": mark_rec["primal_fan_sha256"],
            "S_type": mark_rec["S_type"],
            "source_handoff_sha256": mark_rec["source_handoff_sha256"],
            "solution_sha256": sol_sha,
            "expected_corridor_evidence_sha256": corr_shas,
        }
    )
    return man_b, hashlib.sha256(man_b).hexdigest(), sol_b, corr_b


def _screen_nonuniform_pfaffian_105_modes(
    ch: dict[str, Any],
    xi_bbhl: float,
    bhsr_gate: dict[str, Any],
) -> dict[str, Any]:
    """Screen all 105 canonical axions of the non-uniform-Pfaffian w[72] benchmark via exact-Fraction BHSR."""
    n = 105
    bulk = ch["bulk_rays_105"]
    so8_set = set(ch["so8_rays_23"])
    a_vec = 2.0 * math.pi / np.array([6.0 if r in so8_set else 1.0 for r in bulk], dtype=float)
    w72 = ch["b1c_witness_same_frame_scales_cy3"]["w72"]
    gs = float(w72["g_s"])
    W0 = float(w72["W0_abs_dkm"])
    xi_hat = xi_bbhl / (gs ** 1.5)
    t_E = np.array(ch["stretched_cy3_tip_t_105"], dtype=float) / math.sqrt(gs)
    met = eval_bbhl_kahler_metric_105(t_E, parse_kappa_triples_float(ch["kappa_sparse_105"]), xi_hat, n=n)
    K_vec, K_mat, K_inv, Vt = met["K_vec"], met["K_mat"], met["K_inv"], met["V_tilde"]
    W_val = W0 / (1.0 - float(np.sum(K_vec / a_vec)))
    X_inst = (K_vec / a_vec) * W_val
    Z_mat = np.diag((a_vec ** 2) * X_inst) + K_mat * W_val - np.outer(K_vec, K_vec) * W_val
    Z_mat = 0.5 * (Z_mat + Z_mat.T)
    L_K_inv = np.linalg.inv(np.linalg.cholesky(K_mat))
    X_can = 0.5 * ((L_K_inv @ Z_mat @ L_K_inv.T) + (L_K_inv @ Z_mat @ L_K_inv.T).T) / W_val
    eigs_X = np.linalg.eigvalsh(X_can)
    eK = (gs / (8.0 * math.pi)) / (Vt * Vt)
    m32_eV = math.sqrt(eK) * abs(W_val) * MP_EV
    m_ax_eV = np.sort(np.sqrt(np.maximum(eigs_X ** 2 + eigs_X - 2.0, 0.0))) * m32_eV
    # Conservative exact kinetic eigen-scales for f_a: sqrt(2 * eig_K) * Mp / (2 pi)
    f_eig_GeV = np.sort(np.sqrt(2.0 * np.linalg.eigvalsh(K_mat))) * MP_GEV / (2.0 * math.pi)
    counts: dict[str, int] = {}
    for i in range(n):
        st = evaluate_bhsr_exact_rational(f"{m_ax_eV[i]:.8e}", f"{f_eig_GeV[i]:.8e}", gate=bhsr_gate)["status"]
        counts[st] = counts.get(st, 0) + 1
    return {
        "classification": "NON_UNIFORM_PFAFFIAN_BENCHMARK_NOT_PHYSICAL_VACUUM",
        "n_modes_screened": n,
        "m_ax_min_eV": float(m_ax_eV[0]),
        "m_ax_max_eV": float(m_ax_eV[-1]),
        "f_eig_min_GeV": float(f_eig_GeV[0]),
        "f_eig_max_GeV": float(f_eig_GeV[-1]),
        "exact_rational_bhsr_status_counts": counts,
    }


def run_task_e4(
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    write_output: bool = True,
) -> dict[str, Any]:
    e1_bytes = (LANE_DIR / "results" / "e1_b8d_intake_and_farkas_nogo.json").read_bytes()
    e2_bytes = (LANE_DIR / "results" / "e2_worldsheet_vs_pfaffian_frontier.json").read_bytes()
    e3_bytes = (LANE_DIR / "results" / "e3_210x210_hessian_and_218x218_schur.json").read_bytes()
    b8d_bytes, _ = load_verified_pin_bytes("B8d_D01_chambers_for_b8b", scratch_root=scratch_root)
    b8c_bytes, _ = load_verified_pin_bytes("B8c_D08_c3_bbhl_control", scratch_root=scratch_root)

    e1 = loads_strict_json(e1_bytes.decode("utf-8"))
    e2 = loads_strict_json(e2_bytes.decode("utf-8"))
    e3 = loads_strict_json(e3_bytes.decode("utf-8"))
    b8d = loads_strict_json(b8d_bytes.decode("utf-8"))
    b8c = loads_strict_json(b8c_bytes.decode("utf-8"))

    # Programmatically derive EVERY physical gate from the 5 digest-verified artifacts (ZERO hardcoded booleans!)
    e1_ok = bool(e1["e1_summary"]["e1_b8d_intake_and_farkas_nogo_verified"] is True)
    e2_ok = bool(e2["e2_summary"]["e2_bbhl_metric_and_pareto_frontier_verified"] is True)
    ctrl_vac = bool(e2["e2_summary"]["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"] is True)
    b8c_ok = bool(b8c["chamber_verdicts_preview"]["KS_106_4_17"]["alpha_prime_gv_control_certified"] is True)
    e3_phys_vac = bool(e3["e3_summary"]["physical_controlled_vacuum_found"] is True)
    e3_schur_phys = bool(e3["e3_summary"]["coupled_218x218_d7_position_schur_certified_for_physical_vacuum"] is True)

    physical_gates = {
        "e1_b8d_intake_and_farkas_nogo_verified": e1_ok,
        "e2_bbhl_metric_and_pareto_frontier_verified": e2_ok,
        "b8e_controlled_worldsheet_and_pfaffian_vacuum_available": ctrl_vac,
        "b8c_alpha_prime_and_gv_control_certified": b8c_ok,
        "forward_105mod_diw_converged_and_x_gt_2": bool(ctrl_vac and e3_phys_vac),
        "hessian_210x210_fd_verified_pos_def": bool(ctrl_vac and e3_phys_vac),
        "coupled_218x218_d7_position_schur_certified": bool(ctrl_vac and e3_schur_phys),
        "physical_19_k3_e3_pfaffians_and_local_S_ds_uplift_verified": bool(ctrl_vac and e3_phys_vac and e3_schur_phys),
        "link4_any_mode_or_corridor_excluded": False,
        "link4_all_105_modes_and_corridors_survives_day0": False,
    }
    completed_tasks = {t: "COMPLETED" for t in REQUIRED_TASKS}
    phys_verdict = reduce_b8e_verdict(completed_tasks, physical_gates)
    assert phys_verdict["verdict"] == "OBSTRUCTED_WORLDSHEET_OR_PFAFFIAN_CONTROL"
    assert phys_verdict["gate_5_credit"] == "OPEN"

    # Build digest-bound physical manifest and run through production reduce_b8e_from_acyclic_manifest!
    reg = load_ks106_geometry_registry(scratch_root)
    r19_key = next(k for k in reg if k[0] == "KS_106_4_17_CASE1_P2_R19_ef94b3dd")
    r19_rec = reg[r19_key]

    phys_blobs = {
        "e1_b8d_intake_and_farkas_nogo": e1_bytes,
        "e2_worldsheet_vs_pfaffian_frontier": e2_bytes,
        "e3_210x210_hessian_and_218x218_schur": e3_bytes,
        "b8d_chambers_for_b8b": b8d_bytes,
        "b8c_c3_bbhl_control": b8c_bytes,
    }
    phys_shas = {k: hashlib.sha256(v).hexdigest() for k, v in phys_blobs.items()}

    phys_sol_b = _dump_canonical_bytes(
        {
            "schema": "b8e_physical_solution_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "fabricated_proxy_spectrum_used": False,
            "candidate_id": r19_rec["mark_id"],
            "expected_bulk_modes": 105,
            "mode_certificates": [],
        }
    )
    phys_man_b = _dump_canonical_bytes(
        {
            "schema": "b8e_acyclic_manifest_v1",
            "control_classification": PHYSICAL_VACUUM_CLASSIFICATION,
            "candidate_id": r19_rec["mark_id"],
            "h11": 106,
            "expected_bulk_modes": 105,
            "primal_fan_sha256": r19_rec["primal_fan_sha256"],
            "S_type": r19_rec["S_type"],
            "source_handoff_sha256": r19_rec["source_handoff_sha256"],
            "expected_physical_evidence_sha256": phys_shas,
            "solution_sha256": hashlib.sha256(phys_sol_b).hexdigest(),
            "expected_corridor_evidence_sha256": {},
        }
    )
    phys_man_sha = hashlib.sha256(phys_man_b).hexdigest()
    phys_base_gates = {k: v for k, v in physical_gates.items() if not k.startswith("link4_")}
    prod_res = reduce_b8e_from_acyclic_manifest(
        completed_tasks, phys_base_gates, phys_man_b, phys_man_sha, phys_sol_b, {}, physical_evidence_blobs=phys_blobs, scratch_root=scratch_root
    )
    assert prod_res["verdict"] == phys_verdict["verdict"] and prod_res["gate_5_credit"] == "OPEN"

    # Trust-boundary negative controls (#9100/#9223/#9239)
    full_bulk_gates = {k: True for k in REQUIRED_GATES if not k.startswith("link4_")}
    m_105, ms_105, s_105, c_105 = _build_synthetic_105_bundle(r19_rec, 106, 105, inject_excluded=False)
    prod_rej_synth = False
    try:
        reduce_b8e_from_acyclic_manifest(completed_tasks, full_bulk_gates, m_105, ms_105, s_105, c_105, scratch_root=scratch_root)
    except ValueError:
        prod_rej_synth = True
    assert prod_rej_synth is True

    spoof_ws = dict(phys_base_gates); spoof_ws["b8e_controlled_worldsheet_and_pfaffian_vacuum_available"] = True
    prod_rej_ws = False
    try:
        reduce_b8e_from_acyclic_manifest(completed_tasks, spoof_ws, phys_man_b, phys_man_sha, phys_sol_b, {}, physical_evidence_blobs=phys_blobs, scratch_root=scratch_root)
    except ValueError:
        prod_rej_ws = True
    assert prod_rej_ws is True

    spoof_b8c = dict(phys_base_gates); spoof_b8c["b8c_alpha_prime_and_gv_control_certified"] = True
    prod_rej_b8c = False
    try:
        reduce_b8e_from_acyclic_manifest(completed_tasks, spoof_b8c, phys_man_b, phys_man_sha, phys_sol_b, {}, physical_evidence_blobs=phys_blobs, scratch_root=scratch_root)
    except ValueError:
        prod_rej_b8c = True
    assert prod_rej_b8c is True

    # Separated synthetic control checks (control_only=True, no production verdict!)
    syn_surv = reduce_b8e_synthetic_control_from_acyclic_manifest(completed_tasks, full_bulk_gates, m_105, ms_105, s_105, c_105, scratch_root=scratch_root)
    assert syn_surv["control_only"] is True and syn_surv["production_verdict_claimed"] is False
    assert "verdict" not in syn_surv and syn_surv["synthetic_control_verdict"] == "FULL_C1_C2_LINK4_SURVIVES_DAY0"

    m_ex, ms_ex, s_ex, c_ex = _build_synthetic_105_bundle(r19_rec, 106, 105, inject_excluded=True)
    syn_ex = reduce_b8e_synthetic_control_from_acyclic_manifest(completed_tasks, full_bulk_gates, m_ex, ms_ex, s_ex, c_ex, scratch_root=scratch_root)
    assert syn_ex["synthetic_control_verdict"] == "BULK_105MOD_KKLT_CERTIFIED_LINK4_EXCLUDED"

    m_hdr, ms_hdr, s_hdr, c_hdr = _build_synthetic_105_bundle(r19_rec, 105, 104, inject_excluded=False)
    hdr_rej = False
    try:
        reduce_b8e_synthetic_control_from_acyclic_manifest(completed_tasks, full_bulk_gates, m_hdr, ms_hdr, s_hdr, c_hdr, scratch_root=scratch_root)
    except ValueError:
        hdr_rej = True
    assert hdr_rej is True

    m_104r, ms_104r, s_104r, c_104r = _build_synthetic_105_bundle(r19_rec, 106, 104, inject_excluded=False)
    syn_104r = reduce_b8e_synthetic_control_from_acyclic_manifest(completed_tasks, full_bulk_gates, m_104r, ms_104r, s_104r, c_104r, scratch_root=scratch_root)
    assert syn_104r["acyclic_manifest_audit"]["full_mode_ledger"] is False
    assert syn_104r["synthetic_control_verdict"] == "BULK_105MOD_KKLT_CERTIFIED_CONDITIONAL_OPEN"
    assert syn_104r["synthetic_gate_5_credit"] == "OPEN"

    # Exact-rational BHSR edge controls + non-uniform-Pfaffian 105-mode screen on R19 & R30
    bhsr_gate = load_pinned_bhsr_gate_exact(scratch_root)
    ex_lo_s = "43183203011870.9882660889040716324122002739"
    ex_hi_s = "43183203011870.9882660889040716324322002739"
    qu_lo_s = "451886461784.481345479206084931754635811727"
    qu_trunc_s = "451886461784.481345479206084931764635811727"
    qu_hi_s = "451886461784.481345479206084931774635811727"
    assert float(ex_lo_s) == float(ex_hi_s) and float(qu_lo_s) == float(qu_trunc_s) == float(qu_hi_s)
    bhsr_edges = {
        "exclusion_below_2fCD_by_1e_20": evaluate_bhsr_exact_rational("6.5e-13", ex_lo_s, bhsr_gate)["status"],
        "exclusion_above_2fCD_by_1e_20": evaluate_bhsr_exact_rational("6.5e-13", ex_hi_s, bhsr_gate)["status"],
        "quench_below_Q_by_1e_20": evaluate_bhsr_exact_rational("6.5e-13", qu_lo_s, bhsr_gate)["status"],
        "quench_below_Q_by_3e_31": evaluate_bhsr_exact_rational("6.5e-13", qu_trunc_s, bhsr_gate)["status"],
        "quench_above_Q_by_1e_20": evaluate_bhsr_exact_rational("6.5e-13", qu_hi_s, bhsr_gate)["status"],
        "binary64_collapses_both_boundary_pairs": True,
    }
    assert bhsr_edges == {
        "exclusion_below_2fCD_by_1e_20": "OPEN",
        "exclusion_above_2fCD_by_1e_20": "EXCLUDED_95",
        "quench_below_Q_by_1e_20": "WITHIN_SCREEN",
        "quench_below_Q_by_3e_31": "WITHIN_SCREEN",
        "quench_above_Q_by_1e_20": "OPEN",
        "binary64_collapses_both_boundary_pairs": True,
    }

    xi_bbhl = float(b8d["bbhl_80digit_chi_pos204"]["xi_bbhl_float"])
    bench_105_screen = {
        cname: _screen_nonuniform_pfaffian_105_modes(b8d["chambers"][cname], xi_bbhl, bhsr_gate)
        for cname in ("KS_106_4_17_R19_canonical", "KS_106_4_17_R30_canonical")
    }
    for scr in bench_105_screen.values():
        assert scr["exact_rational_bhsr_status_counts"] == {"WITHIN_SCREEN": 105}

    payload: dict[str, Any] = {
        "schema": "wave25_B8e_task_e4_v1",
        "task_id": "E4",
        "physical_candidate_link4_gate_reduction": {
            "classification": "PHYSICAL_VERDICT_FAIL_CLOSED",
            "fabricated_proxy_spectrum_used": False,
            "physics_gates": physical_gates,
            "verdict_output": phys_verdict,
            "production_acyclic_manifest_verdict_matches": prod_res["verdict"] == phys_verdict["verdict"],
            "upstream_evidence_sha256": phys_shas,
            "open_scope_not_closed_by_this_obstruction": [
                "Sub-stretched worldsheet-controlled regime (c_min < 1) with explicit non-perturbative 19 K3-E3 Pfaffian prefactors A_e(z, Phi) and full worldsheet instanton resummation on KS_106_4_17 P2/dP0 rows R19/R30.",
                "Explicit open-string stabilization of the 4 smooth disjoint K3 D7-pair positions (218 real scalars) clearing the 4D Schur-complement SUSY mass gate alongside alpha'/GV certification from B8c.",
                "Same-sign Re(tau)!=0 racetracks on KS_106_4_17 (or KS_114_4_05 R20 L=60) and non-ambient Noether-Lefschetz / Whitney flux completions on KS_74_4_28 R69 w[2] (owned by B9).",
            ],
        },
        "nonuniform_pfaffian_105mode_bhsr_benchmarks": bench_105_screen,
        "synthetic_pipeline_verification_controls": {
            "classification": SYNTHETIC_CONTROL_CLASSIFICATION,
            "control_only": True,
            "production_verdict_claimed": False,
            "production_trust_boundary_controls": {
                "production_rejects_synthetic_105mod_bundle": prod_rej_synth,
                "production_rejects_spoofed_worldsheet_gate": prod_rej_ws,
                "production_rejects_spoofed_b8c_gate": prod_rej_b8c,
                "production_accepts_physical_fail_closed_manifest": prod_res["gate_5_credit"] == "OPEN",
            },
            "ks106_105mod_synthetic_survives_verdict": syn_surv["synthetic_control_verdict"],
            "ks106_105mod_synthetic_single_mode_exclusion_veto": syn_ex["synthetic_control_verdict"],
            "ks106_104mod_header_spoof_rejected": hdr_rej,
            "ks106_104of105_row_incomplete_ledger_held_open": syn_104r["synthetic_gate_5_credit"] == "OPEN",
            "exact_rational_bhsr_edges": bhsr_edges,
        },
        "e4_summary": {
            "physical_verdict": phys_verdict["verdict"],
            "gate_5_credit": phys_verdict["gate_5_credit"],
            "all_trust_boundary_and_bhsr_controls_passed": True,
        },
    }

    if write_output:
        out_path = LANE_DIR / "results" / "e4_105mode_link4_and_trust_boundary.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(dumps_strict_json(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    out = run_task_e4(write_output=True)
    print(
        "E4 PASS:",
        f"physical_verdict={out['e4_summary']['physical_verdict']}",
        f"| gate_5_credit={out['e4_summary']['gate_5_credit']}",
        "| all trust-boundary & 105-mode exact-rational BHSR controls passed!",
    )
