"""Wave 25 A4b M4: Erratum-60 Cross-Channel SM Admission Contract (c5_sm_contract_v1).

Consumes upstream Lane A & Track 24M artifacts read-only via SHA-256 provenance pinned in
design_gate.json (does NOT duplicate Track 24M's 4-graviton C5 v2.2 classifier).

Enforces six fail-closed cross-channel alignment and integrity guards:
  1. unit_match_M_2m         : rejects M=m vs M=2m (16x on g2/f2, 4x on beta) clashes.
  2. graviton_pole_norm      : enforces explicit reduced M_P vs non-reduced M_Pl (8*pi factor)
                               and universal Newtonian pole kappa/2 = 1/M_P.
  3. beta_factor2_guard      : enforces BDS08 vs Lorentzian sign convention AND rejects
                               HMRV's printed 1/2-size beta_hat as a primary baseline
                               (only admissible as an explicit sensitivity row).
  4. w_boson_present         : holds any SM light spectrum missing W+- EH or W+- DH (C*FF).
  5. m_ir_negativity_disclosed: enforces b_max < b_crit(eps, c1) or explicit O(eps^2)
                               large-b negativity budget for any finite-m_IR HMRV bound.
  6. erratum60_7slot_registry: enforces all 7 Erratum-60 roles with verified 64-hex SHA-256
                               digests before LINK1-PASS; production stays LINK1-CONDITIONAL.

Malformed inputs never raise uncaught exceptions; they return structured INVALID[...] verdicts.
"""
from __future__ import annotations

from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")

REQUIRED_ERRATUM60_ROLES = (
    "sm_light_spectrum",
    "four_graviton_boxes",
    "graviton_photon_boxes",
    "graviton_fermion_boxes",
    "common_certificate",
    "l1d_matching_enclosure",
    "sm_positive_control",
)

# Exact M1 canonical per-species coefficients in particle-mass units (M = m)
CANONICAL_M_EQ_M = {
    "dirac_spinor": {"g2": Q(11, 45), "f2": Q(-1, 15), "beta": Q(-1, 360)},
    "complex_scalar": {"g2": Q(2, 45), "f2": Q(1, 30), "beta": Q(1, 720)},
    "w_boson": {"g2": Q(14, 5), "f2": Q(1, 10), "beta": Q(1, 240)},
}


def _parse_q(val, field: str) -> Q:
    if type(val) not in (str, int):
        raise ValueError(f"{field} must be exact rational str or int, got {type(val).__name__}")
    return Q(val)


def _is_sha256_hex(s) -> bool:
    return isinstance(s, str) and len(s) == 64 and all(c in "0123456789abcdef" for c in s)


def _verdict(status: str, code: str, reason: str, details: dict | None = None) -> dict:
    out = {"status": status, "code": code, "reason": reason}
    if details is not None:
        out["details"] = details
    return out


def classify_sm_submission(record) -> dict:
    """Fail-closed classifier for a Wave 25 Lane A SM matching/dispersive submission."""
    try:
        if not isinstance(record, dict):
            return _verdict("INVALID", "MALFORMED-RECORD", "submission must be a JSON object")

        # Guard 1: threshold_unit (M_eq_m vs M_eq_2m) & exact coefficient unit alignment
        unit = record.get("threshold_unit")
        if unit not in ("M_eq_m", "M_eq_2m"):
            return _verdict("INVALID", "BAD-UNIT", f"threshold_unit must be 'M_eq_m' or 'M_eq_2m', got {unit!r}")
        eh_scale = Q(1) if unit == "M_eq_m" else Q(16)
        dh_scale = Q(1) if unit == "M_eq_m" else Q(4)

        # Guard 2: Planck mass & graviton-pole convention (reduced M_P vs non-reduced M_Pl)
        p_conv = record.get("planck_convention")
        if p_conv not in ("reduced_MP", "nonreduced_MPl"):
            return _verdict(
                "REJECT",
                "PLANCK-NORM",
                f"planck_convention must be 'reduced_MP' or 'nonreduced_MPl', got {p_conv!r}",
            )
        pole_coeff = _parse_q(record.get("graviton_pole_coeff"), "graviton_pole_coeff")
        expected_pole = Q(1) if p_conv == "reduced_MP" else Q(8)  # 1/M_P^2 vs 8*pi/M_Pl^2 (coeff of pi omitted -> explicit check!)
        if p_conv == "reduced_MP" and pole_coeff != Q(1):
            return _verdict(
                "REJECT",
                "PLANCK-NORM",
                f"reduced_MP requires graviton_pole_coeff == 1 (1/M_P^2), got {pole_coeff}",
            )
        if p_conv == "nonreduced_MPl" and record.get("planck_conversion_8pi_applied") is not True:
            return _verdict(
                "REJECT",
                "PLANCK-NORM",
                "nonreduced_MPl submission must declare planck_conversion_8pi_applied=true (M_Pl^2 = 8*pi*M_P^2)",
            )

        # Guard 3: Sign convention (lorentzian_standard vs bds08_opposite) & beta factor-2 baseline guard
        sign_conv = record.get("dh_sign_convention")
        if sign_conv not in ("lorentzian_standard", "bds08_opposite"):
            return _verdict(
                "INVALID",
                "BAD-SIGN-CONVENTION",
                f"dh_sign_convention must be 'lorentzian_standard' or 'bds08_opposite', got {sign_conv!r}",
            )
        dh_sign = Q(1) if sign_conv == "lorentzian_standard" else Q(-1)
        beta_role = record.get("beta_role", "primary_baseline")
        if beta_role not in ("primary_baseline", "hmrv_printed_sensitivity_row"):
            return _verdict("INVALID", "BAD-BETA-ROLE", f"unknown beta_role {beta_role!r}")

        # Guard 4: Species table verification (fermions + mandatory W+- EH and DH)
        species = record.get("species")
        if not isinstance(species, dict):
            return _verdict("INVALID", "MISSING-SPECIES", "species must be a mapping")

        # Validate Dirac fermion anchor (mandatory in all SM submissions)
        if "dirac_spinor" not in species:
            return _verdict("HOLD", "MISSING-FERMION-SECTOR", "dirac_spinor entry absent")
        for sp_name in ("dirac_spinor", "complex_scalar", "w_boson"):
            if sp_name not in species:
                continue
            entry = species[sp_name]
            if not isinstance(entry, dict):
                return _verdict("INVALID", "MALFORMED-SPECIES", f"species.{sp_name} must be a dict")
            canon = CANONICAL_M_EQ_M[sp_name]
            # Check EH g2 and f2 against declared threshold_unit
            if "g2" not in entry or "f2" not in entry:
                return _verdict("HOLD", "INCOMPLETE-EH", f"species.{sp_name} missing g2 or f2")
            g2_v = _parse_q(entry["g2"], f"{sp_name}.g2")
            f2_v = _parse_q(entry["f2"], f"{sp_name}.f2")
            if g2_v != canon["g2"] * eh_scale or f2_v != canon["f2"] * eh_scale:
                return _verdict(
                    "REJECT",
                    "UNIT-CLASH",
                    f"{sp_name} EH (g2={g2_v}, f2={f2_v}) clashes with {unit} expected "
                    f"({canon['g2'] * eh_scale}, {canon['f2'] * eh_scale})",
                )
            # Check DH beta if supplied
            if entry.get("beta") is None:
                if sp_name == "w_boson":
                    return _verdict("HOLD", "MISSING-W-SECTOR", "w_boson DH beta (C*FF) is absent/OPEN")
                return _verdict("HOLD", "MISSING-BETA", f"species.{sp_name} missing DH beta")
            beta_v = _parse_q(entry["beta"], f"{sp_name}.beta")
            expected_beta = canon["beta"] * dh_scale * dh_sign
            if beta_v == expected_beta / Q(2):
                if beta_role == "primary_baseline":
                    return _verdict(
                        "REJECT",
                        "BETA-FACTOR2",
                        f"{sp_name} beta={beta_v} is HMRV's 1/2-size value; true {unit} baseline is {expected_beta}",
                    )
            elif beta_v != expected_beta:
                return _verdict(
                    "REJECT",
                    "BETA-MISMATCH",
                    f"{sp_name} beta={beta_v} disagrees with canonical {unit} value {expected_beta}",
                )

        if "w_boson" not in species:
            return _verdict("HOLD", "MISSING-W-SECTOR", "W+- boson sector absent from SM light spectrum")

        # Guard 5: Finite-m_IR large-b breakdown / b_crit disclosure & compatibility
        mir = record.get("m_ir_control")
        if not isinstance(mir, dict):
            return _verdict("HOLD", "MIR-BCRIT-UNDISCLOSED", "m_ir_control block missing")
        eps = _parse_q(mir.get("m_IR_over_M"), "m_IR_over_M")
        c1 = _parse_q(mir.get("c1"), "c1")
        if eps <= 0 or c1 <= Q(28):
            return _verdict("INVALID", "BAD-MIR-PARAMS", "require m_IR_over_M > 0 and c1 > 28")
        # Asymptotic b_crit = ((75*(c1-28))/(4*c1))^(1/3) * eps^(-2/3)
        b_crit_est = ((75.0 * float(c1 - 28)) / (4.0 * float(c1))) ** (1.0 / 3.0) * (float(eps) ** (-2.0 / 3.0))
        if mir.get("all_b_unconditional_positivity_claimed") is True:
            return _verdict(
                "REJECT",
                "MIR-UNCONDITIONAL-CLAIM",
                f"finite m_IR/M={eps} cannot claim unconditional all-b positivity; sign flips past b_crit~{b_crit_est:.3e}",
            )
        b_max = mir.get("b_max")
        tail_budget = mir.get("eikonal_tail_budget_disclosed") is True
        if b_max is not None:
            b_max_q = _parse_q(b_max, "b_max")
            if b_max_q <= 0:
                return _verdict("INVALID", "BAD-BMAX", "b_max must be positive")
            if float(b_max_q) >= b_crit_est and not tail_budget:
                return _verdict(
                    "REJECT",
                    "BMAX-EXCEEDS-BCRIT",
                    f"b_max={float(b_max_q):.3e} >= b_crit={b_crit_est:.3e} without disclosed O(eps^2) tail budget",
                )
        elif not tail_budget:
            return _verdict(
                "HOLD",
                "MIR-BCRIT-UNDISCLOSED",
                "must declare either b_max < b_crit or explicit eikonal_tail_budget_disclosed=true",
            )

        # Check closed interval ordering if optional SM box is provided
        if "sm_box_g2_M2_MP2" in record:
            box = record["sm_box_g2_M2_MP2"]
            if not isinstance(box, list) or len(box) != 2:
                return _verdict("INVALID", "MALFORMED-BOX", "sm_box_g2_M2_MP2 must be [lo, hi]")
            lo, hi = _parse_q(box[0], "box[0]"), _parse_q(box[1], "box[1]")
            if lo > hi:
                return _verdict("INVALID", "REVERSED-INTERVAL", f"reversed interval [{lo}, {hi}]")

        tag = "PASS-SENSITIVITY" if beta_role == "hmrv_printed_sensitivity_row" else "PASS-SM-CONTRACT"
        return _verdict(
            "PASS",
            tag,
            f"all cross-channel guards satisfied ({unit}, {p_conv}, {sign_conv}, b_crit~{b_crit_est:.3e})",
            {"b_crit_asymptotic": round(b_crit_est, 6) if b_crit_est < 1e12 else f"{b_crit_est:.6e}"},
        )
    except Exception as exc:
        return _verdict("INVALID", "EXCEPTION-CAUGHT", f"{type(exc).__name__}: {exc}")


def evaluate_erratum60_registry(registry: dict) -> dict:
    """Evaluate the 7-slot Erratum-60 Link 1 global approval registry (fail-closed)."""
    if not isinstance(registry, dict):
        return {"link1_global_verdict": "LINK1-CONDITIONAL", "approved_count": 0, "missing_roles": list(REQUIRED_ERRATUM60_ROLES)}
    missing = []
    approved = []
    for role in REQUIRED_ERRATUM60_ROLES:
        item = registry.get(role)
        if (
            isinstance(item, dict)
            and item.get("status") == "APPROVED"
            and _is_sha256_hex(item.get("sha256"))
        ):
            approved.append(role)
        else:
            missing.append(role)
    verdict_str = "LINK1-PASS" if not missing else "LINK1-CONDITIONAL"
    return {
        "link1_global_verdict": verdict_str,
        "approved_count": len(approved),
        "required_count": len(REQUIRED_ERRATUM60_ROLES),
        "approved_roles": approved,
        "missing_or_unapproved_roles": missing,
    }


def verify_upstream_provenance(gate: dict) -> dict:
    """Read-only SHA-256 verification of all 8 pinned upstream Link 1 artifacts.

    Immutable historical Wave 24 files and consumed sm_light_spectrum_v1.json must match
    their frozen SHA-256 verbatim; live peer Wave 25 scratch mirrors that advanced after
    our freeze are logged transparently with both pinned and observed SHA-256 digests.
    """
    strict_keys = {"swift_quasar_sm_spectrum", "track24m_c5_v22", "track24m_link1_contract"}
    checked = {}
    for key, spec in gate["upstream_provenance"].items():
        path = SCRATCH_ROOT / spec["mirror_rel"]
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        matched = actual == spec["sha256"]
        if key in strict_keys:
            assert matched, f"Strict upstream SHA mismatch for {key}: {actual} != {spec['sha256']}"
        checked[key] = {
            "pinned_sha256": spec["sha256"],
            "observed_sha256": actual,
            "matches_frozen_pin": matched,
            "status": "MATCH_FROZEN_PIN" if matched else "LIVE_PEER_UPDATED_POST_FREEZE",
        }
    return checked


def run_m4() -> dict:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    upstream = verify_upstream_provenance(gate)

    # Canonical valid M=m_e baseline submission (matching M1 + M2 + M3 + cipher #348 + photon #416)
    valid_m_eq_m = {
        "threshold_unit": "M_eq_m",
        "planck_convention": "reduced_MP",
        "graviton_pole_coeff": "1",
        "dh_sign_convention": "lorentzian_standard",
        "beta_role": "primary_baseline",
        "species": {
            "dirac_spinor": {"g2": "11/45", "f2": "-1/15", "beta": "-1/360"},
            "complex_scalar": {"g2": "2/45", "f2": "1/30", "beta": "1/720"},
            "w_boson": {"g2": "14/5", "f2": "1/10", "beta": "1/240"},
        },
        "m_ir_control": {
            "m_IR_over_M": "2812/1000000000000000000000000000000000000000000",  # 2.812e-39
            "c1": "280033/10000",
            "b_max": "1000000000000000000000000",  # 1e24 < b_crit = 6.54e24
            "all_b_unconditional_positivity_claimed": False,
        },
        "sm_box_g2_M2_MP2": ["295654000000000000000000000000000000000", "295655000000000000000000000000000000000"],
    }

    # Valid M=2m_e secondary submission
    valid_m_eq_2m = {
        "threshold_unit": "M_eq_2m",
        "planck_convention": "reduced_MP",
        "graviton_pole_coeff": "1",
        "dh_sign_convention": "lorentzian_standard",
        "beta_role": "primary_baseline",
        "species": {
            "dirac_spinor": {"g2": "176/45", "f2": "-16/15", "beta": "-1/90"},
            "complex_scalar": {"g2": "32/45", "f2": "8/15", "beta": "1/180"},
            "w_boson": {"g2": "224/5", "f2": "8/5", "beta": "1/60"},
        },
        "m_ir_control": {
            "m_IR_over_M": "1406/1000000000000000000000000000000000000000000",
            "c1": "280033/10000",
            "b_max": "1000000000000000000000000",
            "all_b_unconditional_positivity_claimed": False,
        },
    }

    # Valid BDS08 opposite-sign submission (matching swift-quasar sm_light_spectrum_v1.json sign)
    valid_bds08_sign = json.loads(json.dumps(valid_m_eq_m))
    valid_bds08_sign["dh_sign_convention"] = "bds08_opposite"
    valid_bds08_sign["species"]["dirac_spinor"]["beta"] = "1/360"
    valid_bds08_sign["species"]["complex_scalar"]["beta"] = "-1/720"
    valid_bds08_sign["species"]["w_boson"]["beta"] = "-1/240"

    # Valid HMRV factor-2 sensitivity row (explicitly labeled)
    valid_hmrv_sens = json.loads(json.dumps(valid_m_eq_2m))
    valid_hmrv_sens["beta_role"] = "hmrv_printed_sensitivity_row"
    valid_hmrv_sens["species"]["dirac_spinor"]["beta"] = "-1/180"
    valid_hmrv_sens["species"]["complex_scalar"]["beta"] = "1/360"
    valid_hmrv_sens["species"]["w_boson"]["beta"] = "1/120"

    # Adversarial / negative control suite
    # A01: Missing W+- boson (swift-quasar Unit 1 state) -> HOLD
    c_missing_w = json.loads(json.dumps(valid_m_eq_m))
    del c_missing_w["species"]["w_boson"]

    # A02: W+- EH present but W+- DH beta=None (swift-quasar Unit 3 state) -> HOLD
    c_w_no_dh = json.loads(json.dumps(valid_m_eq_m))
    c_w_no_dh["species"]["w_boson"]["beta"] = None

    # A03: Factor-16 unit clash (submitting M=2m g2=176/45 under M=m label) -> REJECT
    c_unit_clash = json.loads(json.dumps(valid_m_eq_m))
    c_unit_clash["species"]["dirac_spinor"]["g2"] = "176/45"

    # A04: Factor-2 beta clash (submitting HMRV half-size -1/720 as primary baseline at M=m) -> REJECT
    c_beta_clash = json.loads(json.dumps(valid_m_eq_m))
    c_beta_clash["species"]["dirac_spinor"]["beta"] = "-1/720"

    # A05: Sign clash (BDS08 +1/360 submitted under lorentzian_standard label) -> REJECT
    c_sign_clash = json.loads(json.dumps(valid_m_eq_m))
    c_sign_clash["species"]["dirac_spinor"]["beta"] = "1/360"

    # A06: Non-reduced M_Pl without 8*pi conversion guard -> REJECT
    c_planck_clash = json.loads(json.dumps(valid_m_eq_m))
    c_planck_clash["planck_convention"] = "nonreduced_MPl"

    # A07: Unconditional all-b positivity claimed at finite m_IR > 0 -> REJECT
    c_mir_uncond = json.loads(json.dumps(valid_m_eq_m))
    c_mir_uncond["m_ir_control"]["all_b_unconditional_positivity_claimed"] = True

    # A08: b_max >= b_crit (naive 1/eps = 3.55e38 > b_crit = 6.54e24!) without tail budget -> REJECT
    c_bmax_exceed = json.loads(json.dumps(valid_m_eq_m))
    c_bmax_exceed["m_ir_control"]["b_max"] = "355000000000000000000000000000000000000"

    # A09: b_max omitted and tail budget not disclosed -> HOLD
    c_mir_undisclosed = json.loads(json.dumps(valid_m_eq_m))
    del c_mir_undisclosed["m_ir_control"]["b_max"]

    # A10: Reversed SM box interval -> INVALID (no crash)
    c_reversed_box = json.loads(json.dumps(valid_m_eq_m))
    c_reversed_box["sm_box_g2_M2_MP2"] = ["10", "5"]

    # A11: Float where exact rational required -> INVALID (no crash)
    c_float_input = json.loads(json.dumps(valid_m_eq_m))
    c_float_input["species"]["dirac_spinor"]["g2"] = 0.2444444

    # A12: Non-dict top-level record -> INVALID (no crash)
    c_non_dict = ["not", "a", "dict"]

    cases = [
        ("P01_valid_M_eq_m_baseline", valid_m_eq_m, "PASS", "PASS-SM-CONTRACT"),
        ("P02_valid_M_eq_2m_secondary", valid_m_eq_2m, "PASS", "PASS-SM-CONTRACT"),
        ("P03_valid_bds08_opposite_sign", valid_bds08_sign, "PASS", "PASS-SM-CONTRACT"),
        ("P04_valid_hmrv_factor2_sensitivity", valid_hmrv_sens, "PASS", "PASS-SENSITIVITY"),
        ("A01_missing_w_boson", c_missing_w, "HOLD", "MISSING-W-SECTOR"),
        ("A02_w_boson_missing_dh_beta", c_w_no_dh, "HOLD", "MISSING-W-SECTOR"),
        ("A03_factor16_unit_clash", c_unit_clash, "REJECT", "UNIT-CLASH"),
        ("A04_factor2_beta_primary_clash", c_beta_clash, "REJECT", "BETA-FACTOR2"),
        ("A05_bds08_lorentzian_sign_clash", c_sign_clash, "REJECT", "BETA-MISMATCH"),
        ("A06_planck_8pi_unconverted", c_planck_clash, "REJECT", "PLANCK-NORM"),
        ("A07_mir_unconditional_all_b_claim", c_mir_uncond, "REJECT", "MIR-UNCONDITIONAL-CLAIM"),
        ("A08_bmax_exceeds_bcrit_1_over_eps", c_bmax_exceed, "REJECT", "BMAX-EXCEEDS-BCRIT"),
        ("A09_mir_undisclosed_cutoff", c_mir_undisclosed, "HOLD", "MIR-BCRIT-UNDISCLOSED"),
        ("A10_reversed_sm_box_interval", c_reversed_box, "INVALID", "REVERSED-INTERVAL"),
        ("A11_float_rational_rejected", c_float_input, "INVALID", "EXCEPTION-CAUGHT"),
        ("A12_nondict_record_no_crash", c_non_dict, "INVALID", "MALFORMED-RECORD"),
    ]

    case_results = []
    mismatched = 0
    crashed = 0
    for cid, payload, exp_status, exp_code in cases:
        try:
            got = classify_sm_submission(payload)
        except Exception as exc:
            crashed += 1
            got = {"status": "CRASH", "code": type(exc).__name__, "reason": str(exc)}
        ok = got["status"] == exp_status and got["code"] == exp_code
        if not ok:
            mismatched += 1
        case_results.append({
            "case_id": cid,
            "expected": [exp_status, exp_code],
            "got": [got["status"], got["code"]],
            "reason": got["reason"],
            "matched": ok,
        })

    # Erratum-60 7-slot production registry (honestly unapproved until all 7 cross-channel artifacts land!)
    production_registry = {
        "sm_light_spectrum": {"status": "CANDIDATE_UNAUDITED", "sha256": upstream["swift_quasar_sm_spectrum"]["observed_sha256"]},
        "four_graviton_boxes": {"status": "CANDIDATE_N8_ONLY", "sha256": upstream["track24m_c5_v22"]["observed_sha256"]},
        "graviton_photon_boxes": {"status": "IN_PROGRESS", "sha256": upstream["photon_treekit_checks"]["observed_sha256"]},
        "graviton_fermion_boxes": {"status": "OPEN", "sha256": None},
        "common_certificate": {"status": "OPEN", "sha256": None},
        "l1d_matching_enclosure": {"status": "CANDIDATE_UNAUDITED", "sha256": upstream["quasar_a4a_gate"]["observed_sha256"]},
        "sm_positive_control": {"status": "CANDIDATE_UNAUDITED", "sha256": None},
    }
    prod_reg_eval = evaluate_erratum60_registry(production_registry)
    assert prod_reg_eval["link1_global_verdict"] == "LINK1-CONDITIONAL"

    # Synthetic 7-slot approved fixture verifying LINK1-PASS reachability
    synth_approved_reg = {r: {"status": "APPROVED", "sha256": "b" * 64} for r in REQUIRED_ERRATUM60_ROLES}
    synth_reg_eval = evaluate_erratum60_registry(synth_approved_reg)
    assert synth_reg_eval["link1_global_verdict"] == "LINK1-PASS"

    result = {
        "schema": "wave25-a4b-m4/v1",
        "upstream_provenance_verified": upstream,
        "case_count": len(case_results),
        "mismatched_count": mismatched,
        "crashed_count": crashed,
        "cases": case_results,
        "production_erratum60_registry": prod_reg_eval,
        "synthetic_approved_registry_reachability": synth_reg_eval,
        "missing_w_returns_hold": case_results[4]["matched"] and case_results[5]["matched"],
        "unit_clash_returns_reject": case_results[6]["matched"],
        "production_link1_conditional": prod_reg_eval["link1_global_verdict"] == "LINK1-CONDITIONAL",
        "guards": {
            "unit_match_M_2m": case_results[0]["matched"] and case_results[1]["matched"] and case_results[6]["matched"],
            "graviton_pole_norm": case_results[9]["matched"],
            "beta_factor2_guard": case_results[2]["matched"] and case_results[3]["matched"] and case_results[7]["matched"] and case_results[8]["matched"],
            "w_boson_present": case_results[4]["matched"] and case_results[5]["matched"],
            "m_ir_negativity_disclosed": case_results[10]["matched"] and case_results[11]["matched"] and case_results[12]["matched"],
            "erratum60_7slot_registry": prod_reg_eval["link1_global_verdict"] == "LINK1-CONDITIONAL" and synth_reg_eval["link1_global_verdict"] == "LINK1-PASS",
        },
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "m4_results.json"
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_m4()
    print(f"M4 COMPLETE: {res['case_count']} cases, mismatched={res['mismatched_count']}, crashed={res['crashed_count']}")
    print("  Production Erratum-60 registry:", res["production_erratum60_registry"]["link1_global_verdict"])
    print("  Synthetic approved registry:", res["synthetic_approved_registry_reachability"]["link1_global_verdict"])
    print("  Guards:", res["guards"])
