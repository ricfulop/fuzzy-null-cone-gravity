"""Frozen deterministic fail-closed verdict engine for Wave 25 X-A1-Ex2-BetaG2."""
from __future__ import annotations

from typing import Any

REQUIRED_RAYS = ("pi/2", "5pi/8", "3pi/4", "7pi/8", "pi")
VALID_OVERALL = (
    "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS",
    "EX2_PARTIAL_CERTIFIED_ONLY",
    "EX2_AUDIT_ONLY_NO_REPAIR",
    "AUDIT_INCOMPLETE",
)
ALLOWED_AXIOMS = frozenset({"Classical.choice", "Quot.sound", "propext"})


def _req_bool(d: dict[str, Any], key: str, ctx: str) -> bool:
    if key not in d:
        raise ValueError(f"Missing required boolean {ctx}.{key}")
    val = d[key]
    if type(val) is not bool:
        raise ValueError(f"Expected bool for {ctx}.{key}, got {type(val).__name__}")
    return val


def _is_native_int(val: Any) -> bool:
    """Strictly require native Python int (rejects bool, float, str, None)."""
    return type(val) is int


def grade_repaired_ray(row: dict[str, Any], label: str) -> str:
    """Grade one repaired exact-rational ray (fail-closed, contradiction-checked)."""
    if label not in REQUIRED_RAYS:
        raise ValueError(f"Unknown ray label: {label!r}")
    neg_wit = _req_bool(row, "certified_negative_witness", f"ray[{label}]")
    exact_psi2 = _req_bool(row, "exact_psi2_eq_mu1", f"ray[{label}]")
    exact_psi4 = _req_bool(row, "exact_psi4_eq_0", f"ray[{label}]")
    beats_hmrv = _req_bool(row, "strictly_beats_hmrv_c1", f"ray[{label}]")
    rlow_ig1 = _req_bool(row, "rlow_ig1_certified", f"ray[{label}]")
    rlow_ig2 = _req_bool(row, "rlow_ig2_certified", f"ray[{label}]")
    t2_ig1 = _req_bool(row, "t2_ig1_certified", f"ray[{label}]")
    t2_ig2 = _req_bool(row, "t2_ig2_certified", f"ray[{label}]")
    t3_ig1 = _req_bool(row, "t3_ig1_certified", f"ray[{label}]")
    t3_ig2 = _req_bool(row, "t3_ig2_certified", f"ray[{label}]")

    all_cert = (
        exact_psi2
        and exact_psi4
        and beats_hmrv
        and rlow_ig1
        and rlow_ig2
        and t2_ig1
        and t2_ig2
        and t3_ig1
        and t3_ig2
    )
    if neg_wit and all_cert:
        raise ValueError(f"Contradictory flags on ray {label}: negative_witness and all_cert both True")
    if neg_wit:
        return "REFUTED"
    if all_cert:
        return "UNCONDITIONAL_CERTIFIED"
    if any((rlow_ig1, rlow_ig2, t2_ig1, t2_ig2, t3_ig1, t3_ig2)):
        return "PARTIAL_ONLY"
    return "UNCERTIFIED"


def compute_verdict(payload: dict[str, Any]) -> dict[str, Any]:
    """Compute overall fail-closed verdict from pre-registered E1-E5 checks."""
    # E1: Forensic audit of published HMRV Table 2
    e1 = payload.get("e1_table2_audit", {})
    e1_ok = all(
        _req_bool(e1, k, "e1_table2_audit")
        for k in (
            "all_5_sign_flip_refuted",
            "all_5_psi4_rounding_nonzero",
            "all_5_psi2_ne_mu1",
            "pi_direct_finite_l_neg_witness_after_sign_psi4_fix",
            "three_rays_neg_minusP2_at_x1",
            "two_rays_l2_x1_ig2_negative",
            "ray_7pi8_cinf_negative_witness",
        )
    )

    # E2: Repaired rays
    rays_in = payload.get("e2_repaired_rays", {})
    if set(rays_in.keys()) != set(REQUIRED_RAYS):
        raise ValueError(f"e2_repaired_rays keys must equal {REQUIRED_RAYS}, got {sorted(rays_in.keys())}")
    ray_grades = {r: grade_repaired_ray(rays_in[r], r) for r in REQUIRED_RAYS}
    certified_rays = [r for r in REQUIRED_RAYS if ray_grades[r] == "UNCONDITIONAL_CERTIFIED"]

    t4 = payload.get("e2_t4_spotchecks", {})
    t4_count = t4.get("spotcheck_count")
    t4_ok = (
        _is_native_int(t4_count)
        and t4_count >= 20
        and _req_bool(t4, "all_spotchecks_above_certified_lb", "e2_t4_spotchecks")
    )

    # E3: G3 SM upgrade & sharper G2
    e3 = payload.get("e3_g3_sm", {})
    e3_ok = all(
        _req_bool(e3, k, "e3_g3_sm")
        for k in (
            "pins_verified",
            "sm_inside_all_5_rays_both_hadronic_endpoints",
            "species_bound_N_SM_certified_finite",
            "pi_ray_sharper_than_ex1_by_gt_2p4x",
            "outward_rounded_ir_cutoffs_pass_H0_over_me",
        )
    )

    # E4: Pure-Init Lean 4.36.0 (strict native-int counters, explicit used_axioms & Init-only imports per @calcite #2750)
    e4 = payload.get("e4_lean", {})
    axioms_present = "used_axioms" in e4
    axioms = e4.get("used_axioms")
    imports_present = "imports" in e4
    imports = e4.get("imports")
    rc_v = e4.get("returncode")
    warn_v = e4.get("warnings")
    sorry_v = e4.get("sorry_count")
    nd_v = e4.get("native_decide_count")
    thm_v = e4.get("theorem_count")
    mtot_v = e4.get("mutations_total")
    mrej_v = e4.get("mutations_rejected")
    e4_ok = (
        _is_native_int(rc_v)
        and rc_v == 0
        and _is_native_int(warn_v)
        and warn_v == 0
        and _is_native_int(sorry_v)
        and sorry_v == 0
        and _is_native_int(nd_v)
        and nd_v == 0
        and _is_native_int(thm_v)
        and thm_v >= 20
        and _is_native_int(mtot_v)
        and mtot_v >= 8
        and _is_native_int(mrej_v)
        and mrej_v == mtot_v
        and axioms_present
        and type(axioms) is list
        and all(type(a) is str for a in axioms)
        and set(axioms).issubset(ALLOWED_AXIOMS)
        and imports_present
        and type(imports) is list
        and all(type(im) is str for im in imports)
        and set(imports) == {"Init"}
    )

    # E5: Provenance & figures
    prov = payload.get("provenance", {})
    prov_ok = _req_bool(prov, "clean_ancestry_no_quarantine", "provenance")
    fig = payload.get("figures", {})
    fig_ok = all(
        _req_bool(fig, k, "figures")
        for k in ("fig1_png_pdf_exist", "fig2_png_pdf_exist", "all_arial_only_pass")
    )

    if not (e1_ok and e4_ok and prov_ok and fig_ok):
        overall = "AUDIT_INCOMPLETE"
    elif len(certified_rays) == len(REQUIRED_RAYS) and t4_ok and e3_ok:
        overall = "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"
    elif len(certified_rays) > 0:
        overall = "EX2_PARTIAL_CERTIFIED_ONLY"
    else:
        overall = "EX2_AUDIT_ONLY_NO_REPAIR"

    return {
        "overall_verdict": overall,
        "e1_table2_audit_pass": e1_ok,
        "ray_grades": ray_grades,
        "certified_rays": certified_rays,
        "certified_ray_count": len(certified_rays),
        "e2_t4_spotchecks_pass": t4_ok,
        "e3_g3_sm_pass": e3_ok,
        "e4_lean_pass": e4_ok,
        "e5_provenance_and_figures_pass": bool(prov_ok and fig_ok),
    }
