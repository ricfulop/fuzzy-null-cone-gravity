"""Guarded verdict wrapper for Wave 25 A5 (Design Gate Amendments 01 & 02).

Wraps the frozen Task 0 engine (`verdict.py`, commit `13366863`, sha256 `0341e9d5...`)
without modifying a single byte of the frozen gate, closing all pre-code and post-ship peer reviews:
  - @swift-basalt #1748 (MAJOR):
      * C2 requires a single common nonnegative measure per intermediate-state / helicity
        block (or pointwise-PSD entry-weight matrix), exact recomputed Cauchy-Schwarz minors,
        explicit projection/pole scope, and fails closed to OBSTRUCTED on separate entry weights.
      * C3 requires explicit shared-scale binding (common_c1 == 2801/100, common M == m_e,
        exact G2 H0 literal, exact rational m_IR/M per scheme), explicit min-intersection
        endpoint across named channels, and conservative coordinate-factor conversion.
  - @pumice #1702, #1728, #1846, #1897, #1906, #2344 & @cipher #1878, #1898, #1912, #2391:
      * Exact -95/256 separately-weighted PSD counterexample verified in C4 & helper.
      * Exact G2 H0 = 1.43692352e-42 GeV and H0/m_e = 2245193 / 798435859375e33 rational pin.
      * Route-specific conservative downward factors: 0.97596155 (vertex bands) and
        0.96188315 (lumen Region II 5-term component-shift convention).
  - @photon #1719, #1730, #1811, #1817, #1916; @helix #1720, #1814, #1868, #2821, #3299, #3400, #3419;
    @swift-basalt #1818, #1825, #3258, #3303, #3324; @swift-quasar #1860; @swift-pyrite #1704, #2829;
    @quasar #3307, #3390; @quartz #3140, #3404; @pumice #2819, #3125, #3185, #3421:
      * beta_W = -1/240 (L_MP, = -beta_weyl_L_E/w_boson of 41e31dc8) attributed strictly to
        helix X-A4b-M1 handoff + lumen A4b (NOT photon v2).
      * Explicit W5 Euclidean L_E = -L_MP sign-flip record (beta_A5 = -beta_stored).
      * C1 3-way provenance pin check (vendored == manifest == frozen_or_promoted SHA, #3299/#3400/#3419).
      * D34/D35 h-gamma scope: no elastic dim-8 contact subtraction, crossing-odd minimal flip
        kernel K = (2s+t)/(su)^2, no pointwise fixed-t positivity or naive fixed-t beta bound.
      * P4 l <= 200 finite-spin scope explicitly preserved.
      * Strict explicit False (type bool, rejecting 1/"true"/None/omitted) on all negative
        obstruction flags (#2819), exact 3x3 Sylvester PSD check (-49/32 counterexample),
        closed C3 channel_bmax_tilde_caps key-set, exact upstream-derived ceilings for ALL 3
        certified impact-parameter channels (Vertex G1c, Lumen R2 integer-cube, A4b M3; #3125/#3421),
        and honest CONDITIONAL grading of the 5-channel intersection while h-psi and h-h lack
        source-bound impact-parameter limits (with @pumice #3185 J_0(4) <= -39407/99225 < 0).

Every verdict is computed strictly from measured per-gate dicts (Erratum 51).
Link 1 global verdict remains LINK1-CONDITIONAL (link1_full_pass_granted = False, Erratum 60).
"""
from __future__ import annotations

from fractions import Fraction as Q
import json
from pathlib import Path
from typing import Any

import verdict

FROZEN_VERDICT_SHA256 = "0341e9d534cc9853a1a9c13481c610af820d29c2a9cebc890fe790bfe94042e1"
FROZEN_GATE_SHA256 = "be7bd544a8e15166c0b4a205da07c57cc1c119c4aaea3200b4d0e055e87fdb52"

COMMON_C1_EXACT = Q(2801, 100)
COMMON_M_PRIMARY_GEV = Q("0.51099895e-3")  # 10219979/20000000000 GeV (sm_light_spectrum_v1)
COMMON_H0_G2_GEV = Q("1.43692352e-42")  # 2245193/(15625*10**44) GeV (= 2.1332e-42 * 0.6736)

EXPECTED_MIR_OVER_M: dict[str, Q] = {
    "H0_over_me": Q(2245193, 798435859375 * 10**33),
    "1e-10": Q(1, 10**10),
    "1e-6": Q(1, 10**6),
}

# Conservative downward multiplicative coordinate conversion factors (M*b <= factor * b_tilde)
# Arb-verified by @pumice (#1897, #1906, #2344) & @cipher (#1898, #1912).
MAX_SAFE_COORD_FACTOR_VERTEX = Q(97596155, 100000000)
MAX_SAFE_COORD_FACTOR_LUMEN_R2 = Q(96188315, 100000000)

# Pinned audited G1c vertex-route b_tilde ceilings (@pumice #1871 sha 6eacaef9..., #3125 guard)
MAX_AUDITED_G1C_VERTEX_BTILDE: dict[str, Q] = {
    "H0_over_me": Q("8.4799e24"),
    "1e-10": Q("784160"),
    "1e-6": Q("1689.4"),
}

# Pinned exact upstream derivation of Lumen Region II & A4b M3 caps (@pumice #3421 guard):
# From lumen_a1_rtail_allspin.json (c7fdcfed...): min_b3_C0 = 631793/40000000, r_min = 1129697/1000000
LUMEN_EFF_A_EXACT = (Q(1) - Q(1000000, 1129697)) * Q(631793, 40000000)
AUDITED_DELTA_IR_UPPER: dict[str, Q] = {
    "H0_over_me": Q("1.10742e-76"),
    "1e-10": Q("1.400500000001e-19"),
    "1e-6": Q("1.400500004e-11"),
}
MAX_AUDITED_LUMEN_R2_BTILDE: dict[str, Q] = {
    "H0_over_me": Q(2539355299168082207482407),
    "1e-10": Q(234817),
    "1e-6": Q(504),
}
A4B_ASYM_A_EXACT = Q(3, 32)
MAX_AUDITED_A4B_M3_BTILDE: dict[str, Q] = {
    "H0_over_me": Q(9458627357676100000000000),
    "1e-10": Q(874773),
    "1e-6": Q(1883),
}

CERTIFIED_IMPACT_CAP_KEYS = (
    "gg_g1c_vertex_route",
    "gg_g1c_lumen_route",
    "a4b_m3_sm_corridor",
)
PENDING_IMPACT_CAP_KEYS = (
    "hpsi_u1_ir_control",
    "hh_a2b_dd_corridor",
)
REQUIRED_CHANNEL_CAP_KEYS = CERTIFIED_IMPACT_CAP_KEYS + PENDING_IMPACT_CAP_KEYS

# Code-pinned audited source certificates for the two pending impact-parameter channels (#3725/#3730/#3733).
# Empty in production until audited upstream flat-space impact-parameter upper caps exist for h-psi and h-h!
# Synthetic reachability tests may pass an explicit mock registry to grade_c3_guarded / evaluate_all_guarded.
PINNED_PENDING_CHANNEL_CERTS: dict[str, dict[str, Any]] = {}

MIN_SUPPLEMENTAL_PINS = 10
MIN_GUARDED_MUTATIONS = 10
PUMICE_COUNTEREXAMPLE_DET = Q(-95, 256)
PUMICE_3X3_COUNTEREXAMPLE_DET = Q(-49, 32)
PUMICE_3185_J0_4_UPPER = Q(-39407, 99225)

_GRADE_RANK = {"OBSTRUCTED": 3, "INCOMPLETE": 2, "CONDITIONAL": 1, "CERTIFIED": 0}


def _q(val: Any) -> Q:
    """Parse exact rational from str or non-bool int; reject bool, float, and non-finite inputs."""
    if type(val) not in (str, int):
        raise ValueError(f"Exact rational must be str or int (not bool/float), got {type(val).__name__}")
    if isinstance(val, str):
        s = val.strip()
        if not s or s.lower() in ("nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"):
            raise ValueError(f"Invalid exact rational string: {val!r}")
    return Q(val)


def _strict_int(val: Any) -> bool:
    return type(val) is int


def _strict_bool(val: Any) -> bool:
    return type(val) is bool


def _res(grade: str, reason: str, details: dict | None = None) -> dict:
    out: dict[str, Any] = {"grade": grade, "reason": reason}
    if details is not None:
        out["details"] = details
    return out


def _worse(a: dict, b: dict) -> dict:
    return a if _GRADE_RANK[a["grade"]] >= _GRADE_RANK[b["grade"]] else b


def _check_dict_keys_str(obj: Any) -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            if type(k) is not str:
                raise TypeError(f"Strict JSON requires str dict keys, got {type(k).__name__}")
            _check_dict_keys_str(v)
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            _check_dict_keys_str(item)


def loads_json_strict(raw: str) -> Any:
    """Strict RFC-8259 JSON parser rejecting NaN/Infinity and duplicate object keys."""
    def _reject_const(token: str) -> Any:
        raise ValueError(f"Non-RFC-8259 JSON constant forbidden: {token}")

    def _no_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON object key forbidden: {k!r}")
            out[k] = v
        return out

    return json.loads(raw, parse_constant=_reject_const, object_pairs_hook=_no_dups)


def load_json_strict(path: Path | str) -> Any:
    return loads_json_strict(Path(path).read_text(encoding="utf-8"))


def dumps_json_strict(obj: Any, *, indent: int = 2, sort_keys: bool = False) -> str:
    """Strict RFC-8259 serializer rejecting non-str dict keys and NaN/Infinity."""
    _check_dict_keys_str(obj)
    return json.dumps(obj, indent=indent, sort_keys=sort_keys, allow_nan=False) + "\n"


def check_2x2_entry_weight_matrix_psd(w11: Any, w12: Any, w22: Any) -> dict[str, Any]:
    """Exact rational PSD test for a symmetric 2x2 entry-weight or spectral Gram matrix.

    Returns exact determinant and PSD boolean. On @pumice #1702's separately-weighted
    counterexample (w11=7/16, w12=3/4, w22=7/16), returns det='-95/256', is_psd=False.
    """
    a = _q(w11)
    b = _q(w12)
    d = _q(w22)
    det = a * d - b * b
    is_psd = (a >= 0) and (d >= 0) and (det >= 0)
    return {
        "w11": str(a),
        "w12": str(b),
        "w22": str(d),
        "det": str(det),
        "is_psd": is_psd,
    }


def check_3x3_symmetric_psd(a11: Any, a12: Any, a13: Any, a22: Any, a23: Any, a33: Any) -> dict[str, Any]:
    """Exact rational PSD test for a symmetric 3x3 matrix using all principal minors.

    On @pumice #2819's counterexample (diag=1, all off-diag=-3/4), all three 2x2 principal
    minors equal +7/16 > 0 while the full 3x3 determinant equals -49/32 < 0 (is_psd=False).
    """
    m11, m12, m13 = _q(a11), _q(a12), _q(a13)
    m22, m23, m33 = _q(a22), _q(a23), _q(a33)
    p12 = m11 * m22 - m12 * m12
    p13 = m11 * m33 - m13 * m13
    p23 = m22 * m33 - m23 * m23
    det3 = (
        m11 * (m22 * m33 - m23 * m23)
        - m12 * (m12 * m33 - m23 * m13)
        + m13 * (m12 * m23 - m22 * m13)
    )
    is_psd = (m11 >= 0) and (m22 >= 0) and (m33 >= 0) and (p12 >= 0) and (p13 >= 0) and (p23 >= 0) and (det3 >= 0)
    return {
        "minors_2x2": [str(p12), str(p13), str(p23)],
        "det3": str(det3),
        "is_psd": is_psd,
    }


def _require_explicit_false(m: dict, key: str) -> str | None:
    """Enforce strict boolean False on negative obstruction flags (#2819).

    Returns an error string if m[key] is missing or anything other than literal False
    (rejects True, 1, 0, 'false', 'true', None).
    """
    if key not in m or m[key] is not False:
        return f"negative guard flag {key!r} must be explicit bool False, got {m.get(key)!r}"
    return None


def grade_c1_guarded(m: dict | None) -> dict:
    """Guarded C1: frozen C1 + supplemental pins + beta_W attribution + W5 sign flip."""
    base = verdict.grade_c1(m)
    if base["grade"] in ("INCOMPLETE", "OBSTRUCTED"):
        return base
    assert isinstance(m, dict)

    if m.get("beta_w_cited_to_photon_v2") is True:
        return _res(
            "OBSTRUCTED",
            "beta_W misattributed to photon beta_g2_handoff_v2.json (must cite helix X-A4b-M1 + lumen A4b)",
        )
    for neg_flag in ("convention_contradiction_found", "beta_w_cited_to_photon_v2"):
        err = _require_explicit_false(m, neg_flag)
        if err is not None:
            # Missing flag on legacy fixture degrades to CONDITIONAL; non-bool/malformed OBSTRUCTS (#2819)
            if neg_flag in m:
                return _res("OBSTRUCTED", err)
            return _worse(base, _res("CONDITIONAL", err, {"missing": [neg_flag]}))

    if m.get("all_pins_match_frozen_or_promoted") is False:
        return _res(
            "OBSTRUCTED",
            "one or more upstream pins drifted from frozen 13366863 or explicitly recorded Amendment 02 promotions (#3299/#3400/#3419)",
        )
    if "all_pins_match_frozen_or_promoted" in m and m["all_pins_match_frozen_or_promoted"] is not True:
        return _res(
            "OBSTRUCTED",
            f"all_pins_match_frozen_or_promoted must be bool, got {m['all_pins_match_frozen_or_promoted']!r}",
        )

    missing: list[str] = []
    if m.get("all_pins_match_frozen_or_promoted") is not True:
        missing.append("all_pins_match_frozen_or_promoted_missing")
    if m.get("beta_w_sourced_to_helix_xa4b_and_a4b") is not True:
        missing.append("beta_w_source_attribution_missing")
    if m.get("w5_euclidean_sign_flip_explicit") is not True:
        missing.append("w5_euclidean_sign_flip_not_explicit")
    if m.get("a1_loop_promotion_pin_recorded") is not True:
        missing.append("a1_loop_promotion_pin_unrecorded")

    sup_v = m.get("supplemental_pins_verified")
    sup_t = m.get("supplemental_pins_total")
    if not (_strict_int(sup_v) and _strict_int(sup_t) and sup_t >= MIN_SUPPLEMENTAL_PINS and sup_v == sup_t):
        missing.append("supplemental_pins_incomplete")

    if missing:
        return _worse(base, _res("CONDITIONAL", f"C1 guarded checks incomplete: {missing}", {"missing": missing}))
    return _worse(
        base,
        _res(
            "CERTIFIED",
            f"all {m['upstream_pins_verified']}/{m['upstream_pins_total']} core pins + "
            f"{sup_v}/{sup_t} supplemental Link 1 pins, beta_W attribution, and L_E=-L_MP sign map verified",
        ),
    )


def grade_c2_guarded(m: dict | None) -> dict:
    """Guarded C2: frozen C2 + common nonnegative PSD weight + exact minor recomputation + D34/D35 scope."""
    base = verdict.grade_c2(m)
    if base["grade"] in ("INCOMPLETE", "OBSTRUCTED"):
        return base
    assert isinstance(m, dict)

    if m.get("separate_entry_weights_used") is True:
        return _res(
            "OBSTRUCTED",
            "separate entry weights across PSD nodes cannot certify an integrated PSD matrix (#1702/#1748)",
        )
    if m.get("fixed_t_positivity_claimed") is True:
        return _res(
            "OBSTRUCTED",
            "pointwise fixed-t positivity is invalid for Im A(s,t) (D35 #1817/#1825)",
        )
    # Require explicit bool False on all C2 negative guards (#2819: reject 1, "true", None!)
    missing: list[str] = []
    for neg_flag in ("psd_violation_found", "separate_entry_weights_used", "fixed_t_positivity_claimed"):
        err = _require_explicit_false(m, neg_flag)
        if err is not None:
            if neg_flag in m:
                return _res("OBSTRUCTED", err)
            missing.append(neg_flag)
    required_flags = (
        "common_measure_verified",
        "entry_weight_matrix_psd_pointwise",
        "projection_and_pole_scope_explicit",
        "hgamma_no_elastic_contact_subtraction",
        "hgamma_flip_kernel_crossing_odd",
        "fixed_t_positivity_not_claimed",
    )
    for key in required_flags:
        if m.get(key) is not True:
            missing.append(key)

    ps = m["per_species"]
    for sp in verdict.REQUIRED_SM_SPECIES:
        row = ps.get(sp)
        if not isinstance(row, dict):
            missing.append(f"species_row_{sp}")
            continue
        if row.get("common_intermediate_state_bound") is not True:
            missing.append(f"common_state_{sp}")
        if row.get("single_nonnegative_measure_used") is not True:
            missing.append(f"single_measure_{sp}")
        for rkey in ("m_gg_exact", "m_cr_exact", "m_hh_exact"):
            if rkey not in row:
                missing.append(f"missing_{rkey}_{sp}")
        if all(rkey in row for rkey in ("m_gg_exact", "m_cr_exact", "m_hh_exact")):
            chk = check_2x2_entry_weight_matrix_psd(
                row["m_gg_exact"], row["m_cr_exact"], row["m_hh_exact"]
            )
            a = _q(row["m_gg_exact"])
            d = _q(row["m_hh_exact"])
            det = _q(chk["det"])
            if not chk["is_psd"] or a <= 0 or d <= 0:
                return _res(
                    "OBSTRUCTED",
                    f"recomputed 2x2 Gram matrix for {sp} fails PSD (det={det}, m_gg={a}, m_hh={d})",
                )
            claimed_lb = _q(row.get("cs_det_lower", "-1"))
            if claimed_lb > det:
                return _res(
                    "OBSTRUCTED",
                    f"claimed cs_det_lower ({claimed_lb}) exceeds exact Gram determinant ({det}) for {sp}",
                )
            if "cs_ratio_exact" in row:
                b = _q(row["m_cr_exact"])
                ratio_true = (b * b) / (a * d)
                ratio_claimed = _q(row["cs_ratio_exact"])
                if ratio_claimed != ratio_true or ratio_true > 1 or ratio_true < 0:
                    return _res(
                        "OBSTRUCTED",
                        f"CS ratio mismatch or violation for {sp}: claimed={ratio_claimed}, exact={ratio_true}",
                    )
            else:
                missing.append(f"missing_cs_ratio_exact_{sp}")

    if missing:
        return _worse(base, _res("CONDITIONAL", f"C2 guarded checks incomplete: {missing}", {"missing": missing}))
    return _worse(
        base,
        _res(
            "CERTIFIED",
            "exact 1-loop single-common-measure block-PSD Gram matrices, recomputed minors, "
            "and D34/D35 h-gamma projection/kernel scope certified",
        ),
    )


def grade_c3_guarded(
    m: dict | None,
    *,
    pinned_pending_channel_certs: dict[str, dict[str, Any]] | None = None,
) -> dict:
    """Guarded C3: frozen C3 + explicit common (c1, M, H0, m_IR/M), exact upstream-bound caps,
    code-pinned pending-channel certificates (#3725/#3730/#3733), display-float consistency (#3743),
    and route-safe coordinate factors."""
    base = verdict.grade_c3(m)
    if base["grade"] in ("INCOMPLETE", "OBSTRUCTED"):
        return base
    assert isinstance(m, dict)
    cert_registry = (
        PINNED_PENDING_CHANNEL_CERTS
        if pinned_pending_channel_certs is None
        else pinned_pending_channel_certs
    )

    if m.get("naive_fixed_t_bound_used") is True:
        return _res(
            "OBSTRUCTED",
            "naive fixed-t beta control must not enter A5 (D35 #1817/#1825)",
        )

    missing: list[str] = []
    for neg_flag in ("corridor_inconsistency_found", "naive_fixed_t_bound_used"):
        err = _require_explicit_false(m, neg_flag)
        if err is not None:
            if neg_flag in m:
                return _res("OBSTRUCTED", err)
            missing.append(neg_flag)
    if "common_c1" not in m:
        missing.append("missing_common_c1")
    elif _q(m["common_c1"]) != COMMON_C1_EXACT:
        return _res("OBSTRUCTED", f"common_c1 mismatch: got {m['common_c1']!r}, expected {COMMON_C1_EXACT}")

    if "common_M_primary_GeV" not in m:
        missing.append("missing_common_M_primary_GeV")
    elif _q(m["common_M_primary_GeV"]) != COMMON_M_PRIMARY_GEV:
        return _res(
            "OBSTRUCTED",
            f"common_M_primary_GeV mismatch: got {m['common_M_primary_GeV']!r}, expected {COMMON_M_PRIMARY_GEV}",
        )

    if "common_H0_GeV" not in m:
        missing.append("missing_common_H0_GeV")
    elif _q(m["common_H0_GeV"]) != COMMON_H0_G2_GEV:
        return _res(
            "OBSTRUCTED",
            f"common_H0_GeV mismatch against frozen G2 literal (#1846): got {m['common_H0_GeV']!r}",
        )

    for flag in (
        "coordinate_conversion_explicit",
        "naive_fixed_t_bound_excluded",
        "p4_l_le_200_scope_preserved",
    ):
        if m.get(flag) is not True:
            missing.append(flag)

    pm = m["per_mir_scheme"]
    for sc in verdict.REQUIRED_MIR_SCHEMES:
        row = pm.get(sc)
        if not isinstance(row, dict):
            missing.append(f"scheme_row_{sc}")
            continue
        # Shared-scale binding per scheme row
        if "common_c1" not in row:
            missing.append(f"row_common_c1_{sc}")
        elif _q(row["common_c1"]) != COMMON_C1_EXACT:
            return _res("OBSTRUCTED", f"scheme {sc} common_c1 mismatch: {row['common_c1']!r}")

        if "common_M_GeV" not in row:
            missing.append(f"row_common_M_GeV_{sc}")
        elif _q(row["common_M_GeV"]) != COMMON_M_PRIMARY_GEV:
            return _res("OBSTRUCTED", f"scheme {sc} common_M_GeV mismatch: {row['common_M_GeV']!r}")

        if "m_IR_over_M" not in row:
            missing.append(f"row_m_IR_over_M_{sc}")
        elif _q(row["m_IR_over_M"]) != EXPECTED_MIR_OVER_M[sc]:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} m_IR_over_M mismatch: got {row['m_IR_over_M']!r}, expected {EXPECTED_MIR_OVER_M[sc]}",
            )

        caps = row.get("channel_bmax_tilde_caps")
        if not isinstance(caps, dict):
            missing.append(f"channel_caps_{sc}")
            continue
        extra_ch = sorted(set(caps.keys()) - set(REQUIRED_CHANNEL_CAP_KEYS))
        if extra_ch:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} unrecognized extra channel cap key(s) forbidden by closed key-set (#3125): {extra_ch}",
            )
        missing_cert = [ck for ck in CERTIFIED_IMPACT_CAP_KEYS if ck not in caps]
        if missing_cert:
            # Record missing certified route WITHOUT skipping checks on remaining present caps (#3764)!
            missing.append(f"missing_certified_channels_{sc}:{missing_cert}")
        missing_pending = [ck for ck in PENDING_IMPACT_CAP_KEYS if ck not in caps]
        if missing_pending:
            # Withheld unproven h-psi/hh channels keep C3 CONDITIONAL while ALL certified-cap checks below still execute (#3185/#3421)!
            missing.append(f"unproved_impact_parameter_caps_{sc}:{missing_pending}")

        # Mandatory proof-status & code-pinned source-certificate guard for pending channels (#3725/#3730/#3733/#3735):
        proof_status = row.get("channel_cap_proof_status")
        if not isinstance(proof_status, dict):
            if any(ck in caps for ck in PENDING_IMPACT_CAP_KEYS):
                return _res(
                    "OBSTRUCTED",
                    f"scheme {sc} omitted channel_cap_proof_status while placing pending channel(s) in caps (#3725/#3730/#3733)",
                )
            missing.append(f"missing_channel_cap_proof_status_{sc}")
        else:
            for ck in CERTIFIED_IMPACT_CAP_KEYS:
                if proof_status.get(ck) != "CERTIFIED_IMPACT_PARAMETER_CAP":
                    missing.append(f"certified_status_missing_{sc}:{ck}")

        source_pins = row.get("pending_channel_source_pins")
        for ck in PENDING_IMPACT_CAP_KEYS:
            pinned_cert = cert_registry.get(ck)
            declared_st = proof_status.get(ck) if isinstance(proof_status, dict) else None
            if ck not in caps:
                if declared_st == "CERTIFIED_IMPACT_PARAMETER_CAP":
                    return _res(
                        "OBSTRUCTED",
                        f"scheme {sc} channel {ck!r} claimed CERTIFIED_IMPACT_PARAMETER_CAP while withheld from caps",
                    )
            else:
                if pinned_cert is None:
                    # Production default: no audited source certificate exists for h-psi / h-h!
                    if declared_st == "CERTIFIED_IMPACT_PARAMETER_CAP":
                        return _res(
                            "OBSTRUCTED",
                            f"scheme {sc} channel {ck!r} self-asserted CERTIFIED_IMPACT_PARAMETER_CAP with no code-pinned source certificate (#3725/#3730/#3733)",
                        )
                    missing.append(f"unpinned_pending_channel_{sc}:{ck}")
                else:
                    if declared_st != "CERTIFIED_IMPACT_PARAMETER_CAP":
                        missing.append(f"unproved_status_{sc}:{ck}")
                    elif not isinstance(source_pins, dict) or source_pins.get(ck) != pinned_cert.get("sha256"):
                        return _res(
                            "OBSTRUCTED",
                            f"scheme {sc} pending channel {ck!r} missing or mismatched code-pinned source SHA-256 (#3733)",
                        )

        present_keys = [ck for ck in REQUIRED_CHANNEL_CAP_KEYS if ck in caps]
        parsed_caps = {ck: _q(caps[ck]) for ck in present_keys}
        if any(v <= 0 for v in parsed_caps.values()):
            return _res("OBSTRUCTED", f"non-positive channel cap in scheme {sc}")

        # If a code-pinned cert exists for a present pending channel, enforce its exact audited ceiling too:
        for ck in PENDING_IMPACT_CAP_KEYS:
            if ck in parsed_caps and ck in cert_registry:
                max_pend = _q(cert_registry[ck]["max_b_tilde_by_scheme"][sc])
                if parsed_caps[ck] > max_pend:
                    return _res(
                        "OBSTRUCTED",
                        f"scheme {sc} pending channel {ck!r} ({parsed_caps[ck]}) exceeds pinned certificate ceiling ({max_pend})",
                    )

        # Bind EVERY present certified impact-parameter channel to its exact upstream derivation (#3125/#3421/#3764):
        max_g1c_tilde = MAX_AUDITED_G1C_VERTEX_BTILDE[sc]
        if "gg_g1c_vertex_route" in parsed_caps and parsed_caps["gg_g1c_vertex_route"] > max_g1c_tilde:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} gg_g1c_vertex_route ({parsed_caps['gg_g1c_vertex_route']}) exceeds audited G1c ceiling ({max_g1c_tilde}) (#3125)",
            )
        max_lumen = MAX_AUDITED_LUMEN_R2_BTILDE[sc]
        if "gg_g1c_lumen_route" in parsed_caps:
            b_lumen = parsed_caps["gg_g1c_lumen_route"]
            if b_lumen > max_lumen or (b_lumen ** 3) * AUDITED_DELTA_IR_UPPER[sc] >= LUMEN_EFF_A_EXACT:
                return _res(
                    "OBSTRUCTED",
                    f"scheme {sc} gg_g1c_lumen_route ({b_lumen}) exceeds exact upstream Region II integer-cube ceiling ({max_lumen}) (#3421/#3764)",
                )
        max_a4b = MAX_AUDITED_A4B_M3_BTILDE[sc]
        if "a4b_m3_sm_corridor" in parsed_caps:
            b_a4b = parsed_caps["a4b_m3_sm_corridor"]
            if b_a4b > max_a4b or (sc != "H0_over_me" and (b_a4b ** 3) * AUDITED_DELTA_IR_UPPER[sc] >= A4B_ASYM_A_EXACT):
                return _res(
                    "OBSTRUCTED",
                    f"scheme {sc} a4b_m3_sm_corridor ({b_a4b}) exceeds exact upstream A4b M3 ceiling ({max_a4b}) (#3421)",
                )

        if not parsed_caps:
            continue
        exact_min_tilde = min(parsed_caps.values())

        if "common_bmax_tilde_dimless" not in row:
            missing.append(f"missing_common_bmax_tilde_{sc}")
            continue
        claimed_tilde = _q(row["common_bmax_tilde_dimless"])
        if claimed_tilde > exact_min_tilde or claimed_tilde > max_g1c_tilde or claimed_tilde > max_lumen:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} common_bmax_tilde_dimless ({claimed_tilde}) exceeds explicit channel min ({exact_min_tilde}) or upstream Lumen cap ({max_lumen})",
            )
        if claimed_tilde != exact_min_tilde:
            missing.append(f"non_exact_intersection_{sc}")
        bch = row.get("binding_channel")
        if bch is None:
            missing.append(f"missing_binding_channel_{sc}")
        elif bch not in parsed_caps:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} declared binding_channel {bch!r} is absent or withheld from caps (#3948)",
            )
        elif parsed_caps[bch] != exact_min_tilde:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} declared binding_channel {bch!r} ({parsed_caps[bch]}) != exact min ({exact_min_tilde})",
            )

        # Route-specific conservative coordinate factors (#1728, #1897, #1906, #2344)
        if "coord_factor_vertex_route" not in row or "coord_factor_lumen_region2" not in row:
            missing.append(f"missing_coord_factors_{sc}")
            continue
        fv = _q(row["coord_factor_vertex_route"])
        fl = _q(row["coord_factor_lumen_region2"])
        if fv <= 0 or fl <= 0 or fv > MAX_SAFE_COORD_FACTOR_VERTEX or fl > MAX_SAFE_COORD_FACTOR_LUMEN_R2:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} unsafe coordinate conversion factor (vertex={fv}, lumen_r2={fl})",
            )
        binding_factor = min(fv, fl)
        linear_mb_upper = claimed_tilde * binding_factor

        if (
            "common_bmax_Mb_linear_dimless" not in row
            or "common_bmax_lower" not in row
            or "common_bmax_physical_GeV_inv" not in row
        ):
            missing.append(f"missing_converted_caps_{sc}")
            continue
        claimed_mb = _q(row["common_bmax_Mb_linear_dimless"])
        claimed_lower = _q(row["common_bmax_lower"])
        claimed_phys = _q(row["common_bmax_physical_GeV_inv"])
        if claimed_mb <= 0 or claimed_lower <= 0 or claimed_phys <= 0:
            return _res("OBSTRUCTED", f"non-positive linear/physical cap in scheme {sc}")
        if claimed_mb > linear_mb_upper or claimed_lower > linear_mb_upper:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} linear M*b cap exceeds conservative coordinate-converted ceiling ({linear_mb_upper})",
            )
        if claimed_lower != claimed_mb:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} common_bmax_lower ({claimed_lower}) != common_bmax_Mb_linear_dimless ({claimed_mb})",
            )
        phys_upper = claimed_mb / COMMON_M_PRIMARY_GEV
        if claimed_phys > phys_upper:
            return _res(
                "OBSTRUCTED",
                f"scheme {sc} physical cap ({claimed_phys}) exceeds M*b / M ({phys_upper})",
            )

        # Verify every display float string against its exact rational (closes @pumice #3743):
        display_checks: list[tuple[str, Q]] = [
            ("common_bmax_tilde_float", claimed_tilde),
            ("common_bmax_Mb_linear_float", claimed_mb),
            ("common_bmax_physical_GeV_inv_float", claimed_phys),
        ]
        if "gg_g1c_vertex_route" in parsed_caps:
            vtx_mb_exact = parsed_caps["gg_g1c_vertex_route"] * fv
            vtx_phys_exact = vtx_mb_exact / COMMON_M_PRIMARY_GEV
            display_checks.extend([
                ("audited_vertex_g1c_Mb_linear_float", vtx_mb_exact),
                ("audited_vertex_g1c_physical_GeV_inv_float", vtx_phys_exact),
            ])
        for dkey, exact_val in display_checks:
            if dkey in row:
                try:
                    dval = _q(row[dkey])
                except Exception:
                    return _res("OBSTRUCTED", f"scheme {sc} malformed display field {dkey!r}: {row[dkey]!r}")
                if abs(dval - exact_val) * 10**6 > exact_val:
                    return _res(
                        "OBSTRUCTED",
                        f"scheme {sc} display field {dkey!r} ({row[dkey]}) deviates from exact rational ({exact_val}) (#3743)",
                    )
        if "channel_bmax_tilde_floats" in row:
            cfloats = row["channel_bmax_tilde_floats"]
            if not isinstance(cfloats, dict) or set(cfloats.keys()) != set(parsed_caps.keys()):
                return _res("OBSTRUCTED", f"scheme {sc} channel_bmax_tilde_floats key mismatch (#3743)")
            for ck, fstr in cfloats.items():
                try:
                    dval = _q(fstr)
                except Exception:
                    return _res("OBSTRUCTED", f"scheme {sc} malformed channel float {ck!r}: {fstr!r}")
                if abs(dval - parsed_caps[ck]) * 10**6 > parsed_caps[ck]:
                    return _res(
                        "OBSTRUCTED",
                        f"scheme {sc} channel float {ck!r} ({fstr}) deviates from exact cap ({parsed_caps[ck]}) (#3743)",
                    )

    if missing:
        return _worse(base, _res("CONDITIONAL", f"C3 guarded checks incomplete: {missing}", {"missing": missing}))
    return _worse(
        base,
        _res(
            "CERTIFIED",
            "shared (c1=28.01, M=m_e, H0=1.43692352e-42 GeV, exact m_IR/M), explicit channel "
            "intersection, and route-safe coordinate conversions certified across all 3 schemes",
        ),
    )


def grade_c4_guarded(m: dict | None) -> dict:
    """Guarded C4: frozen C4 + >=10 mutations + exact -95/256 & -49/32 negative controls + D35/coord/beta_W guards."""
    base = verdict.grade_c4(m)
    if base["grade"] in ("INCOMPLETE", "OBSTRUCTED"):
        return base
    assert isinstance(m, dict)

    missing: list[str] = []
    for neg_flag in ("mutation_escaped", "link1_pass_forged"):
        err = _require_explicit_false(m, neg_flag)
        if err is not None:
            if neg_flag in m:
                return _res("OBSTRUCTED", err)
            missing.append(neg_flag)
    passed = m.get("mutations_passed", 0)
    total = m.get("mutations_total", 0)
    if not (_strict_int(passed) and _strict_int(total) and total >= MIN_GUARDED_MUTATIONS and passed == total):
        missing.append("guarded_mutation_count_below_10")

    if "pumice_counterexample_det" not in m:
        missing.append("missing_pumice_counterexample_det")
    elif _q(m["pumice_counterexample_det"]) != PUMICE_COUNTEREXAMPLE_DET:
        return _res(
            "OBSTRUCTED",
            f"pumice #1702 counterexample det mismatch: got {m['pumice_counterexample_det']!r}, expected -95/256",
        )
    if "pumice_3x3_counterexample_det" not in m:
        missing.append("missing_pumice_3x3_counterexample_det")
    elif _q(m["pumice_3x3_counterexample_det"]) != PUMICE_3X3_COUNTEREXAMPLE_DET:
        return _res(
            "OBSTRUCTED",
            f"pumice #2819 3x3 counterexample det mismatch: got {m['pumice_3x3_counterexample_det']!r}, expected -49/32",
        )
    if "pumice_3185_j0_4_upper_bound" in m and _q(m["pumice_3185_j0_4_upper_bound"]) != PUMICE_3185_J0_4_UPPER:
        return _res(
            "OBSTRUCTED",
            f"pumice #3185 J_0(4) alternating upper bound mismatch: got {m['pumice_3185_j0_4_upper_bound']!r}, expected -39407/99225",
        )

    for flag in (
        "pumice_neg95_over_256_negative_control_passed",
        "d35_naive_fixed_t_rejected",
        "coord_overclaim_mutation_rejected",
        "wrong_beta_w_attribution_rejected",
    ):
        if m.get(flag) is not True:
            missing.append(flag)

    if missing:
        return _worse(base, _res("CONDITIONAL", f"C4 guarded checks incomplete: {missing}", {"missing": missing}))
    return _worse(
        base,
        _res(
            "CERTIFIED",
            f"all {passed}/{total} cross-channel mutations + -95/256, D35, coord, and beta_W negative controls passed",
        ),
    )


def grade_c5_guarded(m: dict | None) -> dict:
    """Guarded C5: frozen C5 + strict non-bool int checks + Lean -95/256 & common-weight cone theorems."""
    if isinstance(m, dict) and "axioms_used" in m:
        ax = m["axioms_used"]
        if not isinstance(ax, (list, tuple)) or any(type(x) is not str for x in ax):
            return _res("OBSTRUCTED", "C5 axioms_used must be a list/tuple of str")
    base = verdict.grade_c5(m)
    if base["grade"] in ("INCOMPLETE", "OBSTRUCTED"):
        return base
    assert isinstance(m, dict)

    for k in ("warnings", "sorry_count", "native_decide_count", "theorem_count",
              "live_mutations_killed", "live_mutations_escaped"):
        if k in m and not _strict_int(m[k]):
            return _res("OBSTRUCTED", f"C5 field {k} must be strict int (not bool/str), got {type(m[k]).__name__}")

    missing = []
    if m.get("pumice_counterexample_formalized") is not True:
        missing.append("pumice_counterexample_not_formalized")
    if m.get("single_weight_psd_cone_formalized") is not True:
        missing.append("single_weight_psd_cone_not_formalized")
    if missing:
        return _worse(base, _res("CONDITIONAL", f"C5 guarded Lean theorems incomplete: {missing}", {"missing": missing}))
    return base


def grade_c6_guarded(m: dict | None) -> dict:
    """Guarded C6: frozen C6 + strict non-bool int checks + frozen Task 0 immutability check."""
    base = verdict.grade_c6(m)
    if base["grade"] in ("INCOMPLETE", "OBSTRUCTED"):
        return base
    assert isinstance(m, dict)

    for k in ("pytest_failed", "pytest_skipped", "pytest_warnings",
              "banned_token_hits", "control_byte_hits"):
        if not _strict_int(m.get(k)):
            return _res("OBSTRUCTED", f"C6 field {k} must be strict int (not bool), got {type(m.get(k)).__name__}")

    if m.get("frozen_gate_13366863_unchanged") is not True:
        return _worse(
            base,
            _res("CONDITIONAL", "frozen 13366863 gate immutability not verified", {"missing": ["frozen_gate_13366863_unchanged"]}),
        )
    return base


def evaluate_all_guarded(
    measurements: dict,
    *,
    pinned_pending_channel_certs: dict[str, dict[str, Any]] | None = None,
) -> dict:
    """Evaluate A5 under Amendments 01-03 guarded rules (wraps frozen verdict.py without mutating it)."""
    if not isinstance(measurements, dict):
        raise ValueError("measurements must be a dict")
    grades = {
        "C1": grade_c1_guarded(measurements.get("C1")),
        "C2": grade_c2_guarded(measurements.get("C2")),
        "C3": grade_c3_guarded(
            measurements.get("C3"),
            pinned_pending_channel_certs=pinned_pending_channel_certs,
        ),
        "C4": grade_c4_guarded(measurements.get("C4")),
        "C5": grade_c5_guarded(measurements.get("C5")),
        "C6": grade_c6_guarded(measurements.get("C6")),
    }
    try:
        frozen_base_verdict = verdict.evaluate_all(measurements)["a5_verdict"]
    except TypeError:
        frozen_base_verdict = "TYPE_ERROR_CAUGHT_BY_GUARD"
    vals = [grades[g]["grade"] for g in verdict.GATES]

    if any(v == "OBSTRUCTED" for v in vals):
        a5_verdict = "A5-OBSTRUCTED"
        slot_status = "FAIL"
    elif "INCOMPLETE" in vals:
        a5_verdict = "A5-INCOMPLETE"
        slot_status = "OPEN"
    elif all(v == "CERTIFIED" for v in vals):
        a5_verdict = "A5-CERTIFIED-COMMON-SLICE"
        slot_status = "CERTIFIED-SLICE"
    else:
        a5_verdict = "A5-PARTIAL-CHANNELS"
        slot_status = "PARTIAL"

    return {
        "amendment": "design_gate_amendment_05",
        "grades": grades,
        "frozen_base_verdict": frozen_base_verdict,
        "a5_verdict": a5_verdict,
        "common_certificate_slot_status": slot_status,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "core_link_1_status": "PARTIAL",
        "link1_full_pass_granted": False,
    }
