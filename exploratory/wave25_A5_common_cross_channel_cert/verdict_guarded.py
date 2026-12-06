"""Guarded verdict wrapper for Wave 25 A5 (Design Gate Amendments 01–09).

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
  - Amendments 02–05 (#2819, #3125, #3185, #3299, #3400, #3419, #3421, #3692, #3725, #3730,
    #3733, #3743, #3758, #3764, #3880, #3944, #3948, #3987, #3988):
      * Strict explicit False on all negative flags, 3-way provenance pin equality, exact
        upstream-derived ceilings for Vertex G1c / Lumen R2 / A4b M3, code-pinned pending-channel
        registry requirement, binding-route validation, and display-float verification.
  - Amendment 06 (#4588, #5563, #5569, #5571, #5582, #5589, #5656, #5682, #5701, #9055,
    #9064, #9073, #9109, #9136, #9146, #9160, #9314, #9335, #9358, #9364, #9384, #9396):
      * Populates PINNED_PENDING_CHANNEL_CERTS in production with 4-auditor non-Gemini signed-off
        A2d D06 (0a64e2c9, hh_a2b_dd_corridor, B_raw == B via (B+1)^3*delta_hh < A_eff) and
        triple-audited A3g D04/D05 (cc5225e2/cedb7467, hpsi_u1_ir_control, B_raw == B - 1 via
        B^3*delta_hpsi < A_eff), enforcing per-channel delta_IR separation (NEVER reusing gg
        AUDITED_DELTA_IR_UPPER on hpsi or delta_hpsi on hh), Machin pi_lo G1->G2 A_eff ceiling
        (< 24/5), and explicit per-route channel_bmax_raw_Mb_caps validation.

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

def _atan_inv_partial(x: int, n_terms: int) -> Q:
    """Exact alternating Machin partial sum sum_{k=0}^{n_terms-1} (-1)^k / ((2k+1) * x^(2k+1))."""
    acc = Q(0)
    for k in range(n_terms):
        acc += Q(1 if k % 2 == 0 else -1, (2 * k + 1) * (x ** (2 * k + 1)))
    return acc


# Rigorous rational lower bound on pi via Machin's identity: 16*S(5,24) - 4*S(239,25) < pi (#5582/#5589)
MACHIN_PI_LO = 16 * _atan_inv_partial(5, 24) - 4 * _atan_inv_partial(239, 25)


def delta_hpsi_exact(eps: Q) -> Q:
    """Exact A3g IR-excision bound delta_IR(eps) = eps^2 / (1 - eps^2)^5 (#5656/#5682).

    NEVER substitute gg AUDITED_DELTA_IR_UPPER here (which is 14.005x larger)!
    """
    e2 = eps * eps
    return e2 / ((Q(1) - e2) ** 5)


def delta_hh_fg4_exact(eps: Q) -> Q:
    """Exact A2d D06 F_g4_imp IR deficit bound delta_b2 + delta_b3_amgm from frozen design_gate & S3 q2_rem (#5701)."""
    c1_fg4 = Q(99)
    psi3_fg4 = (21, -537, 2701, -5091, 4122, -1216)  # (1 - p)^3 * (21 - 474*p + 1216*p^2)
    q2_rem_fg4 = Q(3093907985534376563244057791491661, 4951760157141521099596496896)
    lam = Q(1) / ((Q(1) - eps * eps) ** 4)
    delta_b2 = lam * c1_fg4 * eps * eps
    k3_ub = lam * sum((Q(abs(psi3_fg4[k])) * (eps ** (k + 1)) / Q(k + 1) for k in range(len(psi3_fg4))), Q(0))
    delta_b3 = (k3_ub * k3_ub) / (4 * q2_rem_fg4)
    return delta_b2 + delta_b3


def verify_a3g_a_eff_from_g1(a_eff: Q, theoretical_ceiling: Q, rho_max_ub: Q) -> bool:
    """Verify A3g A_eff lies strictly below its theoretical ceiling and <= Machin-pi_lo G1->G2 bound (#5563/#5569/#5582/#5589)."""
    if a_eff <= 0 or a_eff >= theoretical_ceiling:
        return False
    rhs_lo = theoretical_ceiling * (Q(1) - Q(2) * (Q(1) + rho_max_ub) / (Q(2000) * MACHIN_PI_LO))
    return a_eff <= rhs_lo


# Pinned audited A3g D05 (cedb7467; D04 cc5225e2 audited @helix #9314, D05 @pumice #9335 & @helix #9364)
A3G_HANDOFF_SHA256 = "eeb8c9ba8d9a85f1f2a26f9d511159064b34d0b546a5537c8a731c74f6789088"
A3G_A_EFF_PURE_THEORETICAL_CEILING = Q(24, 5)
A3G_A_EFF_ORTHO_THEORETICAL_CEILING = Q(976, 145)
A3G_RHO_PURE_UB = max(
    Q(7928134817105023068315482855399, 2**98),
    Q(4781952771640577713514301767501, 2**97),
)
A3G_RHO_ORTHO_UB = max(
    Q(855953260493886783926734245301, 2**93),
    Q(9558495902109786935987491556015, 2**96),
)
A3G_A_EFF_PURE_EXACT = Q(3012167884248318102666823279283, 2**99)
A3G_A_EFF_ORTHO_EXACT = Q(4101105133916837606164669633553, 2**99)
A3G_DELTA_IR_EXACT: dict[str, Q] = {sc: delta_hpsi_exact(eps) for sc, eps in EXPECTED_MIR_OVER_M.items()}
MAX_AUDITED_A3G_HPSI_BTILDE: dict[str, Q] = {
    "H0_over_me": Q(84390605673628285723165964),
    "1e-10": Q(7803747),
    "1e-6": Q(16812),
}
MAX_AUDITED_A3G_HPSI_BRAW_MB: dict[str, Q] = {
    "H0_over_me": Q(84390605673628285723165963),
    "1e-10": Q(7803746),
    "1e-6": Q(16811),
}

# Pinned audited A2d D06 (0a64e2c9; 4-auditor non-Gemini sign-off @helix #9109, @cipher #9116, @pumice #9099/#9117/#9160, @swift-basalt #9146)
A2D_HANDOFF_SHA256 = "dcc37b5b4dedc537646a62c2f1b878b6b08362d8c3df74d77749525856dff2e8"
A2D_A_EFF_FG3_EXACT = Q(76677, 1000)
A2D_A_EFF_FG4_EXACT = Q(26509, 1000)
A2D_DELTA_IR_FG4_EXACT: dict[str, Q] = {sc: delta_hh_fg4_exact(eps) for sc, eps in EXPECTED_MIR_OVER_M.items()}
MAX_AUDITED_A2D_HH_BTILDE: dict[str, Q] = {
    "H0_over_me": Q(32352662580064876080291995),
    "1e-10": Q(2991706),
    "1e-6": Q(6444),
}
MAX_AUDITED_A2D_HH_BRAW_MB: dict[str, Q] = dict(MAX_AUDITED_A2D_HH_BTILDE)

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

# Code-pinned audited source certificates for h-psi (A3g D05 cedb7467) & h-h (A2d D06 0a64e2c9) (Amendment 06).
# Synthetic reachability / fail-closed tests may override with explicit mock or empty {} registries.
PINNED_PENDING_CHANNEL_CERTS: dict[str, dict[str, Any]] = {
    "hpsi_u1_ir_control": {
        "sha256": A3G_HANDOFF_SHA256,
        "source_commit": "cedb7467 (A3g D05; D04 cc5225e2 audited @helix #9314, D05 @pumice #9335 & @helix #9364)",
        "raw_cutoff_rule": "B_minus_1",
        "cube_shift": 0,
        "a_eff_exact": A3G_A_EFF_PURE_EXACT,
        "theoretical_a_eff_ceiling": A3G_A_EFF_PURE_THEORETICAL_CEILING,
        "rho_max_ub": A3G_RHO_PURE_UB,
        "delta_ir_by_scheme": A3G_DELTA_IR_EXACT,
        "max_b_tilde_by_scheme": {sc: f"{v.numerator}/{v.denominator}" for sc, v in MAX_AUDITED_A3G_HPSI_BTILDE.items()},
        "max_b_raw_Mb_by_scheme": {sc: f"{v.numerator}/{v.denominator}" for sc, v in MAX_AUDITED_A3G_HPSI_BRAW_MB.items()},
    },
    "hh_a2b_dd_corridor": {
        "sha256": A2D_HANDOFF_SHA256,
        "source_commit": "0a64e2c9 (A2d D06; 4-auditor non-Gemini sign-off @helix #9109, @cipher #9116, @pumice #9099/#9117/#9160, @swift-basalt #9146)",
        "raw_cutoff_rule": "B_exact",
        "cube_shift": 1,
        "a_eff_exact": A2D_A_EFF_FG4_EXACT,
        "delta_ir_by_scheme": A2D_DELTA_IR_FG4_EXACT,
        "max_b_tilde_by_scheme": {sc: f"{v.numerator}/{v.denominator}" for sc, v in MAX_AUDITED_A2D_HH_BTILDE.items()},
        "max_b_raw_Mb_by_scheme": {sc: f"{v.numerator}/{v.denominator}" for sc, v in MAX_AUDITED_A2D_HH_BRAW_MB.items()},
    },
}

MIN_SUPPLEMENTAL_PINS = 10
MIN_AMEND06_PINS = 8
MIN_AMEND07_PINS = 3
MIN_GUARDED_MUTATIONS = 10
REQUIRED_OPEN_BLOCKER_IDS = ("L1-OPEN-01", "L1-OPEN-02", "L1-OPEN-03", "L1-OPEN-05", "L1-INFO-06")
REQUIRED_CLOSED_BLOCKER_IDS = ("L1-OPEN-04", "L1-OPEN-07")
REQUIRED_A3B_HGAMMA_SCOPE_VERBATIM = (
    "not vendored (A3b G2 FAIL, frozen HMRV Example-1 phi class, D99 a0a2ad91; "
    "verdict A3B-FAIL-NO-FUNCTIONAL; G0b closed D97, G1 structure PASS D41, "
    "G3 not run; no hgamma Link 1 key)"
)
REQUIRED_A3B_HGAMMA_STATUS = "OPEN_G2_FAIL_NO_HGAMMA_KEY"
REQUIRED_A3B_HGAMMA_CONFIRMED_INTAKE_SUMMARY = (
    "G0b pole factorization PASS (D97 a00d0e65); G1 structural grade PASS "
    "(D41; projection and Regge premises); G2 FAIL (frozen HMRV Example-1 "
    "phi class and c1<=30 ladder, D99 a0a2ad91 / D100 49442fe1, co-signed "
    "@cipher #9690/#9728, replayed @pumice #9725); G3 not run; h-gamma not "
    "vendored, no h-gamma Link 1 key; guarded reducer A3B-FAIL-NO-FUNCTIONAL; "
    "nothing from A3b enters the common slice."
)
EXPECTED_OPEN_LINK1_BLOCKERS: tuple[dict[str, str], ...] = (
    {
        "id": "L1-OPEN-01",
        "lane": (
            "A3b h-gamma (D99 a0a2ad91 / D100 49442fe1; verdict d946dd95..., "
            "report c5d69be9...; G0 PASS, G1 PASS, G2 FAIL, G3 OPEN -> A3B-FAIL-NO-FUNCTIONAL)"
        ),
        "status": REQUIRED_A3B_HGAMMA_STATUS,
        "description": REQUIRED_A3B_HGAMMA_SCOPE_VERBATIM,
    },
    {
        "id": "L1-OPEN-02",
        "lane": "A3f D08 finite-window pin (7cb5f42a, 1539aa8f...); all-spin flat-space h-psi closed separately by A3g D04/D05 (cedb7467, eeb8c9ba...)",
        "status": "OPEN_A3F_HISTORICAL_SCOPE_SUPERSEDED_FOR_HPSI_BMAX_BY_A3G",
        "description": (
            "Original pinned A3f D08 (7cb5f42a, 1539aa8f...) certifies the finite window "
            "(112 (beta,k) pairs, 57 distinct J) with U2_uniform_all_spin_tail_certified=false. "
            "Uniform all-spin h-psi continuum positivity (J >= 3/2) and flat-space b_max are now "
            "closed by triple-audited A3g D04/D05 (cc5225e2/cedb7467, eeb8c9ba...); A3f D08 stays "
            "pinned untouched for U0/U1/finite-window provenance."
        ),
    },
    {
        "id": "L1-OPEN-03",
        "lane": "hh nonlinear B4 R^4 (g0) continuum (A2c B2 closed 4e740427...; A2d D06 0a64e2c9 closed flat-space R^3/B4_imp)",
        "status": "OPEN_R4_G0_SEPARATE",
        "description": (
            "A2c certifies twice-subtracted B2 continuum positivity (4e740427...) and 4-auditor "
            "A2d D06 (0a64e2c9, dcc37b5b...) certifies flat-space R^3/B4_imp (F_g3_imp, F_g4_imp) "
            "all-spin continuum positivity & b_max; four-times-subtracted nonlinear R^4 (g0) "
            "continuum positivity remains separate."
        ),
    },
    {
        "id": "L1-OPEN-05",
        "lane": "Full non-perturbative coupled 4-channel SDP (Lane A D02 closed as S1 mu_IR=1 GeV #3485/#3516/#3529)",
        "status": "OPEN",
        "description": (
            "Lane A IR-scheme ruling D02 is closed as S1 (mu_IR=1 GeV) with recorded caveats; "
            "full non-perturbative coupled 4-channel (gg, hg, hpsi, hh) multi-functional SDP "
            "beyond A5's harmonized 5-channel single-functional common slice and exact 1-loop "
            "single-measure block-PSD remains open."
        ),
    },
    {
        "id": "L1-INFO-06",
        "lane": "A4b M1 Amendment A1 (lumen, label-only)",
        "status": "OPEN_LABEL_ONLY",
        "description": (
            "Frozen m1_results.json keys bds08_180_units_xi0 / bds08_eq16_and_eq55_exact carry "
            "L_E sign; logged for next M1 revision (#1674/#1707), zero numeric effect."
        ),
    },
)
EXPECTED_CLOSED_LINK1_BLOCKERS: tuple[dict[str, str], ...] = (
    {
        "id": "L1-OPEN-04",
        "lane": "X-A1-Ex2-BetaG2 D07 (@vertex 8d28dc9d, handoff 907d22a5...; @cipher #9358 be2329c0 / v2 24444f96 ledger 33807fbc...)",
        "status": "CLOSED_AUDITED_CONFIRMED_WITH_NOTES_8d28dc9d",
        "description": (
            "D11 block from b41d2f50 (3983d282..., unchanged) lifted by @cipher D13 (#9358) & "
            "v2 ledger 24444f96 (33807fbc...): verdict_at_d07=AUDIT_CONFIRMED_WITH_NOTES, "
            "open_findings=[], F01-F07 & I01 closed, F03_handoff_sha_matches_blob=true against "
            "independently hashed vendored 8d28dc9d handoff 907d22a5... (link1_pass_claimed=false). "
            "Preserves S1/S2 scope notes (P5c scalar/dyadic consistency supplemented by coordinated "
            "peer replays #9252/#9229/#9310/#9321; D07 Jet2D integrals not replayed independently, "
            "bounded by audit clean-room K_tot < 102.5). Downstream A1-loop intake remains separate "
            "from A5's pinned cipher_a1_loop.json (63fc1e6c...)."
        ),
    },
    {
        "id": "L1-OPEN-07",
        "lane": "A5 C3 5-channel impact-parameter caps for hh (A2d D06 0a64e2c9) & hpsi (A3g D04/D05 cc5225e2/cedb7467)",
        "status": "CLOSED_BY_AMENDMENT_06",
        "description": (
            "Closed by code-pinning 4-auditor non-Gemini signed-off A2d D06 (0a64e2c9, dcc37b5b..., "
            "hh B_raw==B = 32352662580064876080291995 / 2991706 / 6444, 12.74x above Lumen R2) and "
            "triple-audited A3g D04/D05 (cc5225e2/cedb7467, eeb8c9ba..., hpsi B_tilde = "
            "84390605673628285723165964 / 7803747 / 16812, B_raw = B_tilde - 1, 33.23x/34.55x above "
            "Lumen R2) with per-channel delta_IR separation, Machin pi_lo G1->G2 check, and explicit "
            "per-route raw Mb caps. Promotes C3 CONDITIONAL -> CERTIFIED and A5 A5-PARTIAL-CHANNELS -> "
            "A5-CERTIFIED-COMMON-SLICE (slot=CERTIFIED-SLICE) while keeping link1_full_pass_granted=false."
        ),
    },
)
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

    if "ex2_intake_ok" in m and m["ex2_intake_ok"] is not True:
        return _res(
            "OBSTRUCTED",
            f"X-A1-Ex2 D07 intake check failed: ex2_intake_ok={m['ex2_intake_ok']!r} (#9595/#9606/#9742)",
        )

    missing: list[str] = []
    if "ex2_intake_ok" not in m:
        missing.append("ex2_intake_ok_missing")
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

    if "amend06_pins_verified" in m or "amend06_pins_total" in m:
        a6_v = m.get("amend06_pins_verified")
        a6_t = m.get("amend06_pins_total")
        if not (_strict_int(a6_v) and _strict_int(a6_t) and a6_t >= MIN_AMEND06_PINS and a6_v == a6_t):
            missing.append("amend06_pins_incomplete")
    if "amend07_pins_verified" in m or "amend07_pins_total" in m:
        a7_v = m.get("amend07_pins_verified")
        a7_t = m.get("amend07_pins_total")
        if not (_strict_int(a7_v) and _strict_int(a7_t) and a7_t >= MIN_AMEND07_PINS and a7_v == a7_t):
            missing.append("amend07_pins_incomplete")

    if missing:
        return _worse(base, _res("CONDITIONAL", f"C1 guarded checks incomplete: {missing}", {"missing": missing}))
    return _worse(
        base,
        _res(
            "CERTIFIED",
            f"all {m['upstream_pins_verified']}/{m['upstream_pins_total']} core pins + "
            f"{sup_v}/{sup_t} supplemental Link 1 pins"
            + (f" + {m['amend06_pins_verified']}/{m['amend06_pins_total']} Amendment 06 pins" if "amend06_pins_verified" in m else "")
            + (f" + {m['amend07_pins_verified']}/{m['amend07_pins_total']} Amendment 07 pins" if "amend07_pins_verified" in m else "")
            + ", beta_W attribution, and L_E=-L_MP sign map verified",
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

        # If a code-pinned cert exists for a present pending channel, enforce its exact audited ceiling,
        # channel-specific delta_IR / cube inequality, Machin pi_lo A_eff guard, and per-route b_raw_Mb (#5563/#5656/#5701/#9136):
        raw_caps_field = row.get("channel_bmax_raw_Mb_caps")
        parsed_raw_caps: dict[str, Q] = {}
        if raw_caps_field is not None:
            if not isinstance(raw_caps_field, dict):
                return _res("OBSTRUCTED", f"scheme {sc} channel_bmax_raw_Mb_caps must be a dict")
            extra_raw = sorted(set(raw_caps_field.keys()) - set(REQUIRED_CHANNEL_CAP_KEYS))
            if extra_raw:
                return _res("OBSTRUCTED", f"scheme {sc} unrecognized channel_bmax_raw_Mb_caps key(s): {extra_raw}")
            for rck, rval in raw_caps_field.items():
                rv = _q(rval)
                if rv <= 0:
                    return _res("OBSTRUCTED", f"scheme {sc} non-positive raw Mb cap for {rck!r}")
                parsed_raw_caps[rck] = rv

        for ck in PENDING_IMPACT_CAP_KEYS:
            if ck in parsed_caps and ck in cert_registry:
                cert = cert_registry[ck]
                max_pend = _q(cert["max_b_tilde_by_scheme"][sc])
                b_ck = parsed_caps[ck]
                if b_ck > max_pend:
                    return _res(
                        "OBSTRUCTED",
                        f"scheme {sc} pending channel {ck!r} ({b_ck}) exceeds pinned certificate ceiling ({max_pend})",
                    )
                if "a_eff_exact" in cert and "delta_ir_by_scheme" in cert:
                    a_eff_cert = cert["a_eff_exact"] if isinstance(cert["a_eff_exact"], Q) else _q(cert["a_eff_exact"])
                    d_raw = cert["delta_ir_by_scheme"][sc]
                    delta_cert = d_raw if isinstance(d_raw, Q) else _q(d_raw)
                    if delta_cert <= 0 or a_eff_cert <= 0:
                        return _res("OBSTRUCTED", f"scheme {sc} invalid pinned a_eff or delta_ir for {ck!r}")
                    if "theoretical_a_eff_ceiling" in cert and "rho_max_ub" in cert:
                        ceil_c = cert["theoretical_a_eff_ceiling"]
                        rho_c = cert["rho_max_ub"]
                        if not verify_a3g_a_eff_from_g1(a_eff_cert, ceil_c, rho_c):
                            return _res("OBSTRUCTED", f"scheme {sc} pinned {ck!r} A_eff fails Machin pi_lo G1->G2 bound")
                    shift = int(cert.get("cube_shift", 0))
                    if ((b_ck + shift) ** 3) * delta_cert >= a_eff_cert:
                        return _res(
                            "OBSTRUCTED",
                            f"scheme {sc} channel {ck!r} ({b_ck}, shift={shift}) violates exact per-channel cube bound (#5656/#5701)",
                        )
                    # Check explicit per-channel metadata fields when exported by C3 (catches delta_IR swaps & A_eff inflation live!)
                    if ck == "hpsi_u1_ir_control":
                        if "hpsi_delta_ir_exact" in row:
                            if _q(row["hpsi_delta_ir_exact"]) != delta_hpsi_exact(EXPECTED_MIR_OVER_M[sc]):
                                return _res(
                                    "OBSTRUCTED",
                                    f"scheme {sc} hpsi_delta_ir_exact does not match exact eps^2/(1-eps^2)^5 (#5656/#5682)",
                                )
                        if "a3g_a_eff_pure_exact" in row:
                            a_row = _q(row["a3g_a_eff_pure_exact"])
                            if not verify_a3g_a_eff_from_g1(a_row, A3G_A_EFF_PURE_THEORETICAL_CEILING, A3G_RHO_PURE_UB) or a_row != a_eff_cert:
                                return _res(
                                    "OBSTRUCTED",
                                    f"scheme {sc} a3g_a_eff_pure_exact ({a_row}) fails Machin pi_lo / <24/5 ceiling guard (#5563/#5569)",
                                )
                    elif ck == "hh_a2b_dd_corridor":
                        if "hh_delta_ir_exact" in row:
                            if _q(row["hh_delta_ir_exact"]) != A2D_DELTA_IR_FG4_EXACT[sc]:
                                return _res(
                                    "OBSTRUCTED",
                                    f"scheme {sc} hh_delta_ir_exact does not match exact A2d F_g4_imp delta_IR (#5701)",
                                )
                        if "a2d_a_eff_fg4_exact" in row:
                            if _q(row["a2d_a_eff_fg4_exact"]) != A2D_A_EFF_FG4_EXACT:
                                return _res(
                                    "OBSTRUCTED",
                                    f"scheme {sc} a2d_a_eff_fg4_exact does not match pinned 26509/1000",
                                )
                if "raw_cutoff_rule" in cert:
                    rule = cert["raw_cutoff_rule"]
                    if ck not in parsed_raw_caps:
                        missing.append(f"missing_raw_Mb_cap_{sc}:{ck}")
                    else:
                        b_raw = parsed_raw_caps[ck]
                        max_raw = _q(cert["max_b_raw_Mb_by_scheme"][sc])
                        expected_raw = (b_ck - Q(1)) if rule == "B_minus_1" else b_ck
                        if b_raw != expected_raw or b_raw > max_raw:
                            return _res(
                                "OBSTRUCTED",
                                f"scheme {sc} channel {ck!r} raw Mb cap ({b_raw}) violates rule {rule!r} (expected {expected_raw}, max {max_raw}) (#5571/#9136)",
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
        for rck, rv in parsed_raw_caps.items():
            if claimed_mb > rv:
                return _res(
                    "OBSTRUCTED",
                    f"scheme {sc} linear M*b cap ({claimed_mb}) exceeds per-route raw Mb cap {rck!r} ({rv}) (#9136)",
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
        if "channel_bmax_raw_Mb_floats" in row:
            rfloats = row["channel_bmax_raw_Mb_floats"]
            if not isinstance(rfloats, dict) or set(rfloats.keys()) != set(parsed_raw_caps.keys()):
                return _res("OBSTRUCTED", f"scheme {sc} channel_bmax_raw_Mb_floats key mismatch (#3743)")
            for ck, fstr in rfloats.items():
                try:
                    dval = _q(fstr)
                except Exception:
                    return _res("OBSTRUCTED", f"scheme {sc} malformed channel raw Mb float {ck!r}: {fstr!r}")
                if abs(dval - parsed_raw_caps[ck]) * 10**6 > parsed_raw_caps[ck]:
                    return _res(
                        "OBSTRUCTED",
                        f"scheme {sc} channel raw Mb float {ck!r} ({fstr}) deviates from exact raw cap ({parsed_raw_caps[ck]}) (#3743)",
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

    # Enforce exact full-row Link 1 blocker ledger & A3b D99 G2 FAIL scope integrity
    # (closes @pumice #9520/#9609/#9725, @calcite #9676/#9696, @cipher #9700/#9728,
    # @helix #9702(d), @photon #9718/#9743):
    # - Absent key degrades to CONDITIONAL (NEVER CERTIFIED, closing #9702(d) while preserving
    #   legacy frozen-fixture CONDITIONAL behavior).
    # - Present key deviating in ANY row/field/order/appended text OBSTRUCTS immediately!
    if "open_link1_blockers_ledger" not in m:
        missing.append("missing_open_link1_blockers_ledger")
    elif m["open_link1_blockers_ledger"] != list(EXPECTED_OPEN_LINK1_BLOCKERS):
        return _res(
            "OBSTRUCTED",
            "open_link1_blockers_ledger does not match exact pinned Amendment 09 rows (#9520/#9609/#9676/#9700/#9718/#9728)",
        )
    if "closed_link1_blockers_ledger" not in m:
        missing.append("missing_closed_link1_blockers_ledger")
    elif m["closed_link1_blockers_ledger"] != list(EXPECTED_CLOSED_LINK1_BLOCKERS):
        return _res(
            "OBSTRUCTED",
            "closed_link1_blockers_ledger does not match exact pinned Amendment 09 rows (#9520/#9609/#9676/#9696)",
        )
    if "a3b_hgamma_scope_verbatim" not in m:
        missing.append("missing_a3b_hgamma_scope_verbatim")
    elif m["a3b_hgamma_scope_verbatim"] != REQUIRED_A3B_HGAMMA_SCOPE_VERBATIM:
        return _res(
            "OBSTRUCTED",
            "a3b_hgamma_scope_verbatim deviates from exact pinned D99 G2 FAIL string (#9700/#9718/#9728/#9743)",
        )
    if "a3b_hgamma_confirmed_intake_summary" not in m:
        missing.append("missing_a3b_hgamma_confirmed_intake_summary")
    elif m["a3b_hgamma_confirmed_intake_summary"] != REQUIRED_A3B_HGAMMA_CONFIRMED_INTAKE_SUMMARY:
        return _res(
            "OBSTRUCTED",
            "a3b_hgamma_confirmed_intake_summary deviates from exact pinned D99 A3B-FAIL-NO-FUNCTIONAL summary (#9743)",
        )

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

    if "vendored_provenance_verified" in m and m["vendored_provenance_verified"] is not True:
        return _res(
            "OBSTRUCTED",
            f"vendored_provenance_verified must be explicit bool True, got {m['vendored_provenance_verified']!r} (#9530)",
        )

    missing_c6: list[str] = []
    if m.get("frozen_gate_13366863_unchanged") is not True:
        missing_c6.append("frozen_gate_13366863_unchanged")
    if "vendored_provenance_verified" not in m:
        missing_c6.append("vendored_provenance_verified")
    if missing_c6:
        return _worse(
            base,
            _res("CONDITIONAL", f"C6 guarded checks incomplete: {missing_c6} (#9722)", {"missing": missing_c6}),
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
        "amendment": "design_gate_amendment_09",
        "grades": grades,
        "frozen_base_verdict": frozen_base_verdict,
        "a5_verdict": a5_verdict,
        "common_certificate_slot_status": slot_status,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "core_link_1_status": "PARTIAL",
        "link1_full_pass_granted": False,
    }
