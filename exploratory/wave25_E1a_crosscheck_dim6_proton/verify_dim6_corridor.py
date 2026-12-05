#!/usr/bin/env python3
"""Independent cross-check of the Lane E1a dimension-6 p -> e+ pi0 corridor, revision 5.

Reads design_gate.json (revision 5, committed before any revision-5 output) and writes
verification.json, decisions.tsv and report.md to --out (default: this folder).
Standard library only. Every number traces to design_gate.json. Lifetimes and limits are
compared exactly (Fraction); a float enters through the decimal of its shortest repr.

Normalization-free outputs: one-loop pairwise anchors and their mismatches, the scaling
exponents, and the scale gain. Conditional outputs: absolute partial lifetimes, classes,
normalization windows, the scaling audit and the corridor. All of these depend on tau_ref.
The reachability controls replay the builder gate's boundary and interval rules, as pinned
in the gate. The process exits 1 when any control is not reproduced.
"""
import argparse
import hashlib
import json
import math
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"


def _reject_constant(token):
    raise ValueError("non-finite JSON constant rejected: " + token)


def _no_duplicates(pairs):
    """object_pairs_hook: json keeps the last of a repeated key silently, so a repeated key is an error here."""
    keys = [key for key, _ in pairs]
    repeated = sorted({key for key in keys if keys.count(key) > 1})
    if repeated:
        raise ValueError("duplicate JSON key rejected: " + ", ".join(repeated))
    return dict(pairs)


def strict_loads(text, parse_float=float):
    """Strict JSON for the gate and every handoff file: non-finite constants and duplicate keys are rejected."""
    return json.loads(text, parse_float=parse_float, parse_constant=_reject_constant,
                      object_pairs_hook=_no_duplicates)


def exact(x):
    """Exact rational value of a lifetime or limit.

    int, Fraction and Decimal convert exactly. A float converts through its shortest round-trip repr,
    the decimal it was written as, so the float 2.4e34 is the decimal 2.4e34. bool, str and other
    types are rejected; non-finite values are rejected.
    """
    if isinstance(x, bool):
        raise TypeError("partial lifetime must be a real number, got bool")
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, Decimal):
        if not x.is_finite():
            raise ValueError("partial lifetime must be finite, got %r" % (x,))
        return Fraction(x)
    if isinstance(x, float):
        if not math.isfinite(x):
            raise ValueError("partial lifetime must be finite, got %r" % (x,))
        return Fraction(Decimal(repr(x)))
    raise TypeError("partial lifetime must be a real number, got %r" % (x,))


RAW_GATE = GATE_PATH.read_bytes()
GATE = strict_loads(RAW_GATE.decode("utf-8"), parse_float=Decimal)
GATE_SHA256 = hashlib.sha256(RAW_GATE).hexdigest()
IN = GATE["inputs"]
RULES = GATE["decision_rules"]

LIMIT_SK = exact(IN["tau_superK_yr"]["value"])
LIMIT_HK10 = exact(IN["tau_hyperK_10yr_candidate_yr"]["value"])
LIMIT_HK20 = exact(IN["tau_hyperK_20yr_snowmass_yr"]["value"])
TAU_SK = float(IN["tau_superK_yr"]["value"])
TAU_HK10 = float(IN["tau_hyperK_10yr_candidate_yr"]["value"])
TAU_HK20 = float(IN["tau_hyperK_20yr_snowmass_yr"]["value"])
TAU_REF = float(IN["tau_ref"]["value"])
M_REF = float(IN["tau_ref"]["M_ref_GeV"])
A_REF = float(IN["tau_ref"]["alpha_G_inv_ref"])
M_Z = float(IN["M_Z_GeV"]["value"])
A_MZ = [float(IN["alpha_inv_at_MZ"]["alpha%d" % k]) for k in (1, 2, 3)]
B_SM = [float(IN["b_SM"]["b%d" % k]) for k in (1, 2, 3)]
B_MSSM = [float(IN["b_MSSM"]["b%d" % k]) for k in (1, 2, 3)]
M_SUSY = float(IN["M_SUSY_GeV"]["value"])
BAND = float(IN["normalization_band_factor"]["value"])
TRIPLE_TOL = float(RULES["triple_tolerance_alpha_inv"])

PAIRS = (((0, 1), 2, "alpha1=alpha2"), ((0, 2), 1, "alpha1=alpha3"), ((1, 2), 0, "alpha2=alpha3"))
POINT_CLASSES = ("EXCLUDED_NOW", "AT_THRESHOLD_NOT_EXCLUDED", "HYPERK_10YR_FALSIFIABLE", "BEYOND_HYPERK_10YR")
INTERVAL_CLASSES = (
    "AT_THRESHOLD_NOT_EXCLUDED",
    "ALREADY_EXCLUDED",
    "THRESHOLD_STRADDLING_UNRESOLVED",
    "NOT_EXCLUDED_BY_CURRENT_LIMIT",
)
WITHIN = "WITHIN_TOLERANCE"
OUTSIDE = "OUTSIDE_TOLERANCE"


def tau_physical(m_gev, alpha_inv):
    """Dimension-6 gauge exchange: Gamma ~ alpha_G^2 / M_X^4, so tau ~ M_X^4 (alpha_G^-1)^2."""
    return TAU_REF * (m_gev / M_REF) ** 4 * (alpha_inv / A_REF) ** 2


def tau_inverted(m_gev, alpha_inv):
    """Wave 10 Pillar 4 channel 5b form as written: tau ~ M_X^4 (38 / alpha_G^-1)^2."""
    return TAU_REF * (m_gev / M_REF) ** 4 * (A_REF / alpha_inv) ** 2


def mass_at_bound(tau_bound, alpha_inv, form):
    """Mass at which the given scaling form reaches tau_bound at this alpha_G^-1."""
    ratio = (tau_bound / TAU_REF) ** 0.25
    if form == "physical":
        return M_REF * ratio * (A_REF / alpha_inv) ** 0.5
    if form == "inverted":
        return M_REF * ratio * (alpha_inv / A_REF) ** 0.5
    raise ValueError("unknown scaling form: " + form)


def _positive(value):
    """Exact positive lifetime. Non-numeric, bool, non-finite and non-positive inputs are rejected, not classified."""
    tau = exact(value)
    if tau <= 0:
        raise ValueError("partial lifetime must be positive, got %r" % (value,))
    return tau


def survival_class(tau):
    """Point class of a partial lifetime tau/B in years, gate revision 5, compared exactly.

    tau below the Super-Kamiokande limit: EXCLUDED_NOW. tau equal to the limit: AT_THRESHOLD_NOT_EXCLUDED.
    Above the limit and at or below the 10-year Hyper-K sensitivity: HYPERK_10YR_FALSIFIABLE, which is
    forecast-testable and never a guaranteed exclusion. Above the sensitivity: BEYOND_HYPERK_10YR.
    Non-numeric, bool, non-finite and non-positive inputs are rejected, not classified.
    """
    tau = _positive(tau)
    if tau < LIMIT_SK:
        return "EXCLUDED_NOW"
    if tau == LIMIT_SK:
        return "AT_THRESHOLD_NOT_EXCLUDED"
    if tau <= LIMIT_HK10:
        return "HYPERK_10YR_FALSIFIABLE"
    return "BEYOND_HYPERK_10YR"


def interval_class(tau_min, tau_max):
    """Class of a closed prediction interval [tau_min, tau_max] against the Super-Kamiokande limit, compared exactly.

    Checked in this order: the singleton at the limit, then the whole interval below the limit,
    then an interval that straddles the limit (unresolved), then an interval at or above the limit.
    No Hyper-K reach label is assigned to an interval: the builder gate defines none.
    """
    lo = _positive(tau_min)
    hi = _positive(tau_max)
    if lo > hi:
        raise ValueError("interval lower end exceeds upper end: %r > %r" % (tau_min, tau_max))
    if lo == LIMIT_SK and hi == LIMIT_SK:
        return "AT_THRESHOLD_NOT_EXCLUDED"
    if hi < LIMIT_SK:
        return "ALREADY_EXCLUDED"
    if lo < LIMIT_SK <= hi:
        return "THRESHOLD_STRADDLING_UNRESOLVED"
    return "NOT_EXCLUDED_BY_CURRENT_LIMIT"


def reachability_controls():
    """Replay the builder gate's reachability controls, as pinned in this gate (revision 5), compared exactly."""
    spec = GATE["reachability_controls"]
    points = []
    for row in spec["points"]:
        tau = row["tau_years"]
        got = survival_class(tau)
        points.append({
            "tau_years": float(tau),
            "expected": row["expected"],
            "got": got,
            "provenance": row["provenance"],
            "ok": got == row["expected"],
        })
    intervals = []
    for row in spec["intervals"]:
        lo, hi = row["interval_years"]
        got = interval_class(lo, hi)
        intervals.append({
            "interval_years": [float(lo), float(hi)],
            "expected": row["expected"],
            "got": got,
            "provenance": row["provenance"],
            "ok": got == row["expected"],
        })
    return {
        "points": points,
        "intervals": intervals,
        "all_ok": all(r["ok"] for r in points + intervals),
    }


def gate_pins():
    """Builder and corridor gate pins as recorded in this gate. The replay compares recorded values only."""
    builder = GATE["builder_gate_pin"]
    corridor = GATE["corridor_gate_pin"]
    return {
        "builder_commit": builder["commit"],
        "builder_blob_sha256": builder["blob_sha256"],
        "corridor_commit": corridor["commit"],
        "corridor_blob_sha256": corridor["blob_sha256"],
    }


def scale_gain():
    """Mass-threshold ratio at fixed alpha_G^-1. M is proportional to tau^(1/4) in both scaling forms."""
    return {
        "hyperk_10yr_over_superK": (TAU_HK10 / TAU_SK) ** 0.25,
        "hyperk_20yr_over_superK": (TAU_HK20 / TAU_SK) ** 0.25,
    }


def couplings_at(start_scale, start_inv, b, scale):
    """One-loop running: alpha_i^-1(mu) = alpha_i^-1(start) - b_i ln(mu/start) / (2 pi)."""
    log_ratio = math.log(scale / start_scale)
    return [start_inv[k] - b[k] * log_ratio / (2.0 * math.pi) for k in range(3)]


def pair_meeting(start_scale, start_inv, b, i, j):
    """Scale where couplings i and j meet, or None when it lies below the start scale."""
    denom = b[i] - b[j]
    if denom == 0.0:
        return None
    log_ratio = 2.0 * math.pi * (start_inv[i] - start_inv[j]) / denom
    if log_ratio <= 0.0:
        return None
    return start_scale * math.exp(log_ratio)


def build_anchors():
    a_susy = couplings_at(M_Z, A_MZ, B_SM, M_SUSY)
    frames = (
        ("SM_nonSUSY", M_Z, A_MZ, B_SM),
        ("MSSM_1TeV", M_SUSY, a_susy, B_MSSM),
    )
    anchors = []
    for frame_name, s0, a0, b in frames:
        for (i, j), k, label in PAIRS:
            name = frame_name + ":" + label
            scale = pair_meeting(s0, a0, b, i, j)
            if scale is None:
                anchors.append({"anchor": name, "status": "NO_PHYSICAL_MEETING"})
                continue
            inv = couplings_at(s0, a0, b, scale)
            alpha_g_inv = inv[i]
            tau_p = tau_physical(scale, alpha_g_inv)
            tau_i = tau_inverted(scale, alpha_g_inv)
            class_p = survival_class(tau_p)
            class_i = survival_class(tau_i)
            class_low = survival_class(tau_p / BAND)
            class_high = survival_class(tau_p * BAND)
            mismatch = abs(inv[k] - alpha_g_inv)
            anchors.append({
                "anchor": name,
                "frame": frame_name,
                "pair": label,
                "scale_GeV": scale,
                "alpha_G_inv": alpha_g_inv,
                "meeting_residual": abs(inv[i] - inv[j]),
                "third_coupling_mismatch": mismatch,
                "triple_status": WITHIN if mismatch < TRIPLE_TOL else OUTSIDE,
                "tau_physical_yr": tau_p,
                "class_physical": class_p,
                "tau_inverted_yr": tau_i,
                "class_inverted": class_i,
                "flag_scaling": class_p != class_i,
                "class_at_band_low": class_low,
                "class_at_band_high": class_high,
                "robust_physical": class_low == class_high,
                "hyperk10_window_factor_lo": TAU_SK / tau_p,
                "hyperk10_window_factor_hi": TAU_HK10 / tau_p,
            })
    return anchors


def scaling_audit():
    rows = []
    for a in (26.0, 38.0, 50.0):
        m = M_REF
        tau_p = tau_physical(m, a)
        tau_i = tau_inverted(m, a)
        rows.append({
            "alpha_G_inv": a,
            "M_GeV": m,
            "tau_physical_yr": tau_p,
            "tau_inverted_yr": tau_i,
            "ratio_inverted_over_physical": tau_i / tau_p,
            "expected_ratio": (A_REF / a) ** 4,
        })
    return rows


def corridor_rows():
    rows = []
    for n in range(81):
        a = 20.0 + 0.5 * n
        rows.append({
            "alpha_G_inv": a,
            "M_superK_physical_GeV": mass_at_bound(TAU_SK, a, "physical"),
            "M_hyperK10_physical_GeV": mass_at_bound(TAU_HK10, a, "physical"),
            "M_hyperK20_physical_GeV": mass_at_bound(TAU_HK20, a, "physical"),
            "M_superK_inverted_GeV": mass_at_bound(TAU_SK, a, "inverted"),
            "M_hyperK10_inverted_GeV": mass_at_bound(TAU_HK10, a, "inverted"),
        })
    return rows


def summarize(anchors):
    physical = [x for x in anchors if "class_physical" in x]
    return {
        "flipped_by_scaling": [x["anchor"] for x in physical if x["flag_scaling"]],
        "not_robust_to_band": [x["anchor"] for x in physical if not x["robust_physical"]],
        "within_tolerance": [x["anchor"] for x in physical if x["triple_status"] == WITHIN],
        "sm_nonsusy_within_tolerance": [
            x["anchor"] for x in physical
            if x["frame"] == "SM_nonSUSY" and x["triple_status"] == WITHIN
        ],
    }


def decision_rows(anchors):
    controls = reachability_controls()
    rows = [
        ("D01", "scaling", "physical", "tau ~ M^4 alpha_G^-2 adopted",
         "dimension-6 gauge exchange: Gamma ~ alpha_G^2 / M^4"),
        ("D02", "scaling", "inverted", "Pillar 4 form compared only; equal to physical at alpha_G^-1 = 38",
         "channel345_gw_cmb_sm_bounds.py line 322"),
        ("D03", "bound", "superK_epi0", "%.6e yr" % TAU_SK,
         "Super-Kamiokande arXiv:2010.16098v2, 90% CL lower bound, 450 kton-years; value matches primary text in two source checks (boards #240, #471)"),
        ("D04", "sensitivity", "hyperK_10yr_candidate", "%.6e yr" % TAU_HK10,
         "arXiv:1805.04163v2 TABLE I p. 17 (90% CL UL) and TABLE XLVIII p. 255 ('Sensitivity (90% CL)'), 1.9 Mton-years over 10 years; a projected sensitivity, not an existing bound; value matches primary text in two source checks (boards #240, #471) and in the full text read for revision 5"),
        ("D05", "bound", "hyperK_20yr_snowmass", "%.6e yr" % TAU_HK20,
         "arXiv:2203.02029v2 abstract: 3.8 Mton-years over 20 years; no confidence level is stated in the text, so not like-for-like with the 90% CL bounds"),
        ("D06", "normalization", "tau_ref", "%.6e yr at M=%.1e GeV, alpha^-1=%g" % (TAU_REF, M_REF, A_REF),
         "inherited from Pillar 4; not derived; sensitivity reference only (gate revision 5)"),
        ("D07", "assumption", "normalization_band", "%g" % BAND,
         "sensitivity parameter only"),
        ("D08", "assumption", "M_SUSY", "%g GeV" % M_SUSY,
         "threshold for MSSM-like anchors"),
        ("D09", "assumption", "triple_tolerance", "%g" % TRIPLE_TOL,
         "alpha_inv units; WITHIN_TOLERANCE is a pairwise condition, not a triple meeting"),
        ("D10", "boundary", "point_at_superK_limit", survival_class(LIMIT_SK),
         "builder gate d6f2f64 at_threshold_not_excluded (singleton interval at the limit); rev-4 gate point_classes"),
        ("D11", "boundary", "point_at_hyperK10_sensitivity", survival_class(LIMIT_HK10),
         "builder gate d6f2f64 within_forecast_corridor, at or below the 10-year sensitivity; forecast-testable, not a guaranteed exclusion"),
        ("D12", "interval", "closed_interval_rule", "four interval classes; no Hyper-K reach label",
         "builder gate d6f2f64 lifetime_interval_policy; the builder defines no interval reach class"),
        ("D13", "comparison", "exact_rational", "int, Fraction, Decimal exact; float via shortest repr; no tolerance",
         "gate revision 5 decision_rules.comparison; binary64 limits are not used in any comparison"),
    ]
    for n, a in enumerate(anchors, 1):
        decision_id = "A%02d" % n
        if "class_physical" not in a:
            rows.append((decision_id, "anchor", a["anchor"], a["status"], "no meeting above start scale"))
            continue
        value = "physical=%s|inverted=%s|robust=%s|%s" % (
            a["class_physical"], a["class_inverted"], a["robust_physical"], a["triple_status"])
        rows.append((decision_id, "anchor", a["anchor"], value,
                     "scale %.4e GeV, alpha_G^-1 %.3f" % (a["scale_GeV"], a["alpha_G_inv"])))
    for n, c in enumerate(controls["points"] + controls["intervals"], 1):
        if "interval_years" in c:
            name = "interval [%.4e, %.4e] yr" % tuple(c["interval_years"])
        else:
            name = "point %.4e yr" % c["tau_years"]
        value = "got=%s|expected=%s|reproduced=%s" % (c["got"], c["expected"], "yes" if c["ok"] else "no")
        rows.append(("C%02d" % n, "control", name, value, c["provenance"]))
    return rows


def write_decisions(anchors, out=HERE):
    lines = ["decision_id\tkind\tname\tvalue\tbasis"]
    for row in decision_rows(anchors):
        lines.append("\t".join(row))
    (out / "decisions.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def anchor_table(anchors):
    head = ("| anchor | M_X [GeV] | alpha_G^-1 | tau physical [yr] | class physical | "
            "tau inverted [yr] | class inverted | robust | triple status |")
    rule = "|---|---|---|---|---|---|---|---|---|"
    out = [head, rule]
    for a in anchors:
        if "class_physical" not in a:
            out.append("| %s | - | - | - | %s | - | - | - | - |" % (a["anchor"], a["status"]))
            continue
        out.append("| %s | %.4e | %.3f | %.4e | %s | %.4e | %s | %s | %s |" % (
            a["anchor"], a["scale_GeV"], a["alpha_G_inv"], a["tau_physical_yr"], a["class_physical"],
            a["tau_inverted_yr"], a["class_inverted"], "yes" if a["robust_physical"] else "no",
            a["triple_status"]))
    return "\n".join(out)


def mismatch_table(anchors):
    head = "| anchor | M_X [GeV] | alpha_G^-1 | third-coupling mismatch [alpha^-1] | triple status |"
    rule = "|---|---|---|---|---|"
    out = [head, rule]
    for a in anchors:
        if "scale_GeV" not in a:
            out.append("| %s | - | - | - | %s |" % (a["anchor"], a["status"]))
            continue
        out.append("| %s | %.4e | %.3f | %.4f | %s |" % (
            a["anchor"], a["scale_GeV"], a["alpha_G_inv"], a["third_coupling_mismatch"], a["triple_status"]))
    return "\n".join(out)


def window_table(anchors):
    head = "| anchor | tau physical at tau_ref [yr] | tau_ref factors giving HYPERK_10YR_FALSIFIABLE |"
    rule = "|---|---|---|"
    out = [head, rule]
    for a in anchors:
        if "class_physical" not in a:
            out.append("| %s | - | - |" % a["anchor"])
            continue
        out.append("| %s | %.4e | (%.4e, %.4e] |" % (
            a["anchor"], a["tau_physical_yr"], a["hyperk10_window_factor_lo"], a["hyperk10_window_factor_hi"]))
    return "\n".join(out)


def scale_gain_table():
    rec = scale_gain()
    ref = GATE["scale_gain_reference"]
    head = "| quantity | recomputed | builder v1.1 reference (3a04690) | absolute difference |"
    rule = "|---|---|---|---|"
    out = [head, rule]
    labels = (("hyperk_10yr_over_superK", "Hyper-K 10 yr over Super-K"),
              ("hyperk_20yr_over_superK", "Hyper-K 20 yr over Super-K (confidence level not stated; reference only)"))
    for key, label in labels:
        reference = float(ref[key])
        out.append("| %s | %.12f | %.12f | %.1e |" % (label, rec[key], reference, abs(rec[key] - reference)))
    return "\n".join(out)


def corridor_table(rows):
    head = ("| alpha_G^-1 | M SuperK physical [GeV] | M HyperK10 physical [GeV] | "
            "M SuperK inverted [GeV] | M HyperK10 inverted [GeV] |")
    rule = "|---|---|---|---|---|"
    out = [head, rule]
    for r in rows:
        if abs(r["alpha_G_inv"] / 5.0 - round(r["alpha_G_inv"] / 5.0)) > 1e-9:
            continue
        out.append("| %.1f | %.4e | %.4e | %.4e | %.4e |" % (
            r["alpha_G_inv"], r["M_superK_physical_GeV"], r["M_hyperK10_physical_GeV"],
            r["M_superK_inverted_GeV"], r["M_hyperK10_inverted_GeV"]))
    return "\n".join(out)


def controls_table(controls):
    head = "| control | input [yr] | expected | got | provenance | reproduced |"
    rule = "|---|---|---|---|---|---|"
    out = [head, rule]
    for r in controls["points"]:
        out.append("| point | %.4e | %s | %s | %s | %s |" % (
            r["tau_years"], r["expected"], r["got"], r["provenance"], "yes" if r["ok"] else "no"))
    for r in controls["intervals"]:
        out.append("| interval | [%.4e, %.4e] | %s | %s | %s | %s |" % (
            r["interval_years"][0], r["interval_years"][1], r["expected"], r["got"], r["provenance"],
            "yes" if r["ok"] else "no"))
    return "\n".join(out)


def render_report(anchors, audit, summary, corridor):
    controls = reachability_controls()
    pins = gate_pins()
    scale_rows = ["| alpha_G^-1 | tau physical [yr] | tau inverted [yr] | inverted/physical | (38/alpha^-1)^4 |",
                  "|---|---|---|---|---|"]
    for r in audit:
        scale_rows.append("| %.1f | %.4e | %.4e | %.4f | %.4f |" % (
            r["alpha_G_inv"], r["tau_physical_yr"], r["tau_inverted_yr"],
            r["ratio_inverted_over_physical"], r["expected_ratio"]))
    text = [
        "# E1a cross-check, revision 5: dimension-6 p -> e+ pi0 corridor",
        "",
        "Independent recomputation from the frozen `design_gate.json` (revision 5, sha256 `%s`). "
        "Stdlib only. Outputs: `verification.json`, `decisions.tsv`, `report.md`. It checks derivations only; "
        "the sourced numbers are checked separately." % GATE_SHA256,
        "",
        "Builder gate pins: commit %s, blob `%s`. Corridor gate pins: commit %s, blob `%s`." % (
            pins["builder_commit"], pins["builder_blob_sha256"],
            pins["corridor_commit"], pins["corridor_blob_sha256"]),
        "",
        "Comparisons are exact (revision 5). The limits are the decimal values in the gate, read exactly. An int, Fraction "
        "or Decimal lifetime converts exactly. A float converts through its shortest repr, so the float 2.4e34 is the decimal "
        "2.4e34. A float has float precision: its spacing is 4.6e18 yr near 2.4e34 and 9.2e18 yr near 7.8e34, so a float "
        "cannot place a lifetime inside a narrower band. Use int, Fraction or Decimal for inputs near a limit.",
        "",
        "Absolute partial lifetimes below are conditional on the inherited normalization `tau_ref`, which is not "
        "derived here. They are not benchmark predictions: the builder gate v1.4 (commit d6f2f64) forbids a universal "
        "normalization.",
        "",
        "## Reachability controls (builder gate d6f2f64)",
        "",
        "Each control is classified by this verifier and compared with the builder's expected class, given here in the revision-5 labels (class_vocabulary_map in the gate). The builder's controls are classifier fixtures, not physical predictions. "
        "Two of the point rows are boundary cases implied by the builder's rules; their provenance says so.",
        "",
        controls_table(controls),
        "",
        "All controls reproduced: %s." % ("yes" if controls["all_ok"] else "no"),
        "",
        "## Normalization-free results",
        "",
        "- Scaling. The physical dimension-6 form has tau/B proportional to M_X^4 (alpha_G^-1)^2, that is alpha_G^-2. "
        "The Pillar 4 form is proportional to alpha_G^+2. The sign of the alpha_G exponent is the only scaling "
        "difference, and it does not depend on tau_ref.",
        "- Scale gain at fixed alpha_G^-1, (tau_HK / tau_SK)^(1/4), against the builder's conditional values:",
        "",
        scale_gain_table(),
        "",
        "- One-loop pairwise meetings. WITHIN_TOLERANCE means only that the third coupling lies within the tolerance "
        "of a pairwise meeting. It is not an exact triple meeting and not a GUT claim.",
        "",
        mismatch_table(anchors),
        "",
        "## Conditional on the inherited normalization",
        "",
        "- Flipped by the scaling correction: %s." % (", ".join(summary["flipped_by_scaling"]) or "none"),
        "- Not robust to the assumed x%g normalization band: %s." % (
            BAND, ", ".join(summary["not_robust_to_band"]) or "none"),
        "- Within-tolerance pairwise anchors (not triple meetings): %s." % (
            ", ".join(summary["within_tolerance"]) or "none"),
        "- SM non-SUSY within-tolerance anchors: %s." % (", ".join(summary["sm_nonsusy_within_tolerance"]) or "none"),
        "",
        "Each class holds only at the stated normalization. The window table gives, for each physical anchor, the "
        "range of tau_ref factors over which it stays HYPERK_10YR_FALSIFIABLE. The lower end is open, because tau "
        "equal to the Super-Kamiokande limit is AT_THRESHOLD_NOT_EXCLUDED; the upper end is closed, because the within "
        "band includes the 10-year sensitivity. The endpoints are binary64 ratios shown for display; no class depends on them.",
        "",
        "## Anchor table (conditional on tau_ref)",
        "",
        anchor_table(anchors),
        "",
        "## Normalization windows for HYPERK_10YR_FALSIFIABLE",
        "",
        window_table(anchors),
        "",
        "## Scaling audit at M_X = 1e16 GeV (conditional on tau_ref)",
        "",
        "\n".join(scale_rows),
        "",
        "## Corridor (conditional on tau_ref)",
        "",
        "Mass thresholds at which each bound is reached, for each scaling form. Every alpha_G^-1 on the 0.5 grid "
        "from 20 to 60 is in `verification.json` under `corridor`.",
        "",
        corridor_table(corridor),
        "",
        "## Honest Open Limits",
        "",
        "1. The absolute normalization (tau_ref = 1e35 yr at M_X = 1e16 GeV, alpha_G^-1 = 38) is inherited from "
        "Pillar 4. It is not derived from the hadronic matrix element or the renormalization factor, and under the "
        "gate's normalization policy it is a sensitivity reference only. The partial lifetime 1/Gamma(p -> e+ pi0) "
        "is assumed to be the quantity bounded by tau/B.",
        "2. The Super-Kamiokande bound 2.4e34 yr at 90% CL (450 kton-years) matches arXiv:2010.16098 in two source checks (boards #240 and #471). This lane has not re-read the paper itself.",
        "3. The Hyper-Kamiokande 7.8e34 yr is a projected 90% CL sensitivity for 1.9 Mton-years over 10 years. It matches "
        "arXiv:1805.04163v2 in two source checks (boards #240 and #471) and in the full text read for revision 5 (TABLE I p. 17; "
        "TABLE XLVIII p. 255).",
        "4. The 1e35 yr figure is attributed to arXiv:2203.02029v2 at 3.8 Mton-years over 20 years (abstract). The text states "
        "no confidence level for it (confidence level not stated), so it is not compared at 90% CL and its scale gain is a reference only. "
        "The Pillar 4 label '~10 yr' is inconsistent with the 20-year attribution.",
        "5. Running is one loop only. The SUSY threshold is set at 1 TeV, so two-loop and threshold effects are not estimated.",
        "6. The triple tolerance (1.0 in alpha^-1), the normalization band (x3) and the 1 TeV threshold are assumptions. "
        "The marginal MSSM anchors depend on them.",
        "7. Gauge-boson mass matching and the M_X/M_U threshold relation are not derived. The one-loop meeting scale is "
        "used as M_X, so anchor lifetimes are conditional on that identification.",
        "8. Dimension-5 triplet exchange and RPV p -> nubar K+ are outside this check (Lane E1b).",
        "9. This is a verifier. It does not validate the builder's corridor; it recomputes the same quantities from the frozen inputs.",
        "10. Revision 1 was committed with its outputs in 47b5574, so its pre-generation freeze cannot be shown from history. "
        "Revision 2 was committed alone in 22e07c1, before any revision-2 output. Revision 3 changes labels and scope only; "
        "it was committed alone in d974326, before any revision-3 output. Revision 4 changes the boundary labels and adds "
        "the closed-interval classes; it was committed alone in d39c50d, before any revision-4 output. The revision-3 "
        "statement that its upper edge matched the corridor gate was wrong and is withdrawn. Revision 5 changes the numeric "
        "comparison to exact arithmetic and the handoff replay to exact equality for inputs, controls and labels, corrects the "
        "Hyper-K citation and the channel wording, and was committed alone in 42d969d, before any revision-5 output.",
        "11. Closed intervals carry no Hyper-K reach label. The builder gate defines none, so an interval is not classified "
        "against the 10-year sensitivity here.",
        "12. The corridor gate e23c9f2 gives no class for a lifetime equal to the Super-Kamiokande limit. This lane follows "
        "the builder gate there (AT_THRESHOLD_NOT_EXCLUDED).",
        "13. The 10-year Hyper-Kamiokande value is a projected 90% CL sensitivity: TABLE XLVIII labels it 'Sensitivity (90% CL)' "
        "and TABLE I labels the same row '90% CL UL'. A point in HYPERK_10YR_FALSIFIABLE is forecast-testable, never a guaranteed exclusion.",
        "14. Boundary convention. A lifetime exactly at the 10-year sensitivity is HYPERK_10YR_FALSIFIABLE here, following the "
        "builder's at-or-below rule. The E-Matrix AMD-06 proton classifier uses a strict less-than against 7.8e34 in its reach "
        "test, so a lifetime exactly at 7.8e34 is not counted as reach there. The split is documented, not changed, and it "
        "changes no verdict in either lane.",
        "15. Float intake has float precision. A float lifetime is classed by the decimal of its shortest repr. Integers, "
        "Fractions and Decimals are exact; inputs near a limit should use them.",
        "16. The Hyper-Kamiokande source is TABLE I (p. 17) and TABLE XLVIII (p. 255). Fig. 149 is not cited: its caption, which "
        "carries the same exposure phrase, belongs to the neutrino mass-hierarchy and octant figure.",
        "",
    ]
    return "\n".join(text)


def write_report(anchors, audit, summary, corridor, out=HERE):
    (out / "report.md").write_text(render_report(anchors, audit, summary, corridor), encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Regenerate the E1a cross-check outputs from the frozen gate.")
    parser.add_argument("--out", type=Path, default=HERE,
                        help="folder for verification.json, decisions.tsv and report.md (default: this folder)")
    args = parser.parse_args(argv)
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    anchors = build_anchors()
    audit = scaling_audit()
    corridor = corridor_rows()
    summary = summarize(anchors)
    controls = reachability_controls()
    payload = {
        "design_gate_sha256": GATE_SHA256,
        "inputs": {
            "tau_superK_yr": TAU_SK,
            "tau_hyperK_10yr_candidate_yr": TAU_HK10,
            "tau_hyperK_20yr_snowmass_yr": TAU_HK20,
            "tau_ref_yr": TAU_REF,
            "M_ref_GeV": M_REF,
            "alpha_G_inv_ref": A_REF,
            "normalization_band_factor": BAND,
            "M_SUSY_GeV": M_SUSY,
            "triple_tolerance_alpha_inv": TRIPLE_TOL,
        },
        "gate_pins": gate_pins(),
        "reachability_controls": controls,
        "scaling_audit": audit,
        "anchors": anchors,
        "corridor": corridor,
        "summary": summary,
        "scale_gain": scale_gain(),
    }
    (out / "verification.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    write_decisions(anchors, out)
    write_report(anchors, audit, summary, corridor, out)
    print("design_gate sha256:", GATE_SHA256)
    print(anchor_table(anchors))
    print("flipped_by_scaling:", summary["flipped_by_scaling"])
    print("not_robust_to_band:", summary["not_robust_to_band"])
    print("reachability controls reproduced:", "yes" if controls["all_ok"] else "no")
    print("wrote verification.json, decisions.tsv, report.md to", out)
    return 0 if controls["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
