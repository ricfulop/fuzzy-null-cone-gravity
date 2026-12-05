#!/usr/bin/env python3
"""Independent cross-check of the Lane E1a dimension-6 p -> e+ pi0 corridor.

Reads design_gate.json, which is frozen before the run, and writes
verification.json, decisions.tsv and report.md beside this file.
Standard library only. Every number is traced to design_gate.json.
"""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"


def _reject_constant(token):
    raise ValueError("non-finite JSON constant rejected: " + token)


RAW_GATE = GATE_PATH.read_bytes()
GATE = json.loads(RAW_GATE.decode("utf-8"), parse_constant=_reject_constant)
GATE_SHA256 = hashlib.sha256(RAW_GATE).hexdigest()
IN = GATE["inputs"]
RULES = GATE["decision_rules"]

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


def survival_class(tau):
    if tau < TAU_SK:
        return "EXCLUDED_NOW"
    if tau < TAU_HK10:
        return "HYPERK_10YR_FALSIFIABLE"
    return "BEYOND_HYPERK_10YR"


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
                "triple_status": "GUT_CANDIDATE" if mismatch < TRIPLE_TOL else "NOT_TRIPLE_UNIFIED",
                "tau_physical_yr": tau_p,
                "class_physical": class_p,
                "tau_inverted_yr": tau_i,
                "class_inverted": class_i,
                "flag_scaling": class_p != class_i,
                "class_at_band_low": class_low,
                "class_at_band_high": class_high,
                "robust_physical": class_low == class_high,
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
        "gut_candidates": [x["anchor"] for x in physical if x["triple_status"] == "GUT_CANDIDATE"],
        "sm_nonsusy_triple_meetings": [
            x["anchor"] for x in physical
            if x["frame"] == "SM_nonSUSY" and x["triple_status"] == "GUT_CANDIDATE"
        ],
    }


def decision_rows(anchors):
    rows = [
        ("D01", "scaling", "physical", "tau ~ M^4 alpha_G^-2 adopted",
         "dimension-6 gauge exchange: Gamma ~ alpha_G^2 / M^4"),
        ("D02", "scaling", "inverted", "Pillar 4 form compared only; equal to physical at alpha_G^-1 = 38",
         "channel345_gw_cmb_sm_bounds.py line 322"),
        ("D03", "bound", "superK_epi0", "%.6e yr" % TAU_SK,
         "Super-Kamiokande arXiv:2010.16098; excerpt, paper re-read pending"),
        ("D04", "bound", "hyperK_10yr_candidate", "%.6e yr" % TAU_HK10,
         "UNVERIFIED run time"),
        ("D05", "bound", "hyperK_20yr_snowmass", "%.6e yr" % TAU_HK20,
         "Snowmass arXiv:2203.02029; 20 years of running"),
        ("D06", "normalization", "tau_ref", "%.6e yr at M=%.1e GeV, alpha^-1=%g" % (TAU_REF, M_REF, A_REF),
         "inherited from Pillar 4; not derived"),
        ("D07", "assumption", "normalization_band", "%g" % BAND,
         "sensitivity parameter only"),
        ("D08", "assumption", "M_SUSY", "%g GeV" % M_SUSY,
         "threshold for MSSM-like anchors"),
        ("D09", "assumption", "triple_tolerance", "%g" % TRIPLE_TOL,
         "alpha_inv units for GUT_CANDIDATE"),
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
    return rows


def write_decisions(anchors):
    lines = ["decision_id\tkind\tname\tvalue\tbasis"]
    for row in decision_rows(anchors):
        lines.append("\t".join(row))
    (HERE / "decisions.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def anchor_table(anchors):
    head = ("| anchor | M_X [GeV] | alpha_G^-1 | tau physical [yr] | class physical | "
            "tau inverted [yr] | class inverted | robust | triple |")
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


def write_report(anchors, audit, summary, corridor):
    scale_rows = ["| alpha_G^-1 | tau physical [yr] | tau inverted [yr] | inverted/physical | (38/alpha^-1)^4 |",
                  "|---|---|---|---|---|"]
    for r in audit:
        scale_rows.append("| %.1f | %.4e | %.4e | %.4f | %.4f |" % (
            r["alpha_G_inv"], r["tau_physical_yr"], r["tau_inverted_yr"],
            r["ratio_inverted_over_physical"], r["expected_ratio"]))
    text = [
        "# E1a cross-check: dimension-6 p -> e+ pi0 corridor",
        "",
        "Independent recomputation from the frozen `design_gate.json` "
        "(sha256 `%s`). Stdlib only. Outputs: `verification.json`, `decisions.tsv`." % GATE_SHA256,
        "",
        "## Headline",
        "",
        "- Flipped by the scaling correction: %s." % (", ".join(summary["flipped_by_scaling"]) or "none"),
        "- Not robust to the assumed x%g normalization band: %s." % (
            BAND, ", ".join(summary["not_robust_to_band"]) or "none"),
        "- Triple-unification candidates: %s." % (", ".join(summary["gut_candidates"]) or "none"),
        "- SM non-SUSY triple meetings: %s." % (", ".join(summary["sm_nonsusy_triple_meetings"]) or "none"),
        "",
        "Every headline is conditional on the inherited normalization (`tau_ref`), which is not derived here.",
        "",
        "## Scaling audit at M_X = 1e16 GeV",
        "",
        "\n".join(scale_rows),
        "",
        "## One-loop unification anchors",
        "",
        anchor_table(anchors),
        "",
        "## Corridor",
        "",
        "Mass thresholds at which each bound is reached, for each scaling form. Every alpha_G^-1 on the "
        "0.5 grid from 20 to 60 is in `verification.json` under `corridor`.",
        "",
        corridor_table(corridor),
        "",
        "## Honest Open Limits",
        "",
        "1. The absolute normalization (tau_ref = 1e35 yr at M_X = 1e16 GeV, alpha_G^-1 = 38) is inherited "
        "from Pillar 4 and is not derived from the hadronic matrix element or the renormalization factor. "
        "It is assumed to be the partial lifetime 1/Gamma(p -> e+ pi0), the quantity bounded by tau/B.",
        "2. The Super-Kamiokande bound 2.4e34 yr is taken from a search excerpt and must be re-read in arXiv:2010.16098.",
        "3. The Hyper-Kamiokande 10-year candidate 7.8e34 yr is unverified. The 1e35 yr figure is a 20-year "
        "Snowmass number per the excerpt, so the Pillar 4 label '~10 yr' needs review.",
        "4. Running is one loop only. The SUSY threshold is set at 1 TeV, so two-loop and threshold effects are not estimated.",
        "5. The triple-unification tolerance (1.0 in alpha^-1) and the normalization band (x3) are assumptions. "
        "The marginal MSSM anchors depend on them.",
        "6. Dimension-5 triplet exchange and RPV p -> nubar K+ are outside this check (Lane E1b).",
        "7. This is a verifier. It does not validate the builder's corridor; it recomputes the same quantity on the frozen inputs.",
        "",
    ]
    (HERE / "report.md").write_text("\n".join(text), encoding="utf-8")


def main():
    anchors = build_anchors()
    audit = scaling_audit()
    corridor = corridor_rows()
    summary = summarize(anchors)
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
        "scaling_audit": audit,
        "anchors": anchors,
        "corridor": corridor,
        "summary": summary,
    }
    (HERE / "verification.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    write_decisions(anchors)
    write_report(anchors, audit, summary, corridor)
    print("design_gate sha256:", GATE_SHA256)
    print(anchor_table(anchors))
    print("flipped_by_scaling:", summary["flipped_by_scaling"])
    print("not_robust_to_band:", summary["not_robust_to_band"])
    print("wrote verification.json, decisions.tsv, report.md")


if __name__ == "__main__":
    main()
