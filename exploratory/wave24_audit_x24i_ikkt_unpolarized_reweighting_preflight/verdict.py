"""X24I frozen verdict code (erratum 51). Every verdict is computed from measured grades.

Committed in the design commit, before any audit chain ran. analysis.py builds the grade
dictionary from measurements and calls these functions; nothing here is a literal verdict.
"""
from __future__ import annotations

SU3_CAL = ("OK", "AT-RISK", "BIASED")
CHANGE = ("CLEAN", "GRADE-NEUTRAL", "GRADE-CHANGING")
GO = ("CONFIRMED", "CONFIRMED-WITH-SCOPE", "AMENDED", "REFUTED")
RECOMMEND = ("a", "b", "c", "d")


def grade_threshold(z, ok, bad):
    """OK if |z| <= ok, BAD if |z| > bad, TENSION in between; None -> OPEN."""
    if z is None:
        return "OPEN"
    z = abs(z)
    return "OK" if z <= ok else ("BAD" if z > bad else "TENSION")


def su3_calibration(m):
    """m: measured dict with keys
    z_24i_vs_indep (|z| of 24I sign average vs pooled independent estimate),
    z_between_indep (max |z| between independent chains / starting sign domains / samplers),
    flips_24i (sign changes between consecutive 24I SU(3) rows), se_ratio_24i (24I blocked SE
    over the autocorrelation-based SE from the same rows), real (bool, Pf real at SU(3))."""
    zs = [m["z_24i_vs_indep"], m["z_between_indep"]]
    if any(z is None for z in zs):
        return "AT-RISK"
    worst = max(abs(z) for z in zs)
    if worst > 4.0:
        return "BIASED"
    ok = (worst <= 3.0 and m["flips_24i"] >= 100
          and 0.5 <= m["se_ratio_24i"] <= 2.0)
    return "OK" if ok else "AT-RISK"


def change_6ff03d8(m):
    """m: grades_pre (dict of 24I grades with the pre-refresh cutoff action), grades_aligned
    (same with the aligned action), verdict_pre, verdict_aligned, text_match (bool: estimators
    match the frozen text), estimate_before_change (bool or None: any SU(4) estimate computed
    or printed before the change), su4_incomplete_at_change (bool)."""
    if m["grades_pre"] != m["grades_aligned"] or m["verdict_pre"] != m["verdict_aligned"]:
        return "GRADE-CHANGING"
    if (m["text_match"] and m["estimate_before_change"] is False
            and m["su4_incomplete_at_change"]):
        return "CLEAN"
    return "GRADE-NEUTRAL"


def reweight_go(g):
    """g: kernel (PASS/FAIL), reflection (PASS/FAIL), recomputed_verdict (24I reducer on my
    recomputed grades), indep_phase (OK/TENSION/BAD/OPEN), indep_snr (float, my pooled SU(4)
    phase SNR), indep_ward (PASS/FAIL), indep_dist (OK/TENSION/BAD), winding (PASS/FAIL),
    su3_cal, change, scope_flags (list of measured scope findings)."""
    if (g["kernel"] != "PASS" or g["recomputed_verdict"] != "REWEIGHT-GO"
            or g["indep_phase"] in ("BAD", "OPEN") or g["indep_snr"] is None or g["indep_snr"] < 2.0):
        return "REFUTED"
    if (g["indep_ward"] != "PASS" or g["indep_phase"] == "TENSION" or g["indep_dist"] == "BAD"
            or g["change"] == "GRADE-CHANGING" or g["su3_cal"] == "BIASED"
            or g["winding"] != "PASS" or g["reflection"] != "PASS"):
        return "AMENDED"
    if (g["su3_cal"] == "AT-RISK" or g["change"] == "GRADE-NEUTRAL" or g["indep_dist"] == "TENSION"
            or len(g["scope_flags"]) > 0):
        return "CONFIRMED-WITH-SCOPE"
    return "CONFIRMED"


def recommend(go, c):
    """go: reweight_go verdict. c: cost-model measurements:
    su5_hours_snr5 (central core-hours per start for phase SNR 5 at SU(5)),
    su5_ceiling (24), named_changes (list of measured defects in 24I's next-step design)."""
    if go == "REFUTED":
        return "d"
    if c["su5_hours_snr5"] is None or c["su5_hours_snr5"] > c["su5_ceiling"]:
        return "c"
    if go == "AMENDED" or len(c["named_changes"]) > 0:
        return "b"
    return "a"


def all_verdicts(grades):
    su3 = su3_calibration(grades["su3"])
    change = change_6ff03d8(grades["change"])
    g = dict(grades["go"], su3_cal=su3, change=change)
    go = reweight_go(g)
    rec = recommend(go, grades["cost"])
    return {"su3_calibration": su3, "change_6ff03d8": change, "reweight_go": go,
            "recommendation": rec}
