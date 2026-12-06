"""Strictly grade-driven 5-class verdict reducer for Wave 25 Lane B1b."""

from __future__ import annotations

REQUIRED_GATES = (
    "G0_lean_trilayer_f0",
    "G1_controls",
    "G2_torsion_free_contraction",
    "G3_torsion_free_h21_zero_fi",
    "G4_b2_dual_id_handoff",
)

VALID_GRADES = {"PASS", "FAIL", "OPEN", "SEARCH_EXHAUSTED"}

VERDICT_CLASSES = (
    "B1B-TORSION-FREE-PASS",
    "B1B-G2-ONLY-HOLD",
    "B1B-SEARCH-EXHAUSTED",
    "B1B-OPEN",
    "B1B-FAIL",
)


def compute_verdict(grades: dict[str, str]) -> dict[str, object]:
    """Compute Lane B1b verdict purely from measured gate grades.

    Rules (deterministic, total, FAIL-dominant):
      - Any gate FAIL -> B1B-FAIL.
      - G0 or G1 not PASS (i.e. OPEN or SEARCH_EXHAUSTED) -> B1B-OPEN.
      - G2 == SEARCH_EXHAUSTED -> B1B-SEARCH-EXHAUSTED.
      - G2 == OPEN -> B1B-OPEN.
      - G2 == PASS and G3 == SEARCH_EXHAUSTED -> B1B-G2-ONLY-HOLD.
      - G2 == PASS and G3 == OPEN -> B1B-OPEN.
      - G2 == PASS and G3 == PASS and G4 == PASS -> B1B-TORSION-FREE-PASS.
      - Otherwise (G2 == G3 == PASS, G4 == OPEN/SEARCH_EXHAUSTED) -> B1B-OPEN.
    """
    missing = [g for g in REQUIRED_GATES if g not in grades]
    extra = [g for g in grades if g not in REQUIRED_GATES]
    if missing or extra:
        raise ValueError(f"Gate key mismatch: missing={missing}, extra={extra}")

    bad = {k: v for k, v in grades.items() if not isinstance(v, str) or v not in VALID_GRADES}
    if bad:
        raise ValueError(f"Invalid gate grades: {bad}")

    g0 = grades["G0_lean_trilayer_f0"]
    g1 = grades["G1_controls"]
    g2 = grades["G2_torsion_free_contraction"]
    g3 = grades["G3_torsion_free_h21_zero_fi"]
    g4 = grades["G4_b2_dual_id_handoff"]

    if any(v == "FAIL" for v in (g0, g1, g2, g3, g4)):
        verdict = "B1B-FAIL"
        reason = "One or more mandatory certification gates failed."
    elif g0 != "PASS" or g1 != "PASS":
        verdict = "B1B-OPEN"
        reason = "Foundational Lean or control regression gates are not yet complete."
    elif g2 == "SEARCH_EXHAUSTED":
        verdict = "B1B-SEARCH-EXHAUSTED"
        reason = "Torsion-free Moritz trilayer window exhausted with zero certified P2/dP1/F0 contractions."
    elif g2 == "OPEN":
        verdict = "B1B-OPEN"
        reason = "G2 torsion-free point-contraction sweep has not yet executed."
    elif g3 == "SEARCH_EXHAUSTED":
        verdict = "B1B-G2-ONLY-HOLD"
        reason = "Torsion-free Moritz trilayers passed G2 contractions, but zero passed smooth h21_plus=0 Mukai-FI orientifolds."
    elif g3 == "PASS" and g4 == "PASS":
        verdict = "B1B-TORSION-FREE-PASS"
        reason = "All 5 gates passed: torsion-free det=1 Moritz trilayer CERTIFIED_H3_MINUS handoff ready for Lane B2."
    else:
        verdict = "B1B-OPEN"
        reason = "Downstream orientifold or B2 handoff certification remains open."

    return {
        "verdict": verdict,
        "gates": dict(grades),
        "b2_handoff_ready": verdict == "B1B-TORSION-FREE-PASS",
        "reason": reason,
    }
