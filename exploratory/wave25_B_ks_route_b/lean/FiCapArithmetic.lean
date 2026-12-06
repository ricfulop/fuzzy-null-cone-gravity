/-
Lane B (wave 25): arithmetic of the orientifold FI-cap lemma, pure Init, Lean 4.36.0.

Covers only the arithmetic. For S = dP_n the audit's image-pair cap is
floor((n + 3) / 2) and the required rank is r = n + 1 (X24K probe 2, from the
trace 1 - n). The geometric trace and the projection are NOT formalised here.
They stay PLAUSIBLE in the report.

No Mathlib, no Std. Only the core tactics `omega` and `decide`.
-/

/-- The cap covers the rank exactly when n ≤ 1, i.e. S = P2 (n = 0) or dP1 (n = 1). -/
theorem fi_cap_covers_rank_iff (n : Nat) : (n + 3) / 2 ≥ n + 1 ↔ n ≤ 1 := by
  omega

/-- P2 (n = 0): cap 1 covers rank 1. -/
theorem fi_cap_P2 : (0 + 3) / 2 ≥ 0 + 1 := by
  decide

/-- dP1 (n = 1): cap 2 covers rank 2. -/
theorem fi_cap_dP1 : (1 + 3) / 2 ≥ 1 + 1 := by
  decide

/-- dP2 (n = 2): cap 2 does NOT cover rank 3. -/
theorem fi_cap_dP2_fails : ¬ ((2 + 3) / 2 ≥ 2 + 1) := by
  decide

/-- dP3 (n = 3): cap 3 does NOT cover rank 4. -/
theorem fi_cap_dP3_fails : ¬ ((3 + 3) / 2 ≥ 3 + 1) := by
  decide

#print axioms fi_cap_covers_rank_iff
#print axioms fi_cap_P2
#print axioms fi_cap_dP1
#print axioms fi_cap_dP2_fails
#print axioms fi_cap_dP3_fails
