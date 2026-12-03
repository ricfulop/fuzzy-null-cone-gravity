import Init

/-!
Track 15A independent restatements of the Gate 5a one-dimensional Stokes argument.

These are statements about rationals only. The value of pi enters as the
hypothesis `3 ≤ pi`; the root equation `2(1 - i s)u² + u - 2 = 0` enters only
through the modulus inequality `2|u|² ≤ 2 + |u|`, written for `x = |u|`.
Nothing here checks quadrature, Monte Carlo, or the full IKKT integral.
-/

namespace Track15A

/-- From `2 x² ≤ 2 + x` with `x ≥ 0` it follows that `x < 13/10` (the audited `|u| < 1.3`). -/
theorem root_modulus_bound (x : Rat) (hx : 0 ≤ x) (h : 2 * x * x ≤ 2 + x) : x < 13 / 10 := by
  rcases (@Rat.le_total (13 / 10) x) with hge | hlt
  · have h1 : 0 ≤ x - 13 / 10 := by grind
    have h2 : 0 ≤ 2 * x + 8 / 5 := by grind
    have hp : 0 ≤ (x - 13 / 10) * (2 * x + 8 / 5) := Rat.mul_nonneg h1 h2
    have hid : 2 * x * x - x - 2 = (x - 13 / 10) * (2 * x + 8 / 5) + 2 / 25 := by grind
    grind
  · by_cases heq : x = 13 / 10
    · subst heq
      grind
    · grind

/-- The imaginary-action change bound `2 · 30 · (13/10)²` stays below `60 π` whenever `π ≥ 3`. -/
theorem stokes_gap_margin (pi : Rat) (hpi : 3 ≤ pi) :
    2 * 30 * ((13 / 10) * (13 / 10)) < 60 * pi := by
  grind

/-- Orbit dimension and radial exponents used for the SU(4) spin-3/2 saddle:
    dim SU(4) + dim SO(9) - dim SO(6) - dim SO(3) = 33, P = 8·15 = 120,
    mass coefficient (N/2)·3·Tr(J²) = 2·3·5 = 30 and quartic coefficient 6·5 = 30. -/
theorem su4_counts :
    15 + 36 - 15 - 3 = (33 : Nat) ∧ 8 * (4 ^ 2 - 1) = (120 : Nat) ∧
    2 * 3 * 5 = (30 : Nat) ∧ 6 * 5 = (30 : Nat) := by
  decide

/-- Tail exponents of the algebraic drift lower bound, `D + P = 18 (N² - 1)`, for N = 2, 3. -/
theorem drift_tail_exponents :
    10 * (2 ^ 2 - 1) + 8 * (2 ^ 2 - 1) = (54 : Nat) ∧ 10 * (3 ^ 2 - 1) + 8 * (3 ^ 2 - 1) = (144 : Nat) := by
  decide

end Track15A

#print axioms Track15A.root_modulus_bound
#print axioms Track15A.stokes_gap_margin
#print axioms Track15A.su4_counts
#print axioms Track15A.drift_tail_exponents
