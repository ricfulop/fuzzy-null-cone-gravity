import Init

/-!
Audit X19E: exact checks behind the audit verdicts.

Pure `Init`, Lean 4.36.0. Floating-point inputs are rounded outward (gains down, damping
up) before they enter a rational statement. Nothing here claims a property of the
continuum theory; each theorem is the exact arithmetic or logic step quoted in report.md.
-/

/-! ## Frozen decision rule (prereg_19e.json at 2baf373, key "decision") -/

/-- The three frozen outcomes. -/
inductive Verdict where
  | reopen
  | retire
  | stayOpen
  deriving DecidableEq, Repr

/-- Evidence flags in the order the frozen rule names them. `normalizationFixed` and
`limitFixed` together are the frozen phrase "physical normalization and its limit fixed".
`noLimitPhysical` is a no-limit proof for the physically specified trajectory with the
declared counterterm; a fixed-g bare-lift instability is not one. -/
structure Evidence where
  derivedMatching : Bool
  physicalGenerator : Bool
  physicalLimit : Bool
  certifiedPassiveBand : Bool
  normalizationFixed : Bool
  limitFixed : Bool
  certifiedSmallReZ : Bool
  guardedWitness : Bool
  noLimitPhysical : Bool
  deriving DecidableEq, Repr

def verdict (e : Evidence) : Verdict :=
  if e.derivedMatching && e.physicalGenerator && e.physicalLimit && e.certifiedPassiveBand then
    .reopen
  else if e.normalizationFixed && e.limitFixed &&
      ((e.certifiedSmallReZ && e.guardedWitness) || e.noLimitPhysical) then
    .retire
  else
    .stayOpen

/-- What 19E established: the diagnostic Re Z bound and guarded witness hold under the
frozen Lambda = 1, Z0 = 0 normalization, but nothing physical is derived or fixed. -/
def evidence19E : Evidence :=
  { derivedMatching := false, physicalGenerator := false, physicalLimit := false,
    certifiedPassiveBand := false, normalizationFixed := false, limitFixed := false,
    certifiedSmallReZ := true, guardedWitness := true, noLimitPhysical := false }

/-- Probe 1: the literal outcome of the frozen rule on 19E's evidence is OPEN. -/
theorem x19e_literal_open : verdict evidence19E = .stayOpen := by decide

/-- Without a fixed physical normalization no evidence pattern can reach RETIRE. -/
theorem no_retire_without_normalization :
    ∀ a b c d f g h i : Bool,
      verdict ⟨a, b, c, d, false, f, g, h, i⟩ ≠ .retire := by decide

/-- Probe 5: a Wave 20 matching that fixes the normalization but not the regulator-removal
limit leaves the verdict OPEN; adding the limit (with Re Z still tiny) gives RETIRE. -/
theorem wave20_matching_alone_open :
    verdict { evidence19E with derivedMatching := true, normalizationFixed := true }
      = .stayOpen := by decide

theorem wave20_matching_and_limit_retire :
    verdict { evidence19E with derivedMatching := true, normalizationFixed := true,
                               limitFixed := true } = .retire := by decide

/-! ## Gain screen (probe 3) -/

/-- Smallest guarded witness, (2,1) at the GW250114 5% spin, own MST gain 1.000001998213
rounded down to 1.000001998, frozen guard floor 5e-10, all-line damping bound 4.7293e-73
rounded up to 5e-73. The exact wall floor (1-D)/(1+D) keeps the loop above 1 + 1e-8. -/
theorem guarded_margin :
    (1 + 1 / (10 : Rat) ^ 8) <
      ((1000001998 : Rat) / 10 ^ 9 - 5 / 10 ^ 10) *
        ((1 - 5 / (10 : Rat) ^ 73) / (1 + 5 / 10 ^ 73)) := by decide +kernel

/-- General wall floor used in the screen: for 0 <= D, (1 - 2D)(1 + D) <= 1 - D. -/
theorem wall_floor (D : Rat) (h : 0 ≤ D) : (1 - 2 * D) * (1 + D) ≤ 1 - D := by
  have hsq := Rat.mul_nonneg h h
  grind

/-- Distance from passing on the r_+ slot: the needed Ohmic damping at the weakest witness,
D_need = (G-1)/(G+1) >= 9.98e-7, exceeds 10^66 times the largest all-line bound. -/
theorem orders_short_r_plus :
    (5 : Rat) / 10 ^ 73 * 10 ^ 66 < 998 / 10 ^ 9 := by decide +kernel

/-- The needed damping at the weakest witness is at least 9.98e-7 (G >= 1.000001998):
D_need = (G-1)/(G+1) >= 9.98e-7 is stated multiplied out by G + 1 > 0. (The value
9.99e-7 is false here: D_need = 9.98999e-7, which this check caught.) -/
theorem d_need_lower :
    (998 : Rat) / 10 ^ 9 * ((1000001998 : Rat) / 10 ^ 9 + 1) ≤ (1000001998 : Rat) / 10 ^ 9 - 1 := by
  decide +kernel

/-! ## Static subtraction (probe 4) -/

/-- Multiplication by i on a complex number stored as (re, im). -/
def iTimes (z : Rat × Rat) : Rat × Rat := (-z.2, z.1)

/-- Subtracting the real static value chi(0) shifts Z = i (chi(z) - chi(0))/z by
-i chi(0)/nu, which has zero real part at every real nu: the counterterm cannot change
Re Z on the band, so the gain screen is counterterm independent. -/
theorem static_counterterm_reactive (chi0 nu : Rat) :
    (iTimes (-(chi0 / nu), 0)).1 = 0 := by
  simp [iTimes]

/-! ## GW250114 remnant spin gate (probe 6) -/

/-- All 13,969 XPHM-SpinTaylor samples lie in [0.64666657, 0.70935962], inside the
X19F gate [0.64, 0.74]; so do the 5/50/95% quantiles 0.66639757, 0.67873924, 0.68966428. -/
theorem spin_gate :
    (64 : Rat) / 100 ≤ 64666657 / 10 ^ 8 ∧ (70935962 : Rat) / 10 ^ 8 ≤ 74 / 100 ∧
    (64 : Rat) / 100 ≤ 66639757 / 10 ^ 8 ∧ (68966428 : Rat) / 10 ^ 8 ≤ 74 / 100 ∧
    (64 : Rat) / 100 ≤ 67873924 / 10 ^ 8 ∧ (67873924 : Rat) / 10 ^ 8 ≤ 74 / 100 := by
  decide +kernel

#print axioms x19e_literal_open
#print axioms no_retire_without_normalization
#print axioms wave20_matching_alone_open
#print axioms wave20_matching_and_limit_retire
#print axioms guarded_margin
#print axioms wall_floor
#print axioms orders_short_r_plus
#print axioms d_need_lower
#print axioms static_counterterm_reactive
#print axioms spin_gate
