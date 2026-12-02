import Init

namespace Wave14

/-- The weight of the radial variable before the substitution u = r². -/
theorem ikkt_radial_orders :
    10 * (2^2 - 1) + 8 * (2^2 - 1) = (54 : Nat) ∧
    10 * (3^2 - 1) + 8 * (3^2 - 1) = (144 : Nat) ∧
    8 * (4^2 - 1) = (120 : Nat) := by decide

/-- Polynomial identity for the phaseful SU(4) radial saddle after setting u = r². -/
theorem saddle_radial_equivalence (c u : Int) :
    (4 * (30 * c * u * u) + 2 * (30 * u) = 120) ↔
    (2 * c * u * u + u = 2) := by
  have h : 4 * (30 * c * u * u) + 2 * (30 * u) =
      60 * (2 * c * u * u + u) := by grind
  rw [h]
  omega

/-- A causal one-pole response with amplitude at most one is contractive.
    This is the squared modulus inequality after clearing the denominator. -/
theorem passive_pole (gn gd gamma detuning : Int) (hg : 0 ≤ gn)
    (hgain : gn ≤ gd) :
    (gn * gamma) * (gn * gamma) ≤
      (gd * gd) * (gamma * gamma + detuning * detuning) := by
  have hs : 0 ≤ gd + gn := by omega
  have hd : 0 ≤ gd - gn := by omega
  have hg2 : 0 ≤ gamma * gamma := by
    rcases Int.le_total 0 gamma with hp | hn
    · exact Int.mul_nonneg hp hp
    · have hn' : 0 ≤ -gamma := by omega
      have he : (-gamma) * (-gamma) = gamma * gamma := by grind
      rw [← he]
      exact Int.mul_nonneg hn' hn'
  have hp := Int.mul_nonneg (Int.mul_nonneg hs hd) hg2
  have ht : 0 ≤ (gd * detuning) * (gd * detuning) := by
    rcases Int.le_total 0 (gd * detuning) with hp | hn
    · exact Int.mul_nonneg hp hp
    · have hn' : 0 ≤ -(gd * detuning) := by omega
      have he : (-(gd * detuning)) * (-(gd * detuning)) =
          (gd * detuning) * (gd * detuning) := by grind
      rw [← he]
      exact Int.mul_nonneg hn' hn'
  have h : (gd * gd) * (gamma * gamma + detuning * detuning) -
      (gn * gamma) * (gn * gamma) =
      (gd + gn) * (gd - gn) * (gamma * gamma) + (gd * detuning) * (gd * detuning) := by grind
  omega

/-- Exact numerator factorization for the monotonicity of a⁴/(a+t). -/
theorem thawing_numerator_factor (a b t : Int) :
    b^4 * (a+t) - a^4 * (b+t) =
      (b-a) * (a*b*(b*b+a*b+a*a) + t*(b^3+b*b*a+b*a*a+a^3)) := by
  grind

end Wave14

#print axioms Wave14.ikkt_radial_orders
#print axioms Wave14.saddle_radial_equivalence
#print axioms Wave14.passive_pole
#print axioms Wave14.thawing_numerator_factor
