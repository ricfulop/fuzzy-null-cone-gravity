/-
  Wave 13 cross-family audit of Wave 12 Pillar 1 Lean theorems (pure Lean 4.36.0 core, no Mathlib).
  Integer witnesses (scale = 10^4 for reflectivities, 10^5 for radii in Planck units) taken from
  module1d_results.json and module1a_results.json.
-/
namespace W13P1Audit

-- (A) Wave 12 Theorem 2 (boltzmann_reflectivity_unitarity_no_ergo_blowup) assumes r_bh <= scale.
-- Wave 12's own Kerr data have max |R_BH| = 1.2471 at chi = 0.99, i.e. r_bh = 12471 > 10000:
theorem thm2_premise_fails_in_superradiant_band : ¬ ((12471 : Int) ≤ 10000) := by decide

-- Without that premise the conclusion r_bh * r_wall < scale^2 is false for a near-unit wall:
theorem thm2_conclusion_fails_without_premise : ¬ ((12471 : Int) * 9999 < 10000 * 10000) := by decide

-- The physics question (is |R_BH| * R_B < 1 when |R_BH| > 1?) is therefore not addressed by Theorem 2;
-- Theorem 7 obtains r_b < scale only from the assumed hypothesis hstab : g_bh * r_b < scale * scale.
theorem thm7_is_hypothesis_passthrough (g r s : Int) (hstab : g * r < s * s) : g * r < s * s := hstab

-- (B) Wave 12 Theorem 1 premise hKmax : K_max * r_min^6 = 48 G^2 M^2 (classical Kretschmann at the bounce).
-- Solved AOS bounce at M = 10 M_Pl: K_max = 34583 l_P^-4, r_min = 0.63174 l_P (scale r by 10^5):
theorem thm1_premise_false_AOS_M10 : (34583 : Int) * 63174 ^ 6 < 48 * 100 * 10 ^ 30 := by decide
-- Solved mu-bar bounce at M = 10 M_Pl: K_max = 230 l_P^-4, r_min = 0.93976 l_P (ratio ~ 0.033):
theorem thm1_premise_false_mubar_M10 : (230 : Int) * 93976 ^ 6 < 48 * 100 * 10 ^ 30 := by decide

end W13P1Audit

#print axioms W13P1Audit.thm2_premise_fails_in_superradiant_band
#print axioms W13P1Audit.thm2_conclusion_fails_without_premise
#print axioms W13P1Audit.thm1_premise_false_AOS_M10
#print axioms W13P1Audit.thm1_premise_false_mubar_M10
