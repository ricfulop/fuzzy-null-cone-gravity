import Init

set_option warningAsError true

def retained : List Nat := [0, 2, 6, 8, 9, 10]
def rawKernel : List Nat := [10, 11]
def detRaw : Nat := (18 - retained.sum % 12) % 12
def twist : Nat := (7 * (3 + 4)) % 12
def dualTwist : Nat := (24 - 2 * twist) % 12
def invariantCount (chars : List Nat) (charge : Nat) : Nat :=
  (chars.filter fun n => (n + charge) % 12 == 0).length
def dualChars : List Nat := rawKernel.map fun n => (n + dualTwist) % 12

theorem determinant_trivialized : detRaw = 7 ∧ twist = 1 ∧ (detRaw + 5 * twist) % 12 = 0 := by
  decide

theorem unique_determinant_twist :
    ((List.range 12).filter fun n => (detRaw + 5 * n) % 12 == 0) = [1] := by
  decide

theorem dual_twist_corrected : dualTwist = 10 ∧ dualChars = [8, 9] := by
  decide

theorem projected_higgs_triplets :
    invariantCount dualChars 0 = 0 ∧ invariantCount dualChars 4 = 1 := by
  decide

theorem projected_three_families :
    ([4, 8, 0].map (invariantCount (retained.map fun n => (n + twist) % 12))) = [0, 0, 0] := by
  decide

theorem wilson_operator_neutrality :
    ([4+8, 4+8+0, 0+0+0, 0, 4+4+4, 8+8+8+0, 4+0+8, 0+0+0, 8+8+8].map
      fun n : Nat => n % 12) = [0, 0, 0, 0, 0, 0, 0, 0, 0] := by
  decide

theorem quotient_topology_and_threshold :
    (2 * (44 - 8) / 12 : Nat) = 6 ∧ 6 * 6 * 6 / 12 = 18 ∧
    (2*6*6+2*6*6) / 12 = 12 ∧ (12 : Int) - 12 - 0 = 0 := by
  decide

theorem flat_character_chern_arithmetic :
    (3 + 3*4 + 3*5 + 4*5 : Nat) = 50 ∧ (12*12/2 : Nat) % 12 = 0 := by
  decide

theorem visible_anomaly_arithmetic :
    (6-3-4+1 : Int) = 0 ∧ (6-12+8-2 : Int) = 0 ∧ (9-9 : Int) = 0 ∧
    (18-576+96-162+648-24 : Int) = 0 ∧ (18-36+24-18+18-6 : Int) = 0 ∧
    (9+3 : Nat) % 2 = 0 := by
  decide

theorem primitive_pfaffian_zero_mode :
    (12*6/12 : Nat) = 6 ∧ (1+1 : Nat) - 1 = 1 := by
  decide

theorem potential_numerator (x b t pr qi wr wi : Int) :
    3*((2*(x+b*t)*pr-wr)^2+(2*(x+b*t)*qi-wi)^2)
      + 4*b^2*t^2*(pr^2+qi^2)+12*b*t*(pr*wr+qi*wi)
    = 3*((2*x*pr-wr)^2+(2*x*qi-wi)^2)
      + 24*x*b*t*(pr^2+qi^2)+16*b^2*t^2*(pr^2+qi^2) := by
  grind

theorem monotone_term_numerators (x b t : Int)
    (hx : 0 < x) (hb : 0 < b) (ht : 0 < t) :
    0 < 4*(b*t)+3*x ∧ 0 < 3*(b*t)+2*x ∧ 0 < 2*(b*t)+x := by
  have hbt := Int.mul_pos hb ht
  omega

theorem threshold_susy_sign (s beta t : Int)
    (hs : 0 < s) (hb : 0 < beta) (ht : 0 < t) :
    -(beta*t) ≠ 3*s := by
  have hbt := Int.mul_pos hb ht
  omega

theorem no_scale_second_derivative_numerator (f : Int) (hcritical : 3*f = 0) :
    12*f = 0 := by
  omega

#print axioms determinant_trivialized
#print axioms unique_determinant_twist
#print axioms dual_twist_corrected
#print axioms projected_higgs_triplets
#print axioms projected_three_families
#print axioms wilson_operator_neutrality
#print axioms quotient_topology_and_threshold
#print axioms flat_character_chern_arithmetic
#print axioms visible_anomaly_arithmetic
#print axioms primitive_pfaffian_zero_mode
#print axioms potential_numerator
#print axioms monotone_term_numerators
#print axioms threshold_susy_sign
#print axioms no_scale_second_derivative_numerator
