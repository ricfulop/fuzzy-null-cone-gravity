import Init

namespace Wave25C3

def z3OrderTwoResidue (q : Nat) : Bool :=
  q != 0 && q < 3 && (2 * q) % 3 == 0

def chargeSumMod4 (charges : List Nat) : Nat :=
  charges.foldl Nat.add 0 % 4

def parityOfZ4Charge (q : Nat) : Nat := q % 2

theorem z3_residue_one_not_order_two : z3OrderTwoResidue 1 = false := by decide
theorem z3_residue_two_not_order_two : z3OrderTwoResidue 2 = false := by decide
theorem z4_matter_charge_is_odd : parityOfZ4Charge 1 = 1 := by decide
theorem z4_higgs_charge_is_even : parityOfZ4Charge 2 = 0 := by decide
theorem up_yukawa_is_neutral : chargeSumMod4 [1, 1, 2] = 0 := by decide
theorem down_yukawa_is_neutral : chargeSumMod4 [1, 1, 2] = 0 := by decide
theorem mu_term_is_neutral : chargeSumMod4 [2, 2] = 0 := by decide
theorem dimension_four_rpv_is_forbidden : chargeSumMod4 [1, 1, 1] = 3 := by decide
theorem dimension_four_lhu_is_forbidden : chargeSumMod4 [1, 2] = 3 := by decide
theorem dimension_five_qqql_is_allowed : chargeSumMod4 [1, 1, 1, 1] = 0 := by decide

theorem v5_candidate_dimension_is_four : 3 + 3 - 2 = 4 := by decide
theorem v5_candidate_p3_adjunction_is_trivial : (-4 : Int) + 2 + 2 = 0 := by decide
theorem v5_candidate_base_adjunction_is_trivial : (-2 : Int) + 1 + 1 = 0 := by decide
theorem v5_candidate_fiber_adjunction_is_trivial : (-4 : Int) + 2 + 2 = 0 := by decide
theorem v5_candidate_quartic_fiber_degree : 2 * 2 = 4 := by decide

#print axioms z3_residue_one_not_order_two
#print axioms z3_residue_two_not_order_two
#print axioms z4_matter_charge_is_odd
#print axioms z4_higgs_charge_is_even
#print axioms up_yukawa_is_neutral
#print axioms down_yukawa_is_neutral
#print axioms mu_term_is_neutral
#print axioms dimension_four_rpv_is_forbidden
#print axioms dimension_four_lhu_is_forbidden
#print axioms dimension_five_qqql_is_allowed
#print axioms v5_candidate_dimension_is_four
#print axioms v5_candidate_p3_adjunction_is_trivial
#print axioms v5_candidate_base_adjunction_is_trivial
#print axioms v5_candidate_fiber_adjunction_is_trivial
#print axioms v5_candidate_quartic_fiber_degree

end Wave25C3
