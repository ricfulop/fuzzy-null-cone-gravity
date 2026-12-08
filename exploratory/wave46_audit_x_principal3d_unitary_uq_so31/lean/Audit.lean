import Init

set_option warningAsError true

namespace PrincipalAudit

def rev (n : Nat) : Int := if n % 4 < 2 then 1 else -1
def loopSign (cups : Nat) : Int := if cups % 2 = 0 then 1 else -1

theorem reversal_period (n : Nat) : rev (n + 4) = rev n := by
  simp only [rev, Nat.add_mod, Nat.mod_self, Nat.add_zero, Nat.mod_mod]

theorem reversal_shift_two (n : Nat) : rev (n + 2) = -rev n := by
  unfold rev
  split <;> split <;> first | rfl | omega

theorem reversal_square (n : Nat) : rev n * rev n = 1 := by
  unfold rev
  split <;> decide

theorem outgoing_equals_loop (t c : Nat) :
    rev (t + 2*c) * rev t = loopSign c := by
  unfold rev loopSign
  split <;> split <;> split <;> first | decide | omega

theorem three_out_gfff : rev 3 * rev 3 = 1 := by decide
theorem three_out_ggf : rev 1 * rev 3 = -1 := by decide
theorem three_inherited_sign_reversal : rev 3 = -1 := by decide
theorem two_out_gff : rev 2 * rev 2 = 1 := by decide

theorem projected_gram_entry (nl nr g : Int) :
    (nl * g) * nr = nl * (g * nr) := by
  exact Int.mul_assoc nl g nr

theorem affine_charged_numerator (d : Int) :
    (d*d - d - 1) * (d*d + d - 1) = d*d*d*d - 3*(d*d) + 1 := by
  simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.neg_mul, Int.mul_neg,
    Int.one_mul, Int.mul_one]
  rw [Int.mul_comm d (d*d), ← Int.mul_assoc (d*d) d d]
  omega

theorem classical_charged_norm : (2^4-3*(2^2)+1 : Int) = 5 ∧ (2^2-1 : Int) = 3 := by decide

theorem triple_coproduct (e₁ e₂ e₃ q₂ q₃ qi₁ qi₂ : Int) :
    (e₁*q₂ + qi₁*e₂)*q₃ + (qi₁*qi₂)*e₃ =
      e₁*(q₂*q₃) + qi₁*(e₂*q₃ + qi₂*e₃) := by
  simp [Int.add_mul, Int.mul_add, Int.mul_assoc, Int.add_assoc]

theorem triple_cartan (a b c : Int) : (a+b)+c = a+(b+c) := by omega

theorem factor_exchange_star (i j k l : Int) :
    (i*j + k*l) - (j*i + l*k) = 0 := by
  simp [Int.mul_comm i j, Int.mul_comm k l]

theorem highest_weight_commutator (ea eadagger : Int) (annihilates : ea = 0) :
    eadagger*eadagger - ea*ea = eadagger*eadagger := by
  simp [annihilates]

theorem positive_witness (entry : Int) (nonzero : entry ≠ 0) :
    entry*entry > 0 := by
  rcases Int.lt_or_gt_of_ne nonzero with neg | pos
  · exact Int.mul_pos_of_neg_of_neg neg neg
  · exact Int.mul_pos pos pos

theorem chirality_gap (rho : Int) : rho*1 - rho*(-1) = 2*rho := by
  simp
  omega

theorem zero_rho_gap (m : Int) : 0*m - 0*(-m) = 0 := by simp

theorem primitive_swap (a b : Int) : a+b = b+a := by omega

end PrincipalAudit
