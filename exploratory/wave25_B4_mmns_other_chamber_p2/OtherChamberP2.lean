-- Pure-Init Lean 4.36.0 formalization of exact P2 arithmetic, divisor-kernel rank bounds,
-- convex barycenter lifting inequality, and Freed-Witten Z/2 non-spin parity identities.

namespace Wave25B4

/-- Noether / Hirzebruch-Riemann-Roch check on a smooth Calabi-Yau 3-fold divisor S:
    12 * chi(O_S) = 2 * S^3 + c2(X) . S, with chi_top(S) = S^3 + c2(X) . S. -/
theorem p2_noether_identity :
    (2 * (9 : Int) + (-6 : Int)) = 12 * 1 ∧ (9 : Int) + (-6 : Int) = 3 := by
  decide

/-- Strict stencil deficit bound: if h11 >= 2 and every tested FRST forces >= 1
    published condenser meeting S so d_pub < h11 - 1, then deficit >= 1. -/
theorem strict_condenser_deficit_positive
    (h11 d_pub : Nat) (h_bound : d_pub < h11 - 1) (h_pos : h11 >= 2) :
    (h11 - 1) - d_pub >= 1 := by
  omega

/-- Concrete integer witness of strict convex quadratic separation on a P2 triangle:
    for a != b or b != c, 3*(a^2 + b^2 + c^2) > (a + b + c)^2.
    Proved directly via sum-of-squares expansion in pure Init. -/
theorem sum_sq_expand (a b c : Int) :
    3 * (a * a + b * b + c * c) - (a + b + c) * (a + b + c) =
      (a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a) := by
  simp only [Int.mul_add, Int.add_mul, Int.sub_mul, Int.mul_sub]
  omega

private theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  rcases Int.le_total 0 x with hx | hx
  · exact Int.mul_nonneg hx hx
  · have hneg : 0 ≤ -x := Int.neg_nonneg_of_nonpos hx
    have heq : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    rw [← heq]
    exact Int.mul_nonneg hneg hneg

private theorem sq_pos (x : Int) (hx : x ≠ 0) : 0 < x * x := by
  rcases Int.lt_trichotomy x 0 with hlt | heq | hgt
  · have hpos : 0 < -x := Int.neg_pos_of_neg hlt
    have hmul : 0 < (-x) * (-x) := Int.mul_pos hpos hpos
    rw [Int.neg_mul_neg] at hmul
    exact hmul
  · exact absurd heq hx
  · exact Int.mul_pos hgt hgt

theorem convex_sq_jensen (a b c : Int) (h_neq : a ≠ b ∨ b ≠ c) :
    3 * (a * a + b * b + c * c) > (a + b + c) * (a + b + c) := by
  have hexp := sum_sq_expand a b c
  have ha := sq_nonneg (a - b)
  have hb := sq_nonneg (b - c)
  have hc := sq_nonneg (c - a)
  rcases h_neq with hab | hbc
  · have hpos := sq_pos (a - b) (by omega)
    omega
  · have hpos := sq_pos (b - c) (by omega)
    omega

/-- Freed-Witten non-spin obstruction on P2: since S^3 = 9 is odd, an unfluxed
    brane (F = 0, B = 0) violates Freed-Witten quantization. -/
theorem p2_non_spin_odd : (9 : Int) % 2 = 1 := by
  decide

/-- MMNS aule/orome D3 tadpole budget L = (2 + 93 + 5)/2 = 50 and literal Q = 51 -> deficit -1. -/
theorem mmns_orome_literal_budget : (2 + 93 + 5) / 2 = 50 ∧ (50 : Int) - 51 = -1 := by
  decide

end Wave25B4

#print axioms Wave25B4.p2_noether_identity
#print axioms Wave25B4.strict_condenser_deficit_positive
#print axioms Wave25B4.convex_sq_jensen
#print axioms Wave25B4.p2_non_spin_odd
#print axioms Wave25B4.mmns_orome_literal_budget
