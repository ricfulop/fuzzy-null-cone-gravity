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

/-- MMNS manwe D3 tadpole budget L = (2 + 150 + 8)/2 = 80 and exact cohort sum 300 + 312 + 37 = 649. -/
theorem mmns_cohort_and_manwe_budget :
    (2 + 150 + 8) / 2 = 80 ∧ 300 + 312 + 37 = 649 := by
  decide

/-- Diagonal separable quadratic q(x,y) = w1*x^2 + w2*y^2 vanishes identically on every
    axis-aligned parallelogram, whereas the cross term (x + k*y)^2 breaks it whenever
    x1 != x2, y1 != y2, and k != 0. -/
theorem diag_quadratic_vanishes_on_axis_box (w1 w2 x1 x2 y1 y2 : Int) :
    (w1 * (x1 * x1) + w2 * (y1 * y1)) + (w1 * (x2 * x2) + w2 * (y2 * y2))
      - (w1 * (x1 * x1) + w2 * (y2 * y2)) - (w1 * (x2 * x2) + w2 * (y1 * y1)) = 0 := by
  omega

private theorem sq_sum_id (a b : Int) :
    (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
  simp only [Int.add_mul, Int.mul_add]
  have hc : b * a = a * b := Int.mul_comm b a
  omega

theorem cross_term_breaks_axis_box (k x1 x2 y1 y2 : Int)
    (hk : k ≠ 0) (hx : x1 ≠ x2) (hy : y1 ≠ y2) :
    ((x1 + k * y1) * (x1 + k * y1) + (x2 + k * y2) * (x2 + k * y2))
      - ((x1 + k * y2) * (x1 + k * y2) + (x2 + k * y1) * (x2 + k * y1)) ≠ 0 := by
  rw [sq_sum_id x1 (k * y1), sq_sum_id x2 (k * y2), sq_sum_id x1 (k * y2), sq_sum_id x2 (k * y1)]
  have h1 : x1 * (k * y1) = k * (x1 * y1) := by rw [Int.mul_left_comm]
  have h2 : x2 * (k * y2) = k * (x2 * y2) := by rw [Int.mul_left_comm]
  have h3 : x1 * (k * y2) = k * (x1 * y2) := by rw [Int.mul_left_comm]
  have h4 : x2 * (k * y1) = k * (x2 * y1) := by rw [Int.mul_left_comm]
  rw [h1, h2, h3, h4]
  have hexp :
      (x1 * x1 + 2 * (k * (x1 * y1)) + k * y1 * (k * y1) +
          (x2 * x2 + 2 * (k * (x2 * y2)) + k * y2 * (k * y2))) -
        (x1 * x1 + 2 * (k * (x1 * y2)) + k * y2 * (k * y2) +
          (x2 * x2 + 2 * (k * (x2 * y1)) + k * y1 * (k * y1))) =
      2 * k * ((x1 - x2) * (y1 - y2)) := by
    simp only [Int.sub_mul, Int.mul_sub, Int.mul_assoc]
    omega
  rw [hexp]
  have hxy : (x1 - x2) * (y1 - y2) ≠ 0 := Int.mul_ne_zero (by omega) (by omega)
  have h2k : 2 * k ≠ 0 := by omega
  exact Int.mul_ne_zero h2k hxy

/-- Exact P2 barycentric s-drop domination: if nk_s >= min_ns >= 1, delta_s >= 0,
    2 * delta_s <= T * min_ns, T >= 1, and h_tri_q >= neg_nk_q >= 1, then the lifted
    height T * h_tri_q * nk_s strictly exceeds the edge-plane projection delta_s * neg_nk_q. -/
theorem p2_barycentric_s_drop_domination
    (T min_ns nk_s delta_s h_tri_q neg_nk_q : Int)
    (hT : T ≥ 1) (hmin : min_ns ≥ 1) (hnks : nk_s ≥ min_ns)
    (hds0 : delta_s ≥ 0) (hds : 2 * delta_s ≤ T * min_ns)
    (hnkq : neg_nk_q ≥ 1) (hhtri : h_tri_q ≥ neg_nk_q) :
    T * h_tri_q * nk_s > delta_s * neg_nk_q := by
  have h1 : T * min_ns ≤ T * nk_s := Int.mul_le_mul_of_nonneg_left hnks (by omega)
  have h2 : 2 * delta_s ≤ T * nk_s := Int.le_trans hds h1
  have h3 : 2 * delta_s * neg_nk_q ≤ (T * nk_s) * neg_nk_q :=
    Int.mul_le_mul_of_nonneg_right h2 (by omega)
  have h4 : (T * nk_s) * neg_nk_q ≤ (T * nk_s) * h_tri_q :=
    Int.mul_le_mul_of_nonneg_left hhtri (Int.mul_nonneg (by omega) (by omega))
  have hpos_tn : T * nk_s > 0 := Int.mul_pos (by omega) (by omega)
  have hpos : T * nk_s * neg_nk_q > 0 := Int.mul_pos hpos_tn (by omega)
  have hmul_assoc : T * h_tri_q * nk_s = (T * nk_s) * h_tri_q := by
    rw [Int.mul_comm T h_tri_q, Int.mul_assoc h_tri_q T nk_s, Int.mul_comm h_tri_q (T * nk_s)]
  have hds_neg : delta_s * neg_nk_q ≥ 0 := Int.mul_nonneg hds0 (by omega)
  have h2_assoc : 2 * (delta_s * neg_nk_q) ≤ (T * nk_s) * h_tri_q := by
    have hrew : 2 * (delta_s * neg_nk_q) = 2 * delta_s * neg_nk_q := (Int.mul_assoc 2 delta_s neg_nk_q).symm
    omega
  rw [hmul_assoc]
  omega

/-- P2 star O7 coupling obstruction: since D_s^3 = 9 and D_v . D_w . S = 1 for triangle
    edges v, w in {a, b, c}, if at least one of {s, a, b, c} is an O7 divisor, the
    weighted pairing count o_s * 9 + (o_a + o_b + o_c) * 1 is strictly positive. -/
theorem p2_star_o7_coupling_obstruction (os oa ob oc : Nat)
    (h_hit : os + oa + ob + oc ≥ 1) :
    os * 9 + oa + ob + oc ≥ 1 := by
  omega

/-- Freed-Witten Z/2 non-spin obstruction: because D_s^2 . D_a = -3 on P2,
    zero B-field (2*b_dot = 0) gives odd parity (-3 mod 2 = 1 != 0), forcing nontrivial B. -/
theorem fw_zero_bfield_obstructed (b_dot : Int) (h_zero : b_dot = 0) :
    (2 * b_dot + (-3 : Int)) % 2 ≠ 0 := by
  subst h_zero
  decide

end Wave25B4

#print axioms Wave25B4.p2_noether_identity
#print axioms Wave25B4.strict_condenser_deficit_positive
#print axioms Wave25B4.convex_sq_jensen
#print axioms Wave25B4.p2_non_spin_odd
#print axioms Wave25B4.mmns_orome_literal_budget
#print axioms Wave25B4.mmns_cohort_and_manwe_budget
#print axioms Wave25B4.diag_quadratic_vanishes_on_axis_box
#print axioms Wave25B4.cross_term_breaks_axis_box
#print axioms Wave25B4.p2_barycentric_s_drop_domination
#print axioms Wave25B4.p2_star_o7_coupling_obstruction
#print axioms Wave25B4.fw_zero_bfield_obstructed
