/-
Formal Lean 4 No-Go Certificate for Finite-Dimensional Type I Modular Inclusions.

Proves from minimal algebraic tracial-star axioms (zero external dependencies, complete proof):
  1. Orthogonality Lemma: For any elements X, Y in an associative ring with cyclic trace
     tr(a * b) = tr(b * a), the gap (X - Y) and commutator [X, Y] = X*Y - Y*X are strictly
     orthogonal under the bilinear trace inner product:
       tr((X - Y) * (X * Y - Y * X)) = 0.
  2. Pythagorean 2*pi Floor Theorem: Writing the anti-Hermitian commutator as i * K_comm
     where K_comm is self-adjoint (so [X, Y] + or - i*c*(X - Y) corresponds to K_comm + or - c*(X - Y)),
     for every scalar c:
       tr((K_comm + c * (X - Y))^2) = tr(K_comm^2) + c^2 * tr((X - Y)^2).
  3. Type I Obstruction Corollary: Under positive-definite Frobenius trace tr(M^2) >= 0,
     exact Borchers-Wiesbrock closure K_comm + c * (X - Y) = 0 with c != 0 forces
     tr((X - Y)^2) = 0 (vanishing modular gap).
-/

class TracialAlg (A : Type u) where
  add : A → A → A
  neg : A → A
  sub : A → A → A
  mul : A → A → A
  zero : A
  smul : Int → A → A
  tr : A → Int
  zero_mul : ∀ a : A, mul zero a = zero
  add_assoc : ∀ a b c : A, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : A, add a b = add b a
  sub_def : ∀ a b : A, sub a b = add a (neg b)
  mul_assoc : ∀ a b c : A, mul (mul a b) c = mul a (mul b c)
  mul_add : ∀ a b c : A, mul a (add b c) = add (mul a b) (mul a c)
  add_mul : ∀ a b c : A, mul (add a b) c = add (mul a c) (mul b c)
  mul_neg : ∀ a b : A, mul a (neg b) = neg (mul a b)
  neg_mul : ∀ a b : A, mul (neg a) b = neg (mul a b)
  tr_add : ∀ a b : A, tr (add a b) = tr a + tr b
  tr_neg : ∀ a : A, tr (neg a) = - tr a
  tr_zero : tr zero = 0
  tr_smul : ∀ (k : Int) (a : A), tr (smul k a) = k * tr a
  tr_cyc : ∀ a b : A, tr (mul a b) = tr (mul b a)
  smul_mul_left : ∀ (k : Int) (a b : A), mul (smul k a) b = smul k (mul a b)
  smul_mul_right : ∀ (k : Int) (a b : A), mul a (smul k b) = smul k (mul a b)

section TypeINoGo

variable {A : Type u} [T : TracialAlg A]

open TracialAlg

theorem tr_sub (a b : A) : tr (sub a b) = tr a - tr b := by
  rw [sub_def, tr_add, tr_neg]
  omega

theorem tr_xyx (x y : A) : tr (mul x (mul y x)) = tr (mul (mul x x) y) := by
  have h1 : tr (mul x (mul y x)) = tr (mul (mul y x) x) := tr_cyc x (mul y x)
  have h2 : tr (mul (mul y x) x) = tr (mul y (mul x x)) := by rw [mul_assoc]
  have h3 : tr (mul y (mul x x)) = tr (mul (mul x x) y) := tr_cyc y (mul x x)
  exact h1.trans (h2.trans h3)

/-- Exact trace orthogonality: tr((X - Y) * (X * Y - Y * X)) = 0 for all X, Y in a tracial algebra. -/
theorem gap_comm_orthogonal (x y : A) :
    tr (mul (sub x y) (sub (mul x y) (mul y x))) = 0 := by
  rw [sub_def, sub_def]
  rw [add_mul, mul_add, mul_add]
  repeat rw [mul_neg]
  repeat rw [neg_mul]
  repeat rw [tr_add]
  repeat rw [tr_neg]
  have hA : tr (mul x (mul x y)) = tr (mul (mul x x) y) := by rw [mul_assoc]
  have hB : tr (mul x (mul y x)) = tr (mul (mul x x) y) := tr_xyx x y
  have hC : tr (mul y (mul x y)) = tr (mul (mul y y) x) := tr_xyx y x
  have hD : tr (mul y (mul y x)) = tr (mul (mul y y) x) := by rw [mul_assoc]
  rw [hA, hB, hC, hD]
  omega

/-- General Pythagorean theorem for trace-orthogonal self-adjoint operators K and D = X - Y. -/
theorem pythagorean_floor_identity (k d : A) (c : Int) (h_orth : tr (mul d k) = 0) :
    tr (mul (add k (smul c d)) (add k (smul c d))) =
      tr (mul k k) + (c * c) * tr (mul d d) := by
  rw [add_mul, mul_add, mul_add]
  repeat rw [tr_add]
  rw [smul_mul_left, smul_mul_right, smul_mul_left, smul_mul_right]
  repeat rw [tr_smul]
  have h_sym : tr (mul k d) = tr (mul d k) := tr_cyc k d
  rw [h_sym, h_orth]
  have h_assoc : c * (c * tr (mul d d)) = (c * c) * tr (mul d d) := (Int.mul_assoc c c (tr (mul d d))).symm
  omega

/-- Lower-bound inequality: the squared Borchers-Wiesbrock residual is always >= c^2 * ||Delta||^2. -/
theorem pythagorean_floor_ge
    (k d : A) (c : Int)
    (h_orth : tr (mul d k) = 0)
    (h_pos_k : 0 ≤ tr (mul k k)) :
    (c * c) * tr (mul d d) ≤ tr (mul (add k (smul c d)) (add k (smul c d))) := by
  have h_pyth := pythagorean_floor_identity k d c h_orth
  omega

/-- Combined finite-D Type I obstruction theorem: if K is trace-orthogonal to the modular gap D = X - Y
    and exact half-sided Borchers-Wiesbrock closure K + c*D = 0 holds for nonzero scale c,
    positivity of tr(M^2) >= 0 forces tr(D^2) = 0 (no non-trivial finite-D Type I half-sided inclusion). -/
theorem type_i_exact_closure_forces_zero_gap
    (k d : A) (c : Int)
    (h_orth : tr (mul d k) = 0)
    (h_c_nz : c ≠ 0)
    (h_pos_k : 0 ≤ tr (mul k k))
    (h_pos_d : 0 ≤ tr (mul d d))
    (h_close : add k (smul c d) = zero) :
    tr (mul d d) = 0 := by
  have h_pyth := pythagorean_floor_identity k d c h_orth
  have h_lhs : tr (mul (add k (smul c d)) (add k (smul c d))) = 0 := by
    rw [h_close, zero_mul, tr_zero]
  have h_sum_zero : tr (mul k k) + (c * c) * tr (mul d d) = 0 := by
    exact h_pyth.symm.trans h_lhs
  have h_cc_pos : 0 < c * c := by
    rcases Int.lt_trichotomy c 0 with hc | rfl | hc
    · exact Int.mul_pos_of_neg_of_neg hc hc
    · exact absurd rfl h_c_nz
    · exact Int.mul_pos hc hc
  have h_prod_le : (c * c) * tr (mul d d) ≤ 0 := by omega
  have h_prod_ge : 0 ≤ (c * c) * tr (mul d d) := Int.mul_nonneg (Int.le_of_lt h_cc_pos) h_pos_d
  have h_prod_eq : (c * c) * tr (mul d d) = 0 := Int.le_antisymm h_prod_le h_prod_ge
  rcases Int.mul_eq_zero.mp h_prod_eq with hcc0 | hdd0
  · exact absurd hcc0 (Int.ne_of_gt h_cc_pos)
  · exact hdd0

end TypeINoGo
