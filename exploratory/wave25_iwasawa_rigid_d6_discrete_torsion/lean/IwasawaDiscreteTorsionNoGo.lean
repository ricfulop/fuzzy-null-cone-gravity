/-
  Track D9(b) — Pure-Init Lean 4.36.0 Formalization
  Universal Special-Lagrangian Calibration Bounds (Theorems A & B) and
  Exhaustive Discrete-Torsion No-Go Across Tilted Massless Iwasawa Orientifolds.

  Zero imports (pure Lean 4 Init only), zero warnings, zero sorry,
  zero native_decide, and zero Classical.choice.
-/

namespace IwasawaDiscreteTorsionNoGo

/-! ## Part 1: Int algebra & factorizable closed-subalgebra identities -/

theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hneg : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hneg hneg
    have heq : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    omega

theorem sq_eq_zero_iff {x : Int} (h : x * x = 0) : x = 0 := by
  by_cases hx : x = 0
  · exact hx
  · have : 0 < x * x := by
      by_cases hpos : 0 < x
      · exact Int.mul_pos hpos hpos
      · have hneg : 0 < -x := by omega
        have hp : 0 < (-x) * (-x) := Int.mul_pos hneg hneg
        have heq : (-x) * (-x) = x * x := Int.neg_mul_neg x x
        omega
    omega

theorem mul_eq_zero_or {x y : Int} (h : x * y = 0) : x = 0 ∨ y = 0 := by
  by_cases hx : x = 0
  · exact Or.inl hx
  · by_cases hy : y = 0
    · exact Or.inr hy
    · exfalso
      by_cases hxp : 0 < x <;> by_cases hyp : 0 < y
      · have : 0 < x * y := Int.mul_pos hxp hyp
        omega
      · have : 0 < x * (-y) := Int.mul_pos hxp (by omega)
        have : x * (-y) = -(x * y) := Int.mul_neg x y
        omega
      · have : 0 < (-x) * y := Int.mul_pos (by omega) hyp
        have : (-x) * y = -(x * y) := Int.neg_mul x y
        omega
      · have : 0 < (-x) * (-y) := Int.mul_pos (by omega) (by omega)
        have : (-x) * (-y) = x * y := Int.neg_mul_neg x y
        omega

def facQ0 (n2 m2 n3 m3 : Int) : Int := (n2 * n3 + m2 * m3) * n2 * n3
def facQ1 (n2 m2 n3 m3 : Int) : Int := (n2 * n3 + m2 * m3) * m2 * m3
def facQ2 (n2 m2 n3 m3 : Int) : Int := (n2 * m3 - m2 * n3) * n2 * m3
def facQ3 (n2 m2 n3 m3 : Int) : Int := -(n2 * m3 - m2 * n3) * m2 * n3

theorem fac_q0_add_q1_eq (n2 m2 n3 m3 : Int) :
    facQ0 n2 m2 n3 m3 + facQ1 n2 m2 n3 m3 =
      (n2 * n3 + m2 * m3) * (n2 * n3 + m2 * m3) := by
  unfold facQ0 facQ1
  rw [Int.mul_add (n2 * n3 + m2 * m3) (n2 * n3) (m2 * m3), ← Int.mul_assoc, ← Int.mul_assoc]

theorem fac_q0_add_q1_nonneg (n2 m2 n3 m3 : Int) :
    0 ≤ facQ0 n2 m2 n3 m3 + facQ1 n2 m2 n3 m3 := by
  rw [fac_q0_add_q1_eq]
  exact sq_nonneg _

theorem fac_q2_add_q3_eq (n2 m2 n3 m3 : Int) :
    facQ2 n2 m2 n3 m3 + facQ3 n2 m2 n3 m3 =
      (n2 * m3 - m2 * n3) * (n2 * m3 - m2 * n3) := by
  unfold facQ2 facQ3
  rw [Int.mul_sub (n2 * m3 - m2 * n3) (n2 * m3) (m2 * n3), ← Int.mul_assoc, ← Int.mul_assoc,
      Int.neg_mul, Int.neg_mul]
  omega

theorem fac_q2_add_q3_nonneg (n2 m2 n3 m3 : Int) :
    0 ≤ facQ2 n2 m2 n3 m3 + facQ3 n2 m2 n3 m3 := by
  rw [fac_q2_add_q3_eq]
  exact sq_nonneg _

theorem fac_q0_add_q2_eq (n2 m2 n3 m3 : Int) :
    facQ0 n2 m2 n3 m3 + facQ2 n2 m2 n3 m3 =
      (n2 * n2) * (n3 * n3 + m3 * m3) := by
  unfold facQ0 facQ2
  simp only [Int.add_mul, Int.sub_mul, Int.mul_add]
  simp only [Int.mul_comm, Int.mul_left_comm]
  omega

theorem fac_q0_add_q2_nonneg (n2 m2 n3 m3 : Int) :
    0 ≤ facQ0 n2 m2 n3 m3 + facQ2 n2 m2 n3 m3 := by
  rw [fac_q0_add_q2_eq]
  exact Int.mul_nonneg (sq_nonneg n2) (Int.add_nonneg (sq_nonneg n3) (sq_nonneg m3))

theorem fac_q1_add_q3_eq (n2 m2 n3 m3 : Int) :
    facQ1 n2 m2 n3 m3 + facQ3 n2 m2 n3 m3 =
      (m2 * m2) * (n3 * n3 + m3 * m3) := by
  unfold facQ1 facQ3
  simp only [Int.add_mul, Int.sub_mul, Int.neg_sub, Int.mul_add]
  simp only [Int.mul_comm, Int.mul_left_comm]
  omega

theorem fac_q1_add_q3_nonneg (n2 m2 n3 m3 : Int) :
    0 ≤ facQ1 n2 m2 n3 m3 + facQ3 n2 m2 n3 m3 := by
  rw [fac_q1_add_q3_eq]
  exact Int.mul_nonneg (sq_nonneg m2) (Int.add_nonneg (sq_nonneg n3) (sq_nonneg m3))

theorem fac_q0_add_q3_eq (n2 m2 n3 m3 : Int) :
    facQ0 n2 m2 n3 m3 + facQ3 n2 m2 n3 m3 =
      (n3 * n3) * (n2 * n2 + m2 * m2) := by
  unfold facQ0 facQ3
  simp only [Int.add_mul, Int.sub_mul, Int.neg_sub, Int.mul_add]
  simp only [Int.mul_comm, Int.mul_left_comm]
  omega

theorem fac_q0_add_q3_nonneg (n2 m2 n3 m3 : Int) :
    0 ≤ facQ0 n2 m2 n3 m3 + facQ3 n2 m2 n3 m3 := by
  rw [fac_q0_add_q3_eq]
  exact Int.mul_nonneg (sq_nonneg n3) (Int.add_nonneg (sq_nonneg n2) (sq_nonneg m2))

theorem fac_q1_add_q2_eq (n2 m2 n3 m3 : Int) :
    facQ1 n2 m2 n3 m3 + facQ2 n2 m2 n3 m3 =
      (m3 * m3) * (n2 * n2 + m2 * m2) := by
  unfold facQ1 facQ2
  simp only [Int.add_mul, Int.sub_mul, Int.mul_add]
  simp only [Int.mul_comm, Int.mul_left_comm]
  omega

theorem fac_q1_add_q2_nonneg (n2 m2 n3 m3 : Int) :
    0 ≤ facQ1 n2 m2 n3 m3 + facQ2 n2 m2 n3 m3 := by
  rw [fac_q1_add_q2_eq]
  exact Int.mul_nonneg (sq_nonneg m3) (Int.add_nonneg (sq_nonneg n2) (sq_nonneg m2))

theorem fac_sum_q_nonneg (n2 m2 n3 m3 : Int) :
    0 ≤ facQ0 n2 m2 n3 m3 + facQ1 n2 m2 n3 m3 + facQ2 n2 m2 n3 m3 + facQ3 n2 m2 n3 m3 := by
  have h1 := fac_q0_add_q1_nonneg n2 m2 n3 m3
  have h2 := fac_q2_add_q3_nonneg n2 m2 n3 m3
  omega

theorem fac_re_omega_zero (n2 m2 n3 m3 : Int) :
    let n1 := n2 * n3 + m2 * m3
    let m1 := n2 * m3 - m2 * n3
    m1 * m2 * m3 + m1 * n2 * n3 + n1 * m2 * n3 - n1 * n2 * m3 = 0 := by
  intro n1 m1
  dsimp only [n1, m1]
  simp only [Int.add_mul, Int.sub_mul]
  simp only [Int.mul_comm, Int.mul_left_comm]
  omega

theorem fac_rigidity_zero (n2 m2 n3 m3 : Int)
    (hsum2 : facQ0 n2 m2 n3 m3 + facQ2 n2 m2 n3 m3 = 0) :
    facQ0 n2 m2 n3 m3 = 0 := by
  rw [fac_q0_add_q2_eq] at hsum2
  cases mul_eq_zero_or hsum2 with
  | inl hn2sq =>
    have hn2 : n2 = 0 := sq_eq_zero_iff hn2sq
    unfold facQ0
    rw [hn2, Int.zero_mul, Int.mul_zero, Int.zero_mul]
  | inr h3sq =>
    have h1 : 0 ≤ n3 * n3 := sq_nonneg n3
    have h2 : 0 ≤ m3 * m3 := sq_nonneg m3
    have hn3sq : n3 * n3 = 0 := by omega
    have hn3 : n3 = 0 := sq_eq_zero_iff hn3sq
    unfold facQ0
    rw [hn3, Int.mul_zero]

/-! ## Part 2: Universal Special-Lagrangian Theorem B (-1/8 algebraic core) -/

theorem am_gm_three_int {a b c : Int} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    27 * a * b * c ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  have hsum : 0 ≤ a + b + c := by omega
  have hdab : 0 ≤ (a - b) * (a - b) := sq_nonneg (a - b)
  have hdbc : 0 ≤ (b - c) * (b - c) := sq_nonneg (b - c)
  have hdca : 0 ≤ (c - a) * (c - a) := sq_nonneg (c - a)
  have hterm1 : 0 ≤ (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) :=
    Int.mul_nonneg hsum (by omega)
  have e_ab : (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm b a]
    omega
  have e_bc : (b - c) * (b - c) = b * b - 2 * (b * c) + c * c := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm c b]
    omega
  have e_ca : (c - a) * (c - a) = c * c - 2 * (c * a) + a * a := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm a c]
    omega
  have hs1 : (a + b + c) * (a + b + c) =
      a * a + b * b + c * c + 2 * (a * b + b * c + c * a) := by
    simp only [Int.add_mul, Int.mul_add]
    have c1 : b * a = a * b := Int.mul_comm b a
    have c2 : c * b = b * c := Int.mul_comm c b
    have c3 : a * c = c * a := Int.mul_comm a c
    omega
  have hp : a * ((b - c) * (b - c)) + b * ((c - a) * (c - a)) + c * ((a - b) * (a - b)) =
      (a + b + c) * (a * b + b * c + c * a) - 9 * a * b * c := by
    rw [e_bc, e_ca, e_ab]
    have t2a : a * (2 * (b * c)) = 2 * (a * b * c) := by
      rw [← Int.mul_assoc a 2 (b * c), Int.mul_comm a 2, Int.mul_assoc 2 a (b * c), Int.mul_assoc a b c]
    have t2b : b * (2 * (c * a)) = 2 * (a * b * c) := by
      rw [← Int.mul_assoc b 2 (c * a), Int.mul_comm b 2, Int.mul_assoc 2 b (c * a),
          Int.mul_comm b (c * a), Int.mul_assoc c a b, Int.mul_comm c (a * b)]
    have t2c : c * (2 * (a * b)) = 2 * (a * b * c) := by
      rw [← Int.mul_assoc c 2 (a * b), Int.mul_comm c 2, Int.mul_assoc 2 c (a * b), Int.mul_comm c (a * b)]
    simp only [Int.mul_add, Int.mul_sub, Int.add_mul]
    rw [t2a, t2b, t2c]
    have x1 : a * (b * b) = a * b * b := (Int.mul_assoc a b b).symm
    have x2 : a * (c * c) = c * (c * a) := by simp only [Int.mul_comm, Int.mul_left_comm]
    have x3 : b * (c * c) = b * c * c := (Int.mul_assoc b c c).symm
    have x4 : b * (a * a) = a * (a * b) := by simp only [Int.mul_comm, Int.mul_left_comm]
    have x5 : c * (a * a) = c * a * a := (Int.mul_assoc c a a).symm
    have x6 : c * (b * b) = b * (b * c) := by simp only [Int.mul_comm, Int.mul_left_comm]
    have y1 : b * (b * c) = b * b * c := (Int.mul_assoc b b c).symm
    have y2 : c * (c * a) = c * c * a := (Int.mul_assoc c c a).symm
    have y3 : a * (a * b) = a * a * b := (Int.mul_assoc a a b).symm
    have z1 : a * (c * a) = c * a * a := by simp only [Int.mul_comm]
    have z2 : b * (a * b) = a * b * b := by simp only [Int.mul_comm, Int.mul_left_comm]
    have z3 : c * (b * c) = b * c * c := by simp only [Int.mul_comm, Int.mul_left_comm]
    have j0 : c * (a * b) = a * b * c := Int.mul_comm c (a * b)
    have j1 : b * (a * c) = a * b * c := by
      rw [← Int.mul_assoc b a c, Int.mul_comm b a]
    have j2 : b * (c * a) = a * b * c := by
      rw [← Int.mul_assoc b c a, Int.mul_comm (b * c) a, ← Int.mul_assoc a b c]
    have j3 : a * (b * c) = a * b * c := (Int.mul_assoc a b c).symm
    have j4 : 9 * a * b * c = 9 * (a * b * c) := by simp only [Int.mul_assoc]
    omega
  have hsp : 2 * ((a + b + c) * (a + b + c)) =
      6 * (a * b + b * c + c * a) + ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) := by
    rw [hs1, e_ab, e_bc, e_ca]
    omega
  have h2s3 : 2 * ((a + b + c) * (a + b + c) * (a + b + c)) =
      (2 * ((a + b + c) * (a + b + c))) * (a + b + c) := by
    simp only [Int.mul_assoc]
  rw [hsp] at h2s3
  have hmul : (6 * (a * b + b * c + c * a) + ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a))) * (a + b + c) =
      6 * ((a + b + c) * (a * b + b * c + c * a)) +
        (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) := by
    rw [Int.add_mul]
    have u1 : 6 * (a * b + b * c + c * a) * (a + b + c) = 6 * ((a + b + c) * (a * b + b * c + c * a)) := by
      rw [Int.mul_assoc, Int.mul_comm (a * b + b * c + c * a) (a + b + c)]
    have u2 : ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) * (a + b + c) =
        (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) :=
      Int.mul_comm _ _
    rw [u1, u2]
  rw [hmul] at h2s3
  have hpos_sp : 0 ≤ (a + b + c) * (a * b + b * c + c * a) - 9 * (a * b * c) := by
    have h9 : 9 * a * b * c = 9 * (a * b * c) := by simp only [Int.mul_assoc]
    rw [← h9, ← hp]
    exact Int.add_nonneg (Int.add_nonneg (Int.mul_nonneg ha hdbc) (Int.mul_nonneg hb hdca))
      (Int.mul_nonneg hc hdab)
  have h27 : 27 * a * b * c = 27 * (a * b * c) := by simp only [Int.mul_assoc]
  omega

theorem cubic_eighth_factorization (S q : Int) :
    (S + 2 * q) * (S + 2 * q) * (S + 2 * q) - 27 * S * q * q =
      (S - q) * (S - q) * (S + 8 * q) := by
  have p1 : (S + 2 * q) * (S + 2 * q) = S * S + 4 * (S * q) + 4 * (q * q) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_assoc 2 q S, Int.mul_comm q S,
        ← Int.mul_assoc S 2 q, Int.mul_comm S 2, Int.mul_assoc 2 S q,
        Int.mul_assoc 2 q (2 * q), Int.mul_comm q (2 * q), Int.mul_assoc 2 q q,
        ← Int.mul_assoc 2 2 (q * q)]
    omega
  have p2 : (S * S + 4 * (S * q) + 4 * (q * q)) * (S + 2 * q) =
      S * S * S + 6 * (S * S * q) + 12 * (S * q * q) + 8 * (q * q * q) := by
    rw [Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_add]
    have h1 : (S * S) * (2 * q) = 2 * (S * S * q) := by
      rw [← Int.mul_assoc (S * S) 2 q, Int.mul_comm (S * S) 2, Int.mul_assoc 2 (S * S) q]
    have h2 : (4 * (S * q)) * S = 4 * (S * S * q) := by
      rw [Int.mul_assoc 4 (S * q) S, Int.mul_comm (S * q) S, ← Int.mul_assoc S S q]
    have h3 : (4 * (S * q)) * (2 * q) = 8 * (S * q * q) := by
      rw [Int.mul_assoc 4 (S * q) (2 * q), Int.mul_comm (S * q) (2 * q), Int.mul_assoc 2 q (S * q),
          Int.mul_comm q (S * q), Int.mul_assoc S q q, ← Int.mul_assoc 4 2 (S * (q * q)),
          ← Int.mul_assoc S q q]
      omega
    have h4 : (4 * (q * q)) * S = 4 * (S * q * q) := by
      rw [Int.mul_assoc 4 (q * q) S, Int.mul_comm (q * q) S, ← Int.mul_assoc S q q]
    have h5 : (4 * (q * q)) * (2 * q) = 8 * (q * q * q) := by
      rw [Int.mul_assoc 4 (q * q) (2 * q), Int.mul_comm (q * q) (2 * q), Int.mul_assoc 2 q (q * q),
          ← Int.mul_assoc 4 2 (q * (q * q)), ← Int.mul_assoc q q q]
      omega
    omega
  have p3 : (S - q) * (S - q) = S * S - 2 * (S * q) + q * q := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm q S]
    omega
  have p4 : (S * S - 2 * (S * q) + q * q) * (S + 8 * q) =
      S * S * S + 6 * (S * S * q) - 15 * (S * q * q) + 8 * (q * q * q) := by
    rw [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_add]
    have h1 : (S * S) * (8 * q) = 8 * (S * S * q) := by
      rw [← Int.mul_assoc (S * S) 8 q, Int.mul_comm (S * S) 8, Int.mul_assoc 8 (S * S) q]
    have h2 : (2 * (S * q)) * S = 2 * (S * S * q) := by
      rw [Int.mul_assoc 2 (S * q) S, Int.mul_comm (S * q) S, ← Int.mul_assoc S S q]
    have h3 : (2 * (S * q)) * (8 * q) = 16 * (S * q * q) := by
      rw [Int.mul_assoc 2 (S * q) (8 * q), Int.mul_comm (S * q) (8 * q), Int.mul_assoc 8 q (S * q),
          Int.mul_comm q (S * q), Int.mul_assoc S q q, ← Int.mul_assoc 2 8 (S * (q * q)),
          ← Int.mul_assoc S q q]
      omega
    have h4 : (q * q) * S = S * q * q := by
      rw [Int.mul_comm (q * q) S, ← Int.mul_assoc S q q]
    have h5 : (q * q) * (8 * q) = 8 * (q * q * q) := by
      rw [← Int.mul_assoc (q * q) 8 q, Int.mul_comm (q * q) 8, Int.mul_assoc 8 (q * q) q]
    omega
  have p5 : 27 * S * q * q = 27 * (S * q * q) := by simp only [Int.mul_assoc]
  rw [p1, p2, p3, p4, p5]
  omega

theorem product_sign_right {u v : Int} (hu : 0 < u) (hprod : 0 ≤ u * v) : 0 ≤ v := by
  by_cases hv : 0 ≤ v
  · exact hv
  · have hpos : 0 < u * (-v) := Int.mul_pos hu (by omega)
    have hneg : u * (-v) = -(u * v) := Int.mul_neg u v
    omega

theorem universal_slag_eighth_bound {S q r0 r1 r2 : Int}
    (hS : 0 < S) (hq_ub : q ≤ S)
    (hr0 : 0 ≤ r0) (hr1 : 0 ≤ r1) (hr2 : 0 ≤ r2)
    (hsum : r0 + r1 + r2 = S + 2 * q)
    (hhad : S * q * q ≤ r0 * r1 * r2) :
    0 ≤ S + 8 * q := by
  by_cases hq_eq : q = S
  · omega
  · have hdiff_pos : 0 < S - q := by omega
    have hsq_pos : 0 < (S - q) * (S - q) := Int.mul_pos hdiff_pos hdiff_pos
    have hamgm : 27 * r0 * r1 * r2 ≤ (r0 + r1 + r2) * (r0 + r1 + r2) * (r0 + r1 + r2) :=
      am_gm_three_int hr0 hr1 hr2
    rw [hsum] at hamgm
    have hmul27 : 27 * (S * q * q) ≤ 27 * (r0 * r1 * r2) := Int.mul_le_mul_of_nonneg_left hhad (by omega)
    have h27a : 27 * (r0 * r1 * r2) = 27 * r0 * r1 * r2 := by simp only [Int.mul_assoc]
    have h27b : 27 * (S * q * q) = 27 * S * q * q := by simp only [Int.mul_assoc]
    have hineq : 0 ≤ (S + 2 * q) * (S + 2 * q) * (S + 2 * q) - 27 * S * q * q := by omega
    rw [cubic_eighth_factorization] at hineq
    exact product_sign_right hsq_pos hineq

theorem farkas_weighted_cone_closure (N Q0 Q1 Q2 Q3 q0 q1 q2 q3 : Int)
    (hN : 0 ≤ N)
    (hacc : 0 ≤ 9 * Q0 + Q1 + Q2 + Q3)
    (hnew : 0 ≤ 9 * q0 + q1 + q2 + q3) :
    0 ≤ 9 * (Q0 + N * q0) + (Q1 + N * q1) + (Q2 + N * q2) + (Q3 + N * q3) := by
  have hmul : 0 ≤ N * (9 * q0 + q1 + q2 + q3) := Int.mul_nonneg hN hnew
  have hexp : N * (9 * q0 + q1 + q2 + q3) =
      9 * (N * q0) + N * q1 + N * q2 + N * q3 := by
    simp only [Int.mul_add]
    have h1 : N * (9 * q0) = 9 * (N * q0) := by
      rw [← Int.mul_assoc N 9 q0, Int.mul_comm N 9, Int.mul_assoc 9 N q0]
    omega
  omega

theorem farkas_pair_cone_closure (N Qa Qb qa qb : Int)
    (hN : 0 ≤ N) (hacc : 0 ≤ Qa + Qb) (hnew : 0 ≤ qa + qb) :
    0 ≤ (Qa + N * qa) + (Qb + N * qb) := by
  have hmul : 0 ≤ N * (qa + qb) := Int.mul_nonneg hN hnew
  have hexp : N * (qa + qb) = N * qa + N * qb := Int.mul_add _ _ _
  omega

/-! ## Part 3: Exhaustive Massless Iwasawa Discrete-Torsion No-Go & Controls -/

theorem nogo_three_exotic (kf1 nI nJ QI QJ : Int)
    (hkf1 : 0 < kf1) (hnI : 0 ≤ nI) (hnJ : 0 ≤ nJ)
    (hTI : 2 * QI = -4 * nI - kf1) (hTJ : 2 * QJ = -4 * nJ - kf1) :
    ¬ (0 ≤ QI + QJ) := by
  omega

theorem nogo_equal_o6_one_exotic (kf1 n Qstar Qreg : Int)
    (hkf1 : 0 < kf1)
    (hTstar : 2 * Qstar = -4 * n - kf1) (hTreg : 2 * Qreg = 4 * n - kf1) :
    ¬ (0 ≤ Qstar + Qreg) := by
  omega

theorem nogo_single_tilt_k2 (kf1 Q0 Q3 : Int)
    (hkf1 : 0 < kf1)
    (hT0 : 2 * Q0 = -16 - kf1) (hT3 : 2 * Q3 = 16 - kf1) :
    ¬ (0 ≤ Q0 + Q3) := by
  omega

theorem nogo_single_tilt_k2_heavy_exotic (kf1 Q1 Q3 : Int)
    (hkf1 : 0 ≤ kf1)
    (hT1 : 2 * Q1 = -32 - kf1) (hT3 : 2 * Q3 = 16 - kf1) :
    ¬ (0 ≤ Q1 + Q3) := by
  omega

theorem nogo_double_tilt_k4_thm_b (kf1 Q0 Q1 Q2 Q3 : Int)
    (hkf1 : 0 ≤ kf1)
    (hT0 : 2 * Q0 = -8 - kf1) (hT1 : 2 * Q1 = 32 - kf1)
    (hT2 : 2 * Q2 = 16 - kf1) (hT3 : 2 * Q3 = 16 - kf1) :
    ¬ (0 ≤ 9 * Q0 + Q1 + Q2 + Q3) := by
  omega

theorem nogo_double_tilt_k4_rigidity (Q0 : Int)
    (hT0 : 2 * Q0 = -12) (hrigid : Q0 = 0) :
    False := by
  omega

theorem nogo_triple_tilt_bbb_continuous (kf1 Q0 Q1 Q2 Q3 : Int)
    (hkf1 : 4 ≤ kf1)
    (hT0 : 2 * Q0 = -4 - kf1) (hT1 : 2 * Q1 = 16 - kf1)
    (hT2 : 2 * Q2 = 16 - kf1) (hT3 : 2 * Q3 = 16 - kf1) :
    ¬ (0 ≤ 9 * Q0 + Q1 + Q2 + Q3) := by
  omega

theorem nogo_triple_tilt_bbb_half_integer (Q0 Q1 Q2 Q3 : Int)
    (hT0 : 2 * Q0 = -6) (hT1 : 2 * Q1 = 14)
    (hT2 : 2 * Q2 = 14) (hT3 : 2 * Q3 = 14) :
    ¬ (0 ≤ 9 * Q0 + Q1 + Q2 + Q3) := by
  omega

theorem bbb_continuous_ceiling_exact (kf1 Q0 Q1 Q2 Q3 : Int)
    (hT0 : 2 * Q0 = -4 - kf1) (hT1 : 2 * Q1 = 16 - kf1)
    (hT2 : 2 * Q2 = 16 - kf1) (hT3 : 2 * Q3 = 16 - kf1)
    (hcone : 0 ≤ 9 * Q0 + Q1 + Q2 + Q3) :
    kf1 ≤ 1 := by
  omega

theorem control_torus_k0_bbb_passes (Q0 Q1 Q2 Q3 : Int)
    (hT0 : 2 * Q0 = -4) (hT1 : 2 * Q1 = 16)
    (hT2 : 2 * Q2 = 16) (hT3 : 2 * Q3 = 16) :
    0 ≤ 9 * Q0 + Q1 + Q2 + Q3 ∧ Q0 = -2 :=
  ⟨by omega, by omega⟩

theorem control_table11_weighted_passes :
    0 ≤ 9 * (-16 : Int) + 128 + 32 + 128 := by
  omega

theorem control_x24n_m3_flip :
    2 * 4 - 4 * 8 = (-24 : Int) ∧ 2 * 4 + 4 * 8 = (40 : Int) :=
  ⟨by omega, by omega⟩

end IwasawaDiscreteTorsionNoGo
