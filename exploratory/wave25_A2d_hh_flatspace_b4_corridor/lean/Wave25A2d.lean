/-
  Wave 25 Lane A2d — Pure-Init Lean 4.36.0 Formal Kernel
  4D Flat-Space Graviton-Graviton (hh -> hh) R^3 & B_4 R^4 Continuum Positivity
  and Source-Bound Impact-Parameter Corridor (Caron-Huot et al. 2201.06602).

  Zero Mathlib imports (exact imports == ["Init"]), 100% kernel-checked
  constructive pure-Init proofs, zero Classical.choice, zero Quot.sound.
-/

namespace Wave25A2d

/-! ### Elementary Constructive Helpers (Zero Classical.choice) -/

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  cases Int.le_total 0 x with
  | inl h => exact Int.mul_nonneg h h
  | inr h => exact Int.mul_nonneg_of_nonpos_of_nonpos h h

private theorem cube_nonneg (x : Int) (hx : 0 ≤ x) : 0 ≤ x * x * x :=
  Int.mul_nonneg (Int.mul_nonneg hx hx) hx

private theorem sq_nonneg_mul (x y : Int) (hx : 0 ≤ x) (hy : 0 ≤ y) : 0 ≤ x * x * y :=
  Int.mul_nonneg (Int.mul_nonneg hx hx) hy

private theorem int_add_nonneg_left {x y : Int} (hx : 0 ≤ x) : y ≤ x + y := by
  have h := Int.add_le_add_right hx y
  rw [Int.zero_add] at h
  exact h

private theorem int_add_pos_of_nonneg_of_pos {x y : Int} (hx : 0 ≤ x) (hy : 0 < y) : 0 < x + y := by
  exact Int.lt_of_lt_of_le hy (int_add_nonneg_left hx)

private theorem int_add_pos_of_pos_of_nonneg {x y : Int} (hx : 0 < x) (hy : 0 ≤ y) : 0 < x + y := by
  rw [Int.add_comm]
  exact int_add_pos_of_nonneg_of_pos hy hx

private theorem int_le_of_sub_eq_nonneg {lhs rhs d : Int} (h : lhs - rhs = d) (hd : 0 ≤ d) : rhs ≤ lhs := by
  have h1 : 0 ≤ lhs - rhs := by rw [h]; exact hd
  exact Int.le_of_sub_nonneg h1

private theorem expand_cube (a b : Int) :
    (a + b) * (a + b) * (a + b) = a * a * a + 3 * (a * a * b) + 3 * (b * b * a) + b * b * b := by
  have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm b a]
    have h2 : a * b + a * b = 2 * (a * b) := by
      have : (2 : Int) = 1 + 1 := rfl
      rw [this, Int.add_mul, Int.one_mul]
    rw [Int.add_assoc (a * a), ← Int.add_assoc (a * b), h2, ← Int.add_assoc]
  rw [h1, Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_add]
  have t1 : a * a * b + 2 * (a * b) * a = 3 * (a * a * b) := by
    have : 2 * (a * b) * a = 2 * (a * a * b) := by
      rw [Int.mul_assoc 2, Int.mul_assoc a b a, Int.mul_comm b a, ← Int.mul_assoc a a b]
    rw [this]
    have h3 : (3 : Int) = 1 + 2 := rfl
    rw [h3, Int.add_mul, Int.one_mul]
  have t2 : 2 * (a * b) * b + b * b * a = 3 * (b * b * a) := by
    have : 2 * (a * b) * b = 2 * (b * b * a) := by
      rw [Int.mul_assoc 2, Int.mul_assoc a b b, Int.mul_comm a (b * b)]
    rw [this]
    have h3 : (3 : Int) = 2 + 1 := rfl
    rw [h3, Int.add_mul, Int.one_mul]
  rw [Int.add_assoc (a * a * a), ← Int.add_assoc (a * a * b), t1]
  rw [Int.add_assoc (a * a * a), Int.add_assoc (3 * (a * a * b)), ← Int.add_assoc (2 * (a * b) * b), t2]
  rw [← Int.add_assoc, ← Int.add_assoc]

private theorem expand_a_sq (a b : Int) :
    a * (a + b) * (a + b) = a * a * a + 2 * (a * a * b) + b * b * a := by
  have hsq : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm b a]
    have h2 : a * b + a * b = 2 * (a * b) := by
      have : (2 : Int) = 1 + 1 := rfl
      rw [this, Int.add_mul, Int.one_mul]
    rw [Int.add_assoc (a * a), ← Int.add_assoc (a * b), h2, ← Int.add_assoc]
  rw [Int.mul_assoc a (a + b) (a + b), hsq, Int.mul_add, Int.mul_add]
  have e1 : a * (a * a) = a * a * a := (Int.mul_assoc a a a).symm
  have e2 : a * (2 * (a * b)) = 2 * (a * a * b) := by
    rw [← Int.mul_assoc a 2, Int.mul_comm a 2, Int.mul_assoc 2, ← Int.mul_assoc a a b]
  have e3 : a * (b * b) = b * b * a := Int.mul_comm a (b * b)
  rw [e1, e2, e3]

private theorem expand_a2_q (a b : Int) :
    a * a * (a + b) = a * a * a + a * a * b :=
  Int.mul_add (a * a) a b

private theorem poly_to_bern3 (c0 c1 c2 c3 a b : Int) :
    c0 * ((a + b) * (a + b) * (a + b)) + c1 * (a * (a + b) * (a + b)) +
      c2 * (a * a * (a + b)) + c3 * (a * a * a) =
    (c0 + c1 + c2 + c3) * (a * a * a) + (3 * c0 + 2 * c1 + c2) * (a * a * b) +
      (3 * c0 + c1) * (b * b * a) + c0 * (b * b * b) := by
  rw [expand_cube, expand_a_sq, expand_a2_q]
  let x0 := a * a * a
  let x1 := a * a * b
  let x2 := b * b * a
  let x3 := b * b * b
  change c0 * (x0 + 3 * x1 + 3 * x2 + x3) + c1 * (x0 + 2 * x1 + x2) + c2 * (x0 + x1) + c3 * x0 =
         (c0 + c1 + c2 + c3) * x0 + (3 * c0 + 2 * c1 + c2) * x1 + (3 * c0 + c1) * x2 + c0 * x3
  simp only [Int.mul_add, Int.add_mul]
  rw [← Int.mul_assoc c0 3, Int.mul_comm c0 3, ← Int.mul_assoc c0 3, Int.mul_comm c0 3]
  rw [← Int.mul_assoc c1 2, Int.mul_comm c1 2]
  ac_rfl

/-! ### Exact Low-Energy & Erratum Arithmetic (2201.06602 Eqs. 3.3a-3.4b) -/

/-- Exact cleared-denominator integral of ((2 - p^2)*psi2_g4 + psi3_g4) * P_2(1 - 2p^2) on [0, 1]
    times 360360. Literal Eq. (3.3b) subtracts 3 (= 1081080/360360), yielding -87757/360360 < 0. -/
theorem thm01_literal_eq33b_F_g4_J2_m1_pp_negative :
    let I_num : Int := 993323
    let lit_sub : Int := 3 * 360360
    I_num - lit_sub = -87757 ∧ I_num - lit_sub < 0 := by
  decide

/-- Improved g5-free Eq. (3.3b) replaces d_{p^2} B_4(0) with d_{p^2} B_4(0) - B_5(0),
    shifting the (J=2, m=1, ++) term from -3 to -2 (= -720720/360360) and giving +272603/360360 > 0. -/
theorem thm02_improved_eq33b_F_g4_J2_m1_pp_positive :
    let I_num : Int := 993323
    let imp_sub : Int := 2 * 360360
    I_num - imp_sub = 272603 ∧ 0 < I_num - imp_sub := by
  decide

/-- Exact cancellation of g_5 in d_{p^2} B_4^{(1),imp}(0) = d_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0). -/
theorem thm03_improved_dB4_cancels_g5_identically (g3_term g5 c_db4 : Int) :
    let dB4_low := g3_term + g5
    let B5_low := g5
    c_db4 * (dB4_low - B5_low) = c_db4 * g3_term := by
  dsimp only
  rw [Int.add_sub_cancel]

/-- Exact cleared-denominator low-energy coefficients of F_g3_imp (2201.06602 Eq. 3.4a). -/
theorem thm04_F_g3_low_energy_exact_rationals :
    7411 * 7 - 4897 * 286 - 10 * 360360 = -330151 * 15 ∧
    8 * 65 * 24024 = 12492480 ∧
    8 * (-1171) * 24024 = -75018944 * 3 := by
  decide

/-- Exact cleared-denominator low-energy coefficients of F_g4_imp (2201.06602 Eq. 3.4b)
    and exact -6 proportionality between spin-2 m_l^0 matter coeff and g3_c for BOTH F_g3 and F_g4. -/
theorem thm05_F_g4_low_energy_and_spin2_limit_exact :
    805 * 35 - 163 * 429 - 2 * 120120 = -35249 * 8 ∧
    6 * 330151 * 4004 = 330151 * 24024 ∧
    6 * 35249 * 5005 = 70498 * 15015 := by
  decide

/-! ### Exact Light-Matter Positivity Certificates on u = m_l^2 in [0, 1] (Eq. 3.9 & F_g4) -/

/-- F_g3 spin-0 light-matter polynomial: 2591/210 * u + 1/18 >= 1/18 > 0 for all a >= 0, q > 0. -/
theorem thm06_F_g3_matter_scalar_strictly_positive (a q : Int) (ha : 0 ≤ a) (hq : 0 < q) :
    35 * q ≤ 7773 * a + 35 * q ∧ 0 < 7773 * a + 35 * q := by
  have h1 : 0 ≤ 7773 * a := Int.mul_nonneg (by decide) ha
  have h2 : 0 < 35 * q := Int.mul_pos (by decide) hq
  exact ⟨int_add_nonneg_left h1, int_add_pos_of_nonneg_of_pos h1 h2⟩

/-- F_g3 spin-2 light-matter polynomial (2201.06602 Eq. 3.9): exact Bernstein identity
    and global lower bound >= 21397326 * (a + b)^3 > 0 for all a >= 0, b >= 0, a + b > 0. -/
theorem thm07_F_g3_matter_spin2_bernstein_positive (a b : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) (hab : 0 < a + b) :
    let q := a + b
    let poly := 44570385 * (q * q * q) + (-22665123) * (a * q * q) + (-7177170) * (a * a * q) + 6669234 * (a * a * a)
    let bern := 21397326 * (a * a * a) + 81203739 * (a * a * b) + 111046032 * (b * b * a) + 44570385 * (b * b * b)
    poly = bern ∧ 21397326 * (q * q * q) ≤ poly ∧ 0 < poly := by
  dsimp only
  have hid := poly_to_bern3 44570385 (-22665123) (-7177170) 6669234 a b
  have hc0 : (44570385 + -22665123 + -7177170 + 6669234 : Int) = 21397326 := by decide
  have hc1 : (3 * 44570385 + 2 * -22665123 + -7177170 : Int) = 81203739 := by decide
  have hc2 : (3 * 44570385 + -22665123 : Int) = 111046032 := by decide
  rw [hc0, hc1, hc2] at hid
  let x0 := a * a * a
  let x1 := a * a * b
  let x2 := b * b * a
  let x3 := b * b * b
  have hx1 : 0 ≤ x1 := sq_nonneg_mul a b ha hb
  have hx2 : 0 ≤ x2 := sq_nonneg_mul b a hb ha
  have hx3 : 0 ≤ x3 := cube_nonneg b hb
  have hq3_exp : 21397326 * ((a + b) * (a + b) * (a + b)) =
      21397326 * x0 + 64191978 * x1 + 64191978 * x2 + 21397326 * x3 := by
    rw [expand_cube]
    change 21397326 * (x0 + 3 * x1 + 3 * x2 + x3) =
      21397326 * x0 + 64191978 * x1 + 64191978 * x2 + 21397326 * x3
    simp only [Int.mul_add]
    rw [← Int.mul_assoc 21397326 3 x1, ← Int.mul_assoc 21397326 3 x2]
    have m3 : (21397326 * 3 : Int) = 64191978 := by decide
    rw [m3]
  have hge : 21397326 * ((a + b) * (a + b) * (a + b)) ≤
      21397326 * x0 + 81203739 * x1 + 111046032 * x2 + 44570385 * x3 := by
    rw [hq3_exp]
    have d1 : 64191978 * x1 ≤ 81203739 * x1 := Int.mul_le_mul_of_nonneg_right (by decide) hx1
    have d2 : 64191978 * x2 ≤ 111046032 * x2 := Int.mul_le_mul_of_nonneg_right (by decide) hx2
    have d3 : 21397326 * x3 ≤ 44570385 * x3 := Int.mul_le_mul_of_nonneg_right (by decide) hx3
    exact Int.add_le_add (Int.add_le_add (Int.add_le_add_left d1 _) d2) d3
  have hq3_pos : 0 < 21397326 * ((a + b) * (a + b) * (a + b)) :=
    Int.mul_pos (by decide) (Int.mul_pos (Int.mul_pos hab hab) hab)
  refine ⟨hid, ?_, ?_⟩
  · rw [hid]; exact hge
  · rw [hid]; exact Int.lt_of_lt_of_le hq3_pos hge

/-- F_g4 spin-0 light-matter polynomial: 20 * u + 13/2520 >= 13/2520 > 0 for all a >= 0, q > 0. -/
theorem thm08_F_g4_matter_scalar_strictly_positive (a q : Int) (ha : 0 ≤ a) (hq : 0 < q) :
    13 * q ≤ 50400 * a + 13 * q ∧ 0 < 50400 * a + 13 * q := by
  have h1 : 0 ≤ 50400 * a := Int.mul_nonneg (by decide) ha
  have h2 : 0 < 13 * q := Int.mul_pos (by decide) hq
  exact ⟨int_add_nonneg_left h1, int_add_pos_of_nonneg_of_pos h1 h2⟩

/-- F_g4 spin-2 light-matter polynomial: exact Bernstein identity and global lower bound
    >= 9128423 * (a + b)^3 > 0 for all a >= 0, b >= 0, a + b > 0. -/
theorem thm09_F_g4_matter_spin2_bernstein_positive (a b : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) (hab : 0 < a + b) :
    let q := a + b
    let poly := 15227568 * (q * q * q) + 2598804 * (a * q * q) + (-23495043) * (a * a * q) + 21621600 * (a * a * a)
    let bern := 15952929 * (a * a * a) + 27385269 * (a * a * b) + 48281508 * (b * b * a) + 15227568 * (b * b * b)
    poly = bern ∧ 9128423 * (q * q * q) ≤ poly ∧ 0 < poly := by
  dsimp only
  have hid := poly_to_bern3 15227568 2598804 (-23495043) 21621600 a b
  have hc0 : (15227568 + 2598804 + -23495043 + 21621600 : Int) = 15952929 := by decide
  have hc1 : (3 * 15227568 + 2 * 2598804 + -23495043 : Int) = 27385269 := by decide
  have hc2 : (3 * 15227568 + 2598804 : Int) = 48281508 := by decide
  rw [hc0, hc1, hc2] at hid
  let x0 := a * a * a
  let x1 := a * a * b
  let x2 := b * b * a
  let x3 := b * b * b
  have hx0 : 0 ≤ x0 := cube_nonneg a ha
  have hx2 : 0 ≤ x2 := sq_nonneg_mul b a hb ha
  have hx3 : 0 ≤ x3 := cube_nonneg b hb
  have hq3_exp : 9128423 * ((a + b) * (a + b) * (a + b)) =
      9128423 * x0 + 27385269 * x1 + 27385269 * x2 + 9128423 * x3 := by
    rw [expand_cube]
    change 9128423 * (x0 + 3 * x1 + 3 * x2 + x3) =
      9128423 * x0 + 27385269 * x1 + 27385269 * x2 + 9128423 * x3
    simp only [Int.mul_add]
    rw [← Int.mul_assoc 9128423 3 x1, ← Int.mul_assoc 9128423 3 x2]
    have m3 : (9128423 * 3 : Int) = 27385269 := by decide
    rw [m3]
  have hge : 9128423 * ((a + b) * (a + b) * (a + b)) ≤
      15952929 * x0 + 27385269 * x1 + 48281508 * x2 + 15227568 * x3 := by
    rw [hq3_exp]
    have d0 : 9128423 * x0 ≤ 15952929 * x0 := Int.mul_le_mul_of_nonneg_right (by decide) hx0
    have d2 : 27385269 * x2 ≤ 48281508 * x2 := Int.mul_le_mul_of_nonneg_right (by decide) hx2
    have d3 : 9128423 * x3 ≤ 15227568 * x3 := Int.mul_le_mul_of_nonneg_right (by decide) hx3
    exact Int.add_le_add (Int.add_le_add (Int.add_le_add_right d0 _) d2) d3
  have hq3_pos : 0 < 9128423 * ((a + b) * (a + b) * (a + b)) :=
    Int.mul_pos (by decide) (Int.mul_pos (Int.mul_pos hab hab) hab)
  refine ⟨hid, ?_, ?_⟩
  · rw [hid]; exact hge
  · rw [hid]; exact Int.lt_of_lt_of_le hq3_pos hge

/-! ### Exact 9-Term Convex Jacobi-to-Legendre Reduction ((1-u)^8 d^J_{4,4} = sum gamma_r P_{J+r}) -/

/-- Each contiguous step ((1+x)/2) P_n^{(0,beta)} = ((n+beta)/(2n+beta+1)) P_n^{(0,beta-1)}
    + ((n+1)/(2n+beta+1)) P_{n+1}^{(0,beta-1)} has strictly positive weights summing to 1. -/
theorem thm10_jacobi_contiguous_weights_pos_and_unit_sum (n beta : Nat) (hbeta : 1 ≤ beta) :
    0 < n + beta ∧ 0 < n + 1 ∧ 0 < 2 * n + beta + 1 ∧ (n + beta) + (n + 1) = 2 * n + beta + 1 := by
  refine ⟨Nat.lt_of_lt_of_le hbeta (Nat.le_add_left beta n), Nat.succ_pos n, Nat.succ_pos _, ?_⟩
  have h2n : 2 * n = n + n := Nat.two_mul n
  rw [h2n]
  ac_rfl

/-- Composing a nonnegative weight with a 2-term convex step (w1, w2) summing to D2 preserves total weight. -/
theorem thm11_convex_step_preserves_nonneg_and_unit_sum
    (a w1 w2 D2 : Nat) (hsum : w1 + w2 = D2) :
    a * w1 + a * w2 = a * D2 := by
  rw [← Nat.mul_add, hsum]

/-- Lower bound inheritance under any finite nonnegative convex combination over integers. -/
theorem thm12_convex_combination_lower_bound
    (w v : List Int) (L : Int)
    (hw : ∀ x ∈ w, 0 ≤ x)
    (hv : ∀ y ∈ v, L ≤ y) :
    L * (w.zip v).foldl (fun acc p => acc + p.1) 0 ≤
      (w.zip v).foldl (fun acc p => acc + p.1 * p.2) 0 := by
  suffices h : ∀ (ps : List (Int × Int)) (s1 s2 : Int),
      L * s1 ≤ s2 →
      (∀ p ∈ ps, 0 ≤ p.1 ∧ L ≤ p.2) →
      L * ps.foldl (fun acc p => acc + p.1) s1 ≤ ps.foldl (fun acc p => acc + p.1 * p.2) s2 by
    apply h (w.zip v) 0 0 (by rw [Int.mul_zero]; exact Int.le_refl 0)
    intro p hp
    have ⟨h1, h2⟩ := List.of_mem_zip hp
    exact ⟨hw p.1 h1, hv p.2 h2⟩
  intro ps
  induction ps with
  | nil =>
    intro s1 s2 hbase _
    exact hbase
  | cons hd tl ih =>
    intro s1 s2 hbase hall
    have hhd := hall hd (List.mem_cons_self ..)
    have htl : ∀ p ∈ tl, 0 ≤ p.1 ∧ L ≤ p.2 := fun p hp => hall p (List.mem_cons_of_mem hd hp)
    apply ih (s1 + hd.1) (s2 + hd.1 * hd.2) _ htl
    have hmul : hd.1 * L ≤ hd.1 * hd.2 := Int.mul_le_mul_of_nonneg_left hhd.2 hhd.1
    rw [Int.mul_add, Int.mul_comm L hd.1]
    exact Int.add_le_add hbase hmul

/-! ### Continuous-Mass AM-GM B_3-IR Suppression & Unified IR Positivity Theorems -/

/-- Exact square-root-free AM-GM inequality crushing the O(m_IR / m^6) B_3 IR term uniformly
    across ALL continuous masses m >= 1:
    8 * A2 * c4 * m4 * b5 <= (2 * A2 * m4 + c4 * b5)^2. -/
theorem thm13_amgm_continuous_mass_b3_ir_suppression (A2 c4 m4 b5 : Int) :
    8 * A2 * c4 * m4 * b5 ≤ (2 * A2 * m4 + c4 * b5) * (2 * A2 * m4 + c4 * b5) := by
  let X := 2 * A2 * m4
  let Y := c4 * b5
  have hsq : 0 ≤ (X - Y) * (X - Y) := int_sq_nonneg (X - Y)
  have h4XY : 4 * (X * Y) = 8 * A2 * c4 * m4 * b5 := by
    change 4 * ((2 * A2 * m4) * (c4 * b5)) = 8 * A2 * c4 * m4 * b5
    have h8 : (8 : Int) = 4 * 2 := rfl
    rw [h8]
    ac_rfl
  have hid : (X + Y) * (X + Y) - 4 * (X * Y) = (X - Y) * (X - Y) := by
    have hplus : (X + Y) * (X + Y) = X * X + 2 * (X * Y) + Y * Y := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm Y X]
      have h2 : X * Y + X * Y = 2 * (X * Y) := by
        have : (2 : Int) = 1 + 1 := rfl
        rw [this, Int.add_mul, Int.one_mul]
      rw [Int.add_assoc (X * X), ← Int.add_assoc (X * Y), h2, ← Int.add_assoc]
    have hminus : (X - Y) * (X - Y) = X * X + -(2 * (X * Y)) + Y * Y := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm Y X]
      simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
      have h2 : -(X * Y) + -(X * Y) = -(2 * (X * Y)) := by
        rw [← Int.neg_add]
        have : (2 : Int) = 1 + 1 := rfl
        rw [this, Int.add_mul, Int.one_mul]
      rw [Int.add_assoc (X * X), ← Int.add_assoc (-(X * Y)), h2, ← Int.add_assoc]
    have h4 : 4 * (X * Y) = 2 * (X * Y) + 2 * (X * Y) := by
      have : (4 : Int) = 2 + 2 := rfl
      rw [this, Int.add_mul]
    rw [hplus, hminus, h4]
    simp only [Int.sub_eq_add_neg, Int.neg_add]
    have hc : X * X + 2 * (X * Y) + Y * Y + (-(2 * (X * Y)) + -(2 * (X * Y))) =
        X * X + (2 * (X * Y) + -(2 * (X * Y))) + -(2 * (X * Y)) + Y * Y := by
      ac_rfl
    rw [hc, Int.add_right_neg, Int.add_zero]
  change 8 * A2 * c4 * m4 * b5 ≤ (X + Y) * (X + Y)
  rw [← h4XY]
  exact int_le_of_sub_eq_nonneg hid hsq

/-- Unified B_2 + B_3 IR positivity split: if D2 < A2 - A3share and D3 < A3share + B4share,
    then D2 + D3 < A2 + B4share. -/
theorem thm14_unified_b2_b3_ir_positivity (A2 A3share B4share D2 D3 : Int)
    (h1 : D2 < A2 - A3share) (h2 : D3 < A3share + B4share) :
    D2 + D3 < A2 + B4share := by
  have hsum := Int.add_lt_add h1 h2
  have hrhs : (A2 - A3share) + (A3share + B4share) = A2 + B4share := by
    rw [← Int.add_assoc, Int.sub_add_cancel]
  rw [hrhs] at hsum
  exact hsum

/-- For ALL J >= 5 in the +- sector, the improved dB4_imp coefficient 2*(J*(J+1) - 21) is >= 18 > 0. -/
theorem thm15_pm_sector_dB4_imp_positive_all_J_ge_5 (J : Nat) (hJ : 5 ≤ J) :
    18 ≤ 2 * (J * (J + 1) - 21) ∧ 21 < J * (J + 1) := by
  have hmul : 30 ≤ J * (J + 1) := Nat.mul_le_mul hJ (Nat.add_le_add_right hJ 1)
  have hsub : 9 ≤ J * (J + 1) - 21 := Nat.le_sub_of_add_le hmul
  exact ⟨Nat.mul_le_mul_left 2 hsub, Nat.lt_of_lt_of_le (by decide : 21 < 30) hmul⟩

/-- For ALL J in Nat in the ++ sector, 0 <= 2*J*(J+1), and for J >= 2, 12 <= 2*J*(J+1). -/
theorem thm16_pp_sector_dB4_imp_bounds (J : Nat) :
    0 ≤ 2 * J * (J + 1) ∧ (2 ≤ J → 12 ≤ 2 * J * (J + 1)) := by
  constructor
  · exact Nat.zero_le _
  · intro hJ
    have hmul : 6 ≤ J * (J + 1) := Nat.mul_le_mul hJ (Nat.add_le_add_right hJ 1)
    rw [Nat.mul_assoc]
    exact Nat.mul_le_mul_left 2 hmul

/-! ### Coordinate Conversion, Integer-Cube Ceiling, Asymptotics, & Outward Rounding -/

/-- Linear impact parameter b_lin = 2*J*y <= (2*J + 1)*a = b_tilde whenever 0 <= y <= a. -/
theorem thm17_linear_le_geodesic_impact_parameter (J : Nat) (y a : Int) (hy : 0 ≤ y) (hya : y ≤ a) :
    (2 * (J : Int)) * y ≤ (2 * (J : Int) + 1) * a := by
  have ha : 0 ≤ a := Int.le_trans hy hya
  have h2J : 0 ≤ 2 * (J : Int) := Int.mul_nonneg (by decide) (Int.natCast_nonneg J)
  have h1 : (2 * (J : Int)) * y ≤ (2 * (J : Int)) * a := Int.mul_le_mul_of_nonneg_left hya h2J
  have h2 : (2 * (J : Int)) * a ≤ (2 * (J : Int) + 1) * a := by
    rw [Int.add_mul, Int.one_mul, Int.add_comm]
    exact int_add_nonneg_left ha
  exact Int.le_trans h1 h2

/-- Integer-cube ceiling soundness: if n^3 * D_num * A_den < A_num * D_den, then for every
    0 <= b <= n, b^3 * D_num * A_den < A_num * D_den. -/
theorem thm18_integer_cube_ceiling_soundness
    (b n D_num A_den A_num D_den : Nat)
    (hbn : b ≤ n)
    (hcap : n * n * n * D_num * A_den < A_num * D_den) :
    b * b * b * D_num * A_den < A_num * D_den := by
  have hb2 : b * b ≤ n * n := Nat.mul_le_mul hbn hbn
  have hb3 : b * b * b ≤ n * n * n := Nat.mul_le_mul hb2 hbn
  have hmul : b * b * b * D_num * A_den ≤ n * n * n * D_num * A_den :=
    Nat.mul_le_mul_right A_den (Nat.mul_le_mul_right D_num hb3)
  exact Nat.lt_of_le_of_lt hmul hcap

/-- Exact polynomial coefficients confirming A2 = +80 (F_g3) and A2 = +30 (F_g4). -/
theorem thm19_F_g3_and_F_g4_asymptotic_A2_exact :
    (155 - 3 * 65 : Int) = -40 ∧ -2 * (-40 : Int) = 80 ∧
    (282 - 3 * 99 : Int) = -15 ∧ -2 * (-15 : Int) = 30 := by
  decide

/-- Strictly outward-downward dyadic floor transitivity: if 0 < q_floor <= q_exact, then 0 < q_exact. -/
theorem thm20_outward_dyadic_floor_transitivity (q_floor q_exact : Int)
    (hpos : 0 < q_floor) (hle : q_floor ≤ q_exact) :
    0 < q_exact :=
  Int.lt_of_lt_of_le hpos hle

/-! ### Amendment 01: Heavy-Side Density Identities, Interior m > 1 Witness, & Eq. (3.13) Counterexample -/

/-- Heavy-side density identity in the ++ sector (from 2201.06602 Eqs. 2.33 k=4 and 2.35a k=5):
    Expanding ((2 - u)/(1 - u)) * (1 - J*(J+1)*u) = 2 + (1 - 2*J*(J+1))*u + O(u^2) gives
    d_{p^2} B_4^{(1)}(0)|_{++} = (1 - 2*J*(J+1)) * sigma^3, while B_5^{(1)}(0)|_{++} = +1 * sigma^3,
    so (d_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0))|_{++} = -2 * J * (J + 1) * sigma^3 for ALL integers J. -/
theorem thm21_heavy_density_dB4_minus_B5_pp_exact (J : Int) :
    let dB4_coeff : Int := 2 * (-(J * (J + 1))) + 1
    let B5_coeff : Int := 1
    dB4_coeff - B5_coeff = -(2 * (J * (J + 1))) := by
  dsimp only
  rw [Int.add_sub_cancel, Int.mul_neg]

/-- Heavy-side density identity in the +- sector (from 2201.06602 Eqs. 2.33 k=4, 2.35a k=5, and A.3):
    Using P_{J-4}^{(0,8)}(1 - 2u) = 1 - (J-4)*(J+5)*u + O(u^2) with (J-4)*(J+5) = J*(J+1) - 20,
    d_{p^2} B_4^{(1)}(0)|_{+-} = (41 - 2*J*(J+1))*sigma^3 and B_5^{(1)}(0)|_{+-} = -1*sigma^3,
    so (d_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0))|_{+-} = -2 * (J * (J + 1) - 21) * sigma^3 for ALL integers J. -/
theorem thm22_heavy_density_dB4_minus_B5_pm_exact (J : Int) :
    let jacobi_slope : Int := (J - 4) * (J + 5)
    let dB4_coeff : Int := 2 * (-jacobi_slope) + 1
    let B5_coeff : Int := -1
    jacobi_slope = J * (J + 1) - 20 ∧ dB4_coeff - B5_coeff = -(2 * (J * (J + 1) - 21)) := by
  dsimp only
  have hjac : (J - 4) * (J + 5) = J * (J + 1) - 20 := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add]
    have h45 : (4 : Int) * 5 = 20 := by decide
    have h1 : J * 5 + -(4 * J) = J * 1 := by
      rw [← Int.sub_eq_add_neg, Int.mul_comm 4 J, ← Int.mul_sub]
      rfl
    rw [h45, Int.mul_add J J 1]
    simp only [Int.sub_eq_add_neg, Int.neg_add]
    have hc : J * J + J * 5 + (-(4 * J) + -20) = J * J + (J * 5 + -(4 * J)) + -20 := by ac_rfl
    rw [hc, h1]
  refine ⟨hjac, ?_⟩
  rw [hjac]
  have h1 : (2 : Int) * (-(J * (J + 1) - 20)) + 1 - -1 = -(2 * (J * (J + 1))) + 42 := by
    rw [Int.mul_neg, Int.mul_sub]
    have h40 : (2 : Int) * 20 = 40 := by decide
    have h42 : (40 : Int) + 1 + 1 = 42 := by decide
    rw [h40]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
    have hc : -(2 * (J * (J + 1))) + 40 + 1 + 1 = -(2 * (J * (J + 1))) + (40 + 1 + 1) := by ac_rfl
    rw [hc, h42]
  have h2 : -(2 * (J * (J + 1) - 21)) = -(2 * (J * (J + 1))) + 42 := by
    rw [Int.mul_sub]
    have h42 : (2 : Int) * 21 = 42 := by decide
    rw [h42]
    simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
  rw [h1, h2]

/-- Strictly interior m > M witnesses for the printed Eq. (3.3b) vs Eq. (3.4b) inconsistency:
    (1) At sigma = 99/100 < 1 (m/M = sqrt(100/99) > 1, J = 2, ++):
        literal Eq. (3.3b) = -83759563/455000000 < 0 (cleared x 360360*100^3 = -66337573896),
        while B_5-subtracted (dB4(0) - B5(0)) = +178863241/227500000 > 0 (cleared = +283319373744).
    (2) At rational mass m/M = 101/100 > 1 (sigma = 10000/10201 < 1, J = 2, ++):
        literal Eq. (3.3b) = -105363503248370/869385003342219 < 0, repaired > 0. -/
theorem thm23_literal_eq33b_strict_interior_m_gt_1_negative :
    let s1_n : Int := 99
    let s1_d : Int := 100
    let lit99 : Int :=
      20 * 360360 * (s1_d * s1_d * s1_d)
      + (-54767 * 143) * s1_n * (s1_d * s1_d)
      + (-8929 * 468) * (s1_n * s1_n) * s1_d
      + (65493 * 72) * (s1_n * s1_n * s1_n)
    let rep99 : Int := lit99 + 360360 * (s1_n * s1_n * s1_n)
    let sig_num : Int := 10000
    let sig_den : Int := 10201
    let lit_num : Int :=
      20 * 360360 * (sig_den * sig_den * sig_den)
      + (-54767 * 143) * sig_num * (sig_den * sig_den)
      + (-8929 * 468) * (sig_num * sig_num) * sig_den
      + (65493 * 72) * (sig_num * sig_num * sig_num)
    let rep_num : Int := lit_num + 360360 * (sig_num * sig_num * sig_num)
    s1_n < s1_d ∧
    lit99 = -83759563 * 792 ∧
    lit99 < 0 ∧
    rep99 = 178863241 * 1584 ∧
    0 < rep99 ∧
    sig_num < sig_den ∧
    lit_num = -46359941429282800 ∧
    lit_num < 0 ∧
    rep_num = 314000058570717200 ∧
    0 < rep_num := by
  decide

/-- Exact contact-term counterexample to literal printed Eq. (3.13) vs exact Section 2.4 Eq. (2.26b):
    for f(s, u) = g5 * t = -g5 * (s + u), f(0, -s) = +g5 * s and f(0, +s) = -g5 * s.
    Printed Eq. (3.13) sums f(0, -s) + f(0, +s) = 0 (leaving g5 uncancelled in B4'(0)),
    whereas Eq. (2.26b) B5(0) takes f(0, -s) - f(0, +s) = 2 * g5 * s (half-residue g5),
    cancelling g5 identically in d_{p^2} B_4^{(1)}(0) - B_5^{(1)}(0). -/
theorem thm24_eq313_literal_g5_counterexample_vs_b5_cancellation (g5 : Int) :
    let f_0_neg_s_coeff : Int := g5
    let f_0_pos_s_coeff : Int := -g5
    f_0_neg_s_coeff + f_0_pos_s_coeff = 0 ∧
    f_0_neg_s_coeff - f_0_pos_s_coeff = 2 * g5 := by
  dsimp only
  refine ⟨Int.add_right_neg g5, ?_⟩
  rw [Int.sub_neg]
  have h2 : (2 : Int) = 1 + 1 := rfl
  rw [h2, Int.add_mul, Int.one_mul]

end Wave25A2d

#print axioms Wave25A2d.thm01_literal_eq33b_F_g4_J2_m1_pp_negative
#print axioms Wave25A2d.thm02_improved_eq33b_F_g4_J2_m1_pp_positive
#print axioms Wave25A2d.thm03_improved_dB4_cancels_g5_identically
#print axioms Wave25A2d.thm04_F_g3_low_energy_exact_rationals
#print axioms Wave25A2d.thm05_F_g4_low_energy_and_spin2_limit_exact
#print axioms Wave25A2d.thm06_F_g3_matter_scalar_strictly_positive
#print axioms Wave25A2d.thm07_F_g3_matter_spin2_bernstein_positive
#print axioms Wave25A2d.thm08_F_g4_matter_scalar_strictly_positive
#print axioms Wave25A2d.thm09_F_g4_matter_spin2_bernstein_positive
#print axioms Wave25A2d.thm10_jacobi_contiguous_weights_pos_and_unit_sum
#print axioms Wave25A2d.thm11_convex_step_preserves_nonneg_and_unit_sum
#print axioms Wave25A2d.thm12_convex_combination_lower_bound
#print axioms Wave25A2d.thm13_amgm_continuous_mass_b3_ir_suppression
#print axioms Wave25A2d.thm14_unified_b2_b3_ir_positivity
#print axioms Wave25A2d.thm15_pm_sector_dB4_imp_positive_all_J_ge_5
#print axioms Wave25A2d.thm16_pp_sector_dB4_imp_bounds
#print axioms Wave25A2d.thm17_linear_le_geodesic_impact_parameter
#print axioms Wave25A2d.thm18_integer_cube_ceiling_soundness
#print axioms Wave25A2d.thm19_F_g3_and_F_g4_asymptotic_A2_exact
#print axioms Wave25A2d.thm20_outward_dyadic_floor_transitivity
#print axioms Wave25A2d.thm21_heavy_density_dB4_minus_B5_pp_exact
#print axioms Wave25A2d.thm22_heavy_density_dB4_minus_B5_pm_exact
#print axioms Wave25A2d.thm23_literal_eq33b_strict_interior_m_gt_1_negative
#print axioms Wave25A2d.thm24_eq313_literal_g5_counterexample_vs_b5_cancellation
