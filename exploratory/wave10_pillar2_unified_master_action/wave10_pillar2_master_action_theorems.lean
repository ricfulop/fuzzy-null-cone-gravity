namespace Wave10Pillar2MasterAction

class OrderedCommRingOps (R : Type u) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  sub : R → R → R
  mul : R → R → R
  le : R → R → Prop
  lt : R → R → Prop
  zero_lt_one : lt zero one
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  add_zero : ∀ a : R, add a zero = a
  zero_add : ∀ a : R, add zero a = a
  add_neg : ∀ a : R, add a (neg a) = zero
  sub_eq_add_neg : ∀ a b : R, sub a b = add a (neg b)
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  mul_one : ∀ a : R, mul a one = a
  zero_mul : ∀ a : R, mul zero a = zero
  mul_zero : ∀ a : R, mul a zero = zero
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : R, mul (add a b) c = add (mul a c) (mul b c)
  neg_mul : ∀ a b : R, mul (neg a) b = neg (mul a b)
  mul_neg : ∀ a b : R, mul a (neg b) = neg (mul a b)
  le_refl : ∀ a : R, le a a
  le_trans : ∀ a b c : R, le a b → le b c → le a c
  lt_trans : ∀ a b c : R, lt a b → lt b c → lt a c
  le_of_lt : ∀ a b : R, lt a b → le a b
  lt_of_lt_of_le : ∀ a b c : R, lt a b → le b c → lt a c
  lt_of_le_of_lt : ∀ a b c : R, le a b → lt b c → lt a c
  le_total_lt : ∀ a b : R, le a b ∨ lt b a
  not_lt_of_le : ∀ a b : R, le a b → ¬ lt b a
  add_le_add : ∀ a b c d : R, le a b → le c d → le (add a c) (add b d)
  mul_nonneg : ∀ a b : R, le zero a → le zero b → le zero (mul a b)
  mul_pos : ∀ a b : R, lt zero a → lt zero b → lt zero (mul a b)
  lt_of_mul_pos_left : ∀ a b : R, lt zero a → lt zero (mul a b) → lt zero b
  le_of_sub_nonneg : ∀ a b : R, le zero (sub b a) → le a b
  sub_nonneg_of_le : ∀ a b : R, le a b → le zero (sub b a)
  lt_of_sub_pos : ∀ a b : R, lt zero (sub b a) → lt a b
  sub_pos_of_lt : ∀ a b : R, lt a b → lt zero (sub b a)
  pos_neg_of_lt_zero : ∀ a : R, lt a zero → lt zero (neg a)
  ne_zero_of_pos : ∀ a : R, lt zero a → a ≠ zero
  mul_cancel_left : ∀ a b c : R, a ≠ zero → mul a b = mul a c → b = c

instance : OrderedCommRingOps Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  sub := (· - ·)
  mul := (· * ·)
  le := (· ≤ ·)
  lt := (· < ·)
  zero_lt_one := by omega
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  add_zero := Int.add_zero
  zero_add := Int.zero_add
  add_neg := Int.add_right_neg
  sub_eq_add_neg := fun _ _ => Int.sub_eq_add_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  mul_one := Int.mul_one
  zero_mul := Int.zero_mul
  mul_zero := Int.mul_zero
  left_distrib := Int.mul_add
  right_distrib := Int.add_mul
  neg_mul := Int.neg_mul
  mul_neg := Int.mul_neg
  le_refl := Int.le_refl
  le_trans := fun _ _ _ => Int.le_trans
  lt_trans := fun _ _ _ => Int.lt_trans
  le_of_lt := fun _ _ => Int.le_of_lt
  lt_of_lt_of_le := fun _ _ _ => Int.lt_of_lt_of_le
  lt_of_le_of_lt := fun _ _ _ => Int.lt_of_le_of_lt
  le_total_lt := fun _ _ => by omega
  not_lt_of_le := fun _ _ _ _ => by omega
  add_le_add := fun _ _ _ _ => Int.add_le_add
  mul_nonneg := fun _ _ => Int.mul_nonneg
  mul_pos := fun _ _ => Int.mul_pos
  lt_of_mul_pos_left := fun a b ha hab => by
    rcases Int.lt_trichotomy b 0 with hneg | hzero | hpos
    · have hle : a * b ≤ 0 := by
        have h1 : 0 ≤ a := Int.le_of_lt ha
        have h2 : 0 ≤ -b := by omega
        have h3 : 0 ≤ a * (-b) := Int.mul_nonneg h1 h2
        rw [Int.mul_neg] at h3
        omega
      omega
    · subst hzero
      rw [Int.mul_zero] at hab
      omega
    · exact hpos
  le_of_sub_nonneg := fun _ _ h => by omega
  sub_nonneg_of_le := fun _ _ h => by omega
  lt_of_sub_pos := fun _ _ h => by omega
  sub_pos_of_lt := fun _ _ h => by omega
  pos_neg_of_lt_zero := fun _ h => by omega
  ne_zero_of_pos := fun _ h => by omega
  mul_cancel_left := fun _ _ _ hne heq => Int.eq_of_mul_eq_mul_left hne heq

section Pillar2Theorems

variable {R : Type u} [OrderedCommRingOps R]

open OrderedCommRingOps

local infixl:65 " +ᵣ " => add
local infixl:65 " -ᵣ " => sub
local infixl:70 " *ᵣ " => mul
local prefix:75 "-ᵣ " => neg
local infix:50 " ≤ᵣ " => le
local infix:50 " <ᵣ " => lt

local instance : Std.Associative (add : R → R → R) := ⟨add_assoc⟩
local instance : Std.Commutative (add : R → R → R) := ⟨add_comm⟩
local instance : Std.Associative (mul : R → R → R) := ⟨mul_assoc⟩
local instance : Std.Commutative (mul : R → R → R) := ⟨mul_comm⟩

private theorem r_neg_zero : (-ᵣ (zero : R)) = zero := by
  have h := add_neg (zero : R)
  rw [zero_add] at h
  exact h

private theorem r_neg_neg (a : R) : (-ᵣ (-ᵣ a)) = a := by
  have h : (-ᵣ a) +ᵣ (-ᵣ (-ᵣ a)) = (-ᵣ a) +ᵣ a := by
    rw [add_neg, add_comm (-ᵣ a) a, add_neg]
  have h1 : a +ᵣ ((-ᵣ a) +ᵣ (-ᵣ (-ᵣ a))) = a +ᵣ ((-ᵣ a) +ᵣ a) := by rw [h]
  rw [← add_assoc, add_neg, zero_add, ← add_assoc, add_neg, zero_add] at h1
  exact h1

private theorem r_neg_add_rev (a b : R) : (-ᵣ (a +ᵣ b)) = ((-ᵣ a) +ᵣ (-ᵣ b)) := by
  have hsum : (a +ᵣ b) +ᵣ ((-ᵣ a) +ᵣ (-ᵣ b)) = zero := by
    have hre : (a +ᵣ b) +ᵣ ((-ᵣ a) +ᵣ (-ᵣ b)) = (a +ᵣ (-ᵣ a)) +ᵣ (b +ᵣ (-ᵣ b)) := by ac_rfl
    rw [hre, add_neg, add_neg, add_zero]
  have h1 : (-ᵣ (a +ᵣ b)) +ᵣ ((a +ᵣ b) +ᵣ ((-ᵣ a) +ᵣ (-ᵣ b))) = (-ᵣ (a +ᵣ b)) +ᵣ zero := by rw [hsum]
  rw [← add_assoc, add_comm (-ᵣ (a +ᵣ b)) (a +ᵣ b), add_neg, zero_add, add_zero] at h1
  exact h1.symm

private theorem r_sub_self (a : R) : a -ᵣ a = zero := by
  rw [sub_eq_add_neg, add_neg]

private theorem r_pos_add_one (x : R) (hx : zero <ᵣ x) : zero <ᵣ (x +ᵣ one) := by
  have hlt : x <ᵣ (x +ᵣ one) := by
    apply lt_of_sub_pos
    have heq : (x +ᵣ one) -ᵣ x = one := by
      rw [sub_eq_add_neg]
      calc (x +ᵣ one) +ᵣ (-ᵣ x)
        _ = one +ᵣ (x +ᵣ (-ᵣ x)) := by ac_rfl
        _ = one +ᵣ zero := by rw [add_neg]
        _ = one := add_zero one
    rw [heq]
    exact zero_lt_one
  exact lt_trans zero x (x +ᵣ one) hx hlt

private theorem r_mul_lt_left (a b c : R) (hc : zero <ᵣ c) (hab : a <ᵣ b) : (c *ᵣ a) <ᵣ (c *ᵣ b) := by
  have hd : zero <ᵣ (c *ᵣ (b -ᵣ a)) := mul_pos c (b -ᵣ a) hc (sub_pos_of_lt a b hab)
  have heq : c *ᵣ (b -ᵣ a) = (c *ᵣ b) -ᵣ (c *ᵣ a) := by
    rw [sub_eq_add_neg, left_distrib, mul_neg, ← sub_eq_add_neg]
  rw [heq] at hd
  exact lt_of_sub_pos (c *ᵣ a) (c *ᵣ b) hd

private theorem r_lt_cancel_pos_left (a b c : R) (hc : zero <ᵣ c) (hab : (c *ᵣ a) <ᵣ (c *ᵣ b)) : a <ᵣ b := by
  have hd : zero <ᵣ (c *ᵣ (b -ᵣ a)) := by
    have heq : c *ᵣ (b -ᵣ a) = (c *ᵣ b) -ᵣ (c *ᵣ a) := by
      rw [sub_eq_add_neg, left_distrib, mul_neg, ← sub_eq_add_neg]
    rw [heq]
    exact sub_pos_of_lt (c *ᵣ a) (c *ᵣ b) hab
  exact lt_of_sub_pos a b (lt_of_mul_pos_left c (b -ᵣ a) hc hd)

private theorem r_le_cancel_pos_left (a b c : R) (hc : zero <ᵣ c) (hab : (c *ᵣ a) ≤ᵣ (c *ᵣ b)) : a ≤ᵣ b := by
  rcases le_total_lt a b with hle | hgt
  · exact hle
  · have hmul : (c *ᵣ b) <ᵣ (c *ᵣ a) := r_mul_lt_left b a c hc hgt
    exact False.elim (not_lt_of_le (c *ᵣ a) (c *ᵣ b) hab hmul)

private theorem r_lt_neg_of_pos (a : R) (ha : zero <ᵣ a) : (-ᵣ a) <ᵣ zero := by
  have h1 : zero <ᵣ (zero -ᵣ (-ᵣ a)) := by
    rw [sub_eq_add_neg, zero_add, r_neg_neg]
    exact ha
  exact lt_of_sub_pos (-ᵣ a) zero h1

/-- Theorem 1: Simultaneous 4D N=1 SUSY calibration + 3-generation chiral indices
    and wrapped 3-stack cleared-denominator exact-arctan calibration identity. -/
theorem susy_calibration_3gen_existence
    (two three A_1 A_2 A_3 B_1 B_2 B_3 : R)
    (h_two : two = one +ᵣ one)
    (h_A1_pos : zero <ᵣ A_1)
    (h_A2_pos : zero <ᵣ A_2)
    (h_A3_pos : zero <ᵣ A_3)
    (h_B1 : A_1 *ᵣ B_1 = three)
    (h_B2 : A_2 *ᵣ B_2 = one)
    (h_B3 : A_3 *ᵣ B_3 = one)
    (h_cal_areas : three *ᵣ A_2 *ᵣ A_3 = A_1 *ᵣ (A_2 +ᵣ A_3)) :
    (B_1 = B_2 +ᵣ B_3) ∧
    (∀ t_1 t_2 t_3 A_w A_w1 : R,
      zero <ᵣ A_w →
      zero <ᵣ A_w1 →
      A_w1 *ᵣ t_1 = one →
      A_w *ᵣ t_2 = one →
      A_w *ᵣ t_3 = one →
      (A_w *ᵣ A_w) -ᵣ one = A_w1 *ᵣ (two *ᵣ A_w) →
      (one -ᵣ (t_2 *ᵣ t_3)) *ᵣ t_1 = t_2 +ᵣ t_3) := by
  have h_prod_ne : (A_1 *ᵣ A_2 *ᵣ A_3) ≠ zero := by
    have h12 : zero <ᵣ (A_1 *ᵣ A_2) := mul_pos A_1 A_2 h_A1_pos h_A2_pos
    exact ne_zero_of_pos (A_1 *ᵣ A_2 *ᵣ A_3) (mul_pos (A_1 *ᵣ A_2) A_3 h12 h_A3_pos)
  have h_cleared : (A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ B_1 = (A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ (B_2 +ᵣ B_3) := by
    have hl : (A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ B_1 = three *ᵣ A_2 *ᵣ A_3 := by
      calc (A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ B_1
        _ = (A_1 *ᵣ B_1) *ᵣ (A_2 *ᵣ A_3) := by ac_rfl
        _ = three *ᵣ (A_2 *ᵣ A_3) := by rw [h_B1]
        _ = three *ᵣ A_2 *ᵣ A_3 := by ac_rfl
    have hr : (A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ (B_2 +ᵣ B_3) = A_1 *ᵣ (A_2 +ᵣ A_3) := by
      calc (A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ (B_2 +ᵣ B_3)
        _ = ((A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ B_2) +ᵣ ((A_1 *ᵣ A_2 *ᵣ A_3) *ᵣ B_3) := left_distrib _ _ _
        _ = ((A_1 *ᵣ A_3) *ᵣ (A_2 *ᵣ B_2)) +ᵣ ((A_1 *ᵣ A_2) *ᵣ (A_3 *ᵣ B_3)) := by ac_rfl
        _ = ((A_1 *ᵣ A_3) *ᵣ one) +ᵣ ((A_1 *ᵣ A_2) *ᵣ one) := by rw [h_B2, h_B3]
        _ = (A_1 *ᵣ A_3) +ᵣ (A_1 *ᵣ A_2) := by rw [mul_one, mul_one]
        _ = A_1 *ᵣ (A_2 +ᵣ A_3) := by rw [← left_distrib, add_comm A_3 A_2]
    rw [hl, hr, h_cal_areas]
  refine ⟨mul_cancel_left (A_1 *ᵣ A_2 *ᵣ A_3) B_1 (B_2 +ᵣ B_3) h_prod_ne h_cleared, ?_⟩
  intro t_1 t_2 t_3 A_w A_w1 hAw hAw1 ht1 ht2 ht3 h_eq
  have h_den_pos : zero <ᵣ (A_w1 *ᵣ A_w *ᵣ A_w) :=
    mul_pos (A_w1 *ᵣ A_w) A_w (mul_pos A_w1 A_w hAw1 hAw) hAw
  have h_den_ne : (A_w1 *ᵣ A_w *ᵣ A_w) ≠ zero := ne_zero_of_pos _ h_den_pos
  have hl : (A_w1 *ᵣ A_w *ᵣ A_w) *ᵣ ((one -ᵣ (t_2 *ᵣ t_3)) *ᵣ t_1) = (A_w *ᵣ A_w) -ᵣ one := by
    calc (A_w1 *ᵣ A_w *ᵣ A_w) *ᵣ ((one -ᵣ (t_2 *ᵣ t_3)) *ᵣ t_1)
      _ = (A_w1 *ᵣ t_1) *ᵣ ((A_w *ᵣ A_w) *ᵣ (one -ᵣ (t_2 *ᵣ t_3))) := by ac_rfl
      _ = one *ᵣ ((A_w *ᵣ A_w) *ᵣ (one +ᵣ (-ᵣ (t_2 *ᵣ t_3)))) := by rw [ht1, sub_eq_add_neg]
      _ = ((A_w *ᵣ A_w) *ᵣ one) +ᵣ ((A_w *ᵣ A_w) *ᵣ (-ᵣ (t_2 *ᵣ t_3))) := by rw [one_mul, left_distrib]
      _ = (A_w *ᵣ A_w) +ᵣ (-ᵣ ((A_w *ᵣ t_2) *ᵣ (A_w *ᵣ t_3))) := by
            rw [mul_one, mul_neg]
            have hac : (A_w *ᵣ A_w) *ᵣ (t_2 *ᵣ t_3) = (A_w *ᵣ t_2) *ᵣ (A_w *ᵣ t_3) := by ac_rfl
            rw [hac]
      _ = (A_w *ᵣ A_w) +ᵣ (-ᵣ (one *ᵣ one)) := by rw [ht2, ht3]
      _ = (A_w *ᵣ A_w) -ᵣ one := by rw [mul_one, ← sub_eq_add_neg]
  have hr : (A_w1 *ᵣ A_w *ᵣ A_w) *ᵣ (t_2 +ᵣ t_3) = A_w1 *ᵣ (two *ᵣ A_w) := by
    calc (A_w1 *ᵣ A_w *ᵣ A_w) *ᵣ (t_2 +ᵣ t_3)
      _ = (A_w1 *ᵣ A_w) *ᵣ (A_w *ᵣ (t_2 +ᵣ t_3)) := mul_assoc _ _ _
      _ = (A_w1 *ᵣ A_w) *ᵣ ((A_w *ᵣ t_2) +ᵣ (A_w *ᵣ t_3)) := by rw [left_distrib]
      _ = (A_w1 *ᵣ A_w) *ᵣ (one +ᵣ one) := by rw [ht2, ht3]
      _ = A_w1 *ᵣ (two *ᵣ A_w) := by rw [← h_two]; ac_rfl
  rw [← h_eq] at hr
  exact mul_cancel_left (A_w1 *ᵣ A_w *ᵣ A_w) _ _ h_den_ne (hl.trans hr.symm)

/-- Concrete integer witness of chiral indices, SM anomaly cancellation, and exact
    rational tangent-addition calibration for both Bridge D AB/AC and wrapped (A,B,C). -/
theorem susy_calibration_3gen_int_witness (ng : Int) :
    let ind6 := fun (a1 a2 a3 b1 b2 b3 : Int) => (b1 - a1) * (b2 - a2) * (b3 - a3)
    (ind6 4 1 1 7 2 2 = 3 ∧ ind6 4 1 1 1 2 2 = -3 ∧ ind6 7 2 2 1 2 2 = 0) ∧
    (ng * (3*2*1 + 3*1*(-4) + 3*1*2 + 1*2*(-3) + 1*1*6 + 1*1*0) = 0 ∧
     ng * (2*1 + 1*(-4) + 1*2) = 0 ∧
     ng * (3*1 + 1*(-3)) = 0 ∧
     ng * (3*2*1^3 + 3*1*(-4)^3 + 3*1*2^3 + 1*2*(-3)^3 + 1*1*6^3 + 1*1*0^3) = 0) ∧
    ((1*0 - 1*1) * (1*(-2) - 1*1) * (1*2 - 1*1) = 3 ∧
     (1*0 - 1*1) * (1*1 - 1*2) * (1*(-1) - 1*2) = -3 ∧
     (1*0 - 0*1) * (1*1 - (-2)*2) * (1*(-1) - 2*2) = 0 ∧
     (1*1 - (-2)*2 = 5 ∧ 1*(-1) - 2*2 = -5)) ∧
    (9 * (2 + 2) = 4 * 3 * (2 * 2 - 1)) ∧
    (3 * (2 + 2) = 4 * (2 * 2 - 1)) := by
  refine ⟨⟨by decide, by decide, by decide⟩,
          ⟨by grind, by grind, by grind, by grind⟩,
          ⟨by decide, by decide, by decide, ⟨by decide, by decide⟩⟩,
          by decide, by decide⟩

/-- Theorem 2: Honest Higgs-Stack I_BC = (-6, 0, 0) SUSY-Breaking Obstruction. -/
theorem higgs_stack_bc_susy_breaking_obstruction
    (two three six : R)
    (A_1 A_2 A_3 B_1 B_2 B_3 m2_tach VD_scale : R)
    (h_two : two = one +ᵣ one)
    (h_six : six = two *ᵣ three)
    (h_A1_pos : zero <ᵣ A_1)
    (h_six_pos : zero <ᵣ six)
    (h_BC1 : A_1 *ᵣ B_1 = -ᵣ six)
    (h_BC2 : A_2 *ᵣ B_2 = zero)
    (h_BC3 : A_3 *ᵣ B_3 = zero)
    (h_A2_ne : A_2 ≠ zero)
    (h_A3_ne : A_3 ≠ zero)
    (h_tach : A_1 *ᵣ m2_tach = -ᵣ six)
    (h_VD : two *ᵣ (A_1 *ᵣ A_1) *ᵣ VD_scale = (A_1 *ᵣ B_1) *ᵣ (A_1 *ᵣ B_1)) :
    (∀ s1 s2 s3 : R, (s1 = one ∨ s1 = -ᵣ one) →
      (A_1 *ᵣ ((s1 *ᵣ B_1) +ᵣ (s2 *ᵣ B_2) +ᵣ (s3 *ᵣ B_3)) ≠ zero)) ∧
    (m2_tach <ᵣ zero) ∧
    (zero <ᵣ VD_scale) ∧
    (∀ s1 s2 s3 B_ab1 B_ab2 B_ab3 B_ac1 B_ac2 B_ac3 : R,
      (s1 = one ∨ s1 = -ᵣ one) →
      B_ab1 = three → B_ac1 = -ᵣ three → B_ab2 = B_ac2 → B_ab3 = B_ac3 →
      ((s1 *ᵣ B_ab1) +ᵣ (s2 *ᵣ B_ab2) +ᵣ (s3 *ᵣ B_ab3) = zero) →
      ((s1 *ᵣ B_ac1) +ᵣ (s2 *ᵣ B_ac2) +ᵣ (s3 *ᵣ B_ac3) = zero) →
      six = zero) := by
  have hB2 : B_2 = zero := by
    have h0 : A_2 *ᵣ B_2 = A_2 *ᵣ zero := by rw [h_BC2, mul_zero]
    exact mul_cancel_left A_2 B_2 zero h_A2_ne h0
  have hB3 : B_3 = zero := by
    have h0 : A_3 *ᵣ B_3 = A_3 *ᵣ zero := by rw [h_BC3, mul_zero]
    exact mul_cancel_left A_3 B_3 zero h_A3_ne h0
  have hsix_ne : six ≠ zero := ne_zero_of_pos six h_six_pos
  have hnsix_ne : (-ᵣ six) ≠ zero := by
    intro heq
    have h1 : six = zero := by
      calc six = -ᵣ (-ᵣ six) := (r_neg_neg six).symm
      _ = -ᵣ zero := by rw [heq]
      _ = zero := r_neg_zero
    exact hsix_ne h1
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro s1 s2 s3 hs1
    rw [hB2, hB3, mul_zero, mul_zero, add_zero, add_zero]
    have h_rew : A_1 *ᵣ (s1 *ᵣ B_1) = s1 *ᵣ (A_1 *ᵣ B_1) := by ac_rfl
    rw [h_rew, h_BC1]
    rcases hs1 with hs1_pos | hs1_neg
    · rw [hs1_pos, one_mul]; exact hnsix_ne
    · rw [hs1_neg, neg_mul, one_mul, r_neg_neg]; exact hsix_ne
  · have h_lhs : A_1 *ᵣ m2_tach <ᵣ A_1 *ᵣ zero := by
      rw [h_tach, mul_zero]
      exact r_lt_neg_of_pos six h_six_pos
    exact r_lt_cancel_pos_left m2_tach zero A_1 h_A1_pos h_lhs
  · have h_two_pos : zero <ᵣ two := by
      rw [h_two]; exact r_pos_add_one one zero_lt_one
    have h_denom_pos : zero <ᵣ (two *ᵣ (A_1 *ᵣ A_1)) :=
      mul_pos two (A_1 *ᵣ A_1) h_two_pos (mul_pos A_1 A_1 h_A1_pos h_A1_pos)
    have h_rhs_pos : zero <ᵣ ((A_1 *ᵣ B_1) *ᵣ (A_1 *ᵣ B_1)) := by
      rw [h_BC1, neg_mul, mul_neg, r_neg_neg]
      exact mul_pos six six h_six_pos h_six_pos
    rw [← h_VD] at h_rhs_pos
    exact lt_of_mul_pos_left (two *ᵣ (A_1 *ᵣ A_1)) VD_scale h_denom_pos h_rhs_pos
  · intro s1 s2 s3 B_ab1 B_ab2 B_ab3 B_ac1 B_ac2 B_ac3 hs1 h_ab1 h_ac1 h_b2 h_b3 eq_ab eq_ac
    rw [h_ab1, h_b2, h_b3] at eq_ab
    rw [h_ac1] at eq_ac
    have hdiff : ((s1 *ᵣ three) +ᵣ (s2 *ᵣ B_ac2) +ᵣ (s3 *ᵣ B_ac3)) -ᵣ
        ((s1 *ᵣ (-ᵣ three)) +ᵣ (s2 *ᵣ B_ac2) +ᵣ (s3 *ᵣ B_ac3)) = zero := by
      rw [eq_ab, eq_ac, r_sub_self]
    have hcancel : (s1 *ᵣ three) -ᵣ (s1 *ᵣ (-ᵣ three)) = zero := by
      have hl : ((s1 *ᵣ three) +ᵣ (s2 *ᵣ B_ac2) +ᵣ (s3 *ᵣ B_ac3)) -ᵣ
          ((s1 *ᵣ (-ᵣ three)) +ᵣ (s2 *ᵣ B_ac2) +ᵣ (s3 *ᵣ B_ac3)) =
          (s1 *ᵣ three) -ᵣ (s1 *ᵣ (-ᵣ three)) := by
        rw [sub_eq_add_neg, r_neg_add_rev, r_neg_add_rev]
        have hre : ((s1 *ᵣ three) +ᵣ (s2 *ᵣ B_ac2) +ᵣ (s3 *ᵣ B_ac3)) +ᵣ
            ((-ᵣ (s1 *ᵣ (-ᵣ three))) +ᵣ (-ᵣ (s2 *ᵣ B_ac2)) +ᵣ (-ᵣ (s3 *ᵣ B_ac3))) =
            ((s1 *ᵣ three) +ᵣ (-ᵣ (s1 *ᵣ (-ᵣ three)))) +ᵣ
            (((s2 *ᵣ B_ac2) +ᵣ (-ᵣ (s2 *ᵣ B_ac2))) +ᵣ ((s3 *ᵣ B_ac3) +ᵣ (-ᵣ (s3 *ᵣ B_ac3)))) := by ac_rfl
        rw [hre, add_neg, add_neg, add_zero, add_zero, ← sub_eq_add_neg]
      rw [← hl]; exact hdiff
    have h6s1 : s1 *ᵣ six = zero := by
      have h_eq6 : (s1 *ᵣ three) -ᵣ (s1 *ᵣ (-ᵣ three)) = s1 *ᵣ six := by
        rw [sub_eq_add_neg, mul_neg, r_neg_neg, ← left_distrib, h_six, h_two, right_distrib, one_mul]
      rw [← h_eq6]; exact hcancel
    rcases hs1 with hs1_pos | hs1_neg
    · rw [hs1_pos, one_mul] at h6s1; exact h6s1
    · rw [hs1_neg, neg_mul, one_mul] at h6s1
      have hneg := r_neg_neg six
      rw [h6s1, r_neg_zero] at hneg
      exact hneg.symm

/-- Theorem 3: Matrix YM + CS Myers Corner Stiffness and Exact R_* Invariance. -/
theorem matrix_ym_corner_stiffness_radius_invariance
    (two three four nine twentyseven twofiftysix pi : R)
    (g_0 alpha_CS I_2 I_3 I_4 r_min V_min gamma_eta1 : R)
    (a_bar gamma_0 gamma_J c_q : R)
    (h_2 : two = one +ᵣ one)
    (h_3 : three = two +ᵣ one)
    (h_4 : four = two *ᵣ two)
    (h_9 : nine = three *ᵣ three)
    (h_27 : twentyseven = nine *ᵣ three)
    (h_256 : twofiftysix = four *ᵣ four *ᵣ four *ᵣ four)
    (h_g0 : zero <ᵣ g_0)
    (h_acs : zero <ᵣ alpha_CS)
    (h_I2 : zero <ᵣ I_2)
    (h_I3 : zero <ᵣ I_3)
    (h_I4 : zero <ᵣ I_4)
    (h_abar_ne : a_bar ≠ zero)
    (h_saddle : four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_4 *ᵣ r_min = three *ᵣ alpha_CS *ᵣ I_3)
    (h_Vmin : V_min = (g_0 *ᵣ g_0) *ᵣ I_4 *ᵣ (r_min *ᵣ r_min *ᵣ r_min *ᵣ r_min) -ᵣ
        alpha_CS *ᵣ I_3 *ᵣ (r_min *ᵣ r_min *ᵣ r_min))
    (h_gamma1 : four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_2 *ᵣ I_4 *ᵣ gamma_eta1 =
        nine *ᵣ (alpha_CS *ᵣ alpha_CS) *ᵣ (I_3 *ᵣ I_3)) :
    (four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_4 *ᵣ (r_min *ᵣ r_min *ᵣ r_min) -ᵣ
      three *ᵣ alpha_CS *ᵣ I_3 *ᵣ (r_min *ᵣ r_min) = zero) ∧
    (twofiftysix *ᵣ (g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0) *ᵣ (I_4 *ᵣ I_4 *ᵣ I_4) *ᵣ V_min =
      -ᵣ (twentyseven *ᵣ (alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS) *ᵣ (I_3 *ᵣ I_3 *ᵣ I_3 *ᵣ I_3))) ∧
    (zero <ᵣ gamma_eta1) ∧
    (∀ R_1 R_2 N_1 N_2 geff_1 geff_2 Om1_sq Om2_sq : R,
      zero <ᵣ R_1 → zero <ᵣ R_2 →
      N_1 *ᵣ a_bar = four *ᵣ pi *ᵣ (R_1 *ᵣ R_1) →
      N_2 *ᵣ a_bar = four *ᵣ pi *ᵣ (R_2 *ᵣ R_2) →
      geff_1 = N_1 *ᵣ gamma_eta1 →
      geff_2 = N_2 *ᵣ gamma_eta1 →
      four *ᵣ (R_1 *ᵣ R_1) *ᵣ Om1_sq = (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ geff_1 →
      four *ᵣ (R_2 *ᵣ R_2) *ᵣ Om2_sq = (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ geff_2 →
      Om1_sq = Om2_sq) := by
  have h1 : four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_4 *ᵣ (r_min *ᵣ r_min *ᵣ r_min) -ᵣ
      three *ᵣ alpha_CS *ᵣ I_3 *ᵣ (r_min *ᵣ r_min) = zero := by
    have h_rw : four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_4 *ᵣ (r_min *ᵣ r_min *ᵣ r_min) =
        (four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_4 *ᵣ r_min) *ᵣ (r_min *ᵣ r_min) := by ac_rfl
    rw [h_rw, h_saddle]
    have h_eq : (three *ᵣ alpha_CS *ᵣ I_3) *ᵣ (r_min *ᵣ r_min) =
        three *ᵣ alpha_CS *ᵣ I_3 *ᵣ (r_min *ᵣ r_min) := by ac_rfl
    rw [h_eq, r_sub_self]
  have h2 : twofiftysix *ᵣ (g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0) *ᵣ (I_4 *ᵣ I_4 *ᵣ I_4) *ᵣ V_min =
      -ᵣ (twentyseven *ᵣ (alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS) *ᵣ (I_3 *ᵣ I_3 *ᵣ I_3 *ᵣ I_3)) := by
    let D : R := four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_4
    let N : R := three *ᵣ alpha_CS *ᵣ I_3
    have hDr : D *ᵣ r_min = N := h_saddle
    have hD3 : D *ᵣ D *ᵣ D = (four *ᵣ four *ᵣ four) *ᵣ (g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0) *ᵣ (I_4 *ᵣ I_4 *ᵣ I_4) := by
      dsimp only [D]; ac_rfl
    have h_4D3V : (four *ᵣ (D *ᵣ D *ᵣ D)) *ᵣ V_min =
        (D *ᵣ D *ᵣ D *ᵣ D) *ᵣ (r_min *ᵣ r_min *ᵣ r_min *ᵣ r_min) -ᵣ
        (four *ᵣ (D *ᵣ D *ᵣ D) *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ (r_min *ᵣ r_min *ᵣ r_min) := by
      rw [h_Vmin, sub_eq_add_neg, left_distrib, mul_neg, ← sub_eq_add_neg]
      have hl : (four *ᵣ (D *ᵣ D *ᵣ D)) *ᵣ ((g_0 *ᵣ g_0) *ᵣ I_4 *ᵣ (r_min *ᵣ r_min *ᵣ r_min *ᵣ r_min)) =
          (D *ᵣ D *ᵣ D *ᵣ D) *ᵣ (r_min *ᵣ r_min *ᵣ r_min *ᵣ r_min) := by
        dsimp only [D]; ac_rfl
      have hr : (four *ᵣ (D *ᵣ D *ᵣ D)) *ᵣ (alpha_CS *ᵣ I_3 *ᵣ (r_min *ᵣ r_min *ᵣ r_min)) =
          (four *ᵣ (D *ᵣ D *ᵣ D) *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ (r_min *ᵣ r_min *ᵣ r_min) := by ac_rfl
      rw [hl, hr]
    have h_t1 : (D *ᵣ D *ᵣ D *ᵣ D) *ᵣ (r_min *ᵣ r_min *ᵣ r_min *ᵣ r_min) = N *ᵣ N *ᵣ N *ᵣ N := by
      calc (D *ᵣ D *ᵣ D *ᵣ D) *ᵣ (r_min *ᵣ r_min *ᵣ r_min *ᵣ r_min)
        _ = (D *ᵣ r_min) *ᵣ (D *ᵣ r_min) *ᵣ (D *ᵣ r_min) *ᵣ (D *ᵣ r_min) := by ac_rfl
        _ = N *ᵣ N *ᵣ N *ᵣ N := by rw [hDr]
    have h_t2 : (four *ᵣ (D *ᵣ D *ᵣ D) *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ (r_min *ᵣ r_min *ᵣ r_min) =
        (four *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ (N *ᵣ N *ᵣ N) := by
      calc (four *ᵣ (D *ᵣ D *ᵣ D) *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ (r_min *ᵣ r_min *ᵣ r_min)
        _ = (four *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ ((D *ᵣ r_min) *ᵣ (D *ᵣ r_min) *ᵣ (D *ᵣ r_min)) := by ac_rfl
        _ = (four *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ (N *ᵣ N *ᵣ N) := by rw [hDr]
    let Q : R := (alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS) *ᵣ (I_3 *ᵣ I_3 *ᵣ I_3 *ᵣ I_3)
    have hN4 : N *ᵣ N *ᵣ N *ᵣ N = (three *ᵣ twentyseven) *ᵣ Q := by
      dsimp only [N, Q]; rw [h_27, h_9]; ac_rfl
    have h4N3 : (four *ᵣ (alpha_CS *ᵣ I_3)) *ᵣ (N *ᵣ N *ᵣ N) = (four *ᵣ twentyseven) *ᵣ Q := by
      dsimp only [N, Q]; rw [h_27, h_9]; ac_rfl
    have hlhs_eq : (four *ᵣ (D *ᵣ D *ᵣ D)) *ᵣ V_min =
        twofiftysix *ᵣ (g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0 *ᵣ g_0) *ᵣ (I_4 *ᵣ I_4 *ᵣ I_4) *ᵣ V_min := by
      rw [hD3, h_256]; ac_rfl
    rw [← hlhs_eq, h_4D3V, h_t1, h_t2, hN4, h4N3]
    have h_cf : four = three +ᵣ one := by
      rw [h_4, h_3, h_2, left_distrib, right_distrib, one_mul]; ac_rfl
    have h_rhs_assoc : -ᵣ (twentyseven *ᵣ (alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS *ᵣ alpha_CS) *ᵣ (I_3 *ᵣ I_3 *ᵣ I_3 *ᵣ I_3)) =
        -ᵣ (twentyseven *ᵣ Q) := by
      dsimp only [Q]; ac_rfl
    rw [h_rhs_assoc, h_cf, right_distrib three one twentyseven, one_mul, right_distrib (three *ᵣ twentyseven) twentyseven Q]
    rw [sub_eq_add_neg, r_neg_add_rev, ← add_assoc, add_neg, zero_add]
  have h_two_pos : zero <ᵣ two := by rw [h_2]; exact r_pos_add_one one zero_lt_one
  have h_three_pos : zero <ᵣ three := by rw [h_3]; exact r_pos_add_one two h_two_pos
  have h_4_pos : zero <ᵣ four := by rw [h_4]; exact mul_pos two two h_two_pos h_two_pos
  have h_9_pos : zero <ᵣ nine := by rw [h_9]; exact mul_pos three three h_three_pos h_three_pos
  have h3 : zero <ᵣ gamma_eta1 := by
    have hdenom_pos : zero <ᵣ (four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_2 *ᵣ I_4) := by
      have hg2 := mul_pos g_0 g_0 h_g0 h_g0
      have h4g2 := mul_pos four (g_0 *ᵣ g_0) h_4_pos hg2
      have h4g2i2 := mul_pos _ I_2 h4g2 h_I2
      exact mul_pos _ I_4 h4g2i2 h_I4
    have hrhs_pos : zero <ᵣ (nine *ᵣ (alpha_CS *ᵣ alpha_CS) *ᵣ (I_3 *ᵣ I_3)) := by
      have ha2 := mul_pos alpha_CS alpha_CS h_acs h_acs
      have hi32 := mul_pos I_3 I_3 h_I3 h_I3
      exact mul_pos _ (I_3 *ᵣ I_3) (mul_pos nine (alpha_CS *ᵣ alpha_CS) h_9_pos ha2) hi32
    rw [← h_gamma1] at hrhs_pos
    exact lt_of_mul_pos_left (four *ᵣ (g_0 *ᵣ g_0) *ᵣ I_2 *ᵣ I_4) gamma_eta1 hdenom_pos hrhs_pos
  refine ⟨h1, h2, h3, ?_⟩
  intro R_1 R_2 N_1 N_2 geff_1 geff_2 Om1_sq Om2_sq hR1 hR2 hN1 hN2 hg1 hg2 hOm1 hOm2
  have h_om_common : ∀ (R_x N_x geff_x Om_sq : R), zero <ᵣ R_x →
      N_x *ᵣ a_bar = four *ᵣ pi *ᵣ (R_x *ᵣ R_x) →
      geff_x = N_x *ᵣ gamma_eta1 →
      four *ᵣ (R_x *ᵣ R_x) *ᵣ Om_sq = (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ geff_x →
      a_bar *ᵣ Om_sq = pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ gamma_eta1 := by
    intro R_x N_x geff_x Om_sq hRx hNx hgx hOx
    have h4Rx_ne : (four *ᵣ (R_x *ᵣ R_x)) ≠ zero :=
      ne_zero_of_pos _ (mul_pos four (R_x *ᵣ R_x) h_4_pos (mul_pos R_x R_x hRx hRx))
    have hmul : (four *ᵣ (R_x *ᵣ R_x)) *ᵣ (a_bar *ᵣ Om_sq) =
        (four *ᵣ (R_x *ᵣ R_x)) *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ gamma_eta1) := by
      calc (four *ᵣ (R_x *ᵣ R_x)) *ᵣ (a_bar *ᵣ Om_sq)
        _ = (four *ᵣ (R_x *ᵣ R_x) *ᵣ Om_sq) *ᵣ a_bar := by ac_rfl
        _ = ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ geff_x) *ᵣ a_bar := by rw [hOx]
        _ = ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ (N_x *ᵣ gamma_eta1)) *ᵣ a_bar := by rw [hgx]
        _ = (N_x *ᵣ a_bar) *ᵣ ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ gamma_eta1) := by ac_rfl
        _ = (four *ᵣ pi *ᵣ (R_x *ᵣ R_x)) *ᵣ ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ gamma_eta1) := by rw [hNx]
        _ = (four *ᵣ (R_x *ᵣ R_x)) *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (c_q *ᵣ c_q) *ᵣ gamma_eta1) := by ac_rfl
    exact mul_cancel_left (four *ᵣ (R_x *ᵣ R_x)) _ _ h4Rx_ne hmul
  have h_1 := h_om_common R_1 N_1 geff_1 Om1_sq hR1 hN1 hg1 hOm1
  have h_2c := h_om_common R_2 N_2 geff_2 Om2_sq hR2 hN2 hg2 hOm2
  rw [← h_2c] at h_1
  exact mul_cancel_left a_bar Om1_sq Om2_sq h_abar_ne h_1

/-- Theorem 4: 4-Way Coupling Closure & Dark Energy Hilbert-Space Rank Identity
    (k_BY is tree-level k_BY_corr0; corollary extends the sub-Nariai bound to k_BY_P2 <= k_BY). -/
theorem four_way_closure_and_ds_rank_identity
    (two three four eight nine sixteen twentyseven thirtytwo pi : R)
    (G_N g_s M_s v_6 alpha_GUT kappa_DBI M_gap g_gap alpha_slope c_eff gamma k_BY : R)
    (hbar Lam k_dS N_dS M_corr S_corr : R)
    (h_2 : two = one +ᵣ one)
    (h_3 : three = two +ᵣ one)
    (h_4 : four = two *ᵣ two)
    (_h_8 : eight = four *ᵣ two)
    (h_9 : nine = three *ᵣ three)
    (h_16 : sixteen = eight *ᵣ two)
    (h_27 : twentyseven = nine *ᵣ three)
    (h_32 : thirtytwo = sixteen *ᵣ two)
    (h_pi : zero <ᵣ pi)
    (h_GN : zero <ᵣ G_N)
    (h_v6_pos : zero <ᵣ v_6)
    (h_gam : zero <ᵣ gamma)
    (h_hbar : zero <ᵣ hbar)
    (h_Lam : zero <ᵣ Lam)
    (h_aslp_ne : alpha_slope ≠ zero)
    (h_einstein_10d : thirtytwo *ᵣ (pi *ᵣ pi) *ᵣ v_6 *ᵣ G_N *ᵣ (M_s *ᵣ M_s) = g_s *ᵣ g_s)
    (h_sm_gauge : two *ᵣ v_6 *ᵣ alpha_GUT *ᵣ kappa_DBI = g_s)
    (h_mgap : M_gap *ᵣ M_gap = two *ᵣ alpha_slope *ᵣ (M_s *ᵣ M_s))
    (h_ggap : g_gap *ᵣ g_gap = G_N *ᵣ (M_gap *ᵣ M_gap))
    (h_hp_lock : three *ᵣ gamma *ᵣ (g_gap *ᵣ g_gap) *ᵣ k_BY = c_eff *ᵣ alpha_slope)
    (h_kdS_lock : Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma *ᵣ k_dS = three *ᵣ pi)
    (h_Nds_rank : k_dS = N_dS *ᵣ N_dS)
    (h_Scorr_area : four *ᵣ pi *ᵣ G_N *ᵣ (M_corr *ᵣ M_corr) = S_corr *ᵣ hbar)
    (h_Scorr_kBY : pi *ᵣ gamma *ᵣ k_BY = S_corr)
    (h_nariai : nine *ᵣ Lam *ᵣ (G_N *ᵣ G_N) *ᵣ (M_corr *ᵣ M_corr) <ᵣ one) :
    (sixteen *ᵣ (pi *ᵣ pi) *ᵣ G_N *ᵣ (M_s *ᵣ M_s) = g_s *ᵣ alpha_GUT *ᵣ kappa_DBI) ∧
    (three *ᵣ gamma *ᵣ g_s *ᵣ alpha_GUT *ᵣ kappa_DBI *ᵣ k_BY = eight *ᵣ (pi *ᵣ pi) *ᵣ c_eff) ∧
    (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma *ᵣ (N_dS *ᵣ N_dS) = three *ᵣ pi) ∧
    (twentyseven *ᵣ pi *ᵣ k_BY <ᵣ four *ᵣ (N_dS *ᵣ N_dS)) ∧
    (∀ k_BY_P2 : R, k_BY_P2 ≤ᵣ k_BY → twentyseven *ᵣ pi *ᵣ k_BY_P2 <ᵣ four *ᵣ (N_dS *ᵣ N_dS)) := by
  have h_2_pos : zero <ᵣ two := by rw [h_2]; exact r_pos_add_one one zero_lt_one
  have h_3_pos : zero <ᵣ three := by rw [h_3]; exact r_pos_add_one two h_2_pos
  have h_4_pos : zero <ᵣ four := by rw [h_4]; exact mul_pos two two h_2_pos h_2_pos
  have h_2v6_ne : (two *ᵣ v_6) ≠ zero := ne_zero_of_pos _ (mul_pos two v_6 h_2_pos h_v6_pos)
  have h1 : sixteen *ᵣ (pi *ᵣ pi) *ᵣ G_N *ᵣ (M_s *ᵣ M_s) = g_s *ᵣ alpha_GUT *ᵣ kappa_DBI := by
    have hmul : (two *ᵣ v_6) *ᵣ (sixteen *ᵣ (pi *ᵣ pi) *ᵣ G_N *ᵣ (M_s *ᵣ M_s)) =
        (two *ᵣ v_6) *ᵣ (g_s *ᵣ alpha_GUT *ᵣ kappa_DBI) := by
      calc (two *ᵣ v_6) *ᵣ (sixteen *ᵣ (pi *ᵣ pi) *ᵣ G_N *ᵣ (M_s *ᵣ M_s))
        _ = (sixteen *ᵣ two) *ᵣ (pi *ᵣ pi) *ᵣ v_6 *ᵣ G_N *ᵣ (M_s *ᵣ M_s) := by ac_rfl
        _ = thirtytwo *ᵣ (pi *ᵣ pi) *ᵣ v_6 *ᵣ G_N *ᵣ (M_s *ᵣ M_s) := by rw [← h_32]
        _ = g_s *ᵣ g_s := h_einstein_10d
        _ = g_s *ᵣ (two *ᵣ v_6 *ᵣ alpha_GUT *ᵣ kappa_DBI) := by rw [← h_sm_gauge]
        _ = (two *ᵣ v_6) *ᵣ (g_s *ᵣ alpha_GUT *ᵣ kappa_DBI) := by ac_rfl
    exact mul_cancel_left (two *ᵣ v_6) _ _ h_2v6_ne hmul
  have h2 : three *ᵣ gamma *ᵣ g_s *ᵣ alpha_GUT *ᵣ kappa_DBI *ᵣ k_BY = eight *ᵣ (pi *ᵣ pi) *ᵣ c_eff := by
    have hmul : alpha_slope *ᵣ (three *ᵣ gamma *ᵣ g_s *ᵣ alpha_GUT *ᵣ kappa_DBI *ᵣ k_BY) =
        alpha_slope *ᵣ (eight *ᵣ (pi *ᵣ pi) *ᵣ c_eff) := by
      calc alpha_slope *ᵣ (three *ᵣ gamma *ᵣ g_s *ᵣ alpha_GUT *ᵣ kappa_DBI *ᵣ k_BY)
        _ = three *ᵣ gamma *ᵣ (alpha_slope *ᵣ (g_s *ᵣ alpha_GUT *ᵣ kappa_DBI)) *ᵣ k_BY := by ac_rfl
        _ = three *ᵣ gamma *ᵣ (alpha_slope *ᵣ (sixteen *ᵣ (pi *ᵣ pi) *ᵣ G_N *ᵣ (M_s *ᵣ M_s))) *ᵣ k_BY := by rw [← h1]
        _ = (eight *ᵣ (pi *ᵣ pi)) *ᵣ (three *ᵣ gamma *ᵣ (G_N *ᵣ (two *ᵣ alpha_slope *ᵣ (M_s *ᵣ M_s))) *ᵣ k_BY) := by
              rw [h_16]; ac_rfl
        _ = (eight *ᵣ (pi *ᵣ pi)) *ᵣ (three *ᵣ gamma *ᵣ (g_gap *ᵣ g_gap) *ᵣ k_BY) := by rw [← h_mgap, ← h_ggap]
        _ = (eight *ᵣ (pi *ᵣ pi)) *ᵣ (c_eff *ᵣ alpha_slope) := by rw [h_hp_lock]
        _ = alpha_slope *ᵣ (eight *ᵣ (pi *ᵣ pi) *ᵣ c_eff) := by ac_rfl
    exact mul_cancel_left alpha_slope _ _ h_aslp_ne hmul
  have h3 : Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma *ᵣ (N_dS *ᵣ N_dS) = three *ᵣ pi := by
    rw [← h_Nds_rank]; exact h_kdS_lock
  have h4 : twentyseven *ᵣ pi *ᵣ k_BY <ᵣ four *ᵣ (N_dS *ᵣ N_dS) := by
    have h_LG : zero <ᵣ (Lam *ᵣ G_N) := mul_pos Lam G_N h_Lam h_GN
    have h_LGh : zero <ᵣ (Lam *ᵣ G_N *ᵣ hbar) := mul_pos (Lam *ᵣ G_N) hbar h_LG h_hbar
    have h_LGhg_pos : zero <ᵣ (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) :=
      mul_pos (Lam *ᵣ G_N *ᵣ hbar) gamma h_LGh h_gam
    have h_43 : zero <ᵣ (four *ᵣ three) := mul_pos four three h_4_pos h_3_pos
    have h_43pi_pos : zero <ᵣ (four *ᵣ three *ᵣ pi) := mul_pos (four *ᵣ three) pi h_43 h_pi
    have h_cmp : (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) *ᵣ (twentyseven *ᵣ pi *ᵣ k_BY) <ᵣ
        (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) *ᵣ (four *ᵣ (N_dS *ᵣ N_dS)) := by
      have hl : (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) *ᵣ (twentyseven *ᵣ pi *ᵣ k_BY) =
          (four *ᵣ three *ᵣ pi) *ᵣ (nine *ᵣ Lam *ᵣ (G_N *ᵣ G_N) *ᵣ (M_corr *ᵣ M_corr)) := by
        calc (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) *ᵣ (twentyseven *ᵣ pi *ᵣ k_BY)
          _ = twentyseven *ᵣ Lam *ᵣ G_N *ᵣ hbar *ᵣ (pi *ᵣ gamma *ᵣ k_BY) := by ac_rfl
          _ = twentyseven *ᵣ Lam *ᵣ G_N *ᵣ (S_corr *ᵣ hbar) := by rw [h_Scorr_kBY]; ac_rfl
          _ = twentyseven *ᵣ Lam *ᵣ G_N *ᵣ (four *ᵣ pi *ᵣ G_N *ᵣ (M_corr *ᵣ M_corr)) := by rw [h_Scorr_area]
          _ = (four *ᵣ (nine *ᵣ three) *ᵣ pi) *ᵣ (Lam *ᵣ (G_N *ᵣ G_N) *ᵣ (M_corr *ᵣ M_corr)) := by
                rw [h_27]; ac_rfl
          _ = (four *ᵣ three *ᵣ pi) *ᵣ (nine *ᵣ Lam *ᵣ (G_N *ᵣ G_N) *ᵣ (M_corr *ᵣ M_corr)) := by ac_rfl
      have hr : (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) *ᵣ (four *ᵣ (N_dS *ᵣ N_dS)) =
          (four *ᵣ three *ᵣ pi) *ᵣ one := by
        calc (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) *ᵣ (four *ᵣ (N_dS *ᵣ N_dS))
          _ = four *ᵣ (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma *ᵣ (N_dS *ᵣ N_dS)) := by ac_rfl
          _ = four *ᵣ (three *ᵣ pi) := by rw [h3]
          _ = (four *ᵣ three *ᵣ pi) *ᵣ one := by rw [mul_one]; ac_rfl
      rw [hl, hr]
      exact r_mul_lt_left _ one (four *ᵣ three *ᵣ pi) h_43pi_pos h_nariai
    exact r_lt_cancel_pos_left (twentyseven *ᵣ pi *ᵣ k_BY) (four *ᵣ (N_dS *ᵣ N_dS))
      (Lam *ᵣ G_N *ᵣ hbar *ᵣ gamma) h_LGhg_pos h_cmp
  have h5 : ∀ k_BY_P2 : R, k_BY_P2 ≤ᵣ k_BY → twentyseven *ᵣ pi *ᵣ k_BY_P2 <ᵣ four *ᵣ (N_dS *ᵣ N_dS) := by
    intro k_BY_P2 hk_le
    have h9_pos : zero <ᵣ nine := by rw [h_9]; exact mul_pos three three h_3_pos h_3_pos
    have h27_pos : zero <ᵣ twentyseven := by rw [h_27]; exact mul_pos nine three h9_pos h_3_pos
    have h27pi_nonneg : zero ≤ᵣ (twentyseven *ᵣ pi) := le_of_lt _ _ (mul_pos twentyseven pi h27_pos h_pi)
    have hdiff : zero ≤ᵣ ((twentyseven *ᵣ pi) *ᵣ (k_BY -ᵣ k_BY_P2)) :=
      mul_nonneg (twentyseven *ᵣ pi) (k_BY -ᵣ k_BY_P2) h27pi_nonneg (sub_nonneg_of_le k_BY_P2 k_BY hk_le)
    have heq : (twentyseven *ᵣ pi) *ᵣ (k_BY -ᵣ k_BY_P2) =
        (twentyseven *ᵣ pi *ᵣ k_BY) -ᵣ (twentyseven *ᵣ pi *ᵣ k_BY_P2) := by
      rw [sub_eq_add_neg, left_distrib, mul_neg, ← sub_eq_add_neg]
    rw [heq] at hdiff
    exact lt_of_le_of_lt _ _ _ (le_of_sub_nonneg _ _ hdiff) h4
  exact ⟨h1, h2, h3, h4, h5⟩

/-- Theorem 5: De Sitter GSL (including non-increasing bulk matter entropy Sb_2 <= Sb_1)
    Forbids Phantom Dark Energy (w < -1). -/
theorem ds_gsl_forbids_phantom_dark_energy
    (three pi G hbar gamma Lam_1 Lam_2 S_1 S_2 k_1 k_2 : R)
    (h_G : zero <ᵣ G)
    (h_hbar : zero <ᵣ hbar)
    (h_gam : zero <ᵣ gamma)
    (h_Lam2 : zero <ᵣ Lam_2)
    (h_S1_pos : zero <ᵣ S_1)
    (h_S1 : Lam_1 *ᵣ G *ᵣ hbar *ᵣ S_1 = three *ᵣ pi)
    (h_S2 : Lam_2 *ᵣ G *ᵣ hbar *ᵣ S_2 = three *ᵣ pi)
    (h_k1 : S_1 = gamma *ᵣ k_1)
    (h_k2 : S_2 = gamma *ᵣ k_2) :
    (∀ Sb_1 Sb_2 : R,
      Sb_2 ≤ᵣ Sb_1 →
      (S_1 +ᵣ Sb_1) ≤ᵣ (S_2 +ᵣ Sb_2) →
      (Lam_2 ≤ᵣ Lam_1 ∧ k_1 ≤ᵣ k_2)) ∧
    (Lam_1 <ᵣ Lam_2 → S_2 <ᵣ S_1) := by
  have h_Gh_pos : zero <ᵣ (G *ᵣ hbar) := mul_pos G hbar h_G h_hbar
  have h_eq : (G *ᵣ hbar) *ᵣ (Lam_1 *ᵣ S_1) = (G *ᵣ hbar) *ᵣ (Lam_2 *ᵣ S_2) := by
    calc (G *ᵣ hbar) *ᵣ (Lam_1 *ᵣ S_1)
      _ = Lam_1 *ᵣ G *ᵣ hbar *ᵣ S_1 := by ac_rfl
      _ = three *ᵣ pi := h_S1
      _ = Lam_2 *ᵣ G *ᵣ hbar *ᵣ S_2 := h_S2.symm
      _ = (G *ᵣ hbar) *ᵣ (Lam_2 *ᵣ S_2) := by ac_rfl
  have h_LS : Lam_1 *ᵣ S_1 = Lam_2 *ᵣ S_2 :=
    mul_cancel_left (G *ᵣ hbar) (Lam_1 *ᵣ S_1) (Lam_2 *ᵣ S_2) (ne_zero_of_pos _ h_Gh_pos) h_eq
  refine ⟨?_, ?_⟩
  · intro Sb_1 Sb_2 h_Sb h_gen
    have h_gsl : S_1 ≤ᵣ S_2 := by
      rcases le_total_lt S_1 S_2 with hle | hS_gt
      · exact hle
      · have hS_pos : zero <ᵣ (S_1 -ᵣ S_2) := sub_pos_of_lt S_2 S_1 hS_gt
        have hSb_nn : zero ≤ᵣ (Sb_1 -ᵣ Sb_2) := sub_nonneg_of_le Sb_2 Sb_1 h_Sb
        have hsum_pos : zero <ᵣ ((S_1 -ᵣ S_2) +ᵣ (Sb_1 -ᵣ Sb_2)) := by
          have hlt0 : zero <ᵣ ((S_1 -ᵣ S_2) +ᵣ zero) := by rw [add_zero]; exact hS_pos
          exact lt_of_lt_of_le _ _ _ hlt0 (add_le_add (S_1 -ᵣ S_2) (S_1 -ᵣ S_2) zero (Sb_1 -ᵣ Sb_2) (le_refl _) hSb_nn)
        have heq_sub : ((S_1 -ᵣ S_2) +ᵣ (Sb_1 -ᵣ Sb_2)) = ((S_1 +ᵣ Sb_1) -ᵣ (S_2 +ᵣ Sb_2)) := by
          rw [sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg, r_neg_add_rev]
          ac_rfl
        rw [heq_sub] at hsum_pos
        exact False.elim (not_lt_of_le _ _ h_gen (lt_of_sub_pos _ _ hsum_pos))
    have h_k : k_1 ≤ᵣ k_2 := by
      have hk_le : (gamma *ᵣ k_1) ≤ᵣ (gamma *ᵣ k_2) := by
        rw [← h_k1, ← h_k2]; exact h_gsl
      exact r_le_cancel_pos_left k_1 k_2 gamma h_gam hk_le
    have h_Lam_le : Lam_2 ≤ᵣ Lam_1 := by
      rcases le_total_lt Lam_2 Lam_1 with hle | hgt
      · exact hle
      · have h_L1S1_lt : (Lam_1 *ᵣ S_1) <ᵣ (Lam_2 *ᵣ S_1) := by
          have hl := r_mul_lt_left Lam_1 Lam_2 S_1 h_S1_pos hgt
          rw [mul_comm S_1 Lam_1, mul_comm S_1 Lam_2] at hl; exact hl
        have h_L2S1_le : (Lam_2 *ᵣ S_1) ≤ᵣ (Lam_2 *ᵣ S_2) := by
          have hs := sub_nonneg_of_le S_1 S_2 h_gsl
          have hm := mul_nonneg Lam_2 (S_2 -ᵣ S_1) (le_of_lt _ _ h_Lam2) hs
          have heq : Lam_2 *ᵣ (S_2 -ᵣ S_1) = (Lam_2 *ᵣ S_2) -ᵣ (Lam_2 *ᵣ S_1) := by
            rw [sub_eq_add_neg, left_distrib, mul_neg, ← sub_eq_add_neg]
          rw [heq] at hm
          exact le_of_sub_nonneg _ _ hm
        have h_strict : (Lam_1 *ᵣ S_1) <ᵣ (Lam_1 *ᵣ S_1) := by
          have h1 := lt_of_lt_of_le (Lam_1 *ᵣ S_1) (Lam_2 *ᵣ S_1) (Lam_2 *ᵣ S_2) h_L1S1_lt h_L2S1_le
          rw [← h_LS] at h1
          exact h1
        exact False.elim (not_lt_of_le _ _ (le_refl _) h_strict)
    exact ⟨h_Lam_le, h_k⟩
  · intro h_phantom
    rcases le_total_lt S_1 S_2 with hle | hgt
    · have h_L1S1_lt : (Lam_1 *ᵣ S_1) <ᵣ (Lam_2 *ᵣ S_1) := by
        have hl := r_mul_lt_left Lam_1 Lam_2 S_1 h_S1_pos h_phantom
        rw [mul_comm S_1 Lam_1, mul_comm S_1 Lam_2] at hl; exact hl
      have h_L2S1_le : (Lam_2 *ᵣ S_1) ≤ᵣ (Lam_2 *ᵣ S_2) := by
        have hs := sub_nonneg_of_le S_1 S_2 hle
        have hm := mul_nonneg Lam_2 (S_2 -ᵣ S_1) (le_of_lt _ _ h_Lam2) hs
        have heq : Lam_2 *ᵣ (S_2 -ᵣ S_1) = (Lam_2 *ᵣ S_2) -ᵣ (Lam_2 *ᵣ S_1) := by
          rw [sub_eq_add_neg, left_distrib, mul_neg, ← sub_eq_add_neg]
        rw [heq] at hm
        exact le_of_sub_nonneg _ _ hm
      have h_lt_self : (Lam_1 *ᵣ S_1) <ᵣ (Lam_1 *ᵣ S_1) := by
        have h1 := lt_of_lt_of_le (Lam_1 *ᵣ S_1) (Lam_2 *ᵣ S_1) (Lam_2 *ᵣ S_2) h_L1S1_lt h_L2S1_le
        rw [← h_LS] at h1
        exact h1
      exact False.elim (not_lt_of_le _ _ (le_refl _) h_lt_self)
    · exact hgt

end Pillar2Theorems

end Wave10Pillar2MasterAction

#print axioms Wave10Pillar2MasterAction.susy_calibration_3gen_existence
#print axioms Wave10Pillar2MasterAction.susy_calibration_3gen_int_witness
#print axioms Wave10Pillar2MasterAction.higgs_stack_bc_susy_breaking_obstruction
#print axioms Wave10Pillar2MasterAction.matrix_ym_corner_stiffness_radius_invariance
#print axioms Wave10Pillar2MasterAction.four_way_closure_and_ds_rank_identity
#print axioms Wave10Pillar2MasterAction.ds_gsl_forbids_phantom_dark_energy
