namespace BridgeADsP2P4

class AssocRingOps (A : Type u) where
  zero : A
  one : A
  add : A → A → A
  neg : A → A
  sub : A → A → A
  mul : A → A → A
  add_assoc : ∀ a b c : A, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : A, add a b = add b a
  add_zero : ∀ a : A, add a zero = a
  zero_add : ∀ a : A, add zero a = a
  add_neg : ∀ a : A, add a (neg a) = zero
  sub_eq_add_neg : ∀ a b : A, sub a b = add a (neg b)
  mul_assoc : ∀ a b c : A, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a : A, mul one a = a
  mul_one : ∀ a : A, mul a one = a
  zero_mul : ∀ a : A, mul zero a = zero
  mul_zero : ∀ a : A, mul a zero = zero
  left_distrib : ∀ a b c : A, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : A, mul (add a b) c = add (mul a c) (mul b c)
  neg_mul : ∀ a b : A, mul (neg a) b = neg (mul a b)
  mul_neg : ∀ a b : A, mul a (neg b) = neg (mul a b)

instance : AssocRingOps Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  sub := (· - ·)
  mul := (· * ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  add_zero := Int.add_zero
  zero_add := Int.zero_add
  add_neg := Int.add_right_neg
  sub_eq_add_neg := fun _ _ => Int.sub_eq_add_neg
  mul_assoc := Int.mul_assoc
  one_mul := Int.one_mul
  mul_one := Int.mul_one
  zero_mul := Int.zero_mul
  mul_zero := Int.mul_zero
  left_distrib := Int.mul_add
  right_distrib := Int.add_mul
  neg_mul := Int.neg_mul
  mul_neg := Int.mul_neg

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
  add_le_add : ∀ a b c d : R, le a b → le c d → le (add a c) (add b d)
  add_lt_add_left : ∀ a b c : R, lt a b → lt (add c a) (add c b)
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
  add_le_add := fun _ _ _ _ => Int.add_le_add
  add_lt_add_left := fun _ _ _ h => by omega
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

section NonCommOperatorAlgebra

variable {A : Type u} [AssocRingOps A]

open AssocRingOps

local infixl:65 " +ₐ " => add
local infixl:65 " -ₐ " => sub
local infixl:70 " *ₐ " => mul
local prefix:75 "-ₐ " => neg

local instance : Std.Associative (add : A → A → A) := ⟨add_assoc⟩
local instance : Std.Commutative (add : A → A → A) := ⟨add_comm⟩
local instance : Std.Associative (mul : A → A → A) := ⟨mul_assoc⟩

def comm (a b : A) : A := (a *ₐ b) -ₐ (b *ₐ a)

def defect (P x y : A) : A :=
  comm ((P *ₐ x) *ₐ P) ((P *ₐ y) *ₐ P) -ₐ ((P *ₐ comm x y) *ₐ P)

private theorem neg_zero_eq : (-ₐ (zero : A)) = zero := by
  have h := add_neg (zero : A)
  rw [zero_add] at h
  exact h

private theorem neg_neg_eq (a : A) : (-ₐ (-ₐ a)) = a := by
  have h : (-ₐ a +ₐ (-ₐ (-ₐ a))) = (-ₐ a +ₐ a) := by
    rw [add_neg, add_comm (-ₐ a) a, add_neg]
  have h1 : (a +ₐ (-ₐ a +ₐ (-ₐ (-ₐ a)))) = (a +ₐ (-ₐ a +ₐ a)) := by rw [h]
  rw [← add_assoc, add_neg, zero_add, ← add_assoc, add_neg, zero_add] at h1
  exact h1

private theorem neg_add_rev (a b : A) : (-ₐ (a +ₐ b)) = ((-ₐ a) +ₐ (-ₐ b)) := by
  have hsum : (a +ₐ b) +ₐ ((-ₐ a) +ₐ (-ₐ b)) = zero := by
    have hre : (a +ₐ b) +ₐ ((-ₐ a) +ₐ (-ₐ b)) = (a +ₐ (-ₐ a)) +ₐ (b +ₐ (-ₐ b)) := by ac_rfl
    rw [hre, add_neg, add_neg, add_zero]
  have h1 : (-ₐ (a +ₐ b)) +ₐ ((a +ₐ b) +ₐ ((-ₐ a) +ₐ (-ₐ b))) = (-ₐ (a +ₐ b)) +ₐ zero := by
    rw [hsum]
  rw [← add_assoc, add_comm (-ₐ (a +ₐ b)) (a +ₐ b), add_neg, zero_add, add_zero] at h1
  exact h1.symm

private theorem neg_sub_eq (a b : A) : (-ₐ (a -ₐ b)) = (b -ₐ a) := by
  rw [sub_eq_add_neg, neg_add_rev, neg_neg_eq, add_comm, ← sub_eq_add_neg]

private theorem proj_comp_term (P x y : A) (hP2 : (P *ₐ P) = P) :
    (((P *ₐ x) *ₐ P) *ₐ ((P *ₐ y) *ₐ P)) = (((P *ₐ x) *ₐ P) *ₐ (y *ₐ P)) := by
  calc (((P *ₐ x) *ₐ P) *ₐ ((P *ₐ y) *ₐ P))
    _ = (((P *ₐ x) *ₐ (P *ₐ P)) *ₐ (y *ₐ P)) := by ac_rfl
    _ = (((P *ₐ x) *ₐ P) *ₐ (y *ₐ P)) := by rw [hP2]

private theorem prop3_compression_identity
    (P x y : A)
    (hP2 : P *ₐ P = P) :
    defect P x y =
      ((-ₐ (((P *ₐ x) *ₐ (one -ₐ P)) *ₐ (y *ₐ P))) +ₐ
        (((P *ₐ y) *ₐ (one -ₐ P)) *ₐ (x *ₐ P))) := by
  unfold defect comm
  rw [proj_comp_term P x y hP2, proj_comp_term P y x hP2]
  have hsplit : ∀ a b : A,
      ((P *ₐ a) *ₐ (one -ₐ P)) *ₐ (b *ₐ P) =
        ((P *ₐ (a *ₐ b)) *ₐ P) -ₐ (((P *ₐ a) *ₐ P) *ₐ (b *ₐ P)) := by
    intro a b
    rw [sub_eq_add_neg one P, left_distrib, mul_one, mul_neg, right_distrib, neg_mul, ← sub_eq_add_neg]
    have hl : ((P *ₐ a) *ₐ (b *ₐ P)) = ((P *ₐ (a *ₐ b)) *ₐ P) := by ac_rfl
    rw [hl]
  rw [hsplit x y, hsplit y x, neg_sub_eq]
  rw [sub_eq_add_neg (x *ₐ y) (y *ₐ x), left_distrib, right_distrib, mul_neg, neg_mul]
  rw [sub_eq_add_neg, sub_eq_add_neg, neg_add_rev, neg_neg_eq]
  rw [sub_eq_add_neg, sub_eq_add_neg]
  ac_rfl

private theorem complement_product_split (P_ge0 P_Nar : A) :
    (one -ₐ (P_ge0 *ₐ P_Nar)) = ((one -ₐ P_ge0) +ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) := by
  rw [sub_eq_add_neg one P_Nar, left_distrib, mul_one, mul_neg]
  rw [sub_eq_add_neg one P_ge0, sub_eq_add_neg one (P_ge0 *ₐ P_Nar)]
  calc (one +ₐ (-ₐ (P_ge0 *ₐ P_Nar)))
    _ = ((one +ₐ zero) +ₐ (-ₐ (P_ge0 *ₐ P_Nar))) := by rw [add_zero]
    _ = ((one +ₐ ((-ₐ P_ge0) +ₐ P_ge0)) +ₐ (-ₐ (P_ge0 *ₐ P_Nar))) := by
          rw [add_comm (-ₐ P_ge0) P_ge0, add_neg]
    _ = ((one +ₐ (-ₐ P_ge0)) +ₐ (P_ge0 +ₐ (-ₐ (P_ge0 *ₐ P_Nar)))) := by ac_rfl

/-- SdS double-cutoff covariance with clock floor `P_ge0`, Nariai mass ceiling `P_Nar`,
    and covariant energy cutoff `P_cov` commuting with boosts `Kx, Ky`. -/
theorem sds_double_cutoff_nariai_covariance
    (P_cov P_ge0 P_Nar P_uni Kx Ky : A)
    (hP : P_uni = (P_cov *ₐ P_ge0) *ₐ P_Nar)
    (hPc2 : P_cov *ₐ P_cov = P_cov)
    (hPg2 : P_ge0 *ₐ P_ge0 = P_ge0)
    (hPn2 : P_Nar *ₐ P_Nar = P_Nar)
    (hPc_g : P_cov *ₐ P_ge0 = P_ge0 *ₐ P_cov)
    (hPc_n : P_cov *ₐ P_Nar = P_Nar *ₐ P_cov)
    (hPg_n : P_ge0 *ₐ P_Nar = P_Nar *ₐ P_ge0)
    (hPc_x : P_cov *ₐ Kx = Kx *ₐ P_cov)
    (hPc_y : P_cov *ₐ Ky = Ky *ₐ P_cov) :
    (defect P_uni Kx Ky =
      (((-ₐ (((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni))) +ₐ
         (((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni))) +ₐ
       ((-ₐ (((P_uni *ₐ Kx) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Ky *ₐ P_uni))) +ₐ
         (((P_uni *ₐ Ky) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Kx *ₐ P_uni))))) ∧
    ((P_cov *ₐ P_ge0) *ₐ P_Nar = P_cov *ₐ P_ge0 →
      defect P_uni Kx Ky =
        ((-ₐ (((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni))) +ₐ
          (((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni)))) ∧
    (∀ V : A,
      ((one -ₐ P_ge0) *ₐ (Kx *ₐ (P_uni *ₐ V))) = zero →
      ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P_uni *ₐ V))) = zero →
      ((one -ₐ P_Nar) *ₐ (Kx *ₐ (P_uni *ₐ V))) = zero →
      ((one -ₐ P_Nar) *ₐ (Ky *ₐ (P_uni *ₐ V))) = zero →
      (defect P_uni Kx Ky *ₐ V) = zero) := by
  have hPbox2 : (P_ge0 *ₐ P_Nar) *ₐ (P_ge0 *ₐ P_Nar) = (P_ge0 *ₐ P_Nar) := by
    calc ((P_ge0 *ₐ P_Nar) *ₐ (P_ge0 *ₐ P_Nar))
      _ = (P_ge0 *ₐ ((P_Nar *ₐ P_ge0) *ₐ P_Nar)) := by ac_rfl
      _ = (P_ge0 *ₐ ((P_ge0 *ₐ P_Nar) *ₐ P_Nar)) := by rw [← hPg_n]
      _ = ((P_ge0 *ₐ P_ge0) *ₐ (P_Nar *ₐ P_Nar)) := by ac_rfl
      _ = (P_ge0 *ₐ P_Nar) := by rw [hPg2, hPn2]
  have hPc_box : P_cov *ₐ (P_ge0 *ₐ P_Nar) = (P_ge0 *ₐ P_Nar) *ₐ P_cov := by
    calc (P_cov *ₐ (P_ge0 *ₐ P_Nar))
      _ = ((P_cov *ₐ P_ge0) *ₐ P_Nar) := by ac_rfl
      _ = ((P_ge0 *ₐ P_cov) *ₐ P_Nar) := by rw [hPc_g]
      _ = (P_ge0 *ₐ (P_cov *ₐ P_Nar)) := by ac_rfl
      _ = (P_ge0 *ₐ (P_Nar *ₐ P_cov)) := by rw [hPc_n]
      _ = ((P_ge0 *ₐ P_Nar) *ₐ P_cov) := by ac_rfl
  have hPuni_eq : P_uni = P_cov *ₐ (P_ge0 *ₐ P_Nar) := by rw [hP]; ac_rfl
  have hPuni2 : P_uni *ₐ P_uni = P_uni := by
    rw [hPuni_eq]
    calc ((P_cov *ₐ (P_ge0 *ₐ P_Nar)) *ₐ (P_cov *ₐ (P_ge0 *ₐ P_Nar)))
      _ = (P_cov *ₐ (((P_ge0 *ₐ P_Nar) *ₐ P_cov) *ₐ (P_ge0 *ₐ P_Nar))) := by ac_rfl
      _ = (P_cov *ₐ ((P_cov *ₐ (P_ge0 *ₐ P_Nar)) *ₐ (P_ge0 *ₐ P_Nar))) := by rw [← hPc_box]
      _ = ((P_cov *ₐ P_cov) *ₐ ((P_ge0 *ₐ P_Nar) *ₐ (P_ge0 *ₐ P_Nar))) := by ac_rfl
      _ = (P_cov *ₐ (P_ge0 *ₐ P_Nar)) := by rw [hPc2, hPbox2]
  have hdrop : ∀ z : A, (P_cov *ₐ z = z *ₐ P_cov) →
      ((P_uni *ₐ z) *ₐ (one -ₐ P_uni)) =
        (((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) +ₐ ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar)))) := by
    intro z hPcz
    have hP_right : (P_uni *ₐ z) *ₐ P_uni = (P_uni *ₐ z) *ₐ (P_ge0 *ₐ P_Nar) := by
      calc ((P_uni *ₐ z) *ₐ P_uni)
        _ = (((P_cov *ₐ (P_ge0 *ₐ P_Nar)) *ₐ (z *ₐ P_cov)) *ₐ (P_ge0 *ₐ P_Nar)) := by
              rw [hPuni_eq]; ac_rfl
        _ = (((P_cov *ₐ (P_ge0 *ₐ P_Nar)) *ₐ (P_cov *ₐ z)) *ₐ (P_ge0 *ₐ P_Nar)) := by rw [← hPcz]
        _ = (((P_cov *ₐ ((P_ge0 *ₐ P_Nar) *ₐ P_cov)) *ₐ z) *ₐ (P_ge0 *ₐ P_Nar)) := by ac_rfl
        _ = (((P_cov *ₐ (P_cov *ₐ (P_ge0 *ₐ P_Nar))) *ₐ z) *ₐ (P_ge0 *ₐ P_Nar)) := by rw [← hPc_box]
        _ = ((((P_cov *ₐ P_cov) *ₐ (P_ge0 *ₐ P_Nar)) *ₐ z) *ₐ (P_ge0 *ₐ P_Nar)) := by ac_rfl
        _ = ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ P_Nar)) := by rw [hPc2, ← hPuni_eq]
    calc ((P_uni *ₐ z) *ₐ (one -ₐ P_uni))
      _ = ((P_uni *ₐ z) +ₐ (-ₐ ((P_uni *ₐ z) *ₐ P_uni))) := by
            rw [sub_eq_add_neg one P_uni, left_distrib, mul_one, mul_neg]
      _ = ((P_uni *ₐ z) +ₐ (-ₐ ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ P_Nar)))) := by rw [hP_right]
      _ = ((P_uni *ₐ z) *ₐ (one -ₐ (P_ge0 *ₐ P_Nar))) := by
            rw [sub_eq_add_neg one (P_ge0 *ₐ P_Nar), left_distrib, mul_one, mul_neg]
      _ = ((P_uni *ₐ z) *ₐ ((one -ₐ P_ge0) +ₐ (P_ge0 *ₐ (one -ₐ P_Nar)))) := by
            rw [complement_product_split]
      _ = (((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) +ₐ ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar)))) := by
            rw [left_distrib]
  have hdecomp : defect P_uni Kx Ky =
      (((-ₐ (((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni))) +ₐ
         (((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni))) +ₐ
       ((-ₐ (((P_uni *ₐ Kx) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Ky *ₐ P_uni))) +ₐ
         (((P_uni *ₐ Ky) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Kx *ₐ P_uni)))) := by
    rw [prop3_compression_identity P_uni Kx Ky hPuni2, hdrop Kx hPc_x, hdrop Ky hPc_y]
    rw [right_distrib, right_distrib, neg_add_rev]
    ac_rfl
  refine ⟨hdecomp, ?_, ?_⟩
  · intro hSub
    have hP' : P_uni = P_cov *ₐ P_ge0 := by rw [hP, hSub]
    have hdrop' : ∀ z : A, (P_cov *ₐ z = z *ₐ P_cov) →
        ((P_uni *ₐ z) *ₐ (one -ₐ P_uni)) = ((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) := by
      intro z hPcz
      have hP_right' : (P_uni *ₐ z) *ₐ P_uni = (P_uni *ₐ z) *ₐ P_ge0 := by
        calc ((P_uni *ₐ z) *ₐ P_uni)
          _ = (((P_cov *ₐ P_ge0) *ₐ (z *ₐ P_cov)) *ₐ P_ge0) := by rw [hP']; ac_rfl
          _ = (((P_cov *ₐ P_ge0) *ₐ (P_cov *ₐ z)) *ₐ P_ge0) := by rw [← hPcz]
          _ = (((P_cov *ₐ (P_ge0 *ₐ P_cov)) *ₐ z) *ₐ P_ge0) := by ac_rfl
          _ = (((P_cov *ₐ (P_cov *ₐ P_ge0)) *ₐ z) *ₐ P_ge0) := by rw [← hPc_g]
          _ = ((((P_cov *ₐ P_cov) *ₐ P_ge0) *ₐ z) *ₐ P_ge0) := by ac_rfl
          _ = ((P_uni *ₐ z) *ₐ P_ge0) := by rw [hPc2, ← hP']
      calc ((P_uni *ₐ z) *ₐ (one -ₐ P_uni))
        _ = ((P_uni *ₐ z) +ₐ (-ₐ ((P_uni *ₐ z) *ₐ P_uni))) := by
              rw [sub_eq_add_neg one P_uni, left_distrib, mul_one, mul_neg]
        _ = ((P_uni *ₐ z) +ₐ (-ₐ ((P_uni *ₐ z) *ₐ P_ge0))) := by rw [hP_right']
        _ = ((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) := by
              rw [sub_eq_add_neg one P_ge0, left_distrib, mul_one, mul_neg]
    rw [prop3_compression_identity P_uni Kx Ky hPuni2, hdrop' Kx hPc_x, hdrop' Ky hPc_y]
  · intro V hFX hFY hCX hCY
    rw [hdecomp, right_distrib, right_distrib, right_distrib, neg_mul, neg_mul]
    have hf1 : ((((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni)) *ₐ V) = zero := by
      calc ((((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni)) *ₐ V)
        _ = ((P_uni *ₐ Kx) *ₐ ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P_uni *ₐ V)))) := by ac_rfl
        _ = ((P_uni *ₐ Kx) *ₐ zero) := by rw [hFY]
        _ = zero := mul_zero _
    have hf2 : ((((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni)) *ₐ V) = zero := by
      calc ((((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni)) *ₐ V)
        _ = ((P_uni *ₐ Ky) *ₐ ((one -ₐ P_ge0) *ₐ (Kx *ₐ (P_uni *ₐ V)))) := by ac_rfl
        _ = ((P_uni *ₐ Ky) *ₐ zero) := by rw [hFX]
        _ = zero := mul_zero _
    have hc1 : ((((P_uni *ₐ Kx) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Ky *ₐ P_uni)) *ₐ V) = zero := by
      calc ((((P_uni *ₐ Kx) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Ky *ₐ P_uni)) *ₐ V)
        _ = (((P_uni *ₐ Kx) *ₐ P_ge0) *ₐ ((one -ₐ P_Nar) *ₐ (Ky *ₐ (P_uni *ₐ V)))) := by ac_rfl
        _ = (((P_uni *ₐ Kx) *ₐ P_ge0) *ₐ zero) := by rw [hCY]
        _ = zero := mul_zero _
    have hc2 : ((((P_uni *ₐ Ky) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Kx *ₐ P_uni)) *ₐ V) = zero := by
      calc ((((P_uni *ₐ Ky) *ₐ (P_ge0 *ₐ (one -ₐ P_Nar))) *ₐ (Kx *ₐ P_uni)) *ₐ V)
        _ = (((P_uni *ₐ Ky) *ₐ P_ge0) *ₐ ((one -ₐ P_Nar) *ₐ (Kx *ₐ (P_uni *ₐ V)))) := by ac_rfl
        _ = (((P_uni *ₐ Ky) *ₐ P_ge0) *ₐ zero) := by rw [hCX]
        _ = zero := mul_zero _
    rw [hf1, hf2, hc1, hc2, neg_zero_eq, add_zero, add_zero]

end NonCommOperatorAlgebra

section OrderedDeSitterAndHP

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

def rsum : List R → R
  | [] => zero
  | x :: xs => x +ᵣ rsum xs

private theorem r_neg_neg (a : R) : (-ᵣ (-ᵣ a)) = a := by
  have h : (-ᵣ a +ᵣ (-ᵣ (-ᵣ a))) = (-ᵣ a +ᵣ a) := by
    rw [add_neg, add_comm (-ᵣ a) a, add_neg]
  have h1 : (a +ᵣ (-ᵣ a +ᵣ (-ᵣ (-ᵣ a)))) = (a +ᵣ (-ᵣ a +ᵣ a)) := by rw [h]
  rw [← add_assoc, add_neg, zero_add, ← add_assoc, add_neg, zero_add] at h1
  exact h1

private theorem r_neg_add (a b : R) : (-ᵣ (a +ᵣ b)) = ((-ᵣ a) +ᵣ (-ᵣ b)) := by
  have hsum : (a +ᵣ b) +ᵣ ((-ᵣ a) +ᵣ (-ᵣ b)) = zero := by
    have hre : (a +ᵣ b) +ᵣ ((-ᵣ a) +ᵣ (-ᵣ b)) = (a +ᵣ (-ᵣ a)) +ᵣ (b +ᵣ (-ᵣ b)) := by ac_rfl
    rw [hre, add_neg, add_neg, add_zero]
  have h1 : (-ᵣ (a +ᵣ b)) +ᵣ ((a +ᵣ b) +ᵣ ((-ᵣ a) +ᵣ (-ᵣ b))) = (-ᵣ (a +ᵣ b)) +ᵣ zero := by
    rw [hsum]
  rw [← add_assoc, add_comm (-ᵣ (a +ᵣ b)) (a +ᵣ b), add_neg, zero_add, add_zero] at h1
  exact h1.symm

private theorem r_sub_self (a : R) : (a -ᵣ a) = zero := by
  rw [sub_eq_add_neg, add_neg]

private theorem r_neg_le_zero_of_nonneg (a : R) (h : zero ≤ᵣ a) : (-ᵣ a) ≤ᵣ zero := by
  apply le_of_sub_nonneg
  rw [sub_eq_add_neg, r_neg_neg, zero_add]
  exact h

private theorem r_le_add_of_nonpos (a b : R) (hb : b ≤ᵣ zero) : (a +ᵣ b) ≤ᵣ a := by
  have h := add_le_add a a b zero (le_refl a) hb
  rw [add_zero] at h
  exact h

private theorem r_add_pos (a b : R) (ha : zero <ᵣ a) (hb : zero <ᵣ b) : zero <ᵣ (a +ᵣ b) := by
  have h := add_lt_add_left zero b a hb
  rw [add_zero] at h
  exact lt_trans zero a (a +ᵣ b) ha h

private theorem r_lt_of_add_pos_eq (a b c : R) (heq : a +ᵣ b = c) (hb : zero <ᵣ b) : a <ᵣ c := by
  have h := add_lt_add_left zero b a hb
  rw [add_zero, heq] at h
  exact h

private theorem r_mul_lt_of_pos_left (a b c : R) (hc : zero <ᵣ c) (hab : a <ᵣ b) :
    (c *ᵣ a) <ᵣ (c *ᵣ b) := by
  apply lt_of_sub_pos
  have hd : (c *ᵣ b) -ᵣ (c *ᵣ a) = c *ᵣ (b -ᵣ a) := by
    rw [sub_eq_add_neg (c *ᵣ b) (c *ᵣ a), sub_eq_add_neg b a, left_distrib, mul_neg]
  rw [hd]
  exact mul_pos c (b -ᵣ a) hc (sub_pos_of_lt a b hab)

private theorem r_mul_le_of_nonneg_left (a b c : R) (hc : zero ≤ᵣ c) (hab : a ≤ᵣ b) :
    (c *ᵣ a) ≤ᵣ (c *ᵣ b) := by
  apply le_of_sub_nonneg
  have hd : (c *ᵣ b) -ᵣ (c *ᵣ a) = c *ᵣ (b -ᵣ a) := by
    rw [sub_eq_add_neg (c *ᵣ b) (c *ᵣ a), sub_eq_add_neg b a, left_distrib, mul_neg]
  rw [hd]
  exact mul_nonneg c (b -ᵣ a) hc (sub_nonneg_of_le a b hab)

private theorem r_lt_cancel_pos_left (a b c : R) (hc : zero <ᵣ c) (hprod : (c *ᵣ a) <ᵣ (c *ᵣ b)) :
    a <ᵣ b := by
  apply lt_of_sub_pos
  apply lt_of_mul_pos_left c (b -ᵣ a) hc
  have hd : c *ᵣ (b -ᵣ a) = (c *ᵣ b) -ᵣ (c *ᵣ a) := by
    rw [sub_eq_add_neg b a, left_distrib, mul_neg, ← sub_eq_add_neg]
  rw [hd]
  exact sub_pos_of_lt (c *ᵣ a) (c *ᵣ b) hprod

private theorem rsum_map_sub {α : Type v} (f g : α → R) (xs : List α) :
    rsum (xs.map (fun x => f x -ᵣ g x)) = rsum (xs.map f) -ᵣ rsum (xs.map g) := by
  induction xs with
  | nil => simp only [List.map, rsum, r_sub_self]
  | cons a tl ih =>
    simp only [List.map, rsum, ih]
    rw [sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg, r_neg_add]
    ac_rfl

private theorem rsum_map_le {α : Type v} (f g : α → R) (xs : List α)
    (h : ∀ x, x ∈ xs → f x ≤ᵣ g x) :
    rsum (xs.map f) ≤ᵣ rsum (xs.map g) := by
  induction xs with
  | nil => simp only [List.map, rsum]; exact le_refl zero
  | cons a tl ih =>
    simp only [List.map, rsum]
    exact add_le_add _ _ _ _ (h a (List.Mem.head tl)) (ih (fun x hx => h x (List.Mem.tail a hx)))

/-- Sub-extremality of the SdS static patch metric `f(r) = 1 - 2*G*M/r - (Lam/3)*r^2`
    at the positive radial extremum `Lam * r_max^3 = 3 * G * M`. -/
theorem sds_nariai_mass_ceiling
    (Lam G M r_max two three four nine twentyseven : R)
    (h_two : two = one +ᵣ one)
    (h_three : three = two +ᵣ one)
    (h_four : four = three +ᵣ one)
    (h_nine : nine = three *ᵣ three)
    (h_27 : twentyseven = nine *ᵣ three)
    (h_Lam : zero <ᵣ Lam)
    (h_G : zero <ᵣ G)
    (h_M : zero <ᵣ M)
    (h_r : zero <ᵣ r_max)
    (h_stat : Lam *ᵣ (r_max *ᵣ r_max *ᵣ r_max) = three *ᵣ G *ᵣ M) :
    let mu := G *ᵣ M
    let P_SdS := (three *ᵣ r_max) -ᵣ ((two *ᵣ three) *ᵣ mu) -ᵣ (Lam *ᵣ (r_max *ᵣ r_max *ᵣ r_max))
    let q_quad := (r_max *ᵣ r_max) +ᵣ ((three *ᵣ mu) *ᵣ r_max) +ᵣ (nine *ᵣ (mu *ᵣ mu))
    (P_SdS = three *ᵣ (r_max -ᵣ (three *ᵣ mu))) ∧
    ((three *ᵣ mu) *ᵣ (one -ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu))) =
      (r_max -ᵣ (three *ᵣ mu)) *ᵣ Lam *ᵣ q_quad) ∧
    ((zero <ᵣ P_SdS) ↔ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu) <ᵣ one)) ∧
    ((nine *ᵣ Lam *ᵣ (mu *ᵣ mu) <ᵣ one) → (twentyseven *ᵣ Lam *ᵣ (mu *ᵣ mu) <ᵣ four)) := by
  intro mu P_SdS q_quad
  have h01 : (zero : R) <ᵣ one := @zero_lt_one R _
  have h02 : zero <ᵣ two := by rw [h_two]; exact r_add_pos one one h01 h01
  have h03 : zero <ᵣ three := by rw [h_three]; exact r_add_pos two one h02 h01
  have h09 : zero <ᵣ nine := by rw [h_nine]; exact mul_pos three three h03 h03
  have h_mu : zero <ᵣ mu := mul_pos G M h_G h_M
  have h_3mu : zero <ᵣ (three *ᵣ mu) := mul_pos three mu h03 h_mu
  have h_q : zero <ᵣ q_quad := by
    dsimp only [q_quad]
    have ht1 : zero <ᵣ (r_max *ᵣ r_max) := mul_pos r_max r_max h_r h_r
    have ht2 : zero <ᵣ ((three *ᵣ mu) *ᵣ r_max) := mul_pos (three *ᵣ mu) r_max h_3mu h_r
    have ht3 : zero <ᵣ (nine *ᵣ (mu *ᵣ mu)) := mul_pos nine (mu *ᵣ mu) h09 (mul_pos mu mu h_mu h_mu)
    exact r_add_pos _ _ (r_add_pos _ _ ht1 ht2) ht3
  have h_Lq : zero <ᵣ (Lam *ᵣ q_quad) := mul_pos Lam q_quad h_Lam h_q
  have h_stat_mu : Lam *ᵣ (r_max *ᵣ r_max *ᵣ r_max) = three *ᵣ mu := by
    rw [h_stat]; dsimp only [mu]; ac_rfl
  have h1 : P_SdS = three *ᵣ (r_max -ᵣ (three *ᵣ mu)) := by
    dsimp only [P_SdS]
    rw [h_stat_mu]
    rw [sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg r_max (three *ᵣ mu)]
    rw [left_distrib, mul_neg]
    have h6 : (two *ᵣ three) *ᵣ mu +ᵣ (three *ᵣ mu) = three *ᵣ (three *ᵣ mu) := by
      have h2p1 : two +ᵣ one = three := h_three.symm
      calc (two *ᵣ three) *ᵣ mu +ᵣ (three *ᵣ mu)
        _ = (two *ᵣ (three *ᵣ mu)) +ᵣ (one *ᵣ (three *ᵣ mu)) := by rw [one_mul]; ac_rfl
        _ = (two +ᵣ one) *ᵣ (three *ᵣ mu) := by rw [← right_distrib]
        _ = three *ᵣ (three *ᵣ mu) := by rw [h2p1]
    rw [add_assoc, ← r_neg_add ((two *ᵣ three) *ᵣ mu) (three *ᵣ mu), h6]
  have h_diff_cubes : (r_max *ᵣ r_max *ᵣ r_max) -ᵣ ((three *ᵣ mu) *ᵣ (three *ᵣ mu) *ᵣ (three *ᵣ mu)) =
      (r_max -ᵣ (three *ᵣ mu)) *ᵣ q_quad := by
    dsimp only [q_quad]
    have h9 : (three *ᵣ mu) *ᵣ (three *ᵣ mu) = nine *ᵣ (mu *ᵣ mu) := by
      rw [h_nine]; ac_rfl
    rw [← h9]
    let s := three *ᵣ mu
    rw [sub_eq_add_neg (r_max *ᵣ r_max *ᵣ r_max) (s *ᵣ s *ᵣ s),
        sub_eq_add_neg r_max s, right_distrib, neg_mul]
    rw [left_distrib r_max ((r_max *ᵣ r_max) +ᵣ (s *ᵣ r_max)) (s *ᵣ s)]
    rw [left_distrib r_max (r_max *ᵣ r_max) (s *ᵣ r_max)]
    rw [left_distrib s ((r_max *ᵣ r_max) +ᵣ (s *ᵣ r_max)) (s *ᵣ s)]
    rw [left_distrib s (r_max *ᵣ r_max) (s *ᵣ r_max)]
    rw [r_neg_add, r_neg_add]
    have hc1 : (r_max *ᵣ (s *ᵣ r_max)) +ᵣ (-ᵣ (s *ᵣ (r_max *ᵣ r_max))) = zero := by
      have heq : r_max *ᵣ (s *ᵣ r_max) = s *ᵣ (r_max *ᵣ r_max) := by ac_rfl
      rw [heq, add_neg]
    have hc2 : (r_max *ᵣ (s *ᵣ s)) +ᵣ (-ᵣ (s *ᵣ (s *ᵣ r_max))) = zero := by
      have heq : r_max *ᵣ (s *ᵣ s) = s *ᵣ (s *ᵣ r_max) := by ac_rfl
      rw [heq, add_neg]
    calc (r_max *ᵣ r_max *ᵣ r_max) +ᵣ (-ᵣ (s *ᵣ s *ᵣ s))
      _ = ((r_max *ᵣ (r_max *ᵣ r_max)) +ᵣ zero) +ᵣ (zero +ᵣ (-ᵣ (s *ᵣ (s *ᵣ s)))) := by
            rw [add_zero, zero_add]; ac_rfl
      _ = ((r_max *ᵣ (r_max *ᵣ r_max)) +ᵣ ((r_max *ᵣ (s *ᵣ r_max)) +ᵣ (-ᵣ (s *ᵣ (r_max *ᵣ r_max))))) +ᵣ
          (((r_max *ᵣ (s *ᵣ s)) +ᵣ (-ᵣ (s *ᵣ (s *ᵣ r_max)))) +ᵣ (-ᵣ (s *ᵣ (s *ᵣ s)))) := by
            rw [hc1, hc2]
      _ = (((r_max *ᵣ (r_max *ᵣ r_max)) +ᵣ (r_max *ᵣ (s *ᵣ r_max))) +ᵣ (r_max *ᵣ (s *ᵣ s))) +ᵣ
          (((-ᵣ (s *ᵣ (r_max *ᵣ r_max))) +ᵣ (-ᵣ (s *ᵣ (s *ᵣ r_max)))) +ᵣ (-ᵣ (s *ᵣ (s *ᵣ s)))) := by
            ac_rfl
  have h2 : (three *ᵣ mu) *ᵣ (one -ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu))) =
      (r_max -ᵣ (three *ᵣ mu)) *ᵣ Lam *ᵣ q_quad := by
    have h_lhs : (three *ᵣ mu) *ᵣ (one -ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu))) =
        (Lam *ᵣ (r_max *ᵣ r_max *ᵣ r_max)) -ᵣ (Lam *ᵣ ((three *ᵣ mu) *ᵣ (three *ᵣ mu) *ᵣ (three *ᵣ mu))) := by
      rw [h_stat_mu, sub_eq_add_neg one (nine *ᵣ Lam *ᵣ (mu *ᵣ mu)), left_distrib, mul_one, mul_neg]
      rw [← sub_eq_add_neg, h_nine]
      have hterm : (three *ᵣ mu) *ᵣ (((three *ᵣ three) *ᵣ Lam) *ᵣ (mu *ᵣ mu)) =
          Lam *ᵣ ((three *ᵣ mu) *ᵣ (three *ᵣ mu) *ᵣ (three *ᵣ mu)) := by ac_rfl
      rw [hterm]
    calc (three *ᵣ mu) *ᵣ (one -ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu)))
      _ = (Lam *ᵣ (r_max *ᵣ r_max *ᵣ r_max)) -ᵣ (Lam *ᵣ ((three *ᵣ mu) *ᵣ (three *ᵣ mu) *ᵣ (three *ᵣ mu))) := h_lhs
      _ = Lam *ᵣ ((r_max *ᵣ r_max *ᵣ r_max) -ᵣ ((three *ᵣ mu) *ᵣ (three *ᵣ mu) *ᵣ (three *ᵣ mu))) := by
          rw [sub_eq_add_neg, sub_eq_add_neg, left_distrib, mul_neg]
      _ = Lam *ᵣ ((r_max -ᵣ (three *ᵣ mu)) *ᵣ q_quad) := by rw [h_diff_cubes]
      _ = (r_max -ᵣ (three *ᵣ mu)) *ᵣ Lam *ᵣ q_quad := by ac_rfl
  refine ⟨h1, h2, ?_, ?_⟩
  · constructor
    · intro hP_pos
      rw [h1] at hP_pos
      have h_rm_pos : zero <ᵣ (r_max -ᵣ (three *ᵣ mu)) :=
        lt_of_mul_pos_left three (r_max -ᵣ (three *ᵣ mu)) h03 hP_pos
      have h_rhs_pos : zero <ᵣ ((r_max -ᵣ (three *ᵣ mu)) *ᵣ Lam *ᵣ q_quad) := by
        have h_swap : (r_max -ᵣ (three *ᵣ mu)) *ᵣ Lam *ᵣ q_quad =
            (Lam *ᵣ q_quad) *ᵣ (r_max -ᵣ (three *ᵣ mu)) := by ac_rfl
        rw [h_swap]
        exact mul_pos (Lam *ᵣ q_quad) (r_max -ᵣ (three *ᵣ mu)) h_Lq h_rm_pos
      rw [← h2] at h_rhs_pos
      have h_sub_pos : zero <ᵣ (one -ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu))) :=
        lt_of_mul_pos_left (three *ᵣ mu) _ h_3mu h_rhs_pos
      exact lt_of_sub_pos _ _ h_sub_pos
    · intro h_nariai
      have h_sub_pos : zero <ᵣ (one -ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu))) := sub_pos_of_lt _ _ h_nariai
      have h_lhs_pos : zero <ᵣ ((three *ᵣ mu) *ᵣ (one -ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu)))) :=
        mul_pos (three *ᵣ mu) _ h_3mu h_sub_pos
      rw [h2] at h_lhs_pos
      have h_swap : (r_max -ᵣ (three *ᵣ mu)) *ᵣ Lam *ᵣ q_quad =
          (Lam *ᵣ q_quad) *ᵣ (r_max -ᵣ (three *ᵣ mu)) := by ac_rfl
      rw [h_swap] at h_lhs_pos
      have h_rm_pos : zero <ᵣ (r_max -ᵣ (three *ᵣ mu)) :=
        lt_of_mul_pos_left (Lam *ᵣ q_quad) _ h_Lq h_lhs_pos
      rw [h1]
      exact mul_pos three _ h03 h_rm_pos
  · intro h_nariai
    have h_mul3 : three *ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu)) <ᵣ three *ᵣ one :=
      r_mul_lt_of_pos_left _ _ three h03 h_nariai
    have h_left : three *ᵣ (nine *ᵣ Lam *ᵣ (mu *ᵣ mu)) = twentyseven *ᵣ Lam *ᵣ (mu *ᵣ mu) := by
      rw [h_27]; ac_rfl
    rw [h_left, mul_one] at h_mul3
    have h3_lt_4 : three <ᵣ four := by
      have h_step := add_lt_add_left zero one three h01
      rw [add_zero, ← h_four] at h_step
      exact h_step
    exact lt_trans _ three four h_mul3 h3_lt_4

theorem sds_vieta_cubic_identity (r r_b r_c : R) :
    ((r -ᵣ r_b) *ᵣ (r -ᵣ r_c)) *ᵣ (r +ᵣ (r_b +ᵣ r_c)) =
      (r *ᵣ r *ᵣ r) -ᵣ (((r_b *ᵣ r_b) +ᵣ (r_b *ᵣ r_c) +ᵣ (r_c *ᵣ r_c)) *ᵣ r) +ᵣ
        ((r_b *ᵣ r_c) *ᵣ (r_b +ᵣ r_c)) := by
  let s := r_b +ᵣ r_c
  let q := (r_b *ᵣ r_b) +ᵣ (r_b *ᵣ r_c) +ᵣ (r_c *ᵣ r_c)
  have h1 : (r -ᵣ r_b) *ᵣ (r -ᵣ r_c) = ((r *ᵣ r) -ᵣ (s *ᵣ r)) +ᵣ (r_b *ᵣ r_c) := by
    rw [sub_eq_add_neg r r_b, sub_eq_add_neg r r_c, sub_eq_add_neg (r *ᵣ r) (s *ᵣ r)]
    rw [left_distrib, right_distrib, right_distrib, neg_mul, mul_neg, neg_mul, mul_neg, r_neg_neg]
    have hs : (-ᵣ (r_b *ᵣ r)) +ᵣ (-ᵣ (r *ᵣ r_c)) = -ᵣ (s *ᵣ r) := by
      rw [mul_comm r r_c, ← r_neg_add (r_b *ᵣ r) (r_c *ᵣ r), ← right_distrib]
    have ha : ((r *ᵣ r +ᵣ (-ᵣ (r_b *ᵣ r))) +ᵣ ((-ᵣ (r *ᵣ r_c)) +ᵣ (r_b *ᵣ r_c))) =
        ((r *ᵣ r) +ᵣ ((-ᵣ (r_b *ᵣ r)) +ᵣ (-ᵣ (r *ᵣ r_c)))) +ᵣ (r_b *ᵣ r_c) := by ac_rfl
    rw [ha, hs]
  have hs_sq : s *ᵣ s = q +ᵣ (r_b *ᵣ r_c) := by
    dsimp only [s, q]
    rw [left_distrib, right_distrib, right_distrib]
    have h2 : r_c *ᵣ r_b = r_b *ᵣ r_c := mul_comm r_c r_b
    rw [h2]
    ac_rfl
  have hL1 : (r *ᵣ r) *ᵣ (r +ᵣ s) = ((r *ᵣ r) *ᵣ r) +ᵣ ((r *ᵣ r) *ᵣ s) := left_distrib _ _ _
  have hL2 : (-ᵣ (s *ᵣ r)) *ᵣ (r +ᵣ s) = (-ᵣ ((s *ᵣ r) *ᵣ r)) +ᵣ ((-ᵣ (q *ᵣ r)) +ᵣ (-ᵣ ((r_b *ᵣ r_c) *ᵣ r))) := by
    rw [left_distrib, neg_mul, neg_mul]
    have h_sr_s : (s *ᵣ r) *ᵣ s = (s *ᵣ s) *ᵣ r := by ac_rfl
    rw [h_sr_s, hs_sq, right_distrib q (r_b *ᵣ r_c) r, r_neg_add]
  have hL3 : (r_b *ᵣ r_c) *ᵣ (r +ᵣ s) = ((r_b *ᵣ r_c) *ᵣ r) +ᵣ ((r_b *ᵣ r_c) *ᵣ s) := left_distrib _ _ _
  rw [h1, right_distrib, sub_eq_add_neg (r *ᵣ r) (s *ᵣ r), right_distrib]
  have h_goal_lhs : (((r *ᵣ r) *ᵣ (r +ᵣ (r_b +ᵣ r_c))) +ᵣ ((-ᵣ (s *ᵣ r)) *ᵣ (r +ᵣ (r_b +ᵣ r_c)))) +ᵣ
      ((r_b *ᵣ r_c) *ᵣ (r +ᵣ (r_b +ᵣ r_c))) =
      ((r *ᵣ r *ᵣ r) -ᵣ (q *ᵣ r)) +ᵣ ((r_b *ᵣ r_c) *ᵣ (r_b +ᵣ r_c)) := by
    change (((r *ᵣ r) *ᵣ (r +ᵣ s)) +ᵣ ((-ᵣ (s *ᵣ r)) *ᵣ (r +ᵣ s))) +ᵣ ((r_b *ᵣ r_c) *ᵣ (r +ᵣ s)) =
      ((r *ᵣ r *ᵣ r) -ᵣ (q *ᵣ r)) +ᵣ ((r_b *ᵣ r_c) *ᵣ s)
    rw [hL1, hL2, hL3, sub_eq_add_neg (r *ᵣ r *ᵣ r) (q *ᵣ r)]
    have hcan1 : ((r *ᵣ r) *ᵣ s) +ᵣ (-ᵣ ((s *ᵣ r) *ᵣ r)) = zero := by
      have heq : (r *ᵣ r) *ᵣ s = (s *ᵣ r) *ᵣ r := by ac_rfl
      rw [heq, add_neg]
    have hcan2 : (-ᵣ ((r_b *ᵣ r_c) *ᵣ r)) +ᵣ ((r_b *ᵣ r_c) *ᵣ r) = zero := by
      rw [add_comm, add_neg]
    calc ((((r *ᵣ r) *ᵣ r) +ᵣ ((r *ᵣ r) *ᵣ s)) +ᵣ
          ((-ᵣ ((s *ᵣ r) *ᵣ r)) +ᵣ ((-ᵣ (q *ᵣ r)) +ᵣ (-ᵣ ((r_b *ᵣ r_c) *ᵣ r))))) +ᵣ
          (((r_b *ᵣ r_c) *ᵣ r) +ᵣ ((r_b *ᵣ r_c) *ᵣ s))
      _ = (((r *ᵣ r *ᵣ r) +ᵣ (-ᵣ (q *ᵣ r))) +ᵣ (((r *ᵣ r) *ᵣ s) +ᵣ (-ᵣ ((s *ᵣ r) *ᵣ r)))) +ᵣ
          (((-ᵣ ((r_b *ᵣ r_c) *ᵣ r)) +ᵣ ((r_b *ᵣ r_c) *ᵣ r)) +ᵣ ((r_b *ᵣ r_c) *ᵣ s)) := by ac_rfl
      _ = ((r *ᵣ r *ᵣ r) +ᵣ (-ᵣ (q *ᵣ r))) +ᵣ ((r_b *ᵣ r_c) *ᵣ s) := by
          rw [hcan1, hcan2, add_zero, zero_add]
  exact h_goal_lhs

/-- SdS Vieta horizon area deficit for bulk black-hole radius `r_b > 0` and
    cosmological horizon radius `r_c > 0` inside de Sitter radius `R_dS`. -/
theorem ds_area_deficit_for_bulk_mass
    (four_pi two three r_b r_c R_dS A_b A_c A_dS : R)
    (h_two : two = one +ᵣ one)
    (h_three : three = two +ᵣ one)
    (h_4pi : zero <ᵣ four_pi)
    (h_rb : zero <ᵣ r_b)
    (h_rc : zero <ᵣ r_c)
    (h_vieta : (r_b *ᵣ r_b) +ᵣ (r_b *ᵣ r_c) +ᵣ (r_c *ᵣ r_c) = R_dS *ᵣ R_dS)
    (h_Ab : A_b = four_pi *ᵣ (r_b *ᵣ r_b))
    (h_Ac : A_c = four_pi *ᵣ (r_c *ᵣ r_c))
    (h_AdS : A_dS = four_pi *ᵣ (R_dS *ᵣ R_dS)) :
    let A_def := four_pi *ᵣ (r_b *ᵣ r_c)
    (A_b +ᵣ A_c +ᵣ A_def = A_dS) ∧
    (A_b +ᵣ A_c <ᵣ A_dS) ∧
    (r_b = r_c → three *ᵣ (A_b +ᵣ A_c) = two *ᵣ A_dS) := by
  intro A_def
  have h_id : A_b +ᵣ A_c +ᵣ A_def = A_dS := by
    dsimp only [A_def]
    rw [h_Ab, h_Ac, h_AdS, ← h_vieta]
    rw [left_distrib, left_distrib]
    ac_rfl
  have h_def_pos : zero <ᵣ A_def := by
    dsimp only [A_def]
    exact mul_pos four_pi (r_b *ᵣ r_c) h_4pi (mul_pos r_b r_c h_rb h_rc)
  have h_lt : A_b +ᵣ A_c <ᵣ A_dS := r_lt_of_add_pos_eq (A_b +ᵣ A_c) A_def A_dS h_id h_def_pos
  refine ⟨h_id, h_lt, ?_⟩
  intro h_nar
  have h_rc_eq : r_c = r_b := h_nar.symm
  have h_sum_r : (r_b *ᵣ r_b) +ᵣ (r_b *ᵣ r_c) +ᵣ (r_c *ᵣ r_c) = three *ᵣ (r_b *ᵣ r_b) := by
    rw [h_rc_eq, h_three, h_two, right_distrib, right_distrib, one_mul]
  have hR_eq : R_dS *ᵣ R_dS = three *ᵣ (r_b *ᵣ r_b) := by rw [← h_vieta, h_sum_r]
  have h_ab_ac : A_b +ᵣ A_c = two *ᵣ A_b := by
    rw [h_Ab, h_Ac, h_rc_eq, h_two, right_distrib, one_mul]
  rw [h_ab_ac, h_Ab, h_AdS, hR_eq]
  ac_rfl

/-- Cosmological Chern-Simons level lock coupling `Lam > 0`, `gamma`, `k_dS`, Moonshot 3
    Brown-York level `k_BY`, and quantum-group root-of-unity angle `theta_q`. -/
theorem ds_cosmological_level_lock
    (two three four pi Lam G hbar gamma R_dS A_dS S_dS k_dS k_BY theta_q : R)
    (h_4_ne : four ≠ zero)
    (h_G_ne : G ≠ zero)
    (h_hbar_ne : hbar ≠ zero)
    (h_gamma_ne : gamma ≠ zero)
    (h_Rds_sq : Lam *ᵣ (R_dS *ᵣ R_dS) = three)
    (h_AdS : A_dS = four *ᵣ pi *ᵣ (R_dS *ᵣ R_dS))
    (h_SdS : (four *ᵣ G *ᵣ hbar) *ᵣ S_dS = A_dS)
    (h_kdS : (G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS = pi *ᵣ (R_dS *ᵣ R_dS)) :
    (Lam *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS = three *ᵣ pi) ∧
    (four *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS = A_dS) ∧
    (S_dS = gamma *ᵣ k_dS) ∧
    ((four *ᵣ pi *ᵣ gamma *ᵣ G *ᵣ hbar) *ᵣ k_BY = A_dS → k_dS = pi *ᵣ k_BY) ∧
    ((k_dS +ᵣ two) *ᵣ theta_q = pi →
      ((three *ᵣ pi) +ᵣ (two *ᵣ Lam *ᵣ G *ᵣ hbar *ᵣ gamma)) *ᵣ theta_q =
        pi *ᵣ Lam *ᵣ G *ᵣ hbar *ᵣ gamma) := by
  have h1 : Lam *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS = three *ᵣ pi := by
    calc Lam *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS
      _ = Lam *ᵣ ((G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS) := by ac_rfl
      _ = Lam *ᵣ (pi *ᵣ (R_dS *ᵣ R_dS)) := by rw [h_kdS]
      _ = (Lam *ᵣ (R_dS *ᵣ R_dS)) *ᵣ pi := by ac_rfl
      _ = three *ᵣ pi := by rw [h_Rds_sq]
  have h2 : four *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS = A_dS := by
    calc four *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS
      _ = four *ᵣ ((G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS) := by ac_rfl
      _ = four *ᵣ (pi *ᵣ (R_dS *ᵣ R_dS)) := by rw [h_kdS]
      _ = A_dS := by rw [h_AdS]; ac_rfl
  have h3 : S_dS = gamma *ᵣ k_dS := by
    have hmul : (four *ᵣ G *ᵣ hbar) *ᵣ S_dS = (four *ᵣ G *ᵣ hbar) *ᵣ (gamma *ᵣ k_dS) := by
      calc (four *ᵣ G *ᵣ hbar) *ᵣ S_dS
        _ = A_dS := h_SdS
        _ = four *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS := h2.symm
        _ = (four *ᵣ G *ᵣ hbar) *ᵣ (gamma *ᵣ k_dS) := by ac_rfl
    have hc1 := mul_cancel_left four _ _ h_4_ne (by
      calc four *ᵣ ((G *ᵣ hbar) *ᵣ S_dS)
        _ = (four *ᵣ G *ᵣ hbar) *ᵣ S_dS := by ac_rfl
        _ = (four *ᵣ G *ᵣ hbar) *ᵣ (gamma *ᵣ k_dS) := hmul
        _ = four *ᵣ ((G *ᵣ hbar) *ᵣ (gamma *ᵣ k_dS)) := by ac_rfl)
    have hc2 := mul_cancel_left G _ _ h_G_ne (by
      calc G *ᵣ (hbar *ᵣ S_dS)
        _ = (G *ᵣ hbar) *ᵣ S_dS := by ac_rfl
        _ = (G *ᵣ hbar) *ᵣ (gamma *ᵣ k_dS) := hc1
        _ = G *ᵣ (hbar *ᵣ (gamma *ᵣ k_dS)) := by ac_rfl)
    exact mul_cancel_left hbar _ _ h_hbar_ne hc2
  refine ⟨h1, h2, h3, ?_, ?_⟩
  · intro hkBY
    have hmul : (four *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS =
        (four *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (pi *ᵣ k_BY) := by
      calc (four *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS
        _ = four *ᵣ G *ᵣ hbar *ᵣ gamma *ᵣ k_dS := by ac_rfl
        _ = A_dS := h2
        _ = (four *ᵣ pi *ᵣ gamma *ᵣ G *ᵣ hbar) *ᵣ k_BY := hkBY.symm
        _ = (four *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (pi *ᵣ k_BY) := by ac_rfl
    have hc1 := mul_cancel_left four _ _ h_4_ne (by
      calc four *ᵣ ((G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS)
        _ = (four *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS := by ac_rfl
        _ = (four *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (pi *ᵣ k_BY) := hmul
        _ = four *ᵣ ((G *ᵣ hbar *ᵣ gamma) *ᵣ (pi *ᵣ k_BY)) := by ac_rfl)
    have hc2 := mul_cancel_left G _ _ h_G_ne (by
      calc G *ᵣ ((hbar *ᵣ gamma) *ᵣ k_dS)
        _ = (G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS := by ac_rfl
        _ = (G *ᵣ hbar *ᵣ gamma) *ᵣ (pi *ᵣ k_BY) := hc1
        _ = G *ᵣ ((hbar *ᵣ gamma) *ᵣ (pi *ᵣ k_BY)) := by ac_rfl)
    have hc3 := mul_cancel_left hbar _ _ h_hbar_ne (by
      calc hbar *ᵣ (gamma *ᵣ k_dS)
        _ = (hbar *ᵣ gamma) *ᵣ k_dS := by ac_rfl
        _ = (hbar *ᵣ gamma) *ᵣ (pi *ᵣ k_BY) := hc2
        _ = hbar *ᵣ (gamma *ᵣ (pi *ᵣ k_BY)) := by ac_rfl)
    exact mul_cancel_left gamma _ _ h_gamma_ne hc3
  · intro htheta
    let c_L := Lam *ᵣ G *ᵣ hbar *ᵣ gamma
    have h_step : ((three *ᵣ pi) +ᵣ (two *ᵣ c_L)) *ᵣ theta_q = pi *ᵣ c_L := by
      calc ((three *ᵣ pi) +ᵣ (two *ᵣ c_L)) *ᵣ theta_q
        _ = ((c_L *ᵣ k_dS) +ᵣ (two *ᵣ c_L)) *ᵣ theta_q := by rw [← h1]
        _ = (c_L *ᵣ (k_dS +ᵣ two)) *ᵣ theta_q := by
            rw [left_distrib c_L k_dS two]; ac_rfl
        _ = c_L *ᵣ ((k_dS +ᵣ two) *ᵣ theta_q) := by ac_rfl
        _ = c_L *ᵣ pi := by rw [htheta]
        _ = pi *ᵣ c_L := mul_comm c_L pi
    dsimp only [c_L] at h_step
    have h_assoc : ((three *ᵣ pi) +ᵣ (two *ᵣ Lam *ᵣ G *ᵣ hbar *ᵣ gamma)) *ᵣ theta_q =
        ((three *ᵣ pi) +ᵣ (two *ᵣ (Lam *ᵣ G *ᵣ hbar *ᵣ gamma))) *ᵣ theta_q := by ac_rfl
    have h_assoc_r : pi *ᵣ (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) = pi *ᵣ Lam *ᵣ G *ᵣ hbar *ᵣ gamma := by ac_rfl
    rw [h_assoc, h_step, h_assoc_r]

/-- CLPW empty-de Sitter maximum entropy for normalized Type II_1 density `rho` with
    clock weights `w`, pointwise Gibbs-Klein bound `hgibbs`, and area deficit `dS_area < 0`. -/
theorem clpw_typeII1_ds_max_entropy
    {ι : Type v} (modes : List ι)
    (w rho log_rho : ι → R) (S_dS dS_area : R)
    (hw_nonneg : ∀ i, i ∈ modes → zero ≤ᵣ w i)
    (hw_norm : rsum (modes.map w) = one)
    (hrho_norm : rsum (modes.map (fun i => w i *ᵣ rho i)) = one)
    (hgibbs : ∀ i, i ∈ modes → (rho i -ᵣ one) ≤ᵣ (rho i *ᵣ log_rho i))
    (h_mass_deficit : dS_area <ᵣ zero) :
    let S_II1 := -ᵣ rsum (modes.map (fun i => w i *ᵣ (rho i *ᵣ log_rho i)))
    (S_II1 ≤ᵣ zero) ∧
    ((S_dS +ᵣ S_II1) ≤ᵣ S_dS) ∧
    ((S_dS +ᵣ dS_area +ᵣ S_II1) <ᵣ S_dS) := by
  intro S_II1
  have hterm_le : ∀ i, i ∈ modes →
      (w i *ᵣ (rho i -ᵣ one)) ≤ᵣ (w i *ᵣ (rho i *ᵣ log_rho i)) := by
    intro i hi
    apply le_of_sub_nonneg
    have hd : (w i *ᵣ (rho i *ᵣ log_rho i)) -ᵣ (w i *ᵣ (rho i -ᵣ one)) =
        w i *ᵣ ((rho i *ᵣ log_rho i) -ᵣ (rho i -ᵣ one)) := by
      rw [sub_eq_add_neg (w i *ᵣ (rho i *ᵣ log_rho i)) (w i *ᵣ (rho i -ᵣ one)),
          sub_eq_add_neg (rho i *ᵣ log_rho i) (rho i -ᵣ one),
          left_distrib, mul_neg]
    rw [hd]
    exact mul_nonneg (w i) _ (hw_nonneg i hi) (sub_nonneg_of_le _ _ (hgibbs i hi))
  have hsum_le : rsum (modes.map (fun i => w i *ᵣ (rho i -ᵣ one))) ≤ᵣ
      rsum (modes.map (fun i => w i *ᵣ (rho i *ᵣ log_rho i))) :=
    rsum_map_le _ _ modes hterm_le
  have hmap_gen : ∀ xs : List ι,
      xs.map (fun i => w i *ᵣ (rho i -ᵣ one)) = xs.map (fun i => (w i *ᵣ rho i) -ᵣ w i) := by
    intro xs
    induction xs with
    | nil => rfl
    | cons a tl ih =>
      simp only [List.map]
      rw [ih]
      have heq : (w a *ᵣ (rho a -ᵣ one)) = ((w a *ᵣ rho a) -ᵣ w a) := by
        rw [sub_eq_add_neg (rho a) one, sub_eq_add_neg (w a *ᵣ rho a) (w a),
            left_distrib, mul_neg, mul_one]
      rw [heq]
  have hlhs_zero : rsum (modes.map (fun i => w i *ᵣ (rho i -ᵣ one))) = zero := by
    rw [hmap_gen modes, rsum_map_sub, hrho_norm, hw_norm, r_sub_self]
  rw [hlhs_zero] at hsum_le
  have hS_le : S_II1 ≤ᵣ zero := r_neg_le_zero_of_nonneg _ hsum_le
  have h_phys_le : (S_dS +ᵣ S_II1) ≤ᵣ S_dS := r_le_add_of_nonpos S_dS S_II1 hS_le
  have h_sum_lt : (dS_area +ᵣ S_II1) <ᵣ zero := by
    have h1 : (dS_area +ᵣ S_II1) ≤ᵣ (dS_area +ᵣ zero) :=
      add_le_add dS_area dS_area S_II1 zero (le_refl dS_area) hS_le
    rw [add_zero] at h1
    exact lt_of_le_of_lt _ dS_area zero h1 h_mass_deficit
  have h_sds_lt : (S_dS +ᵣ dS_area +ᵣ S_II1) <ᵣ S_dS := by
    have h1 := add_lt_add_left (dS_area +ᵣ S_II1) zero S_dS h_sum_lt
    rw [add_zero, ← add_assoc] at h1
    exact h1
  exact ⟨hS_le, h_phys_le, h_sds_lt⟩

/-- Horowitz-Polchinski correspondence crossing between classical horizon entropy
    `S_BH0(M) = 4*pi*G*M^2`, Regge entropy `beta_H * M`, and positive P2 log shift `Delta_log_P2`. -/
theorem horowitz_polchinski_entropy_crossing
    (two four pi G beta_H M_corr0 : R)
    (h_four : zero <ᵣ four)
    (h_pi : zero <ᵣ pi)
    (h_G : zero <ᵣ G)
    (h_corr0 : (four *ᵣ pi *ᵣ G) *ᵣ M_corr0 = beta_H) :
    let S_BH0 := fun M : R => (four *ᵣ pi *ᵣ G) *ᵣ (M *ᵣ M)
    let S_Regge := fun M : R => beta_H *ᵣ M
    let beta_BH := fun M : R => (two *ᵣ four *ᵣ pi *ᵣ G) *ᵣ M
    (S_BH0 M_corr0 = S_Regge M_corr0) ∧
    (beta_BH M_corr0 = two *ᵣ beta_H) ∧
    (∀ M : R, zero <ᵣ M → M_corr0 <ᵣ M → S_Regge M <ᵣ S_BH0 M) ∧
    (∀ M : R, zero <ᵣ M → M <ᵣ M_corr0 → S_BH0 M <ᵣ S_Regge M) ∧
    (∀ M_corr_P2 Delta_log_P2 : R,
      zero <ᵣ M_corr_P2 → zero <ᵣ Delta_log_P2 →
      S_BH0 M_corr_P2 -ᵣ Delta_log_P2 = S_Regge M_corr_P2 →
      M_corr0 <ᵣ M_corr_P2) := by
  intro S_BH0 S_Regge beta_BH
  have h4piG : zero <ᵣ (four *ᵣ pi *ᵣ G) := mul_pos (four *ᵣ pi) G (mul_pos four pi h_four h_pi) h_G
  have h_eq : S_BH0 M_corr0 = S_Regge M_corr0 := by
    dsimp only [S_BH0, S_Regge]
    rw [← h_corr0]
    ac_rfl
  have h_beta : beta_BH M_corr0 = two *ᵣ beta_H := by
    dsimp only [beta_BH]
    rw [← h_corr0]
    ac_rfl
  refine ⟨h_eq, h_beta, ?_, ?_, ?_⟩
  · intro M hM hgt
    dsimp only [S_Regge, S_BH0]
    have h1 := r_mul_lt_of_pos_left M_corr0 M (four *ᵣ pi *ᵣ G) h4piG hgt
    rw [h_corr0] at h1
    have h2 := r_mul_lt_of_pos_left beta_H ((four *ᵣ pi *ᵣ G) *ᵣ M) M hM h1
    calc beta_H *ᵣ M
      _ = M *ᵣ beta_H := mul_comm beta_H M
      _ <ᵣ M *ᵣ ((four *ᵣ pi *ᵣ G) *ᵣ M) := h2
      _ = (four *ᵣ pi *ᵣ G) *ᵣ (M *ᵣ M) := by ac_rfl
  · intro M hM hlt
    dsimp only [S_BH0, S_Regge]
    have h1 := r_mul_lt_of_pos_left M M_corr0 (four *ᵣ pi *ᵣ G) h4piG hlt
    rw [h_corr0] at h1
    have h2 := r_mul_lt_of_pos_left ((four *ᵣ pi *ᵣ G) *ᵣ M) beta_H M hM h1
    calc (four *ᵣ pi *ᵣ G) *ᵣ (M *ᵣ M)
      _ = M *ᵣ ((four *ᵣ pi *ᵣ G) *ᵣ M) := by ac_rfl
      _ <ᵣ M *ᵣ beta_H := h2
      _ = beta_H *ᵣ M := mul_comm M beta_H
  · intro M_corr_P2 Delta_log_P2 hMp2 hDlog hcross
    have h_sum_eq : S_Regge M_corr_P2 +ᵣ Delta_log_P2 = S_BH0 M_corr_P2 := by
      have h0 : (S_BH0 M_corr_P2 -ᵣ Delta_log_P2) +ᵣ Delta_log_P2 = S_BH0 M_corr_P2 := by
        rw [sub_eq_add_neg, add_assoc, add_comm (-ᵣ Delta_log_P2) Delta_log_P2, add_neg, add_zero]
      rw [← hcross, h0]
    have h_S_lt : S_Regge M_corr_P2 <ᵣ S_BH0 M_corr_P2 :=
      r_lt_of_add_pos_eq (S_Regge M_corr_P2) Delta_log_P2 (S_BH0 M_corr_P2) h_sum_eq hDlog
    dsimp only [S_Regge, S_BH0] at h_S_lt
    have h_coeff : ((four *ᵣ pi *ᵣ G) *ᵣ M_corr_P2) *ᵣ M_corr0 <ᵣ
        ((four *ᵣ pi *ᵣ G) *ᵣ M_corr_P2) *ᵣ M_corr_P2 := by
      calc ((four *ᵣ pi *ᵣ G) *ᵣ M_corr_P2) *ᵣ M_corr0
        _ = ((four *ᵣ pi *ᵣ G) *ᵣ M_corr0) *ᵣ M_corr_P2 := by ac_rfl
        _ = beta_H *ᵣ M_corr_P2 := by rw [h_corr0]
        _ <ᵣ (four *ᵣ pi *ᵣ G) *ᵣ (M_corr_P2 *ᵣ M_corr_P2) := h_S_lt
        _ = ((four *ᵣ pi *ᵣ G) *ᵣ M_corr_P2) *ᵣ M_corr_P2 := by ac_rfl
    exact r_lt_cancel_pos_left M_corr0 M_corr_P2 ((four *ᵣ pi *ᵣ G) *ᵣ M_corr_P2)
      (mul_pos (four *ᵣ pi *ᵣ G) M_corr_P2 h4piG hMp2) h_coeff

/-- Joint P2-P4-SdS compatibility relations uniting Moonshot 1 Regge slope / UV gap bounds,
    Moonshot 3 CS levels `k_BY_corr`, `k_hor_corr`, and the SdS Nariai ceiling. -/
theorem p2_p4_compatibility_inequality
    (two three four nine twentyseven pi gamma G hbar G_N g_s_sq G_max : R)
    (alpha_slope alpha_min c_eff S_corr k_BY_corr k_hor_corr k_dS Lam M_corr : R)
    (J_Kerr J_Regge j_max_P2 ratio_s j0 : R)
    (h_27 : twentyseven = nine *ᵣ three)
    (h_three : zero <ᵣ three)
    (h_four : zero <ᵣ four)
    (h_pi : zero <ᵣ pi)
    (h_gamma : zero <ᵣ gamma)
    (h_G : zero <ᵣ G)
    (h_hbar : zero <ᵣ hbar)
    (h_Lam : zero <ᵣ Lam)
    (h_ceff : zero <ᵣ c_eff)
    (h_GN : zero <ᵣ G_N)
    (h_gs : g_s_sq = G_N)
    (h_gn_max : G_N ≤ᵣ G_max)
    (h_alpha_min : alpha_min ≤ᵣ alpha_slope)
    (h_S_corr : (three *ᵣ G_N) *ᵣ S_corr = pi *ᵣ c_eff *ᵣ alpha_slope)
    (h_kBY : (pi *ᵣ gamma) *ᵣ k_BY_corr = S_corr)
    (h_khor : gamma *ᵣ k_hor_corr = S_corr)
    (h_S_area : (four *ᵣ pi *ᵣ G) *ᵣ (M_corr *ᵣ M_corr) = S_corr *ᵣ hbar)
    (h_kdS : (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS = three *ᵣ pi)
    (h_nariai : nine *ᵣ Lam *ᵣ (G *ᵣ G) *ᵣ (M_corr *ᵣ M_corr) <ᵣ one)
    (h_ratio_s : zero <ᵣ ratio_s)
    (h_j0 : zero ≤ᵣ j0)
    (h_alpha_kerr : G_N <ᵣ alpha_min)
    (h_gamma_lt2 : gamma <ᵣ two)
    (h_JK : zero <ᵣ J_Kerr)
    (h_JK_def : J_Kerr = G_N *ᵣ ratio_s)
    (h_JR_def : J_Regge = (alpha_slope *ᵣ ratio_s) +ᵣ j0)
    (h_jP2_def : gamma *ᵣ j_max_P2 = two *ᵣ J_Kerr) :
    (three *ᵣ gamma *ᵣ g_s_sq *ᵣ k_BY_corr = c_eff *ᵣ alpha_slope) ∧
    (c_eff *ᵣ alpha_min ≤ᵣ three *ᵣ gamma *ᵣ G_max *ᵣ k_BY_corr) ∧
    (pi *ᵣ c_eff *ᵣ alpha_min ≤ᵣ three *ᵣ G_max *ᵣ S_corr) ∧
    (twentyseven *ᵣ pi *ᵣ k_BY_corr <ᵣ four *ᵣ k_dS) ∧
    (twentyseven *ᵣ k_hor_corr <ᵣ four *ᵣ k_dS) ∧
    (J_Kerr <ᵣ J_Regge) ∧
    (J_Kerr <ᵣ j_max_P2) := by
  have h_pi_ne : pi ≠ zero := ne_zero_of_pos pi h_pi
  have h1 : three *ᵣ gamma *ᵣ g_s_sq *ᵣ k_BY_corr = c_eff *ᵣ alpha_slope := by
    rw [h_gs]
    have hmul : pi *ᵣ (three *ᵣ gamma *ᵣ G_N *ᵣ k_BY_corr) = pi *ᵣ (c_eff *ᵣ alpha_slope) := by
      calc pi *ᵣ (three *ᵣ gamma *ᵣ G_N *ᵣ k_BY_corr)
        _ = (three *ᵣ G_N) *ᵣ ((pi *ᵣ gamma) *ᵣ k_BY_corr) := by ac_rfl
        _ = (three *ᵣ G_N) *ᵣ S_corr := by rw [h_kBY]
        _ = pi *ᵣ c_eff *ᵣ alpha_slope := h_S_corr
        _ = pi *ᵣ (c_eff *ᵣ alpha_slope) := by ac_rfl
    exact mul_cancel_left pi _ _ h_pi_ne hmul
  have hS_pos : zero <ᵣ S_corr := by
    have ha_pos : zero <ᵣ alpha_slope := lt_of_lt_of_le zero alpha_min alpha_slope
      (lt_trans zero G_N alpha_min h_GN h_alpha_kerr) h_alpha_min
    have h_3gn_pos : zero <ᵣ (three *ᵣ G_N) := mul_pos three G_N h_three h_GN
    have h_pi_ce_pos : zero <ᵣ (pi *ᵣ c_eff *ᵣ alpha_slope) :=
      mul_pos (pi *ᵣ c_eff) alpha_slope (mul_pos pi c_eff h_pi h_ceff) ha_pos
    rw [← h_S_corr] at h_pi_ce_pos
    exact lt_of_mul_pos_left (three *ᵣ G_N) S_corr h_3gn_pos h_pi_ce_pos
  have hS_nonneg : zero ≤ᵣ S_corr := le_of_lt _ _ hS_pos
  have h2_S : pi *ᵣ c_eff *ᵣ alpha_min ≤ᵣ three *ᵣ G_max *ᵣ S_corr := by
    have ha : (pi *ᵣ c_eff) *ᵣ alpha_min ≤ᵣ (pi *ᵣ c_eff) *ᵣ alpha_slope :=
      r_mul_le_of_nonneg_left alpha_min alpha_slope (pi *ᵣ c_eff)
        (le_of_lt _ _ (mul_pos pi c_eff h_pi h_ceff)) h_alpha_min
    have hb : (three *ᵣ S_corr) *ᵣ G_N ≤ᵣ (three *ᵣ S_corr) *ᵣ G_max :=
      r_mul_le_of_nonneg_left G_N G_max (three *ᵣ S_corr)
        (mul_nonneg three S_corr (le_of_lt _ _ h_three) hS_nonneg) h_gn_max
    have h_left_eq : (pi *ᵣ c_eff) *ᵣ alpha_min = pi *ᵣ c_eff *ᵣ alpha_min := by ac_rfl
    have h_mid_eq : (pi *ᵣ c_eff) *ᵣ alpha_slope = (three *ᵣ S_corr) *ᵣ G_N := by
      calc (pi *ᵣ c_eff) *ᵣ alpha_slope
        _ = pi *ᵣ c_eff *ᵣ alpha_slope := by ac_rfl
        _ = (three *ᵣ G_N) *ᵣ S_corr := h_S_corr.symm
        _ = (three *ᵣ S_corr) *ᵣ G_N := by ac_rfl
    have h_right_eq : (three *ᵣ S_corr) *ᵣ G_max = three *ᵣ G_max *ᵣ S_corr := by ac_rfl
    rw [← h_left_eq, ← h_right_eq]
    exact le_trans _ _ _ (by rw [h_mid_eq] at ha; exact ha) hb
  have hk_nonneg : zero ≤ᵣ k_BY_corr := by
    have h_S_pos_rw := hS_pos
    rw [← h_kBY] at h_S_pos_rw
    exact le_of_lt _ _ (lt_of_mul_pos_left (pi *ᵣ gamma) k_BY_corr (mul_pos pi gamma h_pi h_gamma) h_S_pos_rw)
  have h2_k : c_eff *ᵣ alpha_min ≤ᵣ three *ᵣ gamma *ᵣ G_max *ᵣ k_BY_corr := by
    have ha : c_eff *ᵣ alpha_min ≤ᵣ c_eff *ᵣ alpha_slope :=
      r_mul_le_of_nonneg_left alpha_min alpha_slope c_eff (le_of_lt _ _ h_ceff) h_alpha_min
    have h_eq1 : c_eff *ᵣ alpha_slope = (three *ᵣ gamma *ᵣ k_BY_corr) *ᵣ G_N := by
      rw [← h1, h_gs]; ac_rfl
    have hb : (three *ᵣ gamma *ᵣ k_BY_corr) *ᵣ G_N ≤ᵣ (three *ᵣ gamma *ᵣ k_BY_corr) *ᵣ G_max :=
      r_mul_le_of_nonneg_left G_N G_max (three *ᵣ gamma *ᵣ k_BY_corr)
        (mul_nonneg (three *ᵣ gamma) k_BY_corr
          (le_of_lt _ _ (mul_pos three gamma h_three h_gamma)) hk_nonneg) h_gn_max
    have h_req : (three *ᵣ gamma *ᵣ k_BY_corr) *ᵣ G_max = three *ᵣ gamma *ᵣ G_max *ᵣ k_BY_corr := by ac_rfl
    rw [← h_req]
    exact le_trans _ _ _ (by rw [h_eq1] at ha; exact ha) hb
  have h_Lam_Ghbg : zero <ᵣ (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) := by
    have hLG : zero <ᵣ (Lam *ᵣ G) := mul_pos Lam G h_Lam h_G
    have hLGh : zero <ᵣ (Lam *ᵣ G *ᵣ hbar) := mul_pos (Lam *ᵣ G) hbar hLG h_hbar
    exact mul_pos (Lam *ᵣ G *ᵣ hbar) gamma hLGh h_gamma
  have h_4_nariai : (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (twentyseven *ᵣ k_hor_corr) <ᵣ
      (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (four *ᵣ k_dS) := by
    have h_lhs : (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (twentyseven *ᵣ k_hor_corr) =
        (four *ᵣ three *ᵣ pi) *ᵣ (nine *ᵣ Lam *ᵣ (G *ᵣ G) *ᵣ (M_corr *ᵣ M_corr)) := by
      calc (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (twentyseven *ᵣ k_hor_corr)
        _ = twentyseven *ᵣ Lam *ᵣ G *ᵣ hbar *ᵣ (gamma *ᵣ k_hor_corr) := by ac_rfl
        _ = twentyseven *ᵣ Lam *ᵣ G *ᵣ (S_corr *ᵣ hbar) := by rw [h_khor]; ac_rfl
        _ = twentyseven *ᵣ Lam *ᵣ G *ᵣ ((four *ᵣ pi *ᵣ G) *ᵣ (M_corr *ᵣ M_corr)) := by rw [h_S_area]
        _ = (four *ᵣ (nine *ᵣ three) *ᵣ pi) *ᵣ (Lam *ᵣ (G *ᵣ G) *ᵣ (M_corr *ᵣ M_corr)) := by
            rw [h_27]; ac_rfl
        _ = (four *ᵣ three *ᵣ pi) *ᵣ (nine *ᵣ Lam *ᵣ (G *ᵣ G) *ᵣ (M_corr *ᵣ M_corr)) := by ac_rfl
    have h_rhs : (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (four *ᵣ k_dS) = (four *ᵣ three *ᵣ pi) *ᵣ one := by
      calc (Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ (four *ᵣ k_dS)
        _ = four *ᵣ ((Lam *ᵣ G *ᵣ hbar *ᵣ gamma) *ᵣ k_dS) := by ac_rfl
        _ = four *ᵣ (three *ᵣ pi) := by rw [h_kdS]
        _ = (four *ᵣ three *ᵣ pi) *ᵣ one := by rw [mul_one]; ac_rfl
    rw [h_lhs, h_rhs]
    have h_43pi : zero <ᵣ (four *ᵣ three *ᵣ pi) :=
      mul_pos (four *ᵣ three) pi (mul_pos four three h_four h_three) h_pi
    exact r_mul_lt_of_pos_left _ one (four *ᵣ three *ᵣ pi) h_43pi h_nariai
  have h3_hor : twentyseven *ᵣ k_hor_corr <ᵣ four *ᵣ k_dS :=
    r_lt_cancel_pos_left (twentyseven *ᵣ k_hor_corr) (four *ᵣ k_dS) (Lam *ᵣ G *ᵣ hbar *ᵣ gamma)
      h_Lam_Ghbg h_4_nariai
  have h3_BY : twentyseven *ᵣ pi *ᵣ k_BY_corr <ᵣ four *ᵣ k_dS := by
    have h_eq_k : pi *ᵣ k_BY_corr = k_hor_corr := by
      have hmul : gamma *ᵣ (pi *ᵣ k_BY_corr) = gamma *ᵣ k_hor_corr := by
        calc gamma *ᵣ (pi *ᵣ k_BY_corr)
          _ = (pi *ᵣ gamma) *ᵣ k_BY_corr := by ac_rfl
          _ = S_corr := h_kBY
          _ = gamma *ᵣ k_hor_corr := h_khor.symm
      exact mul_cancel_left gamma _ _ (ne_zero_of_pos gamma h_gamma) hmul
    have h_rew : twentyseven *ᵣ pi *ᵣ k_BY_corr = twentyseven *ᵣ k_hor_corr := by
      calc twentyseven *ᵣ pi *ᵣ k_BY_corr
        _ = twentyseven *ᵣ (pi *ᵣ k_BY_corr) := by ac_rfl
        _ = twentyseven *ᵣ k_hor_corr := by rw [h_eq_k]
    rw [h_rew]
    exact h3_hor
  have h4_JK_JR : J_Kerr <ᵣ J_Regge := by
    have h_gn_lt_a : G_N <ᵣ alpha_slope := lt_of_lt_of_le G_N alpha_min alpha_slope h_alpha_kerr h_alpha_min
    have h_mul : ratio_s *ᵣ G_N <ᵣ ratio_s *ᵣ alpha_slope :=
      r_mul_lt_of_pos_left G_N alpha_slope ratio_s h_ratio_s h_gn_lt_a
    rw [mul_comm ratio_s G_N, ← h_JK_def, mul_comm ratio_s alpha_slope] at h_mul
    have h_add : (alpha_slope *ᵣ ratio_s) +ᵣ zero ≤ᵣ (alpha_slope *ᵣ ratio_s) +ᵣ j0 :=
      add_le_add _ _ zero j0 (le_refl _) h_j0
    rw [add_zero, ← h_JR_def] at h_add
    exact lt_of_lt_of_le J_Kerr (alpha_slope *ᵣ ratio_s) J_Regge h_mul h_add
  have h4_JK_P2 : J_Kerr <ᵣ j_max_P2 := by
    have h_mul : J_Kerr *ᵣ gamma <ᵣ J_Kerr *ᵣ two :=
      r_mul_lt_of_pos_left gamma two J_Kerr h_JK h_gamma_lt2
    rw [mul_comm J_Kerr gamma, mul_comm J_Kerr two, ← h_jP2_def] at h_mul
    exact r_lt_cancel_pos_left J_Kerr j_max_P2 gamma h_gamma h_mul
  exact ⟨h1, h2_k, h2_S, h3_BY, h3_hor, h4_JK_JR, h4_JK_P2⟩

end OrderedDeSitterAndHP

section DeSitterFiniteHilbert

/-- Exact Bratteli / Verlinde intertwiner path count for U_q(sl_2)_{k_dS}
    spin-1/2 punctures at cosmological CS level k_dS. -/
def bratteliCount (k_dS : Nat) : Nat → Nat → Nat
  | 0, cur => if cur == 0 then 1 else 0
  | steps + 1, cur =>
    let down := if cur > 0 then bratteliCount k_dS steps (cur - 1) else 0
    let up   := if cur < k_dS then bratteliCount k_dS steps (cur + 1) else 0
    down + up

theorem bratteli_intertwiner_dim_bound (k_dS steps : Nat) :
    ∀ cur : Nat, bratteliCount k_dS steps cur ≤ 2 ^ steps := by
  induction steps with
  | zero =>
    intro cur
    simp only [bratteliCount, Nat.pow_zero]
    split <;> omega
  | succ n ih =>
    intro cur
    simp only [bratteliCount]
    have hdown : (if cur > 0 then bratteliCount k_dS n (cur - 1) else 0) ≤ 2 ^ n := by
      split
      · exact ih (cur - 1)
      · exact Nat.zero_le _
    have hup : (if cur < k_dS then bratteliCount k_dS n (cur + 1) else 0) ≤ 2 ^ n := by
      split
      · exact ih (cur + 1)
      · exact Nat.zero_le _
    have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by
      rw [Nat.pow_succ]
      omega
    omega

theorem ds_verlinde_witness_k4_n6 : bratteliCount 4 6 0 = 5 := by decide
theorem ds_verlinde_witness_k4_n8 : bratteliCount 4 8 0 = 14 := by decide
theorem ds_verlinde_witness_k6_n8 : bratteliCount 6 8 0 = 14 := by decide
theorem ds_verlinde_witness_k8_n10 : bratteliCount 8 10 0 = 42 := by decide

/-- Finite observer-dressed de Sitter Hilbert dimension cap for cosmological horizon area
    `Lam * A_dS = twelve_pi`, minimum puncture area `a_min > 0`, and clock cutoff `N_clk`. -/
theorem ds_finite_observer_hilbert_bound
    (d_bulk d_clk N_clk k_dS N_punc a_min A_dS Lam twelve_pi : Nat)
    (h_clk : d_clk ≤ N_clk)
    (h_gap : 0 < a_min)
    (h_Lam : 0 < Lam)
    (h_area : N_punc * a_min ≤ A_dS)
    (h_AdS_Lam : Lam * A_dS = twelve_pi) :
    (N_punc ≤ twelve_pi / (Lam * a_min)) ∧
    (d_bulk * d_clk * bratteliCount k_dS N_punc 0 ≤
      d_bulk * N_clk * 2 ^ (twelve_pi / (Lam * a_min))) := by
  have h_Lam_a : 0 < Lam * a_min := Nat.mul_pos h_Lam h_gap
  have h_mul_area : N_punc * (Lam * a_min) ≤ twelve_pi := by
    calc N_punc * (Lam * a_min)
      _ = Lam * (N_punc * a_min) := by
          rw [Nat.mul_comm N_punc (Lam * a_min), Nat.mul_assoc, Nat.mul_comm a_min N_punc]
      _ ≤ Lam * A_dS := Nat.mul_le_mul_left Lam h_area
      _ = twelve_pi := h_AdS_Lam
  have hN : N_punc ≤ twelve_pi / (Lam * a_min) :=
    (Nat.le_div_iff_mul_le h_Lam_a).mpr h_mul_area
  have h_dim_int : bratteliCount k_dS N_punc 0 ≤ 2 ^ (twelve_pi / (Lam * a_min)) := by
    have h1 := bratteli_intertwiner_dim_bound k_dS N_punc 0
    have h2 : 2 ^ N_punc ≤ 2 ^ (twelve_pi / (Lam * a_min)) :=
      Nat.pow_le_pow_right (by omega) hN
    exact Nat.le_trans h1 h2
  have h_bulk_clk : d_bulk * d_clk ≤ d_bulk * N_clk := Nat.mul_le_mul_left d_bulk h_clk
  have h_total : d_bulk * d_clk * bratteliCount k_dS N_punc 0 ≤
      d_bulk * N_clk * 2 ^ (twelve_pi / (Lam * a_min)) :=
    Nat.mul_le_mul h_bulk_clk h_dim_int
  exact ⟨hN, h_total⟩

end DeSitterFiniteHilbert

end BridgeADsP2P4

#print axioms BridgeADsP2P4.sds_nariai_mass_ceiling
#print axioms BridgeADsP2P4.sds_vieta_cubic_identity
#print axioms BridgeADsP2P4.ds_area_deficit_for_bulk_mass
#print axioms BridgeADsP2P4.ds_cosmological_level_lock
#print axioms BridgeADsP2P4.clpw_typeII1_ds_max_entropy
#print axioms BridgeADsP2P4.sds_double_cutoff_nariai_covariance
#print axioms BridgeADsP2P4.horowitz_polchinski_entropy_crossing
#print axioms BridgeADsP2P4.p2_p4_compatibility_inequality
#print axioms BridgeADsP2P4.ds_finite_observer_hilbert_bound
