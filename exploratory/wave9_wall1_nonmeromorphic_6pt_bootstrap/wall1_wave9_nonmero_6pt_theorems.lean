/-!
Wave 9 Wall 1B: Formal Algebraic Theorems for Non-Meromorphic Unitarity-Capped
4D Graviton Dispersion, 6-Point Rank-1 Channel Factorization, Simultaneous Double-Soft
Commutativity, and Strong-Coupling / 6-Point Exclusion Conjunction.

Pure Lean 4.36.0 Init — zero external packages, zero sorry, zero warnings.
-/

namespace Wave9Wall1B

class OrderedCommRingOps (R : Type) where
  add : R → R → R
  neg : R → R
  mul : R → R → R
  zero : R
  one : R
  le : R → R → Prop
  lt : R → R → Prop
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_neg_cancel : ∀ a : R, add a (neg a) = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  zero_lt_one : lt zero one
  le_refl : ∀ a : R, le a a
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  le_antisymm : ∀ {a b : R}, le a b → le b a → a = b
  lt_iff_le_not_le : ∀ a b : R, lt a b ↔ (le a b ∧ ¬ le b a)
  le_total : ∀ a b : R, le a b ∨ le b a
  add_le_add_left : ∀ {a b : R} (c : R), le a b → le (add c a) (add c b)
  mul_nonneg : ∀ {a b : R}, le zero a → le zero b → le zero (mul a b)
  mul_pos : ∀ {a b : R}, lt zero a → lt zero b → lt zero (mul a b)

section Algebra

variable {R : Type} [OrderedCommRingOps R]

local infixl:65 " ⊞ " => OrderedCommRingOps.add
local prefix:100 "⊟" => OrderedCommRingOps.neg
local infixl:70 " ⊠ " => OrderedCommRingOps.mul
local notation "𝟘" => OrderedCommRingOps.zero
local notation "𝟙" => OrderedCommRingOps.one
local infix:50 " ≼ " => OrderedCommRingOps.le
local infix:50 " ≺ " => OrderedCommRingOps.lt

instance : Std.Associative (fun a b : R => a ⊞ b) := ⟨OrderedCommRingOps.add_assoc⟩
instance : Std.Commutative (fun a b : R => a ⊞ b) := ⟨OrderedCommRingOps.add_comm⟩
instance : Std.Associative (fun a b : R => a ⊠ b) := ⟨OrderedCommRingOps.mul_assoc⟩
instance : Std.Commutative (fun a b : R => a ⊠ b) := ⟨OrderedCommRingOps.mul_comm⟩

def subR (a b : R) : R := a ⊞ (⊟ b)
local infixl:65 " ⊟ " => subR

private theorem subR_def (a b : R) : a ⊟ b = a ⊞ (⊟ b) := rfl

private theorem add_zeroR (a : R) : a ⊞ 𝟘 = a := by
  rw [OrderedCommRingOps.add_comm, OrderedCommRingOps.zero_add]

private theorem neg_add_cancelR (a : R) : (⊟ a) ⊞ a = 𝟘 := by
  rw [OrderedCommRingOps.add_comm, OrderedCommRingOps.add_neg_cancel]

private theorem mul_oneR (a : R) : a ⊠ 𝟙 = a := by
  rw [OrderedCommRingOps.mul_comm, OrderedCommRingOps.one_mul]

private theorem right_distribR (a b c : R) : (a ⊞ b) ⊠ c = (a ⊠ c) ⊞ (b ⊠ c) := by
  rw [OrderedCommRingOps.mul_comm, OrderedCommRingOps.left_distrib,
      OrderedCommRingOps.mul_comm c a, OrderedCommRingOps.mul_comm c b]

private theorem add_left_cancelR {a b c : R} (h : c ⊞ a = c ⊞ b) : a = b := by
  calc
    a = 𝟘 ⊞ a := by rw [OrderedCommRingOps.zero_add]
    _ = ((⊟ c) ⊞ c) ⊞ a := by rw [neg_add_cancelR]
    _ = (⊟ c) ⊞ (c ⊞ a) := by rw [OrderedCommRingOps.add_assoc]
    _ = (⊟ c) ⊞ (c ⊞ b) := by rw [h]
    _ = ((⊟ c) ⊞ c) ⊞ b := by rw [OrderedCommRingOps.add_assoc]
    _ = 𝟘 ⊞ b := by rw [neg_add_cancelR]
    _ = b := OrderedCommRingOps.zero_add b

private theorem zero_mulR (a : R) : 𝟘 ⊠ a = 𝟘 := by
  have h : (𝟘 ⊠ a) ⊞ (𝟘 ⊠ a) = (𝟘 ⊠ a) ⊞ 𝟘 := by
    calc
      (𝟘 ⊠ a) ⊞ (𝟘 ⊠ a) = (𝟘 ⊞ 𝟘) ⊠ a := by rw [← right_distribR]
      _ = 𝟘 ⊠ a := by rw [OrderedCommRingOps.zero_add]
      _ = (𝟘 ⊠ a) ⊞ 𝟘 := by rw [add_zeroR]
  exact add_left_cancelR h

private theorem mul_zeroR (a : R) : a ⊠ 𝟘 = 𝟘 := by
  rw [OrderedCommRingOps.mul_comm]; exact zero_mulR a

private theorem neg_mul_leftR (a b : R) : (⊟ a) ⊠ b = ⊟ (a ⊠ b) := by
  have h : (a ⊠ b) ⊞ ((⊟ a) ⊠ b) = (a ⊠ b) ⊞ (⊟ (a ⊠ b)) := by
    calc
      (a ⊠ b) ⊞ ((⊟ a) ⊠ b) = (a ⊞ (⊟ a)) ⊠ b := by rw [← right_distribR]
      _ = 𝟘 ⊠ b := by rw [OrderedCommRingOps.add_neg_cancel]
      _ = 𝟘 := zero_mulR b
      _ = (a ⊠ b) ⊞ (⊟ (a ⊠ b)) := by rw [OrderedCommRingOps.add_neg_cancel]
  exact add_left_cancelR h

private theorem mul_neg_rightR (a b : R) : a ⊠ (⊟ b) = ⊟ (a ⊠ b) := by
  rw [OrderedCommRingOps.mul_comm, neg_mul_leftR, OrderedCommRingOps.mul_comm]

private theorem neg_negR (a : R) : ⊟ (⊟ a) = a := by
  have h : (⊟ a) ⊞ (⊟ (⊟ a)) = (⊟ a) ⊞ a := by
    rw [OrderedCommRingOps.add_neg_cancel, neg_add_cancelR]
  exact add_left_cancelR h

private theorem neg_zeroR : ⊟ (𝟘 : R) = 𝟘 := by
  have h : (𝟘 : R) ⊞ (⊟ 𝟘) = 𝟘 ⊞ 𝟘 := by
    rw [OrderedCommRingOps.add_neg_cancel, OrderedCommRingOps.zero_add]
  exact add_left_cancelR h

private theorem add_le_add_rightR {a b : R} (c : R) (h : a ≼ b) : (a ⊞ c) ≼ (b ⊞ c) := by
  rw [OrderedCommRingOps.add_comm a c, OrderedCommRingOps.add_comm b c]
  exact OrderedCommRingOps.add_le_add_left c h

private theorem add_le_addR {a b c d : R} (hab : a ≼ b) (hcd : c ≼ d) :
    (a ⊞ c) ≼ (b ⊞ d) :=
  OrderedCommRingOps.le_trans (add_le_add_rightR c hab) (OrderedCommRingOps.add_le_add_left b hcd)

private theorem le_iff_sub_nonnegR (a b : R) : a ≼ b ↔ 𝟘 ≼ (b ⊟ a) := by
  constructor
  · intro h
    have h1 : (a ⊞ (⊟ a)) ≼ (b ⊞ (⊟ a)) := add_le_add_rightR (⊟ a) h
    simpa [OrderedCommRingOps.add_neg_cancel, subR_def] using h1
  · intro h
    have h1 : (𝟘 ⊞ a) ≼ ((b ⊞ (⊟ a)) ⊞ a) := add_le_add_rightR a h
    rw [OrderedCommRingOps.zero_add, OrderedCommRingOps.add_assoc, neg_add_cancelR, add_zeroR] at h1
    exact h1

private theorem mul_le_mul_of_nonneg_leftR {a b c : R} (ha : 𝟘 ≼ a) (hbc : b ≼ c) :
    (a ⊠ b) ≼ (a ⊠ c) := by
  have hsub : 𝟘 ≼ (c ⊟ b) := (le_iff_sub_nonnegR b c).mp hbc
  have hmul : 𝟘 ≼ (a ⊠ (c ⊟ b)) := OrderedCommRingOps.mul_nonneg ha hsub
  have heq : a ⊠ (c ⊟ b) = (a ⊠ c) ⊟ (a ⊠ b) := by
    rw [subR_def, OrderedCommRingOps.left_distrib, mul_neg_rightR, subR_def]
  rw [heq] at hmul
  exact (le_iff_sub_nonnegR (a ⊠ b) (a ⊠ c)).mpr hmul

private theorem mul_le_mul_of_nonneg_rightR {a b c : R} (hc : 𝟘 ≼ c) (hab : a ≼ b) :
    (a ⊠ c) ≼ (b ⊠ c) := by
  rw [OrderedCommRingOps.mul_comm a c, OrderedCommRingOps.mul_comm b c]
  exact mul_le_mul_of_nonneg_leftR hc hab

private theorem sq_nonnegR (a : R) : 𝟘 ≼ (a ⊠ a) := by
  cases OrderedCommRingOps.le_total 𝟘 a with
  | inl ha => exact OrderedCommRingOps.mul_nonneg ha ha
  | inr ha =>
    have hna : 𝟘 ≼ ⊟ a := by
      have h1 : (a ⊞ (⊟ a)) ≼ (𝟘 ⊞ (⊟ a)) := add_le_add_rightR (⊟ a) ha
      rw [OrderedCommRingOps.add_neg_cancel, OrderedCommRingOps.zero_add] at h1
      exact h1
    have hsq : 𝟘 ≼ ((⊟ a) ⊠ (⊟ a)) := OrderedCommRingOps.mul_nonneg hna hna
    have heq : (⊟ a) ⊠ (⊟ a) = a ⊠ a := by
      rw [neg_mul_leftR, mul_neg_rightR, neg_negR]
    rw [heq] at hsq
    exact hsq

private theorem zero_le_oneR : (𝟘 : R) ≼ 𝟙 :=
  (OrderedCommRingOps.lt_iff_le_not_le 𝟘 𝟙).mp OrderedCommRingOps.zero_lt_one |>.1

private theorem lt_trans_le_left {a b c : R} (hab : a ≺ b) (hbc : b ≼ c) : a ≺ c := by
  have h1 := (OrderedCommRingOps.lt_iff_le_not_le a b).mp hab
  apply (OrderedCommRingOps.lt_iff_le_not_le a c).mpr
  refine ⟨OrderedCommRingOps.le_trans h1.1 hbc, ?_⟩
  intro hca
  exact h1.2 (OrderedCommRingOps.le_trans hbc hca)

private theorem le_lt_trans_left {a b c : R} (hab : a ≼ b) (hbc : b ≺ c) : a ≺ c := by
  have h2 := (OrderedCommRingOps.lt_iff_le_not_le b c).mp hbc
  apply (OrderedCommRingOps.lt_iff_le_not_le a c).mpr
  refine ⟨OrderedCommRingOps.le_trans hab h2.1, ?_⟩
  intro hca
  exact h2.2 (OrderedCommRingOps.le_trans hca hab)

def finSum (n : Nat) (f : Nat → R) : R :=
  match n with
  | 0 => 𝟘
  | k + 1 => finSum k f ⊞ f k

private theorem sum_nonneg_list (n : Nat) (f : Nat → R) (hf : ∀ i, i < n → 𝟘 ≼ f i) :
    𝟘 ≼ finSum n f := by
  induction n with
  | zero => exact OrderedCommRingOps.le_refl 𝟘
  | succ k ih =>
    have h_prev : 𝟘 ≼ finSum k f := ih (fun i hi => hf i (Nat.lt_succ_of_lt hi))
    have h_cur : 𝟘 ≼ f k := hf k (Nat.lt_succ_self k)
    have h_sum := add_le_addR h_prev h_cur
    simpa [finSum, OrderedCommRingOps.zero_add] using h_sum

theorem finSum_le_finSum (n : Nat) (f g : Nat → R)
    (hle : ∀ i, i < n → f i ≼ g i) : finSum n f ≼ finSum n g := by
  induction n with
  | zero =>
    change (𝟘 : R) ≼ 𝟘
    exact OrderedCommRingOps.le_refl 𝟘
  | succ k ih =>
    have h_prev : finSum k f ≼ finSum k g := ih (fun i hi => hle i (Nat.lt_succ_of_lt hi))
    have h_cur : f k ≼ g k := hle k (Nat.lt_succ_self k)
    exact add_le_addR h_prev h_cur

theorem finSum_mul_left (n : Nat) (c : R) (f : Nat → R) :
    c ⊠ finSum n f = finSum n (fun i => c ⊠ f i) := by
  induction n with
  | zero =>
    change c ⊠ 𝟘 = 𝟘
    exact mul_zeroR c
  | succ k ih =>
    change c ⊠ (finSum k f ⊞ f k) = finSum k (fun i => c ⊠ f i) ⊞ (c ⊠ f k)
    rw [OrderedCommRingOps.left_distrib, ih]

-- =========================================================================
-- Theorem 1: Elastic / Inelastic Partial-Wave Unitarity Disk
--   |f|^2 = (Re f)^2 + (Im f)^2 <= Im f  =>  0 <= Im f <= 1
--   and for f_2 = 2 f (S = 1 + i f_2), 0 <= Im f_2 <= 2.
-- =========================================================================

theorem partial_wave_unitarity_disk_bounds
    (re_f im_f : R)
    (h_disk : ((re_f ⊠ re_f) ⊞ (im_f ⊠ im_f)) ≼ im_f) :
    (𝟘 ≼ im_f) ∧ (im_f ≼ 𝟙) ∧ (𝟘 ≼ (im_f ⊞ im_f)) ∧ ((im_f ⊞ im_f) ≼ (𝟙 ⊞ 𝟙)) := by
  have h_re2 : 𝟘 ≼ (re_f ⊠ re_f) := sq_nonnegR re_f
  have h_im2 : 𝟘 ≼ (im_f ⊠ im_f) := sq_nonnegR im_f
  have h_sum_nonneg : 𝟘 ≼ ((re_f ⊠ re_f) ⊞ (im_f ⊠ im_f)) := by
    simpa [OrderedCommRingOps.zero_add] using add_le_addR h_re2 h_im2
  have h_im_nonneg : 𝟘 ≼ im_f := OrderedCommRingOps.le_trans h_sum_nonneg h_disk
  have h_im2_le_im : (im_f ⊠ im_f) ≼ im_f := by
    have h_le : (im_f ⊠ im_f) ≼ ((re_f ⊠ re_f) ⊞ (im_f ⊠ im_f)) := by
      simpa [OrderedCommRingOps.zero_add] using add_le_add_rightR (im_f ⊠ im_f) h_re2
    exact OrderedCommRingOps.le_trans h_le h_disk
  have h_im_le_one : im_f ≼ 𝟙 := by
    cases OrderedCommRingOps.le_total im_f 𝟙 with
    | inl hle => exact hle
    | inr hge =>
      -- If 1 <= im_f, check if 1 < im_f; if 1 == im_f then im_f <= 1 holds anyway
      cases OrderedCommRingOps.le_total 𝟙 im_f with
      | inl h1 =>
        have hlt_or_eq : (𝟙 ≺ im_f) ∨ (im_f ≼ 𝟙) := by
          by_cases hnot : im_f ≼ 𝟙
          · exact Or.inr hnot
          · exact Or.inl ((OrderedCommRingOps.lt_iff_le_not_le 𝟙 im_f).mpr ⟨h1, hnot⟩)
        cases hlt_or_eq with
        | inr hok => exact hok
        | inl h_one_lt =>
          have h_zero_lt_im : 𝟘 ≺ im_f :=
            lt_trans_le_left OrderedCommRingOps.zero_lt_one h1
          have h_sub_pos : 𝟘 ≺ (im_f ⊟ 𝟙) := by
            have hlt := (OrderedCommRingOps.lt_iff_le_not_le 𝟙 im_f).mp h_one_lt
            apply (OrderedCommRingOps.lt_iff_le_not_le 𝟘 (im_f ⊟ 𝟙)).mpr
            refine ⟨(le_iff_sub_nonnegR 𝟙 im_f).mp hlt.1, ?_⟩
            intro hle0
            have : im_f ≼ 𝟙 := by
              have h_add := add_le_add_rightR 𝟙 hle0
              rw [OrderedCommRingOps.zero_add, subR_def, OrderedCommRingOps.add_assoc, neg_add_cancelR, add_zeroR] at h_add
              exact h_add
            exact hlt.2 this
          have h_prod_pos : 𝟘 ≺ (im_f ⊠ (im_f ⊟ 𝟙)) :=
            OrderedCommRingOps.mul_pos h_zero_lt_im h_sub_pos
          have h_eq : im_f ⊠ (im_f ⊟ 𝟙) = (im_f ⊠ im_f) ⊟ im_f := by
            rw [subR_def, OrderedCommRingOps.left_distrib, mul_neg_rightR, mul_oneR, subR_def]
          rw [h_eq] at h_prod_pos
          have h_sub_le0 : ((im_f ⊠ im_f) ⊟ im_f) ≼ 𝟘 := by
            have hadd := add_le_add_rightR (⊟ im_f) h_im2_le_im
            rw [OrderedCommRingOps.add_neg_cancel] at hadd
            exact hadd
          have h_absurd := lt_trans_le_left h_prod_pos h_sub_le0
          have h_irrefl := (OrderedCommRingOps.lt_iff_le_not_le (𝟘 : R) 𝟘).mp h_absurd
          exact False.elim (h_irrefl.2 (OrderedCommRingOps.le_refl 𝟘))
      | inr hok => exact hok
  have h_2im_nonneg : 𝟘 ≼ (im_f ⊞ im_f) := by
    simpa [OrderedCommRingOps.zero_add] using add_le_addR h_im_nonneg h_im_nonneg
  have h_2im_le_2 : (im_f ⊞ im_f) ≼ (𝟙 ⊞ 𝟙) := add_le_addR h_im_le_one h_im_le_one
  exact ⟨h_im_nonneg, h_im_le_one, h_2im_nonneg, h_2im_le_2⟩

-- =========================================================================
-- Theorem 2: Monotone Feasible-Set Contraction & Dual Ceiling Propagation
--   Under Upper Unitarity Cap 0 <= w_i <= U (U_1 <= U_2)
-- =========================================================================

def BoxAdmissible {I : Type} (LinOK : (I → R) → Prop) (U : R) (w : I → R) : Prop :=
  LinOK w ∧ ∀ i : I, (𝟘 ≼ w i) ∧ (w i ≼ U)

theorem monotone_feasible_set_contraction_under_cap
    {I : Type} (LinOK : (I → R) → Prop) (U1 U2 : R) (hU : U1 ≼ U2) :
    ∀ w : I → R, BoxAdmissible LinOK U1 w → BoxAdmissible LinOK U2 w := by
  intro w hw
  refine ⟨hw.1, fun i => ⟨(hw.2 i).1, OrderedCommRingOps.le_trans (hw.2 i).2 hU⟩⟩

theorem monotone_dual_farkas_exclusion_under_cap
    (n : Nat) (U1 U2 : R) (hU : U1 ≼ U2) (v_pole : R) (cap_coeff : Nat → R)
    (h_cap_nn : ∀ i, i < n → 𝟘 ≼ cap_coeff i)
    (h_farkas_U2 : (U2 ⊠ finSum n cap_coeff) ≺ v_pole) :
    (U1 ⊠ finSum n cap_coeff) ≺ v_pole := by
  have h_sum_nn : 𝟘 ≼ finSum n cap_coeff := sum_nonneg_list n cap_coeff h_cap_nn
  have h_mono : (U1 ⊠ finSum n cap_coeff) ≼ (U2 ⊠ finSum n cap_coeff) :=
    mul_le_mul_of_nonneg_rightR h_sum_nn hU
  exact le_lt_trans_left h_mono h_farkas_U2

-- =========================================================================
-- Theorem 3: G_N M^2-Suppressed Integrated Spectral Weight & Ceiling Bound
--   If G_N * w_i <= U * mu_i and v_pole <= sum_i c_i w_i (c_i >= 0, G_N >= 0),
--   then G_N * v_pole <= U * sum_i c_i mu_i.
--   Therefore G_N * v_pole > U * sum_i c_i mu_i certifies infeasibility!
-- =========================================================================

theorem gn_m2_suppressed_spectral_weight_bound
    (n : Nat) (G_N U v_pole : R) (c w mu : Nat → R)
    (hGN : 𝟘 ≼ G_N)
    (hc : ∀ i, i < n → 𝟘 ≼ c i)
    (h_pole : v_pole ≼ finSum n (fun i => c i ⊠ w i))
    (h_unit : ∀ i, i < n → (G_N ⊠ w i) ≼ (U ⊠ mu i)) :
    (G_N ⊠ v_pole) ≼ (U ⊠ finSum n (fun i => c i ⊠ mu i)) := by
  have h1 : (G_N ⊠ v_pole) ≼ (G_N ⊠ finSum n (fun i => c i ⊠ w i)) :=
    mul_le_mul_of_nonneg_leftR hGN h_pole
  rw [finSum_mul_left] at h1
  have h2 : finSum n (fun i => G_N ⊠ (c i ⊠ w i)) ≼ finSum n (fun i => U ⊠ (c i ⊠ mu i)) := by
    apply finSum_le_finSum
    intro i hi
    have h_assoc1 : G_N ⊠ (c i ⊠ w i) = c i ⊠ (G_N ⊠ w i) := by
      rw [← OrderedCommRingOps.mul_assoc, OrderedCommRingOps.mul_comm G_N (c i), OrderedCommRingOps.mul_assoc]
    have h_assoc2 : U ⊠ (c i ⊠ mu i) = c i ⊠ (U ⊠ mu i) := by
      rw [← OrderedCommRingOps.mul_assoc, OrderedCommRingOps.mul_comm U (c i), OrderedCommRingOps.mul_assoc]
    rw [h_assoc1, h_assoc2]
    exact mul_le_mul_of_nonneg_leftR (hc i hi) (h_unit i hi)
  rw [← finSum_mul_left] at h1
  rw [← finSum_mul_left, ← finSum_mul_left] at h2
  exact OrderedCommRingOps.le_trans h1 h2

-- =========================================================================
-- Theorem 4: 6-Point 3-Particle Rank-1 Factorization Identity & Non-Factorizing Defect
--   On P_{123}^2 -> 0, M_{ab} = L_a * R_b satisfies det_2x2 = 0 identically;
--   any single-minus EH vanishing (R_1 = R_2 = 0) zeros the channel, while a
--   non-factorizing contact shift delta != 0 produces det = delta * L_2 * R_2 != 0.
-- =========================================================================

theorem six_pt_three_particle_rank1_factorization_identity
    (L1 L2 R1 R2 delta : R) :
    (((L1 ⊠ R1) ⊠ (L2 ⊠ R2)) ⊟ ((L1 ⊠ R2) ⊠ (L2 ⊠ R1)) = 𝟘) ∧
    ((((L1 ⊠ R1) ⊞ delta) ⊠ (L2 ⊠ R2)) ⊟ ((L1 ⊠ R2) ⊠ (L2 ⊠ R1)) = delta ⊠ (L2 ⊠ R2)) := by
  have h_comm_prod : (L1 ⊠ R1) ⊠ (L2 ⊠ R2) = (L1 ⊠ R2) ⊠ (L2 ⊠ R1) := by
    ac_rfl
  have h1 : ((L1 ⊠ R1) ⊠ (L2 ⊠ R2)) ⊟ ((L1 ⊠ R2) ⊠ (L2 ⊠ R1)) = 𝟘 := by
    rw [subR_def, h_comm_prod, OrderedCommRingOps.add_neg_cancel]
  have h2 : (((L1 ⊠ R1) ⊞ delta) ⊠ (L2 ⊠ R2)) ⊟ ((L1 ⊠ R2) ⊠ (L2 ⊠ R1)) = delta ⊠ (L2 ⊠ R2) := by
    rw [subR_def, right_distribR, OrderedCommRingOps.add_comm ((L1 ⊠ R1) ⊠ (L2 ⊠ R2)) (delta ⊠ (L2 ⊠ R2)),
        OrderedCommRingOps.add_assoc, h_comm_prod, OrderedCommRingOps.add_neg_cancel, add_zeroR]
  exact ⟨h1, h2⟩

-- =========================================================================
-- Theorem 5: Simultaneous Double-Soft Factorization & Commutator Identity
--   Expanding (S_5 + eps D_5)(S_6 + eps D_6) M_4 - (S_6 + eps D_6)(S_5 + eps D_5) M_4:
--   scalar leading soft factors commute identically (O(1) = 0), and O(eps)
--   commutator vanishes whenever leading scalars commute with subleading operators.
-- =========================================================================

theorem simultaneous_double_soft_commutator_identity
    (s5 s6 eps m4 d5_m4 d6_m4 d5_s6m4 d6_s5m4 d5d6_m4 d6d5_m4 : R)
    (h_leib5 : d5_s6m4 = s6 ⊠ d5_m4)
    (h_leib6 : d6_s5m4 = s5 ⊠ d6_m4) :
    (((s5 ⊠ (s6 ⊠ m4)) ⊞ (eps ⊠ ((s5 ⊠ d6_m4) ⊞ d5_s6m4)) ⊞ ((eps ⊠ eps) ⊠ d5d6_m4)) ⊟
     ((s6 ⊠ (s5 ⊠ m4)) ⊞ (eps ⊠ ((s6 ⊠ d5_m4) ⊞ d6_s5m4)) ⊞ ((eps ⊠ eps) ⊠ d6d5_m4))) =
    ((eps ⊠ eps) ⊠ (d5d6_m4 ⊟ d6d5_m4)) := by
  have h_lead : s5 ⊠ (s6 ⊠ m4) = s6 ⊠ (s5 ⊠ m4) := by ac_rfl
  have h_sub : (s5 ⊠ d6_m4) ⊞ d5_s6m4 = (s6 ⊠ d5_m4) ⊞ d6_s5m4 := by
    rw [h_leib5, h_leib6, OrderedCommRingOps.add_comm]
  rw [h_lead, h_sub, subR_def]
  let A := s6 ⊠ (s5 ⊠ m4)
  let B := eps ⊠ ((s6 ⊠ d5_m4) ⊞ d6_s5m4)
  let C1 := (eps ⊠ eps) ⊠ d5d6_m4
  let C2 := (eps ⊠ eps) ⊠ d6d5_m4
  have h_neg : ⊟ ((A ⊞ B) ⊞ C2) = (⊟ (A ⊞ B)) ⊞ (⊟ C2) := by
    have ha : ∀ x y : R, ⊟ (x ⊞ y) = (⊟ x) ⊞ (⊟ y) := by
      intro x y
      have hk : (x ⊞ y) ⊞ (⊟ (x ⊞ y)) = (x ⊞ y) ⊞ ((⊟ x) ⊞ (⊟ y)) := by
        rw [OrderedCommRingOps.add_neg_cancel]
        have hr : (x ⊞ y) ⊞ ((⊟ x) ⊞ (⊟ y)) = (x ⊞ (⊟ x)) ⊞ (y ⊞ (⊟ y)) := by ac_rfl
        rw [hr, OrderedCommRingOps.add_neg_cancel, OrderedCommRingOps.add_neg_cancel, OrderedCommRingOps.zero_add]
      exact add_left_cancelR hk
    exact ha (A ⊞ B) C2
  change ((A ⊞ B) ⊞ C1) ⊞ (⊟ ((A ⊞ B) ⊞ C2)) = (eps ⊠ eps) ⊠ (d5d6_m4 ⊟ d6d5_m4)
  rw [h_neg]
  have h_re : ((A ⊞ B) ⊞ C1) ⊞ ((⊟ (A ⊞ B)) ⊞ (⊟ C2)) =
      ((A ⊞ B) ⊞ (⊟ (A ⊞ B))) ⊞ (C1 ⊞ (⊟ C2)) := by ac_rfl
  rw [h_re, OrderedCommRingOps.add_neg_cancel, OrderedCommRingOps.zero_add]
  change ((eps ⊠ eps) ⊠ d5d6_m4) ⊞ (⊟ ((eps ⊠ eps) ⊠ d6d5_m4)) =
      (eps ⊠ eps) ⊠ (d5d6_m4 ⊟ d6d5_m4)
  rw [subR_def, OrderedCommRingOps.left_distrib, mul_neg_rightR]

-- =========================================================================
-- Theorem 6: Strong-Coupling & 6-Point Wall 1 Exclusion Conjunction
-- =========================================================================

structure Wave9Candidate (R : Type) where
  pass_unitarity_cap_2 : Bool
  pass_continuum_M_ceiling : Bool
  pass_4pt_n2_j4_positivity : Bool
  pass_5pt_6pt_factorization_soft : Bool
  pass_level4_cauchy : Bool

def Wave9AllGatesPass {R : Type} (c : Wave9Candidate R) : Prop :=
  c.pass_unitarity_cap_2 = true ∧
  c.pass_continuum_M_ceiling = true ∧
  c.pass_4pt_n2_j4_positivity = true ∧
  c.pass_5pt_6pt_factorization_soft = true ∧
  c.pass_level4_cauchy = true

theorem strong_coupling_and_6pt_exclusion_conjunction {R : Type}
    (c : Wave9Candidate R)
    (h_fail :
      c.pass_unitarity_cap_2 = false ∨
      c.pass_continuum_M_ceiling = false ∨
      c.pass_4pt_n2_j4_positivity = false ∨
      c.pass_5pt_6pt_factorization_soft = false ∨
      c.pass_level4_cauchy = false) :
    ¬ Wave9AllGatesPass c := by
  intro hpass
  rcases hpass with ⟨h1, h2, h3, h4, h5⟩
  rcases h_fail with f1 | f2 | f3 | f4 | f5
  · rw [f1] at h1; cases h1
  · rw [f2] at h2; cases h2
  · rw [f3] at h3; cases h3
  · rw [f4] at h4; cases h4
  · rw [f5] at h5; cases h5

end Algebra

-- =========================================================================
-- Concrete Non-Vacuous Instance Over Int
-- =========================================================================

instance : OrderedCommRingOps Int where
  add := Int.add
  neg := Int.neg
  mul := Int.mul
  zero := 0
  one := 1
  le := fun a b => a ≤ b
  lt := fun a b => a < b
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg_cancel := Int.add_right_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add
  zero_lt_one := by decide
  le_refl := Int.le_refl
  le_trans := @Int.le_trans
  le_antisymm := @Int.le_antisymm
  lt_iff_le_not_le := fun a b => by
    constructor
    · intro h
      omega
    · rintro ⟨hle, hnle⟩
      omega
  le_total := Int.le_total
  add_le_add_left := fun {_ _} c h => Int.add_le_add_left h c
  mul_nonneg := fun {_ _} ha hb => Int.mul_nonneg ha hb
  mul_pos := fun {_ _} ha hb => Int.mul_pos ha hb

example : (0 : Int) ≤ (1 : Int) ∧ (1 : Int) ≤ 1 := by
  have h := partial_wave_unitarity_disk_bounds (0 : Int) (1 : Int) (by change (0 * 0 + 1 * 1 : Int) ≤ 1; decide)
  exact ⟨h.1, h.2.1⟩

example : ¬ Wave9AllGatesPass (R := Int)
    ⟨true, false, true, false, true⟩ := by
  exact strong_coupling_and_6pt_exclusion_conjunction
    ⟨true, false, true, false, true⟩ (Or.inr (Or.inl rfl))

#print axioms partial_wave_unitarity_disk_bounds
#print axioms monotone_feasible_set_contraction_under_cap
#print axioms monotone_dual_farkas_exclusion_under_cap
#print axioms gn_m2_suppressed_spectral_weight_bound
#print axioms six_pt_three_particle_rank1_factorization_identity
#print axioms simultaneous_double_soft_commutator_identity
#print axioms strong_coupling_and_6pt_exclusion_conjunction

end Wave9Wall1B
