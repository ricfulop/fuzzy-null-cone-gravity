/-!
Wave 7A: Formal Algebraic Obstructions and Bounds for the 4D Graviton S-Matrix Bootstrap
(Pure Lean 4.36.0 Init — zero external packages, zero sorry, zero warnings.)
-/

namespace Wave7A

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

def subR (a b : R) : R := a ⊞ (⊟ b)
local infixl:65 " ⊟ₚ " => subR

instance instAssocAdd : Std.Associative (α := R) OrderedCommRingOps.add :=
  ⟨OrderedCommRingOps.add_assoc⟩

instance instCommAdd : Std.Commutative (α := R) OrderedCommRingOps.add :=
  ⟨OrderedCommRingOps.add_comm⟩

instance instAssocMul : Std.Associative (α := R) OrderedCommRingOps.mul :=
  ⟨OrderedCommRingOps.mul_assoc⟩

instance instCommMul : Std.Commutative (α := R) OrderedCommRingOps.mul :=
  ⟨OrderedCommRingOps.mul_comm⟩

theorem add_zeroR (a : R) : a ⊞ 𝟘 = a := by
  rw [OrderedCommRingOps.add_comm, OrderedCommRingOps.zero_add]

theorem neg_add_cancelR (a : R) : (⊟ a) ⊞ a = 𝟘 := by
  rw [OrderedCommRingOps.add_comm, OrderedCommRingOps.add_neg_cancel]

theorem mul_oneR (a : R) : a ⊠ 𝟙 = a := by
  rw [OrderedCommRingOps.mul_comm, OrderedCommRingOps.one_mul]

theorem right_distribR (a b c : R) : (a ⊞ b) ⊠ c = (a ⊠ c) ⊞ (b ⊠ c) := by
  rw [OrderedCommRingOps.mul_comm, OrderedCommRingOps.left_distrib,
      OrderedCommRingOps.mul_comm c a, OrderedCommRingOps.mul_comm c b]

theorem add_left_cancelR {a b c : R} (h : c ⊞ a = c ⊞ b) : a = b := by
  have h1 := congrArg (fun x => (⊟ c) ⊞ x) h
  rw [← OrderedCommRingOps.add_assoc, ← OrderedCommRingOps.add_assoc,
      neg_add_cancelR, OrderedCommRingOps.zero_add, OrderedCommRingOps.zero_add] at h1
  exact h1

theorem zero_mulR (a : R) : 𝟘 ⊠ a = 𝟘 := by
  have h : (𝟘 ⊠ a) ⊞ (𝟘 ⊠ a) = (𝟘 ⊠ a) ⊞ 𝟘 := by
    calc (𝟘 ⊠ a) ⊞ (𝟘 ⊠ a)
        = (𝟘 ⊞ 𝟘) ⊠ a := (right_distribR 𝟘 𝟘 a).symm
      _ = 𝟘 ⊠ a := by rw [OrderedCommRingOps.zero_add]
      _ = (𝟘 ⊠ a) ⊞ 𝟘 := (add_zeroR (𝟘 ⊠ a)).symm
  exact add_left_cancelR h

theorem mul_zeroR (a : R) : a ⊠ 𝟘 = 𝟘 := by
  rw [OrderedCommRingOps.mul_comm, zero_mulR]

theorem neg_eq_of_add_eq_zero {a b : R} (h : a ⊞ b = 𝟘) : ⊟ a = b := by
  have h1 := congrArg (fun x => x ⊞ (⊟ a)) h
  rw [OrderedCommRingOps.zero_add] at h1
  have h2 : (a ⊞ b) ⊞ (⊟ a) = b := by
    calc (a ⊞ b) ⊞ (⊟ a)
        = (b ⊞ a) ⊞ (⊟ a) := by rw [OrderedCommRingOps.add_comm a b]
      _ = b ⊞ (a ⊞ (⊟ a)) := OrderedCommRingOps.add_assoc b a (⊟ a)
      _ = b ⊞ 𝟘 := by rw [OrderedCommRingOps.add_neg_cancel]
      _ = b := add_zeroR b
  exact h1.symm.trans h2

theorem neg_negR (a : R) : ⊟ (⊟ a) = a :=
  neg_eq_of_add_eq_zero (neg_add_cancelR a)

theorem neg_zeroR : ⊟ (𝟘 : R) = 𝟘 :=
  neg_eq_of_add_eq_zero (add_zeroR 𝟘)

theorem neg_addR (a b : R) : ⊟ (a ⊞ b) = (⊟ a) ⊞ (⊟ b) := by
  apply neg_eq_of_add_eq_zero
  have h : (a ⊞ b) ⊞ ((⊟ a) ⊞ (⊟ b)) = (a ⊞ (⊟ a)) ⊞ (b ⊞ (⊟ b)) := by ac_rfl
  rw [h, OrderedCommRingOps.add_neg_cancel, OrderedCommRingOps.add_neg_cancel, add_zeroR]

theorem neg_mulR (a b : R) : (⊟ a) ⊠ b = ⊟ (a ⊠ b) := by
  apply Eq.symm
  apply neg_eq_of_add_eq_zero
  rw [← right_distribR, OrderedCommRingOps.add_neg_cancel, zero_mulR]

theorem mul_negR (a b : R) : a ⊠ (⊟ b) = ⊟ (a ⊠ b) := by
  rw [OrderedCommRingOps.mul_comm, neg_mulR, OrderedCommRingOps.mul_comm]

theorem subR_def (a b : R) : a ⊟ₚ b = a ⊞ (⊟ b) := rfl

theorem twoR_def (x : R) : (𝟙 ⊞ 𝟙) ⊠ x = x ⊞ x := by
  rw [right_distribR, OrderedCommRingOps.one_mul]

theorem le_of_ltR {a b : R} (h : a ≺ b) : a ≼ b :=
  ((OrderedCommRingOps.lt_iff_le_not_le a b).mp h).1

theorem not_le_of_ltR {a b : R} (h : a ≺ b) : ¬ (b ≼ a) :=
  ((OrderedCommRingOps.lt_iff_le_not_le a b).mp h).2

theorem lt_of_le_not_leR {a b : R} (hle : a ≼ b) (hn : ¬ (b ≼ a)) : a ≺ b :=
  (OrderedCommRingOps.lt_iff_le_not_le a b).mpr ⟨hle, hn⟩

theorem add_le_add_rightR {a b : R} (c : R) (h : a ≼ b) : a ⊞ c ≼ b ⊞ c := by
  rw [OrderedCommRingOps.add_comm a c, OrderedCommRingOps.add_comm b c]
  exact OrderedCommRingOps.add_le_add_left c h

theorem add_le_addR {a b c d : R} (hab : a ≼ b) (hcd : c ≼ d) : a ⊞ c ≼ b ⊞ d :=
  OrderedCommRingOps.le_trans (add_le_add_rightR c hab) (OrderedCommRingOps.add_le_add_left b hcd)

theorem add_nonnegR {a b : R} (ha : 𝟘 ≼ a) (hb : 𝟘 ≼ b) : 𝟘 ≼ a ⊞ b := by
  have h := add_le_addR ha hb
  rw [add_zeroR] at h
  exact h

theorem neg_le_negR {a b : R} (h : a ≼ b) : ⊟ b ≼ ⊟ a := by
  have h1 := OrderedCommRingOps.add_le_add_left (⊟ b) h
  have h2 := add_le_add_rightR (⊟ a) h1
  have hl : ((⊟ b) ⊞ a) ⊞ (⊟ a) = ⊟ b := by
    rw [OrderedCommRingOps.add_assoc, OrderedCommRingOps.add_neg_cancel, add_zeroR]
  have hr : ((⊟ b) ⊞ b) ⊞ (⊟ a) = ⊟ a := by
    rw [neg_add_cancelR, OrderedCommRingOps.zero_add]
  rw [hl, hr] at h2
  exact h2

theorem neg_nonneg_of_nonpos {a : R} (h : a ≼ 𝟘) : 𝟘 ≼ ⊟ a := by
  have h1 := neg_le_negR h
  rw [neg_zeroR] at h1
  exact h1

theorem nonpos_of_neg_nonneg {a : R} (h : 𝟘 ≼ ⊟ a) : a ≼ 𝟘 := by
  have h1 := neg_le_negR h
  rw [neg_zeroR, neg_negR] at h1
  exact h1

theorem sub_nonneg_iff {a b : R} : 𝟘 ≼ (a ⊟ₚ b) ↔ b ≼ a := by
  constructor
  · intro h
    have h1 := add_le_add_rightR b h
    rw [OrderedCommRingOps.zero_add, subR_def, OrderedCommRingOps.add_assoc,
        neg_add_cancelR, add_zeroR] at h1
    exact h1
  · intro h
    have h1 := add_le_add_rightR (⊟ b) h
    rw [OrderedCommRingOps.add_neg_cancel] at h1
    exact h1

theorem add_nonneg_iff_neg_le {a b : R} : 𝟘 ≼ a ⊞ b ↔ ⊟ a ≼ b := by
  constructor
  · intro h
    have h1 := OrderedCommRingOps.add_le_add_left (⊟ a) h
    rw [add_zeroR, ← OrderedCommRingOps.add_assoc, neg_add_cancelR,
        OrderedCommRingOps.zero_add] at h1
    exact h1
  · intro h
    have h1 := OrderedCommRingOps.add_le_add_left a h
    rw [OrderedCommRingOps.add_neg_cancel] at h1
    exact h1

theorem lt_of_lt_of_leR {a b c : R} (hab : a ≺ b) (hbc : b ≼ c) : a ≺ c := by
  apply lt_of_le_not_leR (OrderedCommRingOps.le_trans (le_of_ltR hab) hbc)
  intro hca
  exact not_le_of_ltR hab (OrderedCommRingOps.le_trans hbc hca)

theorem lt_of_le_of_ltR {a b c : R} (hab : a ≼ b) (hbc : b ≺ c) : a ≺ c := by
  apply lt_of_le_not_leR (OrderedCommRingOps.le_trans hab (le_of_ltR hbc))
  intro hca
  exact not_le_of_ltR hbc (OrderedCommRingOps.le_trans hca hab)

theorem add_lt_add_leftR {a b : R} (c : R) (h : a ≺ b) : c ⊞ a ≺ c ⊞ b := by
  apply lt_of_le_not_leR (OrderedCommRingOps.add_le_add_left c (le_of_ltR h))
  intro hba
  have h1 := OrderedCommRingOps.add_le_add_left (⊟ c) hba
  rw [← OrderedCommRingOps.add_assoc, ← OrderedCommRingOps.add_assoc,
      neg_add_cancelR, OrderedCommRingOps.zero_add, OrderedCommRingOps.zero_add] at h1
  exact not_le_of_ltR h h1

theorem add_lt_addR {a b c d : R} (hab : a ≺ b) (hcd : c ≺ d) : a ⊞ c ≺ b ⊞ d := by
  have h1 := add_lt_add_leftR c hab
  rw [OrderedCommRingOps.add_comm c a, OrderedCommRingOps.add_comm c b] at h1
  have h2 := add_lt_add_leftR b hcd
  exact lt_of_lt_of_leR h1 (le_of_ltR h2)

theorem neg_pos_of_lt_zero {a : R} (h : a ≺ 𝟘) : 𝟘 ≺ ⊟ a := by
  have h1 := add_lt_add_leftR (⊟ a) h
  rw [add_zeroR, neg_add_cancelR] at h1
  exact h1

theorem lt_zero_of_neg_pos {a : R} (h : 𝟘 ≺ ⊟ a) : a ≺ 𝟘 := by
  have h1 := add_lt_add_leftR a h
  rw [add_zeroR, OrderedCommRingOps.add_neg_cancel] at h1
  exact h1

theorem sub_lt_zero_of_lt {a b : R} (h : a ≺ b) : a ⊟ₚ b ≺ 𝟘 := by
  have h1 := add_lt_add_leftR (⊟ b) h
  rw [OrderedCommRingOps.add_comm (⊟ b) a, OrderedCommRingOps.add_comm (⊟ b) b,
      OrderedCommRingOps.add_neg_cancel] at h1
  exact h1

theorem mul_neg_posR {a b : R} (ha : a ≺ 𝟘) (hb : 𝟘 ≺ b) : a ⊠ b ≺ 𝟘 := by
  have hneg : 𝟘 ≺ ⊟ a := neg_pos_of_lt_zero ha
  have hmul : 𝟘 ≺ (⊟ a) ⊠ b := OrderedCommRingOps.mul_pos hneg hb
  rw [neg_mulR] at hmul
  exact lt_zero_of_neg_pos hmul

theorem mul_pos_negR {a b : R} (ha : 𝟘 ≺ a) (hb : b ≺ 𝟘) : a ⊠ b ≺ 𝟘 := by
  rw [OrderedCommRingOps.mul_comm]
  exact mul_neg_posR hb ha

theorem sq_nonnegR (x : R) : 𝟘 ≼ x ⊠ x := by
  rcases OrderedCommRingOps.le_total 𝟘 x with hx | hx
  · exact OrderedCommRingOps.mul_nonneg hx hx
  · have hnx : 𝟘 ≼ ⊟ x := neg_nonneg_of_nonpos hx
    have hsq : x ⊠ x = (⊟ x) ⊠ (⊟ x) := by
      rw [neg_mulR, mul_negR, neg_negR]
    rw [hsq]
    exact OrderedCommRingOps.mul_nonneg hnx hnx

theorem sq_pos_of_ne_zeroR {x : R} (hx : x ≠ 𝟘) : 𝟘 ≺ x ⊠ x := by
  rcases OrderedCommRingOps.le_total 𝟘 x with h | h
  · have hpos : 𝟘 ≺ x := lt_of_le_not_leR h (fun hle => hx (OrderedCommRingOps.le_antisymm hle h))
    exact OrderedCommRingOps.mul_pos hpos hpos
  · have hneg : x ≺ 𝟘 := lt_of_le_not_leR h (fun hle => hx (OrderedCommRingOps.le_antisymm h hle))
    have hnx : 𝟘 ≺ ⊟ x := neg_pos_of_lt_zero hneg
    have hsq : x ⊠ x = (⊟ x) ⊠ (⊟ x) := by
      rw [neg_mulR, mul_negR, neg_negR]
    rw [hsq]
    exact OrderedCommRingOps.mul_pos hnx hnx

theorem eq_zero_of_sq_nonposR {x : R} (h : x ⊠ x ≼ 𝟘) : x = 𝟘 := by
  rcases Classical.em (x = 𝟘) with hzero | hne
  · exact hzero
  · exfalso
    exact not_le_of_ltR (sq_pos_of_ne_zeroR hne) h

theorem mul_le_mul_of_nonneg_leftR {k a b : R} (hk : 𝟘 ≼ k) (hab : a ≼ b) :
    k ⊠ a ≼ k ⊠ b := by
  have hdiff : 𝟘 ≼ b ⊟ₚ a := sub_nonneg_iff.mpr hab
  have hprod : 𝟘 ≼ k ⊠ (b ⊟ₚ a) := OrderedCommRingOps.mul_nonneg hk hdiff
  rw [subR_def, OrderedCommRingOps.left_distrib, mul_negR] at hprod
  exact sub_nonneg_iff.mp hprod

theorem mul_le_mul_of_nonneg_rightR {k a b : R} (hk : 𝟘 ≼ k) (hab : a ≼ b) :
    a ⊠ k ≼ b ⊠ k := by
  rw [OrderedCommRingOps.mul_comm a k, OrderedCommRingOps.mul_comm b k]
  exact mul_le_mul_of_nonneg_leftR hk hab

theorem le_of_mul_le_mul_left_pos {k a b : R} (hk : 𝟘 ≺ k) (h : k ⊠ a ≼ k ⊠ b) :
    a ≼ b := by
  rcases OrderedCommRingOps.le_total a b with hab | hba
  · exact hab
  · rcases Classical.em (a = b) with heq | hne
    · rw [heq]
      exact OrderedCommRingOps.le_refl b
    · exfalso
      have hb_lt_a : b ≺ a := lt_of_le_not_leR hba (fun hab' => hne (OrderedCommRingOps.le_antisymm hab' hba))
      have hs := sub_lt_zero_of_lt hb_lt_a
      have heq : ⊟ (b ⊟ₚ a) = a ⊟ₚ b := by
        rw [subR_def, subR_def, neg_addR, neg_negR, OrderedCommRingOps.add_comm]
      have hsub : 𝟘 ≺ a ⊟ₚ b := by
        rw [← heq]
        exact neg_pos_of_lt_zero hs
      have hp : 𝟘 ≺ k ⊠ (a ⊟ₚ b) := OrderedCommRingOps.mul_pos hk hsub
      rw [subR_def, OrderedCommRingOps.left_distrib, mul_negR] at hp
      have hle : (k ⊠ a) ⊞ (⊟ (k ⊠ b)) ≼ 𝟘 := by
        have h2 := add_le_add_rightR (⊟ (k ⊠ b)) h
        rw [OrderedCommRingOps.add_neg_cancel] at h2
        exact h2
      exact not_le_of_ltR hp hle

theorem two_posR : 𝟘 ≺ (𝟙 ⊞ 𝟙 : R) := by
  have h := add_lt_addR (OrderedCommRingOps.zero_lt_one (R := R)) (OrderedCommRingOps.zero_lt_one (R := R))
  rw [add_zeroR] at h
  exact h

theorem zero_le_mul_iff_pos_left {k a : R} (hk : 𝟘 ≺ k) : (𝟘 ≼ k ⊠ a) ↔ (𝟘 ≼ a) := by
  constructor
  · intro h
    apply le_of_mul_le_mul_left_pos hk
    rw [mul_zeroR]
    exact h
  · intro h
    exact OrderedCommRingOps.mul_nonneg (le_of_ltR hk) h

/-!
## Theorem 1: Rank-1 / Type II zero-diagonal spectral matrix forces zero off-diagonal coupling
In the 4D coupled |hh>, |h sigma_1> partial-wave matrix [[g11, g12], [g12, g22]],
vanishing diagonal g11 = 0 (such as Type II VS single-minus rho_0+ = 0) and PSD determinant
g11 * g22 - g12^2 >= 0 force g12 = 0 (prohibiting nonzero a_3 or g_S24 couplings).
-/
theorem rank1_zero_diag_forces_zero_offdiag
    (g11 g22 g12 : R)
    (hz : g11 = 𝟘) (hdet : 𝟘 ≼ (g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12)) :
    g12 = 𝟘 := by
  rw [hz, zero_mulR, subR_def, OrderedCommRingOps.zero_add] at hdet
  exact eq_zero_of_sq_nonposR (nonpos_of_neg_nonneg hdet)

/-!
## Theorem 2: Exact Rank-1 Gram Perturbation Identity and Off-Diagonal Obstruction Lock
Expanding det([[a^2 + c*d11, ab + c*d12], [ab + c*d12, b^2 + c*d22]]) yields
c*(a^2*d22 + b^2*d11 - 2*ab*d12) + c^2*(d11*d22 - d12^2).
Whenever the tangent term vanishes and det(D) < 0, positivity forces c = 0.
-/
theorem rank1_gram_perturbation_identity_and_lock
    (a b d11 d12 d22 c : R) :
    (((a ⊠ a ⊞ c ⊠ d11) ⊠ (b ⊠ b ⊞ c ⊠ d22)) ⊟ₚ ((a ⊠ b ⊞ c ⊠ d12) ⊠ (a ⊠ b ⊞ c ⊠ d12)) =
      c ⊠ ((a ⊠ a ⊠ d22 ⊞ b ⊠ b ⊠ d11) ⊟ₚ ((𝟙 ⊞ 𝟙) ⊠ a ⊠ b ⊠ d12))
        ⊞ (c ⊠ c) ⊠ ((d11 ⊠ d22) ⊟ₚ (d12 ⊠ d12)))
    ∧
    (((a ⊠ a ⊠ d22 ⊞ b ⊠ b ⊠ d11) ⊟ₚ ((𝟙 ⊞ 𝟙) ⊠ a ⊠ b ⊠ d12) = 𝟘) →
      (d11 ⊠ d22 ≺ d12 ⊠ d12) →
      (𝟘 ≼ ((a ⊠ a ⊞ c ⊠ d11) ⊠ (b ⊠ b ⊞ c ⊠ d22)) ⊟ₚ ((a ⊠ b ⊞ c ⊠ d12) ⊠ (a ⊠ b ⊞ c ⊠ d12))) →
      c = 𝟘) := by
  have hid :
      ((a ⊠ a ⊞ c ⊠ d11) ⊠ (b ⊠ b ⊞ c ⊠ d22)) ⊟ₚ ((a ⊠ b ⊞ c ⊠ d12) ⊠ (a ⊠ b ⊞ c ⊠ d12)) =
      c ⊠ ((a ⊠ a ⊠ d22 ⊞ b ⊠ b ⊠ d11) ⊟ₚ ((𝟙 ⊞ 𝟙) ⊠ a ⊠ b ⊠ d12))
        ⊞ (c ⊠ c) ⊠ ((d11 ⊠ d22) ⊟ₚ (d12 ⊠ d12)) := by
    rw [twoR_def a]
    simp only [subR_def, OrderedCommRingOps.left_distrib, right_distribR,
               neg_addR, mul_negR]
    have hpair : ((a ⊠ a) ⊠ (b ⊠ b)) ⊞ (⊟ ((a ⊠ b) ⊠ (a ⊠ b))) = 𝟘 := by
      have heq : (a ⊠ a) ⊠ (b ⊠ b) = (a ⊠ b) ⊠ (a ⊠ b) := by ac_rfl
      rw [heq, OrderedCommRingOps.add_neg_cancel]
    have hlhs :
        ((((a ⊠ a) ⊠ (b ⊠ b) ⊞ (c ⊠ d11) ⊠ (b ⊠ b)) ⊞ ((a ⊠ a) ⊠ (c ⊠ d22) ⊞ (c ⊠ d11) ⊠ (c ⊠ d22))) ⊞
          (((⊟ ((a ⊠ b) ⊠ (a ⊠ b)) ⊞ (⊟ ((c ⊠ d12) ⊠ (a ⊠ b)))) ⊞
            ((⊟ ((a ⊠ b) ⊠ (c ⊠ d12))) ⊞ (⊟ ((c ⊠ d12) ⊠ (c ⊠ d12))))))) =
        (((a ⊠ a) ⊠ (b ⊠ b)) ⊞ (⊟ ((a ⊠ b) ⊠ (a ⊠ b)))) ⊞
          ((((c ⊠ d11) ⊠ (b ⊠ b)) ⊞ ((a ⊠ a) ⊠ (c ⊠ d22))) ⊞
            ((⊟ ((c ⊠ d12) ⊠ (a ⊠ b))) ⊞ (⊟ ((a ⊠ b) ⊠ (c ⊠ d12)))) ⊞
            (((c ⊠ d11) ⊠ (c ⊠ d22)) ⊞ (⊟ ((c ⊠ d12) ⊠ (c ⊠ d12))))) := by
      ac_rfl
    rw [hlhs, hpair, OrderedCommRingOps.zero_add]
    ac_rfl
  refine ⟨hid, ?_⟩
  intro htan hneg_det hpsd
  rw [hid, htan, mul_zeroR, OrderedCommRingOps.zero_add] at hpsd
  rcases Classical.em (c = 𝟘) with hc0 | hcne
  · exact hc0
  · exfalso
    have hcsq : 𝟘 ≺ c ⊠ c := sq_pos_of_ne_zeroR hcne
    have hsub : (d11 ⊠ d22) ⊟ₚ (d12 ⊠ d12) ≺ 𝟘 := sub_lt_zero_of_lt hneg_det
    have hlt : (c ⊠ c) ⊠ ((d11 ⊠ d22) ⊟ₚ (d12 ⊠ d12)) ≺ 𝟘 := mul_pos_negR hcsq hsub
    exact not_le_of_ltR hlt hpsd

/-!
## Theorem 3: Universal Elastic Gravitational Width Wall (c_Gamma >= 1/4)
At any narrow peak s = M_n^2, G_N cancels identically between residue and Im Pi_H,
so elastic unitarity restricts (c_Gamma, J) uniformly across couplings G_N > 0.
At the leading n=1, J=0 pole (M^4 = 1, c_{1,0} = 1), 1 <= 4 * c_Gamma (c_Gamma >= 1/4).
-/
theorem fwc_elastic_width_wall
    (G_N M4 c_nJ J_val c_Gamma : R) (hG : 𝟘 ≺ G_N) :
    (((G_N ⊠ M4 ⊠ c_nJ) ≼ (((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ J_val ⊞ 𝟙) ⊠ (c_Gamma ⊠ G_N))) ↔
      ((M4 ⊠ c_nJ) ≼ (((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ J_val ⊞ 𝟙) ⊠ c_Gamma)))
    ∧
    (((G_N ⊠ 𝟙 ⊠ 𝟙) ≼ (((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ 𝟘 ⊞ 𝟙) ⊠ (c_Gamma ⊠ G_N))) →
      𝟙 ≼ ((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ c_Gamma) := by
  have hequiv :
      ((G_N ⊠ M4 ⊠ c_nJ) ≼ (((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ J_val ⊞ 𝟙) ⊠ (c_Gamma ⊠ G_N))) ↔
      ((M4 ⊠ c_nJ) ≼ (((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ J_val ⊞ 𝟙) ⊠ c_Gamma)) := by
    have hl : G_N ⊠ M4 ⊠ c_nJ = G_N ⊠ (M4 ⊠ c_nJ) := by ac_rfl
    have hr :
        ((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ J_val ⊞ 𝟙) ⊠ (c_Gamma ⊠ G_N) =
        G_N ⊠ (((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ J_val ⊞ 𝟙) ⊠ c_Gamma) := by
      ac_rfl
    rw [hl, hr]
    exact ⟨le_of_mul_le_mul_left_pos hG, mul_le_mul_of_nonneg_leftR (le_of_ltR hG)⟩
  refine ⟨hequiv, ?_⟩
  intro hspec
  have heq1 : (G_N ⊠ 𝟙 ⊠ 𝟙) = G_N ⊠ 𝟙 := by
    rw [OrderedCommRingOps.mul_assoc, mul_oneR]
  have heq2 :
      ((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ ((𝟙 ⊞ 𝟙) ⊠ 𝟘 ⊞ 𝟙) ⊠ (c_Gamma ⊠ G_N) =
      G_N ⊠ (((𝟙 ⊞ 𝟙) ⊞ (𝟙 ⊞ 𝟙)) ⊠ c_Gamma) := by
    rw [mul_zeroR, OrderedCommRingOps.zero_add, mul_oneR]
    ac_rfl
  rw [heq1, heq2] at hspec
  exact le_of_mul_le_mul_left_pos hG hspec

/-!
## Theorem 4: Second-Sheet Ghost Persistence Under Gravitational Broadening
Any partial wave with negative residue c_ghost < 0 under positive gravitational width Gamma > 0
retains negative imaginary-part product c_ghost * Gamma < 0 on the real axis.
-/
theorem second_sheet_ghost_persistence
    (c_ghost Gamma : R) (hc : c_ghost ≺ 𝟘) (hGam : 𝟘 ≺ Gamma) :
    c_ghost ⊠ Gamma ≺ 𝟘 :=
  mul_neg_posR hc hGam

/-!
## Theorem 5: Regime-II 2x2 Sylvester PSD, Negative Direction Witness, and Diagonal Perturbation
Formalizes the exact coupled 2x2 discriminant criterion, destructive witness (-g12, g11),
and rank-shifting diagonal perturbation formula.
-/
theorem regime2_gram_discriminant_bound
    (g11 g12 g22 u v c d11 : R) :
    (g11 ⊠ (u ⊠ u ⊠ g11 ⊞ (𝟙 ⊞ 𝟙) ⊠ u ⊠ v ⊠ g12 ⊞ v ⊠ v ⊠ g22) =
      (u ⊠ g11 ⊞ v ⊠ g12) ⊠ (u ⊠ g11 ⊞ v ⊠ g12) ⊞ (v ⊠ v) ⊠ ((g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12)))
    ∧
    ((𝟘 ≺ g11) → (𝟘 ≼ (g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12)) →
      𝟘 ≼ (u ⊠ u ⊠ g11 ⊞ (𝟙 ⊞ 𝟙) ⊠ u ⊠ v ⊠ g12 ⊞ v ⊠ v ⊠ g22))
    ∧
    ((𝟘 ≺ g11) → ((g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12) ≺ 𝟘) →
      (((⊟ g12) ⊠ (⊟ g12) ⊠ g11 ⊞ (𝟙 ⊞ 𝟙) ⊠ (⊟ g12) ⊠ g11 ⊠ g12 ⊞ g11 ⊠ g11 ⊠ g22) ≺ 𝟘))
    ∧
    (((g11 ⊞ c ⊠ d11) ⊠ g22) ⊟ₚ (g12 ⊠ g12) = ((g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12)) ⊞ c ⊠ d11 ⊠ g22) := by
  have hsylv :
      g11 ⊠ (u ⊠ u ⊠ g11 ⊞ (𝟙 ⊞ 𝟙) ⊠ u ⊠ v ⊠ g12 ⊞ v ⊠ v ⊠ g22) =
      (u ⊠ g11 ⊞ v ⊠ g12) ⊠ (u ⊠ g11 ⊞ v ⊠ g12) ⊞ (v ⊠ v) ⊠ ((g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12)) := by
    rw [twoR_def u]
    simp only [subR_def, OrderedCommRingOps.left_distrib, right_distribR, mul_negR]
    have hcancel :
        ((v ⊠ g12) ⊠ (v ⊠ g12)) ⊞ (⊟ ((v ⊠ v) ⊠ (g12 ⊠ g12))) = 𝟘 := by
      have heq : (v ⊠ g12) ⊠ (v ⊠ g12) = (v ⊠ v) ⊠ (g12 ⊠ g12) := by ac_rfl
      rw [heq, OrderedCommRingOps.add_neg_cancel]
    have hrhs :
        (((u ⊠ g11) ⊠ (u ⊠ g11) ⊞ (v ⊠ g12) ⊠ (u ⊠ g11)) ⊞
          ((u ⊠ g11) ⊠ (v ⊠ g12) ⊞ (v ⊠ g12) ⊠ (v ⊠ g12))) ⊞
          ((v ⊠ v) ⊠ (g11 ⊠ g22) ⊞ ⊟ ((v ⊠ v) ⊠ (g12 ⊠ g12))) =
        (((v ⊠ g12) ⊠ (v ⊠ g12)) ⊞ (⊟ ((v ⊠ v) ⊠ (g12 ⊠ g12)))) ⊞
          (((u ⊠ g11) ⊠ (u ⊠ g11)) ⊞ ((v ⊠ g12) ⊠ (u ⊠ g11)) ⊞
            ((u ⊠ g11) ⊠ (v ⊠ g12)) ⊞ ((v ⊠ v) ⊠ (g11 ⊠ g22))) := by
      ac_rfl
    rw [hrhs, hcancel, OrderedCommRingOps.zero_add]
    ac_rfl
  refine ⟨hsylv, ?_, ?_, ?_⟩
  · intro hg11 hdet
    have hrhs :
        𝟘 ≼ (u ⊠ g11 ⊞ v ⊠ g12) ⊠ (u ⊠ g11 ⊞ v ⊠ g12) ⊞ (v ⊠ v) ⊠ ((g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12)) := by
      apply add_nonnegR (sq_nonnegR _)
      exact OrderedCommRingOps.mul_nonneg (sq_nonnegR _) hdet
    rw [← hsylv] at hrhs
    exact (zero_le_mul_iff_pos_left hg11).mp hrhs
  · intro hg11 hdet_neg
    have hval :
        ((⊟ g12) ⊠ (⊟ g12) ⊠ g11 ⊞ (𝟙 ⊞ 𝟙) ⊠ (⊟ g12) ⊠ g11 ⊠ g12 ⊞ g11 ⊠ g11 ⊠ g22) =
        g11 ⊠ ((g11 ⊠ g22) ⊟ₚ (g12 ⊠ g12)) := by
      rw [twoR_def (⊟ g12)]
      simp only [subR_def, right_distribR, neg_mulR, mul_negR, neg_negR]
      have hpair : (g12 ⊠ g12 ⊠ g11) ⊞ (⊟ (g12 ⊠ g11 ⊠ g12)) = 𝟘 := by
        have heq : g12 ⊠ g12 ⊠ g11 = g12 ⊠ g11 ⊠ g12 := by ac_rfl
        rw [heq, OrderedCommRingOps.add_neg_cancel]
      have hl :
          ((g12 ⊠ g12 ⊠ g11 ⊞ ((⊟ (g12 ⊠ g11 ⊠ g12)) ⊞ (⊟ (g12 ⊠ g11 ⊠ g12)))) ⊞
            g11 ⊠ g11 ⊠ g22) =
          ((g12 ⊠ g12 ⊠ g11) ⊞ (⊟ (g12 ⊠ g11 ⊠ g12))) ⊞
            ((g11 ⊠ g11 ⊠ g22) ⊞ (⊟ (g12 ⊠ g11 ⊠ g12))) := by
        ac_rfl
      rw [hl, hpair, OrderedCommRingOps.zero_add, OrderedCommRingOps.left_distrib, mul_negR]
      ac_rfl
    rw [hval]
    exact mul_pos_negR hg11 hdet_neg
  · rw [subR_def, subR_def, right_distribR]
    ac_rfl

/-!
## Theorem 6: Helicity-Split Parity Window and 2x2 Coupled Determinant Bound
For 2*rho_0+ = c_f + c_h and 2*rho_0- = c_f - c_h, parity-split positivity holds iff
-c_f <= c_h <= c_f, and any coupled PSD block K^2*g04^2 <= rho_0+*rho_4+ forces
K^2*g04^2 <= c_f*rho_4+ even across helicity mixing.
-/
theorem helicity_split_2x2_psd
    (rho_0p rho_0m rho_4p c_f c_h K g04 : R)
    (hsum : (𝟙 ⊞ 𝟙) ⊠ rho_0p = c_f ⊞ c_h)
    (hdiff : (𝟙 ⊞ 𝟙) ⊠ rho_0m = c_f ⊟ₚ c_h) :
    ((𝟘 ≼ rho_0p ∧ 𝟘 ≼ rho_0m) ↔ ((⊟ c_f) ≼ c_h ∧ c_h ≼ c_f))
    ∧
    ((𝟘 ≼ rho_0m) → (𝟘 ≼ rho_4p) →
      ((K ⊠ K) ⊠ (g04 ⊠ g04) ≼ rho_0p ⊠ rho_4p) →
      ((K ⊠ K) ⊠ (g04 ⊠ g04) ≼ c_f ⊠ rho_4p)) := by
  have htwo : 𝟘 ≺ (𝟙 ⊞ 𝟙 : R) := two_posR
  have hiff : (𝟘 ≼ rho_0p ∧ 𝟘 ≼ rho_0m) ↔ ((⊟ c_f) ≼ c_h ∧ c_h ≼ c_f) := by
    have h1 : 𝟘 ≼ rho_0p ↔ (⊟ c_f) ≼ c_h := by
      calc 𝟘 ≼ rho_0p
          ↔ 𝟘 ≼ (𝟙 ⊞ 𝟙) ⊠ rho_0p := (zero_le_mul_iff_pos_left htwo).symm
        _ ↔ 𝟘 ≼ c_f ⊞ c_h := by rw [hsum]
        _ ↔ (⊟ c_f) ≼ c_h := add_nonneg_iff_neg_le
    have h2 : 𝟘 ≼ rho_0m ↔ c_h ≼ c_f := by
      calc 𝟘 ≼ rho_0m
          ↔ 𝟘 ≼ (𝟙 ⊞ 𝟙) ⊠ rho_0m := (zero_le_mul_iff_pos_left htwo).symm
        _ ↔ 𝟘 ≼ c_f ⊟ₚ c_h := by rw [hdiff]
        _ ↔ c_h ≼ c_f := sub_nonneg_iff
    exact ⟨fun ⟨hp, hm⟩ => ⟨h1.mp hp, h2.mp hm⟩, fun ⟨hl, hr⟩ => ⟨h1.mpr hl, h2.mpr hr⟩⟩
  refine ⟨hiff, ?_⟩
  intro hm_nn h4p_nn hpsd
  have h2m_nn : 𝟘 ≼ (𝟙 ⊞ 𝟙) ⊠ rho_0m := OrderedCommRingOps.mul_nonneg (le_of_ltR htwo) hm_nn
  have hle_two : (𝟙 ⊞ 𝟙) ⊠ rho_0p ≼ (𝟙 ⊞ 𝟙) ⊠ c_f := by
    have hadd := OrderedCommRingOps.add_le_add_left ((𝟙 ⊞ 𝟙) ⊠ rho_0p) h2m_nn
    rw [add_zeroR] at hadd
    have hsum2 : (𝟙 ⊞ 𝟙) ⊠ rho_0p ⊞ (𝟙 ⊞ 𝟙) ⊠ rho_0m = (𝟙 ⊞ 𝟙) ⊠ c_f := by
      rw [hsum, hdiff, subR_def]
      have hc : (c_f ⊞ c_h) ⊞ (c_f ⊞ (⊟ c_h)) = (c_f ⊞ c_f) ⊞ (c_h ⊞ (⊟ c_h)) := by ac_rfl
      rw [hc, OrderedCommRingOps.add_neg_cancel, add_zeroR, ← twoR_def c_f]
    rw [hsum2] at hadd
    exact hadd
  have hrho_le_cf : rho_0p ≼ c_f := le_of_mul_le_mul_left_pos htwo hle_two
  exact OrderedCommRingOps.le_trans hpsd (mul_le_mul_of_nonneg_rightR h4p_nn hrho_le_cf)

end Algebra

/-! ## Non-vacuity witness on Int + Axiom Audit -/
instance instOrderedCommRingInt : OrderedCommRingOps Int where
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  zero := 0
  one := 1
  le := (· ≤ ·)
  lt := (· < ·)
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
  le_trans := Int.le_trans
  le_antisymm := Int.le_antisymm
  lt_iff_le_not_le := fun a b => by omega
  le_total := fun a b => by
    rcases Int.lt_trichotomy a b with hlt | heq | hgt
    · exact Or.inl (Int.le_of_lt hlt)
    · rw [heq]; exact Or.inl (Int.le_refl b)
    · exact Or.inr (Int.le_of_lt hgt)
  add_le_add_left := fun c h => Int.add_le_add_left h c
  mul_nonneg := Int.mul_nonneg
  mul_pos := Int.mul_pos

#print axioms rank1_zero_diag_forces_zero_offdiag
#print axioms rank1_gram_perturbation_identity_and_lock
#print axioms fwc_elastic_width_wall
#print axioms second_sheet_ghost_persistence
#print axioms regime2_gram_discriminant_bound
#print axioms helicity_split_2x2_psd

end Wave7A
