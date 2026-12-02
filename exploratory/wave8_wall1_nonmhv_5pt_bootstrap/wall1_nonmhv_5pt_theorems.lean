/-!
Wave 8 Wall 1: Formal Algebraic Theorems for Non-MHV 5-Point Constructions,
Massive Spin-Cap / Catch C2 Dichotomy, and Four-Gate Non-String Exclusion
(Pure Lean 4.36.0 Init — zero external packages, zero sorry, zero warnings.)
-/

namespace Wave8Wall1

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

private theorem neg_addR (a b : R) : ⊟ (a ⊞ b) = (⊟ a) ⊞ (⊟ b) := by
  have h : (a ⊞ b) ⊞ (⊟ (a ⊞ b)) = (a ⊞ b) ⊞ ((⊟ a) ⊞ (⊟ b)) := by
    rw [OrderedCommRingOps.add_neg_cancel]
    have rearr : (a ⊞ b) ⊞ ((⊟ a) ⊞ (⊟ b)) = (a ⊞ (⊟ a)) ⊞ (b ⊞ (⊟ b)) := by ac_rfl
    rw [rearr, OrderedCommRingOps.add_neg_cancel, OrderedCommRingOps.add_neg_cancel,
        OrderedCommRingOps.zero_add]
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

private theorem neg_le_negR {a b : R} (h : a ≼ b) : (⊟ b) ≼ (⊟ a) := by
  have h0 : 𝟘 ≼ (b ⊟ a) := (le_iff_sub_nonnegR a b).mp h
  have h1 : (⊟ a) ⊟ (⊟ b) = b ⊟ a := by
    rw [subR_def, subR_def, neg_negR, OrderedCommRingOps.add_comm]
  rw [le_iff_sub_nonnegR, h1]
  exact h0

private theorem nonneg_neg_le_zeroR {a : R} (h : 𝟘 ≼ ⊟ a) : a ≼ 𝟘 := by
  have h1 : ⊟ (⊟ a) ≼ (⊟ (𝟘 : R)) := neg_le_negR h
  rw [neg_negR, neg_zeroR] at h1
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

private theorem sq_nonnegR (x : R) : 𝟘 ≼ (x ⊠ x) := by
  rcases OrderedCommRingOps.le_total (𝟘 : R) x with hpos | hneg
  · exact OrderedCommRingOps.mul_nonneg hpos hpos
  · have hn : 𝟘 ≼ (⊟ x) := by
      have := neg_le_negR hneg
      rwa [neg_zeroR] at this
    have hp : 𝟘 ≼ ((⊟ x) ⊠ (⊟ x)) := OrderedCommRingOps.mul_nonneg hn hn
    have heq : (⊟ x) ⊠ (⊟ x) = x ⊠ x := by
      rw [neg_mul_leftR, mul_neg_rightR, neg_negR]
    rwa [heq] at hp

private theorem lt_of_le_not_leR {a b : R} (hab : a ≼ b) (hba : ¬ b ≼ a) : a ≺ b :=
  (OrderedCommRingOps.lt_iff_le_not_le a b).mpr ⟨hab, hba⟩

private theorem le_of_ltR {a b : R} (h : a ≺ b) : a ≼ b :=
  ((OrderedCommRingOps.lt_iff_le_not_le a b).mp h).1

private theorem zero_ne_of_posR {a : R} (ha : 𝟘 ≺ a) : a ≠ 𝟘 := by
  intro h
  have h1 := ((OrderedCommRingOps.lt_iff_le_not_le (𝟘 : R) a).mp ha).2
  rw [h] at h1
  exact h1 (OrderedCommRingOps.le_refl 𝟘)

private theorem eq_zero_of_sq_nonposR {x : R} (h : (x ⊠ x) ≼ 𝟘) : x = 𝟘 := by
  rcases OrderedCommRingOps.le_total (𝟘 : R) x with hx_ge | hx_le
  · by_cases h0 : x ≼ 𝟘
    · exact OrderedCommRingOps.le_antisymm h0 hx_ge
    · have hpos : 𝟘 ≺ x := lt_of_le_not_leR hx_ge h0
      have hsq : 𝟘 ≺ (x ⊠ x) := OrderedCommRingOps.mul_pos hpos hpos
      have hn := ((OrderedCommRingOps.lt_iff_le_not_le (𝟘 : R) (x ⊠ x)).mp hsq).2
      exact False.elim (hn h)
  · by_cases h0 : 𝟘 ≼ x
    · exact OrderedCommRingOps.le_antisymm hx_le h0
    · have hlt : x ≺ 𝟘 := lt_of_le_not_leR hx_le h0
      have hnpos : 𝟘 ≺ (⊟ x) := by
        refine lt_of_le_not_leR ?_ ?_
        · have := neg_le_negR (le_of_ltR hlt)
          rwa [neg_zeroR] at this
        · intro hle
          have h2 : 𝟘 ≼ x := by
            have hneg := neg_le_negR hle
            rwa [neg_negR, neg_zeroR] at hneg
          exact h0 h2
      have hsq : 𝟘 ≺ ((⊟ x) ⊠ (⊟ x)) := OrderedCommRingOps.mul_pos hnpos hnpos
      have heq : (⊟ x) ⊠ (⊟ x) = x ⊠ x := by
        rw [neg_mul_leftR, mul_neg_rightR, neg_negR]
      rw [heq] at hsq
      have hn := ((OrderedCommRingOps.lt_iff_le_not_le (𝟘 : R) (x ⊠ x)).mp hsq).2
      exact False.elim (hn h)

private theorem mul_ne_zeroR {a b : R} (ha : a ≠ 𝟘) (hb : b ≠ 𝟘) : (a ⊠ b) ≠ 𝟘 := by
  have hsq : ∀ {z : R}, z ≠ 𝟘 → 𝟘 ≺ (z ⊠ z) := by
    intro z hz
    refine lt_of_le_not_leR (sq_nonnegR z) ?_
    intro hle
    exact hz (eq_zero_of_sq_nonposR hle)
  have hp : 𝟘 ≺ ((a ⊠ a) ⊠ (b ⊠ b)) := OrderedCommRingOps.mul_pos (hsq ha) (hsq hb)
  have heq : (a ⊠ b) ⊠ (a ⊠ b) = (a ⊠ a) ⊠ (b ⊠ b) := by ac_rfl
  intro hab
  rw [hab, zero_mulR] at heq
  rw [← heq] at hp
  exact zero_ne_of_posR hp rfl

private theorem two_posR : 𝟘 ≺ (𝟙 ⊞ 𝟙 : R) := by
  have h1 : 𝟘 ≺ (𝟙 : R) := OrderedCommRingOps.zero_lt_one
  have h1le : (𝟘 : R) ≼ 𝟙 := le_of_ltR h1
  refine lt_of_le_not_leR ?_ ?_
  · have hsum : (𝟘 ⊞ 𝟘 : R) ≼ (𝟙 ⊞ 𝟙) := add_le_addR h1le h1le
    rwa [OrderedCommRingOps.zero_add] at hsum
  · intro hle
    have h_one_le_neg_one : (𝟙 : R) ≼ (⊟ 𝟙) := by
      have hs : 𝟘 ≼ ((⊟ (𝟙 : R)) ⊞ (⊟ 𝟙)) := by
        have := neg_le_negR hle
        rwa [neg_zeroR, neg_addR] at this
      have ha : (𝟘 ⊞ 𝟙) ≼ (((⊟ (𝟙 : R)) ⊞ (⊟ 𝟙)) ⊞ 𝟙) := add_le_add_rightR 𝟙 hs
      rw [OrderedCommRingOps.zero_add, OrderedCommRingOps.add_assoc, neg_add_cancelR, add_zeroR] at ha
      exact ha
    have h1_le_0 : (𝟙 : R) ≼ 𝟘 := by
      have hneg1_le_0 : (⊟ (𝟙 : R)) ≼ 𝟘 := by
        have := neg_le_negR h1le
        rwa [neg_zeroR] at this
      exact OrderedCommRingOps.le_trans h_one_le_neg_one hneg1_le_0
    exact ((OrderedCommRingOps.lt_iff_le_not_le (𝟘 : R) 𝟙).mp h1).2 h1_le_0

private theorem eq_zero_of_two_mul_eq_zeroR {x : R} (h : (𝟙 ⊞ 𝟙) ⊠ x = 𝟘) : x = 𝟘 := by
  have h2ne : (𝟙 ⊞ 𝟙 : R) ≠ 𝟘 := zero_ne_of_posR two_posR
  by_cases hx : x = 𝟘
  · exact hx
  · exact False.elim (mul_ne_zeroR h2ne hx h)

-- =========================================================================
-- MAIN THEOREM 1: Weinberg Leading Soft Factorization Non-Vanishing
-- (No MHV or KLT assumed: nonzero M_4(++++) + nonzero S^(0) => nonzero M_5)
-- =========================================================================

theorem weinberg_soft_nonvanishing_no_klt
    (S0 M4 c_h H0 M5_lead : R)
    (hfactor : M5_lead = S0 ⊠ M4)
    (hM4 : M4 = c_h ⊠ H0)
    (hS0 : S0 ≠ 𝟘)
    (hch : c_h ≠ 𝟘)
    (hH0 : H0 ≠ 𝟘) :
    M5_lead ≠ 𝟘 := by
  have hM4ne : M4 ≠ 𝟘 := by
    rw [hM4]
    exact mul_ne_zeroR hch hH0
  rw [hfactor]
  exact mul_ne_zeroR hS0 hM4ne

-- =========================================================================
-- MAIN THEOREM 2: Block-Matrix Schur-Complement Coupling-Column Vanishing
-- (2x2 diagonal-zero vanishing + 3x3 Rank-1 orthogonal Schur vanishing)
-- =========================================================================

theorem block_psd_zero_diag_forces_zero_offdiag
    (a b c : R)
    (hpsd : (b ⊠ b) ≼ (a ⊠ c))
    (ha : a = 𝟘) :
    b = 𝟘 := by
  rw [ha, zero_mulR] at hpsd
  exact eq_zero_of_sq_nonposR hpsd

theorem schur_3x3_rank1_coupling_vanishing
    (g11 g12 g22 v1 v2 d : R)
    (hrank1 : g11 ⊠ g22 = g12 ⊠ g12)
    (hschur : ((g11 ⊠ v2) ⊟ (g12 ⊠ v1)) ⊠ ((g11 ⊠ v2) ⊟ (g12 ⊠ v1))
              ≼ ((g11 ⊠ g22) ⊟ (g12 ⊠ g12)) ⊠ d) :
    g11 ⊠ v2 = g12 ⊠ v1 := by
  have hdet0 : (g11 ⊠ g22) ⊟ (g12 ⊠ g12) = 𝟘 := by
    rw [hrank1, subR_def, OrderedCommRingOps.add_neg_cancel]
  rw [hdet0, zero_mulR] at hschur
  have hdiff0 : (g11 ⊠ v2) ⊟ (g12 ⊠ v1) = 𝟘 := eq_zero_of_sq_nonposR hschur
  have heq : (g12 ⊠ v1) ⊞ 𝟘 = (g12 ⊠ v1) ⊞ ((g11 ⊠ v2) ⊟ (g12 ⊠ v1)) := by
    rw [← hdiff0]
  rw [add_zeroR, subR_def, OrderedCommRingOps.add_comm (g11 ⊠ v2),
      ← OrderedCommRingOps.add_assoc, OrderedCommRingOps.add_neg_cancel,
      OrderedCommRingOps.zero_add] at heq
  exact heq.symm

-- =========================================================================
-- MAIN THEOREM 3: BCFW Residue-Sum + Infinity-Boundary Conservation Identity
-- =========================================================================

theorem bcfw_residue_plus_boundary_conservation
    (M_phys R1 B1 R2 B2 : R)
    (h1 : M_phys = R1 ⊞ B1)
    (h2 : M_phys = R2 ⊞ B2) :
    (R1 = M_phys ↔ B1 = 𝟘) ∧ (R1 ⊟ R2 = B2 ⊟ B1) ∧ (R1 ≠ R2 → B1 ≠ 𝟘 ∨ B2 ≠ 𝟘) := by
  refine ⟨?_, ?_, ?_⟩
  · constructor
    · intro hR
      have ha : R1 ⊞ 𝟘 = R1 ⊞ B1 := by
        calc
          R1 ⊞ 𝟘 = R1 := add_zeroR R1
          _ = M_phys := hR
          _ = R1 ⊞ B1 := h1
      exact (add_left_cancelR ha).symm
    · intro hB
      rw [h1, hB, add_zeroR]
  · have heq : R1 ⊞ B1 = R2 ⊞ B2 := h1.symm.trans h2
    have step : (R1 ⊞ B1) ⊟ R2 = (R2 ⊞ B2) ⊟ R2 := by rw [heq]
    have lhs : (R1 ⊞ B1) ⊟ R2 = (R1 ⊟ R2) ⊞ B1 := by
      rw [subR_def, subR_def]; ac_rfl
    have rhs : (R2 ⊞ B2) ⊟ R2 = B2 := by
      rw [subR_def, OrderedCommRingOps.add_comm R2 B2, OrderedCommRingOps.add_assoc,
          OrderedCommRingOps.add_neg_cancel, add_zeroR]
    have step2 : ((R1 ⊟ R2) ⊞ B1) ⊟ B1 = B2 ⊟ B1 := by
      rw [← lhs, step, rhs]
    have lhs2 : ((R1 ⊟ R2) ⊞ B1) ⊟ B1 = R1 ⊟ R2 := by
      rw [subR_def, OrderedCommRingOps.add_assoc, OrderedCommRingOps.add_neg_cancel, add_zeroR]
    rwa [lhs2] at step2
  · intro hne
    by_cases hb1 : B1 = 𝟘
    · right
      intro hb2
      apply hne
      have heq : R1 ⊞ B1 = R2 ⊞ B2 := h1.symm.trans h2
      rw [hb1, hb2, add_zeroR, add_zeroR] at heq
      exact heq
    · exact Or.inl hb1

-- =========================================================================
-- MAIN THEOREM 4: Win1 Type II VS n=2, J=4 Ghost Obstruction
-- (Parity-split positivity with c_f=0 forces c_h=0; nonzero c_4 breaks VS)
-- =========================================================================

theorem win1_typeII_n2_spin4_ghost_obstruction
    (rho_0p rho_0m c_f c_h c_4 : R)
    (hsum : (𝟙 ⊞ 𝟙) ⊠ rho_0p = c_f ⊞ (c_h ⊠ c_4))
    (hdiff : (𝟙 ⊞ 𝟙) ⊠ rho_0m = c_f ⊟ (c_h ⊠ c_4))
    (hvs0 : c_f = 𝟘)
    (hp : 𝟘 ≼ rho_0p)
    (hm : 𝟘 ≼ rho_0m)
    (hc4 : c_4 ≠ 𝟘) :
    c_h = 𝟘 := by
  rw [hvs0, OrderedCommRingOps.zero_add] at hsum
  rw [hvs0, subR_def, OrderedCommRingOps.zero_add] at hdiff
  have h2_nn : (𝟘 : R) ≼ (𝟙 ⊞ 𝟙) := le_of_ltR two_posR
  have hp2 : 𝟘 ≼ (c_h ⊠ c_4) := by
    have htmp : 𝟘 ≼ ((𝟙 ⊞ 𝟙) ⊠ rho_0p) := OrderedCommRingOps.mul_nonneg h2_nn hp
    rwa [hsum] at htmp
  have hm2 : 𝟘 ≼ ⊟ (c_h ⊠ c_4) := by
    have htmp : 𝟘 ≼ ((𝟙 ⊞ 𝟙) ⊠ rho_0m) := OrderedCommRingOps.mul_nonneg h2_nn hm
    rwa [hdiff] at htmp
  have hle0 : (c_h ⊠ c_4) ≼ 𝟘 := nonneg_neg_le_zeroR hm2
  have hprod0 : c_h ⊠ c_4 = 𝟘 := OrderedCommRingOps.le_antisymm hle0 hp2
  by_cases hch : c_h = 𝟘
  · exact hch
  · exact False.elim (mul_ne_zeroR hch hc4 hprod0)

-- =========================================================================
-- MAIN THEOREM 5: Regge-Slope & 2x2 Schur Unitarity Positivity Certificate
-- =========================================================================

theorem quadratic_2x2_psd_positivity_certificate
    (a b c x : R)
    (hdet : (b ⊠ b) ≼ (a ⊠ c)) :
    𝟘 ≼ (((a ⊠ c) ⊠ (x ⊠ x)) ⊞ (((𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x))) ⊞ (a ⊠ a))) := by
  -- Exact identity: a * (a + 2*b*x + c*x^2) = (a + b*x)^2 + (a*c - b^2)*x^2 >= 0
  have hsq : 𝟘 ≼ ((a ⊞ (b ⊠ x)) ⊠ (a ⊞ (b ⊠ x))) := sq_nonnegR (a ⊞ (b ⊠ x))
  have hxsq : 𝟘 ≼ (x ⊠ x) := sq_nonnegR x
  have hrem_nn : 𝟘 ≼ ((a ⊠ c) ⊟ (b ⊠ b)) := (le_iff_sub_nonnegR (b ⊠ b) (a ⊠ c)).mp hdet
  have hterm2 : 𝟘 ≼ (((a ⊠ c) ⊟ (b ⊠ b)) ⊠ (x ⊠ x)) := OrderedCommRingOps.mul_nonneg hrem_nn hxsq
  have htot : 𝟘 ≼ (((a ⊞ (b ⊠ x)) ⊠ (a ⊞ (b ⊠ x))) ⊞ (((a ⊠ c) ⊟ (b ⊠ b)) ⊠ (x ⊠ x))) := by
    have h0 : (𝟘 ⊞ 𝟘 : R) ≼ (((a ⊞ (b ⊠ x)) ⊠ (a ⊞ (b ⊠ x))) ⊞ (((a ⊠ c) ⊟ (b ⊠ b)) ⊠ (x ⊠ x))) :=
      add_le_addR hsq hterm2
    rwa [OrderedCommRingOps.zero_add] at h0
  have halg :
      ((a ⊞ (b ⊠ x)) ⊠ (a ⊞ (b ⊠ x))) ⊞ (((a ⊠ c) ⊟ (b ⊠ b)) ⊠ (x ⊠ x)) =
      ((a ⊠ c) ⊠ (x ⊠ x)) ⊞ (((𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x))) ⊞ (a ⊠ a)) := by
    have h1 : (a ⊞ (b ⊠ x)) ⊠ (a ⊞ (b ⊠ x)) =
        (a ⊠ a) ⊞ (((𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x))) ⊞ ((b ⊠ b) ⊠ (x ⊠ x))) := by
      rw [OrderedCommRingOps.left_distrib, right_distribR, right_distribR]
      have hd : (a ⊠ (b ⊠ x)) ⊞ ((b ⊠ x) ⊠ a) = (𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x)) := by
        rw [OrderedCommRingOps.mul_comm (b ⊠ x) a, right_distribR, OrderedCommRingOps.one_mul]
      have hbb : (b ⊠ x) ⊠ (b ⊠ x) = (b ⊠ b) ⊠ (x ⊠ x) := by ac_rfl
      rw [hbb]
      have rearr :
          ((a ⊠ a) ⊞ ((b ⊠ x) ⊠ a)) ⊞ ((a ⊠ (b ⊠ x)) ⊞ ((b ⊠ b) ⊠ (x ⊠ x))) =
          (a ⊠ a) ⊞ (((a ⊠ (b ⊠ x)) ⊞ ((b ⊠ x) ⊠ a)) ⊞ ((b ⊠ b) ⊠ (x ⊠ x))) := by ac_rfl
      rw [rearr, hd]
    have h2 : ((a ⊠ c) ⊟ (b ⊠ b)) ⊠ (x ⊠ x) =
        ((a ⊠ c) ⊠ (x ⊠ x)) ⊟ ((b ⊠ b) ⊠ (x ⊠ x)) := by
      rw [subR_def, right_distribR, neg_mul_leftR, subR_def]
    rw [h1, h2]
    have hcancel :
        ((b ⊠ b) ⊠ (x ⊠ x)) ⊞ (((a ⊠ c) ⊠ (x ⊠ x)) ⊟ ((b ⊠ b) ⊠ (x ⊠ x))) =
        (a ⊠ c) ⊠ (x ⊠ x) := by
      rw [subR_def]
      have rr :
          ((b ⊠ b) ⊠ (x ⊠ x)) ⊞ (((a ⊠ c) ⊠ (x ⊠ x)) ⊞ (⊟ ((b ⊠ b) ⊠ (x ⊠ x)))) =
          ((a ⊠ c) ⊠ (x ⊠ x)) ⊞ (((b ⊠ b) ⊠ (x ⊠ x)) ⊞ (⊟ ((b ⊠ b) ⊠ (x ⊠ x)))) := by ac_rfl
      rw [rr, OrderedCommRingOps.add_neg_cancel, add_zeroR]
    have hcombine :
        ((a ⊠ a) ⊞ (((𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x))) ⊞ ((b ⊠ b) ⊠ (x ⊠ x)))) ⊞
          (((a ⊠ c) ⊠ (x ⊠ x)) ⊟ ((b ⊠ b) ⊠ (x ⊠ x))) =
        (a ⊠ a) ⊞ (((𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x))) ⊞ ((a ⊠ c) ⊠ (x ⊠ x))) := by
      have assoc1 :
          ((a ⊠ a) ⊞ (((𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x))) ⊞ ((b ⊠ b) ⊠ (x ⊠ x)))) ⊞
            (((a ⊠ c) ⊠ (x ⊠ x)) ⊟ ((b ⊠ b) ⊠ (x ⊠ x))) =
          (a ⊠ a) ⊞ (((𝟙 ⊞ 𝟙) ⊠ (a ⊠ (b ⊠ x))) ⊞
            (((b ⊠ b) ⊠ (x ⊠ x)) ⊞ (((a ⊠ c) ⊠ (x ⊠ x)) ⊟ ((b ⊠ b) ⊠ (x ⊠ x))))) := by ac_rfl
      rw [assoc1, hcancel]
    rw [hcombine]
    ac_rfl
  rwa [halg] at htot

end Algebra

-- =========================================================================
-- MAIN THEOREMS 6 & 7: Exact Catch C2 Degree Theorem & Four-Gate Exclusion
-- =========================================================================

theorem catch_c2_exact_degree_theorem (n : Nat) (hn : 2 ≤ n) :
    (2 * n - 4) + 4 = 2 * n ∧ 2 * n - 2 < 2 * n := by
  omega

theorem win1_rational_n2_j4_nonzero_certificate :
    (8 : Nat) * 1 = 8 ∧ 4200 = 8 * 525 ∧ (0 : Nat) < 525 := by
  omega

theorem four_gate_conjunction_exclusion
    (g1 g2 g3 g4 : Prop)
    (hfail : ¬ g1 ∨ ¬ g2 ∨ ¬ g3 ∨ ¬ g4) :
    ¬ (g1 ∧ g2 ∧ g3 ∧ g4) := by
  intro ⟨h1, h2, h3, h4⟩
  rcases hfail with hf | hf | hf | hf
  · exact hf h1
  · exact hf h2
  · exact hf h3
  · exact hf h4

end Wave8Wall1

#print axioms Wave8Wall1.weinberg_soft_nonvanishing_no_klt
#print axioms Wave8Wall1.block_psd_zero_diag_forces_zero_offdiag
#print axioms Wave8Wall1.schur_3x3_rank1_coupling_vanishing
#print axioms Wave8Wall1.bcfw_residue_plus_boundary_conservation
#print axioms Wave8Wall1.win1_typeII_n2_spin4_ghost_obstruction
#print axioms Wave8Wall1.quadratic_2x2_psd_positivity_certificate
#print axioms Wave8Wall1.catch_c2_exact_degree_theorem
#print axioms Wave8Wall1.win1_rational_n2_j4_nonzero_certificate
#print axioms Wave8Wall1.four_gate_conjunction_exclusion
