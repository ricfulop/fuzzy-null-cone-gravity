/-
  Formal Lean 4.36.0 Certificate for Observer-Dressed Crossed-Product Covariance
  of Causal-Diamond Projectors (Resolving Paper II Propositions 2 & 3).

  Zero external dependencies (pure Lean 4 core `Init`), zero `sorry`:
    /Users/ricfulop/.elan/bin/lean observer_dressed_prop3.lean

  Theorems proved:
    1. `unitary_dressing_preserves_commutator`: Unitary observer-clock dressing
       K_tilde = U_inv * K * U preserves the exact Lorentz algebra commutator
       [K_x, K_y] -> [K_tilde_x, K_tilde_y] = U_inv * [K_x, K_y] * U.
    2. `dressed_commuting_projector_zero_defect`: For any idempotent projector P_cov
       commuting with dressed generators [P_cov, Kx] = [P_cov, Ky] = 0 (such as
       the Type II_infty total-cost projector 1_{Q_grav + q <= B}), the exact
       Proposition 3 compression defect vanishes identically:
         [P_cov Kx P_cov, P_cov Ky P_cov] - P_cov [Kx, Ky] P_cov = 0.
    3. `prop3_compression_identity`: Exact finite-operator identity for ANY idempotent P:
         [P x P, P y P] - P [x, y] P = - (P x (1 - P) y P) + (P y (1 - P) x P).
    4. `typeII1_floor_defect_decomposition`: Splitting the Type II_1 projector as
       P_II1 = P_cov * P_ge0 where P_cov commutes with Kx, Ky, P_ge0 and P_ge0^2 = P_ge0,
       every bulk/upper-budget defect vanishes identically and the residual defect
       reduces PURELY to the observer-clock floor (1 - P_ge0) boundary commutator:
         [P_II1 Kx P_II1, P_II1 Ky P_II1] - P_II1 [Kx, Ky] P_II1
           = - (P_II1 Kx (1 - P_ge0) Ky P_II1) + (P_II1 Ky (1 - P_ge0) Kx P_II1).
    5. `clock_headroom_annihilates_floor_defect`: Whenever a dressed clock-state projector V
       satisfies (1 - P_ge0) Kx P_II1 V = 0 and (1 - P_ge0) Ky P_II1 V = 0 (i.e. clock
       support lies strictly above the transition step Delta omega), even the finite-trace
       Type II_1 compression defect annihilates V identically:
         defect(P_II1, Kx, Ky) * V = 0.
-/

namespace ObserverDressedCovariance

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

section Algebra

variable {A : Type u} [R : AssocRingOps A]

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

private theorem sub_self_zero (a : A) : (a -ₐ a) = zero := by
  rw [sub_eq_add_neg, add_neg]

private theorem neg_zero_eq : (-ₐ (zero : A)) = zero := by
  have h := add_neg (zero : A)
  rw [zero_add] at h
  exact h

private theorem neg_neg_eq (a : A) : (-ₐ (-ₐ a)) = a := by
  have h : (-ₐ a +ₐ (-ₐ (-ₐ a))) = (-ₐ a +ₐ a) := by
    rw [add_neg, add_comm (-ₐ a) a, add_neg]
  have h1 : (a +ₐ (-ₐ a +ₐ (-ₐ (-ₐ a)))) = (a +ₐ (-ₐ a +ₐ a)) := by
    rw [h]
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
    _ = ((((P *ₐ x) *ₐ P) *ₐ P) *ₐ (y *ₐ P)) := by ac_rfl
    _ = (((P *ₐ x) *ₐ (P *ₐ P)) *ₐ (y *ₐ P)) := by
          rw [mul_assoc (P *ₐ x) P P]
    _ = (((P *ₐ x) *ₐ P) *ₐ (y *ₐ P)) := by rw [hP2]

theorem unitary_dressing_preserves_commutator
    (U U_inv Kx Ky : A)
    (hUU : U *ₐ U_inv = one) :
    comm ((U_inv *ₐ Kx) *ₐ U) ((U_inv *ₐ Ky) *ₐ U) =
      ((U_inv *ₐ comm Kx Ky) *ₐ U) := by
  unfold comm
  have t1 :
      (((U_inv *ₐ Kx) *ₐ U) *ₐ ((U_inv *ₐ Ky) *ₐ U)) =
        ((U_inv *ₐ (Kx *ₐ Ky)) *ₐ U) := by
    calc (((U_inv *ₐ Kx) *ₐ U) *ₐ ((U_inv *ₐ Ky) *ₐ U))
      _ = ((U_inv *ₐ Kx) *ₐ ((U *ₐ U_inv) *ₐ (Ky *ₐ U))) := by ac_rfl
      _ = ((U_inv *ₐ Kx) *ₐ (one *ₐ (Ky *ₐ U))) := by rw [hUU]
      _ = ((U_inv *ₐ (Kx *ₐ Ky)) *ₐ U) := by rw [one_mul]; ac_rfl
  have t2 :
      (((U_inv *ₐ Ky) *ₐ U) *ₐ ((U_inv *ₐ Kx) *ₐ U)) =
        ((U_inv *ₐ (Ky *ₐ Kx)) *ₐ U) := by
    calc (((U_inv *ₐ Ky) *ₐ U) *ₐ ((U_inv *ₐ Kx) *ₐ U))
      _ = ((U_inv *ₐ Ky) *ₐ ((U *ₐ U_inv) *ₐ (Kx *ₐ U))) := by ac_rfl
      _ = ((U_inv *ₐ Ky) *ₐ (one *ₐ (Kx *ₐ U))) := by rw [hUU]
      _ = ((U_inv *ₐ (Ky *ₐ Kx)) *ₐ U) := by rw [one_mul]; ac_rfl
  rw [t1, t2]
  rw [sub_eq_add_neg, sub_eq_add_neg, left_distrib, right_distrib, mul_neg, neg_mul]

theorem dressed_commuting_projector_zero_defect
    (P Kx Ky : A)
    (hP2 : P *ₐ P = P)
    (hPx : P *ₐ Kx = Kx *ₐ P)
    (hPy : P *ₐ Ky = Ky *ₐ P) :
    defect P Kx Ky = zero := by
  unfold defect comm
  have hx : ((P *ₐ Kx) *ₐ P) = (P *ₐ Kx) := by
    calc ((P *ₐ Kx) *ₐ P)
      _ = (Kx *ₐ (P *ₐ P)) := by rw [hPx, mul_assoc Kx P P]
      _ = (Kx *ₐ P) := by rw [hP2]
      _ = (P *ₐ Kx) := hPx.symm
  have hy : ((P *ₐ Ky) *ₐ P) = (P *ₐ Ky) := by
    calc ((P *ₐ Ky) *ₐ P)
      _ = (Ky *ₐ (P *ₐ P)) := by rw [hPy, mul_assoc Ky P P]
      _ = (Ky *ₐ P) := by rw [hP2]
      _ = (P *ₐ Ky) := hPy.symm
  have h1 : ((P *ₐ Kx) *ₐ (P *ₐ Ky)) = ((P *ₐ (Kx *ₐ Ky)) *ₐ P) := by
    calc ((P *ₐ Kx) *ₐ (P *ₐ Ky))
      _ = (P *ₐ (Kx *ₐ (P *ₐ Ky))) := by ac_rfl
      _ = (P *ₐ (Kx *ₐ (Ky *ₐ P))) := by rw [hPy]
      _ = ((P *ₐ (Kx *ₐ Ky)) *ₐ P) := by ac_rfl
  have h2 : ((P *ₐ Ky) *ₐ (P *ₐ Kx)) = ((P *ₐ (Ky *ₐ Kx)) *ₐ P) := by
    calc ((P *ₐ Ky) *ₐ (P *ₐ Kx))
      _ = (P *ₐ (Ky *ₐ (P *ₐ Kx))) := by ac_rfl
      _ = (P *ₐ (Ky *ₐ (Kx *ₐ P))) := by rw [hPx]
      _ = ((P *ₐ (Ky *ₐ Kx)) *ₐ P) := by ac_rfl
  rw [hx, hy, h1, h2]
  rw [sub_eq_add_neg (Kx *ₐ Ky) (Ky *ₐ Kx), left_distrib, right_distrib, mul_neg, neg_mul]
  have hf : (((P *ₐ (Kx *ₐ Ky)) *ₐ P) +ₐ (-ₐ ((P *ₐ (Ky *ₐ Kx)) *ₐ P))) =
      (((P *ₐ (Kx *ₐ Ky)) *ₐ P) -ₐ ((P *ₐ (Ky *ₐ Kx)) *ₐ P)) := by
    rw [sub_eq_add_neg]
  rw [hf]
  exact sub_self_zero _

theorem prop3_compression_identity
    (P x y : A)
    (hP2 : P *ₐ P = P) :
    defect P x y =
      ((-ₐ (((P *ₐ x) *ₐ (one -ₐ P)) *ₐ (y *ₐ P))) +ₐ
        (((P *ₐ y) *ₐ (one -ₐ P)) *ₐ (x *ₐ P))) := by
  unfold defect comm
  have h1 : (((P *ₐ x) *ₐ P) *ₐ ((P *ₐ y) *ₐ P)) = (((P *ₐ x) *ₐ P) *ₐ (y *ₐ P)) :=
    proj_comp_term P x y hP2
  have h2 : (((P *ₐ y) *ₐ P) *ₐ ((P *ₐ x) *ₐ P)) = (((P *ₐ y) *ₐ P) *ₐ (x *ₐ P)) :=
    proj_comp_term P y x hP2
  rw [h1, h2]
  have hsplit_xy : ((P *ₐ x) *ₐ (one -ₐ P)) *ₐ (y *ₐ P) =
      ((P *ₐ (x *ₐ y)) *ₐ P) -ₐ (((P *ₐ x) *ₐ P) *ₐ (y *ₐ P)) := by
    rw [sub_eq_add_neg one P, left_distrib, mul_one, mul_neg, right_distrib, neg_mul, ← sub_eq_add_neg]
    have hl : ((P *ₐ x) *ₐ (y *ₐ P)) = ((P *ₐ (x *ₐ y)) *ₐ P) := by ac_rfl
    have hr : (((P *ₐ x) *ₐ P) *ₐ (y *ₐ P)) = (((P *ₐ x) *ₐ P) *ₐ (y *ₐ P)) := rfl
    rw [hl]
  have hsplit_yx : ((P *ₐ y) *ₐ (one -ₐ P)) *ₐ (x *ₐ P) =
      ((P *ₐ (y *ₐ x)) *ₐ P) -ₐ (((P *ₐ y) *ₐ P) *ₐ (x *ₐ P)) := by
    rw [sub_eq_add_neg one P, left_distrib, mul_one, mul_neg, right_distrib, neg_mul, ← sub_eq_add_neg]
    have hl : ((P *ₐ y) *ₐ (x *ₐ P)) = ((P *ₐ (y *ₐ x)) *ₐ P) := by ac_rfl
    rw [hl]
  rw [hsplit_xy, hsplit_yx, neg_sub_eq]
  rw [sub_eq_add_neg (x *ₐ y) (y *ₐ x), left_distrib, right_distrib, mul_neg, neg_mul]
  rw [sub_eq_add_neg, sub_eq_add_neg, neg_add_rev, neg_neg_eq]
  rw [sub_eq_add_neg, sub_eq_add_neg]
  ac_rfl

theorem typeII1_floor_defect_decomposition
    (P_cov P_ge0 P Kx Ky : A)
    (hP : P = P_cov *ₐ P_ge0)
    (hPc2 : P_cov *ₐ P_cov = P_cov)
    (hPg2 : P_ge0 *ₐ P_ge0 = P_ge0)
    (hPc_g : P_cov *ₐ P_ge0 = P_ge0 *ₐ P_cov)
    (hPc_x : P_cov *ₐ Kx = Kx *ₐ P_cov)
    (hPc_y : P_cov *ₐ Ky = Ky *ₐ P_cov) :
    defect P Kx Ky =
      ((-ₐ (((P *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P))) +ₐ
        (((P *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P))) := by
  have hP2 : P *ₐ P = P := by
    rw [hP]
    calc ((P_cov *ₐ P_ge0) *ₐ (P_cov *ₐ P_ge0))
      _ = (P_cov *ₐ ((P_ge0 *ₐ P_cov) *ₐ P_ge0)) := by ac_rfl
      _ = (P_cov *ₐ ((P_cov *ₐ P_ge0) *ₐ P_ge0)) := by rw [← hPc_g]
      _ = ((P_cov *ₐ P_cov) *ₐ (P_ge0 *ₐ P_ge0)) := by ac_rfl
      _ = (P_cov *ₐ P_ge0) := by rw [hPc2, hPg2]
  have hdrop : ∀ z : A, (P_cov *ₐ z = z *ₐ P_cov) →
      ((P *ₐ z) *ₐ (one -ₐ P)) = ((P *ₐ z) *ₐ (one -ₐ P_ge0)) := by
    intro z hPcz
    have hP_right : (P *ₐ z) *ₐ P = (P *ₐ z) *ₐ P_ge0 := by
      calc ((P *ₐ z) *ₐ P)
        _ = (((P_cov *ₐ P_ge0) *ₐ (z *ₐ P_cov)) *ₐ P_ge0) := by rw [hP]; ac_rfl
        _ = (((P_cov *ₐ P_ge0) *ₐ (P_cov *ₐ z)) *ₐ P_ge0) := by rw [← hPcz]
        _ = (((P_cov *ₐ (P_ge0 *ₐ P_cov)) *ₐ z) *ₐ P_ge0) := by ac_rfl
        _ = (((P_cov *ₐ (P_cov *ₐ P_ge0)) *ₐ z) *ₐ P_ge0) := by rw [← hPc_g]
        _ = ((((P_cov *ₐ P_cov) *ₐ P_ge0) *ₐ z) *ₐ P_ge0) := by ac_rfl
        _ = ((P *ₐ z) *ₐ P_ge0) := by rw [hPc2, ← hP]
    calc ((P *ₐ z) *ₐ (one -ₐ P))
      _ = ((P *ₐ z) +ₐ (-ₐ ((P *ₐ z) *ₐ P))) := by
            rw [sub_eq_add_neg one P, left_distrib, mul_one, mul_neg]
      _ = ((P *ₐ z) +ₐ (-ₐ ((P *ₐ z) *ₐ P_ge0))) := by rw [hP_right]
      _ = ((P *ₐ z) *ₐ (one -ₐ P_ge0)) := by
            rw [sub_eq_add_neg one P_ge0, left_distrib, mul_one, mul_neg]
  rw [prop3_compression_identity P Kx Ky hP2, hdrop Kx hPc_x, hdrop Ky hPc_y]

theorem clock_headroom_annihilates_floor_defect
    (P_cov P_ge0 P Kx Ky V : A)
    (hP : P = P_cov *ₐ P_ge0)
    (hPc2 : P_cov *ₐ P_cov = P_cov)
    (hPg2 : P_ge0 *ₐ P_ge0 = P_ge0)
    (hPc_g : P_cov *ₐ P_ge0 = P_ge0 *ₐ P_cov)
    (hPc_x : P_cov *ₐ Kx = Kx *ₐ P_cov)
    (hPc_y : P_cov *ₐ Ky = Ky *ₐ P_cov)
    (hVx : ((one -ₐ P_ge0) *ₐ (Kx *ₐ (P *ₐ V))) = zero)
    (hVy : ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P *ₐ V))) = zero) :
    (defect P Kx Ky *ₐ V) = zero := by
  rw [typeII1_floor_defect_decomposition P_cov P_ge0 P Kx Ky hP hPc2 hPg2 hPc_g hPc_x hPc_y]
  rw [right_distrib, neg_mul]
  have t1 : ((((P *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P)) *ₐ V) = zero := by
    calc ((((P *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P)) *ₐ V)
      _ = ((P *ₐ Kx) *ₐ ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P *ₐ V)))) := by ac_rfl
      _ = ((P *ₐ Kx) *ₐ zero) := by rw [hVy]
      _ = zero := mul_zero (P *ₐ Kx)
  have t2 : ((((P *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P)) *ₐ V) = zero := by
    calc ((((P *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P)) *ₐ V)
      _ = ((P *ₐ Ky) *ₐ ((one -ₐ P_ge0) *ₐ (Kx *ₐ (P *ₐ V)))) := by ac_rfl
      _ = ((P *ₐ Ky) *ₐ zero) := by rw [hVx]
      _ = zero := mul_zero (P *ₐ Ky)
  rw [t1, t2, neg_zero_eq, add_zero]

end Algebra

end ObserverDressedCovariance
