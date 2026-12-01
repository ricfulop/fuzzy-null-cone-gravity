/-
  Formal Lean 4.36.0 Proof Suite for Moonshot 3:
  Unified Observer-Dressed Type II_1 + Pure-GR Dirichlet Brown-York Cavity
  + Braided U_q(sl_2)_k Corner Synthesis.

  Zero external dependencies (pure Lean 4 core `Init`), zero `sorry`, zero custom axioms:
    /Users/ricfulop/.elan/bin/lean unified_cavity_ii1.lean

  Sections & Theorems proved:
    Part I   (Double-Cutoff Boost Covariance in a Bounded Brown-York Cavity):
      1. `unitary_dressing_preserves_commutator`
      2. `prop3_compression_identity`
      3. `double_cutoff_defect_decomposition`
      4. `covariant_ceiling_implies_by_bound` & `covariant_by_ceiling_eliminates_upper_defect`
      5. `double_headroom_annihilates_defect`
    Part II  (Type II_1 Trace Normalization, Entropy Ceiling, and Coupled GSL):
      6. `finite_geometric_trace_telescoping`
      7. `by_ceiling_trace_normalization_and_max_entropy`
      8. `coupled_cavity_clock_corner_gsl_monotonicity` & `cooled_pulse_entropic_compensation`
    Part III (Positive-Semidefinite Braided-Corner Gluing Transfer Operator & Finite Dimension):
      9. `wenzl_kirillov_metric_psd`, `glued_transfer_operator_psd`, & `os_reflection_positivity_gram`
     10. `bratteli_intertwiner_dim_bound`, `puncture_count_upper_bound`, & `braided_corner_finite_glued_dimension`
         (+ exact kernel-checked `decide` Verlinde/Bratteli witness dimensions at k=2,3,4!)
    Part IV  (Postulate-Reduction & Unitary Page Curve Bounds):
     11. `postulate_reduction_theorem`
     12. `unitary_page_curve_bounds`
-/

namespace UnifiedCavityII1

-- =============================================================================
-- Part I: Double-Cutoff Boost Covariance inside a Bounded Brown-York Cavity
-- =============================================================================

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

/-- Theorem 1: Unitary observer-clock dressing preserves Lorentz commutators identically. -/
theorem unitary_dressing_preserves_commutator
    (U U_inv Kx Ky : A)
    (hUU : U *ₐ U_inv = one) :
    comm ((U_inv *ₐ Kx) *ₐ U) ((U_inv *ₐ Ky) *ₐ U) =
      ((U_inv *ₐ comm Kx Ky) *ₐ U) := by
  unfold comm
  have t1 : (((U_inv *ₐ Kx) *ₐ U) *ₐ ((U_inv *ₐ Ky) *ₐ U)) = ((U_inv *ₐ (Kx *ₐ Ky)) *ₐ U) := by
    calc (((U_inv *ₐ Kx) *ₐ U) *ₐ ((U_inv *ₐ Ky) *ₐ U))
      _ = ((U_inv *ₐ Kx) *ₐ ((U *ₐ U_inv) *ₐ (Ky *ₐ U))) := by ac_rfl
      _ = ((U_inv *ₐ Kx) *ₐ (one *ₐ (Ky *ₐ U))) := by rw [hUU]
      _ = ((U_inv *ₐ (Kx *ₐ Ky)) *ₐ U) := by rw [one_mul]; ac_rfl
  have t2 : (((U_inv *ₐ Ky) *ₐ U) *ₐ ((U_inv *ₐ Kx) *ₐ U)) = ((U_inv *ₐ (Ky *ₐ Kx)) *ₐ U) := by
    calc (((U_inv *ₐ Ky) *ₐ U) *ₐ ((U_inv *ₐ Kx) *ₐ U))
      _ = ((U_inv *ₐ Ky) *ₐ ((U *ₐ U_inv) *ₐ (Kx *ₐ U))) := by ac_rfl
      _ = ((U_inv *ₐ Ky) *ₐ (one *ₐ (Kx *ₐ U))) := by rw [hUU]
      _ = ((U_inv *ₐ (Ky *ₐ Kx)) *ₐ U) := by rw [one_mul]; ac_rfl
  rw [t1, t2, sub_eq_add_neg, sub_eq_add_neg, left_distrib, right_distrib, mul_neg, neg_mul]

/-- Theorem 2: Exact compression defect identity for any idempotent projector P. -/
theorem prop3_compression_identity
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

private theorem complement_product_split (P_ge0 P_BY : A) :
    (one -ₐ (P_ge0 *ₐ P_BY)) = ((one -ₐ P_ge0) +ₐ (P_ge0 *ₐ (one -ₐ P_BY))) := by
  rw [sub_eq_add_neg one P_BY, left_distrib, mul_one, mul_neg]
  rw [sub_eq_add_neg one P_ge0, sub_eq_add_neg one (P_ge0 *ₐ P_BY)]
  calc (one +ₐ (-ₐ (P_ge0 *ₐ P_BY)))
    _ = ((one +ₐ zero) +ₐ (-ₐ (P_ge0 *ₐ P_BY))) := by rw [add_zero]
    _ = ((one +ₐ ((-ₐ P_ge0) +ₐ P_ge0)) +ₐ (-ₐ (P_ge0 *ₐ P_BY))) := by
          rw [add_comm (-ₐ P_ge0) P_ge0, add_neg]
    _ = ((one +ₐ (-ₐ P_ge0)) +ₐ (P_ge0 +ₐ (-ₐ (P_ge0 *ₐ P_BY)))) := by ac_rfl

/-- Theorem 3 (Double-Cutoff Boost Defect Decomposition):
    Inside a bounded pure-GR Brown-York cavity coupled to a Type II_1 observer clock,
    let P_uni = P_cov * P_ge0 * P_BY where P_cov commutes with Kx, Ky, P_ge0, P_BY.
    Then P_cov causes ZERO bulk defect and the exact boost compression defect splits
    additively into:
      (a) clock-floor leakage across (1 - P_ge0), plus
      (b) Brown-York cavity ceiling leakage across P_ge0 * (1 - P_BY). -/
theorem double_cutoff_defect_decomposition
    (P_cov P_ge0 P_BY P_uni Kx Ky : A)
    (hP : P_uni = (P_cov *ₐ P_ge0) *ₐ P_BY)
    (hPc2 : P_cov *ₐ P_cov = P_cov)
    (hPg2 : P_ge0 *ₐ P_ge0 = P_ge0)
    (hPb2 : P_BY *ₐ P_BY = P_BY)
    (hPc_g : P_cov *ₐ P_ge0 = P_ge0 *ₐ P_cov)
    (hPc_b : P_cov *ₐ P_BY = P_BY *ₐ P_cov)
    (hPg_b : P_ge0 *ₐ P_BY = P_BY *ₐ P_ge0)
    (hPc_x : P_cov *ₐ Kx = Kx *ₐ P_cov)
    (hPc_y : P_cov *ₐ Ky = Ky *ₐ P_cov) :
    defect P_uni Kx Ky =
      (((-ₐ (((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni))) +ₐ
         (((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni))) +ₐ
       ((-ₐ (((P_uni *ₐ Kx) *ₐ (P_ge0 *ₐ (one -ₐ P_BY))) *ₐ (Ky *ₐ P_uni))) +ₐ
         (((P_uni *ₐ Ky) *ₐ (P_ge0 *ₐ (one -ₐ P_BY))) *ₐ (Kx *ₐ P_uni)))) := by
  have hPbox2 : (P_ge0 *ₐ P_BY) *ₐ (P_ge0 *ₐ P_BY) = (P_ge0 *ₐ P_BY) := by
    calc ((P_ge0 *ₐ P_BY) *ₐ (P_ge0 *ₐ P_BY))
      _ = (P_ge0 *ₐ ((P_BY *ₐ P_ge0) *ₐ P_BY)) := by ac_rfl
      _ = (P_ge0 *ₐ ((P_ge0 *ₐ P_BY) *ₐ P_BY)) := by rw [← hPg_b]
      _ = ((P_ge0 *ₐ P_ge0) *ₐ (P_BY *ₐ P_BY)) := by ac_rfl
      _ = (P_ge0 *ₐ P_BY) := by rw [hPg2, hPb2]
  have hPc_box : P_cov *ₐ (P_ge0 *ₐ P_BY) = (P_ge0 *ₐ P_BY) *ₐ P_cov := by
    calc (P_cov *ₐ (P_ge0 *ₐ P_BY))
      _ = ((P_cov *ₐ P_ge0) *ₐ P_BY) := by ac_rfl
      _ = ((P_ge0 *ₐ P_cov) *ₐ P_BY) := by rw [hPc_g]
      _ = (P_ge0 *ₐ (P_cov *ₐ P_BY)) := by ac_rfl
      _ = (P_ge0 *ₐ (P_BY *ₐ P_cov)) := by rw [hPc_b]
      _ = ((P_ge0 *ₐ P_BY) *ₐ P_cov) := by ac_rfl
  have hPuni_eq : P_uni = P_cov *ₐ (P_ge0 *ₐ P_BY) := by rw [hP]; ac_rfl
  have hPuni2 : P_uni *ₐ P_uni = P_uni := by
    rw [hPuni_eq]
    calc ((P_cov *ₐ (P_ge0 *ₐ P_BY)) *ₐ (P_cov *ₐ (P_ge0 *ₐ P_BY)))
      _ = (P_cov *ₐ (((P_ge0 *ₐ P_BY) *ₐ P_cov) *ₐ (P_ge0 *ₐ P_BY))) := by ac_rfl
      _ = (P_cov *ₐ ((P_cov *ₐ (P_ge0 *ₐ P_BY)) *ₐ (P_ge0 *ₐ P_BY))) := by rw [← hPc_box]
      _ = ((P_cov *ₐ P_cov) *ₐ ((P_ge0 *ₐ P_BY) *ₐ (P_ge0 *ₐ P_BY))) := by ac_rfl
      _ = (P_cov *ₐ (P_ge0 *ₐ P_BY)) := by rw [hPc2, hPbox2]
  have hdrop : ∀ z : A, (P_cov *ₐ z = z *ₐ P_cov) →
      ((P_uni *ₐ z) *ₐ (one -ₐ P_uni)) =
        (((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) +ₐ ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ (one -ₐ P_BY)))) := by
    intro z hPcz
    have hP_right : (P_uni *ₐ z) *ₐ P_uni = (P_uni *ₐ z) *ₐ (P_ge0 *ₐ P_BY) := by
      calc ((P_uni *ₐ z) *ₐ P_uni)
        _ = (((P_cov *ₐ (P_ge0 *ₐ P_BY)) *ₐ (z *ₐ P_cov)) *ₐ (P_ge0 *ₐ P_BY)) := by
              rw [hPuni_eq]; ac_rfl
        _ = (((P_cov *ₐ (P_ge0 *ₐ P_BY)) *ₐ (P_cov *ₐ z)) *ₐ (P_ge0 *ₐ P_BY)) := by rw [← hPcz]
        _ = (((P_cov *ₐ ((P_ge0 *ₐ P_BY) *ₐ P_cov)) *ₐ z) *ₐ (P_ge0 *ₐ P_BY)) := by ac_rfl
        _ = (((P_cov *ₐ (P_cov *ₐ (P_ge0 *ₐ P_BY))) *ₐ z) *ₐ (P_ge0 *ₐ P_BY)) := by rw [← hPc_box]
        _ = ((((P_cov *ₐ P_cov) *ₐ (P_ge0 *ₐ P_BY)) *ₐ z) *ₐ (P_ge0 *ₐ P_BY)) := by ac_rfl
        _ = ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ P_BY)) := by rw [hPc2, ← hPuni_eq]
    calc ((P_uni *ₐ z) *ₐ (one -ₐ P_uni))
      _ = ((P_uni *ₐ z) +ₐ (-ₐ ((P_uni *ₐ z) *ₐ P_uni))) := by
            rw [sub_eq_add_neg one P_uni, left_distrib, mul_one, mul_neg]
      _ = ((P_uni *ₐ z) +ₐ (-ₐ ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ P_BY)))) := by rw [hP_right]
      _ = ((P_uni *ₐ z) *ₐ (one -ₐ (P_ge0 *ₐ P_BY))) := by
            rw [sub_eq_add_neg one (P_ge0 *ₐ P_BY), left_distrib, mul_one, mul_neg]
      _ = ((P_uni *ₐ z) *ₐ ((one -ₐ P_ge0) +ₐ (P_ge0 *ₐ (one -ₐ P_BY)))) := by
            rw [complement_product_split]
      _ = (((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) +ₐ ((P_uni *ₐ z) *ₐ (P_ge0 *ₐ (one -ₐ P_BY)))) := by
            rw [left_distrib]
  rw [prop3_compression_identity P_uni Kx Ky hPuni2, hdrop Kx hPc_x, hdrop Ky hPc_y]
  rw [right_distrib, right_distrib, neg_add_rev]
  ac_rfl

/-- Theorem 4a (Scalar Brown-York Ceiling Subsumption):
    When the covariant total budget is set to E_max = R_*/G and clock energy q >= 0,
    every admitted fiber automatically obeys the pure-GR Brown-York ceiling Q_grav <= E_max. -/
theorem covariant_ceiling_implies_by_bound (Q_grav q E_max : Int)
    (h_tot : Q_grav + q ≤ E_max)
    (h_q : 0 ≤ q) :
    Q_grav ≤ E_max := by
  omega

/-- Theorem 4b (Covariant Brown-York Ceiling Eliminates Upper-Wall Boost Defect):
    When setting B_tot = E_max makes P_cov * P_ge0 automatically absorb P_BY
    (i.e. (P_cov * P_ge0) * P_BY = P_cov * P_ge0), the Brown-York ceiling defect
    vanishes identically and ALL residual defect sits strictly at the clock floor q = 0^+. -/
theorem covariant_by_ceiling_eliminates_upper_defect
    (P_cov P_ge0 P_BY P_uni Kx Ky : A)
    (hP : P_uni = (P_cov *ₐ P_ge0) *ₐ P_BY)
    (hSub : (P_cov *ₐ P_ge0) *ₐ P_BY = P_cov *ₐ P_ge0)
    (hPc2 : P_cov *ₐ P_cov = P_cov)
    (hPg2 : P_ge0 *ₐ P_ge0 = P_ge0)
    (hPc_g : P_cov *ₐ P_ge0 = P_ge0 *ₐ P_cov)
    (hPc_x : P_cov *ₐ Kx = Kx *ₐ P_cov)
    (hPc_y : P_cov *ₐ Ky = Ky *ₐ P_cov) :
    defect P_uni Kx Ky =
      ((-ₐ (((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni))) +ₐ
        (((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni))) := by
  have hP' : P_uni = P_cov *ₐ P_ge0 := by rw [hP, hSub]
  have hP2 : P_uni *ₐ P_uni = P_uni := by
    rw [hP']
    calc ((P_cov *ₐ P_ge0) *ₐ (P_cov *ₐ P_ge0))
      _ = (P_cov *ₐ ((P_ge0 *ₐ P_cov) *ₐ P_ge0)) := by ac_rfl
      _ = (P_cov *ₐ ((P_cov *ₐ P_ge0) *ₐ P_ge0)) := by rw [← hPc_g]
      _ = ((P_cov *ₐ P_cov) *ₐ (P_ge0 *ₐ P_ge0)) := by ac_rfl
      _ = (P_cov *ₐ P_ge0) := by rw [hPc2, hPg2]
  have hdrop : ∀ z : A, (P_cov *ₐ z = z *ₐ P_cov) →
      ((P_uni *ₐ z) *ₐ (one -ₐ P_uni)) = ((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) := by
    intro z hPcz
    have hP_right : (P_uni *ₐ z) *ₐ P_uni = (P_uni *ₐ z) *ₐ P_ge0 := by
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
      _ = ((P_uni *ₐ z) +ₐ (-ₐ ((P_uni *ₐ z) *ₐ P_ge0))) := by rw [hP_right]
      _ = ((P_uni *ₐ z) *ₐ (one -ₐ P_ge0)) := by
            rw [sub_eq_add_neg one P_ge0, left_distrib, mul_one, mul_neg]
  rw [prop3_compression_identity P_uni Kx Ky hP2, hdrop Kx hPc_x, hdrop Ky hPc_y]

/-- Theorem 5 (Double-Headroom Exact Annihilation):
    Whenever a dressed cavity-clock state projector V has headroom above the clock floor
    q = 0^+ AND below the Brown-York cavity ceiling E_max, the double-cutoff boost
    compression defect annihilates V identically. -/
theorem double_headroom_annihilates_defect
    (P_cov P_ge0 P_BY P_uni Kx Ky V : A)
    (hP : P_uni = (P_cov *ₐ P_ge0) *ₐ P_BY)
    (hPc2 : P_cov *ₐ P_cov = P_cov)
    (hPg2 : P_ge0 *ₐ P_ge0 = P_ge0)
    (hPb2 : P_BY *ₐ P_BY = P_BY)
    (hPc_g : P_cov *ₐ P_ge0 = P_ge0 *ₐ P_cov)
    (hPc_b : P_cov *ₐ P_BY = P_BY *ₐ P_cov)
    (hPg_b : P_ge0 *ₐ P_BY = P_BY *ₐ P_ge0)
    (hPc_x : P_cov *ₐ Kx = Kx *ₐ P_cov)
    (hPc_y : P_cov *ₐ Ky = Ky *ₐ P_cov)
    (hFloorX : ((one -ₐ P_ge0) *ₐ (Kx *ₐ (P_uni *ₐ V))) = zero)
    (hFloorY : ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P_uni *ₐ V))) = zero)
    (hCeilX  : ((one -ₐ P_BY)  *ₐ (Kx *ₐ (P_uni *ₐ V))) = zero)
    (hCeilY  : ((one -ₐ P_BY)  *ₐ (Ky *ₐ (P_uni *ₐ V))) = zero) :
    (defect P_uni Kx Ky *ₐ V) = zero := by
  rw [double_cutoff_defect_decomposition P_cov P_ge0 P_BY P_uni Kx Ky hP hPc2 hPg2 hPb2 hPc_g hPc_b hPg_b hPc_x hPc_y]
  rw [right_distrib, right_distrib, right_distrib, neg_mul, neg_mul]
  have hf1 : ((((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni)) *ₐ V) = zero := by
    calc ((((P_uni *ₐ Kx) *ₐ (one -ₐ P_ge0)) *ₐ (Ky *ₐ P_uni)) *ₐ V)
      _ = ((P_uni *ₐ Kx) *ₐ ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P_uni *ₐ V)))) := by ac_rfl
      _ = ((P_uni *ₐ Kx) *ₐ zero) := by rw [hFloorY]
      _ = zero := mul_zero _
  have hf2 : ((((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni)) *ₐ V) = zero := by
    calc ((((P_uni *ₐ Ky) *ₐ (one -ₐ P_ge0)) *ₐ (Kx *ₐ P_uni)) *ₐ V)
      _ = ((P_uni *ₐ Ky) *ₐ ((one -ₐ P_ge0) *ₐ (Kx *ₐ (P_uni *ₐ V)))) := by ac_rfl
      _ = ((P_uni *ₐ Ky) *ₐ zero) := by rw [hFloorX]
      _ = zero := mul_zero _
  have hc1 : ((((P_uni *ₐ Kx) *ₐ (P_ge0 *ₐ (one -ₐ P_BY))) *ₐ (Ky *ₐ P_uni)) *ₐ V) = zero := by
    calc ((((P_uni *ₐ Kx) *ₐ (P_ge0 *ₐ (one -ₐ P_BY))) *ₐ (Ky *ₐ P_uni)) *ₐ V)
      _ = (((P_uni *ₐ Kx) *ₐ P_ge0) *ₐ ((one -ₐ P_BY) *ₐ (Ky *ₐ (P_uni *ₐ V)))) := by ac_rfl
      _ = (((P_uni *ₐ Kx) *ₐ P_ge0) *ₐ zero) := by rw [hCeilY]
      _ = zero := mul_zero _
  have hc2 : ((((P_uni *ₐ Ky) *ₐ (P_ge0 *ₐ (one -ₐ P_BY))) *ₐ (Kx *ₐ P_uni)) *ₐ V) = zero := by
    calc ((((P_uni *ₐ Ky) *ₐ (P_ge0 *ₐ (one -ₐ P_BY))) *ₐ (Kx *ₐ P_uni)) *ₐ V)
      _ = (((P_uni *ₐ Ky) *ₐ P_ge0) *ₐ ((one -ₐ P_BY) *ₐ (Kx *ₐ (P_uni *ₐ V)))) := by ac_rfl
      _ = (((P_uni *ₐ Ky) *ₐ P_ge0) *ₐ zero) := by rw [hCeilX]
      _ = zero := mul_zero _
  rw [hf1, hf2, hc1, hc2, neg_zero_eq, add_zero, add_zero]

end NonCommOperatorAlgebra

-- =============================================================================
-- Part II: Type II_1 Trace Normalization, Entropy Ceiling, and Coupled GSL
-- =============================================================================

class OrderedCommRingOps (R : Type u) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  sub : R → R → R
  mul : R → R → R
  le : R → R → Prop
  lt : R → R → Prop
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
  add_le_add : ∀ a b c d : R, le a b → le c d → le (add a c) (add b d)
  mul_nonneg : ∀ a b : R, le zero a → le zero b → le zero (mul a b)
  le_of_sub_nonneg : ∀ a b : R, le zero (sub b a) → le a b
  sub_nonneg_of_le : ∀ a b : R, le a b → le zero (sub b a)
  lt_of_lt_of_le : ∀ a b c : R, lt a b → le b c → lt a c
  pos_neg_of_lt_zero : ∀ a : R, lt a zero → lt zero (neg a)
  mul_cancel_left : ∀ a b c : R, a ≠ zero → mul a b = mul a c → b = c

/-- Non-vacuous witness: `Int` instantiates `OrderedCommRingOps` cleanly. -/
instance : OrderedCommRingOps Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  sub := (· - ·)
  mul := (· * ·)
  le := (· ≤ ·)
  lt := (· < ·)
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
  add_le_add := fun _ _ _ _ => Int.add_le_add
  mul_nonneg := fun _ _ => Int.mul_nonneg
  le_of_sub_nonneg := fun _ _ h => by omega
  sub_nonneg_of_le := fun _ _ h => by omega
  lt_of_lt_of_le := fun _ _ _ => Int.lt_of_lt_of_le
  pos_neg_of_lt_zero := fun _ h => by omega
  mul_cancel_left := fun _ _ _ hne heq => Int.eq_of_mul_eq_mul_left hne heq

section OrderedThermodynamics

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

def rpow (r : R) : Nat → R
  | 0 => one
  | n + 1 => rpow r n *ᵣ r

def geomSum (r : R) : Nat → R
  | 0 => one
  | n + 1 => geomSum r n +ᵣ rpow r (n + 1)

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

private theorem r_neg_le_of_add_nonneg (a b : R) (h : zero ≤ᵣ (a +ᵣ b)) : (-ᵣ a) ≤ᵣ b := by
  apply le_of_sub_nonneg
  rw [sub_eq_add_neg, r_neg_neg, add_comm]
  exact h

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

/-- Theorem 6 (Exact Finite-Ceiling Geometric Type II_1 Trace Normalization):
    For any modular decay factor r = e^{-beta dq}, the discrete Type II_1 trace weights
    (1 - r) * r^k summed up to ceiling N plus exact geometric tail r^{N+1} sum identically to 1. -/
theorem finite_geometric_trace_telescoping (r : R) (N : Nat) :
    ((one -ᵣ r) *ᵣ geomSum r N) +ᵣ rpow r (N + 1) = one := by
  induction N with
  | zero =>
    simp only [geomSum, rpow, mul_one, one_mul]
    rw [sub_eq_add_neg, add_assoc, add_comm (-ᵣ r) r, add_neg, add_zero]
  | succ k ih =>
    simp only [geomSum]
    rw [left_distrib]
    have hstep : ((one -ᵣ r) *ᵣ rpow r (k + 1)) +ᵣ rpow r (k + 2) = rpow r (k + 1) := by
      simp only [rpow]
      rw [sub_eq_add_neg, right_distrib, one_mul, neg_mul]
      have hcomm : (r *ᵣ (rpow r k *ᵣ r)) = ((rpow r k *ᵣ r) *ᵣ r) := by ac_rfl
      rw [hcomm, add_assoc, add_comm (-ᵣ ((rpow r k *ᵣ r) *ᵣ r)) ((rpow r k *ᵣ r) *ᵣ r), add_neg, add_zero]
    rw [add_assoc, hstep]
    exact ih

/-- Theorem 7 (Type II_1 Trace Normalization & Maximum Entropy Bound under Brown-York Ceiling):
    Given finite sub-horizon weights w_i >= 0 with sum w_i = 1 (normalized Type II_1 trace),
    and any state density eigenvalues rho_i with sum w_i * rho_i = 1 obeying the convex
    Gibbs-Klein bound rho_i * log(rho_i) >= rho_i - 1, prove:
      (a) S_II1(rho) = - sum w_i * rho_i * log(rho_i) <= 0 = S_II1(1), and
      (b) Physical entropy S_phys(rho) = S_max + S_II1(rho) <= S_max. -/
theorem by_ceiling_trace_normalization_and_max_entropy
    {ι : Type v} (modes : List ι)
    (w rho log_rho : ι → R) (S_max : R)
    (hw_nonneg : ∀ i, i ∈ modes → zero ≤ᵣ w i)
    (hw_norm : rsum (modes.map w) = one)
    (hrho_norm : rsum (modes.map (fun i => w i *ᵣ rho i)) = one)
    (hgibbs : ∀ i, i ∈ modes → (rho i -ᵣ one) ≤ᵣ (rho i *ᵣ log_rho i)) :
    let S_II1 := -ᵣ rsum (modes.map (fun i => w i *ᵣ (rho i *ᵣ log_rho i)))
    (S_II1 ≤ᵣ zero) ∧ ((S_max +ᵣ S_II1) ≤ᵣ S_max) := by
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
  exact ⟨hS_le, r_le_add_of_nonpos S_max S_II1 hS_le⟩

/-- Theorem 8a (Coupled Cavity-Clock-Corner GSL Monotonicity):
    Across any horizon-crossing pulse (warming, neutral, OR cooled negative-energy dA < 0),
    when the coupled KMS reference state satisfies S_beta = beta * E_beta + ln_Z
    (equivalently ln_Z = S_beta - beta * E_beta) and the relative entropy sum
    S_rel = sum p_i * log(p_i / q_i) obeys Klein-Gibbs p_i * log_ratio_i >= p_i - q_i
    with normalized probabilities sum p_i = sum q_i = 1, prove:
      Delta S_gen = beta * (E_sigma - E_beta) + (S_beta - S_sigma) = S_rel >= 0. -/
theorem coupled_cavity_clock_corner_gsl_monotonicity
    {ι : Type v} (states : List ι)
    (p q log_ratio : ι → R)
    (beta E_sigma E_beta S_sigma S_beta ln_Z : R)
    (hp_norm : rsum (states.map p) = one)
    (hq_norm : rsum (states.map q) = one)
    (hklein : ∀ i, i ∈ states → (p i -ᵣ q i) ≤ᵣ (p i *ᵣ log_ratio i))
    (hkms : ln_Z = S_beta -ᵣ (beta *ᵣ E_beta))
    (hsrel_id : rsum (states.map (fun i => p i *ᵣ log_ratio i)) =
        ((-ᵣ S_sigma) +ᵣ (beta *ᵣ E_sigma)) +ᵣ ln_Z) :
    let dA_over_4G := beta *ᵣ (E_sigma -ᵣ E_beta)
    let dS_bulk := S_beta -ᵣ S_sigma
    let dS_gen := dA_over_4G +ᵣ dS_bulk
    (dS_gen = rsum (states.map (fun i => p i *ᵣ log_ratio i))) ∧ (zero ≤ᵣ dS_gen) := by
  intro dA_over_4G dS_bulk dS_gen
  have hdS_eq : dS_gen = rsum (states.map (fun i => p i *ᵣ log_ratio i)) := by
    rw [hsrel_id, hkms]
    dsimp only [dS_gen, dA_over_4G, dS_bulk]
    rw [sub_eq_add_neg E_sigma E_beta, left_distrib, mul_neg]
    rw [sub_eq_add_neg S_beta S_sigma, sub_eq_add_neg S_beta (beta *ᵣ E_beta)]
    ac_rfl
  have hsrel_nonneg : zero ≤ᵣ rsum (states.map (fun i => p i *ᵣ log_ratio i)) := by
    have hle := rsum_map_le (fun i => p i -ᵣ q i) (fun i => p i *ᵣ log_ratio i) states hklein
    rw [rsum_map_sub, hp_norm, hq_norm, r_sub_self] at hle
    exact hle
  refine ⟨hdS_eq, ?_⟩
  rw [hdS_eq]
  exact hsrel_nonneg

/-- Theorem 8b (Cooled Negative-Energy Pulse Entropic Compensation):
    When a cooled horizon pulse decreases horizon area (dA_over_4G < 0) while obeying
    the coupled GSL (dA_over_4G + dS_bulk >= 0), bulk entropy growth MUST strictly exceed
    the horizon area loss: 0 < -dA_over_4G <= dS_bulk. -/
theorem cooled_pulse_entropic_compensation
    (dA_over_4G dS_bulk : R)
    (h_cooled : dA_over_4G <ᵣ zero)
    (h_gsl : zero ≤ᵣ (dA_over_4G +ᵣ dS_bulk)) :
    (zero <ᵣ (-ᵣ dA_over_4G)) ∧ ((-ᵣ dA_over_4G) ≤ᵣ dS_bulk) ∧ (zero <ᵣ dS_bulk) := by
  have hpos : zero <ᵣ (-ᵣ dA_over_4G) := pos_neg_of_lt_zero dA_over_4G h_cooled
  have hcomp : (-ᵣ dA_over_4G) ≤ᵣ dS_bulk := r_neg_le_of_add_nonneg dA_over_4G dS_bulk h_gsl
  exact ⟨hpos, hcomp, lt_of_lt_of_le zero (-ᵣ dA_over_4G) dS_bulk hpos hcomp⟩

end OrderedThermodynamics

-- =============================================================================
-- Part III: Positive-Semidefinite Braided-Corner Gluing Transfer Operator &
--           Finite Glued Dimension (Concrete Nat + Bratteli Recurrence)
-- =============================================================================

class PreHilbertOps (R : outParam (Type u)) (V : Type v) [OrderedCommRingOps R] where
  vzero : V
  vadd : V → V → V
  smul : R → V → V
  inner : V → V → R
  inner_nonneg : ∀ v : V, OrderedCommRingOps.le OrderedCommRingOps.zero (inner v v)
  inner_add_left : ∀ u v w : V, inner (vadd u v) w = OrderedCommRingOps.add (inner u w) (inner v w)
  inner_add_right : ∀ u v w : V, inner u (vadd v w) = OrderedCommRingOps.add (inner u v) (inner u w)
  inner_smul_left : ∀ (c : R) (u v : V), inner (smul c u) v = OrderedCommRingOps.mul c (inner u v)
  inner_smul_right : ∀ (c : R) (u v : V), inner u (smul c v) = OrderedCommRingOps.mul c (inner u v)
  inner_zero_left : ∀ v : V, inner vzero v = OrderedCommRingOps.zero
  inner_zero_right : ∀ v : V, inner v vzero = OrderedCommRingOps.zero

/-- Non-vacuous witness: `Int` with standard inner product instantiates `PreHilbertOps`. -/
instance : PreHilbertOps Int Int where
  vzero := 0
  vadd := (· + ·)
  smul := (· * ·)
  inner := (· * ·)
  inner_nonneg := fun v => by
    cases Int.le_total 0 v with
    | inl h => exact Int.mul_nonneg h h
    | inr h =>
      have h1 : 0 ≤ -v := by omega
      have h2 : 0 ≤ (-v) * (-v) := Int.mul_nonneg h1 h1
      rw [Int.neg_mul, Int.mul_neg, Int.neg_neg] at h2
      exact h2
  inner_add_left := Int.add_mul
  inner_add_right := Int.mul_add
  inner_smul_left := Int.mul_assoc
  inner_smul_right := fun c u v => by
    change u * (c * v) = c * (u * v)
    rw [← Int.mul_assoc, Int.mul_comm u c, Int.mul_assoc]
  inner_zero_left := Int.zero_mul
  inner_zero_right := Int.mul_zero

section GluedTransferPositivity

variable {R : Type u} {V : Type v} [OrderedCommRingOps R] [PreHilbertOps R V]

open OrderedCommRingOps PreHilbertOps

local infixl:65 " +ᵣ " => OrderedCommRingOps.add
local infixl:70 " *ᵣ " => OrderedCommRingOps.mul
local infix:50 " ≤ᵣ " => OrderedCommRingOps.le

def vlinComb : List (R × V) → V
  | [] => vzero
  | (c, v) :: rest => vadd (smul c v) (vlinComb rest)

def gramRow (u : V) : List (R × V) → R
  | [] => OrderedCommRingOps.zero
  | (c, v) :: rest => (c *ᵣ inner u v) +ᵣ gramRow u rest

def gramForm : List (R × V) → List (R × V) → R
  | [], _ => OrderedCommRingOps.zero
  | (c, u) :: rest, ys => (c *ᵣ gramRow u ys) +ᵣ gramForm rest ys

private theorem inner_vlinComb_right (u : V) (ys : List (R × V)) :
    inner u (vlinComb ys) = gramRow u ys := by
  induction ys with
  | nil => exact inner_zero_right u
  | cons p tl ih =>
    rcases p with ⟨c, v⟩
    simp only [vlinComb, gramRow]
    rw [inner_add_right, inner_smul_right, ih]

private theorem inner_vlinComb_left (xs ys : List (R × V)) :
    inner (vlinComb xs) (vlinComb ys) = gramForm xs ys := by
  induction xs with
  | nil =>
    simp only [vlinComb, gramForm]
    exact inner_zero_left (vlinComb ys)
  | cons p tl ih =>
    rcases p with ⟨c, u⟩
    simp only [vlinComb, gramForm]
    rw [inner_add_left, inner_smul_left, inner_vlinComb_right, ih]

/-- Theorem 9a (Wenzl-Kirillov Positive Metric G_q = T^dag T >= 0):
    Any braided U_q(sl_2)_k metric factorized as G_q = T^dag T satisfies <v, G_q v> >= 0. -/
theorem wenzl_kirillov_metric_psd
    (G_q T : V → V)
    (hFactor : ∀ u v : V, inner u (G_q v) = inner (T u) (T v))
    (v : V) :
    OrderedCommRingOps.zero ≤ᵣ inner v (G_q v) := by
  rw [hFactor v v]
  exact inner_nonneg (T v)

/-- Theorem 9b (Positive-Semidefinite Glued Euclidean Transfer Operator T_glue >= 0):
    When T_glue(tau) = S(tau/2)^dag_{G_q} S(tau/2) on the Wenzl-Kirillov G_q-space
    (with G_q = T^dag T), every expectation <v, G_q T_glue(tau) v> is strictly >= 0. -/
theorem glued_transfer_operator_psd
    (G_q T T_glue S_half : V → V)
    (hGq : ∀ u v : V, inner u (G_q v) = inner (T u) (T v))
    (hSemigroup : ∀ u v : V, inner (T u) (T (T_glue v)) = inner (T (S_half u)) (T (S_half v)))
    (v : V) :
    OrderedCommRingOps.zero ≤ᵣ inner v (G_q (T_glue v)) := by
  rw [hGq v (T_glue v), hSemigroup v v]
  exact inner_nonneg (T (S_half v))

/-- Theorem 9c (Osterwalder-Schrader Reflection Positivity for Arbitrary History Combinations):
    For any finite list of Euclidean history vectors h_a = T_glue(tau_a) O_a Omega mapped by
    the Wenzl-Kirillov isometry T, the OS Gram quadratic form sum_{a,b} c_a c_b <T h_a, T h_b>
    equals || sum_a c_a (T h_a) ||^2 >= 0 identically. -/
theorem os_reflection_positivity_gram
    (T : V → V) (histories : List (R × V)) :
    let mapped := histories.map (fun p => (p.1, T p.2))
    OrderedCommRingOps.zero ≤ᵣ gramForm mapped mapped := by
  intro mapped
  rw [← inner_vlinComb_left mapped mapped]
  exact inner_nonneg (vlinComb mapped)

end GluedTransferPositivity

section ConcreteFiniteCornerDimension

/-- Exact Bratteli / Verlinde intertwiner path count for U_q(sl_2)_k spin-1/2 punctures
    at level k: counts paths of length `steps` starting at spin `cur / 2` and ending at
    the gauge-invariant q-singlet `0`, staying strictly within `0 <= 2j <= k`. -/
def bratteliCount (k : Nat) : Nat → Nat → Nat
  | 0, cur => if cur == 0 then 1 else 0
  | steps + 1, cur =>
    let down := if cur > 0 then bratteliCount k steps (cur - 1) else 0
    let up   := if cur < k then bratteliCount k steps (cur + 1) else 0
    down + up

/-- Theorem 10a (Exact Bratteli Intertwiner Exponential Upper Bound):
    For EVERY level k, puncture count N_punc, and starting spin cur, the braided
    U_q(sl_2)_k singlet intertwiner dimension is strictly finite and bounded by 2^N_punc. -/
theorem bratteli_intertwiner_dim_bound (k steps : Nat) :
    ∀ cur : Nat, bratteliCount k steps cur ≤ 2 ^ steps := by
  induction steps with
  | zero =>
    intro cur
    simp only [bratteliCount, Nat.pow_zero]
    split <;> omega
  | succ n ih =>
    intro cur
    simp only [bratteliCount]
    have hdown : (if cur > 0 then bratteliCount k n (cur - 1) else 0) ≤ 2 ^ n := by
      split
      · exact ih (cur - 1)
      · exact Nat.zero_le _
    have hup : (if cur < k then bratteliCount k n (cur + 1) else 0) ≤ 2 ^ n := by
      split
      · exact ih (cur + 1)
      · exact Nat.zero_le _
    have hpow : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by
      rw [Nat.pow_succ]
      omega
    omega

/-- Concrete kernel-verified U_q(sl_2)_k Verlinde intertwiner witnesses (k=2, 3, 4 at N=4, 6). -/
theorem verlinde_witness_k2_n6 : bratteliCount 2 6 0 = 4 := by decide
theorem verlinde_witness_k3_n6 : bratteliCount 3 6 0 = 5 := by decide
theorem verlinde_witness_k4_n6 : bratteliCount 4 6 0 = 5 := by decide
theorem verlinde_witness_k4_n8 : bratteliCount 4 8 0 = 14 := by decide
theorem verlinde_witness_k2_n8 : bratteliCount 2 8 0 = 8 := by decide
theorem verlinde_witness_k3_n8 : bratteliCount 3 8 0 = 13 := by decide

/-- Theorem 10b (Puncture-Count Ceiling from Positive U_q Area Gap):
    Whenever N_punc punctures each carry at least the nonzero U_q(sl_2)_k area gap a_min > 0
    within total horizon area A_star, the puncture count is strictly capped by A_star / a_min. -/
theorem puncture_count_upper_bound (N_punc a_min A_star : Nat)
    (h_gap : 0 < a_min)
    (h_area : N_punc * a_min ≤ A_star) :
    N_punc ≤ A_star / a_min := by
  exact (Nat.le_div_iff_mul_le h_gap).mpr h_area

/-- Theorem 10c (Finite Glued Hilbert Dimension Theorem for B_L U_S B_R):
    Coupling two finite sub-horizon bulk cavities (dimensions d_L, d_R) across a shared
    braided U_q(sl_2)_k corner with positive area gap a_min > 0 guarantees a strictly finite
    glued Hilbert dimension bounded by d_L * d_R * 2^(A_star / a_min). -/
theorem braided_corner_finite_glued_dimension
    (d_L d_R k N_punc a_min A_star : Nat)
    (h_gap : 0 < a_min)
    (h_area : N_punc * a_min ≤ A_star) :
    d_L * d_R * bratteliCount k N_punc 0 ≤ d_L * d_R * 2 ^ (A_star / a_min) := by
  have hN : N_punc ≤ A_star / a_min := puncture_count_upper_bound N_punc a_min A_star h_gap h_area
  have h1 : bratteliCount k N_punc 0 ≤ 2 ^ N_punc := bratteli_intertwiner_dim_bound k N_punc 0
  have h2 : 2 ^ N_punc ≤ 2 ^ (A_star / a_min) := Nat.pow_le_pow_right (by omega) hN
  exact Nat.mul_le_mul_left (d_L * d_R) (Nat.le_trans h1 h2)

end ConcreteFiniteCornerDimension

-- =============================================================================
-- Part IV: Postulate-Reduction Theorem & Unitary Page Curve Bounds
-- =============================================================================

section PostulateReductionAndPageCurve

variable {R : Type u} [OrderedCommRingOps R]

open OrderedCommRingOps

local infixl:65 " +ᵣ " => add
local infixl:70 " *ᵣ " => mul
local infix:50 " ≤ᵣ " => le

local instance : Std.Associative (add : R → R → R) := ⟨add_assoc⟩
local instance : Std.Commutative (add : R → R → R) := ⟨add_comm⟩
local instance : Std.Associative (mul : R → R → R) := ⟨mul_assoc⟩
local instance : Std.Commutative (mul : R → R → R) := ⟨mul_comm⟩

/-- Theorem 11 (Postulate-Reduction Theorem):
    Welding the pure-GR Dirichlet Brown-York horizon ceiling (E_max = R_*/G, A_* = 4*pi*R_*^2)
    with Palatini-Holst U_q(sl_2)_k corner quantization (level k = A_*/(4*pi*gamma*G*hbar),
    spin cap 2*j_max = k, area gap a_min > 0, uniform local puncture stiffness gamma_eta1)
    and cavity thermal scale (beta_BY * hbar = 2*pi*R_*, IR boost step dw_IR * R_* = c_IR * hbar)
    DERIVES all four structural relations simultaneously:
      (1) CS level & spin cap from E_max:   (gamma * hbar) * (2 * j_max) = G * E_max^2,
      (2) Planck pixel cap from E_max:      N_punc * a_min <= 4 * pi * G^2 * E_max^2,
      (3) Extensive corner frequency radius invariance (R_* cancels identically!):
            Omega_c^2 * a_bar = pi * gamma_0^2 * gamma_J * gamma_eta1,
      (4) Scale-invariant thermal boost headroom (R_* and hbar cancel identically!):
            beta_BY * dw_IR = 2 * pi * c_IR. -/
theorem postulate_reduction_theorem
    (four two pi G hbar R_star E_max A_star gamma k two_jmax : R)
    (N_punc a_min a_bar gamma_0 gamma_J gamma_eta1 gamma_eta_eff Omega_c_sq : R)
    (beta_BY dw_IR c_IR : R)
    (h_four_ne : four ≠ zero)
    (h_pi_ne : pi ≠ zero)
    (h_R_ne : R_star ≠ zero)
    (h_hbar_ne : hbar ≠ zero)
    (h_BY_ceil : G *ᵣ E_max = R_star)
    (h_area_sphere : A_star = four *ᵣ pi *ᵣ (R_star *ᵣ R_star))
    (h_CS_level : (four *ᵣ pi *ᵣ gamma *ᵣ G *ᵣ hbar) *ᵣ k = A_star)
    (h_spin_cap : two_jmax = k)
    (h_pixel_area : N_punc *ᵣ a_min ≤ᵣ A_star)
    (h_mean_tiling : N_punc *ᵣ a_bar = A_star)
    (h_ext_stiff : gamma_eta_eff = N_punc *ᵣ gamma_eta1)
    (h_omega_c : Omega_c_sq *ᵣ (four *ᵣ (R_star *ᵣ R_star)) =
        (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta_eff)
    (h_beta_BY : beta_BY *ᵣ hbar = two *ᵣ pi *ᵣ R_star)
    (h_dw_IR : dw_IR *ᵣ R_star = c_IR *ᵣ hbar) :
    -- (1) Spin cap & CS level locked to Brown-York ceiling E_max:
    ((gamma *ᵣ hbar) *ᵣ two_jmax = G *ᵣ (E_max *ᵣ E_max)) ∧
    -- (2) Total puncture count capped by E_max^2 / a_min:
    (N_punc *ᵣ a_min ≤ᵣ four *ᵣ pi *ᵣ (G *ᵣ G) *ᵣ (E_max *ᵣ E_max)) ∧
    -- (3) Collective corner frequency Omega_c^2 is strictly independent of cavity radius R_*:
    (Omega_c_sq *ᵣ a_bar = pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) ∧
    -- (4) Dimensionless thermal boost headroom beta_BY * dw_IR is strictly independent of R_* and hbar:
    (beta_BY *ᵣ dw_IR = two *ᵣ pi *ᵣ c_IR) := by
  have hA_Emax : A_star = four *ᵣ pi *ᵣ (G *ᵣ G) *ᵣ (E_max *ᵣ E_max) := by
    rw [h_area_sphere, ← h_BY_ceil]
    ac_rfl
  -- Part (1): cancel 4 * pi * G from CS level relation
  have h1 : (gamma *ᵣ hbar) *ᵣ two_jmax = G *ᵣ (E_max *ᵣ E_max) := by
    rw [h_spin_cap]
    have hG_ne : G ≠ zero := by
      intro hG0
      rw [hG0, zero_mul] at h_BY_ceil
      exact h_R_ne h_BY_ceil.symm
    have h4pi_eq : (four *ᵣ pi *ᵣ G) *ᵣ ((gamma *ᵣ hbar) *ᵣ k) =
        (four *ᵣ pi *ᵣ G) *ᵣ (G *ᵣ (E_max *ᵣ E_max)) := by
      have hl : (four *ᵣ pi *ᵣ G) *ᵣ ((gamma *ᵣ hbar) *ᵣ k) =
          (four *ᵣ pi *ᵣ gamma *ᵣ G *ᵣ hbar) *ᵣ k := by ac_rfl
      have hr : (four *ᵣ pi *ᵣ G) *ᵣ (G *ᵣ (E_max *ᵣ E_max)) =
          four *ᵣ pi *ᵣ (G *ᵣ G) *ᵣ (E_max *ᵣ E_max) := by ac_rfl
      rw [hl, hr, h_CS_level, hA_Emax]
    have h_step1 := mul_cancel_left four _ _ h_four_ne (by
      calc four *ᵣ ((pi *ᵣ G) *ᵣ ((gamma *ᵣ hbar) *ᵣ k))
        _ = (four *ᵣ pi *ᵣ G) *ᵣ ((gamma *ᵣ hbar) *ᵣ k) := by ac_rfl
        _ = (four *ᵣ pi *ᵣ G) *ᵣ (G *ᵣ (E_max *ᵣ E_max)) := h4pi_eq
        _ = four *ᵣ ((pi *ᵣ G) *ᵣ (G *ᵣ (E_max *ᵣ E_max))) := by ac_rfl)
    have h_step2 := mul_cancel_left pi _ _ h_pi_ne (by
      calc pi *ᵣ (G *ᵣ ((gamma *ᵣ hbar) *ᵣ k))
        _ = (pi *ᵣ G) *ᵣ ((gamma *ᵣ hbar) *ᵣ k) := by ac_rfl
        _ = (pi *ᵣ G) *ᵣ (G *ᵣ (E_max *ᵣ E_max)) := h_step1
        _ = pi *ᵣ (G *ᵣ (G *ᵣ (E_max *ᵣ E_max))) := by ac_rfl)
    exact mul_cancel_left G _ _ hG_ne h_step2
  -- Part (2): rewrite A_star in terms of E_max
  have h2 : N_punc *ᵣ a_min ≤ᵣ four *ᵣ pi *ᵣ (G *ᵣ G) *ᵣ (E_max *ᵣ E_max) := by
    rw [← hA_Emax]
    exact h_pixel_area
  -- Part (3): cancel 4 * R_*^2 from Omega_c^2 * (4 R_*^2) * a_bar
  have h3 : Omega_c_sq *ᵣ a_bar = pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1 := by
    have hmul : (four *ᵣ R_star *ᵣ R_star) *ᵣ (Omega_c_sq *ᵣ a_bar) =
        (four *ᵣ R_star *ᵣ R_star) *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) := by
      calc (four *ᵣ R_star *ᵣ R_star) *ᵣ (Omega_c_sq *ᵣ a_bar)
        _ = (Omega_c_sq *ᵣ (four *ᵣ (R_star *ᵣ R_star))) *ᵣ a_bar := by ac_rfl
        _ = ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta_eff) *ᵣ a_bar := by rw [h_omega_c]
        _ = ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ (N_punc *ᵣ gamma_eta1)) *ᵣ a_bar := by rw [h_ext_stiff]
        _ = (N_punc *ᵣ a_bar) *ᵣ ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) := by ac_rfl
        _ = A_star *ᵣ ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) := by rw [h_mean_tiling]
        _ = (four *ᵣ pi *ᵣ (R_star *ᵣ R_star)) *ᵣ ((gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) := by
              rw [h_area_sphere]
        _ = (four *ᵣ R_star *ᵣ R_star) *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) := by
              ac_rfl
    have hc1 := mul_cancel_left four _ _ h_four_ne (by
      calc four *ᵣ ((R_star *ᵣ R_star) *ᵣ (Omega_c_sq *ᵣ a_bar))
        _ = (four *ᵣ R_star *ᵣ R_star) *ᵣ (Omega_c_sq *ᵣ a_bar) := by ac_rfl
        _ = (four *ᵣ R_star *ᵣ R_star) *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) := hmul
        _ = four *ᵣ ((R_star *ᵣ R_star) *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1)) := by ac_rfl)
    have hc2 := mul_cancel_left R_star _ _ h_R_ne (by
      calc R_star *ᵣ (R_star *ᵣ (Omega_c_sq *ᵣ a_bar))
        _ = (R_star *ᵣ R_star) *ᵣ (Omega_c_sq *ᵣ a_bar) := by ac_rfl
        _ = (R_star *ᵣ R_star) *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1) := hc1
        _ = R_star *ᵣ (R_star *ᵣ (pi *ᵣ (gamma_0 *ᵣ gamma_0) *ᵣ gamma_J *ᵣ gamma_eta1)) := by ac_rfl)
    exact mul_cancel_left R_star _ _ h_R_ne hc2
  -- Part (4): cancel R_* * hbar from (beta_BY * hbar) * (dw_IR * R_*)
  have h4 : beta_BY *ᵣ dw_IR = two *ᵣ pi *ᵣ c_IR := by
    have hmul : (R_star *ᵣ hbar) *ᵣ (beta_BY *ᵣ dw_IR) =
        (R_star *ᵣ hbar) *ᵣ (two *ᵣ pi *ᵣ c_IR) := by
      calc (R_star *ᵣ hbar) *ᵣ (beta_BY *ᵣ dw_IR)
        _ = (beta_BY *ᵣ hbar) *ᵣ (dw_IR *ᵣ R_star) := by ac_rfl
        _ = (two *ᵣ pi *ᵣ R_star) *ᵣ (c_IR *ᵣ hbar) := by rw [h_beta_BY, h_dw_IR]
        _ = (R_star *ᵣ hbar) *ᵣ (two *ᵣ pi *ᵣ c_IR) := by ac_rfl
    have hc1 := mul_cancel_left R_star _ _ h_R_ne (by
      calc R_star *ᵣ (hbar *ᵣ (beta_BY *ᵣ dw_IR))
        _ = (R_star *ᵣ hbar) *ᵣ (beta_BY *ᵣ dw_IR) := by ac_rfl
        _ = (R_star *ᵣ hbar) *ᵣ (two *ᵣ pi *ᵣ c_IR) := hmul
        _ = R_star *ᵣ (hbar *ᵣ (two *ᵣ pi *ᵣ c_IR)) := by ac_rfl)
    exact mul_cancel_left hbar _ _ h_hbar_ne hc1
  exact ⟨h1, h2, h3, h4⟩

/-- Theorem 12 (Unitary Page Curve Endpoint Purification & Page-Peak Bounds):
    For a finite-dimensional unitary cavity+radiation evaporation trajectory whose fine-grained
    radiation entropy obeys the exact Schmidt bounds 0 <= S_rad <= S_cav_max and
    S_rad <= S_rad_max with conserved total log-dimension S_cav_max + S_rad_max = S_tot:
      (1) Peak bound: S_rad + S_rad <= S_tot at every evaporation step;
      (2) Initial purity: S_rad_max = 0 implies S_rad <= 0;
      (3) Complete evaporation purification: S_cav_max = 0 implies S_rad <= 0. -/
theorem unitary_page_curve_bounds
    (S_rad S_cav_max S_rad_max S_tot : R)
    (h_schmidt_cav : S_rad ≤ᵣ S_cav_max)
    (h_schmidt_rad : S_rad ≤ᵣ S_rad_max)
    (h_dim_sum : S_cav_max +ᵣ S_rad_max = S_tot) :
    ((S_rad +ᵣ S_rad) ≤ᵣ S_tot) ∧
    (S_rad_max = zero → S_rad ≤ᵣ zero) ∧
    (S_cav_max = zero → S_rad ≤ᵣ zero) := by
  have hpeak : (S_rad +ᵣ S_rad) ≤ᵣ S_tot := by
    rw [← h_dim_sum]
    exact add_le_add S_rad S_cav_max S_rad S_rad_max h_schmidt_cav h_schmidt_rad
  refine ⟨hpeak, ?_, ?_⟩
  · intro h0; rw [← h0]; exact h_schmidt_rad
  · intro h0; rw [← h0]; exact h_schmidt_cav

end PostulateReductionAndPageCurve

end UnifiedCavityII1

-- =============================================================================
-- Axiom & Dependency Verification (Zero `sorryAx`, Zero Custom Axioms)
-- =============================================================================
#print axioms UnifiedCavityII1.unitary_dressing_preserves_commutator
#print axioms UnifiedCavityII1.prop3_compression_identity
#print axioms UnifiedCavityII1.double_cutoff_defect_decomposition
#print axioms UnifiedCavityII1.covariant_ceiling_implies_by_bound
#print axioms UnifiedCavityII1.covariant_by_ceiling_eliminates_upper_defect
#print axioms UnifiedCavityII1.double_headroom_annihilates_defect
#print axioms UnifiedCavityII1.finite_geometric_trace_telescoping
#print axioms UnifiedCavityII1.by_ceiling_trace_normalization_and_max_entropy
#print axioms UnifiedCavityII1.coupled_cavity_clock_corner_gsl_monotonicity
#print axioms UnifiedCavityII1.cooled_pulse_entropic_compensation
#print axioms UnifiedCavityII1.wenzl_kirillov_metric_psd
#print axioms UnifiedCavityII1.glued_transfer_operator_psd
#print axioms UnifiedCavityII1.os_reflection_positivity_gram
#print axioms UnifiedCavityII1.bratteli_intertwiner_dim_bound
#print axioms UnifiedCavityII1.braided_corner_finite_glued_dimension
#print axioms UnifiedCavityII1.postulate_reduction_theorem
#print axioms UnifiedCavityII1.unitary_page_curve_bounds
