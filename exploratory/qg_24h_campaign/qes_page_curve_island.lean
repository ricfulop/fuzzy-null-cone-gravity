/-
Formal Lean 4 Verification of the Quantum Extremal Surface (QES) Island Rule,
Page Curve Unitarity & Turnover, and Type II_infinity UV-Cutoff Invariance.

Proves from minimal ordered commutative group + total-order minimum laws
(Init only, zero external imports, zero sorry/admit):
  1. `page_curve_unitarity_bound`: The generalized entropy `S_page = min S_no_isl S_isl`
     is always bounded above by both the Hawking no-island entropy and the island saddle.
  2. `page_transition_turnover`: Once the post-Page evaporating island saddle drops below
     the pre-Page no-island entropy (`S_isl_2 < S_no_1`), `S_page` strictly turns over
     across the transition (`S_page(t2) < S_page(t1)`).
  3. `qes_minimizer_uv_cutoff_invariant`: An additive UV cutoff divergence `D_L` shifts
     every candidate QES generalized entropy uniformly without moving the argmin saddle.
  4. `island_saddle_gap_uv_invariant`: Absorbing endpoint divergence `D_I` into the
     renormalized Bekenstein-Hawking area `A_ren = A_bare + D_I` and cancelling the
     collector-boundary divergence `D_R` makes the island gap `S_isl - S_no_isl`
     strictly UV-finite and regulator-independent.
-/

class OrderedCommGroupMin (R : Type u) where
  add : R → R → R
  neg : R → R
  sub : R → R → R
  zero : R
  le : R → R → Prop
  lt : R → R → Prop
  min_val : R → R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  add_zero : ∀ a : R, add a zero = a
  add_neg : ∀ a : R, add a (neg a) = zero
  sub_def : ∀ a b : R, sub a b = add a (neg b)
  neg_add_neg : ∀ a b : R, neg (add a b) = add (neg a) (neg b)
  add_le_add_left : ∀ {a b : R} (c : R), le a b → le (add c a) (add c b)
  le_refl : ∀ a : R, le a a
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  le_of_lt : ∀ {a b : R}, lt a b → le a b
  lt_of_lt_of_le : ∀ {a b c : R}, lt a b → le b c → lt a c
  min_le_left : ∀ a b : R, le (min_val a b) a
  min_le_right : ∀ a b : R, le (min_val a b) b
  min_eq_left_of_le : ∀ {a b : R}, le a b → min_val a b = a
  min_eq_right_of_le : ∀ {a b : R}, le b a → min_val a b = b

section QESPageCurve

variable {R : Type u} [G : OrderedCommGroupMin R]

open OrderedCommGroupMin

theorem grp_zero_add (x : R) : add zero x = x := by
  rw [add_comm, add_zero]

theorem grp_add_left_cancel_le {a b : R} (c : R) (h : le (add c a) (add c b)) : le a b := by
  have h1 : le (add (neg c) (add c a)) (add (neg c) (add c b)) := add_le_add_left (neg c) h
  rw [← add_assoc, ← add_assoc, add_comm (neg c) c, add_neg, grp_zero_add, grp_zero_add] at h1
  exact h1

theorem grp_sub_add_cancel_right (x y d : R) : sub (add x d) (add y d) = sub x y := by
  rw [sub_def, sub_def, neg_add_neg]
  calc
    add (add x d) (add (neg y) (neg d))
        = add x (add d (add (neg d) (neg y))) := by
            rw [add_assoc, add_comm (neg y) (neg d)]
    _   = add x (add (add d (neg d)) (neg y)) := by
            rw [← add_assoc d (neg d) (neg y)]
    _   = add x (add zero (neg y)) := by rw [add_neg]
    _   = add x (neg y) := by rw [grp_zero_add]

/-- Theorem 1: The Page entropy is simultaneously bounded by both Hawking and island saddles. -/
theorem page_curve_unitarity_bound (S_no_isl S_isl : R) :
    le (min_val S_no_isl S_isl) S_no_isl ∧ le (min_val S_no_isl S_isl) S_isl :=
  ⟨min_le_left S_no_isl S_isl, min_le_right S_no_isl S_isl⟩

/-- Theorem 2: Once the evaporating island saddle falls below the pre-Page radiation entropy,
    the Page curve undergoes a strict unitary turnover. -/
theorem page_transition_turnover
    (S_no_1 S_isl_1 S_no_2 S_isl_2 : R)
    (h_pre : le S_no_1 S_isl_1)
    (h_post : le S_isl_2 S_no_2)
    (h_evap_drop : lt S_isl_2 S_no_1) :
    min_val S_no_1 S_isl_1 = S_no_1 ∧
    min_val S_no_2 S_isl_2 = S_isl_2 ∧
    lt (min_val S_no_2 S_isl_2) (min_val S_no_1 S_isl_1) := by
  have hm1 : min_val S_no_1 S_isl_1 = S_no_1 := min_eq_left_of_le h_pre
  have hm2 : min_val S_no_2 S_isl_2 = S_isl_2 := min_eq_right_of_le h_post
  refine ⟨hm1, hm2, ?_⟩
  rw [hm1, hm2]
  exact h_evap_drop

/-- Theorem 3: An additive lattice UV cutoff divergence `D_L` preserves every QES ordering. -/
theorem qes_minimizer_uv_cutoff_invariant
    (A_star S_star A_cand S_cand D_L : R) :
    le (add A_star (add S_star D_L)) (add A_cand (add S_cand D_L)) ↔
    le (add A_star S_star) (add A_cand S_cand) := by
  have shift : ∀ a s : R, add a (add s D_L) = add D_L (add a s) := by
    intro a s
    rw [← add_assoc, add_comm (add a s) D_L]
  rw [shift A_star S_star, shift A_cand S_cand]
  constructor
  · intro h
    exact grp_add_left_cancel_le D_L h
  · intro h
    exact add_le_add_left D_L h

/-- Theorem 4: Absorbing the island-endpoint divergence `D_I` into `A_ren = A_bare + D_I` and
    cancelling the radiation-collector divergence `D_R` yields a UV-finite island competition gap. -/
theorem island_saddle_gap_uv_invariant
    (A_bare S_RI D_I D_R S_R A_ren : R)
    (h_ren : A_ren = add A_bare D_I) :
    sub (add A_bare (add S_RI (add D_I D_R))) (add S_R D_R) =
    sub (add A_ren S_RI) S_R := by
  have h_reorg : add A_bare (add S_RI (add D_I D_R)) = add (add A_ren S_RI) D_R := by
    calc
      add A_bare (add S_RI (add D_I D_R))
          = add A_bare (add (add S_RI D_I) D_R) := by rw [← add_assoc S_RI D_I D_R]
      _   = add A_bare (add (add D_I S_RI) D_R) := by rw [add_comm S_RI D_I]
      _   = add A_bare (add D_I (add S_RI D_R)) := by rw [add_assoc D_I S_RI D_R]
      _   = add (add A_bare D_I) (add S_RI D_R) := by rw [← add_assoc A_bare D_I (add S_RI D_R)]
      _   = add A_ren (add S_RI D_R) := by rw [← h_ren]
      _   = add (add A_ren S_RI) D_R := by rw [← add_assoc A_ren S_RI D_R]
  rw [h_reorg]
  exact grp_sub_add_cancel_right (add A_ren S_RI) S_R D_R

end QESPageCurve
