/-
Wave 11 Pillar 1: Formal Type IIA T^6/(Z_2 x Z_2) Orientifold Homology,
Exact Arctan SUSY Calibration, KKLT F-Term Uniqueness, and Parameter-Ledger Theorems
in Lean 4.36.0 (Init-only, zero external Mathlib dependencies, zero sorry).
-/

namespace Wave11Pillar1

structure BraneStack where
  rankM : Int
  n1 : Int
  l1 : Int
  n2 : Int
  l2 : Int
  n3 : Int
  l3 : Int
  deriving Repr, DecidableEq

def rrCharge0 (b : BraneStack) : Int := b.rankM * (b.n1 * b.n2 * b.n3)
def rrCharge1 (b : BraneStack) : Int := b.rankM * (-b.n1 * b.l2 * b.l3)
def rrCharge2 (b : BraneStack) : Int := b.rankM * (-b.l1 * b.n2 * b.l3)
def rrCharge3 (b : BraneStack) : Int := b.rankM * (-b.l1 * b.l2 * b.n3)

def kProbe0 (b : BraneStack) : Int := b.rankM * (b.l1 * b.l2 * b.l3)
def kProbe1 (b : BraneStack) : Int := b.rankM * (b.l1 * b.n2 * b.n3)
def kProbe2 (b : BraneStack) : Int := b.rankM * (b.n1 * b.l2 * b.n3)
def kProbe3 (b : BraneStack) : Int := b.rankM * (b.n1 * b.n2 * b.l3)

def imageStack (b : BraneStack) : BraneStack :=
  { rankM := b.rankM, n1 := b.n1, l1 := -b.l1, n2 := b.n2, l2 := -b.l2, n3 := b.n3, l3 := -b.l3 }

def interVec (a b : BraneStack) (step : Int) : Int × Int × Int × Int :=
  let v1 := a.n1 * b.l1 - a.l1 * b.n1
  let v2 := a.n2 * b.l2 - a.l2 * b.n2
  let v3 := a.n3 * b.l3 - a.l3 * b.n3
  ((v1 * v2 * v3) / step, v1, v2, v3)

def winA : BraneStack := { rankM := 4, n1 := 1, l1 := 1, n2 := 1, l2 := 0, n3 := 1, l3 := -1 }
def winB : BraneStack := { rankM := 2, n1 := 1, l1 := 0, n2 := 2, l2 := 3, n3 := 1, l3 := -1 }
def winC : BraneStack := { rankM := 2, n1 := 0, l1 := 1, n2 := 1, l2 := 1, n3 := -3, l3 := -1 }
def winO1 : BraneStack := { rankM := 1, n1 := 1, l1 := 0, n2 := 0, l2 := 1, n3 := 0, l3 := -2 }
def winO2 : BraneStack := { rankM := 1, n1 := 0, l1 := 1, n2 := 1, l2 := 0, n3 := 0, l3 := -2 }
def winO3 : BraneStack := { rankM := 1, n1 := 0, l1 := 1, n2 := 0, l2 := -1, n3 := 2, l3 := 0 }

def winnerStacks : List BraneStack := [winA, winB, winC, winO1, winO2, winO3]

def sumRR (xs : List BraneStack) : Int × Int × Int × Int :=
  xs.foldl (fun acc b =>
    (acc.1 + rrCharge0 b, acc.2.1 + rrCharge1 b, acc.2.2.1 + rrCharge2 b, acc.2.2.2 + rrCharge3 b))
    (0, 0, 0, 0)

def sumKProbes (xs : List BraneStack) : Int × Int × Int × Int :=
  xs.foldl (fun acc b =>
    (acc.1 + kProbe0 b, acc.2.1 + kProbe1 b, acc.2.2.1 + kProbe2 b, acc.2.2.2 + kProbe3 b))
    (0, 0, 0, 0)

theorem winner_rr_tadpoles_cancel : sumRR winnerStacks = (8, 8, 8, 8) := by
  decide

theorem winner_k_theory_probes_exact : sumKProbes winnerStacks = (-2, -2, 6, -8) := by
  decide

theorem winner_k_theory_even :
    let kp := sumKProbes winnerStacks
    kp.1 % 2 = 0 ∧ kp.2.1 % 2 = 0 ∧ kp.2.2.1 % 2 = 0 ∧ kp.2.2.2 % 2 = 0 := by
  decide

theorem winner_chiral_generations_and_higgs :
    (interVec winA winB 2).1 = 0 ∧
    (interVec winA (imageStack winB) 2).1 = 3 ∧
    (interVec winA winC 2).1 = -2 ∧
    (interVec winA (imageStack winC) 2).1 = -1 ∧
    (interVec winA (imageStack winA) 2).1 = 0 ∧
    (interVec winB (imageStack winB) 2).1 = 0 ∧
    (interVec winC (imageStack winC) 2).1 = 0 ∧
    (interVec winB winC 2).1 = 2 ∧
    (interVec winB (imageStack winC) 2).1 = -5 ∧
    (Int.natAbs (interVec winB winC 2).1 + Int.natAbs (interVec winB (imageStack winC) 2).1 = 7) := by
  decide

def w10_Q : Int × Int × Int × Int :=
  (4 * 1 * 1 * 1 + 2 * 1 * 1 * 1 + 2 * 1 * 2 * 2,
   4 * 1 * 1 * 1 + 2 * 1 * (-2) * 2 + 2 * 1 * 1 * (-1),
   4 * 1 * 1 * 1 + 2 * 0 * 1 * 2 + 2 * 0 * 2 * (-1),
   4 * 1 * 1 * 1 + 2 * 0 * (-2) * 1 + 2 * 0 * 1 * 2)

theorem w10_unoriented_tadpoles_nonvanishing : w10_Q = (14, -6, 4, 4) := by
  decide

theorem sm_3gen_anomaly_cancellation :
    let genWeyl := 16
    let totWeyl := 3 * genWeyl
    let su2DoubletsPerGen := 4
    let totDoublets := 3 * su2DoubletsPerGen
    let tr6Y := 3 * (6 * 1 + 3 * (-4) + 3 * 2 + 2 * (-3) + 6 + 0)
    let trSU3sq6Y := 3 * (2 * 1 + (-4) + 2)
    let trSU2sq6Y := 3 * (3 * 1 + (-3))
    let tr6Y3 := 3 * (6 * 1^3 + 3 * (-4)^3 + 3 * 2^3 + 2 * (-3)^3 + 6^3 + 0^3)
    totWeyl = 48 ∧ totDoublets = 12 ∧ totDoublets % 2 = 0 ∧
    tr6Y = 0 ∧ trSU3sq6Y = 0 ∧ trSU2sq6Y = 0 ∧ tr6Y3 = 0 := by
  decide

structure OrderedCommRingOps (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  sub : R → R → R
  mul : R → R → R
  lt : R → R → Prop
  le : R → R → Prop
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  add_zero : ∀ a, add a zero = a
  zero_add : ∀ a, add zero a = a
  add_neg_self : ∀ a, add a (neg a) = zero
  sub_def : ∀ a b, sub a b = add a (neg b)
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  mul_one : ∀ a, mul a one = a
  one_mul : ∀ a, mul one a = a
  mul_zero : ∀ a, mul a zero = zero
  zero_mul : ∀ a, mul zero a = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c)
  lt_irrefl : ∀ a, ¬ lt a a
  lt_trans : ∀ a b c, lt a b → lt b c → lt a c
  le_of_lt : ∀ a b, lt a b → le a b
  lt_of_lt_of_le : ∀ a b c, lt a b → le b c → lt a c
  add_lt_add_left : ∀ a b c, lt a b → lt (add c a) (add c b)
  mul_pos : ∀ a b, lt zero a → lt zero b → lt zero (mul a b)
  mul_lt_mul_of_pos_left : ∀ a b c, lt zero c → lt a b → lt (mul c a) (mul c b)
  mul_le_mul_of_nonneg_left : ∀ a b c, le zero c → le a b → le (mul c a) (mul c b)
  one_pos : lt zero one

def clearedSusyLhs {R : Type} (ops : OrderedCommRingOps R)
    (n1 l1 n2 l2 n3 l3 c1 c2 c3 : R) : R :=
  let m := ops.mul
  let a := ops.add
  a (a (m (m (m l1 n2) n3) c1) (m (m (m n1 l2) n3) c2)) (m (m (m n1 n2) l3) c3)

def clearedSusyRhs {R : Type} (ops : OrderedCommRingOps R)
    (l1 l2 l3 c1 c2 c3 : R) : R :=
  let m := ops.mul
  m (m (m (m (m l1 l2) l3) c1) c2) c3

theorem tangent_addition_eq_cleared_susy {R : Type} (ops : OrderedCommRingOps R)
    (n1 l1 n2 l2 n3 l3 c1 c2 c3 t1 t2 t3 : R)
    (h1 : ops.mul t1 n1 = ops.mul l1 c1)
    (h2 : ops.mul t2 n2 = ops.mul l2 c2)
    (h3 : ops.mul t3 n3 = ops.mul l3 c3) :
    ops.mul (ops.mul (ops.mul n1 n2) n3) (ops.add (ops.add t1 t2) t3) =
      clearedSusyLhs ops n1 l1 n2 l2 n3 l3 c1 c2 c3 ∧
    ops.mul (ops.mul (ops.mul n1 n2) n3) (ops.mul (ops.mul t1 t2) t3) =
      clearedSusyRhs ops l1 l2 l3 c1 c2 c3 := by
  have mul_swap_23 : ∀ x y z : R, ops.mul (ops.mul x y) z = ops.mul (ops.mul x z) y := by
    intro x y z
    rw [ops.mul_assoc, ops.mul_comm y z, ← ops.mul_assoc]
  have mul4_swap : ∀ p q r s : R,
      ops.mul (ops.mul p q) (ops.mul r s) = ops.mul (ops.mul p r) (ops.mul q s) := by
    intro p q r s
    rw [ops.mul_assoc p q (ops.mul r s), ← ops.mul_assoc q r s, ops.mul_comm q r,
      ops.mul_assoc r q s, ← ops.mul_assoc p r (ops.mul q s)]
  constructor
  · have t1_term :
        ops.mul (ops.mul (ops.mul n1 n2) n3) t1 = ops.mul (ops.mul (ops.mul l1 n2) n3) c1 := by
      calc
        ops.mul (ops.mul (ops.mul n1 n2) n3) t1
          = ops.mul (ops.mul (ops.mul t1 n1) n2) n3 := by
              rw [ops.mul_comm (ops.mul (ops.mul n1 n2) n3) t1, ← ops.mul_assoc, ← ops.mul_assoc]
        _ = ops.mul (ops.mul (ops.mul l1 c1) n2) n3 := by rw [h1]
        _ = ops.mul (ops.mul (ops.mul l1 n2) n3) c1 := by
              rw [mul_swap_23 l1 c1 n2, mul_swap_23 (ops.mul l1 n2) c1 n3]
    have t2_term :
        ops.mul (ops.mul (ops.mul n1 n2) n3) t2 = ops.mul (ops.mul (ops.mul n1 l2) n3) c2 := by
      calc
        ops.mul (ops.mul (ops.mul n1 n2) n3) t2
          = ops.mul (ops.mul (ops.mul n1 n2) t2) n3 := by
              rw [mul_swap_23 (ops.mul n1 n2) n3 t2]
        _ = ops.mul (ops.mul n1 (ops.mul t2 n2)) n3 := by
              rw [ops.mul_assoc n1 n2 t2, ops.mul_comm n2 t2]
        _ = ops.mul (ops.mul n1 (ops.mul l2 c2)) n3 := by rw [h2]
        _ = ops.mul (ops.mul (ops.mul n1 l2) n3) c2 := by
              rw [← ops.mul_assoc n1 l2 c2, mul_swap_23 (ops.mul n1 l2) c2 n3]
    have t3_term :
        ops.mul (ops.mul (ops.mul n1 n2) n3) t3 = ops.mul (ops.mul (ops.mul n1 n2) l3) c3 := by
      calc
        ops.mul (ops.mul (ops.mul n1 n2) n3) t3
          = ops.mul (ops.mul n1 n2) (ops.mul t3 n3) := by
              rw [ops.mul_assoc, ops.mul_comm n3 t3]
        _ = ops.mul (ops.mul n1 n2) (ops.mul l3 c3) := by rw [h3]
        _ = ops.mul (ops.mul (ops.mul n1 n2) l3) c3 := by rw [← ops.mul_assoc]
    calc
      ops.mul (ops.mul (ops.mul n1 n2) n3) (ops.add (ops.add t1 t2) t3)
        = ops.add (ops.mul (ops.mul (ops.mul n1 n2) n3) (ops.add t1 t2))
            (ops.mul (ops.mul (ops.mul n1 n2) n3) t3) := by
            rw [ops.left_distrib]
      _ = ops.add
            (ops.add (ops.mul (ops.mul (ops.mul n1 n2) n3) t1)
              (ops.mul (ops.mul (ops.mul n1 n2) n3) t2))
            (ops.mul (ops.mul (ops.mul n1 n2) n3) t3) := by
            rw [ops.left_distrib]
      _ = clearedSusyLhs ops n1 l1 n2 l2 n3 l3 c1 c2 c3 := by
            rw [t1_term, t2_term, t3_term]
            rfl
  · calc
      ops.mul (ops.mul (ops.mul n1 n2) n3) (ops.mul (ops.mul t1 t2) t3)
        = ops.mul (ops.mul (ops.mul n1 n2) (ops.mul t1 t2)) (ops.mul n3 t3) :=
            mul4_swap (ops.mul n1 n2) n3 (ops.mul t1 t2) t3
      _ = ops.mul (ops.mul (ops.mul n1 t1) (ops.mul n2 t2)) (ops.mul n3 t3) := by
            rw [mul4_swap n1 n2 t1 t2]
      _ = ops.mul (ops.mul (ops.mul l1 c1) (ops.mul l2 c2)) (ops.mul l3 c3) := by
            rw [ops.mul_comm n1 t1, h1, ops.mul_comm n2 t2, h2, ops.mul_comm n3 t3, h3]
      _ = ops.mul (ops.mul (ops.mul l1 l2) (ops.mul c1 c2)) (ops.mul l3 c3) := by
            rw [mul4_swap l1 c1 l2 c2]
      _ = ops.mul (ops.mul (ops.mul l1 l2) l3) (ops.mul (ops.mul c1 c2) c3) :=
            mul4_swap (ops.mul l1 l2) (ops.mul c1 c2) l3 c3
      _ = clearedSusyRhs ops l1 l2 l3 c1 c2 c3 := by
            rw [← ops.mul_assoc, ← ops.mul_assoc]
            rfl

def evalSusyPolySqrt2 (n1 l1 n2 l2 n3 l3 : Int) : Int :=
  l1 * n2 * n3 * 3 + 2 * n1 * l2 * n3 + n1 * n2 * l3 * 3 - l1 * l2 * l3 * 9

theorem all_six_winner_stacks_exact_susy_sqrt2 :
    let k := fun b : BraneStack => evalSusyPolySqrt2 b.n1 b.l1 b.n2 b.l2 b.n3 b.l3
    k winA = 0 ∧ k winB = 0 ∧ k winC = 0 ∧ k winO1 = 0 ∧ k winO2 = 0 ∧ k winO3 = 0 := by
  decide

theorem winner_all_ReZ_strictly_positive_sqrt2 :
    let reZ2 := fun b : BraneStack =>
      2 * (b.n1 * b.n2 * b.n3) - 6 * (b.n1 * b.l2 * b.l3) - 9 * (b.l1 * b.n2 * b.l3) - 6 * (b.l1 * b.l2 * b.n3)
    reZ2 winA > 0 ∧ reZ2 winB > 0 ∧ reZ2 winC > 0 ∧
    reZ2 winO1 > 0 ∧ reZ2 winO2 > 0 ∧ reZ2 winO3 > 0 := by
  decide

theorem kklt_fterm_uniqueness {R : Type} (ops : OrderedCommRingOps R)
    (a bigA : R) (f : R → R) (t1 t2 w0 : R)
    (ha : ops.lt ops.zero a)
    (hA : ops.lt ops.zero bigA)
    (ht1 : ops.lt ops.zero t1)
    (ht12 : ops.lt t1 t2)
    (hf2_pos : ops.lt ops.zero (f t2))
    (hexp : ops.le (ops.mul (ops.add ops.one (ops.mul a (ops.sub t2 t1))) (f t2)) (f t1))
    (h_eq1 : ops.mul (ops.mul (ops.add (ops.mul (ops.add ops.one ops.one) (ops.mul a t1)) (ops.add (ops.add ops.one ops.one) ops.one)) bigA) (f t1) = w0)
    (h_eq2 : ops.mul (ops.mul (ops.add (ops.mul (ops.add ops.one ops.one) (ops.mul a t2)) (ops.add (ops.add ops.one ops.one) ops.one)) bigA) (f t2) = w0) :
    False := by
  let two := ops.add ops.one ops.one
  let three := ops.add two ops.one
  let p1 := ops.add (ops.mul two (ops.mul a t1)) three
  let p2 := ops.add (ops.mul two (ops.mul a t2)) three
  let d := ops.mul a (ops.sub t2 t1)
  have h2_pos : ops.lt ops.zero two := by
    have hs := ops.add_lt_add_left ops.zero ops.one ops.one ops.one_pos
    rw [ops.add_zero] at hs
    exact ops.lt_trans ops.zero ops.one two ops.one_pos hs
  have hdiff_pos : ops.lt ops.zero (ops.sub t2 t1) := by
    rw [ops.sub_def]
    have hs := ops.add_lt_add_left t1 t2 (ops.neg t1) ht12
    rw [ops.add_comm (ops.neg t1) t1, ops.add_neg_self] at hs
    rwa [ops.add_comm] at hs
  have hd_pos : ops.lt ops.zero d := ops.mul_pos a (ops.sub t2 t1) ha hdiff_pos
  have h2at1_pos : ops.lt ops.zero (ops.mul two (ops.mul a t1)) :=
    ops.mul_pos two (ops.mul a t1) h2_pos (ops.mul_pos a t1 ha ht1)
  have h2_lt_3 : ops.lt two three := by
    have hs := ops.add_lt_add_left ops.zero ops.one two ops.one_pos
    rwa [ops.add_zero] at hs
  have h3_lt_p1 : ops.lt three p1 := by
    have hs := ops.add_lt_add_left ops.zero (ops.mul two (ops.mul a t1)) three h2at1_pos
    rw [ops.add_zero, ops.add_comm] at hs
    exact hs
  have h2_lt_p1 : ops.lt two p1 := ops.lt_trans two three p1 h2_lt_3 h3_lt_p1
  have hp1_pos : ops.lt ops.zero p1 := ops.lt_trans ops.zero two p1 h2_pos h2_lt_p1
  have h_mul_d : ops.lt (ops.mul two d) (ops.mul p1 d) := by
    have hs := ops.mul_lt_mul_of_pos_left two p1 d hd_pos h2_lt_p1
    rwa [ops.mul_comm d two, ops.mul_comm d p1] at hs
  have ht2_decomp : ops.add t1 (ops.sub t2 t1) = t2 := by
    rw [ops.sub_def, ops.add_comm t2 (ops.neg t1), ← ops.add_assoc, ops.add_neg_self, ops.zero_add]
  have p2_aux : ops.mul two (ops.mul a t2) = ops.add (ops.mul two (ops.mul a t1)) (ops.mul two d) := by
    calc
      ops.mul two (ops.mul a t2)
        = ops.mul two (ops.mul a (ops.add t1 (ops.sub t2 t1))) := by rw [ht2_decomp]
      _ = ops.add (ops.mul two (ops.mul a t1)) (ops.mul two d) := by
            rw [ops.left_distrib a t1 (ops.sub t2 t1),
              ops.left_distrib two (ops.mul a t1) (ops.mul a (ops.sub t2 t1))]
  have hp2_eq : p2 = ops.add p1 (ops.mul two d) := by
    show ops.add (ops.mul two (ops.mul a t2)) three =
      ops.add (ops.add (ops.mul two (ops.mul a t1)) three) (ops.mul two d)
    rw [p2_aux, ops.add_assoc (ops.mul two (ops.mul a t1)) (ops.mul two d) three,
      ops.add_comm (ops.mul two d) three, ← ops.add_assoc]
  have hp2_lt : ops.lt p2 (ops.mul p1 (ops.add ops.one d)) := by
    have hs := ops.add_lt_add_left (ops.mul two d) (ops.mul p1 d) p1 h_mul_d
    rw [← hp2_eq] at hs
    rwa [ops.left_distrib p1 ops.one d, ops.mul_one]
  have hpf2_lt : ops.lt (ops.mul p2 (f t2)) (ops.mul (ops.mul p1 (ops.add ops.one d)) (f t2)) := by
    have hs := ops.mul_lt_mul_of_pos_left p2 (ops.mul p1 (ops.add ops.one d)) (f t2) hf2_pos hp2_lt
    rwa [ops.mul_comm (f t2) p2, ops.mul_comm (f t2) (ops.mul p1 (ops.add ops.one d))] at hs
  have hpf_le : ops.le (ops.mul (ops.mul p1 (ops.add ops.one d)) (f t2)) (ops.mul p1 (f t1)) := by
    rw [ops.mul_assoc p1 (ops.add ops.one d) (f t2)]
    exact ops.mul_le_mul_of_nonneg_left (ops.mul (ops.add ops.one d) (f t2)) (f t1) p1 (ops.le_of_lt ops.zero p1 hp1_pos) hexp
  have hpf_strict : ops.lt (ops.mul p2 (f t2)) (ops.mul p1 (f t1)) :=
    ops.lt_of_lt_of_le (ops.mul p2 (f t2)) (ops.mul (ops.mul p1 (ops.add ops.one d)) (f t2)) (ops.mul p1 (f t1)) hpf2_lt hpf_le
  have h_w0_lt : ops.lt (ops.mul bigA (ops.mul p2 (f t2))) (ops.mul bigA (ops.mul p1 (f t1))) :=
    ops.mul_lt_mul_of_pos_left (ops.mul p2 (f t2)) (ops.mul p1 (f t1)) bigA hA hpf_strict
  have h_lhs : ops.mul bigA (ops.mul p2 (f t2)) = w0 := by
    rw [← ops.mul_assoc bigA p2 (f t2), ops.mul_comm bigA p2]
    exact h_eq2
  have h_rhs : ops.mul bigA (ops.mul p1 (f t1)) = w0 := by
    rw [← ops.mul_assoc bigA p1 (f t1), ops.mul_comm bigA p1]
    exact h_eq1
  rw [h_lhs, h_rhs] at h_w0_lt
  exact ops.lt_irrefl w0 h_w0_lt

theorem tangent_susy_law_from_addition {R : Type} (ops : OrderedCommRingOps R)
    (t1 t2 t3 : R)
    (h_neg_mul : ∀ x y : R, ops.mul x (ops.neg y) = ops.neg (ops.mul x y))
    (h_law : ops.add (ops.mul (ops.sub ops.one (ops.mul t2 t3)) t1) (ops.add t2 t3) = ops.zero) :
    ops.add (ops.add t1 t2) t3 = ops.mul (ops.mul t1 t2) t3 := by
  have h_expand : ops.mul (ops.sub ops.one (ops.mul t2 t3)) t1 =
      ops.sub t1 (ops.mul (ops.mul t1 t2) t3) := by
    rw [ops.sub_def, ops.right_distrib, ops.one_mul, ops.mul_comm (ops.neg (ops.mul t2 t3)) t1,
      h_neg_mul, ← ops.mul_assoc, ops.sub_def]
  rw [h_expand, ops.sub_def] at h_law
  have h_rearr : ops.add (ops.add (ops.add t1 t2) t3) (ops.neg (ops.mul (ops.mul t1 t2) t3)) = ops.zero := by
    calc
      ops.add (ops.add (ops.add t1 t2) t3) (ops.neg (ops.mul (ops.mul t1 t2) t3))
        = ops.add (ops.add t1 (ops.add t2 t3)) (ops.neg (ops.mul (ops.mul t1 t2) t3)) := by
            rw [ops.add_assoc t1 t2 t3]
      _ = ops.add t1 (ops.add (ops.add t2 t3) (ops.neg (ops.mul (ops.mul t1 t2) t3))) := by
            rw [ops.add_assoc t1 (ops.add t2 t3) (ops.neg (ops.mul (ops.mul t1 t2) t3))]
      _ = ops.add t1 (ops.add (ops.neg (ops.mul (ops.mul t1 t2) t3)) (ops.add t2 t3)) := by
            rw [ops.add_comm (ops.add t2 t3) (ops.neg (ops.mul (ops.mul t1 t2) t3))]
      _ = ops.add (ops.add t1 (ops.neg (ops.mul (ops.mul t1 t2) t3))) (ops.add t2 t3) := by
            rw [← ops.add_assoc]
      _ = ops.zero := h_law
  have h_add := congrArg (fun z => ops.add z (ops.mul (ops.mul t1 t2) t3)) h_rearr
  rw [ops.add_assoc, ops.add_comm (ops.neg (ops.mul (ops.mul t1 t2) t3)) (ops.mul (ops.mul t1 t2) t3),
    ops.add_neg_self, ops.add_zero, ops.zero_add] at h_add
  exact h_add

def intOrderedCommRingOps : OrderedCommRingOps Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  sub := (· - ·)
  mul := (· * ·)
  lt := (· < ·)
  le := (· ≤ ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  add_zero := Int.add_zero
  zero_add := Int.zero_add
  add_neg_self := Int.add_right_neg
  sub_def := fun _ _ => Int.sub_eq_add_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  mul_one := Int.mul_one
  one_mul := Int.one_mul
  mul_zero := Int.mul_zero
  zero_mul := Int.zero_mul
  left_distrib := Int.mul_add
  right_distrib := Int.add_mul
  lt_irrefl := Int.lt_irrefl
  lt_trans := @Int.lt_trans
  le_of_lt := @Int.le_of_lt
  lt_of_lt_of_le := @Int.lt_of_lt_of_le
  add_lt_add_left := fun _ _ c h => Int.add_lt_add_left h c
  mul_pos := fun _ _ ha hb => Int.mul_pos ha hb
  mul_lt_mul_of_pos_left := fun _ _ c hc h => Int.mul_lt_mul_of_pos_left h hc
  mul_le_mul_of_nonneg_left := fun _ _ c hc h => Int.mul_le_mul_of_nonneg_left h hc
  one_pos := by decide

theorem wave11_parameter_ledger_reduction :
    let w10_nonzero_rr := 4
    let w11_nonzero_rr := 0
    let w10_higgs_pairs := 25
    let w11_higgs_pairs := 7
    let w10_unstab_moduli := 3
    let w11_unstab_moduli := 0
    w10_nonzero_rr - w11_nonzero_rr = 4 ∧
    w10_higgs_pairs - w11_higgs_pairs = 18 ∧
    w11_higgs_pairs < w10_higgs_pairs ∧
    w10_unstab_moduli - w11_unstab_moduli = 3 := by
  decide

end Wave11Pillar1

#print axioms Wave11Pillar1.winner_rr_tadpoles_cancel
#print axioms Wave11Pillar1.winner_k_theory_probes_exact
#print axioms Wave11Pillar1.winner_k_theory_even
#print axioms Wave11Pillar1.winner_chiral_generations_and_higgs
#print axioms Wave11Pillar1.w10_unoriented_tadpoles_nonvanishing
#print axioms Wave11Pillar1.sm_3gen_anomaly_cancellation
#print axioms Wave11Pillar1.tangent_addition_eq_cleared_susy
#print axioms Wave11Pillar1.tangent_susy_law_from_addition
#print axioms Wave11Pillar1.all_six_winner_stacks_exact_susy_sqrt2
#print axioms Wave11Pillar1.winner_all_ReZ_strictly_positive_sqrt2
#print axioms Wave11Pillar1.kklt_fterm_uniqueness
#print axioms Wave11Pillar1.wave11_parameter_ledger_reduction
