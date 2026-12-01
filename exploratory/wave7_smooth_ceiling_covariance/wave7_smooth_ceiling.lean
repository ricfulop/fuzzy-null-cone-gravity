/-
  Wave 7B: Smooth-Ceiling / Finite-Trace Lorentz Covariance Bounds & Renormalization
  Pure Lean 4.36.0 Init (zero Mathlib, zero sorry, zero custom axioms).
-/

namespace Wave7SmoothCeiling

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -a := by omega
    have hnn := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hnn
    exact hnn

private theorem int_sq_eq_zero_iff (a : Int) : a * a = 0 ↔ a = 0 := by
  constructor
  · intro h
    rcases Int.mul_eq_zero.mp h with h1 | h1 <;> exact h1
  · intro h
    subst h
    decide

-- ============================================================================
-- Part 1: Conditional Surviving-State Defect Renormalization & Unmasking
-- ============================================================================

def sumW : List (Int × Int) → Int
  | [] => 0
  | (w, _) :: xs => w + sumW xs

def sumWA : List (Int × Int) → Int
  | [] => 0
  | (w, a) :: xs => w * a + sumWA xs

def AllWeightedLower (aMin : Int) : List (Int × Int) → Prop
  | [] => True
  | (w, a) :: xs => (0 ≤ w ∧ aMin ≤ a) ∧ AllWeightedLower aMin xs

/-- Every non-negative weighted fiber average respects the fiber lower bound `aMin`,
    independently of how small the total weight `sumW xs` is. -/
theorem surviving_weighted_defect_lower_bound
    (aMin : Int) (xs : List (Int × Int)) (h : AllWeightedLower aMin xs) :
    sumW xs * aMin ≤ sumWA xs := by
  induction xs with
  | nil =>
    simp [sumW, sumWA]
  | cons hd tl ih =>
    rcases hd with ⟨w, a⟩
    rcases h with ⟨⟨hw, ha⟩, htl⟩
    have hrest : sumW tl * aMin ≤ sumWA tl := ih htl
    have hterm : w * aMin ≤ w * a := Int.mul_le_mul_of_nonneg_left ha hw
    simp only [sumW, sumWA]
    rw [Int.add_mul]
    exact Int.add_le_add hterm hrest

/-- Unmasking theorem for projected defects: if `pSurv > 0` and the raw projected
    norm satisfies `pSurv * dNormSq = dRawSq` with `pSurv * aMin ≤ dRawSq`, then the
    conditional surviving-state defect `dNormSq` cannot fall below `aMin`, even as
    vanishing `pSurv` forces `dRawSq` below arbitrary small thresholds. -/
theorem conditional_renorm_unmasking
    (pSurv dRawSq dNormSq aMin : Int)
    (hp : 0 < pSurv)
    (hnorm : pSurv * dNormSq = dRawSq)
    (hlb : pSurv * aMin ≤ dRawSq) :
    aMin ≤ dNormSq := by
  rcases Int.lt_trichotomy dNormSq aMin with hlt | heq | hgt
  · have hltRaw : pSurv * dNormSq < pSurv * aMin := Int.mul_lt_mul_of_pos_left hlt hp
    rw [hnorm] at hltRaw
    exact absurd hltRaw (Int.not_lt.mpr hlb)
  · omega
  · omega

-- ============================================================================
-- Part 2: Exact Non-Commutative Smooth-Filter Commutator Factorization
-- ============================================================================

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

section SmoothFilterAlgebra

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

def smoothDefect (W x y : A) : A :=
  comm ((W *ₐ x) *ₐ W) ((W *ₐ y) *ₐ W) -ₐ (((W *ₐ W) *ₐ comm x y) *ₐ (W *ₐ W))

def rampChannelTerm (W x y : A) : A :=
  ((((W *ₐ W) *ₐ x) *ₐ comm W y) *ₐ W)
    -ₐ ((((W *ₐ comm W x) *ₐ y) *ₐ W) *ₐ W)
    -ₐ (((W *ₐ comm W x) *ₐ comm W y) *ₐ W)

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

private theorem sub_zero_self (a : A) : (a -ₐ zero) = a := by
  rw [sub_eq_add_neg, neg_zero_eq, add_zero]

private theorem rampChannelTerm_collapse (W x y : A) :
    rampChannelTerm W x y =
      ((W *ₐ (x *ₐ ((W *ₐ W) *ₐ (y *ₐ W)))) -ₐ ((W *ₐ W) *ₐ ((x *ₐ y) *ₐ (W *ₐ W)))) := by
  unfold rampChannelTerm comm
  simp only [sub_eq_add_neg, left_distrib, right_distrib, mul_neg, neg_mul, neg_add_rev, neg_neg_eq, mul_assoc]
  -- After normalizing, extract exact zero-sum pairs cleanly via AC rewriting
  let t1 := W *ₐ (W *ₐ (x *ₐ (W *ₐ (y *ₐ W))))
  let t2 := W *ₐ (x *ₐ (W *ₐ (y *ₐ (W *ₐ W))))
  let t3 := W *ₐ (W *ₐ (x *ₐ (y *ₐ (W *ₐ W))))
  let res := W *ₐ (x *ₐ (W *ₐ (W *ₐ (y *ₐ W)))) +ₐ (-ₐ (W *ₐ (W *ₐ (x *ₐ (y *ₐ (W *ₐ W))))))
  have hre :
      W *ₐ (W *ₐ (x *ₐ (W *ₐ (y *ₐ W)))) +ₐ (-ₐ (W *ₐ (W *ₐ (x *ₐ (y *ₐ (W *ₐ W)))))) +ₐ
          (-ₐ (W *ₐ (W *ₐ (x *ₐ (y *ₐ (W *ₐ W))))) +ₐ W *ₐ (x *ₐ (W *ₐ (y *ₐ (W *ₐ W))))) +ₐ
        (-ₐ (W *ₐ (W *ₐ (x *ₐ (W *ₐ (y *ₐ W))))) +ₐ W *ₐ (x *ₐ (W *ₐ (W *ₐ (y *ₐ W)))) +ₐ
          (W *ₐ (W *ₐ (x *ₐ (y *ₐ (W *ₐ W)))) +ₐ (-ₐ (W *ₐ (x *ₐ (W *ₐ (y *ₐ (W *ₐ W))))))))
      = (t1 +ₐ (-ₐ t1)) +ₐ (t2 +ₐ (-ₐ t2)) +ₐ (t3 +ₐ (-ₐ t3)) +ₐ res := by
    dsimp only [t1, t2, t3, res]
    ac_rfl
  rw [hre, add_neg, add_neg, add_neg, zero_add, zero_add, zero_add]

/-- Exact smooth-filter commutator defect factorization for arbitrary ring elements
    `W, x, y`: every contribution is bilinear/linear in `[W, x]` and `[W, y]`. -/
theorem smooth_filter_commutator_factorization (W x y : A) :
    smoothDefect W x y = rampChannelTerm W x y -ₐ rampChannelTerm W y x := by
  rw [rampChannelTerm_collapse W x y, rampChannelTerm_collapse W y x]
  unfold smoothDefect comm
  simp only [sub_eq_add_neg, left_distrib, right_distrib, mul_neg, neg_mul, neg_add_rev, neg_neg_eq, mul_assoc]
  ac_rfl

/-- Exact reduction to projector compression defect `-W*x*(1-W)*y*W + W*y*(1-W)*x*W`
    when `W` is an idempotent projector (`W * W = W`). -/
theorem smooth_defect_eq_proj_defect (W x y : A) (hW2 : W *ₐ W = W) :
    smoothDefect W x y =
      (-ₐ (((W *ₐ x) *ₐ (one -ₐ W)) *ₐ (y *ₐ W))) +ₐ (((W *ₐ y) *ₐ (one -ₐ W)) *ₐ (x *ₐ W)) := by
  unfold smoothDefect comm
  have h1 : (((W *ₐ x) *ₐ W) *ₐ ((W *ₐ y) *ₐ W)) = (W *ₐ (x *ₐ (W *ₐ (y *ₐ W)))) := by
    calc (((W *ₐ x) *ₐ W) *ₐ ((W *ₐ y) *ₐ W))
      _ = (W *ₐ (x *ₐ ((W *ₐ W) *ₐ (y *ₐ W)))) := by ac_rfl
      _ = (W *ₐ (x *ₐ (W *ₐ (y *ₐ W)))) := by rw [hW2]
  have h2 : (((W *ₐ y) *ₐ W) *ₐ ((W *ₐ x) *ₐ W)) = (W *ₐ (y *ₐ (W *ₐ (x *ₐ W)))) := by
    calc (((W *ₐ y) *ₐ W) *ₐ ((W *ₐ x) *ₐ W))
      _ = (W *ₐ (y *ₐ ((W *ₐ W) *ₐ (x *ₐ W)))) := by ac_rfl
      _ = (W *ₐ (y *ₐ (W *ₐ (x *ₐ W)))) := by rw [hW2]
  have h3 : (((W *ₐ W) *ₐ ((x *ₐ y) -ₐ (y *ₐ x))) *ₐ (W *ₐ W)) =
      (W *ₐ (((x *ₐ y) -ₐ (y *ₐ x)) *ₐ W)) := by
    rw [hW2]; ac_rfl
  rw [h1, h2, h3]
  simp only [sub_eq_add_neg, left_distrib, right_distrib, mul_one, mul_neg, neg_mul, neg_add_rev, neg_neg_eq, mul_assoc]
  ac_rfl

/-- If the spectral filter `W` commutes with both boost generators `Kx` and `Ky`,
    the generalized smooth defect vanishes identically. -/
theorem smooth_defect_zero_of_comm (W x y : A) (hx : comm W x = zero) (hy : comm W y = zero) :
    smoothDefect W x y = zero := by
  rw [smooth_filter_commutator_factorization W x y]
  have hz : ∀ a b : A, comm W a = zero → comm W b = zero → rampChannelTerm W a b = zero := by
    intro a b ha hb
    unfold rampChannelTerm
    rw [ha, hb]
    simp only [mul_zero, zero_mul, sub_zero_self]
  rw [hz x y hx hy, hz y x hy hx]
  exact sub_zero_self zero

end SmoothFilterAlgebra

-- ============================================================================
-- Part 3: Discrete Cauchy-Schwarz Smooth-Ramp Lower Bounds & Equality Theorem
-- ============================================================================

def sumInt : List Int → Int
  | [] => 0
  | x :: xs => x + sumInt xs

def sumSqInt : List Int → Int
  | [] => 0
  | x :: xs => x * x + sumSqInt xs

def sumPow4Int : List Int → Int
  | [] => 0
  | x :: xs => x * x * x * x + sumPow4Int xs

def sumSqDiffFrom (x : Int) : List Int → Int
  | [] => 0
  | y :: ys => (x - y) * (x - y) + sumSqDiffFrom x ys

def pairSqDiff : List Int → Int
  | [] => 0
  | x :: xs => sumSqDiffFrom x xs + pairSqDiff xs

def diffs : List Int → List Int
  | [] => []
  | [_] => []
  | a :: b :: tl => (a - b) :: diffs (b :: tl)

def lastOr : Int → List Int → Int
  | d, [] => d
  | _, h :: t => lastOr h t

private theorem lastOr_cons (a b : Int) (tl : List Int) : lastOr a (b :: tl) = lastOr b tl := rfl

private theorem sumSqDiffFrom_nonneg (x : Int) (xs : List Int) : 0 ≤ sumSqDiffFrom x xs := by
  induction xs with
  | nil => simp [sumSqDiffFrom]
  | cons y ys ih =>
    simp only [sumSqDiffFrom]
    exact Int.add_nonneg (int_sq_nonneg (x - y)) ih

theorem pairSqDiff_nonneg (ds : List Int) : 0 ≤ pairSqDiff ds := by
  induction ds with
  | nil => decide
  | cons x xs ih =>
    simp only [pairSqDiff]
    exact Int.add_nonneg (sumSqDiffFrom_nonneg x xs) ih

private theorem sumSqDiffFrom_formula (x : Int) (xs : List Int) :
    sumSqDiffFrom x xs = (xs.length : Int) * (x * x) - 2 * x * sumInt xs + sumSqInt xs := by
  induction xs with
  | nil => simp [sumSqDiffFrom, sumInt, sumSqInt]
  | cons y ys ih =>
    simp only [sumSqDiffFrom, sumInt, sumSqInt, List.length_cons] at ih ⊢
    grind

/-- Exact discrete Lagrange identity over `List Int`:
    `pairSqDiff ds = ds.length * sumSqInt ds - (sumInt ds)^2`. -/
theorem lagrange_sum_sq_identity (ds : List Int) :
    pairSqDiff ds = (ds.length : Int) * sumSqInt ds - sumInt ds * sumInt ds := by
  induction ds with
  | nil => decide
  | cons x xs ih =>
    simp only [pairSqDiff, sumInt, sumSqInt, List.length_cons] at ih ⊢
    rw [sumSqDiffFrom_formula x xs, ih]
    grind

/-- Exact Discrete Cauchy-Schwarz Lower Bound on ramp step costs:
    for ANY integer-scaled smooth taper step vector `ds` of length `M`,
    `M * sumSqInt ds >= (sumInt ds)^2`. -/
theorem discrete_cauchy_schwarz_ramp_bound (ds : List Int) :
    sumInt ds * sumInt ds ≤ (ds.length : Int) * sumSqInt ds := by
  have hlag := lagrange_sum_sq_identity ds
  have hnn := pairSqDiff_nonneg ds
  omega

/-- Equality in the Cauchy-Schwarz ramp bound holds IF AND ONLY IF all pairwise step
    differences vanish (`pairSqDiff ds = 0`), i.e., every ramp shell takes the exact
    same drop (uniform linear ramp). -/
theorem cauchy_schwarz_saturation_iff_uniform (ds : List Int) :
    ((ds.length : Int) * sumSqInt ds = sumInt ds * sumInt ds) ↔ pairSqDiff ds = 0 := by
  have hlag := lagrange_sum_sq_identity ds
  omega

theorem pairSqDiff_eq_zero_forall (ds : List Int) :
    pairSqDiff ds = 0 → ∀ a b : Int, a ∈ ds → b ∈ ds → a = b := by
  induction ds with
  | nil =>
    intro _ a b ha _
    cases ha
  | cons x xs ih =>
    intro h0 a b ha hb
    have hx : sumSqDiffFrom x xs = 0 := by
      have h1 := sumSqDiffFrom_nonneg x xs
      have h2 := pairSqDiff_nonneg xs
      simp only [pairSqDiff] at h0
      omega
    have htl : pairSqDiff xs = 0 := by
      have h1 := sumSqDiffFrom_nonneg x xs
      have h2 := pairSqDiff_nonneg xs
      simp only [pairSqDiff] at h0
      omega
    have hEqX : ∀ y ∈ xs, x = y := by
      clear ih htl h0 a b ha hb
      induction xs with
      | nil => intro y hy; cases hy
      | cons z zs ihz =>
        intro y hy
        have hz0 : (x - z) * (x - z) = 0 := by
          have hsq := int_sq_nonneg (x - z)
          have hzs := sumSqDiffFrom_nonneg x zs
          simp only [sumSqDiffFrom] at hx
          omega
        have hzs0 : sumSqDiffFrom x zs = 0 := by
          have hsq := int_sq_nonneg (x - z)
          have hzs := sumSqDiffFrom_nonneg x zs
          simp only [sumSqDiffFrom] at hx
          omega
        rcases List.mem_cons.mp hy with rfl | hyzs
        · have hxz := (int_sq_eq_zero_iff (x - y)).mp hz0
          omega
        · exact ihz hzs0 y hyzs
    rcases List.mem_cons.mp ha with rfl | haxs <;>
      rcases List.mem_cons.mp hb with rfl | hbxs
    · rfl
    · exact hEqX b hbxs
    · exact (hEqX a haxs).symm
    · exact ih htl a b haxs hbxs

theorem uniform_ramp_saturates_bound (M d : Int) :
    M * (M * (d * d)) = (M * d) * (M * d) := by
  grind

/-- Exact telescoping of any smooth filter profile `w0 :: ws` ending at `wM`:
    its discrete differences satisfy `sumInt (diffs (w0 :: ws)) = w0 - lastOr w0 ws`
    and `diffs (w0 :: ws).length = ws.length`. -/
theorem diffs_telescoping (w0 : Int) (ws : List Int) :
    (diffs (w0 :: ws)).length = ws.length ∧
    sumInt (diffs (w0 :: ws)) = w0 - lastOr w0 ws := by
  induction ws generalizing w0 with
  | nil =>
    simp [diffs, sumInt, lastOr]
  | cons w1 wt ih =>
    have hrec := ih w1
    refine ⟨?_, ?_⟩
    · simp [diffs, hrec.1]
    · simp only [diffs, sumInt]
      rw [lastOr_cons, hrec.2]
      grind

/-- Smooth-ramp impossibility theorem: any spectral filter `w0 :: ws` tapering from `w0`
    to `wM` over `M = ws.length` boost-coupled shells satisfies
      `M * sumSqInt (diffs (w0 :: ws)) >= (w0 - wM)^2`,
    which is strictly positive whenever `w0 ≠ wM` (`M ≥ 1`). -/
theorem smooth_ceiling_telescoping_lower_bound (w0 : Int) (ws : List Int) :
    let ds := diffs (w0 :: ws)
    let wM := lastOr w0 ws
    (w0 - wM) * (w0 - wM) ≤ (ws.length : Int) * sumSqInt ds ∧
    (w0 ≠ wM → 0 < sumSqInt ds) := by
  intro ds wM
  have htel := diffs_telescoping w0 ws
  have hcs := discrete_cauchy_schwarz_ramp_bound ds
  have hbd : (w0 - wM) * (w0 - wM) ≤ (ws.length : Int) * sumSqInt ds := by
    change sumInt ds * sumInt ds ≤ (ds.length : Int) * sumSqInt ds at hcs
    rw [htel.1, htel.2] at hcs
    exact hcs
  refine ⟨hbd, ?_⟩
  intro hne
  have hposSq : 0 < (w0 - wM) * (w0 - wM) := by
    have hnz : w0 - wM ≠ 0 := by omega
    have hnn := int_sq_nonneg (w0 - wM)
    rcases Int.lt_trichotomy 0 ((w0 - wM) * (w0 - wM)) with hp | hz | hn
    · exact hp
    · exact absurd ((int_sq_eq_zero_iff (w0 - wM)).mp hz.symm) hnz
    · omega
  have hmul : 0 < (ws.length : Int) * sumSqInt ds := Int.lt_of_lt_of_le hposSq hbd
  rcases Int.lt_trichotomy 0 (sumSqInt ds) with hgt | hz | hlt
  · exact hgt
  · rw [← hz, Int.mul_zero] at hmul; omega
  · have hwnn : (0 : Int) ≤ (ws.length : Int) := Int.natCast_nonneg _
    have hnp : (ws.length : Int) * sumSqInt ds ≤ 0 := by
      have : 0 ≤ (ws.length : Int) * (-sumSqInt ds) := Int.mul_nonneg hwnn (by omega)
      rw [Int.mul_neg] at this
      omega
    omega

/-- Quartic step lower bound `M^3 * sumPow4Int ds >= (sumInt ds)^4` bounding
    quartic commutator energy across `M` boost-coupled shells. -/
theorem quartic_ramp_lower_bound (ds : List Int) :
    let s := sumInt ds
    s * s * s * s ≤ (ds.length : Int) * (ds.length : Int) * (ds.length : Int) * sumPow4Int ds := by
  have h1 : sumInt ds * sumInt ds ≤ (ds.length : Int) * sumSqInt ds :=
    discrete_cauchy_schwarz_ramp_bound ds
  have hsqMap : ∀ xs : List Int, sumInt (xs.map (fun x => x * x)) = sumSqInt xs := by
    intro xs; induction xs with
    | nil => rfl
    | cons a t ih => simp [sumInt, sumSqInt, ih]
  have hpow4Map : ∀ xs : List Int, sumSqInt (xs.map (fun x => x * x)) = sumPow4Int xs := by
    intro xs; induction xs with
    | nil => rfl
    | cons a t ih =>
      simp only [List.map_cons, sumSqInt, sumPow4Int, ih]
      grind
  have hlenMap : (ds.map (fun x => x * x)).length = ds.length := List.length_map _
  have h2 := discrete_cauchy_schwarz_ramp_bound (ds.map (fun x => x * x))
  rw [hsqMap, hpow4Map, hlenMap] at h2
  have hnnS : 0 ≤ sumInt ds * sumInt ds := int_sq_nonneg (sumInt ds)
  have hlenNN : (0 : Int) ≤ (ds.length : Int) := Int.natCast_nonneg _
  have hstep1 :
      (sumInt ds * sumInt ds) * (sumInt ds * sumInt ds) ≤
      ((ds.length : Int) * sumSqInt ds) * ((ds.length : Int) * sumSqInt ds) := by
    have hlenSqNN : 0 ≤ (ds.length : Int) * sumSqInt ds := Int.le_trans hnnS h1
    have ha := Int.mul_le_mul_of_nonneg_left h1 hlenSqNN
    have hb := Int.mul_le_mul_of_nonneg_right h1 hnnS
    exact Int.le_trans hb ha
  have hstep2 :
      ((ds.length : Int) * sumSqInt ds) * ((ds.length : Int) * sumSqInt ds) ≤
      (ds.length : Int) * ((ds.length : Int) * ((ds.length : Int) * sumPow4Int ds)) := by
    have hl2nn : 0 ≤ (ds.length : Int) * (ds.length : Int) := Int.mul_nonneg hlenNN hlenNN
    have hmul := Int.mul_le_mul_of_nonneg_left h2 hl2nn
    have heq :
        ((ds.length : Int) * sumSqInt ds) * ((ds.length : Int) * sumSqInt ds) =
        ((ds.length : Int) * (ds.length : Int)) * (sumSqInt ds * sumSqInt ds) := by grind
    rw [heq]
    have hrhs :
        ((ds.length : Int) * (ds.length : Int)) * ((ds.length : Int) * sumPow4Int ds) =
        (ds.length : Int) * ((ds.length : Int) * ((ds.length : Int) * sumPow4Int ds)) := by grind
    rw [← hrhs]
    exact hmul
  have h3 := Int.le_trans hstep1 hstep2
  grind

/-- Sharp step (`M = 1`) vs uniform smooth ramp (`M ≥ 2`): clearing denominators by
    `M^2`, both total squared step cost (`M * D^2 < M^2 * D^2`) and peak single-shell
    squared step (`D^2 < M^2 * D^2`) drop strictly as soon as `M ≥ 2` and `D ≠ 0`. -/
theorem sharp_vs_smooth_step_improvement (M D : Int) (hM : 2 ≤ M) (hD : D ≠ 0) :
    (D * D < M * (M * (D * D))) ∧ (M * (D * D) < (M * M) * (D * D)) := by
  have hD2 : 0 < D * D := by
    have hnn := int_sq_nonneg D
    rcases Int.lt_trichotomy 0 (D * D) with hp | hz | hn
    · exact hp
    · exact absurd ((int_sq_eq_zero_iff D).mp hz.symm) hD
    · omega
  have hpos : 0 < M := by omega
  have hm1 : 1 < M := by omega
  have hMlt : M < M * M := by
    have h := Int.mul_lt_mul_of_pos_left hm1 hpos
    rw [Int.mul_one] at h
    exact h
  have h1lt : 1 < M * M := by omega
  constructor
  · have := Int.mul_lt_mul_of_pos_right h1lt hD2
    grind
  · exact Int.mul_lt_mul_of_pos_right hMlt hD2

#print axioms surviving_weighted_defect_lower_bound
#print axioms conditional_renorm_unmasking
#print axioms smooth_filter_commutator_factorization
#print axioms smooth_defect_eq_proj_defect
#print axioms smooth_defect_zero_of_comm
#print axioms discrete_cauchy_schwarz_ramp_bound
#print axioms cauchy_schwarz_saturation_iff_uniform
#print axioms smooth_ceiling_telescoping_lower_bound
#print axioms quartic_ramp_lower_bound
#print axioms sharp_vs_smooth_step_improvement

end Wave7SmoothCeiling
