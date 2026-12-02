/-
  Wave 9 Route 3: Causal-Diamond <-> 4D Bootstrap Bridge & Finite-Rank 4-Pt Loop Theorems
  Pure Lean 4.36.0 Init (zero Mathlib, zero sorry, zero custom axioms).
-/

namespace Wave9DiamondBootstrap

-- ============================================================================
-- Helper arithmetic & finite-sum algebra (pure Init)
-- ============================================================================

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -a := by omega
    have hnn := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hnn
    exact hnn

private theorem int_pow4_pos {m : Int} (hm : 0 < m) : 0 < m * m * m * m := by
  have h2 : 0 < m * m := Int.mul_pos hm hm
  have h3 : 0 < m * m * m := Int.mul_pos h2 hm
  exact Int.mul_pos h3 hm

private theorem int_pow4_mono {m1 m2 : Int} (h1 : 0 < m1) (hle : m1 ≤ m2) :
    m1 * m1 * m1 * m1 ≤ m2 * m2 * m2 * m2 := by
  have h2 : 0 < m2 := by omega
  have h1_nn : 0 ≤ m1 := by omega
  have h2_nn : 0 ≤ m2 := by omega
  have sq_pos : 0 ≤ m1 * m1 := Int.mul_nonneg h1_nn h1_nn
  have p3_pos : 0 ≤ m1 * m1 * m1 := Int.mul_nonneg sq_pos h1_nn
  have sq_le : m1 * m1 ≤ m2 * m2 := by
    have a1 : m1 * m1 ≤ m1 * m2 := Int.mul_le_mul_of_nonneg_left hle h1_nn
    have a2 : m1 * m2 ≤ m2 * m2 := Int.mul_le_mul_of_nonneg_right hle h2_nn
    omega
  have p3_le : m1 * m1 * m1 ≤ m2 * m2 * m2 := by
    have b1 : m1 * m1 * m1 ≤ m1 * m1 * m2 := Int.mul_le_mul_of_nonneg_left hle sq_pos
    have b2 : m1 * m1 * m2 ≤ m2 * m2 * m2 := Int.mul_le_mul_of_nonneg_right sq_le h2_nn
    omega
  have c1 : m1 * m1 * m1 * m1 ≤ m1 * m1 * m1 * m2 :=
    Int.mul_le_mul_of_nonneg_left hle p3_pos
  have c2 : m1 * m1 * m1 * m2 ≤ m2 * m2 * m2 * m2 :=
    Int.mul_le_mul_of_nonneg_right p3_le h2_nn
  omega

def sumN : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumN n f + f n

theorem sumN_nonneg (n : Nat) (f : Nat → Int) (hf : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumN n f := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ k ih =>
      simp only [sumN]
      have hk : 0 ≤ sumN k f := ih (fun i hi => hf i (Nat.lt_succ_of_lt hi))
      have hlast : 0 ≤ f k := hf k (Nat.lt_succ_self k)
      omega

theorem sumN_zero (n : Nat) : sumN n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih =>
      show sumN k (fun _ => 0) + 0 = 0
      rw [ih]
      rfl

theorem sumN_add (n : Nat) (f g : Nat → Int) :
    sumN n (fun i => f i + g i) = sumN n f + sumN n g := by
  induction n with
  | zero => simp [sumN]
  | succ k ih =>
      simp only [sumN, ih]
      omega

theorem sumN_mul_left (n : Nat) (c : Int) (f : Nat → Int) :
    c * sumN n f = sumN n (fun i => c * f i) := by
  induction n with
  | zero => simp [sumN]
  | succ k ih =>
      simp only [sumN, Int.mul_add, ih]

theorem sumN_mul_right (n : Nat) (f : Nat → Int) (c : Int) :
    sumN n f * c = sumN n (fun i => f i * c) := by
  induction n with
  | zero => simp [sumN]
  | succ k ih =>
      simp only [sumN, Int.add_mul, ih]

theorem sumN_congr (n : Nat) (f g : Nat → Int) (h : ∀ i, i < n → f i = g i) :
    sumN n f = sumN n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
      simp only [sumN]
      have h1 := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
      have h2 := h k (Nat.lt_succ_self k)
      rw [h1, h2]

theorem sumN_comm (m n : Nat) (f : Nat → Nat → Int) :
    sumN m (fun i => sumN n (fun j => f i j)) =
      sumN n (fun j => sumN m (fun i => f i j)) := by
  induction m with
  | zero =>
      show (0 : Int) = sumN n (fun _ => 0)
      exact (sumN_zero n).symm
  | succ k ih =>
      simp only [sumN, ih]
      rw [← sumN_add]

-- ============================================================================
-- Theorem 1: Distinct-Regulator Non-Equivalence & Structural Separation
-- ============================================================================

inductive RegulatorKind where
  | paperI_fuzzy_SFG : RegulatorKind
  | paperII_covariant_6ghost_PV : RegulatorKind
  | paperII_brown_york_uq_smooth : RegulatorKind
  deriving DecidableEq, Repr

structure RegulatorSignature where
  kind : RegulatorKind
  hasIndefiniteMetricPVGhosts : Bool
  hasDiscreteMatrixRankSpinCap : Bool
  hasSmoothBoundaryRamp : Bool
  deriving DecidableEq, Repr

def canonicalSignature : RegulatorKind → RegulatorSignature
  | .paperI_fuzzy_SFG =>
      { kind := .paperI_fuzzy_SFG
        hasIndefiniteMetricPVGhosts := false
        hasDiscreteMatrixRankSpinCap := true
        hasSmoothBoundaryRamp := false }
  | .paperII_covariant_6ghost_PV =>
      { kind := .paperII_covariant_6ghost_PV
        hasIndefiniteMetricPVGhosts := true
        hasDiscreteMatrixRankSpinCap := false
        hasSmoothBoundaryRamp := false }
  | .paperII_brown_york_uq_smooth =>
      { kind := .paperII_brown_york_uq_smooth
        hasIndefiniteMetricPVGhosts := false
        hasDiscreteMatrixRankSpinCap := false
        hasSmoothBoundaryRamp := true }

/-- All three regulators across Papers I and II are mathematically distinct and
    cannot share a common boolean invariant signature. -/
theorem distinct_regulator_non_equivalence :
    (RegulatorKind.paperI_fuzzy_SFG ≠ RegulatorKind.paperII_covariant_6ghost_PV) ∧
    (RegulatorKind.paperI_fuzzy_SFG ≠ RegulatorKind.paperII_brown_york_uq_smooth) ∧
    (RegulatorKind.paperII_covariant_6ghost_PV ≠ RegulatorKind.paperII_brown_york_uq_smooth) ∧
    (∀ r1 r2 : RegulatorKind,
      canonicalSignature r1 = canonicalSignature r2 → r1 = r2) ∧
    (∀ r1 r2 : RegulatorKind, r1 ≠ r2 →
      (canonicalSignature r1).hasIndefiniteMetricPVGhosts ≠
        (canonicalSignature r2).hasIndefiniteMetricPVGhosts ∨
      (canonicalSignature r1).hasDiscreteMatrixRankSpinCap ≠
        (canonicalSignature r2).hasDiscreteMatrixRankSpinCap ∨
      (canonicalSignature r1).hasSmoothBoundaryRamp ≠
        (canonicalSignature r2).hasSmoothBoundaryRamp) := by
  refine ⟨by decide, by decide, by decide, ?_, ?_⟩
  · intro r1 r2 h
    cases r1 <;> cases r2 <;> first | rfl | cases h
  · intro r1 r2 hne
    cases r1 <;> cases r2 <;> simp_all [canonicalSignature]

-- ============================================================================
-- Theorem 2: g_0 M^4 = c_4 Dimensional Island-Bound Inequality & PV Sign Obstruction
-- ============================================================================

/-- Dimensional EFT matching identity `g0 * M^4 = c4` converts an upper island
    bound `g0 ≤ g0Max` into the mass-scale lower bound `c4 ≤ g0Max * M^4`,
    and shows negative `c4 < 0` forces `g0 < 0`. -/
theorem dimensional_island_bound_inequality
    (g0 M c4 g0Max : Int) (hM : 0 < M) (hRel : g0 * (M * M * M * M) = c4) :
    (g0 ≤ g0Max ↔ c4 ≤ g0Max * (M * M * M * M)) ∧
    (c4 < 0 → g0 < 0) := by
  have hM4 : 0 < M * M * M * M := int_pow4_pos hM
  have hM4_nn : 0 ≤ M * M * M * M := by omega
  constructor
  · constructor
    · intro hg
      rw [← hRel]
      exact Int.mul_le_mul_of_nonneg_right hg hM4_nn
    · intro hc
      rw [← hRel] at hc
      exact Int.le_of_mul_le_mul_right hc hM4
  · intro hneg
    rw [← hRel] at hneg
    by_cases hge : 0 ≤ g0
    · have hprod : 0 ≤ g0 * (M * M * M * M) := Int.mul_nonneg hge hM4_nn
      omega
    · omega

theorem dimensional_scaling_antitone
    (g1 g2 M1 M2 c4 : Int)
    (hM1 : 0 < M1) (hle : M1 ≤ M2) (hc4 : 0 ≤ c4)
    (h1 : g1 * (M1 * M1 * M1 * M1) = c4)
    (h2 : g2 * (M2 * M2 * M2 * M2) = c4) :
    g2 ≤ g1 := by
  have hM1_4 : 0 < M1 * M1 * M1 * M1 := int_pow4_pos hM1
  have hM2 : 0 < M2 := by omega
  have hM2_4 : 0 < M2 * M2 * M2 * M2 := int_pow4_pos hM2
  have hg2_nonneg : 0 ≤ g2 := by
    by_cases hn : g2 < 0
    · have hneg : 0 < (-g2) * (M2 * M2 * M2 * M2) := Int.mul_pos (by omega) hM2_4
      have hneg_eq : (-g2) * (M2 * M2 * M2 * M2) = -(g2 * (M2 * M2 * M2 * M2)) :=
        Int.neg_mul g2 (M2 * M2 * M2 * M2)
      rw [h2] at hneg_eq
      omega
    · omega
  have hpow : M1 * M1 * M1 * M1 ≤ M2 * M2 * M2 * M2 := int_pow4_mono hM1 hle
  have hstep1 : g2 * (M1 * M1 * M1 * M1) ≤ g2 * (M2 * M2 * M2 * M2) :=
    Int.mul_le_mul_of_nonneg_left hpow hg2_nonneg
  have hstep2 : g2 * (M1 * M1 * M1 * M1) ≤ g1 * (M1 * M1 * M1 * M1) := by
    rw [h2, ← h1] at hstep1
    exact hstep1
  exact Int.le_of_mul_le_mul_right hstep2 hM1_4

-- ============================================================================
-- Theorem 3: Parity-Even a_3 = 0 and |f_0| <= g_0 Helicity Bound
-- ============================================================================

def absInt (x : Int) : Int := if 0 ≤ x then x else -x

theorem absInt_le_iff (f0 g0 : Int) :
    absInt f0 ≤ g0 ↔ (-g0 ≤ f0 ∧ f0 ≤ g0) := by
  unfold absInt
  split <;> omega

/-- Under parity-even EFT matching (`a3 = 0`) and helicity-cone bound
    `absInt f0 ≤ g0`, both `a3^2 = 0 ≤ a3SqMax` (for `0 ≤ a3SqMax`) and
    `f0^2 ≤ g0^2` with `0 ≤ g0 - f0` and `0 ≤ g0 + f0` hold unconditionally. -/
theorem parity_even_helicity_bound
    (a3 f0 g0 a3SqMax : Int)
    (ha3 : a3 = 0)
    (ha3max : 0 ≤ a3SqMax)
    (hhel : absInt f0 ≤ g0) :
    a3 * a3 ≤ a3SqMax ∧
    (-g0 ≤ f0 ∧ f0 ≤ g0) ∧
    0 ≤ g0 - f0 ∧ 0 ≤ g0 + f0 ∧
    f0 * f0 ≤ g0 * g0 := by
  have hfg : -g0 ≤ f0 ∧ f0 ≤ g0 := (absInt_le_iff f0 g0).mp hhel
  have hsq : f0 * f0 ≤ g0 * g0 := by
    have hp : 0 ≤ (g0 - f0) * (g0 + f0) := Int.mul_nonneg (by omega) (by omega)
    have hid : (g0 - f0) * (g0 + f0) = g0 * g0 - f0 * f0 := by
      rw [Int.sub_mul, Int.mul_add, Int.mul_add]
      have hcomm : g0 * f0 = f0 * g0 := Int.mul_comm g0 f0
      omega
    omega
  refine ⟨?_, hfg, by omega, by omega, hsq⟩
  subst ha3
  simpa using ha3max

-- ============================================================================
-- Theorem 4: Finite-Rank Projected Gram PSD (P^T G P >= 0) & B^T B >= 0
-- ============================================================================

def dotN (n : Nat) (u v : Nat → Int) : Int :=
  sumN n (fun i => u i * v i)

def matVec (_m n : Nat) (A : Nat → Nat → Int) (x : Nat → Int) : Nat → Int :=
  fun i => sumN n (fun j => A i j * x j)

def matMul (_m n _p : Nat) (A B : Nat → Nat → Int) : Nat → Nat → Int :=
  fun i k => sumN n (fun j => A i j * B j k)

def matT (A : Nat → Nat → Int) : Nat → Nat → Int :=
  fun j i => A i j

def quadForm (n : Nat) (G : Nat → Nat → Int) (v : Nat → Int) : Int :=
  dotN n v (matVec n n G v)

theorem quadForm_gram_factor_psd
    (m n : Nat) (B : Nat → Nat → Int) (v : Nat → Int) :
    0 ≤ quadForm n (matMul n m n (matT B) B) v := by
  unfold quadForm dotN matVec matMul matT
  have h1 :
      sumN n (fun i => v i * sumN n (fun j => sumN m (fun a => B a i * B a j) * v j)) =
      sumN n (fun i => sumN n (fun j => sumN m (fun a => (B a i * v i) * (B a j * v j)))) := by
    apply sumN_congr
    intro i _
    rw [sumN_mul_left]
    apply sumN_congr
    intro j _
    rw [sumN_mul_right, sumN_mul_left]
    apply sumN_congr
    intro a _
    calc
      v i * (B a i * B a j * v j)
          = v i * (B a i * (B a j * v j)) := by rw [Int.mul_assoc]
      _   = B a i * (v i * (B a j * v j)) := by rw [Int.mul_left_comm]
      _   = (B a i * v i) * (B a j * v j) := by rw [Int.mul_assoc]
  rw [h1]
  have h2 :
      sumN n (fun i => sumN n (fun j => sumN m (fun a => (B a i * v i) * (B a j * v j)))) =
      sumN m (fun a => sumN n (fun i => sumN n (fun j => (B a i * v i) * (B a j * v j)))) := by
    have s1 :
        sumN n (fun i => sumN n (fun j => sumN m (fun a => (B a i * v i) * (B a j * v j)))) =
        sumN n (fun i => sumN m (fun a => sumN n (fun j => (B a i * v i) * (B a j * v j)))) := by
      apply sumN_congr
      intro i _
      exact sumN_comm n m (fun j a => (B a i * v i) * (B a j * v j))
    rw [s1]
    exact sumN_comm n m (fun i a => sumN n (fun j => (B a i * v i) * (B a j * v j)))
  rw [h2]
  apply sumN_nonneg
  intro a _
  have hsq :
      sumN n (fun i => sumN n (fun j => (B a i * v i) * (B a j * v j))) =
      sumN n (fun i => B a i * v i) * sumN n (fun j => B a j * v j) := by
    have hr :
        sumN n (fun i => sumN n (fun j => (B a i * v i) * (B a j * v j))) =
        sumN n (fun i => (B a i * v i) * sumN n (fun j => B a j * v j)) := by
      apply sumN_congr
      intro i _
      exact (sumN_mul_left n (B a i * v i) (fun j => B a j * v j)).symm
    rw [hr, ← sumN_mul_right]
  rw [hsq]
  exact int_sq_nonneg _

/-- Any finite-rank projection `P^T G P` of a PSD Gram matrix `G >= 0` preserves
    exact positive semidefiniteness for every projected coordinate vector `y`. -/
theorem projected_gram_psd
    (n k : Nat) (G P : Nat → Nat → Int)
    (hG : ∀ w : Nat → Int, 0 ≤ quadForm n G w) :
    ∀ y : Nat → Int, 0 ≤ quadForm k (matMul k n k (matT P) (matMul n n k G P)) y := by
  intro y
  have hid :
      quadForm k (matMul k n k (matT P) (matMul n n k G P)) y =
      quadForm n G (matVec n k P y) := by
    unfold quadForm dotN matVec matMul matT
    have lhs_rw :
        sumN k (fun a => y a * sumN k (fun b => sumN n (fun i => P i a * sumN n (fun j => G i j * P j b)) * y b)) =
        sumN k (fun a => sumN k (fun b => sumN n (fun i => sumN n (fun j => P i a * y a * (G i j * (P j b * y b)))))) := by
      apply sumN_congr
      intro a _
      rw [sumN_mul_left]
      apply sumN_congr
      intro b _
      rw [sumN_mul_right, sumN_mul_left]
      apply sumN_congr
      intro i _
      have pull_ya :
          y a * ((P i a * sumN n (fun j => G i j * P j b)) * y b) =
          sumN n (fun j => P i a * y a * (G i j * (P j b * y b))) := by
        rw [Int.mul_assoc (P i a), sumN_mul_right, sumN_mul_left, sumN_mul_left]
        apply sumN_congr
        intro j _
        rw [Int.mul_left_comm (y a) (P i a), ← Int.mul_assoc (P i a) (y a), Int.mul_assoc (G i j)]
      exact pull_ya
    have rhs_rw :
        sumN n (fun i => sumN k (fun a => P i a * y a) * sumN n (fun j => G i j * sumN k (fun b => P j b * y b))) =
        sumN n (fun i => sumN k (fun a => sumN n (fun j => sumN k (fun b => P i a * y a * (G i j * (P j b * y b)))))) := by
      apply sumN_congr
      intro i _
      rw [sumN_mul_right]
      apply sumN_congr
      intro a _
      rw [sumN_mul_left]
      apply sumN_congr
      intro j _
      rw [sumN_mul_left, sumN_mul_left]
    rw [lhs_rw, rhs_rw]
    have lhs_reord :
        sumN k (fun a => sumN k (fun b => sumN n (fun i => sumN n (fun j => P i a * y a * (G i j * (P j b * y b)))))) =
        sumN n (fun i => sumN k (fun a => sumN k (fun b => sumN n (fun j => P i a * y a * (G i j * (P j b * y b)))))) := by
      have step1 :
          sumN k (fun a => sumN k (fun b => sumN n (fun i => sumN n (fun j => P i a * y a * (G i j * (P j b * y b)))))) =
          sumN k (fun a => sumN n (fun i => sumN k (fun b => sumN n (fun j => P i a * y a * (G i j * (P j b * y b)))))) := by
        apply sumN_congr
        intro a _
        exact sumN_comm k n _
      rw [step1]
      exact sumN_comm k n _
    rw [lhs_reord]
    apply sumN_congr
    intro i _
    apply sumN_congr
    intro a _
    exact sumN_comm k n _
  rw [hid]
  exact hG (matVec n k P y)

-- ============================================================================
-- Theorem 5: Monotone Nested-Truncation Cauchy Bracket
-- ============================================================================

/-- Any nested finite-rank sequence enclosed by monotone lower/upper brackets
    `lo m ≤ lo (m+1) ≤ target ≤ hi (m+1) ≤ hi m` satisfies monotone width shrinkage,
    target-enclosure error `absInt (approx n - target) ≤ hi n - lo n`,
    and the Cauchy bracket bound `absInt (approx n - approx m) ≤ hi m - lo m` for `m ≤ n`. -/
theorem monotone_nested_truncation_bracket
    (lo hi approx : Nat → Int) (target : Int)
    (hLoMono : ∀ n, lo n ≤ lo (n + 1))
    (hHiMono : ∀ n, hi (n + 1) ≤ hi n)
    (hEnc : ∀ n, lo n ≤ target ∧ target ≤ hi n)
    (hApp : ∀ n, lo n ≤ approx n ∧ approx n ≤ hi n) :
    (∀ m n, m ≤ n → lo m ≤ lo n ∧ hi n ≤ hi m ∧ (hi n - lo n ≤ hi m - lo m)) ∧
    (∀ n, absInt (approx n - target) ≤ hi n - lo n) ∧
    (∀ m n, m ≤ n → absInt (approx n - approx m) ≤ hi m - lo m) := by
  have hMonoPair : ∀ m n, m ≤ n → lo m ≤ lo n ∧ hi n ≤ hi m := by
    intro m n hmn
    induction hmn with
    | refl => exact ⟨Int.le_refl _, Int.le_refl _⟩
    | @step k _ ih =>
        have h1 := hLoMono k
        have h2 := hHiMono k
        exact ⟨Int.le_trans ih.1 h1, Int.le_trans h2 ih.2⟩
  refine ⟨?_, ?_, ?_⟩
  · intro m n hmn
    have hm := hMonoPair m n hmn
    exact ⟨hm.1, hm.2, by omega⟩
  · intro n
    have he := hEnc n
    have ha := hApp n
    rw [absInt_le_iff]
    constructor <;> omega
  · intro m n hmn
    have hm := hMonoPair m n hmn
    have ha_m := hApp m
    have ha_n := hApp n
    have hlo_n : lo m ≤ approx n := by omega
    have hhi_n : approx n ≤ hi m := by omega
    rw [absInt_le_iff]
    constructor <;> omega

-- ============================================================================
-- Theorem 6: Causal-Diamond Island-Membership Criterion & Exclusion Verdict
-- ============================================================================

structure BootstrapIslandSpec where
  g0Max : Int
  f0Max : Int
  a3SqMax : Int
  mCeil : Int
  jMaxGreyFloor : Nat

def InBootstrapIsland (spec : BootstrapIslandSpec)
    (g0 f0 a3Sq mNew : Int) (jMaxGrey : Nat) : Prop :=
  (0 ≤ g0 ∧ g0 ≤ spec.g0Max) ∧
  (absInt f0 ≤ spec.f0Max) ∧
  (0 ≤ a3Sq ∧ a3Sq ≤ spec.a3SqMax) ∧
  (0 < mNew ∧ mNew ≤ spec.mCeil) ∧
  (spec.jMaxGreyFloor ≤ jMaxGrey)

/-- Positive island-membership criterion: a causal-diamond EFT candidate with
    `a3 = 0`, `|f0| ≤ f0Max`, `0 ≤ g0`, `g0 * M^4 = c4 ≤ g0Max * M^4`, sub-ceiling
    `0 < M ≤ mCeil`, and sufficient angular spin rank `jMaxGreyFloor ≤ jMaxGrey`
    lies inside the certified Attack 1 + Moonshot 1 bootstrap island. -/
theorem causal_diamond_island_membership
    (spec : BootstrapIslandSpec)
    (g0 f0 a3 c4 mNew : Int) (jMaxGrey : Nat)
    (hNonnegG0 : 0 ≤ g0)
    (hDim : g0 * (mNew * mNew * mNew * mNew) = c4)
    (hC4Bound : c4 ≤ spec.g0Max * (mNew * mNew * mNew * mNew))
    (hHel : absInt f0 ≤ spec.f0Max)
    (hA3 : a3 = 0)
    (hA3Max : 0 ≤ spec.a3SqMax)
    (hMPos : 0 < mNew) (hMCeil : mNew ≤ spec.mCeil)
    (hSpin : spec.jMaxGreyFloor ≤ jMaxGrey) :
    InBootstrapIsland spec g0 f0 (a3 * a3) mNew jMaxGrey := by
  have hg0_bound := (dimensional_island_bound_inequality g0 mNew c4 spec.g0Max hMPos hDim).1.mpr hC4Bound
  refine ⟨⟨hNonnegG0, hg0_bound⟩, hHel, ?_, ⟨hMPos, hMCeil⟩, hSpin⟩
  subst hA3
  exact ⟨Int.le_refl 0, hA3Max⟩

/-- Three-regulator exclusion dichotomy relative to Moonshot 1 (`jMaxGreyFloor = 13`):
    (1) indefinite-metric PV (`c4 < 0`) exits positivity `0 ≤ g0`;
    (2) Paper I spin-cap (`jMaxGrey ≤ 12`) fails the universal `J_max,grey ≥ 13` floor;
    (3) any macroscopic correspondence scale `mCorr > mCeil` cannot itself serve as `mNew`. -/
theorem three_regulator_exclusion_verdict
    (spec : BootstrapIslandSpec) (hFloor : spec.jMaxGreyFloor = 13) :
    (∀ g0 f0 a3Sq c4 mNew : Int, ∀ jMax : Nat,
      0 < mNew → g0 * (mNew * mNew * mNew * mNew) = c4 → c4 < 0 →
      ¬ InBootstrapIsland spec g0 f0 a3Sq mNew jMax) ∧
    (∀ g0 f0 a3Sq mNew : Int, ∀ jMax : Nat,
      jMax ≤ 12 → ¬ InBootstrapIsland spec g0 f0 a3Sq mNew jMax) ∧
    (∀ g0 f0 a3Sq mCorr : Int, ∀ jMax : Nat,
      spec.mCeil < mCorr → ¬ InBootstrapIsland spec g0 f0 a3Sq mCorr jMax) := by
  refine ⟨?_, ?_, ?_⟩
  · intro g0 f0 a3Sq c4 mNew jMax hMPos hDim hC4Neg hIn
    have hNeg := (dimensional_island_bound_inequality g0 mNew c4 spec.g0Max hMPos hDim).2 hC4Neg
    have hNonneg := hIn.1.1
    omega
  · intro g0 f0 a3Sq mNew jMax hJ hIn
    have hReq := hIn.2.2.2.2
    omega
  · intro g0 f0 a3Sq mCorr jMax hGt hIn
    have hLe := hIn.2.2.2.1.2
    omega

#print axioms distinct_regulator_non_equivalence
#print axioms dimensional_island_bound_inequality
#print axioms dimensional_scaling_antitone
#print axioms parity_even_helicity_bound
#print axioms quadForm_gram_factor_psd
#print axioms projected_gram_psd
#print axioms monotone_nested_truncation_bracket
#print axioms causal_diamond_island_membership
#print axioms three_regulator_exclusion_verdict

end Wave9DiamondBootstrap
