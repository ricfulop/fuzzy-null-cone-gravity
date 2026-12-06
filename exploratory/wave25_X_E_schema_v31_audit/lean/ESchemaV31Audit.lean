/-!
Pure-Init Lean 4.36.0 Formal Specification & Audit Soundness Proofs
for Wave 25 X-E-Schema-v31 (`c5d2a44`, Link 4 Day-0 Survival Filter).

Zero Mathlib dependencies; zero `sorry`; zero `native_decide`;
axioms bounded to `{propext, Classical.choice, Quot.sound}`.
-/

namespace Wave25XESchemaV31

/-- Exact rational number represented as `num / den` with `den > 0`. -/
structure RatQ where
  num : Int
  den : Nat
  den_pos : 0 < den

def qLe (a b : RatQ) : Prop :=
  a.num * (b.den : Int) ≤ b.num * (a.den : Int)

def qLt (a b : RatQ) : Prop :=
  a.num * (b.den : Int) < b.num * (a.den : Int)

instance (a b : RatQ) : Decidable (qLe a b) :=
  inferInstanceAs (Decidable (a.num * (b.den : Int) ≤ b.num * (a.den : Int)))

instance (a b : RatQ) : Decidable (qLt a b) :=
  inferInstanceAs (Decidable (a.num * (b.den : Int) < b.num * (a.den : Int)))

def qLeB (a b : RatQ) : Bool :=
  decide (qLe a b)

def qLtB (a b : RatQ) : Bool :=
  decide (qLt a b)

theorem thm01_qLe_refl (a : RatQ) : qLe a a := by
  unfold qLe
  omega

theorem thm02_qLt_irrefl (a : RatQ) : ¬ qLt a a := by
  unfold qLt
  omega

theorem thm03_qLt_asymm (a b : RatQ) : qLt a b → ¬ qLt b a := by
  unfold qLt
  omega

/-- Helper: `qLe` transitivity via exact cross-multiplication (positive denominators). -/
theorem qLe_trans_aux (a b c : RatQ) (hab : qLe a b) (hbc : qLe b c) : qLe a c := by
  unfold qLe at *
  have hb : (0 : Int) < (b.den : Int) := by exact_mod_cast b.den_pos
  have ha : (0 : Int) < (a.den : Int) := by exact_mod_cast a.den_pos
  have hc : (0 : Int) < (c.den : Int) := by exact_mod_cast c.den_pos
  have h1 : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hab (Int.le_of_lt hc)
  have h2 : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hbc (Int.le_of_lt ha)
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : a.num * (b.den : Int) * (c.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.le_trans h1 (hmid ▸ h2)
  have h4 : a.num * (c.den : Int) * (b.den : Int) ≤ c.num * (a.den : Int) * (b.den : Int) := by
    have hl : a.num * (c.den : Int) * (b.den : Int) = a.num * (b.den : Int) * (c.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
    have hr : c.num * (a.den : Int) * (b.den : Int) = c.num * (b.den : Int) * (a.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (b.den : Int), ← Int.mul_assoc]
    rw [hl, hr]
    exact h3
  exact Int.le_of_mul_le_mul_right h4 hb

theorem qLe_qLt_trans_aux (a b c : RatQ) (hab : qLe a b) (hbc : qLt b c) : qLt a c := by
  unfold qLe qLt at *
  have hb : (0 : Int) < (b.den : Int) := by exact_mod_cast b.den_pos
  have ha : (0 : Int) < (a.den : Int) := by exact_mod_cast a.den_pos
  have hc : (0 : Int) < (c.den : Int) := by exact_mod_cast c.den_pos
  have h1 : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hab (Int.le_of_lt hc)
  have h2 : b.num * (c.den : Int) * (a.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_lt_mul_of_pos_right hbc ha
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : a.num * (b.den : Int) * (c.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.lt_of_le_of_lt h1 (hmid ▸ h2)
  have h4 : a.num * (c.den : Int) * (b.den : Int) < c.num * (a.den : Int) * (b.den : Int) := by
    have hl : a.num * (c.den : Int) * (b.den : Int) = a.num * (b.den : Int) * (c.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
    have hr : c.num * (a.den : Int) * (b.den : Int) = c.num * (b.den : Int) * (a.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (b.den : Int), ← Int.mul_assoc]
    rw [hl, hr]
    exact h3
  exact Int.lt_of_mul_lt_mul_right h4 (Int.le_of_lt hb)

theorem qLt_qLe_trans_aux (a b c : RatQ) (hab : qLt a b) (hbc : qLe b c) : qLt a c := by
  unfold qLe qLt at *
  have hb : (0 : Int) < (b.den : Int) := by exact_mod_cast b.den_pos
  have ha : (0 : Int) < (a.den : Int) := by exact_mod_cast a.den_pos
  have hc : (0 : Int) < (c.den : Int) := by exact_mod_cast c.den_pos
  have h1 : a.num * (b.den : Int) * (c.den : Int) < b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_lt_mul_of_pos_right hab hc
  have h2 : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hbc (Int.le_of_lt ha)
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : a.num * (b.den : Int) * (c.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.lt_of_lt_of_le h1 (hmid ▸ h2)
  have h4 : a.num * (c.den : Int) * (b.den : Int) < c.num * (a.den : Int) * (b.den : Int) := by
    have hl : a.num * (c.den : Int) * (b.den : Int) = a.num * (b.den : Int) * (c.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
    have hr : c.num * (a.den : Int) * (b.den : Int) = c.num * (b.den : Int) * (a.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (b.den : Int), ← Int.mul_assoc]
    rw [hl, hr]
    exact h3
  exact Int.lt_of_mul_lt_mul_right h4 (Int.le_of_lt hb)

/-! ### Lee 2020 Single-Yukawa Exclusion Box: R = [1, +inf) x (38.6, 100] -/

def leeAlphaMin : RatQ := ⟨1, 1, by omega⟩
def leeLambdaMin : RatQ := ⟨386, 10, by omega⟩
def leeLambdaMax : RatQ := ⟨100, 1, by omega⟩

structure Box2D where
  aLo : RatQ
  aHi : RatQ
  lLo : RatQ
  lHi : RatQ
  aValid : qLe aLo aHi
  lValid : qLe lLo lHi

inductive BoxRelation where
  | contained
  | disjoint
  | partialOverlap
  deriving DecidableEq, Repr

def boxContained (b : Box2D) : Prop :=
  qLe leeAlphaMin b.aLo ∧ qLt leeLambdaMin b.lLo ∧ qLe b.lHi leeLambdaMax

def boxDisjoint (b : Box2D) : Prop :=
  qLt b.aHi leeAlphaMin ∨ qLe b.lHi leeLambdaMin ∨ qLt leeLambdaMax b.lLo

def classifyBox (b : Box2D) : BoxRelation :=
  if qLtB b.aHi leeAlphaMin || qLeB b.lHi leeLambdaMin || qLtB leeLambdaMax b.lLo then
    .disjoint
  else if qLeB leeAlphaMin b.aLo && qLtB leeLambdaMin b.lLo && qLeB b.lHi leeLambdaMax then
    .contained
  else
    .partialOverlap

theorem thm04_box_contained_not_disjoint (b : Box2D) :
    boxContained b → ¬ boxDisjoint b := by
  intro ⟨ha, hlLo, hlHi⟩ hdis
  rcases hdis with h1 | h2 | h3
  · have hlt : qLt leeAlphaMin leeAlphaMin :=
      qLe_qLt_trans_aux leeAlphaMin b.aHi leeAlphaMin (qLe_trans_aux leeAlphaMin b.aLo b.aHi ha b.aValid) h1
    exact thm02_qLt_irrefl leeAlphaMin hlt
  · have hlt : qLt leeLambdaMin leeLambdaMin :=
      qLt_qLe_trans_aux leeLambdaMin b.lHi leeLambdaMin (qLt_qLe_trans_aux leeLambdaMin b.lLo b.lHi hlLo b.lValid) h2
    exact thm02_qLt_irrefl leeLambdaMin hlt
  · have hlt : qLt leeLambdaMax leeLambdaMax :=
      qLt_qLe_trans_aux leeLambdaMax b.lHi leeLambdaMax (qLt_qLe_trans_aux leeLambdaMax b.lLo b.lHi h3 b.lValid) hlHi
    exact thm02_qLt_irrefl leeLambdaMax hlt

theorem thm05_box_classify_disjoint_iff (b : Box2D) :
    classifyBox b = .disjoint ↔ boxDisjoint b := by
  unfold classifyBox boxDisjoint qLtB qLeB
  by_cases h1 : qLt b.aHi leeAlphaMin
  · simp [h1]
  · by_cases h2 : qLe b.lHi leeLambdaMin
    · simp [h1, h2]
    · by_cases h3 : qLt leeLambdaMax b.lLo
      · simp [h1, h2, h3]
      · by_cases hc : qLe leeAlphaMin b.aLo ∧ qLt leeLambdaMin b.lLo ∧ qLe b.lHi leeLambdaMax
        · simp [h1, h2, h3, hc.1, hc.2.1, hc.2.2]
        · simp [h1, h2, h3]
          by_cases ha : qLe leeAlphaMin b.aLo
          · by_cases hl1 : qLt leeLambdaMin b.lLo
            · have hl2 : ¬ qLe b.lHi leeLambdaMax := fun hh => hc ⟨ha, hl1, hh⟩
              simp [ha, hl1, hl2]
            · simp [ha, hl1]
          · simp [ha]

theorem thm06_box_classify_contained_iff (b : Box2D) :
    classifyBox b = .contained ↔ boxContained b := by
  constructor
  · intro h
    unfold classifyBox qLtB qLeB at h
    split at h
    · cases h
    · split at h
      · rename_i hc
        simp at hc
        exact ⟨hc.1.1, hc.1.2, hc.2⟩
      · cases h
  · intro hc
    have hnd : ¬ boxDisjoint b := thm04_box_contained_not_disjoint b hc
    unfold boxDisjoint at hnd
    have h1 : ¬ qLt b.aHi leeAlphaMin := fun x => hnd (Or.inl x)
    have h2 : ¬ qLe b.lHi leeLambdaMin := fun x => hnd (Or.inr (Or.inl x))
    have h3 : ¬ qLt leeLambdaMax b.lLo := fun x => hnd (Or.inr (Or.inr x))
    unfold classifyBox qLtB qLeB
    simp [h1, h2, h3, hc.1, hc.2.1, hc.2.2]

theorem thm07_box_trichotomy_complete (b : Box2D) :
    classifyBox b = .partialOverlap ↔ (¬ boxDisjoint b ∧ ¬ boxContained b) := by
  constructor
  · intro hp
    constructor
    · intro hd
      have h := (thm05_box_classify_disjoint_iff b).mpr hd
      rw [hp] at h; cases h
    · intro hc
      have h := (thm06_box_classify_contained_iff b).mpr hc
      rw [hp] at h; cases h
  · intro ⟨hnd, hnc⟩
    cases h : classifyBox b with
    | disjoint => exact False.elim (hnd ((thm05_box_classify_disjoint_iff b).mp h))
    | contained => exact False.elim (hnc ((thm06_box_classify_contained_iff b).mp h))
    | partialOverlap => rfl

/-- Exact boundary point (1, 38.6) is disjoint because lambda > 38.6 is strict. -/
theorem thm08_open_lower_boundary_disjoint :
    classifyBox ⟨leeAlphaMin, leeAlphaMin, leeLambdaMin, leeLambdaMin,
      thm01_qLe_refl _, thm01_qLe_refl _⟩ = .disjoint := by
  rw [thm05_box_classify_disjoint_iff]
  exact Or.inr (Or.inl (thm01_qLe_refl leeLambdaMin))

/-- Exact boundary point (1, 100) is contained because alpha >= 1 and lambda <= 100 are inclusive. -/
theorem thm09_closed_upper_boundary_contained :
    classifyBox ⟨leeAlphaMin, leeAlphaMin, leeLambdaMax, leeLambdaMax,
      thm01_qLe_refl _, thm01_qLe_refl _⟩ = .contained := by
  rw [thm06_box_classify_contained_iff]
  refine ⟨thm01_qLe_refl _, ?_, thm01_qLe_refl _⟩
  unfold qLt leeLambdaMin leeLambdaMax
  dsimp only
  omega

/-- Universal exactness: for ANY denominator d > 0 (e.g. d = 10^40 beyond Decimal28),
    alpha = (d - 1)/d < 1 gives disjoint at lambda = 50. -/
theorem thm10_sub_unit_alpha_always_disjoint (d : Nat) (hd : 0 < d) :
    let a : RatQ := ⟨(d : Int) - 1, d, hd⟩
    let l : RatQ := ⟨50, 1, by omega⟩
    classifyBox ⟨a, a, l, l, thm01_qLe_refl _, thm01_qLe_refl _⟩ = .disjoint := by
  intro a l
  rw [thm05_box_classify_disjoint_iff]
  apply Or.inl
  unfold qLt a leeAlphaMin
  dsimp only
  omega

/-- Universal exactness: for ANY d > 0 (e.g. d = 10^40), lambda = [38.6 + 1/(10d), 50]
    with alpha = 1 is strictly contained (excluded). -/
theorem thm11_just_above_38p6_contained (d : Nat) (hd : 0 < d) :
    let lLo : RatQ := ⟨386 * (d : Int) + 1, 10 * d, by omega⟩
    let lHi : RatQ := ⟨50, 1, by omega⟩
    have hval : qLe lLo lHi := by unfold qLe lLo lHi; dsimp only; omega
    classifyBox ⟨leeAlphaMin, leeAlphaMin, lLo, lHi, thm01_qLe_refl _, hval⟩ = .contained := by
  intro lLo lHi hval
  rw [thm06_box_classify_contained_iff]
  refine ⟨thm01_qLe_refl _, ?_, ?_⟩
  · unfold qLt leeLambdaMin lLo; dsimp only; omega
  · unfold qLe lHi leeLambdaMax; dsimp only; omega

/-- Universal exactness: for ANY d > 0 (e.g. d = 10^40), lambda = 100 + 1/d > 100 is disjoint. -/
theorem thm12_just_above_100_disjoint (d : Nat) (hd : 0 < d) :
    let l : RatQ := ⟨100 * (d : Int) + 1, d, hd⟩
    classifyBox ⟨leeAlphaMin, leeAlphaMin, l, l, thm01_qLe_refl _, thm01_qLe_refl _⟩ = .disjoint := by
  intro l
  rw [thm05_box_classify_disjoint_iff]
  apply Or.inr; apply Or.inr
  unfold qLt leeLambdaMax l
  dsimp only
  omega

/-- Straddling boxes on either axis evaluate to partialOverlap (unresolved). -/
theorem thm13_straddle_partial_overlap :
    let b1 : Box2D := ⟨⟨99, 100, by omega⟩, leeAlphaMin, ⟨50, 1, by omega⟩, ⟨50, 1, by omega⟩,
      by unfold qLe leeAlphaMin; dsimp only; omega, thm01_qLe_refl _⟩
    let b2 : Box2D := ⟨⟨5, 1, by omega⟩, ⟨5, 1, by omega⟩, leeLambdaMin, ⟨50, 1, by omega⟩,
      thm01_qLe_refl _, by unfold qLe leeLambdaMin; dsimp only; omega⟩
    classifyBox b1 = .partialOverlap ∧ classifyBox b2 = .partialOverlap := by
  decide

/-! ### Exact Decimal Equality Witnesses (S2-F1) -/

/-- Exact proton-decay gap witness: 5.89999999999999999999e33 < 5.9e33 by exact 10^13. -/
theorem thm14_proton_decay_exact_gap :
    let scale : Int := 10000000000000
    let lhs : RatQ := ⟨589999999999999999999 * scale, 1, by omega⟩
    let rhs : RatQ := ⟨590000000000000000000 * scale, 1, by omega⟩
    qLt lhs rhs ∧ rhs.num - lhs.num = scale := by
  intro scale lhs rhs
  constructor
  · unfold qLt lhs rhs scale; dsimp only; omega
  · unfold lhs rhs scale; dsimp only; omega

/-- Universal witness against binary64 overflow/underflow equality collapse (1*B < 2*B). -/
theorem thm15_scale_distinct_for_all_positive_B (B : Int) (hB : 0 < B) :
    let a : RatQ := ⟨B, 1, by omega⟩
    let b : RatQ := ⟨2 * B, 1, by omega⟩
    qLt a b ∧ a.num ≠ b.num := by
  intro a b
  unfold qLt a b
  dsimp only
  omega

/-! ### D2-01 Strict-Bound Interval Contact -> Unresolved -/

inductive CompOutcome where
  | satisfied
  | violated
  | unresolved
  deriving DecidableEq, Repr

def evalIntervalLt (lo hi rhs : RatQ) : CompOutcome :=
  if qLtB hi rhs then .satisfied
  else if qLtB rhs lo then .violated
  else .unresolved

def evalIntervalGt (lo hi rhs : RatQ) : CompOutcome :=
  if qLtB rhs lo then .satisfied
  else if qLtB hi rhs then .violated
  else .unresolved

theorem thm16_strict_lt_contact_unresolved (lo hi rhs : RatQ)
    (h1 : qLe lo rhs) (h2 : qLe rhs hi) :
    evalIntervalLt lo hi rhs = .unresolved := by
  unfold evalIntervalLt qLtB
  have hn1 : ¬ qLt hi rhs := by unfold qLe qLt at *; omega
  have hn2 : ¬ qLt rhs lo := by unfold qLe qLt at *; omega
  simp [hn1, hn2]

theorem thm17_strict_gt_contact_unresolved (lo hi rhs : RatQ)
    (h1 : qLe lo rhs) (h2 : qLe rhs hi) :
    evalIntervalGt lo hi rhs = .unresolved := by
  unfold evalIntervalGt qLtB
  have hn1 : ¬ qLt rhs lo := by unfold qLe qLt at *; omega
  have hn2 : ¬ qLt hi rhs := by unfold qLe qLt at *; omega
  simp [hn1, hn2]

/-! ### 6-Corridor Fail-Closed Day-0 Survival Lattice & S4-F1 OOS Escape Hatch -/

inductive Applicability where
  | inScope
  | outOfScope
  | unknown
  deriving DecidableEq, Repr

inductive CorridorStatus where
  | compatible
  | incompatible
  | unresolved
  | notApplicable
  deriving DecidableEq, Repr

inductive CheckPurpose where
  | currentExclusion
  | futureSensitivity
  deriving DecidableEq, Repr

inductive CheckStatus where
  | compatible
  | incompatible
  | unresolved
  | notApplicable
  | openBoundedWindow
  | projectedPriority
  | beyondProjected
  deriving DecidableEq, Repr

structure CheckRec where
  purpose : CheckPurpose
  status : CheckStatus

structure CorridorRec where
  app : Applicability
  status : CorridorStatus
  evidenceCount : Nat
  checks : List CheckRec

inductive AggregateStatus where
  | excluded
  | survivesDay0
  | unresolved
  deriving DecidableEq, Repr

def isCorridorFailed (c : CorridorRec) : Bool :=
  c.app == .inScope && c.status == .incompatible

def isCorridorOkUnguarded (c : CorridorRec) : Bool :=
  (c.app == .inScope && c.status == .compatible) ||
  (c.app == .outOfScope && c.status == .notApplicable)

def isCorridorOkHardened (c : CorridorRec) : Bool :=
  (c.app == .inScope && c.status == .compatible && decide (0 < c.evidenceCount)) ||
  (c.app == .outOfScope && c.status == .notApplicable && decide (0 < c.evidenceCount))

def evalAggregate (cs : List CorridorRec) : AggregateStatus :=
  if cs.any isCorridorFailed then
    .excluded
  else if cs.all isCorridorOkUnguarded && cs.any (fun c => c.app == .inScope) then
    .survivesDay0
  else
    .unresolved

def evalAggregateHardened (cs : List CorridorRec) : AggregateStatus :=
  if cs.any isCorridorFailed then
    .excluded
  else if cs.all isCorridorOkHardened && cs.any (fun c => c.app == .inScope) then
    .survivesDay0
  else
    .unresolved

theorem thm18_aggregate_survives_soundness (cs : List CorridorRec) :
    evalAggregate cs = .survivesDay0 →
    (∀ c ∈ cs, c.app = .inScope → c.status = .compatible) ∧
    (∃ c ∈ cs, c.app = .inScope) := by
  intro h
  unfold evalAggregate at h
  split at h
  · cases h
  · split at h
    · rename_i hok
      simp [Bool.and_eq_true, List.all_eq_true, List.any_eq_true] at hok
      constructor
      · intro c hc happ
        have h1 := hok.1 c hc
        unfold isCorridorOkUnguarded at h1
        simp [happ] at h1
        exact h1
      · rcases hok.2 with ⟨c, hc, happ⟩
        exact ⟨c, hc, happ⟩
    · cases h

theorem thm19_incompatible_forces_excluded (cs : List CorridorRec) (c : CorridorRec)
    (hmem : c ∈ cs) (happ : c.app = .inScope) (hinc : c.status = .incompatible) :
    evalAggregate cs = .excluded := by
  unfold evalAggregate
  have hany : cs.any isCorridorFailed = true := by
    rw [List.any_eq_true]
    refine ⟨c, hmem, ?_⟩
    unfold isCorridorFailed
    simp [happ, hinc]
  simp [hany]

/-- Corridor current-exclusion status depends solely on currentExclusion checks;
    futureSensitivity checks are invariant. -/
def currentGateChecks (checks : List CheckRec) : List CheckRec :=
  checks.filter (fun ch => ch.purpose == .currentExclusion)

theorem thm20_future_sensitivity_invariance (checks : List CheckRec) (st : CheckStatus) :
    currentGateChecks (checks ++ [⟨.futureSensitivity, st⟩]) = currentGateChecks checks := by
  unfold currentGateChecks
  rw [List.filter_append]
  simp

def deriveCorridorStatus (checks : List CheckRec) : CorridorStatus :=
  let gates := currentGateChecks checks
  if gates.any (fun ch => ch.status == .incompatible) then
    .incompatible
  else if gates.any (fun ch => ch.status == .compatible) &&
          gates.all (fun ch => ch.status == .compatible || ch.status == .notApplicable) then
    .compatible
  else
    .unresolved

/-- A single openBoundedWindow (disjoint short-range) check never promotes a corridor to compatible. -/
theorem thm21_bounded_window_open_never_compatible :
    deriveCorridorStatus [⟨.currentExclusion, .openBoundedWindow⟩] = .unresolved := by
  decide

/-- S4-F1 formal witness: 5 zero-evidence out_of_scope corridors + 1 compatible corridor
    reaches survivesDay0 under unguarded aggregate, but is blocked to unresolved when
    out_of_scope requires evidenceCount > 0. -/
theorem thm22_oos_escape_hatch_and_hardened_fix :
    let oosZero : CorridorRec := ⟨.outOfScope, .notApplicable, 0, [⟨.currentExclusion, .notApplicable⟩]⟩
    let oosEv : CorridorRec := ⟨.outOfScope, .notApplicable, 1, [⟨.currentExclusion, .notApplicable⟩]⟩
    let okOne : CorridorRec := ⟨.inScope, .compatible, 1, [⟨.currentExclusion, .compatible⟩]⟩
    let unguardedFixture := [oosZero, oosZero, oosZero, oosZero, okOne, oosZero]
    let hardenedFixture := [oosEv, oosEv, oosEv, oosEv, okOne, oosEv]
    evalAggregate unguardedFixture = .survivesDay0 ∧
    evalAggregateHardened unguardedFixture = .unresolved ∧
    evalAggregateHardened hardenedFixture = .survivesDay0 := by
  decide

#print axioms thm01_qLe_refl
#print axioms thm02_qLt_irrefl
#print axioms thm03_qLt_asymm
#print axioms thm04_box_contained_not_disjoint
#print axioms thm05_box_classify_disjoint_iff
#print axioms thm06_box_classify_contained_iff
#print axioms thm07_box_trichotomy_complete
#print axioms thm08_open_lower_boundary_disjoint
#print axioms thm09_closed_upper_boundary_contained
#print axioms thm10_sub_unit_alpha_always_disjoint
#print axioms thm11_just_above_38p6_contained
#print axioms thm12_just_above_100_disjoint
#print axioms thm13_straddle_partial_overlap
#print axioms thm14_proton_decay_exact_gap
#print axioms thm15_scale_distinct_for_all_positive_B
#print axioms thm16_strict_lt_contact_unresolved
#print axioms thm17_strict_gt_contact_unresolved
#print axioms thm18_aggregate_survives_soundness
#print axioms thm19_incompatible_forces_excluded
#print axioms thm20_future_sensitivity_invariance
#print axioms thm21_bounded_window_open_never_compatible
#print axioms thm22_oos_escape_hatch_and_hardened_fix

end Wave25XESchemaV31
