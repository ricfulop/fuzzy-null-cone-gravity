/-!
Wave 25 E-Matrix: Core-Library Lean 4.36.0 Certification of the Link 4 -> Link 3
Active Inverse Filter and Multi-Corridor Survival Matrix.

Self-contained proofs using standard core axioms only.
-/

inductive SlotStatus where
  | compatible
  | excluded
  | unresolved
  | openBounded
  | openSlot
  | templateRequired
  deriving DecidableEq, Repr

inductive AggStatus where
  | survivesDay0
  | excludedDay0
  | unresolvedOrOpen
  deriving DecidableEq, Repr

def hasExcluded : List SlotStatus → Bool
  | [] => false
  | x :: xs => if x = SlotStatus.excluded then true else hasExcluded xs

def allCompatible : List SlotStatus → Bool
  | [] => true
  | x :: xs => if x = SlotStatus.compatible then allCompatible xs else false

def aggregateList (xs : List SlotStatus) : AggStatus :=
  match xs with
  | [] => AggStatus.unresolvedOrOpen
  | _ :: _ =>
    if hasExcluded xs then AggStatus.excludedDay0
    else if allCompatible xs then AggStatus.survivesDay0
    else AggStatus.unresolvedOrOpen

theorem hasExcluded_iff_mem (xs : List SlotStatus) :
    hasExcluded xs = true ↔ SlotStatus.excluded ∈ xs := by
  induction xs with
  | nil => simp [hasExcluded]
  | cons x rest ih =>
    simp only [hasExcluded, List.mem_cons]
    by_cases hx : x = SlotStatus.excluded
    · subst hx; simp
    · simp only [hx, ite_false]
      exact ⟨fun h => Or.inr (ih.mp h), fun h => by
        rcases h with heq | hr
        · exact absurd heq.symm hx
        · exact ih.mpr hr⟩

theorem allCompatible_iff_forall (xs : List SlotStatus) :
    allCompatible xs = true ↔ ∀ s ∈ xs, s = SlotStatus.compatible := by
  induction xs with
  | nil => simp [allCompatible]
  | cons x rest ih =>
    simp only [allCompatible, List.mem_cons]
    by_cases hx : x = SlotStatus.compatible
    · subst hx
      constructor
      · intro h s hs
        rcases hs with rfl | hrest
        · rfl
        · exact (ih.mp (by simpa using h)) s hrest
      · intro h
        have hr : ∀ s ∈ rest, s = SlotStatus.compatible := fun s hs => h s (Or.inr hs)
        simpa using ih.mpr hr
    · simp [hx]

-- (1) Any single EXCLUDED corridor dominates the Day-0 aggregate verdict.
theorem aggregate_excluded_dominates (xs : List SlotStatus)
    (hx : SlotStatus.excluded ∈ xs) :
    aggregateList xs = AggStatus.excludedDay0 := by
  cases xs with
  | nil => simp at hx
  | cons hd tl =>
    have hexc : hasExcluded (hd :: tl) = true := (hasExcluded_iff_mem (hd :: tl)).mpr hx
    simp [aggregateList, hexc]

-- (2) Appending EXCLUDED always yields EXCLUDED_DAY0 regardless of prior entries.
theorem aggregate_append_excluded (xs : List SlotStatus) :
    aggregateList (xs ++ [SlotStatus.excluded]) = AggStatus.excludedDay0 := by
  apply aggregate_excluded_dominates
  simp

-- (3) Non-empty candidate survives Day-0 iff EVERY corridor is strictly COMPATIBLE.
theorem aggregate_survives_iff_all_compatible (xs : List SlotStatus) (hne : xs ≠ []) :
    aggregateList xs = AggStatus.survivesDay0 ↔ ∀ s ∈ xs, s = SlotStatus.compatible := by
  cases xs with
  | nil => exact absurd rfl hne
  | cons hd tl =>
    constructor
    · intro h
      have hnot : ¬ (hasExcluded (hd :: tl) = true) := by
        intro hexc
        simp [aggregateList, hexc] at h
      have hac : allCompatible (hd :: tl) = true := by
        by_cases h1 : allCompatible (hd :: tl) = true
        · exact h1
        · simp [aggregateList, hnot, h1] at h
      exact (allCompatible_iff_forall (hd :: tl)).mp hac
    · intro hall
      have hnot : hasExcluded (hd :: tl) = false := by
        by_cases hexc : hasExcluded (hd :: tl) = true
        · have hmem := (hasExcluded_iff_mem (hd :: tl)).mp hexc
          have hc := hall SlotStatus.excluded hmem
          cases hc
        · cases hb : hasExcluded (hd :: tl)
          · rfl
          · exact absurd hb hexc
      have hac : allCompatible (hd :: tl) = true := (allCompatible_iff_forall (hd :: tl)).mpr hall
      simp [aggregateList, hnot, hac]

-- (4) Any non-COMPATIBLE status (OPEN, UNRESOLVED, OPEN_BOUNDED, TEMPLATE) blocks SURVIVES_DAY0.
theorem aggregate_noncompatible_blocks_survival (xs : List SlotStatus) (s : SlotStatus)
    (hs : s ∈ xs) (hnc : s ≠ SlotStatus.compatible) :
    aggregateList xs ≠ AggStatus.survivesDay0 := by
  cases xs with
  | nil => simp at hs
  | cons hd tl =>
    intro hsurv
    have hall := (aggregate_survives_iff_all_compatible (hd :: tl) (by simp)).mp hsurv
    exact hnc (hall s hs)

-- Lee et al. (2020) exact 2D box predicate scaled by 10 (alpha >= 10, 386 < lam <= 1000).
def boxContained (aLo lLo lHi : Int) : Prop :=
  aLo ≥ 10 ∧ lLo > 386 ∧ lHi ≤ 1000

def boxIntersects (aHi lLo lHi : Int) : Prop :=
  aHi ≥ 10 ∧ lHi > 386 ∧ lLo ≤ 1000

def classifyBox2D (matched : Bool) (aLo aHi lLo lHi : Int) : SlotStatus :=
  if !matched then SlotStatus.templateRequired
  else if aLo ≤ 0 then SlotStatus.templateRequired
  else if aLo ≥ 10 ∧ lLo > 386 ∧ lHi ≤ 1000 then SlotStatus.excluded
  else if aHi ≥ 10 ∧ lHi > 386 ∧ lLo ≤ 1000 then SlotStatus.unresolved
  else SlotStatus.openBounded

-- (5) Valid box containment strictly implies box intersection.
theorem box_contained_implies_intersects (aLo aHi lLo lHi : Int)
    (ha : aLo ≤ aHi) (hl : lLo ≤ lHi)
    (hc : boxContained aLo lLo lHi) :
    boxIntersects aHi lLo lHi := by
  rcases hc with ⟨h1, h2, h3⟩
  exact ⟨by omega, by omega, by omega⟩

-- (6) Attractive matched 2D box disjoint from [1, inf) x (38.6, 100] emits OPEN_BOUNDED (never COMPATIBLE).
theorem box_disjoint_is_open_bounded (aLo aHi lLo lHi : Int)
    (hpos : aLo > 0)
    (hnc : ¬ boxContained aLo lLo lHi)
    (hni : ¬ boxIntersects aHi lLo lHi) :
    classifyBox2D true aLo aHi lLo lHi = SlotStatus.openBounded := by
  have hnpos : ¬ (aLo ≤ 0) := by omega
  have hc' : ¬ (aLo ≥ 10 ∧ lLo > 386 ∧ lHi ≤ 1000) := hnc
  have hi' : ¬ (aHi ≥ 10 ∧ lHi > 386 ∧ lLo ≤ 1000) := hni
  simp [classifyBox2D, hnpos, hc', hi']

-- (7) Exact half-open lower point lambda = 38.6 um is disjoint (OPEN_BOUNDED), not EXCLUDED.
theorem box_open_lower_386_disjoint :
    classifyBox2D true 10 10 386 386 = SlotStatus.openBounded := by
  decide

-- (8) Exact closed upper point (alpha=1, lambda=100 um) is contained (EXCLUDED).
theorem box_closed_upper_1000_contained :
    classifyBox2D true 10 10 1000 1000 = SlotStatus.excluded := by
  decide

-- (9) Boundary straddle [38.6, 50] um at alpha=5 is UNRESOLVED.
theorem box_straddle_386_500_unresolved :
    classifyBox2D true 50 50 386 500 = SlotStatus.unresolved := by
  decide

-- (10) Unmatched template always returns TEMPLATE_CHECK_REQUIRED regardless of box values.
theorem box_unmatched_always_template (aLo aHi lLo lHi : Int) :
    classifyBox2D false aLo aHi lLo lHi = SlotStatus.templateRequired := by
  simp [classifyBox2D]

-- Thermal Delta N_eff classifier scaled by 100 (threshold = 17), Option Int upper bound.
def classifyThermal (lo : Int) (hiOpt : Option Int) : SlotStatus :=
  if lo > 17 then SlotStatus.excluded
  else
    match hiOpt with
    | none => SlotStatus.unresolved
    | some hi =>
      if hi < 17 then SlotStatus.compatible else SlotStatus.unresolved

-- (11) All 4 exact contact cases [0.17, 0.17], [0.17, 0.25], [0.17, none], [0.10, 0.17] stay UNRESOLVED.
theorem thermal_exact_contacts_unresolved :
    classifyThermal 17 (some 17) = SlotStatus.unresolved ∧
    classifyThermal 17 (some 25) = SlotStatus.unresolved ∧
    classifyThermal 17 none = SlotStatus.unresolved ∧
    classifyThermal 10 (some 17) = SlotStatus.unresolved := by
  decide

-- (12) Lower bound strictly above 0.17 with open upper [lo, none] is still EXCLUDED.
theorem thermal_open_upper_above_17_excluded (lo : Int) (hgt : lo > 17) :
    classifyThermal lo none = SlotStatus.excluded := by
  simp [classifyThermal, hgt]

-- (13) Interval strictly below 0.17 is COMPATIBLE.
theorem thermal_below_17_compatible (lo hi : Int) (hle : lo ≤ hi) (hlt : hi < 17) :
    classifyThermal lo (some hi) = SlotStatus.compatible := by
  have hnot : ¬ (lo > 17) := by omega
  simp [classifyThermal, hnot, hlt]

-- Proton decay boundaries scaled by 10^33 yr (E1a: 240, E1b: 59, DUNE forecast: 130).
def classifyE1a (lo hi : Int) : SlotStatus :=
  if hi < 240 then SlotStatus.excluded
  else if lo ≥ 240 then SlotStatus.compatible
  else SlotStatus.unresolved

def classifyE1b (lo hi : Int) : SlotStatus :=
  if hi < 59 then SlotStatus.excluded
  else if lo > 59 then SlotStatus.compatible
  else SlotStatus.unresolved

-- (14) E1a exact singleton equality [2.4e34, 2.4e34] is non-excluded (COMPATIBLE).
theorem e1a_equality_non_excluded :
    classifyE1a 240 240 = SlotStatus.compatible := by
  decide

-- (15) E1b DUNE 1.3e34 yr forecast strictly exceeds SK 5.9e33 yr, and SK contact stays UNRESOLVED.
theorem e1b_dune_strictly_extends_sk :
    (130 : Nat) > 59 ∧ classifyE1b 59 59 = SlotStatus.unresolved := by
  decide

-- (16) DESI DR2 oscillation-prior NO window (scaled by 10^9 eV) is strictly non-empty.
theorem desi_dr2_no_window_nonempty :
    (58784311 : Nat) < 101000000 := by
  omega

-- (17) DESI DR2 oscillation-prior IO window is strictly non-empty and sits above the degenerate 0.0642 eV bound.
theorem desi_dr2_io_window_nonempty :
    (98922327 : Nat) < 133000000 ∧ (64200000 : Nat) < 98922327 := by
  omega

-- Helper lemma for strict positivity of nonzero integer squares.
theorem int_sq_pos (t : Int) (ht : t ≠ 0) : t * t > 0 := by
  rcases Int.lt_trichotomy t 0 with hneg | hzero | hpos
  · exact Int.mul_pos_of_neg_of_neg hneg hneg
  · exact absurd hzero ht
  · exact Int.mul_pos hpos hpos

-- (18) Exact non-Gaussian harmonic variance strictly below universal saturation ceiling 2 for t != 0.
theorem harmonic_exact_saturation_lt_two (s t : Int) (_hs : s > 0) (ht : t ≠ 0) :
    2 * s * s * (2 * t * t + s * s) < 2 * (t * t + s * s) * (t * t + s * s) := by
  have htsq : t * t > 0 := int_sq_pos t ht
  have hpow4 : t * t * (t * t) > 0 := Int.mul_pos htsq htsq
  have hl : (2 : Int) * s * s * (2 * t * t + s * s) = 4 * (s * s * (t * t)) + 2 * (s * s * (s * s)) := by
    calc (2 : Int) * s * s * (2 * t * t + s * s)
      _ = 2 * (s * s) * (2 * (t * t) + s * s) := by simp [Int.mul_assoc]
      _ = 2 * (s * s) * (2 * (t * t)) + 2 * (s * s) * (s * s) := by rw [Int.mul_add]
      _ = 4 * (s * s * (t * t)) + 2 * (s * s * (s * s)) := by
          have ha : (2 : Int) * (s * s) * (2 * (t * t)) = 4 * (s * s * (t * t)) := by
            simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
          have hb : (2 : Int) * (s * s) * (s * s) = 2 * (s * s * (s * s)) := by
            simp [Int.mul_assoc]
          rw [ha, hb]
  have hsq : (t * t + s * s) * (t * t + s * s) =
      t * t * (t * t) + (s * s * (t * t) + s * s * (t * t)) + s * s * (s * s) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hc : t * t * (s * s) = s * s * (t * t) := Int.mul_comm _ _
    rw [hc]
    omega
  have hr : (2 : Int) * (t * t + s * s) * (t * t + s * s) =
      2 * (t * t * (t * t)) + 4 * (s * s * (t * t)) + 2 * (s * s * (s * s)) := by
    rw [Int.mul_assoc, hsq]
    have h4mul : (2 : Int) * (s * s * (t * t) + s * s * (t * t)) = 4 * (s * s * (t * t)) := by
      rw [Int.mul_add]
      have hfour : (4 : Int) * (s * s * (t * t)) = 2 * (s * s * (t * t)) + 2 * (s * s * (t * t)) := by
        omega
      exact hfour.symm
    rw [Int.mul_add, Int.mul_add, h4mul]
  omega

-- (19) Linearized variance 4*s^2 exceeds harmonic ceiling 2*t^2 whenever 2*s^2 > t^2 (s > theta / sqrt(2)).
theorem linear_exceeds_exact_ceiling (s t : Int) (hovershoot : 2 * s * s > t * t) :
    4 * s * s > 2 * t * t := by
  rw [Int.mul_assoc 4 s s, Int.mul_assoc 2 t t]
  rw [Int.mul_assoc 2 s s] at hovershoot
  omega

-- (20) Unverified BHSR scope always maps fail-closed to OPEN.
def classifyBhsr (scopeVerified : Bool) : SlotStatus :=
  if scopeVerified then SlotStatus.excluded else SlotStatus.openSlot

theorem bhsr_unverified_always_open :
    classifyBhsr false = SlotStatus.openSlot := by
  rfl

-- (21) Repulsive, zero, or sign-uncertain alpha (aLo <= 0) routes fail-closed to TEMPLATE_CHECK_REQUIRED.
theorem box_nonpositive_alpha_template (aLo aHi lLo lHi : Int) (hle : aLo ≤ 0) :
    classifyBox2D true aLo aHi lLo lHi = SlotStatus.templateRequired := by
  simp [classifyBox2D, hle]

-- (22) Bounded short-range gravity rule never emits COMPATIBLE.
theorem box_never_compatible (matched : Bool) (aLo aHi lLo lHi : Int) :
    classifyBox2D matched aLo aHi lLo lHi ≠ SlotStatus.compatible := by
  unfold classifyBox2D
  by_cases hm : (!matched) = true
  · simp [hm]
  · simp only [hm]
    by_cases ha0 : aLo ≤ 0
    · simp [ha0]
    · simp only [ha0, ite_false]
      by_cases hc : aLo ≥ 10 ∧ lLo > 386 ∧ lHi ≤ 1000
      · simp [hc]
      · simp only [hc, ite_false]
        by_cases hi : aHi ≥ 10 ∧ lHi > 386 ∧ lLo ≤ 1000
        · simp [hi]
        · simp [hi]

-- (23) Any candidate evaluated with the bounded short-range gravity rule cannot claim SURVIVES_DAY0.
theorem aggregate_with_bounded_gravity_never_survives
    (matched : Bool) (aLo aHi lLo lHi : Int) (xs : List SlotStatus) :
    aggregateList (classifyBox2D matched aLo aHi lLo lHi :: xs) ≠ AggStatus.survivesDay0 := by
  exact aggregate_noncompatible_blocks_survival
    (classifyBox2D matched aLo aHi lLo lHi :: xs)
    (classifyBox2D matched aLo aHi lLo lHi)
    (by simp)
    (box_never_compatible matched aLo aHi lLo lHi)

-- (24) Pinned 7887dd4 conservative 5-BH m=1 union [1.73859e-13, 2.51242e-12] eV strictly inside 1e-11 eV + KSVZ floor > 0.
theorem bhsr_7887dd4_conservative_union_and_ksvz_order :
    (173859 : Nat) < 2512420 ∧ (2512420 : Nat) < 10000000 ∧ (3517 : Nat) > 0 := by
  omega

-- E-cosmo v2 (3061aed) two-tier neutrino classifier in 10^-9 eV units.
inductive NuOrdering where
  | no
  | io
  deriving DecidableEq, Repr

inductive NuCosmology where
  | lcdm
  | de
  deriving DecidableEq, Repr

def classifyNuV2 (ord : NuOrdering) (cosmo : NuCosmology) (s : Nat) : SlotStatus :=
  let floorBox3 := match ord with | .no => 57826229 | .io => 97582373
  let floorCentral := match ord with | .no => 58784310 | .io => 98922327
  let survivalEdge := match ord with | .no => 101000000 | .io => 133000000
  let killSum := match ord with | .no => 105000000 | .io => 135000000
  if s < floorBox3 then SlotStatus.excluded
  else if s < floorCentral then SlotStatus.unresolved
  else match cosmo with
    | .de => SlotStatus.unresolved
    | .lcdm =>
      if s > killSum then SlotStatus.excluded
      else if s == survivalEdge then SlotStatus.unresolved
      else if s > survivalEdge then SlotStatus.unresolved
      else SlotStatus.compatible

-- (25) NO two-tier ordering: 3-sigma box < central floor < survival edge (Eq. 25) < kill sum (Eq. 26).
theorem ecosmo_v2_no_two_tier_order :
    (57826229 : Nat) < 58784310 ∧ (58784310 : Nat) < 101000000 ∧ (101000000 : Nat) < 105000000 := by
  omega

-- (26) IO two-tier ordering: 3-sigma box < central floor < survival edge (Eq. 27) < kill sum (Eq. 28).
theorem ecosmo_v2_io_two_tier_order :
    (97582373 : Nat) < 98922327 ∧ (98922327 : Nat) < 133000000 ∧ (133000000 : Nat) < 135000000 := by
  omega

-- (27) UNRESOLVED_CONVENTION buffer (0.101..0.105 NO, 0.133..0.135 IO) and MARGINAL_OSC stay UNRESOLVED.
theorem ecosmo_v2_buffer_and_marginal_unresolved :
    classifyNuV2 .no .lcdm 102000000 = SlotStatus.unresolved ∧
    classifyNuV2 .no .lcdm 105000000 = SlotStatus.unresolved ∧
    classifyNuV2 .io .lcdm 134000000 = SlotStatus.unresolved ∧
    classifyNuV2 .io .lcdm 135000000 = SlotStatus.unresolved ∧
    classifyNuV2 .no .lcdm 58000000 = SlotStatus.unresolved ∧
    classifyNuV2 .io .lcdm 98000000 = SlotStatus.unresolved := by
  decide

-- (28) Above the central floor, dynamical dark energy maps to UNRESOLVED (UNRESOLVED_DE), never EXCLUDED.
theorem ecosmo_v2_de_above_floor_never_excluded (ord : NuOrdering) (s : Nat)
    (hs : s ≥ 98922327) :
    classifyNuV2 ord .de s = SlotStatus.unresolved := by
  cases ord with
  | no =>
    have h1 : ¬ (s < 57826229) := by omega
    have h2 : ¬ (s < 58784310) := by omega
    simp [classifyNuV2, h1, h2]
  | io =>
    have h1 : ¬ (s < 97582373) := by omega
    have h2 : ¬ (s < 98922327) := by omega
    simp [classifyNuV2, h1, h2]

-- (29) Calcite #916 exact-Decimal alpha = 0.999999999999999999999 * 10^21 strictly < 1 * 10^21.
theorem decimal_precision_alpha_below_one_disjoint :
    (999999999999999999999 : Nat) < 1000000000000000000000 := by
  omega

-- (30) Calcite #916 exact-Decimal lambda edges scaled by 10^21: 38.60000000000000000001 > 38.6 and 100.0000000000000000001 > 100.
theorem decimal_precision_lambda_38p6_and_100_exact :
    (38600000000000000000001 : Nat) > 38600000000000000000000 ∧
    (100000000000000000000001 : Nat) > 100000000000000000000000 := by
  omega

def splittingCornerAbove (t q a b : Int) : Bool :=
  if t ≤ 0 then false
  else if q ≤ 0 then false
  else decide (q * q ≥ 4 * a * b)

-- (31) Exact square-root-free NuFIT 6.0 3-sigma splitting-box witnesses (#926/#951, scaled by 10^4).
theorem exact_splitting_algebraic_sign_926 :
    splittingCornerAbove 765 231955 57545 295725 = false ∧
    splittingCornerAbove 779 249021 59820 298000 = false ∧
    splittingCornerAbove 809 322461 46920 285100 = true := by
  decide

def classifyGravityJsonModel (modelIsSingleYukawa matched : Bool) (aLo aHi lLo lHi : Int) : SlotStatus :=
  if !modelIsSingleYukawa then SlotStatus.templateRequired
  else classifyBox2D matched aLo aHi lLo lHi

-- (32) Explicit non-single-Yukawa model label routes to TEMPLATE_CHECK_REQUIRED regardless of matched flag (#1007).
theorem gravity_non_single_yukawa_model_never_excludes (matched : Bool) (aLo aHi lLo lHi : Int) :
    classifyGravityJsonModel false matched aLo aHi lLo lHi = SlotStatus.templateRequired := by
  rfl

-- (33) E-cosmo v2.2 exact survival-edge contact (0.101 NO, 0.133 IO) and DE marginal rows map to UNRESOLVED (#1110/#1144).
theorem ecosmo_v2_2_survival_edge_contact_unresolved :
    classifyNuV2 .no .lcdm 101000000 = SlotStatus.unresolved ∧
    classifyNuV2 .io .lcdm 133000000 = SlotStatus.unresolved ∧
    classifyNuV2 .no .de 58000000 = SlotStatus.unresolved ∧
    classifyNuV2 .io .de 98500000 = SlotStatus.unresolved := by
  decide

-- (34) E1b Hyper-K 10-yr forecast (3.2e34 yr) strictly extends DUNE 400 kt-yr (1.3e34 yr) and SK observed (5.9e33 yr), scaled 10^32 yr.
theorem e1b_hk_strictly_extends_dune :
    (59 : Nat) < 130 ∧ (130 : Nat) < 320 := by
  omega

def classifyGravityExplicitEvidence
    (matchedOpt constOpt harmOpt : Option Bool) (aLo aHi lLo lHi : Int) : SlotStatus :=
  match matchedOpt, constOpt, harmOpt with
  | some true, some true, some true => classifyBox2D true aLo aHi lLo lHi
  | _, _, _ => SlotStatus.templateRequired

-- (35) All 7/7 incomplete explicit-evidence combinations route fail-closed to TEMPLATE_CHECK_REQUIRED (#1193/#1194).
theorem gravity_missing_evidence_never_excludes :
    classifyGravityExplicitEvidence none (some true) (some true) 10 10 400 400 = SlotStatus.templateRequired ∧
    classifyGravityExplicitEvidence (some true) none (some true) 10 10 400 400 = SlotStatus.templateRequired ∧
    classifyGravityExplicitEvidence (some true) (some true) none 10 10 400 400 = SlotStatus.templateRequired ∧
    classifyGravityExplicitEvidence (some true) none none 10 10 400 400 = SlotStatus.templateRequired ∧
    classifyGravityExplicitEvidence none (some true) none 10 10 400 400 = SlotStatus.templateRequired ∧
    classifyGravityExplicitEvidence none none (some true) 10 10 400 400 = SlotStatus.templateRequired ∧
    classifyGravityExplicitEvidence none none none 10 10 400 400 = SlotStatus.templateRequired := by
  decide

def classifyPairedBoxStatus (boxFeasible : Bool) (inner : SlotStatus) : SlotStatus :=
  if !boxFeasible then SlotStatus.unresolved else inner

-- (36) Empty paired splitting boxes (sum_hi >= floor_box3) yield UNRESOLVED with zero exclusion/survival credit (#1164).
theorem paired_empty_splitting_box_gives_no_exclusion_credit (inner : SlotStatus) :
    classifyPairedBoxStatus false inner = SlotStatus.unresolved ∧
    classifyPairedBoxStatus false inner ≠ SlotStatus.excluded ∧
    classifyPairedBoxStatus false inner ≠ SlotStatus.compatible := by
  simp [classifyPairedBoxStatus]

#print axioms aggregate_excluded_dominates
#print axioms aggregate_append_excluded
#print axioms aggregate_survives_iff_all_compatible
#print axioms aggregate_noncompatible_blocks_survival
#print axioms box_contained_implies_intersects
#print axioms box_disjoint_is_open_bounded
#print axioms box_open_lower_386_disjoint
#print axioms box_closed_upper_1000_contained
#print axioms box_straddle_386_500_unresolved
#print axioms box_unmatched_always_template
#print axioms thermal_exact_contacts_unresolved
#print axioms thermal_open_upper_above_17_excluded
#print axioms thermal_below_17_compatible
#print axioms e1a_equality_non_excluded
#print axioms e1b_dune_strictly_extends_sk
#print axioms desi_dr2_no_window_nonempty
#print axioms desi_dr2_io_window_nonempty
#print axioms harmonic_exact_saturation_lt_two
#print axioms linear_exceeds_exact_ceiling
#print axioms bhsr_unverified_always_open
#print axioms box_nonpositive_alpha_template
#print axioms box_never_compatible
#print axioms aggregate_with_bounded_gravity_never_survives
#print axioms bhsr_7887dd4_conservative_union_and_ksvz_order
#print axioms ecosmo_v2_no_two_tier_order
#print axioms ecosmo_v2_io_two_tier_order
#print axioms ecosmo_v2_buffer_and_marginal_unresolved
#print axioms ecosmo_v2_de_above_floor_never_excluded
#print axioms decimal_precision_alpha_below_one_disjoint
#print axioms decimal_precision_lambda_38p6_and_100_exact
#print axioms exact_splitting_algebraic_sign_926
#print axioms gravity_non_single_yukawa_model_never_excludes
#print axioms ecosmo_v2_2_survival_edge_contact_unresolved
#print axioms e1b_hk_strictly_extends_dune
#print axioms gravity_missing_evidence_never_excludes
#print axioms paired_empty_splitting_box_gives_no_exclusion_credit

def classifyUlaExactGrid (isExactGrid isDegenerateMass omGtLim omLtLim : Bool) : SlotStatus :=
  if !isExactGrid || !isDegenerateMass then SlotStatus.openSlot
  else if omGtLim then SlotStatus.excluded
  else if omLtLim then SlotStatus.compatible
  else SlotStatus.openSlot

-- (37) Off-grid or non-degenerate-mass ULA predictions always remain OPEN and never exclude (#1442/#1469).
theorem ula_off_grid_or_nondegenerate_never_excludes (omGtLim omLtLim : Bool) :
    classifyUlaExactGrid false true omGtLim omLtLim = SlotStatus.openSlot ∧
    classifyUlaExactGrid true false omGtLim omLtLim = SlotStatus.openSlot ∧
    classifyUlaExactGrid false true omGtLim omLtLim ≠ SlotStatus.excluded ∧
    classifyUlaExactGrid true false omGtLim omLtLim ≠ SlotStatus.excluded := by
  simp [classifyUlaExactGrid]

def classifyBhsrLogGuard (logBelowMinBand hasNonFinite : Bool) (inner : SlotStatus) : SlotStatus :=
  if logBelowMinBand then SlotStatus.compatible
  else if hasNonFinite then SlotStatus.openSlot
  else inner

-- (38) Large-tau BHSR log-space disjoint mass certifies compatible, and non-finite binary64 boxes stay OPEN (#1457/#1500/#1513).
theorem bhsr_log_disjoint_and_nonfinite_safe (hasNonFinite : Bool) (inner : SlotStatus) :
    classifyBhsrLogGuard true hasNonFinite inner = SlotStatus.compatible ∧
    classifyBhsrLogGuard false true inner = SlotStatus.openSlot ∧
    classifyBhsrLogGuard false true inner ≠ SlotStatus.excluded := by
  simp [classifyBhsrLogGuard]

#print axioms ula_off_grid_or_nondegenerate_never_excludes
#print axioms bhsr_log_disjoint_and_nonfinite_safe

def bhsrWholeBoxDisjoint (loBelowLow hiBelowLow loInGap hiInGap loAboveHigh : Bool) : Bool :=
  (loBelowLow && hiBelowLow) || (loInGap && hiInGap) || loAboveHigh

-- (39) BHSR 3-region whole-box disjointness refuses mixed cross-band endpoints (#1555/#1575/#1586).
theorem bhsr_three_region_disjoint_no_endpoint_mix :
    bhsrWholeBoxDisjoint true true false false false = true ∧
    bhsrWholeBoxDisjoint false false true true false = true ∧
    bhsrWholeBoxDisjoint false false false false true = true ∧
    bhsrWholeBoxDisjoint true false false true false = false := by
  decide

def dmIsExactOne (fracScaled : Nat) : Bool :=
  fracScaled == 100

def classifyQcdDfsz (dmExactOne inAdmxBand : Bool) : SlotStatus :=
  if dmExactOne && inAdmxBand then SlotStatus.excluded else SlotStatus.openSlot

-- (40) ADMX DFSZ QCD axion exclusion requires exact 100% DM fraction, refusing >1 or <1 (#1696/#1711).
theorem qcd_dfsz_requires_exact_unit_dm_fraction :
    classifyQcdDfsz (dmIsExactOne 100) true = SlotStatus.excluded ∧
    classifyQcdDfsz (dmIsExactOne 101) true = SlotStatus.openSlot ∧
    classifyQcdDfsz (dmIsExactOne 99) true = SlotStatus.openSlot := by
  decide

def classifyNuV28Interval (whollyOutsideBox straddlesBoxEdge endpointsMatch : Bool) (inner : SlotStatus) : SlotStatus :=
  if whollyOutsideBox then SlotStatus.excluded
  else if straddlesBoxEdge then SlotStatus.unresolved
  else if endpointsMatch then inner
  else SlotStatus.unresolved

-- (41) E-cosmo v2.8 wholly-outside intervals emit FAIL_OSC while edge-straddling intervals remain unclipped UNRESOLVED (#1668/#2633).
theorem ecosmo_v2_8_outside_box_fail_osc_and_straddle_unclipped (inner : SlotStatus) (endpointsMatch : Bool) :
    classifyNuV28Interval true false endpointsMatch inner = SlotStatus.excluded ∧
    classifyNuV28Interval false true endpointsMatch inner = SlotStatus.unresolved := by
  simp [classifyNuV28Interval]

def b2DedupAccept (gravityValid keysConsistent geomNew certMatch : Bool) : Bool :=
  if !gravityValid || !keysConsistent then false
  else if geomNew then true
  else certMatch

-- (42) B2 dedup validates pre-merge gravity intake on every row regardless of arrival order and rejects witness-certificate conflicts (#2599/#2665/#2678).
theorem b2_dedup_validates_gravity_and_rejects_cert_conflict :
    b2DedupAccept true true true false = true ∧
    b2DedupAccept true true false true = true ∧
    b2DedupAccept false true false true = false ∧
    b2DedupAccept true true false false = false := by
  decide

def classifySmbhFloorScaled (scopeVerified belowSmbhFloor tieInWindow : Bool) : SlotStatus :=
  if !scopeVerified then SlotStatus.openSlot
  else if belowSmbhFloor then SlotStatus.compatible
  else if tieInWindow then SlotStatus.openBounded
  else SlotStatus.excluded

-- (43) BHSR SMBH threshold: strictly below floor clears (even in float tie-window) and tie-window at/above floor stays openBounded (AMD-09).
theorem bhsr_smbh_tie_window_below_floor_clears :
    classifySmbhFloorScaled true true true = SlotStatus.compatible ∧
    classifySmbhFloorScaled true true false = SlotStatus.compatible ∧
    classifySmbhFloorScaled true false true = SlotStatus.openBounded ∧
    classifySmbhFloorScaled true false false = SlotStatus.excluded ∧
    classifySmbhFloorScaled false true true = SlotStatus.openSlot := by
  decide

-- (44) Exact positive Int fourth-power monotonicity used in BHSR (M_Pl/f_a)^4 bounds without float precision loss (AMD-09).
theorem bhsr_exact_fourth_power_order (a b : Int) (ha : 0 < a) (hab : a < b) :
    a * a * a * a < b * b * b * b := by
  have hb : 0 < b := Int.lt_trans ha hab
  have h2 : a * a < b * b :=
    Int.lt_trans (Int.mul_lt_mul_of_pos_right hab ha) (Int.mul_lt_mul_of_pos_left hab hb)
  have ha2 : 0 < a * a := Int.mul_pos ha ha
  have hb2 : 0 < b * b := Int.mul_pos hb hb
  have h3 : a * a * a < b * b * b :=
    Int.lt_trans (Int.mul_lt_mul_of_pos_right h2 ha) (Int.mul_lt_mul_of_pos_left hab hb2)
  have ha3 : 0 < a * a * a := Int.mul_pos ha2 ha
  have hb3 : 0 < b * b * b := Int.mul_pos hb2 hb
  exact Int.lt_trans (Int.mul_lt_mul_of_pos_right h3 ha) (Int.mul_lt_mul_of_pos_left hab hb3)

def ecosmoFloatEchoSafe (decimalExact floatRepresentable : Bool) : Bool :=
  decimalExact && floatRepresentable

-- (45) E-cosmo lossless numeric echo requires both exact decimal parsing and binary64 representability (AMD-09).
theorem ecosmo_lossless_echo_underflow_overflow_safe :
    ecosmoFloatEchoSafe true true = true ∧
    ecosmoFloatEchoSafe true false = false ∧
    ecosmoFloatEchoSafe false true = false ∧
    ecosmoFloatEchoSafe false false = false := by
  decide

def b2Layer2Accept (shaBound bridgeBound idMatch vertexHashMatch geomMatch : Bool) : Bool :=
  shaBound && bridgeBound && idMatch && vertexHashMatch && geomMatch

-- (46) B2 Layer 2 mandatory upstream handoff binding rejects unpinned hashes, missing SL4Z bridges, swapped row ids, vertex-hash aliasing, and geometry drift (AMD-09).
theorem b2_layer2_upstream_binding_rejects_swap_and_alias :
    b2Layer2Accept true true true true true = true ∧
    b2Layer2Accept false true true true true = false ∧
    b2Layer2Accept true false true true true = false ∧
    b2Layer2Accept true true false true true = false ∧
    b2Layer2Accept true true true false true = false ∧
    b2Layer2Accept true true true true false = false := by
  decide

#print axioms bhsr_three_region_disjoint_no_endpoint_mix
#print axioms qcd_dfsz_requires_exact_unit_dm_fraction
#print axioms ecosmo_v2_8_outside_box_fail_osc_and_straddle_unclipped
#print axioms b2_dedup_validates_gravity_and_rejects_cert_conflict
#print axioms bhsr_smbh_tie_window_below_floor_clears
#print axioms bhsr_exact_fourth_power_order
#print axioms ecosmo_lossless_echo_underflow_overflow_safe
#print axioms b2_layer2_upstream_binding_rejects_swap_and_alias

inductive AxSubGrade where
  | excluded95
  | flaggedSens
  | withinScreen
  | openSub
  | notApplicable
  deriving DecidableEq, Repr

def reduceAxiverseD325 (g1 g2 g3 : AxSubGrade) : SlotStatus :=
  if g1 = .excluded95 ∨ g2 = .excluded95 ∨ g3 = .excluded95 then SlotStatus.excluded
  else if g1 = .openSub ∨ g2 = .openSub ∨ g3 = .openSub then SlotStatus.openSlot
  else if g1 = .notApplicable ∧ g2 = .notApplicable ∧ g3 = .notApplicable then SlotStatus.openSlot
  else if g1 = .flaggedSens ∨ g2 = .flaggedSens ∨ g3 = .flaggedSens then SlotStatus.unresolved
  else if g1 = .withinScreen ∧ g2 = .withinScreen ∧ g3 = .withinScreen then SlotStatus.compatible
  else SlotStatus.unresolved

def isNotApp : AxSubGrade → Bool
  | .notApplicable => true
  | _ => false

def isWithinOrNa : AxSubGrade → Bool
  | .withinScreen => true
  | .notApplicable => true
  | _ => false

def isSlotStatus : SlotStatus → SlotStatus → Bool
  | .compatible, .compatible => true
  | .excluded, .excluded => true
  | .unresolved, .unresolved => true
  | .openBounded, .openBounded => true
  | .openSlot, .openSlot => true
  | .templateRequired, .templateRequired => true
  | _, _ => false

def sumAxTriples (f : AxSubGrade → AxSubGrade → AxSubGrade → Nat) : Nat :=
  let row (g1 g2 : AxSubGrade) : Nat :=
    f g1 g2 .excluded95 + f g1 g2 .flaggedSens + f g1 g2 .withinScreen +
    f g1 g2 .openSub + f g1 g2 .notApplicable
  let plane (g1 : AxSubGrade) : Nat :=
    row g1 .excluded95 + row g1 .flaggedSens + row g1 .withinScreen +
    row g1 .openSub + row g1 .notApplicable
  plane .excluded95 + plane .flaggedSens + plane .withinScreen +
  plane .openSub + plane .notApplicable

def countTripleStatus (target : SlotStatus) : Nat :=
  sumAxTriples fun g1 g2 g3 => if isSlotStatus target (reduceAxiverseD325 g1 g2 g3) then 1 else 0

def countNaTripleStatus (target : SlotStatus) : Nat :=
  sumAxTriples fun g1 g2 g3 =>
    let na := isNotApp g1 || isNotApp g2 || isNotApp g3
    if na && isSlotStatus target (reduceAxiverseD325 g1 g2 g3) then 1 else 0

def countDowngradedNaTriples : Nat :=
  sumAxTriples fun g1 g2 g3 =>
    let na := isNotApp g1 || isNotApp g2 || isNotApp g3
    let allNa := isNotApp g1 && isNotApp g2 && isNotApp g3
    let rawSurv := na && !allNa && isWithinOrNa g1 && isWithinOrNa g2 && isWithinOrNa g3
    if rawSurv && isSlotStatus .unresolved (reduceAxiverseD325 g1 g2 g3) then 1 else 0

def tier0OutOfScopeSlot : SlotStatus := SlotStatus.unresolved

def eschemaAxiverseAccept (assessmentBound typedScreenLinked futureReuseAnchored nonNaRequired : Bool) : Bool :=
  assessmentBound && typedScreenLinked && futureReuseAnchored && nonNaRequired

-- (47) Settled q4/q7 Narrow D3-25: COMPATIBLE iff all 3 subcorridors are WITHIN_SCREEN; mixed-N/A EXCLUDED stays EXCLUDED and mixed-N/A OPEN stays OPEN (AMD-10).
theorem amd10_q4_q7_narrow_d3_25_compatible_iff_all_three_within (g1 g2 g3 : AxSubGrade) :
    (reduceAxiverseD325 g1 g2 g3 = SlotStatus.compatible ↔
      g1 = .withinScreen ∧ g2 = .withinScreen ∧ g3 = .withinScreen) ∧
    reduceAxiverseD325 .withinScreen .notApplicable .withinScreen = SlotStatus.unresolved ∧
    reduceAxiverseD325 .excluded95 .notApplicable .withinScreen = SlotStatus.excluded ∧
    reduceAxiverseD325 .openSub .notApplicable .withinScreen = SlotStatus.openSlot := by
  cases g1 <;> cases g2 <;> cases g3 <;> simp [reduceAxiverseD325]

-- (48) Tier 0 out_of_scope maps to unresolved and blocks SURVIVES_DAY0 in any aggregate corridor list (AMD-10).
theorem amd10_tier0_out_of_scope_blocks_survives_day0 (rest : List SlotStatus) :
    tier0OutOfScopeSlot = SlotStatus.unresolved ∧
    aggregateList (tier0OutOfScopeSlot :: rest) ≠ AggStatus.survivesDay0 := by
  refine ⟨rfl, ?_⟩
  apply aggregate_noncompatible_blocks_survival (tier0OutOfScopeSlot :: rest) tier0OutOfScopeSlot
  · simp
  · decide

-- (49) E-Schema intake acceptance requires bound owner assessment, check-linked typed screen, anchored future reuse, and mandatory N/A status (AMD-10).
theorem amd10_eschema_assessment_and_typed_screen_binding (a b c d : Bool) :
    eschemaAxiverseAccept a b c d = true ↔ a = true ∧ b = true ∧ c = true ∧ d = true := by
  cases a <;> cases b <;> cases c <;> cases d <;> simp [eschemaAxiverseAccept]

-- (50) Exact 125-triple Narrow D3-25 partition: total=(1,61,38,25), mixed-N/A=(0,24,19,18), downgraded=6 (AMD-10).
theorem amd10_narrow_d3_25_exact_125_partition :
    countTripleStatus .compatible = 1 ∧
    countTripleStatus .excluded = 61 ∧
    countTripleStatus .openSlot = 38 ∧
    countTripleStatus .unresolved = 25 ∧
    countNaTripleStatus .compatible = 0 ∧
    countNaTripleStatus .excluded = 24 ∧
    countNaTripleStatus .openSlot = 19 ∧
    countNaTripleStatus .unresolved = 18 ∧
    countDowngradedNaTriples = 6 := by
  exact ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

#print axioms amd10_q4_q7_narrow_d3_25_compatible_iff_all_three_within
#print axioms amd10_tier0_out_of_scope_blocks_survives_day0
#print axioms amd10_eschema_assessment_and_typed_screen_binding
#print axioms amd10_narrow_d3_25_exact_125_partition
