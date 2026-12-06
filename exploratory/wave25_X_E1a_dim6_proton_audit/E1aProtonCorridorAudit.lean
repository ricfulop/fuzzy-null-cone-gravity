/-
  X25-E1a-PROTON: Pure-Init Lean 4.36.0 Formalization of the Link 4
  Dimension-6 p -> e+ pi0 Proton-Decay Corridor Audit.

  Zero external imports, zero sorry, zero native_decide, zero warnings.
  Covers exact 1-loop SM/MSSM beta differences, physical vs inverted scaling
  crossover at alpha_G^-1 = 38, exact rational fourth-root scale-gain brackets,
  Yoo et al. incoherent helicity non-cancellation, exhaustive & pairwise-disjoint
  4-class point and 4-class closed-interval partitions, interval widening
  monotonicity, normalization window equivalence, exact integer-vs-binary64
  boundary offset witnesses (E1A-F01), 7.8e34 <= vs < cross-lane separation
  (E1A-F04), and 4-class audit verdict soundness.
-/

namespace X25E1aProtonAudit

/-- Exact scaled integer representation of thresholds (in units of 10^33 yr)
    and exact rational/integer scaling invariants. -/
def skScaled : Int := 24
def hk10Scaled : Int := 78
def hk20Scaled : Int := 100
def alphaRef : Int := 38

/-- Exact integer values of 2.4e34 and 7.8e34 in years vs IEEE-754 binary64. -/
def exactSKYr : Int := 24000000000000000000000000000000000
def float64SKYr : Int := 23999999999999998693805543689027584
def exactHK10Yr : Int := 78000000000000000000000000000000000
def float64HK10Yr : Int := 78000000000000003825318549237268480

/-- Theorem 1: Exact 1-loop SM beta-function differences (scaled by 30).
    b_SM = (41/10, -19/6, -7) = (123, -95, -210) / 30. -/
theorem thm01_sm_beta_differences_exact :
    let b1 : Int := 123
    let b2 : Int := -95
    let b3 : Int := -210
    b1 - b2 = 218 ∧ b2 - b3 = 115 ∧ b1 - b3 = 333 := by
  decide

/-- Theorem 2: Exact 1-loop MSSM beta-function differences (scaled by 5).
    b_MSSM = (33/5, 1, -3) = (33, 5, -15) / 5. -/
theorem thm02_mssm_beta_differences_exact :
    let b1 : Int := 33
    let b2 : Int := 5
    let b3 : Int := -15
    b1 - b2 = 28 ∧ b2 - b3 = 20 ∧ b1 - b3 = 48 := by
  decide

/-- Theorem 3: Physical vs inverted scaling ordering theorem.
    Since tau_phys / tau_inv = (a / 38)^4, for positive integer a:
    a < 38 -> a^4 < 38^4 (physical lifetime strictly shorter than inverted),
    a = 38 -> a^4 = 38^4 (unique crossing),
    a > 38 -> a^4 > 38^4 (physical lifetime strictly longer than inverted). -/
theorem thm03_scaling_crossover_at_38 (a : Int) (ha : 0 < a) :
    (a < 38 → a * a * a * a < 38 * 38 * 38 * 38) ∧
    (a = 38 → a * a * a * a = 38 * 38 * 38 * 38) ∧
    (a > 38 → a * a * a * a > 38 * 38 * 38 * 38) := by
  have hsq_lt : ∀ x y : Int, 0 < x → x < y → x * x < y * y := by
    intro x y hx hxy
    have h1 : x * x < x * y := Int.mul_lt_mul_of_pos_left hxy hx
    have hy : 0 < y := Int.lt_trans hx hxy
    have h2 : x * y < y * y := Int.mul_lt_mul_of_pos_right hxy hy
    exact Int.lt_trans h1 h2
  refine ⟨?_, ?_, ?_⟩
  · intro hlt
    have h2 : a * a < 38 * 38 := hsq_lt a 38 ha hlt
    have ha2 : 0 < a * a := Int.mul_pos ha ha
    have h4 : (a * a) * (a * a) < (38 * 38) * (38 * 38) := hsq_lt (a * a) (38 * 38) ha2 h2
    have hL : a * a * a * a = (a * a) * (a * a) := by
      simp [Int.mul_assoc]
    have hR : (38 : Int) * 38 * 38 * 38 = (38 * 38) * (38 * 38) := by decide
    rw [hL, hR]
    exact h4
  · intro heq
    rw [heq]
  · intro hgt
    have h38 : (0 : Int) < 38 := by decide
    have h2 : 38 * 38 < a * a := hsq_lt 38 a h38 hgt
    have h38_2 : (0 : Int) < 38 * 38 := by decide
    have h4 : (38 * 38) * (38 * 38) < (a * a) * (a * a) := hsq_lt (38 * 38) (a * a) h38_2 h2
    have hL : a * a * a * a = (a * a) * (a * a) := by
      simp [Int.mul_assoc]
    have hR : (38 : Int) * 38 * 38 * 38 = (38 * 38) * (38 * 38) := by decide
    show (38 : Int) * 38 * 38 * 38 < a * a * a * a
    rw [hL, hR]
    exact h4

/-- Theorem 4: Exact rational fourth-root bracket for Hyper-K 10-yr scale gain.
    7.8 / 2.4 = 13 / 4, and 1.3426 < (13/4)^(1/4) < 1.3427. -/
theorem thm04_scale_gain_10yr_exact_bracket :
    4 * (13426 : Int) ^ 4 < 13 * (10000 : Int) ^ 4 ∧
    13 * (10000 : Int) ^ 4 < 4 * (13427 : Int) ^ 4 := by
  decide

/-- Theorem 5: Exact rational fourth-root bracket for Hyper-K 20-yr scale gain.
    10.0 / 2.4 = 25 / 6, and 1.4287 < (25/6)^(1/4) < 1.4288. -/
theorem thm05_scale_gain_20yr_exact_bracket :
    6 * (14287 : Int) ^ 4 < 25 * (10000 : Int) ^ 4 ∧
    25 * (10000 : Int) ^ 4 < 6 * (14288 : Int) ^ 4 := by
  decide

/-- Theorem 6: Yoo et al. (PRD 105, 074501, Eqs. 12-15) incoherent helicity sum.
    At A_L = 1, A_R = -1, incoherent sum |A_L|^2 + |A_R|^2 = 2 != 0 = |A_L + A_R|^2. -/
theorem thm06_incoherent_helicity_noncancellation :
    let aL : Int := 1
    let aR : Int := -1
    aL * aL + aR * aR = 2 ∧ (aL + aR) * (aL + aR) = 0 ∧
    aL * aL + aR * aR ≠ (aL + aR) * (aL + aR) := by
  decide

/-- Point survival classes (E1a rev 4). -/
inductive PointClass where
  | excludedNow
  | atThresholdNotExcluded
  | hyperk10yrFalsifiable
  | beyondHyperk10yr
  deriving DecidableEq, Repr

/-- Exact point classifier parameterized by thresholds (sk < hk). -/
def classifyPoint (sk hk tau : Int) : PointClass :=
  if tau < sk then PointClass.excludedNow
  else if tau = sk then PointClass.atThresholdNotExcluded
  else if tau ≤ hk then PointClass.hyperk10yrFalsifiable
  else PointClass.beyondHyperk10yr

/-- Theorem 7: Exhaustive & exact characterization of the 4-class point partition. -/
theorem thm07_point_partition_characterization (sk hk tau : Int) (hord : sk < hk) :
    (classifyPoint sk hk tau = PointClass.excludedNow ↔ tau < sk) ∧
    (classifyPoint sk hk tau = PointClass.atThresholdNotExcluded ↔ tau = sk) ∧
    (classifyPoint sk hk tau = PointClass.hyperk10yrFalsifiable ↔ sk < tau ∧ tau ≤ hk) ∧
    (classifyPoint sk hk tau = PointClass.beyondHyperk10yr ↔ hk < tau) := by
  unfold classifyPoint
  refine ⟨?_, ?_, ?_, ?_⟩
  · split
    · exact ⟨fun _ => ‹_›, fun _ => rfl⟩
    · split
      · constructor
        · intro h; cases h
        · intro h; omega
      · split
        · constructor
          · intro h; cases h
          · intro h; omega
        · constructor
          · intro h; cases h
          · intro h; omega
  · split
    · constructor
      · intro h; cases h
      · intro h; omega
    · split
      · exact ⟨fun _ => ‹_›, fun _ => rfl⟩
      · split <;> (constructor; intro h; cases h; intro h; omega)
  · split
    · constructor
      · intro h; cases h
      · intro h; omega
    · split
      · constructor
        · intro h; cases h
        · intro h; omega
      · split
        · constructor
          · intro _; omega
          · intro _; rfl
        · constructor
          · intro h; cases h
          · intro h; omega
  · split
    · constructor
      · intro h; cases h
      · intro h; omega
    · split
      · constructor
        · intro h; cases h
        · intro h; omega
      · split
        · constructor
          · intro h; cases h
          · intro h; omega
        · constructor
          · intro _; omega
          · intro _; rfl

/-- Closed-interval survival classes against Super-K limit (E1a rev 4). -/
inductive IntervalClass where
  | atThresholdNotExcluded
  | alreadyExcluded
  | thresholdStraddlingUnresolved
  | notExcludedByCurrentLimit
  deriving DecidableEq, Repr

/-- Exact closed-interval classifier on lo <= hi against Super-K limit sk. -/
def classifyInterval (sk lo hi : Int) : IntervalClass :=
  if lo = sk ∧ hi = sk then IntervalClass.atThresholdNotExcluded
  else if hi < sk then IntervalClass.alreadyExcluded
  else if lo < sk ∧ sk ≤ hi then IntervalClass.thresholdStraddlingUnresolved
  else IntervalClass.notExcludedByCurrentLimit

/-- Theorem 8: Exhaustive & exact characterization of the 4-class interval partition. -/
theorem thm08_interval_partition_characterization (sk lo hi : Int) (hlo : lo ≤ hi) :
    (classifyInterval sk lo hi = IntervalClass.atThresholdNotExcluded ↔ lo = sk ∧ hi = sk) ∧
    (classifyInterval sk lo hi = IntervalClass.alreadyExcluded ↔ hi < sk) ∧
    (classifyInterval sk lo hi = IntervalClass.thresholdStraddlingUnresolved ↔ lo < sk ∧ sk ≤ hi) ∧
    (classifyInterval sk lo hi = IntervalClass.notExcludedByCurrentLimit ↔
      sk ≤ lo ∧ ¬(lo = sk ∧ hi = sk)) := by
  unfold classifyInterval
  refine ⟨?_, ?_, ?_, ?_⟩
  · split
    · exact ⟨fun _ => ‹_›, fun _ => rfl⟩
    · split
      · constructor; intro h; cases h; intro h; omega
      · split
        · constructor; intro h; cases h; intro h; omega
        · constructor; intro h; cases h; intro h; exact absurd h ‹_›
  · split
    · constructor; intro h; cases h; intro h; omega
    · split
      · exact ⟨fun _ => ‹_›, fun _ => rfl⟩
      · split
        · constructor; intro h; cases h; intro h; omega
        · constructor; intro h; cases h; intro h; omega
  · split
    · constructor; intro h; cases h; intro h; omega
    · split
      · constructor; intro h; cases h; intro h; omega
      · split
        · exact ⟨fun _ => ‹_›, fun _ => rfl⟩
        · constructor; intro h; cases h; intro h; omega
  · split
    · constructor; intro h; cases h; intro h; exact absurd ‹_› h.2
    · split
      · constructor; intro h; cases h; intro h; omega
      · split
        · constructor; intro h; cases h; intro h; omega
        · constructor
          · intro _; refine ⟨by omega, ‹_›⟩
          · intro _; rfl

/-- Theorem 9: Singleton-interval consistency with point classification at Super-K limit. -/
theorem thm09_singleton_interval_point_consistency (sk hk tau : Int) (hord : sk < hk) :
    (classifyInterval sk tau tau = IntervalClass.atThresholdNotExcluded ↔
      classifyPoint sk hk tau = PointClass.atThresholdNotExcluded) ∧
    (classifyInterval sk tau tau = IntervalClass.alreadyExcluded ↔
      classifyPoint sk hk tau = PointClass.excludedNow) ∧
    classifyInterval sk tau tau ≠ IntervalClass.thresholdStraddlingUnresolved := by
  have hp := thm07_point_partition_characterization sk hk tau hord
  have hi := thm08_interval_partition_characterization sk tau tau (Int.le_refl tau)
  refine ⟨?_, ?_, ?_⟩
  · rw [hi.1, hp.2.1]
    exact ⟨fun h => h.1, fun h => ⟨h, h⟩⟩
  · rw [hi.2.1, hp.1]
  · intro h
    have hcontra := hi.2.2.1.mp h
    omega

/-- Theorem 10: Widening a straddling interval preserves THRESHOLD_STRADDLING_UNRESOLVED. -/
theorem thm10_straddling_widening_monotonicity (sk lo1 hi1 lo2 hi2 : Int)
    (h1 : lo1 ≤ hi1) (h2 : lo2 ≤ hi2) (hwLo : lo2 ≤ lo1) (hwHi : hi1 ≤ hi2)
    (hstr : classifyInterval sk lo1 hi1 = IntervalClass.thresholdStraddlingUnresolved) :
    classifyInterval sk lo2 hi2 = IntervalClass.thresholdStraddlingUnresolved := by
  have c1 := (thm08_interval_partition_characterization sk lo1 hi1 h1).2.2.1.mp hstr
  have c2 := (thm08_interval_partition_characterization sk lo2 hi2 h2).2.2.1
  exact c2.mpr ⟨by omega, by omega⟩

/-- Theorem 11: Exact normalization window equivalence (open left, closed right).
    For positive scaled tau and positive integer multiplier f (with denominator d > 0):
    sk * d < f * tau <= hk * d  <->  (f/d)*tau is HYPERK_10YR_FALSIFIABLE. -/
theorem thm11_normalization_window_equivalence (sk hk tau f : Int) (hord : sk < hk) :
    classifyPoint sk hk (f * tau) = PointClass.hyperk10yrFalsifiable ↔
      sk < f * tau ∧ f * tau ≤ hk :=
  (thm07_point_partition_characterization sk hk (f * tau) hord).2.2.1

/-- Theorem 12: E1A-F01 exact binary64 vs exact-integer Super-K offset defect.
    Binary64 2.4e34 lies 1,306,194,456,310,972,416 yr BELOW exact 24 * 10^33,
    causing exact 24 * 10^33 to classify as HYPERK_10YR_FALSIFIABLE instead of
    AT_THRESHOLD_NOT_EXCLUDED, and exact 24 * 10^33 - 1 (strictly below SK!)
    to escape EXCLUDED_NOW. -/
theorem thm12_e1a_f01_binary64_sk_misclassification :
    exactSKYr - float64SKYr = 1306194456310972416 ∧
    classifyPoint float64SKYr float64HK10Yr exactSKYr = PointClass.hyperk10yrFalsifiable ∧
    classifyPoint exactSKYr exactHK10Yr exactSKYr = PointClass.atThresholdNotExcluded ∧
    classifyPoint float64SKYr float64HK10Yr (exactSKYr - 1) = PointClass.hyperk10yrFalsifiable ∧
    classifyPoint exactSKYr exactHK10Yr (exactSKYr - 1) = PointClass.excludedNow := by
  decide

/-- Theorem 13: E1A-F01 exact binary64 vs exact-integer Hyper-K 10-yr offset defect.
    Binary64 7.8e34 lies 3,825,318,549,237,268,480 yr ABOVE exact 78 * 10^33,
    causing exact 78 * 10^33 + 1 (strictly above HK10!) to classify as
    HYPERK_10YR_FALSIFIABLE instead of BEYOND_HYPERK_10YR. -/
theorem thm13_e1a_f01_binary64_hk10_misclassification :
    float64HK10Yr - exactHK10Yr = 3825318549237268480 ∧
    classifyPoint float64SKYr float64HK10Yr (exactHK10Yr + 1) = PointClass.hyperk10yrFalsifiable ∧
    classifyPoint exactSKYr exactHK10Yr (exactHK10Yr + 1) = PointClass.beyondHyperk10yr := by
  decide

/-- Theorem 14: E1A-F02 exact tamper bypass witness (+2e22 yr < 1e-12 * 2.4e34).
    A +2e22 yr shift satisfies |delta| < 10^-12 * 2.4e34 (accepted by rel_tol=1e-12)
    yet flips classification from AT_THRESHOLD_NOT_EXCLUDED to HYPERK_10YR_FALSIFIABLE. -/
theorem thm14_e1a_f02_reltol_tamper_witness :
    let delta : Int := 20000000000000000000000
    delta * 1000000000000 < exactSKYr ∧
    classifyPoint exactSKYr exactHK10Yr (exactSKYr + delta) = PointClass.hyperk10yrFalsifiable ∧
    classifyPoint exactSKYr exactHK10Yr exactSKYr = PointClass.atThresholdNotExcluded := by
  decide

/-- Theorem 15: E1A-F04 exact cross-lane boundary separation at tau = 7.8e34.
    E1a rev 4 / builder gate d6f2f64e uses <= (in-reach = true), while
    E-Matrix AMD-06 uses strict < (in-reach = false). -/
theorem thm15_e1a_vs_ematrix_7p8e34_separation :
    let tau : Int := hk10Scaled
    let e1aInReach : Bool := decide (tau ≤ hk10Scaled)
    let ematrixInReach : Bool := decide (tau < hk10Scaled)
    e1aInReach = true ∧ ematrixInReach = false ∧ e1aInReach ≠ ematrixInReach := by
  decide

/-- 4-class audit verdict type matching frozen design_gate.json. -/
inductive AuditVerdict where
  | confirmedExact
  | confirmedWithMinorNotes
  | amendedWithMajorCorrections
  | amendedWithCriticalCorrections
  deriving DecidableEq, Repr

/-- Audit verdict precedence reducer. -/
def reduceAuditVerdict (nCrit nMaj nMin : Nat) : AuditVerdict :=
  if nCrit > 0 then AuditVerdict.amendedWithCriticalCorrections
  else if nMaj > 0 then AuditVerdict.amendedWithMajorCorrections
  else if nMin > 0 then AuditVerdict.confirmedWithMinorNotes
  else AuditVerdict.confirmedExact

/-- Theorem 16: 4-class audit verdict soundness and exact E1a audit outcome (0, 2, 3). -/
theorem thm16_audit_verdict_soundness :
    reduceAuditVerdict 0 0 0 = AuditVerdict.confirmedExact ∧
    reduceAuditVerdict 0 0 3 = AuditVerdict.confirmedWithMinorNotes ∧
    reduceAuditVerdict 0 2 3 = AuditVerdict.amendedWithMajorCorrections ∧
    reduceAuditVerdict 1 2 3 = AuditVerdict.amendedWithCriticalCorrections := by
  decide

#print axioms thm01_sm_beta_differences_exact
#print axioms thm02_mssm_beta_differences_exact
#print axioms thm03_scaling_crossover_at_38
#print axioms thm04_scale_gain_10yr_exact_bracket
#print axioms thm05_scale_gain_20yr_exact_bracket
#print axioms thm06_incoherent_helicity_noncancellation
#print axioms thm07_point_partition_characterization
#print axioms thm08_interval_partition_characterization
#print axioms thm09_singleton_interval_point_consistency
#print axioms thm10_straddling_widening_monotonicity
#print axioms thm11_normalization_window_equivalence
#print axioms thm12_e1a_f01_binary64_sk_misclassification
#print axioms thm13_e1a_f01_binary64_hk10_misclassification
#print axioms thm14_e1a_f02_reltol_tamper_witness
#print axioms thm15_e1a_vs_ematrix_7p8e34_separation
#print axioms thm16_audit_verdict_soundness

end X25E1aProtonAudit
