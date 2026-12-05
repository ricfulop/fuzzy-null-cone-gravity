import Init

namespace AxionIsoAudit

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hx' : x ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos hx' hx'

-- 1. Isocurvature fraction beta_iso = A_I / (A_s + A_I) < 1 and monotonicity.
theorem beta_iso_lt_one (As Ai : Int) (hAs : As > 0) (_hAi : Ai ≥ 0) :
    Ai < As + Ai := by
  omega

theorem beta_iso_monotone (As A1 A2 : Int) (_hAs : As > 0) (_hA1 : 0 ≤ A1)
    (h12 : A1 ≤ A2) :
    A1 * (As + A2) ≤ A2 * (As + A1) := by
  rw [Int.mul_add, Int.mul_add, Int.mul_comm A1 A2]
  have hmul : A1 * As ≤ A2 * As := Int.mul_le_mul_of_nonneg_right h12 (by omega)
  omega

-- 2. Exact algebraic inversion equivalence: A_I / (A_s + A_I) <= b_n / b_d iff A_I (b_d - b_n) <= A_s b_n.
theorem beta_iso_inversion_iff (As Ai bn bd : Int)
    (_hAs : As > 0) (_hAi : Ai ≥ 0) (_hbn : 0 ≤ bn) (_hbd : bn < bd) :
    (Ai * bd ≤ bn * (As + Ai) ↔ Ai * (bd - bn) ≤ As * bn) := by
  rw [Int.mul_sub, Int.mul_add, Int.mul_comm bn As, Int.mul_comm bn Ai]
  constructor <;> intro h <;> omega

theorem beta_iso_strict_inversion_iff (As Ai bn bd : Int)
    (_hAs : As > 0) (_hAi : Ai ≥ 0) (_hbn : 0 ≤ bn) (_hbd : bn < bd) :
    (Ai * bd < bn * (As + Ai) ↔ Ai * (bd - bn) < As * bn) := by
  rw [Int.mul_sub, Int.mul_add, Int.mul_comm bn As, Int.mul_comm bn Ai]
  constructor <;> intro h <;> omega

-- 3. Non-Gaussian harmonic misalignment saturation vs linearized breakdown.
-- Exact normalized variance is 2 * s^2 * (2 * t^2 + s^2) / (t^2 + s^2)^2 <= 2.
private theorem harmonic_expansion (a b : Int) :
    2 * b * (2 * a + b) + 2 * (a * a) = 2 * (a + b) * (a + b) := by
  have lhs_eq : 2 * b * (2 * a + b) = 4 * (a * b) + 2 * (b * b) := by
    rw [Int.mul_assoc, Int.mul_add]
    have hba : b * (2 * a) = 2 * (a * b) := by
      rw [Int.mul_comm b (2 * a), Int.mul_assoc, Int.mul_comm a b]
    rw [hba, Int.mul_add, ← Int.mul_assoc 2 2 (a * b)]
    omega
  have rhs_eq : 2 * (a + b) * (a + b) = 2 * (a * a) + 4 * (a * b) + 2 * (b * b) := by
    have sq : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm b a]
      omega
    rw [Int.mul_assoc, sq, Int.mul_add, Int.mul_add, ← Int.mul_assoc 2 2 (a * b)]
    omega
  rw [lhs_eq, rhs_eq]
  omega

theorem harmonic_exact_saturation_le_two (t s : Int) :
    2 * (s * s) * (2 * (t * t) + s * s) ≤ 2 * (t * t + s * s) * (t * t + s * s) := by
  have ht4 : 0 ≤ (t * t) * (t * t) := int_sq_nonneg (t * t)
  have hexp := harmonic_expansion (t * t) (s * s)
  omega

theorem harmonic_exact_saturation_lt_two (t s : Int) (ht : t ≠ 0) :
    2 * (s * s) * (2 * (t * t) + s * s) < 2 * (t * t + s * s) * (t * t + s * s) := by
  have ht2_ne : t * t ≠ 0 := Int.mul_ne_zero ht ht
  have ht4_pos : 0 < (t * t) * (t * t) := by
    have hnn := int_sq_nonneg (t * t)
    have hne := Int.mul_ne_zero ht2_ne ht2_ne
    omega
  have hexp := harmonic_expansion (t * t) (s * s)
  omega

theorem linearized_exceeds_exact_ceiling (t s : Int) (_ht : t > 0)
    (h_big : 2 * (s * s) > t * t) :
    4 * (s * s) > 2 * (t * t) := by
  omega

-- 4. Certified rational enclosures assuming verified pi in [314159265/10^8, 314159266/10^8].
def piLo : Nat := 314159265
def piHi : Nat := 314159266

-- H_*(r=0.036) in [4.7032139e13, 4.7032140e13] GeV at M_Pl=2.435e18, A_s=2.1e-9.
theorem h_r_enclosure_lo :
    (47032139 : Nat) ^ 2 * (10 : Nat) ^ 11 < piLo ^ 2 * 2435 ^ 2 * 378 := by
  decide

theorem h_r_enclosure_hi :
    piHi ^ 2 * 2435 ^ 2 * 378 < (47032140 : Nat) ^ 2 * (10 : Nat) ^ 11 := by
  decide

-- H_ceil(beta_max=0.0245) in [22815444, 22815445] GeV at f_I=1e12, F_a=1, D=2, A_s=2.1e-9.
theorem h_ceil_enclosure_lo :
    (22815444 : Nat) ^ 2 * 1951 * 100 < piLo ^ 2 * 1029 := by
  decide

theorem h_ceil_enclosure_hi :
    piHi ^ 2 * 1029 < (22815445 : Nat) ^ 2 * 1951 * 100 := by
  decide

-- 5. Strict conservative interval classifier (sending boundary equality hi == thr to undecided).
inductive StrictClass where
  | excluded
  | survives
  | undecided
  deriving DecidableEq, Repr

def classifyStrict (lo hi thr : Int) : StrictClass :=
  if lo ≤ hi then
    if thr < lo then StrictClass.excluded
    else if hi < thr then StrictClass.survives
    else StrictClass.undecided
  else StrictClass.undecided

theorem strict_boundary_eq_is_undecided (lo thr : Int) (hle : lo ≤ thr) :
    classifyStrict lo thr thr = StrictClass.undecided := by
  unfold classifyStrict
  simp only [hle, ↓reduceIte]
  have h1 : ¬ (thr < lo) := by omega
  have h2 : ¬ (thr < thr) := by omega
  simp only [h1, h2, ↓reduceIte]

theorem strict_interval_classifier_sound (lo hi thr x : Int)
    (hx_lo : lo ≤ x) (hx_hi : x ≤ hi) :
    (classifyStrict lo hi thr = StrictClass.excluded → thr < x) ∧
    (classifyStrict lo hi thr = StrictClass.survives → x < thr) := by
  unfold classifyStrict
  have hle : lo ≤ hi := by omega
  simp only [hle, ↓reduceIte]
  constructor
  · intro h
    by_cases htl : thr < lo
    · omega
    · simp only [htl, ↓reduceIte] at h
      by_cases hht : hi < thr
      · simp [hht] at h
      · simp [hht] at h
  · intro h
    by_cases htl : thr < lo
    · simp [htl] at h
    · simp only [htl, ↓reduceIte] at h
      by_cases hht : hi < thr
      · omega
      · simp [hht] at h

theorem strict_interval_classifier_monotone (lo1 hi1 lo2 hi2 thr : Int)
    (h1 : lo1 ≤ hi1) (hlo : lo2 ≤ lo1) (hhi : hi1 ≤ hi2) :
    (classifyStrict lo2 hi2 thr = StrictClass.excluded →
      classifyStrict lo1 hi1 thr = StrictClass.excluded) ∧
    (classifyStrict lo2 hi2 thr = StrictClass.survives →
      classifyStrict lo1 hi1 thr = StrictClass.survives) := by
  unfold classifyStrict
  have h2 : lo2 ≤ hi2 := by omega
  simp only [h1, h2, ↓reduceIte]
  constructor
  · intro h
    by_cases htl2 : thr < lo2
    · have htl1 : thr < lo1 := by omega
      simp [htl1]
    · simp only [htl2, ↓reduceIte] at h
      by_cases hht2 : hi2 < thr <;> simp [hht2] at h
  · intro h
    by_cases htl2 : thr < lo2
    · simp [htl2] at h
    · simp only [htl2, ↓reduceIte] at h
      by_cases hht2 : hi2 < thr
      · have hht1 : hi1 < thr := by omega
        by_cases htl1 : thr < lo1
        · omega
        · simp [htl1, hht1]
      · simp [hht2] at h

-- 6. Audit verdict reducer soundness & 5-class reachability.
inductive ProbeGrade where
  | verifiedPass
  | confirmedWithCorrections
  | majorDefect
  | criticalDefect
  | openProbe
  deriving DecidableEq, Repr

inductive AuditVerdict where
  | confirmed
  | confirmedWithCorrections
  | amended
  | hold
  | refuted
  deriving DecidableEq, Repr

def hasGrade (g : ProbeGrade) (gs : List ProbeGrade) : Bool :=
  gs.any (fun x => decide (x = g))

def reduceVerdict (gs : List ProbeGrade) : AuditVerdict :=
  if hasGrade ProbeGrade.criticalDefect gs then AuditVerdict.refuted
  else if hasGrade ProbeGrade.openProbe gs then AuditVerdict.hold
  else if hasGrade ProbeGrade.majorDefect gs then AuditVerdict.amended
  else if hasGrade ProbeGrade.confirmedWithCorrections gs then AuditVerdict.confirmedWithCorrections
  else AuditVerdict.confirmed

theorem critical_dominates (gs : List ProbeGrade)
    (hc : ProbeGrade.criticalDefect ∈ gs) :
    reduceVerdict gs = AuditVerdict.refuted := by
  unfold reduceVerdict hasGrade
  have ha : gs.any (fun x => decide (x = ProbeGrade.criticalDefect)) = true := by
    rw [List.any_eq_true]
    exact ⟨ProbeGrade.criticalDefect, hc, by decide⟩
  simp [ha]

theorem audit_verdict_reachable :
    reduceVerdict [ProbeGrade.verifiedPass, ProbeGrade.verifiedPass] = AuditVerdict.confirmed ∧
    reduceVerdict [ProbeGrade.confirmedWithCorrections, ProbeGrade.verifiedPass] = AuditVerdict.confirmedWithCorrections ∧
    reduceVerdict [ProbeGrade.majorDefect, ProbeGrade.verifiedPass] = AuditVerdict.amended ∧
    reduceVerdict [ProbeGrade.openProbe, ProbeGrade.majorDefect] = AuditVerdict.hold ∧
    reduceVerdict [ProbeGrade.criticalDefect, ProbeGrade.openProbe] = AuditVerdict.refuted := by
  decide

#print axioms beta_iso_lt_one
#print axioms beta_iso_monotone
#print axioms beta_iso_inversion_iff
#print axioms beta_iso_strict_inversion_iff
#print axioms harmonic_exact_saturation_le_two
#print axioms harmonic_exact_saturation_lt_two
#print axioms linearized_exceeds_exact_ceiling
#print axioms h_r_enclosure_lo
#print axioms h_r_enclosure_hi
#print axioms h_ceil_enclosure_lo
#print axioms h_ceil_enclosure_hi
#print axioms strict_boundary_eq_is_undecided
#print axioms strict_interval_classifier_sound
#print axioms strict_interval_classifier_monotone
#print axioms critical_dominates
#print axioms audit_verdict_reachable

end AxionIsoAudit
