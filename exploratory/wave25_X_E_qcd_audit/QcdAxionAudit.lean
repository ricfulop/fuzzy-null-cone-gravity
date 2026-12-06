/-
  Wave 25 X-E-QCD Pre-Sweep Audit — Pure-Init Lean 4.36.0 Certification.
  Zero external dependencies, zero warnings, standard kernel axioms only.
-/

namespace Wave25XEQcdAudit

-- ============================================================================
-- Group 1: arXiv:2606.11312v2 Fiducials, Exponent Coupling & Hilltop Conditioning
-- ============================================================================

/-- Theorem 1: Exact rational enclosure of Omega_DM = 0.1194 / 0.6737^2 = 11940000 / 45387169. -/
theorem omega_dm_fiducial_bounds :
    6737 * 6737 = 45387169 ∧
    2630699 * 45387169 < 11940000 * 10000000 ∧
    11940000 * 10000000 < 2630700 * 45387169 := by
  decide

/-- Theorem 2: Exact reduced ratio beta_max / (1 - beta_max) = 49 / 1951 for beta_max = 0.0245. -/
theorem beta_iso_threshold_ratio_exact :
    10000 - 245 = 9755 ∧
    245 = 5 * 49 ∧
    9755 = 5 * 1951 ∧
    21 * 49 = 1029 ∧
    1029 * 1000000 < 527422 * 1951 ∧
    527421 * 1951 < 1029 * 1000000 := by
  decide

/-- Theorem 3: Analytic derivative prefactor 2*(7/6) = 7/3 exact at frozen exponent, but breaks at 3/2 (Q3-F1). -/
theorem anharmonic_derivative_factor_exact :
    2 * 7 * 3 = 7 * 6 ∧ (2 * 3 * 3 : Nat) ≠ 7 * 2 := by
  decide

/-- Theorem 4: Hilltop conditioning amplification at f_a=1e10 GeV (Q3-F0):
    delta = pi - theta <= 4.6e-6 and err_theta >= 2.22e-15 forces err_theta / delta > 1e-11. -/
theorem hilltop_condition_number_amplification :
    222 * 100000000000 > 46 * 10000000000 ∧
    222 * 10000000000 > 46 * 48000000000 := by
  decide

-- ============================================================================
-- Group 2: Monotonicity of beta_iso(A_I) = A_I / (A_s + A_I) & Threshold Inversion
-- ============================================================================

/-- Theorem 5: Strict monotonicity of beta_iso(A_I) = A_I / (A_s + A_I) in cleared integers. -/
theorem beta_iso_strictly_monotone (a1 a2 s : Nat) (hs : 0 < s) (h : a1 < a2) :
    a1 * (s + a2) < a2 * (s + a1) := by
  have hmul : a1 * s < a2 * s := Nat.mul_lt_mul_of_pos_right h hs
  have h1 : a1 * (s + a2) = a1 * s + a1 * a2 := Nat.mul_add a1 s a2
  have h2 : a2 * (s + a1) = a2 * s + a2 * a1 := Nat.mul_add a2 s a1
  have hc : a2 * a1 = a1 * a2 := Nat.mul_comm a2 a1
  omega

/-- Theorem 6: For any positive A_s, beta_iso = A_I / (A_s + A_I) < 1 strictly. -/
theorem beta_iso_strictly_below_one (a s : Nat) (hs : 0 < s) : a < s + a := by
  omega

/-- Theorem 7: Exact threshold equivalence A_I/(A_s + A_I) < p/q <-> A_I*(q - p) < p*A_s. -/
theorem beta_iso_threshold_equivalence (a s p q : Nat) (hpq : p < q) :
    a * q < p * (s + a) ↔ a * (q - p) < p * s := by
  have hsplit : q = (q - p) + p := by omega
  have h1 : a * q = a * (q - p) + a * p := by
    conv => lhs; rw [hsplit]
    exact Nat.mul_add a (q - p) p
  have h2 : p * (s + a) = p * s + p * a := Nat.mul_add p s a
  have hc : p * a = a * p := Nat.mul_comm p a
  omega

/-- Theorem 8: Strict monotonicity of tensor-to-scalar ratio r proportional to H_I^2. -/
theorem tensor_ratio_monotone_in_H (h1 h2 : Nat) (h : h1 < h2) : h1 * h1 < h2 * h2 := by
  have hm1 : h1 * h1 ≤ h1 * h2 := Nat.mul_le_mul_left h1 (Nat.le_of_lt h)
  have hm2 : h1 * h2 < h2 * h2 := Nat.mul_lt_mul_of_pos_right h (by omega)
  omega

-- ============================================================================
-- Group 3: Exact Harmonic vs Linear Isocurvature Variance (X-E-AxionIso F01)
-- ============================================================================

/-- Theorem 9: Exact algebraic gap identity 4 s^2 (1 + s^2)^2 = 2 s^2 (2 + s^2) + 2 s^4 (3 + 2 s^2). -/
theorem harmonic_vs_linear_gap_identity (s : Nat) :
    4 * (s * s) * ((1 + s * s) * (1 + s * s)) =
      2 * (s * s) * (2 + s * s) + 2 * (s * s * (s * s)) * (3 + 2 * (s * s)) := by
  generalize s * s = u
  have h1 : (1 + u) * (1 + u) = 1 + 2 * u + u * u := by
    simp [Nat.add_mul, Nat.mul_add, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
    omega
  rw [h1]
  have h2 : 4 * u * (1 + 2 * u + u * u) = 4 * u + 8 * (u * u) + 4 * (u * (u * u)) := by
    rw [Nat.mul_add, Nat.mul_add, Nat.mul_one]
    have a1 : 4 * u * (2 * u) = 8 * (u * u) := by
      have : 4 * u * (2 * u) = (4 * 2) * (u * u) := by
        simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
      rw [this]
    have a2 : 4 * u * (u * u) = 4 * (u * (u * u)) := Nat.mul_assoc 4 u (u * u)
    rw [a1, a2]
  have h3 : 2 * u * (2 + u) = 4 * u + 2 * (u * u) := by
    rw [Nat.mul_add]
    have b1 : 2 * u * 2 = 4 * u := by omega
    have b2 : 2 * u * u = 2 * (u * u) := Nat.mul_assoc 2 u u
    rw [b1, b2]
  have h4 : 2 * (u * u) * (3 + 2 * u) = 6 * (u * u) + 4 * (u * (u * u)) := by
    rw [Nat.mul_add]
    have c1 : 2 * (u * u) * 3 = 6 * (u * u) := by omega
    have c2 : 2 * (u * u) * (2 * u) = 4 * (u * (u * u)) := by
      have : 2 * (u * u) * (2 * u) = (2 * 2) * (u * (u * u)) := by
        simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
      rw [this]
    rw [c1, c2]
  rw [h2, h3, h4]
  omega

/-- Theorem 10: For every s > 0, exact harmonic variance is strictly below linear Taylor variance 4 s^2. -/
theorem harmonic_strictly_below_linear_for_pos_s (s : Nat) (hs : 0 < s) :
    2 * (s * s) * (2 + s * s) < 4 * (s * s) * ((1 + s * s) * (1 + s * s)) := by
  rw [harmonic_vs_linear_gap_identity s]
  have hu : 0 < s * s := Nat.mul_pos hs hs
  have hu2 : 0 < s * s * (s * s) := Nat.mul_pos hu hu
  have hterm : 0 < 2 * (s * s * (s * s)) * (3 + 2 * (s * s)) := by
    have hpos1 : 0 < 2 * (s * s * (s * s)) := by omega
    have hpos2 : 0 < 3 + 2 * (s * s) := by omega
    exact Nat.mul_pos hpos1 hpos2
  omega

/-- Theorem 11: Exact harmonic variance 2 s^2 (2 + s^2) / (1 + s^2)^2 is strictly < 2 for ALL s. -/
theorem harmonic_variance_strictly_bounded_by_two (s : Nat) :
    2 * (s * s) * (2 + s * s) < 2 * ((1 + s * s) * (1 + s * s)) := by
  generalize s * s = u
  have h1 : (1 + u) * (1 + u) = 1 + 2 * u + u * u := by
    simp [Nat.add_mul, Nat.mul_add, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
    omega
  have h2 : 2 * u * (2 + u) = 4 * u + 2 * (u * u) := by
    rw [Nat.mul_add]
    have b1 : 2 * u * 2 = 4 * u := by omega
    have b2 : 2 * u * u = 2 * (u * u) := Nat.mul_assoc 2 u u
    rw [b1, b2]
  rw [h1, h2]
  omega

/-- Theorem 12: On the CDI ceiling (s <= 3.64e-6), relative gap (3/2) s^2 < 2.0e-11 (matching 1.98e-11). -/
theorem harmonic_cdi_ceiling_gap_small :
    3 * (364 * 364) < 2 * 200000 := by
  decide

-- ============================================================================
-- Group 4: Strict CDI Boundary Policy (D13) & PQ Ceiling Precedence
-- ============================================================================

inductive QcdVerdict where
  | conditionalSurvives
  | excludedByCdi
  | pqRestored
  | undetermined
  | invalid
  deriving DecidableEq

/-- Scaled integer strict-boundary CDI classifier: |b - bmax| <= tol -> undetermined (D13). -/
def classifyCdiScaled (b bmax tol : Nat) : QcdVerdict :=
  if b + tol < bmax then
    .conditionalSurvives
  else if b > bmax + tol then
    .excludedByCdi
  else
    .undetermined

/-- Theorem 13: Exact boundary contact b = bmax MUST return undetermined under D13. -/
theorem d13_exact_contact_undetermined (bmax tol : Nat) :
    classifyCdiScaled bmax bmax tol = .undetermined := by
  have h1 : ¬ (bmax + tol < bmax) := by omega
  simp [classifyCdiScaled, h1]

/-- Theorem 14: Any point within +-tol of bmax (either side) MUST return undetermined under D13. -/
theorem d13_within_tol_undetermined (b bmax tol : Nat)
    (hlo : bmax ≤ b + tol) (hhi : b ≤ bmax + tol) :
    classifyCdiScaled b bmax tol = .undetermined := by
  have h1 : ¬ (b + tol < bmax) := by omega
  have h2 : ¬ (b > bmax + tol) := by omega
  simp [classifyCdiScaled, h1, h2]

/-- Theorem 15: Strict survival (b + tol < bmax) and strict exclusion (b > bmax + tol) are disjoint. -/
theorem d13_strict_survives_and_excluded_disjoint (b bmax tol : Nat) :
    (b + tol < bmax → classifyCdiScaled b bmax tol = .conditionalSurvives) ∧
    (b > bmax + tol → classifyCdiScaled b bmax tol = .excludedByCdi) := by
  constructor
  · intro h
    simp [classifyCdiScaled, h]
  · intro h
    have hnot : ¬ (b + tol < bmax) := by omega
    simp [classifyCdiScaled, hnot, h]

/-- Theorem 16: Active Hubble ceiling equals H_iso whenever H_iso < H_PQ (0/564 PQ-limited rows). -/
theorem pq_ceiling_active_selection (hIso hPq : Nat) (hlt : hIso < hPq) :
    min hIso hPq = hIso ∧ ¬ (hPq ≤ hIso) := by
  omega

-- ============================================================================
-- Group 5: Fail-Closed X-E-QCD Audit Verdict Reducer Soundness
-- ============================================================================

inductive ProbeGrade where
  | verifiedPass
  | passWithAmendments
  | blockerDefect
  | openProbe
  deriving DecidableEq

inductive OverallVerdict where
  | verifiedSweepReady
  | confirmedWithAmendments
  | holdPresweepFixesRequired
  | auditIncomplete
  deriving DecidableEq

def hasGrade (target : ProbeGrade) (g1 g2 g3 g4 g5 : ProbeGrade) : Bool :=
  (g1 == target) || (g2 == target) || (g3 == target) || (g4 == target) || (g5 == target)

def reduceVerdict (g1 g2 g3 g4 g5 : ProbeGrade) : OverallVerdict :=
  if hasGrade .blockerDefect g1 g2 g3 g4 g5 then
    .holdPresweepFixesRequired
  else if hasGrade .openProbe g1 g2 g3 g4 g5 then
    .auditIncomplete
  else if hasGrade .passWithAmendments g1 g2 g3 g4 g5 then
    .confirmedWithAmendments
  else
    .verifiedSweepReady

/-- Theorem 17: All five probes VERIFIED_PASS yields VERIFIED_SWEEP_READY. -/
theorem audit_all_pass_sweep_ready :
    reduceVerdict .verifiedPass .verifiedPass .verifiedPass .verifiedPass .verifiedPass =
      .verifiedSweepReady := by
  decide

/-- Theorem 18: Any single BLOCKER_DEFECT forces HOLD_PRESWEEP_FIXES_REQUIRED regardless of other probes. -/
theorem audit_any_blocker_holds (g1 g2 g3 g4 g5 : ProbeGrade)
    (hb : g1 = .blockerDefect ∨ g2 = .blockerDefect ∨ g3 = .blockerDefect ∨
          g4 = .blockerDefect ∨ g5 = .blockerDefect) :
    reduceVerdict g1 g2 g3 g4 g5 = .holdPresweepFixesRequired := by
  cases g1 <;> cases g2 <;> cases g3 <;> cases g4 <;> cases g5 <;> simp [reduceVerdict, hasGrade] at hb ⊢

/-- Theorem 19: VERIFIED_SWEEP_READY holds if and only if every single probe is VERIFIED_PASS. -/
theorem audit_sweep_ready_iff_all_pass (g1 g2 g3 g4 g5 : ProbeGrade) :
    reduceVerdict g1 g2 g3 g4 g5 = .verifiedSweepReady ↔
      (g1 = .verifiedPass ∧ g2 = .verifiedPass ∧ g3 = .verifiedPass ∧
       g4 = .verifiedPass ∧ g5 = .verifiedPass) := by
  cases g1 <;> cases g2 <;> cases g3 <;> cases g4 <;> cases g5 <;> decide

/-- Theorem 20: Observed 0b6a2d4 grades (Q1-Q3 BLOCKER, Q4-Q5 PASS) yield HOLD_PRESWEEP_FIXES_REQUIRED. -/
theorem audit_observed_0b6a2d4_holds :
    reduceVerdict .blockerDefect .blockerDefect .blockerDefect .verifiedPass .verifiedPass =
      .holdPresweepFixesRequired := by
  decide

-- Axiom audit prints
#print axioms omega_dm_fiducial_bounds
#print axioms beta_iso_threshold_ratio_exact
#print axioms anharmonic_derivative_factor_exact
#print axioms hilltop_condition_number_amplification
#print axioms beta_iso_strictly_monotone
#print axioms beta_iso_strictly_below_one
#print axioms beta_iso_threshold_equivalence
#print axioms tensor_ratio_monotone_in_H
#print axioms harmonic_vs_linear_gap_identity
#print axioms harmonic_strictly_below_linear_for_pos_s
#print axioms harmonic_variance_strictly_bounded_by_two
#print axioms harmonic_cdi_ceiling_gap_small
#print axioms d13_exact_contact_undetermined
#print axioms d13_within_tol_undetermined
#print axioms d13_strict_survives_and_excluded_disjoint
#print axioms pq_ceiling_active_selection
#print axioms audit_all_pass_sweep_ready
#print axioms audit_any_blocker_holds
#print axioms audit_sweep_ready_iff_all_pass
#print axioms audit_observed_0b6a2d4_holds

end Wave25XEQcdAudit
