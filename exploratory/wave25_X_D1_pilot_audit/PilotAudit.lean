/-
  Wave 25 X-D1-Pilot Pre-Launch Audit — Pure-Init Lean 4.36.0 Certification.
  Zero external dependencies, zero warnings, standard kernel axioms only.
-/

namespace Wave25XD1PilotAudit

/-- Exact Gaussian integer pair (re, im) for complex quadrupole controls. -/
structure GInt where
  re : Int
  im : Int
  deriving DecidableEq

def GInt.add (x y : GInt) : GInt := ⟨x.re + y.re, x.im + y.im⟩
def GInt.sub (x y : GInt) : GInt := ⟨x.re - y.re, x.im - y.im⟩
def GInt.mul (x y : GInt) : GInt :=
  ⟨x.re * y.re - x.im * y.im, x.re * y.im + x.im * y.re⟩
def GInt.smul (k : Int) (x : GInt) : GInt := ⟨k * x.re, k * x.im⟩

-- ============================================================================
-- Group 1: Massless D=10 SU(N) IKKT Radial Scaling & Ward Arithmetic
-- ============================================================================

def suDim (n : Nat) : Nat := n * n - 1
def fermionDim (n : Nat) : Nat := 16 * suDim n
def pfaffianDegree (n : Nat) : Nat := 8 * suDim n
def wardTarget (n : Nat) : Nat := 18 * suDim n

/-- Theorem 1: SU(4) dimensions and exact Ward identity target 270. -/
theorem su4_dimensions_and_ward :
    suDim 4 = 15 ∧ fermionDim 4 = 240 ∧ pfaffianDegree 4 = 120 ∧ wardTarget 4 = 270 := by
  decide

/-- Theorem 2: SU(5) dimensions, Gamma shape 108, and exact Ward target 432. -/
theorem su5_dimensions_and_ward :
    suDim 5 = 24 ∧ fermionDim 5 = 384 ∧ pfaffianDegree 5 = 192 ∧
    wardTarget 5 = 432 ∧ 4 * 108 = wardTarget 5 := by
  decide

/-- Theorem 3: Exact radial measure exponent 10*d + 8*d = 18*d for all d. -/
theorem radial_exponent_identity (d : Nat) :
    10 * d + 8 * d = 18 * d ∧ 4 * (18 * d) = 72 * d := by
  omega

/-- Theorem 4: Hardcoded N=5/10 divisors cancel at p=0 for N=4 (5*8 = 4*10) but distort N!=5 (5 != 4). -/
theorem sidecar_n4_hardcoded_p0_cancel_and_p_distortion :
    5 * (2 * 4) = 4 * 10 ∧ (5 : Nat) ≠ 4 := by
  decide

-- ============================================================================
-- Group 2: Odd-Block Truncation & Block Qualification Algebra (P1-F3)
-- ============================================================================

/-- Theorem 5: Truncating an odd block count (2k+1)*B to multiples of 2*B drops exactly B rows. -/
theorem odd_block_truncation_drops_full_block (B k : Nat) (hB : 0 < B) :
    ((2 * k + 1) * B) / (2 * B) * (2 * B) + B = (2 * k + 1) * B := by
  have h1 : (2 * k + 1) * B = k * (2 * B) + B := by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm 2 k, Nat.mul_assoc]
  rw [h1]
  have h2 : (k * (2 * B) + B) / (2 * B) = k := by
    have hpos : 0 < 2 * B := by omega
    rw [Nat.mul_comm k (2 * B), Nat.mul_add_div hpos]
    have hlt : B < 2 * B := by omega
    rw [Nat.div_eq_of_lt hlt]
    omega
  rw [h2]

/-- Theorem 6: Concrete P1-F3 witness (n_post=450, B=50): qualifies (450 >= 400), 9 blocks vs 8. -/
theorem odd_block_concrete_9_vs_8 :
    450 / 50 = 9 ∧ (450 / 100) * 100 = 400 ∧ 400 < 450 ∧ 450 ≥ 8 * 50 := by
  decide

/-- Theorem 7: Exact rational mean shift in P1-F3 (9-block 97/180 vs 8-block 1/2, shift +7/180). -/
theorem odd_block_mean_shift_exact :
    8 * 50 * 50 + 50 * 85 = 24250 ∧
    24250 * 180 = 97 * 45000 ∧
    8 * 50 * 50 * 2 = 40000 ∧
    97 * 2 - 180 = 14 ∧
    (97 * 2 : Nat) ≠ 180 := by
  decide

-- ============================================================================
-- Group 3: Ledger Double-Counting & Non-Monotone Memory Guard (P2-F1, P2-F2)
-- ============================================================================

/-- Theorem 8: Adding chunk_cpu twice strictly over-reports ledger CPU for any positive chunk. -/
theorem progress_ledger_double_counts (used chunk : Nat) (h : 0 < chunk) :
    (used + chunk) + chunk = used + 2 * chunk ∧ (used + chunk) + chunk > used + chunk := by
  omega

/-- Theorem 9: Non-monotone Guard.record_peak shrinks estimate whenever 3*peak < 2*initial. -/
theorem memory_guard_non_monotone_shrink (initEst peak : Nat) (h : 3 * peak < 2 * initEst) :
    (3 * peak) / 2 < initEst := by
  omega

/-- Theorem 10: Concrete P2-F2 bypass witness (init=1500 MB, peak=120 MB, avail=1000 MB). -/
theorem memory_guard_concrete_120mb_bypass :
    1000 < 2 * 1500 ∧ (3 * 120) / 2 = 180 ∧ 1000 ≥ 2 * 180 := by
  decide

-- ============================================================================
-- Group 4: D4c Complex Controls, Additivity Loss & 2/3 Phase-Variance Bound
-- ============================================================================

/-- Theorem 11: Nickel two-block control (#153/#164) gives exact C = 1/4 in cleared Gaussian integers.
    D = 1 + i, U_+ = -H, U_- = +H => 2*M = i, 2*tr(U_- U_+) = -1.
    Then 2*M*D - 2*tr = (-1 + i) - (-1) = i, and 4*(2*M*D - 2*tr) = 2*D^2 = 4i (so C = 1/4). -/
theorem nickel_control_two_block_exact_quarter :
    let D : GInt := ⟨1, 1⟩
    let twoM : GInt := ⟨0, 1⟩
    let twoTr : GInt := ⟨-1, 0⟩
    let lhs := GInt.smul 4 (GInt.sub (GInt.mul twoM D) twoTr)
    let rhs := GInt.smul 2 (GInt.mul D D)
    GInt.mul D D = ⟨0, 2⟩ ∧ lhs = rhs := by
  decide

/-- Theorem 12: Nickel #700 supplemental two-block fixture: exact pooled C = -3/8 vs dropped C = 0.
    Pooled D = 2, 2*M = -1, 2*tr(U_- U_+) = 1 => 4*(2*M*D - 2*tr) = -3 * D^2 (C = -3/8).
    Dropping Block 1 leaves M_drop = 0, tr_drop = 0 => C_drop = 0 != -3/8. -/
theorem nickel_700_zero_block_exact_minus_three_eighths :
    let D : Int := 2
    let twoM : Int := -1
    let twoTr : Int := 1
    4 * (twoM * D - twoTr) = -3 * (D * D) ∧
    (0 : Int) ≠ -3 * (D * D) := by
  decide

/-- Theorem 13: Exact cancellation identities for opposite phases and cube roots of unity. -/
theorem zero_denominator_phase_cancellation :
    (1 : Int) + (-1) = 0 ∧ (2 : Int) + (-1) + (-1) = 0 ∧ (0 : Int) + 1 + (-1) = 0 := by
  decide

/-- Theorem 14: Exact 2/3 traceless quadrupole bound for any non-negative spectrum l1, l2, l3:
    3*(l1^2 + l2^2 + l3^2) - (l1 + l2 + l3)^2 <= 2*(l1 + l2 + l3)^2. -/
theorem nickel_611_traceless_two_thirds_bound (l1 l2 l3 : Nat) :
    3 * (l1 * l1 + l2 * l2 + l3 * l3) ≤ 3 * ((l1 + l2 + l3) * (l1 + l2 + l3)) := by
  have hcross : 0 ≤ 2 * (l1 * l2 + l2 * l3 + l3 * l1) := Nat.zero_le _
  have hexp : (l1 + l2 + l3) * (l1 + l2 + l3) =
      (l1 * l1 + l2 * l2 + l3 * l3) + 2 * (l1 * l2 + l2 * l3 + l3 * l1) := by
    have h1 : (l1 + l2 + l3) * (l1 + l2 + l3) =
        l1 * l1 + l2 * l2 + l3 * l3 + l1 * l2 + l2 * l1 + l1 * l3 + l3 * l1 + l2 * l3 + l3 * l2 := by
      simp [Nat.add_mul, Nat.mul_add, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
    rw [h1]
    have c1 : l2 * l1 = l1 * l2 := Nat.mul_comm l2 l1
    have c2 : l3 * l1 = l1 * l3 := Nat.mul_comm l3 l1
    have c3 : l3 * l2 = l2 * l3 := Nat.mul_comm l3 l2
    omega
  omega

/-- Theorem 15: Tolerance-adjusted phase-variance bound (2/3)*(1 + 10^-8)^2 numerator arithmetic (#611). -/
theorem nickel_611_tolerance_ceiling_exact :
    let scale : Nat := 100000000
    2 * ((scale + 1) * (scale + 1)) = 20000000400000002 ∧
    2 * (scale * scale) < 2 * ((scale + 1) * (scale + 1)) := by
  decide

-- ============================================================================
-- Group 5: Fail-Closed Audit Verdict Reducer Soundness
-- ============================================================================

inductive ProbeGrade where
  | verifiedPass
  | passWithAmendments
  | blockerDefect
  | openProbe
  deriving DecidableEq

inductive OverallVerdict where
  | verifiedLaunchReady
  | confirmedWithAmendments
  | holdPrelaunchFixesRequired
  | auditIncomplete
  deriving DecidableEq

def hasGrade (target : ProbeGrade) (g1 g2 g3 g4 g5 : ProbeGrade) : Bool :=
  (g1 == target) || (g2 == target) || (g3 == target) || (g4 == target) || (g5 == target)

def reduceVerdict (g1 g2 g3 g4 g5 : ProbeGrade) : OverallVerdict :=
  if hasGrade .blockerDefect g1 g2 g3 g4 g5 then
    .holdPrelaunchFixesRequired
  else if hasGrade .openProbe g1 g2 g3 g4 g5 then
    .auditIncomplete
  else if hasGrade .passWithAmendments g1 g2 g3 g4 g5 then
    .confirmedWithAmendments
  else
    .verifiedLaunchReady

/-- Theorem 16: All five probes VERIFIED_PASS yields VERIFIED_LAUNCH_READY. -/
theorem verdict_all_pass_ready :
    reduceVerdict .verifiedPass .verifiedPass .verifiedPass .verifiedPass .verifiedPass =
      .verifiedLaunchReady := by
  decide

/-- Theorem 17: Any single BLOCKER_DEFECT forces HOLD_PRELAUNCH_FIXES_REQUIRED regardless of other probes. -/
theorem verdict_any_blocker_holds (g1 g2 g3 g4 g5 : ProbeGrade)
    (hb : g1 = .blockerDefect ∨ g2 = .blockerDefect ∨ g3 = .blockerDefect ∨
          g4 = .blockerDefect ∨ g5 = .blockerDefect) :
    reduceVerdict g1 g2 g3 g4 g5 = .holdPrelaunchFixesRequired := by
  cases g1 <;> cases g2 <;> cases g3 <;> cases g4 <;> cases g5 <;> simp [reduceVerdict, hasGrade] at hb ⊢

/-- Theorem 18: VERIFIED_LAUNCH_READY holds if and only if every single probe is VERIFIED_PASS. -/
theorem verdict_ready_iff_all_pass (g1 g2 g3 g4 g5 : ProbeGrade) :
    reduceVerdict g1 g2 g3 g4 g5 = .verifiedLaunchReady ↔
      (g1 = .verifiedPass ∧ g2 = .verifiedPass ∧ g3 = .verifiedPass ∧
       g4 = .verifiedPass ∧ g5 = .verifiedPass) := by
  cases g1 <;> cases g2 <;> cases g3 <;> cases g4 <;> cases g5 <;> decide

/-- Theorem 19: All four overall verdict outcomes are reachable via single-probe flips from all-pass. -/
theorem verdict_all_four_outcomes_reachable :
    reduceVerdict .verifiedPass .verifiedPass .verifiedPass .verifiedPass .verifiedPass =
      .verifiedLaunchReady ∧
    reduceVerdict .passWithAmendments .verifiedPass .verifiedPass .verifiedPass .verifiedPass =
      .confirmedWithAmendments ∧
    reduceVerdict .openProbe .verifiedPass .verifiedPass .verifiedPass .verifiedPass =
      .auditIncomplete ∧
    reduceVerdict .blockerDefect .verifiedPass .verifiedPass .verifiedPass .verifiedPass =
      .holdPrelaunchFixesRequired := by
  decide

/-- Theorem 20: Observed 5fc8892 probe grades (P1-P3 BLOCKER, P4-P5 PASS) yield HOLD_PRELAUNCH_FIXES_REQUIRED. -/
theorem verdict_actual_5fc8892_holds :
    reduceVerdict .blockerDefect .blockerDefect .blockerDefect .verifiedPass .verifiedPass =
      .holdPrelaunchFixesRequired := by
  decide

-- Axiom audit prints (verified by verify_lean.py against standard kernel axioms only)
#print axioms su4_dimensions_and_ward
#print axioms su5_dimensions_and_ward
#print axioms radial_exponent_identity
#print axioms sidecar_n4_hardcoded_p0_cancel_and_p_distortion
#print axioms odd_block_truncation_drops_full_block
#print axioms odd_block_concrete_9_vs_8
#print axioms odd_block_mean_shift_exact
#print axioms progress_ledger_double_counts
#print axioms memory_guard_non_monotone_shrink
#print axioms memory_guard_concrete_120mb_bypass
#print axioms nickel_control_two_block_exact_quarter
#print axioms nickel_700_zero_block_exact_minus_three_eighths
#print axioms zero_denominator_phase_cancellation
#print axioms nickel_611_traceless_two_thirds_bound
#print axioms nickel_611_tolerance_ceiling_exact
#print axioms verdict_all_pass_ready
#print axioms verdict_any_blocker_holds
#print axioms verdict_ready_iff_all_pass
#print axioms verdict_all_four_outcomes_reachable
#print axioms verdict_actual_5fc8892_holds

end Wave25XD1PilotAudit
