/-
  AuditA3bG0bPre.lean
  Zero-import Pure-Init Lean 4.36.0 formalization for X-A3b-G0bPre:
  Cross-family audit of A3b G0b-pre (beta W F F Compton engine, commit 0e8f906f)
  and Gate Amendment 02 (commit 29bda6c1).

  Proves 22 theorems covering:
    1. Exact Mandelstam & CEMZ cubic-in-s cancellation (-4 s^2 u - 4 u^2 s = 4 s t u)
       and physical-region sign certificates for all nonzero O(beta^1, beta^2) channels.
    2. Exact 4-point and 5-point Vandermonde beta-order extraction & cubic detector (-6 a3).
    3. Exact metric-signature parity under g^- = -g^+ (amendment_02 B2: L_WFF^- = -beta W^- F^- F^-).
    4. Exhaustive 6-orbit Parity+Hermiticity partition of {-3, -1, +1, +3}^2 (2+2+2+4+2+4 = 16),
       proving amendment_01's 5-channel list covers only 12/16 entries and omits the 4-entry
       6th channel (-1 <-> -3, +1 <-> +3), plus the gghh (0,0) 4-state degeneracy.
    5. Exact 5-class frozen audit verdict precedence and concrete X-A3b-G0bPre tally.
-/

namespace AuditA3bG0bPre

-- ============================================================================
-- Section 1: Mandelstam Kinematics, CEMZ s^3 Cancellation, & O(beta, beta^2) Signs
-- ============================================================================

/-- Theorem 1: Massless Mandelstam elimination s + t + u = 0 implies s + u = -t. -/
theorem mandelstam_sum_elim (s t u : Int) (h : s + t + u = 0) : s + u = -t := by
  omega

/-- Theorem 2: Exact CEMZ s^3 cancellation in the s <-> u symmetric elastic O(beta^2) sum:
    (-4 s^2 u) + (-4 u^2 s) = 4 s t u when s + t + u = 0. -/
theorem cemz_s3_cancellation (s t u : Int) (h : s + t + u = 0) :
    (-4) * s * s * u + (-4) * u * u * s = 4 * s * t * u := by
  have hsu : s + u = -t := by omega
  have h1 : (-4) * s * s * u + (-4) * u * u * s = (-4 * s * u) * (s + u) := by
    rw [Int.mul_add]
    have ha : (-4) * s * s * u = (-4 * s * u) * s := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have hb : (-4) * u * u * s = (-4 * s * u) * u := by
      simp [Int.mul_comm, Int.mul_left_comm]
    rw [ha, hb]
  rw [h1, hsu]
  have hneg : (-4 * s * u) * (-t) = 4 * s * t * u := by
    rw [Int.mul_neg]
    have h2 : (-4 * s * u) * t = -(4 * s * t * u) := by
      have : (-4 : Int) = -(4 : Int) := rfl
      rw [this, Int.neg_mul, Int.neg_mul, Int.neg_mul]
      congr 1
      simp [Int.mul_comm, Int.mul_left_comm]
    rw [h2, Int.neg_neg]
  exact hneg

/-- Theorem 3: Physical-region strict positivity of the CEMZ crossing sum:
    for s > 0, t < 0, u < 0 with s + t + u = 0, (-4 s^2 u) + (-4 u^2 s) > 0. -/
theorem cemz_s3_cancellation_pos (s t u : Int) (hs : s > 0) (ht : t < 0) (hu : u < 0)
    (h : s + t + u = 0) : (-4) * s * s * u + (-4) * u * u * s > 0 := by
  rw [cemz_s3_cancellation s t u h]
  have htu : t * u > 0 := Int.mul_pos_of_neg_of_neg ht hu
  have h4s : 4 * s > 0 := by omega
  have hprod : (4 * s) * (t * u) > 0 := Int.mul_pos h4s htu
  have heq : 4 * s * t * u = (4 * s) * (t * u) := by
    simp [Int.mul_assoc]
  rw [heq]
  exact hprod

/-- Theorem 4: Elastic lambda = -1 O(beta^2) modulus 4 s^2 (-u) > 0 in the physical s-channel. -/
theorem elastic_m1_a2_pos (s u : Int) (hs : s > 0) (hu : u < 0) :
    4 * (s * s) * (-u) > 0 := by
  have hss : s * s > 0 := Int.mul_pos hs hs
  have h4ss : 4 * (s * s) > 0 := by omega
  have hnu : -u > 0 := by omega
  exact Int.mul_pos h4ss hnu

/-- Theorem 5: Elastic lambda = +3 O(beta^2) modulus 4 u^2 s > 0 in the physical s-channel. -/
theorem elastic_p3_a2_pos (s u : Int) (hs : s > 0) (hu : u < 0) :
    4 * (u * u) * s > 0 := by
  have huu : u * u > 0 := Int.mul_pos_of_neg_of_neg hu hu
  have h4uu : 4 * (u * u) > 0 := by omega
  exact Int.mul_pos h4uu hs

/-- Theorem 6: Signed elastic ratio A2/A0 = -4 t u < 0 for lambda = -1 when t < 0, u < 0. -/
theorem elastic_m1_ratio_neg (t u : Int) (ht : t < 0) (hu : u < 0) :
    (-4) * (t * u) < 0 := by
  have htu : t * u > 0 := Int.mul_pos_of_neg_of_neg ht hu
  omega

private theorem int_sq_nonneg (u : Int) : u * u >= 0 := by
  by_cases hpos : u > 0
  · have h := Int.mul_pos hpos hpos
    omega
  · by_cases hneg : u < 0
    · have h := Int.mul_pos_of_neg_of_neg hneg hneg
      omega
    · have hz : u = 0 := by omega
      rw [hz]
      decide

/-- Theorem 7: Signed elastic ratio A2/A0 = -4 t s > 0 for lambda = +3 when s > 0, t < 0. -/
theorem elastic_p3_ratio_pos (s t : Int) (hs : s > 0) (ht : t < 0) :
    (-4) * (t * s) > 0 := by
  have hnt : -t > 0 := by omega
  have hnts : (-t) * s > 0 := Int.mul_pos hnt hs
  have heq : (-4) * (t * s) = 4 * ((-t) * s) := by
    have hL : (-4 : Int) * (t * s) = -(4 * (t * s)) := by
      have h4 : (-4 : Int) = -(4 : Int) := rfl
      rw [h4, Int.neg_mul]
    have hR : (4 : Int) * ((-t) * s) = -(4 * (t * s)) := by
      rw [Int.neg_mul, Int.mul_neg]
    rw [hL, hR]
  rw [heq]
  omega

/-- Theorem 8: Signed flip ratio denominator-cleared witness on gh->gh (-1 <-> +1):
    2 (s^2 + u^2) t < 0 for s > 0, t < 0 (explaining why wrong beta sign flips A2/A1). -/
theorem flip_m1p1_ratio_neg (s t u : Int) (hs : s > 0) (ht : t < 0) :
    2 * (s * s + u * u) * t < 0 := by
  have hss : s * s > 0 := Int.mul_pos hs hs
  have huu : u * u >= 0 := int_sq_nonneg u
  have hpos : 2 * (s * s + u * u) > 0 := by omega
  have hnt : -t > 0 := by omega
  have hprod : (2 * (s * s + u * u)) * (-t) > 0 := Int.mul_pos hpos hnt
  rw [Int.mul_neg] at hprod
  omega

/-- Theorem 9: Signed crossed ratio denominator-cleared witness on gg->hh (++,--):
    2 (t^2 + u^2) s > 0 for s > 0, t < 0 (opposite sign to gh->gh flip because s > 0 > t). -/
theorem gghh_00_ratio_pos (s t u : Int) (hs : s > 0) (ht : t < 0) :
    2 * (t * t + u * u) * s > 0 := by
  have htt : t * t > 0 := Int.mul_pos_of_neg_of_neg ht ht
  have huu : u * u >= 0 := int_sq_nonneg u
  have hpos : 2 * (t * t + u * u) > 0 := by omega
  exact Int.mul_pos hpos hs

/-- Theorem 10: Omitted 6th-channel photon-flip O(beta^1) modulus |A1(-1->-3)| = 2 s (-u) > 0
    and survives in the forward limit t = 0 (u = -s) as 2 s^2 > 0. -/
theorem sixth_channel_a1_pos_and_forward (s u : Int) (hs : s > 0) (hu : u < 0) :
    2 * s * (-u) > 0 ∧ 2 * (s * s) > 0 := by
  have h2s : 2 * s > 0 := by omega
  have hnu : -u > 0 := by omega
  have hss : s * s > 0 := Int.mul_pos hs hs
  exact ⟨Int.mul_pos h2s hnu, by omega⟩

-- ============================================================================
-- Section 2: Exact Vandermonde Beta-Order Extraction & Cubic Residual Detector
-- ============================================================================

/-- Theorem 11: Exact Vandermonde linear & quadratic extraction for A(b) = a0 + b a1 + b^2 a2. -/
theorem vandermonde_quadratic_exact (a0 a1 a2 : Int) :
    ((a0 + a1 + a2) - (a0 - a1 + a2) = 2 * a1) ∧
    ((a0 + a1 + a2) + (a0 - a1 + a2) - 2 * a0 = 2 * a2) := by
  constructor <;> omega

/-- Theorem 12: Exact 4-point residual of run_g0b_pre.py on a cubic polynomial A(b) = a0+b a1+b^2 a2+b^3 a3:
    2*(A(0) + 2*a1_est + 4*a2_est - A(2)) equals -12 * a3, so nonzero a3 cannot evade the 4-point test. -/
theorem vandermonde_cubic_detector_exact (a0 a1 a2 a3 : Int) :
    2 * a0 + 2 * ((a0 + a1 + a2 + a3) - (a0 - a1 + a2 - a3))
    + 4 * ((a0 + a1 + a2 + a3) + (a0 - a1 + a2 - a3) - 2 * a0)
    - 2 * (a0 + 2 * a1 + 4 * a2 + 8 * a3) = (-12) * a3 := by
  omega

/-- Theorem 13: Exact 5-point Vandermonde antisymmetric cubic isolation at b in {+-1, +-2}:
    (A(2) - A(-2)) - 2*(A(1) - A(-1)) = 12 * a3 (independent of a0, a1, a2, a4). -/
theorem vandermonde_five_point_cubic_iso (a0 a1 a2 a3 a4 : Int) :
    ((a0 + 2 * a1 + 4 * a2 + 8 * a3 + 16 * a4) - (a0 - 2 * a1 + 4 * a2 - 8 * a3 + 16 * a4))
    - 2 * ((a0 + a1 + a2 + a3 + a4) - (a0 - a1 + a2 - a3 + a4)) = 12 * a3 := by
  omega

-- ============================================================================
-- Section 3: Metric-Signature Parity Under g^- = -g^+ (Amendment 02 B2)
-- ============================================================================

/-- Metric-signature transformation factor s = -1 for g^-_{mn} = s * g^+_{mn}. -/
def sigFactor : Int := -1

/-- Theorem 14: Exact signature parity of det(g), Gamma, R, W_{abcd}, F^{ab}, and L_WFF under g^- = -g^+:
    det(g) scales by (-1)^4 = +1; Gamma by (-1)(-1) = +1; R and W_{abcd} by -1; F^{ab} by (-1)^2 = +1;
    hence (-beta) * W^- * F^- * F^- = (+beta) * W^+ * F^+ * F^+. -/
theorem metric_signature_parity_wff (beta : Int) :
    (sigFactor * sigFactor * sigFactor * sigFactor = 1) ∧
    (sigFactor * sigFactor = 1) ∧
    ((-beta) * (sigFactor * (sigFactor * sigFactor) * (sigFactor * sigFactor)) = beta) := by
  refine ⟨by decide, by decide, ?_⟩
  simp [sigFactor]

-- ============================================================================
-- Section 4: Exhaustive 6-Orbit Partition of {-3, -1, +1, +3}^2 & gghh (0,0)
-- ============================================================================

/-- The 4 Jacob-Wick two-body helicity eigenvalues lambda = h_gamma - h_h in gamma h -> gamma h. -/
inductive JW where
  | m3 | m1 | p1 | p3
  deriving DecidableEq, Repr

def JW.all : List JW := [.m3, .m1, .p1, .p3]

def JW.parity : JW → JW
  | .m3 => .p3
  | .m1 => .p1
  | .p1 => .m1
  | .p3 => .m3

/-- All 6 distinct Parity+Hermiticity orbits of {-3, -1, +1, +3}^2. -/
inductive Orbit6 where
  | el1       -- (-1,-1), (+1,+1)
  | el3       -- (-3,-3), (+3,+3)
  | flip11    -- (-1,+1), (+1,-1)
  | flip13Opp -- (-1,+3), (+3,-1), (+1,-3), (-3,+1)
  | flip33    -- (-3,+3), (+3,-3)
  | flip13Sam -- (-1,-3), (-3,-1), (+1,+3), (+3,+1)  [6th channel omitted in amendment_01]
  deriving DecidableEq, Repr

def classifyOrbit : JW → JW → Orbit6
  | .m1, .m1 => .el1
  | .p1, .p1 => .el1
  | .m3, .m3 => .el3
  | .p3, .p3 => .el3
  | .m1, .p1 => .flip11
  | .p1, .m1 => .flip11
  | .m1, .p3 => .flip13Opp
  | .p3, .m1 => .flip13Opp
  | .p1, .m3 => .flip13Opp
  | .m3, .p1 => .flip13Opp
  | .m3, .p3 => .flip33
  | .p3, .m3 => .flip33
  | .m1, .m3 => .flip13Sam
  | .m3, .m1 => .flip13Sam
  | .p1, .p3 => .flip13Sam
  | .p3, .p1 => .flip13Sam

def allPairs : List (JW × JW) :=
  JW.all.flatMap (fun a => JW.all.map (fun b => (a, b)))

def countOrbit (o : Orbit6) : Nat :=
  (allPairs.filter (fun p => classifyOrbit p.1 p.2 == o)).length

def inAmendment01 (o : Orbit6) : Bool :=
  match o with
  | .flip13Sam => false
  | _ => true

def hasLinearBeta : Orbit6 → Bool
  | .flip11 => true
  | .flip13Sam => true
  | _ => false

def hasQuadraticBeta : Orbit6 → Bool
  | .el1 => true
  | .el3 => true
  | .flip11 => true
  | _ => false

/-- Theorem 15: Exact orbit multiplicities (2, 2, 2, 4, 2, 4) summing to 16, and Parity+Transpose invariance. -/
theorem jw_six_orbit_partition_exact :
    (countOrbit .el1 = 2 ∧ countOrbit .el3 = 2 ∧ countOrbit .flip11 = 2 ∧
     countOrbit .flip13Opp = 4 ∧ countOrbit .flip33 = 2 ∧ countOrbit .flip13Sam = 4) ∧
    allPairs.length = 16 ∧
    allPairs.all (fun p =>
      classifyOrbit p.1.parity p.2.parity == classifyOrbit p.1 p.2 &&
      classifyOrbit p.2 p.1 == classifyOrbit p.1 p.2) = true := by
  decide

/-- Theorem 16: Amendment 01's 5-channel enumeration covers only 12/16 entries, omitting all 4 entries
    of the 6th orbit (-1 <-> -3, +1 <-> +3), which supplies 4 of the 6 linear-beta gh->gh entries. -/
theorem amendment01_omits_four_linear_beta_entries :
    (allPairs.filter (fun p => inAmendment01 (classifyOrbit p.1 p.2))).length = 12 ∧
    (allPairs.filter (fun p => !inAmendment01 (classifyOrbit p.1 p.2))).length = 4 ∧
    (allPairs.filter (fun p => hasLinearBeta (classifyOrbit p.1 p.2))).length = 6 ∧
    (allPairs.filter (fun p => hasQuadraticBeta (classifyOrbit p.1 p.2))).length = 6 ∧
    (allPairs.filter (fun p => !inAmendment01 (classifyOrbit p.1 p.2) && hasLinearBeta (classifyOrbit p.1 p.2))).length = 4 := by
  decide

/-- Theorem 17: Crossed gghh (lambda_in, lambda_out) = (0, 0) degeneracy:
    among all 16 helicity states of gghh, exactly 4 map to lambda_in_out = (0, 0):
    2 nonzero opposite-sign states (++,--)/(--,++) and 2 identically vanishing same-sign states (++,++)/(--,--). -/
structure GghhState where
  h1 : Int
  h2 : Int
  h3 : Int
  h4 : Int
  deriving DecidableEq, Repr

def gghhStates : List GghhState :=
  ([1, -1] : List Int).flatMap fun h1 =>
  ([1, -1] : List Int).flatMap fun h2 =>
  ([2, -2] : List Int).flatMap fun h3 =>
  ([2, -2] : List Int).map fun h4 => ⟨h1, h2, h3, h4⟩

def isNegInt : Int → Bool
  | Int.negSucc _ => true
  | Int.ofNat _ => false

def isPosInt : Int → Bool
  | Int.ofNat (Nat.succ _) => true
  | _ => false

theorem gghh_zero_zero_four_state_degeneracy :
    gghhStates.length = 16 ∧
    (gghhStates.filter (fun s => s.h1 - s.h2 == 0 && s.h3 - s.h4 == 0)).length = 4 ∧
    (gghhStates.filter (fun s => s.h1 - s.h2 == 0 && s.h3 - s.h4 == 0 && isNegInt (s.h1 * s.h3))).length = 2 ∧
    (gghhStates.filter (fun s => s.h1 - s.h2 == 0 && s.h3 - s.h4 == 0 && isPosInt (s.h1 * s.h3))).length = 2 := by
  refine ⟨rfl, rfl, rfl, rfl⟩

-- ============================================================================
-- Section 5: Frozen 5-Class Audit Verdict Reducer & Concrete X-A3b-G0bPre Tally
-- ============================================================================

inductive AuditVerdict where
  | AUDIT_INCOMPLETE
  | AUDIT_REFUTED_CRITICAL
  | AUDIT_AMENDED_MAJOR
  | AUDIT_CONFIRMED_WITH_MINOR_NOTES
  | AUDIT_CONFIRMED
  deriving DecidableEq, Repr

def reduceVerdict (missingProbes emptyProbes nCrit nMaj nMin nPass : Nat) : AuditVerdict :=
  if missingProbes > 0 ∨ emptyProbes > 0 then .AUDIT_INCOMPLETE
  else if nCrit > 0 then .AUDIT_REFUTED_CRITICAL
  else if nMaj > 0 then .AUDIT_AMENDED_MAJOR
  else if nMin > 0 then .AUDIT_CONFIRMED_WITH_MINOR_NOTES
  else if nPass > 0 then .AUDIT_CONFIRMED
  else .AUDIT_INCOMPLETE

/-- Theorem 18: Incomplete precedence dominates all finding counts. -/
theorem verdict_incomplete_precedence (m e c M mi p : Nat) (h : m > 0 ∨ e > 0) :
    reduceVerdict m e c M mi p = .AUDIT_INCOMPLETE := by
  unfold reduceVerdict
  simp [h]

/-- Theorem 19: Critical precedence dominates Major/Minor/Pass when all probes complete. -/
theorem verdict_critical_precedence (c M mi p : Nat) (hc : c > 0) :
    reduceVerdict 0 0 c M mi p = .AUDIT_REFUTED_CRITICAL := by
  unfold reduceVerdict
  simp [hc]

/-- Theorem 20: Major precedence dominates Minor/Pass when complete and 0 Critical. -/
theorem verdict_major_precedence (M mi p : Nat) (hM : M > 0) :
    reduceVerdict 0 0 0 M mi p = .AUDIT_AMENDED_MAJOR := by
  unfold reduceVerdict
  simp [hM]

/-- Theorem 21: Minor precedence and Confirmed soundness when complete and 0 Critical/0 Major. -/
theorem verdict_minor_and_confirmed (mi p : Nat) (hmi : mi > 0) (hp : p > 0) :
    reduceVerdict 0 0 0 0 mi p = .AUDIT_CONFIRMED_WITH_MINOR_NOTES ∧
    reduceVerdict 0 0 0 0 0 p = .AUDIT_CONFIRMED := by
  unfold reduceVerdict
  exact ⟨by simp [hmi], by simp [hp]⟩

/-- Theorem 22: Concrete X-A3b-G0bPre tally (0 missing, 0 empty, 0 CRIT, 1 MAJ, 4 MIN, 6 PASS)
    reduces uniquely to AUDIT_AMENDED_MAJOR (with 2 OPEN findings orthogonal to verdict). -/
theorem concrete_xa3b_g0bpre_verdict :
    reduceVerdict 0 0 0 1 4 6 = .AUDIT_AMENDED_MAJOR := by
  rfl

#print axioms mandelstam_sum_elim
#print axioms cemz_s3_cancellation
#print axioms cemz_s3_cancellation_pos
#print axioms elastic_m1_a2_pos
#print axioms elastic_p3_a2_pos
#print axioms elastic_m1_ratio_neg
#print axioms elastic_p3_ratio_pos
#print axioms flip_m1p1_ratio_neg
#print axioms gghh_00_ratio_pos
#print axioms sixth_channel_a1_pos_and_forward
#print axioms vandermonde_quadratic_exact
#print axioms vandermonde_cubic_detector_exact
#print axioms vandermonde_five_point_cubic_iso
#print axioms metric_signature_parity_wff
#print axioms jw_six_orbit_partition_exact
#print axioms amendment01_omits_four_linear_beta_entries
#print axioms gghh_zero_zero_four_state_degeneracy
#print axioms verdict_incomplete_precedence
#print axioms verdict_critical_precedence
#print axioms verdict_major_precedence
#print axioms verdict_minor_and_confirmed
#print axioms concrete_xa3b_g0bpre_verdict

end AuditA3bG0bPre
