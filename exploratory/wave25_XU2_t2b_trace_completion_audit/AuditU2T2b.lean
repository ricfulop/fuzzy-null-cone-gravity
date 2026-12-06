/-
  AuditU2T2b.lean
  Zero-import Pure-Init Lean 4.36.0 formalization for X-U2-T2b:
  Cross-family audit of Wave 25 Core Link 1 U2-T2b
  (h gamma -> f fbar trace completion, commit c73b2188 / 75358050).

  Proves 22 theorems (0 warnings, 0 Classical.choice) covering:
    1. Pure-gauge trace identity tr(k xi + xi k) = 2 (k . xi) in 4D (+,-,-,-).
    2. 4D EM stress-tensor conformal tracelessness (cG = 1 unique) & hgg trace annihilation on eta.
    3. Exact TT decoupling (tr(eps) = 0) & 1-parameter on-shell (cF, cC) gauge nullspace.
    4. Exact graviton-only collinearity (2 d + cG = 1), photon s-channel vanishing (rg = 0),
       combined uniqueness (d = 0, cG = 1), and exact Cramer fixtures (sym & gen).
    5. 2x2 Gram matrix discriminant non-negativity, Lagrange/Cauchy-Schwarz PSD identity,
       rank-1 & zero-column singularity, and tr^2/det = kappa + 2 + 1/kappa separation.
    6. Exact 72 graviton / 54 photon grid combinatorics, xi.k2 values, and 5-class audit verdict.
-/

namespace AuditU2T2b

private theorem int_sq_nonneg (x : Int) : x * x >= 0 := by
  by_cases hpos : x > 0
  · have h := Int.mul_pos hpos hpos
    omega
  · by_cases hneg : x < 0
    · have h := Int.mul_pos_of_neg_of_neg hneg hneg
      omega
    · have hz : x = 0 := by omega
      rw [hz]
      decide

-- ============================================================================
-- Section 1: Pure-Gauge Trace, EM Tracelessness, TT Decoupling & Nullspace
-- ============================================================================

/-- Theorem 1: Pure-gauge trace identity in 4D (+,-,-,-):
    eta^{mu nu} (k_mu xi_nu + xi_mu k_nu) = 2 (k0 xi0 - k1 xi1 - k2 xi2 - k3 xi3). -/
theorem pure_gauge_trace_identity (k0 k1 k2 k3 x0 x1 x2 x3 : Int) :
    (k0 * x0 + x0 * k0) - (k1 * x1 + x1 * k1) - (k2 * x2 + x2 * k2) - (k3 * x3 + x3 * k3) =
    2 * (k0 * x0 - k1 * x1 - k2 * x2 - k3 * x3) := by
  have h0 : x0 * k0 = k0 * x0 := Int.mul_comm x0 k0
  have h1 : x1 * k1 = k1 * x1 := Int.mul_comm x1 k1
  have h2 : x2 * k2 = k2 * x2 := Int.mul_comm x2 k2
  have h3 : x3 * k3 = k3 * x3 := Int.mul_comm x3 k3
  rw [h0, h1, h2, h3]
  omega

/-- Theorem 2: 4D conformal tracelessness of T_EM^{mu nu} = F^{mu a} F^{nu}_a - (cG/4) eta^{mu nu} F^2:
    tracing with eta_{mu nu} (eta_{mu nu} eta^{mu nu} = 4) yields (1 - cG) F^2, which vanishes for all F^2
    if and only if cG = 1 (integer-scaled by 4). -/
theorem em_stress_tensor_4d_traceless (cg f2 : Int) :
    (cg = 1 → 4 * f2 - 4 * (cg * f2) = 0) ∧
    (f2 ≠ 0 → 4 * f2 - 4 * (cg * f2) = 0 → cg = 1) := by
  constructor
  · intro hcg
    rw [hcg, Int.one_mul]
    omega
  · intro hf2 hzero
    have hmul : (1 - cg) * f2 = 0 := by
      rw [Int.sub_mul, Int.one_mul]
      omega
    cases Int.mul_eq_zero.mp hmul with
    | inl h1 => omega
    | inr h2 => exact absurd h2 hf2

/-- Theorem 3: Completed hgg vertex on eps = eta (tr(eta) = 4):
    base (2 F_a.F_b) minus (cG/2) * 4 * (F_a.F_b) equals 2*(1 - cG)*(F_a.F_b),
    which vanishes at cG = 1 and equals 2*(F_a.F_b) for the truncated port (cG = 0). -/
theorem hgg_trace_annihilates_eta (fdot : Int) :
    (2 * fdot - 2 * (1 * fdot) = 0) ∧
    (2 * fdot - 2 * (0 * fdot) = 2 * fdot) := by
  constructor <;> omega

/-- Theorem 4: Exact TT decoupling: whenever tr(eps) = 0, every trace completion term vanishes
    identically for arbitrary (cF, cC, cG). -/
theorem tt_decoupling_exact (base trEps cf cc cg aF aC aG : Int) (htr : trEps = 0) :
    base + cf * (trEps * aF) + cc * (trEps * aC) + cg * (trEps * aG) = base := by
  rw [htr]
  simp

/-- Theorem 5: On-shell fermion + contact trace cancellation:
    since rc = -rf on shell, cf * rf + cc * (-rf) = (cf - cc) * rf, vanishing when cf = cc. -/
theorem fermion_contact_onshell_cancellation (cf cc rf : Int) :
    cf * rf + cc * (-rf) = (cf - cc) * rf := by
  rw [Int.mul_neg, Int.sub_mul]
  omega

/-- Theorem 6: Exact 1-parameter on-shell gauge nullspace:
    shifting (cF, cC) -> (cF + s, cC + s) leaves the on-shell residual identically invariant. -/
theorem onshell_gauge_shift_invariance (cf cc s rf : Int) :
    (cf + s) * rf + (cc + s) * (-rf) = cf * rf + cc * (-rf) := by
  rw [fermion_contact_onshell_cancellation, fermion_contact_onshell_cancellation]
  have h : (cf + s) - (cc + s) = cf - cc := by omega
  rw [h]

-- ============================================================================
-- Section 2: Graviton Collinearity, Photon Blindness, Uniqueness & Cramer
-- ============================================================================

/-- Theorem 7: Graviton-only collinearity (e1.P = 0 -> rf = 2 rg):
    -rg + d*(2*rg) + cG*rg = (2*d + cG - 1)*rg, so 2*d + cG = 1 annihilates every graviton residual
    (e.g., scaled integer witness 2*1 + 0 = 2 for (d=1/2, cG=0) <-> (cF,cC,cG) = (3/2, 1, 0)). -/
theorem graviton_only_collinearity (d cg rg : Int) :
    (-rg) + d * (2 * rg) + cg * rg = (2 * d + cg - 1) * rg := by
  rw [Int.sub_mul, Int.add_mul, Int.one_mul]
  have h1 : d * (2 * rg) = (2 * d) * rg := by
    simp [Int.mul_comm, Int.mul_left_comm]
  rw [h1]
  omega

/-- Theorem 8: Photon Ward s-channel trace vanishing:
    when e1 = k1, 2*(e1.P) = s, so s*e1_comp - 2*(e1.P)*k1_comp = 0 identically. -/
theorem photon_ward_s_channel_vanishes (s e1P k1c : Int) (h : 2 * e1P = s) :
    s * k1c - (2 * e1P) * k1c = 0 := by
  rw [h]
  omega

/-- Theorem 9: Combined graviton + photon uniqueness:
    2*d + cG = 1 together with d = 0 uniquely forces d = 0 and cG = 1. -/
theorem combined_ward_uniqueness (d cg : Int) (hgrav : 2 * d + cg = 1) (hphot : d = 0) :
    d = 0 ∧ cg = 1 := by
  refine ⟨hphot, ?_⟩
  rw [hphot] at hgrav
  simpa using hgrav

/-- Theorem 10: Exact-row Cramer certificate at archived point 'sym':
    rows (96, 48, 48), (360, 0, 0), (168, 48, 48) have det = -3456 != 0 and unique solution (0, 1). -/
theorem exact_row_cramer_sym :
    let det : Int := 96 * 48 - 48 * 168
    let numD : Int := 48 * 48 - 48 * 48
    let numG : Int := 96 * 48 - 48 * 168
    det = -3456 ∧ det ≠ 0 ∧ numD = 0 ∧ numG = det ∧
    96 * 0 + 48 * 1 = 48 ∧ 360 * 0 + 0 * 1 = 0 ∧ 168 * 0 + 48 * 1 = 48 := by
  decide

/-- Theorem 11: Exact-row Cramer certificate at second U2-T2 point 'gen':
    rows (40, 20, 20), (400, 0, 0), (120, 20, 20) have det = -1600 != 0 and unique solution (0, 1). -/
theorem exact_row_cramer_gen :
    let det : Int := 40 * 20 - 20 * 120
    let numD : Int := 20 * 20 - 20 * 20
    let numG : Int := 40 * 20 - 20 * 120
    det = -1600 ∧ det ≠ 0 ∧ numD = 0 ∧ numG = det ∧
    40 * 0 + 20 * 1 = 20 ∧ 400 * 0 + 0 * 1 = 0 ∧ 120 * 0 + 20 * 1 = 20 := by
  decide

-- ============================================================================
-- Section 3: 2x2 Gram Matrix Positivity, Singularity & Conditioning Separation
-- ============================================================================

/-- Theorem 12: Exact discriminant identity for any symmetric 2x2 matrix [[a, b], [b, c]]:
    (a + c)^2 - 4*(a*c - b^2) = (a - c)^2 + 4*b^2 >= 0 (guarantees real eigenvalues). -/
theorem gram_2x2_discriminant_nonneg (a b c : Int) :
    (a + c) * (a + c) - 4 * (a * c - b * b) >= 0 := by
  have heq : (a + c) * (a + c) - 4 * (a * c - b * b) = (a - c) * (a - c) + 4 * (b * b) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_sub]
    have hca : c * a = a * c := Int.mul_comm c a
    rw [hca]
    omega
  rw [heq]
  have h1 : (a - c) * (a - c) >= 0 := int_sq_nonneg (a - c)
  have h2 : b * b >= 0 := int_sq_nonneg b
  omega

/-- Theorem 13: Exact 2-row Lagrange / Cauchy-Schwarz Gram determinant identity:
    (x1^2 + x2^2)(y1^2 + y2^2) - (x1 y1 + x2 y2)^2 = (x1 y2 - x2 y1)^2 >= 0. -/
theorem gram_2row_lagrange_psd (x1 y1 x2 y2 : Int) :
    (x1 * x1 + x2 * x2) * (y1 * y1 + y2 * y2) - (x1 * y1 + x2 * y2) * (x1 * y1 + x2 * y2) =
    (x1 * y2 - x2 * y1) * (x1 * y2 - x2 * y1) := by
  have expand_lhs :
      (x1 * x1 + x2 * x2) * (y1 * y1 + y2 * y2) =
      (x1 * x1) * (y1 * y1) + (x1 * x1) * (y2 * y2) + (x2 * x2) * (y1 * y1) + (x2 * x2) * (y2 * y2) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    omega
  have expand_sq :
      (x1 * y1 + x2 * y2) * (x1 * y1 + x2 * y2) =
      (x1 * y1) * (x1 * y1) + 2 * ((x1 * y1) * (x2 * y2)) + (x2 * y2) * (x2 * y2) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hc : (x2 * y2) * (x1 * y1) = (x1 * y1) * (x2 * y2) := Int.mul_comm _ _
    rw [hc]
    omega
  have expand_rhs :
      (x1 * y2 - x2 * y1) * (x1 * y2 - x2 * y1) =
      (x1 * y2) * (x1 * y2) - 2 * ((x1 * y2) * (x2 * y1)) + (x2 * y1) * (x2 * y1) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have hc : (x2 * y1) * (x1 * y2) = (x1 * y2) * (x2 * y1) := Int.mul_comm _ _
    rw [hc]
    omega
  have h1 : (x1 * x1) * (y1 * y1) = (x1 * y1) * (x1 * y1) := by
    simp [Int.mul_comm, Int.mul_left_comm]
  have h2 : (x1 * x1) * (y2 * y2) = (x1 * y2) * (x1 * y2) := by
    simp [Int.mul_comm, Int.mul_left_comm]
  have h3 : (x2 * x2) * (y1 * y1) = (x2 * y1) * (x2 * y1) := by
    simp [Int.mul_comm, Int.mul_left_comm]
  have h4 : (x2 * x2) * (y2 * y2) = (x2 * y2) * (x2 * y2) := by
    simp [Int.mul_comm, Int.mul_left_comm]
  have h5 : (x1 * y1) * (x2 * y2) = (x1 * y2) * (x2 * y1) := by
    simp [Int.mul_comm, Int.mul_left_comm]
  rw [expand_lhs, expand_sq, expand_rhs, h1, h2, h3, h4, h5]
  omega

/-- Theorem 14: Graviton-only rank-1 singularity: when col1 = 2 * col2, AtA = [[4 g, 2 g], [2 g, g]]
    has identically zero determinant 4*g*g - (2*g)*(2*g) = 0. -/
theorem gram_graviton_only_singular (g : Int) :
    (4 * g) * g - (2 * g) * (2 * g) = 0 := by
  have h1 : (4 * g) * g = 4 * (g * g) := Int.mul_assoc 4 g g
  have h2 : (2 * g) * (2 * g) = 4 * (g * g) := by
    calc (2 * g) * (2 * g) = 2 * (g * (2 * g)) := Int.mul_assoc 2 g (2 * g)
      _ = 2 * (2 * (g * g)) := by rw [Int.mul_left_comm g 2 g]
      _ = (2 * 2) * (g * g) := (Int.mul_assoc 2 2 (g * g)).symm
      _ = 4 * (g * g) := rfl
  rw [h1, h2]
  omega

/-- Theorem 15: Photon-only zero-column singularity: when col2 = 0, AtA = [[f, 0], [0, 0]]
    has identically zero determinant f*0 - 0*0 = 0. -/
theorem gram_photon_only_singular (f : Int) :
    f * 0 - 0 * 0 = 0 := by
  omega

/-- Theorem 16: Exact gap between tr(AtA)^2 / det(AtA) and cond(AtA) = lmax / lmin:
    cleared of denominators, (lmax + lmin)^2 - lmax^2 = 2 * lmax * lmin + lmin^2 > 2 * lmax * lmin
    for all lmax > 0, lmin > 0 (confirming tr^2/det = kappa + 2 + 1/kappa > kappa + 2). -/
theorem cond_vs_trace_sq_over_det_gap (lmax lmin : Int) (hmax : lmax > 0) (hmin : lmin > 0) :
    (lmax + lmin) * (lmax + lmin) - lmax * lmax > 2 * (lmax * lmin) := by
  have heq : (lmax + lmin) * (lmax + lmin) - lmax * lmax = 2 * (lmax * lmin) + lmin * lmin := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hc : lmin * lmax = lmax * lmin := Int.mul_comm lmin lmax
    rw [hc]
    omega
  rw [heq]
  have hsq : lmin * lmin > 0 := Int.mul_pos hmin hmin
  have hprod : lmax * lmin > 0 := Int.mul_pos hmax hmin
  omega

-- ============================================================================
-- Section 4: Configuration Grid Combinatorics & Frozen 5-Class Audit Verdict
-- ============================================================================

/-- Theorem 17: Exact U2-T2b configuration grid counts and xi.k2 values for k2 = (5, 0, 0, -5):
    72 graviton configs (2 points x 3 frames x 2 photon pols x 6 xi),
    54 photon configs (2 points x 3 frames x (3 fixed + 6 gauge modes)), 126 combined configs,
    and exact xi.k2 = [5, 5, 5, 5, 5, 20]. -/
theorem u2t2b_grid_and_xi_k2_exact :
    2 * 3 * 2 * 6 = 72 ∧
    2 * 3 * (3 + 6) = 54 ∧
    72 + 54 = 126 ∧
    [5 * 1 + 5 * 0, 5 * 0 + 5 * 1, 5 * 1 + 5 * 0, 5 * 1 + 5 * 0, 5 * 0 + 5 * 1, 5 * 3 + 5 * 1] =
    [5, 5, 5, 5, 5, 20] := by
  decide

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

/-- Theorem 21: Minor precedence and Confirmed soundness when complete and 0 Critical / 0 Major. -/
theorem verdict_minor_and_confirmed (mi p : Nat) (hmi : mi > 0) (hp : p > 0) :
    reduceVerdict 0 0 0 0 mi p = .AUDIT_CONFIRMED_WITH_MINOR_NOTES ∧
    reduceVerdict 0 0 0 0 0 p = .AUDIT_CONFIRMED := by
  unfold reduceVerdict
  exact ⟨by simp [hmi], by simp [hp]⟩

/-- Theorem 22: Concrete X-U2-T2b tally (0 missing, 0 empty, 0 CRIT, 0 MAJ, 4 MIN, 6 PASS)
    reduces uniquely to AUDIT_CONFIRMED_WITH_MINOR_NOTES (2 OPEN findings orthogonal). -/
theorem concrete_xu2_t2b_verdict :
    reduceVerdict 0 0 0 0 4 6 = .AUDIT_CONFIRMED_WITH_MINOR_NOTES := by
  rfl

#print axioms pure_gauge_trace_identity
#print axioms em_stress_tensor_4d_traceless
#print axioms hgg_trace_annihilates_eta
#print axioms tt_decoupling_exact
#print axioms fermion_contact_onshell_cancellation
#print axioms onshell_gauge_shift_invariance
#print axioms graviton_only_collinearity
#print axioms photon_ward_s_channel_vanishes
#print axioms combined_ward_uniqueness
#print axioms exact_row_cramer_sym
#print axioms exact_row_cramer_gen
#print axioms gram_2x2_discriminant_nonneg
#print axioms gram_2row_lagrange_psd
#print axioms gram_graviton_only_singular
#print axioms gram_photon_only_singular
#print axioms cond_vs_trace_sq_over_det_gap
#print axioms u2t2b_grid_and_xi_k2_exact
#print axioms verdict_incomplete_precedence
#print axioms verdict_critical_precedence
#print axioms verdict_major_precedence
#print axioms verdict_minor_and_confirmed
#print axioms concrete_xu2_t2b_verdict

end AuditU2T2b
