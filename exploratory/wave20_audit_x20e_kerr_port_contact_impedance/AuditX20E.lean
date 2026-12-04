/-
Audit X20E certificates (pure Init, Lean 4.36.0).

Covered:
* Cost kinematics of the probe-pair sector: for every integer j >= 2, k >= 1 the
  scalar cost 2k f = 2k^2 + j(j+1) is at least 7k, the shear cost
  2k z = 2k^2 + (j-1)(j+2) is at least 6k, every pair costs at least 13/2
  (attained), and so no pair is on shell with the cost-3 probe.
* Gain disk: the cleared identity behind G|R_w| <= 1 for R_w = (1-Z)/(1+Z),
  its real endpoint D = (G-1)/(G+1), the fact that a purely reactive Z never
  passes for G > 1, and the ray lemma: Lambda * Z_b with
  C^2 (Re Z_b)^2 < |Z_b|^2 stays outside the disk for every Lambda.
* Rational brackets for the frozen headline numbers (largest band D_need,
  weakest witness D_need, contact 0.003, historical proxy window).
* The frozen 12bc495 decision rules as a Boolean function: the literal
  outcome is UNDERDETERMINED, a steelmanned derived Dirichlet Re Z0 = 0
  without a derived Lambda is still UNDERDETERMINED, and MIRROR needs a
  derived Lambda.
Not covered: the Brown-York tensor, the bath impedance, the port scan, the
Wigner symbols and every floating-point gain (these are numerical, in Python).
-/

namespace AuditX20E

/-! ## Cost kinematics -/

theorem scalar_floor (j k : Nat) (hj : 2 ≤ j) (hk : 1 ≤ k) :
    7 * k ≤ 2 * (k * k) + j * (j + 1) := by
  have h6 : 2 * 3 ≤ j * (j + 1) := Nat.mul_le_mul hj (by omega)
  have hc : k = 1 ∨ k = 2 ∨ k = 3 ∨ 4 ≤ k := by omega
  rcases hc with h | h | h | h
  · subst h; omega
  · subst h; omega
  · subst h; omega
  · have : 4 * k ≤ k * k := Nat.mul_le_mul_right k h
    omega

theorem shear_floor (j k : Nat) (hj : 2 ≤ j) (hk : 1 ≤ k) :
    6 * k ≤ 2 * (k * k) + (j - 1) * (j + 2) := by
  have h4 : 1 * 4 ≤ (j - 1) * (j + 2) := Nat.mul_le_mul (by omega) (by omega)
  have hc : k = 1 ∨ k = 2 ∨ 3 ≤ k := by omega
  rcases hc with h | h | h
  · subst h; omega
  · subst h; omega
  · have : 3 * k ≤ k * k := Nat.mul_le_mul_right k h
    omega

/-- Pair cost f + z >= 13/2, cleared by 2 k k2. -/
theorem pair_floor (j k j2 k2 : Nat) (hj : 2 ≤ j) (hk : 1 ≤ k) (hj2 : 2 ≤ j2) (hk2 : 1 ≤ k2) :
    13 * (k * k2) ≤ k2 * (2 * (k * k) + j * (j + 1)) + k * (2 * (k2 * k2) + (j2 - 1) * (j2 + 2)) := by
  have hA := Nat.mul_le_mul_left k2 (scalar_floor j k hj hk)
  have hB := Nat.mul_le_mul_left k (shear_floor j2 k2 hj2 hk2)
  generalize 2 * (k * k) + j * (j + 1) = A at hA ⊢
  generalize 2 * (k2 * k2) + (j2 - 1) * (j2 + 2) = B at hB ⊢
  have e1 : k2 * (7 * k) = 7 * (k * k2) := by
    rw [Nat.mul_left_comm, Nat.mul_comm k2 k]
  have e2 : k * (6 * k2) = 6 * (k * k2) := by
    rw [Nat.mul_left_comm]
  omega

/-- The floor is attained at scalar (j, k) = (2, 2) with shear (2, 1). -/
theorem pair_floor_sharp :
    13 * (2 * 1) = 1 * (2 * (2 * 2) + 2 * (2 + 1)) + 2 * (2 * (1 * 1) + (2 - 1) * (2 + 2)) := by
  decide

/-- No pair is on shell with the cost-3 probe: f + z > 3. -/
theorem no_onshell (j k j2 k2 : Nat) (hj : 2 ≤ j) (hk : 1 ≤ k) (hj2 : 2 ≤ j2) (hk2 : 1 ≤ k2) :
    6 * (k * k2) < k2 * (2 * (k * k) + j * (j + 1)) + k * (2 * (k2 * k2) + (j2 - 1) * (j2 + 2)) := by
  have h := pair_floor j k j2 k2 hj hk hj2 hk2
  have hp : 1 * 1 ≤ k * k2 := Nat.mul_le_mul hk hk2
  omega

/-! ## Gain disk -/

theorem sq_nonneg (x : Rat) : 0 ≤ x * x := by
  rcases (Rat.le_total : (0 : Rat) ≤ x ∨ x ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have := Rat.mul_nonneg h' h'
    grind

/-- (G^2 - 1) (G^2 |1 - Z|^2 - |1 + Z|^2) = ((G^2-1)x - (G^2+1))^2 + ((G^2-1)y)^2 - 4G^2. -/
theorem disk_identity (G x y : Rat) :
    (G * G - 1) * (G * G * ((1 - x) * (1 - x) + y * y) - ((1 + x) * (1 + x) + y * y))
      = ((G * G - 1) * x - (G * G + 1)) * ((G * G - 1) * x - (G * G + 1))
        + ((G * G - 1) * y) * ((G * G - 1) * y) - 4 * (G * G) := by
  grind

/-- The left real endpoint D = (G - 1)/(G + 1) satisfies G (1 - D) = 1 + D. -/
theorem endpoint (G D : Rat) (h : D * (G + 1) = G - 1) : G * (1 - D) = 1 + D := by
  grind

/-- A purely reactive Z = i y never satisfies G |R_w| <= 1 when G > 1. -/
theorem reactive_fails (G y : Rat) (hG : 1 < G) :
    0 < G * G * (1 + y * y) - (1 + y * y) := by
  have hy := sq_nonneg y
  have hG2 : 0 < G * G - 1 := by
    have := Rat.mul_pos (by grind : (0 : Rat) < G - 1) (by grind : (0 : Rat) < G + 1)
    grind
  have hp : 0 < (G * G - 1) * (1 + y * y) := Rat.mul_pos hG2 (by grind)
  grind

/-- Ray lemma. Z = Lambda (a + i b) with Re Z0 = 0. The disk in the form
(x - C)^2 + y^2 <= C^2 - 1 is never entered, for any Lambda = t, when
C^2 a^2 < a^2 + b^2 (that is, cos(arg Z_b) < 1/C or a <= 0). -/
theorem ray_outside (a b C t : Rat) (hS : 0 < a * a + b * b)
    (hdisc : C * C * (a * a) < a * a + b * b) :
    0 < (t * a - C) * (t * a - C) + (t * b) * (t * b) - (C * C - 1) := by
  generalize hQ : (t * a - C) * (t * a - C) + (t * b) * (t * b) - (C * C - 1) = Q
  generalize hSdef : a * a + b * b = S at hS hdisc
  have hid : S * Q = (S * t - C * a) * (S * t - C * a) + S - C * C * (a * a) := by
    subst hQ; subst hSdef; grind
  have hsq := sq_nonneg (S * t - C * a)
  have hpos : 0 < S * Q := by grind
  apply Classical.byContradiction
  intro hn
  have hle : 0 ≤ -Q := by grind
  have := Rat.mul_nonneg (by grind : (0 : Rat) ≤ S) hle
  grind

/-! ## Rational brackets for the frozen headline numbers -/

/-- The 0.003 contact exceeds the largest band D_need 2.652368271342364e-3 (20E frozen). -/
theorem contact_clears_largest_band :
    (2652368271342364 : Rat) / 1000000000000000000 < 3 / 1000 := by
  decide +kernel

/-- D = (G - 1)/(G + 1) for the largest band gain G = 1.005318844075952 lies in
[2.6523682e-3, 2.6523683e-3]. -/
theorem largest_band_bracket :
    (26523682 : Rat) / 10000000000 * (1005318844075952 / 1000000000000000 + 1)
        ≤ 1005318844075952 / 1000000000000000 - 1 ∧
    (1005318844075952 : Rat) / 1000000000000000 - 1
        ≤ 26523683 / 10000000000 * (1005318844075952 / 1000000000000000 + 1) := by
  decide +kernel

/-- Weakest witness: G = 1.0000019982129915 gives D in [9.991054975e-7, 9.991054976e-7]. -/
theorem weakest_witness_bracket :
    (9991054975 : Rat) / 10000000000000000 * (10000019982129915 / 10000000000000000 + 1)
        ≤ 10000019982129915 / 10000000000000000 - 1 ∧
    (10000019982129915 : Rat) / 10000000000000000 - 1
        ≤ 9991054976 / 10000000000000000 * (10000019982129915 / 10000000000000000 + 1) := by
  decide +kernel

/-- Contact 0.003 gives |R| = 997/1003 in [0.9940179, 0.9940180]. -/
theorem contact_reflection_bracket :
    (9940179 : Rat) / 10000000 * 1003 ≤ 997 ∧ (997 : Rat) ≤ 9940180 / 10000000 * 1003 := by
  decide +kernel

/-- The historical proxy p = 0.9704954694189286 allows Re Z up to (1-p)/(1+p) in
[0.014973153, 0.014973154], above the 0.003 contact. -/
theorem proxy_window :
    (3 : Rat) / 1000 * (1 + 9704954694189286 / 10000000000000000) < 1 - 9704954694189286 / 10000000000000000 ∧
    (14973153 : Rat) / 1000000000 * (1 + 9704954694189286 / 10000000000000000)
        ≤ 1 - 9704954694189286 / 10000000000000000 ∧
    (1 : Rat) - 9704954694189286 / 10000000000000000
        ≤ 14973154 / 1000000000 * (1 + 9704954694189286 / 10000000000000000) := by
  decide +kernel

/-! ## The frozen decision rules (12bc495), read literally -/

inductive Outcome
  | mirror | weakAbsorberPass | totalAbsorber | underdetermined | unclassified
  deriving DecidableEq, Repr

/-- Arguments: derived Re Z0 on the band; derived Lambda below 1e60; derived |R|;
matched detectability floor exists; an admissible law fails a guarded witness;
an admissible law clears every D_need. -/
def classify (reZ0 lam refl floor fails clears : Bool) : Outcome :=
  if reZ0 && lam then .mirror
  else if reZ0 && floor then .weakAbsorberPass
  else if refl && floor then .totalAbsorber
  else if fails && clears then .underdetermined
  else .unclassified

/-- The facts 20E and this audit establish: nothing derived, no matched floor,
Re Z0 = 0 fails a guarded witness, Re Z0 = 0.003 clears every D_need. -/
theorem literal_outcome : classify false false false false true true = .underdetermined := by
  decide

/-- Steelman: grant a derived Dirichlet Re Z0 = 0 but no derived Lambda. -/
theorem steelman_dirichlet : classify true false false false true true = .underdetermined := by
  decide

theorem mirror_needs_lambda :
    ∀ a b c d e f : Bool, classify a b c d e f = .mirror → b = true := by
  decide

end AuditX20E

#print axioms AuditX20E.scalar_floor
#print axioms AuditX20E.shear_floor
#print axioms AuditX20E.pair_floor
#print axioms AuditX20E.pair_floor_sharp
#print axioms AuditX20E.no_onshell
#print axioms AuditX20E.sq_nonneg
#print axioms AuditX20E.disk_identity
#print axioms AuditX20E.endpoint
#print axioms AuditX20E.reactive_fails
#print axioms AuditX20E.ray_outside
#print axioms AuditX20E.contact_clears_largest_band
#print axioms AuditX20E.largest_band_bracket
#print axioms AuditX20E.weakest_witness_bracket
#print axioms AuditX20E.contact_reflection_bracket
#print axioms AuditX20E.proxy_window
#print axioms AuditX20E.literal_outcome
#print axioms AuditX20E.steelman_dirichlet
#print axioms AuditX20E.mirror_needs_lambda
