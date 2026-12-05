/-
  AuditC3.lean — Pure-Init Lean 4.36.0 machine-checked formalization for the
  Wave 25 X-C3 cross-lab audit of SU(5) x Z_k and SM x Z_3 discrete gauge
  symmetries (Tate-Shafarevich / multi-section F-theory charge classification).

  Covers:
  1. Universal q(QQQL) + q(mu) = 0 (mod k) law for ALL k > 0 in SU(5) x Z_k.
  2. Universal corollary: allowing both Yukawas and bare mu forces bare QQQL.
  3. Exact SU(5) x Z_3 strict Tier A witness (1, 0, 1, 2) mod 3 (refuting
     the overbroad Z3-only proton-safety kill), including SU(5)^2 x Z_3 and
     grav^2 x Z_3 discrete anomaly cancellation and Dirac neutrino compatibility.
  4. Exhaustive Z_3^4 (81-tuple) classification of SU(5) x Z_3.
  5. Exact direct SM x Z_3 Baryon Triality (B_3) witness (0, 2, 1, 2, 2, 1, 2)
     forbidding both dim-4 UDD and dim-5 QQQL / uude simultaneously.
  6. Superior anomaly-free SU(5) x Z_4 witness (1, 3, 2, 0) mod 4 forbidding
     dim-4 RPV, bilinear LH_u, AND bare dim-5 QQQL simultaneously.
  7. Universal all-orders S_2^n protection theorem: under a charge-2 mu-singlet
     S_2, dim-4 RPV and bilinear LH_u remain forbidden to ALL orders n : Nat.
  8. Exhaustive Z_4^4 (256-tuple) classification of SU(5) x Z_4.
  9. Exact SU(5) center coprimality for Z_2, Z_3, Z_4 (zero center quotient).
-/

namespace AuditC3

/-- Theorem 1: Universal SU(5) x Z_k law for ALL k > 0.
    If Up Yukawa (2*q10 + qHu) = 0 mod k and Down Yukawa (q10 + q5m + qHd) = 0 mod k,
    then q(QQQL) + q(mu) = (3*q10 + q5m) + (qHu + qHd) = 0 mod k. -/
theorem c3_su5_qqql_plus_mu_zero_mod_k
    {k q10 q5m qHu qHd : Nat}
    (hUp : (2 * q10 + qHu) % k = 0)
    (hDown : (q10 + q5m + qHd) % k = 0) :
    ((3 * q10 + q5m) + (qHu + qHd)) % k = 0 := by
  have hsum : (3 * q10 + q5m) + (qHu + qHd) = (2 * q10 + qHu) + (q10 + q5m + qHd) := by
    omega
  rw [hsum, Nat.add_mod, hUp, hDown]
  simp

/-- Theorem 2: Universal corollary — allowing both Yukawas AND bare mu (qHu+qHd = 0 mod k)
    automatically forces bare dim-5 QQQL (3*q10 + q5m = 0 mod k) for ALL k > 0. -/
theorem c3_su5_bare_mu_forces_qqql_mod_k
    {k q10 q5m qHu qHd : Nat}
    (hUp : (2 * q10 + qHu) % k = 0)
    (hDown : (q10 + q5m + qHd) % k = 0)
    (hMu : (qHu + qHd) % k = 0) :
    (3 * q10 + q5m) % k = 0 := by
  have h := c3_su5_qqql_plus_mu_zero_mod_k hUp hDown
  rw [Nat.add_mod, hMu, Nat.add_zero, Nat.mod_mod] at h
  exact h

/-- Theorem 3: Exact SU(5) x Z_3 strict Tier A witness (1, 0, 1, 2) mod 3.
    Allows Up/Down Yukawas, bare mu, and Dirac neutrino (q_nu = 2);
    forbids ALL dim-4 RPV (10 5bar^2) and bilinear LH_u (5bar 5_Hu);
    cancels SU(5)^2 x Z_3 and grav^2 x Z_3 (with and without 3 nu^c) mod 3. -/
theorem c3_su5_z3_strict_tierA_witness :
    let q10 := 1; let q5m := 0; let qHu := 1; let qHd := 2; let qNu := 2
    (2 * q10 + qHu) % 3 = 0 ∧
    (q10 + q5m + qHd) % 3 = 0 ∧
    (qHu + qHd) % 3 = 0 ∧
    (q5m + qHu + qNu) % 3 = 0 ∧
    (q10 + 2 * q5m) % 3 ≠ 0 ∧
    (q5m + qHu) % 3 ≠ 0 ∧
    (3 * (3 * q10 + q5m) + (qHu + qHd)) % 3 = 0 ∧
    (3 * (10 * q10 + 5 * q5m) + 5 * (qHu + qHd)) % 3 = 0 ∧
    (3 * (10 * q10 + 5 * q5m + qNu) + 5 * (qHu + qHd)) % 3 = 0 := by
  decide

-- Helper enumerators over Z_k^4
def isAnomFreeTierABareMu (k q10 q5m qHu qHd : Nat) : Bool :=
  (2 * q10 + qHu) % k == 0 &&
  (q10 + q5m + qHd) % k == 0 &&
  (qHu + qHd) % k == 0 &&
  (q10 + 2 * q5m) % k != 0 &&
  (q5m + qHu) % k != 0 &&
  (3 * (3 * q10 + q5m) + (qHu + qHd)) % k == 0

def isAnomFreeDim5SafeDressed (k q10 q5m qHu qHd : Nat) : Bool :=
  let qMu := (qHu + qHd) % k
  let g := Nat.gcd qMu k
  (2 * q10 + qHu) % k == 0 &&
  (q10 + q5m + qHd) % k == 0 &&
  qMu != 0 &&
  (3 * q10 + q5m) % k != 0 &&
  g > 1 &&
  (q10 + 2 * q5m) % g != 0 &&
  (q5m + qHu) % g != 0 &&
  (3 * (3 * q10 + q5m) + (qHu + qHd)) % k == 0

-- Note: Fin k universal decidability exhaustively verifies all k^4 tuples without list allocation.

/-- Theorem 4: Complete exhaustive Z_3^4 (81-tuple) SU(5) x Z_3 classification.
    Over ALL (a,b,c,d) in (Fin 3)^4, the exact set of anomaly-free strict-Tier-A
    bare-mu witnesses is {(1,0,1,2), (2,0,2,1)}, and ZERO tuples forbid bare QQQL
    while keeping all-orders mu-singlet Tier A safety. -/
theorem c3_su5_z3_exhaustive_classification :
    (∀ a b c d : Fin 3,
      isAnomFreeTierABareMu 3 a.val b.val c.val d.val = true ↔
        ((a.val = 1 ∧ b.val = 0 ∧ c.val = 1 ∧ d.val = 2) ∨
         (a.val = 2 ∧ b.val = 0 ∧ c.val = 2 ∧ d.val = 1))) ∧
    (∀ a b c d : Fin 3,
      isAnomFreeDim5SafeDressed 3 a.val b.val c.val d.val = false) := by
  decide

/-- Theorem 5: Direct SM x Z_3 Baryon Triality (B_3) witness (0, 2, 1, 2, 2, 1, 2) mod 3.
    Allows all 3 SM Yukawas + mu; forbids dim-4 UDD AND both dim-5 QQQL and uude;
    cancels SU(3)^2 x Z_3 and SU(2)^2 x Z_3 anomalies for 3 generations + N_H = 1. -/
theorem c3_sm_z3_baryon_triality_witness :
    let qQ := 0; let qu := 2; let qd := 1; let qL := 2; let qe := 2; let qHu := 1; let qHd := 2
    (qQ + qu + qHu) % 3 = 0 ∧
    (qQ + qd + qHd) % 3 = 0 ∧
    (qL + qe + qHd) % 3 = 0 ∧
    (qHu + qHd) % 3 = 0 ∧
    (qu + 2 * qd) % 3 ≠ 0 ∧
    (3 * qQ + qL) % 3 ≠ 0 ∧
    (2 * qu + qd + qe) % 3 ≠ 0 ∧
    (3 * (2 * qQ + qu + qd)) % 3 = 0 ∧
    (3 * (3 * qQ + qL) + (qHu + qHd)) % 3 = 0 := by
  decide

/-- Theorem 6: Superior anomaly-free SU(5) x Z_4 witness (1, 3, 2, 0) mod 4.
    Allows Up/Down Yukawas; forbids dim-4 RPV (charge 3), bilinear LH_u (charge 1),
    AND bare dim-5 QQQL (charge 2); allows S_2 * 5_Hu * 5bar_Hd (charge 2+2+0 = 0 mod 4);
    cancels SU(5)^2 x Z_4 discrete anomaly mod 4. -/
theorem c3_su5_z4_superior_dim5_safe_witness :
    let q10 := 1; let q5m := 3; let qHu := 2; let qHd := 0; let qS2 := 2
    (2 * q10 + qHu) % 4 = 0 ∧
    (q10 + q5m + qHd) % 4 = 0 ∧
    (q10 + 2 * q5m) % 4 = 3 ∧
    (q5m + qHu) % 4 = 1 ∧
    (3 * q10 + q5m) % 4 = 2 ∧
    (qHu + qHd) % 4 = 2 ∧
    (qS2 + qHu + qHd) % 4 = 0 ∧
    (qS2 + 2 * (q5m + qHu)) % 4 = 0 ∧
    (3 * (3 * q10 + q5m) + (qHu + qHd)) % 4 = 0 := by
  decide

/-- Theorem 7: Universal all-orders S_2^n protection for SU(5) x Z_4 (1, 3, 2, 0).
    For EVERY n : Nat, dressing dim-4 RPV (charge 3) or bilinear LH_u (charge 1)
    with n insertions of the charge-2 mu-singlet S_2 remains strictly forbidden mod 4. -/
theorem c3_su5_z4_s2_all_orders_protection (n : Nat) :
    (2 * n + 3) % 4 ≠ 0 ∧ (2 * n + 1) % 4 ≠ 0 := by
  omega

/-- Theorem 8: Complete exhaustive Z_4^4 (256-tuple) SU(5) x Z_4 classification.
    Over ALL (a,b,c,d) in (Fin 4)^4:
    - Exact bare-mu witnesses (all 3 allow bare QQQL):
        faithful order-4 {(1,1,2,2), (3,3,2,2)} plus non-faithful Z_2 embedding (2,2,0,0);
    - Exact dim-5-forbidding, S_2-all-orders-safe witnesses (both faithful order-4):
        {(1,3,2,0), (3,1,2,0)}. -/
theorem c3_su5_z4_exhaustive_classification :
    (∀ a b c d : Fin 4,
      isAnomFreeTierABareMu 4 a.val b.val c.val d.val = true ↔
        ((a.val = 1 ∧ b.val = 1 ∧ c.val = 2 ∧ d.val = 2) ∨
         (a.val = 2 ∧ b.val = 2 ∧ c.val = 0 ∧ d.val = 0) ∨
         (a.val = 3 ∧ b.val = 3 ∧ c.val = 2 ∧ d.val = 2))) ∧
    (∀ a b c d : Fin 4,
      isAnomFreeDim5SafeDressed 4 a.val b.val c.val d.val = true ↔
        ((a.val = 1 ∧ b.val = 3 ∧ c.val = 2 ∧ d.val = 0) ∨
         (a.val = 3 ∧ b.val = 1 ∧ c.val = 2 ∧ d.val = 0))) := by
  decide

/-- Theorem 9: Exact SU(5) center coprimality for Z_2, Z_3, Z_4 (zero center quotient). -/
theorem c3_su5_center_coprime_z2_z3_z4 :
    Nat.gcd 5 2 = 1 ∧ Nat.gcd 5 3 = 1 ∧ Nat.gcd 5 4 = 1 := by
  decide

end AuditC3

#print axioms AuditC3.c3_su5_qqql_plus_mu_zero_mod_k
#print axioms AuditC3.c3_su5_bare_mu_forces_qqql_mod_k
#print axioms AuditC3.c3_su5_z3_strict_tierA_witness
#print axioms AuditC3.c3_su5_z3_exhaustive_classification
#print axioms AuditC3.c3_sm_z3_baryon_triality_witness
#print axioms AuditC3.c3_su5_z4_superior_dim5_safe_witness
#print axioms AuditC3.c3_su5_z4_s2_all_orders_protection
#print axioms AuditC3.c3_su5_z4_exhaustive_classification
#print axioms AuditC3.c3_su5_center_coprime_z2_z3_z4
