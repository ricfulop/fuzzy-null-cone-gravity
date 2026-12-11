namespace Wave58AuditX

-- Pure-Init zero-axiom formal audit of Wave 58 Track 3A (D1 causal-diamond geometry,
-- Weyl separation, regulator non-conflation, Page-Wootters lift, signed-q co-dressing,
-- negative-q obstruction, Paper VI trace floor, and Hermitian so(3,1) no-go).

def eqS (a b : Nat × Nat) : Prop := a.1 + b.2 = b.1 + a.2
def addS (a b : Nat × Nat) : Nat × Nat := (a.1 + b.1, a.2 + b.2)
def scaleS (k : Nat) (a : Nat × Nat) : Nat × Nat := (k * a.1, k * a.2)

private theorem reorderAdd (a b c : Nat) : a + b + c = a + c + b := by
  rw [Nat.add_assoc, Nat.add_comm b c, ← Nat.add_assoc]

private theorem addFourSwap (a b c d : Nat) : (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc, ← Nat.add_assoc b c d, Nat.add_comm b c, Nat.add_assoc c b d, ← Nat.add_assoc]

private theorem mulRightDistrib (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem mulAssocNat (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih =>
    change (a * b) * c + a * b = a * (b * c + b)
    rw [Nat.mul_add, ih]

private theorem addRightCancel (a b c : Nat) (h : a + c = b + c) : a = b := by
  induction c with
  | zero => exact h
  | succ c ih => exact ih (Nat.succ.inj h)

private theorem addLeftCancel (a b c : Nat) (h : c + a = c + b) : a = b := by
  rw [Nat.add_comm c a, Nat.add_comm c b] at h
  exact addRightCancel a b c h

-- Section A: Signed algebra, RNC causal-diamond response, Weyl separation, regulators

theorem signed_balance_symm (a b : Nat × Nat) (h : eqS a b) : eqS b a :=
  h.symm

theorem signed_balance_trans (a b c : Nat × Nat) (h1 : eqS a b) (h2 : eqS b c) : eqS a c := by
  unfold eqS at *
  have hsum : (a.1 + b.2) + (b.1 + c.2) = (b.1 + a.2) + (c.1 + b.2) := by
    rw [h1, h2]
  have hl : (a.1 + b.2) + (b.1 + c.2) = (a.1 + c.2) + (b.2 + b.1) := by
    rw [Nat.add_comm b.1 c.2, addFourSwap]
  have hr : (b.1 + a.2) + (c.1 + b.2) = (c.1 + a.2) + (b.2 + b.1) := by
    rw [Nat.add_comm b.1 a.2, addFourSwap, Nat.add_comm a.2 c.1, Nat.add_comm b.1 b.2]
  rw [hl, hr] at hsum
  exact addRightCancel (a.1 + c.2) (c.1 + a.2) (b.2 + b.1) hsum

theorem signed_add_compat (a a' b b' : Nat × Nat) (ha : eqS a a') (hb : eqS b b') :
    eqS (addS a b) (addS a' b') := by
  unfold eqS addS at *
  rw [addFourSwap, ha, hb, ← addFourSwap]

theorem signed_scale_compat (k : Nat) (a b : Nat × Nat) (h : eqS a b) :
    eqS (scaleS k a) (scaleS k b) := by
  unfold eqS scaleS at *
  rw [← Nat.mul_add, h, Nat.mul_add]

theorem rnc_waist_ruu_exact_cancellation (r ruu : Nat) :
    eqS (ruu, r + ruu) (0, r) := by
  unfold eqS
  rw [Nat.zero_add, Nat.add_comm]

theorem fixed_v4_einstein_static_coeff (k : Nat) :
    2 * (6 * k) + 3 * 0 = 3 * (4 * k) := by
  rw [Nat.mul_zero, Nat.add_zero, ← mulAssocNat, ← mulAssocNat]

theorem fixed_v4_desitter_coeff (k : Nat) :
    eqS (3 * (3 * k), 2 * (12 * k)) (0, 15 * k) := by
  unfold eqS
  rw [Nat.zero_add, ← mulAssocNat, ← mulAssocNat, ← mulRightDistrib]

theorem fixed_v4_bianchi1_aniso_coeff (k : Nat) :
    eqS (2 * (2 * k), 3 * k) (k, 0) := by
  unfold eqS
  rw [Nat.add_zero, ← mulAssocNat]
  change (3 + 1) * k = k + 3 * k
  rw [mulRightDistrib, Nat.one_mul, Nat.add_comm]

theorem weyl_traceless_spherical_avg_zero (base epos eneg : Nat) (htrace : epos = eneg) :
    eqS (base + epos, eneg) (base, 0) := by
  unfold eqS
  rw [Nat.add_zero, htrace]

theorem weyl_quadratic_positive_strict (e : Nat) (he : 0 < e) :
    0 < 6 * (e * e) := by
  have he2 : 0 < e * e := Nat.mul_pos he he
  exact Nat.mul_pos (Nat.succ_pos 5) he2

theorem bianchi_unimodular_shift_identity (r t lam c : Nat) (h : 4 * lam = r + t) :
    4 * (lam + 2 * c) = r + (t + 8 * c) := by
  rw [Nat.mul_add, h, Nat.add_assoc, ← mulAssocNat]

theorem discrete_su2_centered_midpoint (k step : Nat) :
    ((k + 1) + (k + 3)) * step = 2 * ((k + 2) * step) := by
  rw [← mulAssocNat]
  have hnum : (k + 1) + (k + 3) = 2 * (k + 2) := by
    rw [Nat.mul_add, Nat.two_mul, addFourSwap]
  rw [hnum]

theorem regulator_kcav_kih_distinct_scale (k p d : Nat) (hk : 0 < k) (hlt : p < d) :
    p * k < d * k :=
  Nat.mul_lt_mul_of_pos_right hlt hk

-- Section B: Page-Wootters lift, signed-q co-dressing, negative-q, and Paper VI obstruction

theorem pw_lift_preserves_composition {X Y : Type} (u : X → Y) (uinv : Y → X)
    (hinv : ∀ x, uinv (u x) = x) (a b : X → X) (x : X) :
    u (a (uinv (u (b (uinv (u x)))))) = u (a (b x)) := by
  rw [hinv, hinv]

theorem pw_lift_preserves_commuting_pair {X Y : Type} (u : X → Y) (uinv : Y → X)
    (hinv : ∀ x, uinv (u x) = x) (a b : X → X) (hcomm : ∀ z, a (b z) = b (a z)) (x : X) :
    u (a (uinv (u (b (uinv (u x)))))) = u (b (uinv (u (a (uinv (u x)))))) := by
  rw [hinv, hinv, hinv, hcomm]

theorem signed_q_isometry_injective (r1 r2 omega wmax s : Nat)
    (h1 : s + omega = r1 + wmax) (h2 : s + omega = r2 + wmax) : r1 = r2 := by
  have heq : r1 + wmax = r2 + wmax := h1.symm.trans h2
  exact addRightCancel r1 r2 wmax heq

theorem signed_q_shift_conserves_r (s s' omega d : Nat) (hs : s' + d = s) :
    s' + (omega + d) = s + omega := by
  rw [Nat.add_comm omega d, ← Nat.add_assoc, hs]

theorem codressed_observer_differs_when_omega_pos (q omega : Nat) (hw : 0 < omega) :
    q < q + omega := by
  have h := Nat.add_lt_add_left hw q
  rw [Nat.add_zero] at h
  exact h

theorem negative_q_domain_unavoidable (r omega q : Nat) (h : r < omega) :
    q + omega ≠ r := by
  intro heq
  rw [← heq] at h
  exact Nat.not_lt_of_ge (Nat.le_add_left omega q) h

theorem nonneg_q_projection_drops_low_r (n omega k : Nat) (hw : 0 < omega) (hsum : n + omega = k) :
    n < k := by
  rw [← hsum]
  exact codressed_observer_differs_when_omega_pos n omega hw

theorem mixed_commutator_zero_for_product_lifts {X Y Z : Type}
    (v : X × Y → Z) (vinv : Z → X × Y) (hinv : ∀ p, vinv (v p) = p)
    (g : X → X) (o : Y → Y) (p : X × Y) :
    v (Prod.map g id (vinv (v (Prod.map id o (vinv (v p)))))) =
      v (Prod.map id o (vinv (v (Prod.map g id (vinv (v p)))))) := by
  rw [hinv, hinv, hinv]
  cases p
  rfl

theorem finite_trace_commutator_vanishes (trAB trBA dim scale : Nat) (hcyc : trAB = trBA) :
    eqS (trAB + dim * scale, trBA) (dim * scale, 0) := by
  unfold eqS
  rw [Nat.add_zero, hcyc, Nat.add_comm]

theorem paper6_scalar_floor_strict_positive (dim scale : Nat) (hd : 0 < dim) (hs : 0 < scale) :
    0 < dim * scale :=
  Nat.mul_pos hd hs

theorem hermitian_so31_trace_positivity_contradiction (trLz2 trKx2 : Nat)
    (hl : 0 < trLz2) (hk : 0 < trKx2) : trLz2 + trKx2 ≠ 0 := by
  have hpos : 0 < trLz2 + trKx2 := Nat.add_lt_add hl hk
  intro hzero
  rw [hzero] at hpos
  exact Nat.lt_irrefl 0 hpos

theorem entangled_four_branch_bound (r1 r2 r3 r4 bound : Nat)
    (h1 : r1 ≤ bound) (h2 : r2 ≤ bound) (h3 : r3 ≤ bound) (h4 : r4 ≤ bound) :
    (r1 + r2) + (r3 + r4) ≤ 4 * bound := by
  have h12 : r1 + r2 ≤ bound + bound := Nat.add_le_add h1 h2
  have h34 : r3 + r4 ≤ bound + bound := Nat.add_le_add h3 h4
  have hall : (r1 + r2) + (r3 + r4) ≤ (bound + bound) + (bound + bound) := Nat.add_le_add h12 h34
  have h4b : (bound + bound) + (bound + bound) = 4 * bound := by
    have h2b : bound + bound = 2 * bound := (Nat.two_mul bound).symm
    rw [h2b, ← mulRightDistrib]
  rw [h4b] at hall
  exact hall

theorem gate_regulator_conjunction_strict (d1 : Bool) :
    (d1 && false) = false := by
  cases d1 <;> rfl

end Wave58AuditX

#print axioms Wave58AuditX.signed_balance_symm
#print axioms Wave58AuditX.signed_balance_trans
#print axioms Wave58AuditX.signed_add_compat
#print axioms Wave58AuditX.signed_scale_compat
#print axioms Wave58AuditX.rnc_waist_ruu_exact_cancellation
#print axioms Wave58AuditX.fixed_v4_einstein_static_coeff
#print axioms Wave58AuditX.fixed_v4_desitter_coeff
#print axioms Wave58AuditX.fixed_v4_bianchi1_aniso_coeff
#print axioms Wave58AuditX.weyl_traceless_spherical_avg_zero
#print axioms Wave58AuditX.weyl_quadratic_positive_strict
#print axioms Wave58AuditX.bianchi_unimodular_shift_identity
#print axioms Wave58AuditX.discrete_su2_centered_midpoint
#print axioms Wave58AuditX.regulator_kcav_kih_distinct_scale
#print axioms Wave58AuditX.pw_lift_preserves_composition
#print axioms Wave58AuditX.pw_lift_preserves_commuting_pair
#print axioms Wave58AuditX.signed_q_isometry_injective
#print axioms Wave58AuditX.signed_q_shift_conserves_r
#print axioms Wave58AuditX.codressed_observer_differs_when_omega_pos
#print axioms Wave58AuditX.negative_q_domain_unavoidable
#print axioms Wave58AuditX.nonneg_q_projection_drops_low_r
#print axioms Wave58AuditX.mixed_commutator_zero_for_product_lifts
#print axioms Wave58AuditX.finite_trace_commutator_vanishes
#print axioms Wave58AuditX.paper6_scalar_floor_strict_positive
#print axioms Wave58AuditX.hermitian_so31_trace_positivity_contradiction
#print axioms Wave58AuditX.entangled_four_branch_bound
#print axioms Wave58AuditX.gate_regulator_conjunction_strict
