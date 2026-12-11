namespace Wave57AuditXB1

def EqDiff (a b c d : Nat) : Prop := a + d = c + b

def rem2 : Nat → Nat
  | 0 => 0
  | 1 => 1
  | n + 2 => rem2 n

def rem8 : Nat → Nat
  | 0 => 0
  | 1 => 1
  | 2 => 2
  | 3 => 3
  | 4 => 4
  | 5 => 5
  | 6 => 6
  | 7 => 7
  | n + 8 => rem8 n

private theorem add_shuffle (a b c d : Nat) : (a + b) + (c + d) = (a + c) + (b + d) :=
  calc
    (a + b) + (c + d) = a + (b + (c + d)) := Nat.add_assoc a b (c + d)
    _ = a + ((b + c) + d) := congrArg (a + ·) (Nat.add_assoc b c d).symm
    _ = a + ((c + b) + d) := congrArg (fun n => a + (n + d)) (Nat.add_comm b c)
    _ = a + (c + (b + d)) := congrArg (a + ·) (Nat.add_assoc c b d)
    _ = (a + c) + (b + d) := (Nat.add_assoc a c (b + d)).symm

private theorem right_distrib (a b c : Nat) : a * (b + c) = a * b + a * c := by
  induction c with
  | zero => rfl
  | succ i ih =>
    change a * (b + i) + a = a * b + (a * i + a)
    rw [ih, Nat.add_assoc]

private theorem left_distrib (a b c : Nat) : (a + b) * c = a * c + b * c := by
  induction c with
  | zero => rfl
  | succ i ih =>
    change (a + b) * i + (a + b) = (a * i + a) + (b * i + b)
    rw [ih, add_shuffle]

private theorem mul_assoc_pure (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ i ih =>
    change (a * b) * i + a * b = a * (b * i + b)
    rw [ih, right_distrib]

private theorem mul_zero_left_pure (n : Nat) : 0 * n = 0 := by
  induction n with
  | zero => rfl
  | succ i ih => exact ih

private theorem mul_one_left_pure (n : Nat) : 1 * n = n := by
  induction n with
  | zero => rfl
  | succ i ih =>
    change 1 * i + 1 = i + 1
    rw [ih]

private theorem two_mul_pure (n : Nat) : 2 * n = n + n := by
  have h : 2 * n = (1 + 1) * n := rfl
  rw [h, left_distrib, mul_one_left_pure]

private theorem rem2_add_two_mul (x y : Nat) : rem2 (x + 2 * y) = rem2 x := by
  induction y with
  | zero => rfl
  | succ i ih =>
    change rem2 (x + (2 * i + 2)) = rem2 x
    rw [← Nat.add_assoc x (2 * i) 2]
    exact ih

private theorem rem2_two_mul (q : Nat) : rem2 (2 * q) = 0 := by
  have h := rem2_add_two_mul 0 q
  rw [Nat.zero_add] at h
  exact h

private theorem rem8_eight_mul (q : Nat) : rem8 (8 * q) = 0 := by
  induction q with
  | zero => rfl
  | succ i ih =>
    change rem8 (8 * i + 8) = 0
    exact ih

private theorem sub_add_cancel_pure : ∀ k n : Nat, k ≤ n → (n - k) + k = n := by
  intro k
  induction k with
  | zero =>
    intro n _
    rfl
  | succ i ih =>
    intro n h
    cases n with
    | zero => exact absurd h (Nat.not_succ_le_zero i)
    | succ m =>
      have hm : i ≤ m := Nat.le_of_succ_le_succ h
      rw [Nat.succ_sub_succ m i, ← Nat.add_assoc (m - i) i 1, ih m hm]

private theorem sub_pos_pure : ∀ a b : Nat, a < b → 0 < b - a := by
  intro a
  induction a with
  | zero =>
    intro b h
    exact h
  | succ i ih =>
    intro b h
    cases b with
    | zero => exact absurd h (Nat.not_lt_zero _)
    | succ m =>
      rw [Nat.succ_sub_succ m i]
      exact ih m (Nat.lt_of_succ_lt_succ h)

private theorem mul_sub_two_pure : ∀ a b : Nat, 2 * a - 2 * b = 2 * (a - b) := by
  intro a b
  induction b generalizing a with
  | zero => rfl
  | succ j ih =>
    cases a with
    | zero =>
      rw [Nat.zero_sub, Nat.zero_sub]
    | succ i =>
      rw [Nat.succ_sub_succ i j]
      change (2 * i + 2) - (2 * j + 2) = 2 * (i - j)
      rw [Nat.succ_sub_succ (2 * i + 1) (2 * j + 1), Nat.succ_sub_succ (2 * i) (2 * j), ih i]

private theorem lt_99_35840 : 99 < 35840 := by
  have h : 99 < 99 + (35740 + 1) := Nat.lt_add_of_pos_right (Nat.succ_pos 35740)
  exact h

-- Section A: Exact sequestered shift cancellation and nonlinear breakdown

theorem three_epoch_shift_invariant :
    ∀ w1 w2 w3 r1 r2 r3 c : Nat,
      EqDiff ((w1 + w2 + w3) * (r1 + c))
             (w1 * (r1 + c) + w2 * (r2 + c) + w3 * (r3 + c))
             ((w1 + w2 + w3) * r1)
             (w1 * r1 + w2 * r2 + w3 * r3) := by
  intro w1 w2 w3 r1 r2 r3 c
  unfold EqDiff
  rw [right_distrib (w1 + w2 + w3) r1 c]
  rw [right_distrib w1 r1 c, right_distrib w2 r2 c, right_distrib w3 r3 c]
  rw [left_distrib (w1 + w2) w3 c, left_distrib w1 w2 c]
  rw [add_shuffle (w1 * r1) (w1 * c) (w2 * r2) (w2 * c)]
  rw [add_shuffle (w1 * r1 + w2 * r2) (w1 * c + w2 * c) (w3 * r3) (w3 * c)]
  rw [Nat.add_assoc ((w1 + w2 + w3) * r1)]
  rw [Nat.add_comm ((w1 * c + w2 * c) + w3 * c) (w1 * r1 + w2 * r2 + w3 * r3)]

theorem trace_four_factor_shift :
    ∀ v m r c : Nat,
      EqDiff (4 * (v * (r + c))) (4 * m + 4 * (v * c)) (4 * (v * r)) (4 * m) := by
  intro v m r c
  unfold EqDiff
  rw [right_distrib v r c, right_distrib 4 (v * r) (v * c)]
  rw [Nat.add_assoc (4 * (v * r)), Nat.add_comm (4 * (v * c)) (4 * m)]

theorem linear_four_form_shift_zero :
    ∀ v m r c f : Nat,
      EqDiff (v * (r + c) + f) (m + v * c) (v * r + f) m := by
  intro v m r c f
  unfold EqDiff
  rw [right_distrib v r c]
  calc
    (v * r + v * c + f) + m = (v * r + (v * c + f)) + m := by rw [Nat.add_assoc (v * r)]
    _ = (v * r + (f + v * c)) + m := by rw [Nat.add_comm (v * c) f]
    _ = ((v * r + f) + v * c) + m := by rw [← Nat.add_assoc (v * r) f (v * c)]
    _ = (v * r + f) + (v * c + m) := Nat.add_assoc (v * r + f) (v * c) m
    _ = (v * r + f) + (m + v * c) := by rw [Nat.add_comm (v * c) m]

theorem double_shift_additive :
    ∀ v m r c1 c2 : Nat,
      EqDiff (v * (r + c1 + c2)) (m + v * c1 + v * c2) (v * r) m := by
  intro v m r c1 c2
  unfold EqDiff
  rw [right_distrib v (r + c1) c2, right_distrib v r c1]
  calc
    (v * r + v * c1 + v * c2) + m = v * r + ((v * c1 + v * c2) + m) := by
      rw [Nat.add_assoc (v * r), Nat.add_assoc (v * r)]
    _ = v * r + (m + (v * c1 + v * c2)) := by rw [Nat.add_comm (v * c1 + v * c2) m]
    _ = v * r + (m + v * c1 + v * c2) := by rw [Nat.add_assoc m (v * c1) (v * c2)]

theorem nonlinear_sigma_slope_strict :
    ∀ lam c2 d : Nat, 0 < c2 → 0 < d → 1 + 2 * c2 * lam < 1 + 2 * c2 * (lam + d) := by
  intro lam c2 d hc hd
  rw [right_distrib (2 * c2) lam d, ← Nat.add_assoc 1 (2 * c2 * lam) (2 * c2 * d)]
  have h2c : 0 < 2 * c2 := Nat.mul_pos (Nat.succ_pos 1) hc
  have hterm : 0 < 2 * c2 * d := Nat.mul_pos h2c hd
  exact Nat.lt_add_of_pos_right hterm

theorem nonlinear_flux_mismatch :
    ∀ s0 s1 k : Nat, s0 < s1 → 0 < k → s0 * k < s1 * k := by
  intro s0 s1 k hlt hk
  exact Nat.mul_lt_mul_of_pos_right hlt hk

-- Section B: FLRW causal-diamond volume monotonicity and rational bounds

theorem diamond_volume_monotone :
    ∀ v1 v2 v3 : Nat, v1 ≤ v2 → v1 + v3 ≤ v2 + v3 := by
  intro v1 v2 v3 h
  exact Nat.add_le_add_right h v3

theorem diamond_split_conservation :
    ∀ vPre vPost j : Nat, vPre * j + vPost * j = (vPre + vPost) * j := by
  intro vPre vPost j
  exact (left_distrib vPre vPost j).symm

theorem diamond_untrapped_fraction_bound :
    ∀ vUntrapped vTrapped : Nat, vUntrapped ≤ vUntrapped + vTrapped := by
  intro vUntrapped vTrapped
  exact Nat.le_add_right vUntrapped vTrapped

theorem diamond_weighted_sandwich_lo :
    ∀ w1 w2 w3 lo mid hi : Nat,
      lo ≤ mid → mid ≤ hi →
      (w1 + w2 + w3) * lo ≤ w1 * lo + w2 * mid + w3 * hi := by
  intro w1 w2 w3 lo mid hi h1 h2
  rw [left_distrib (w1 + w2) w3 lo, left_distrib w1 w2 lo]
  have hlo_hi : lo ≤ hi := Nat.le_trans h1 h2
  have s12 : w1 * lo + w2 * lo ≤ w1 * lo + w2 * mid :=
    Nat.add_le_add_left (Nat.mul_le_mul_left w2 h1) (w1 * lo)
  exact Nat.add_le_add s12 (Nat.mul_le_mul_left w3 hlo_hi)

theorem diamond_weighted_sandwich_hi :
    ∀ w1 w2 w3 lo mid hi : Nat,
      lo ≤ mid → mid ≤ hi →
      w1 * lo + w2 * mid + w3 * hi ≤ (w1 + w2 + w3) * hi := by
  intro w1 w2 w3 lo mid hi h1 h2
  rw [left_distrib (w1 + w2) w3 hi, left_distrib w1 w2 hi]
  have hlo_hi : lo ≤ hi := Nat.le_trans h1 h2
  have s12 : w1 * lo + w2 * mid ≤ w1 * hi + w2 * hi :=
    Nat.add_le_add (Nat.mul_le_mul_left w1 hlo_hi) (Nat.mul_le_mul_left w2 h2)
  exact Nat.add_le_add_right s12 (w3 * hi)

theorem radiation_rational_bound :
    ∀ k : Nat, 0 < k → 99 * k < 35840 * k := by
  intro k hk
  exact Nat.mul_lt_mul_of_pos_right lt_99_35840 hk

-- Section C: Mod-8 and mod-2 arithmetic congruence barriers

theorem mod8_linear_combo :
    ∀ a b x y : Nat, (8 * a) * x + (8 * b) * y = 8 * (a * x + b * y) := by
  intro a b x y
  rw [mul_assoc_pure 8 a x, mul_assoc_pure 8 b y, ← right_distrib 8 (a * x) (b * y)]

theorem mod8_preserves_remainder :
    ∀ q r k : Nat, (r + 8 * q) + 8 * k = r + 8 * (q + k) := by
  intro q r k
  rw [Nat.add_assoc r (8 * q) (8 * k), ← right_distrib 8 q k]

theorem mod8_blocks_target_129 :
    ∀ q : Nat, 8 * q ≠ 129 := by
  intro q h
  have hmod : rem8 (8 * q) = rem8 129 := congrArg rem8 h
  rw [rem8_eight_mul q] at hmod
  exact Nat.noConfusion hmod

theorem mod2_blocks_target_129 :
    ∀ q : Nat, 2 * q ≠ 129 := by
  intro q h
  have hmod : rem2 (2 * q) = rem2 129 := congrArg rem2 h
  rw [rem2_two_mul q] at hmod
  exact Nat.noConfusion hmod

theorem mod2_parity_real_z2_twist :
    ∀ k a b m : Nat, k ≤ 8 → a + b = 2 * m → rem2 ((8 - k) * a + k * b) = 0 := by
  intro k a b m hk hab
  have hsplit : (8 - k) * a + k * a = 8 * a := by
    rw [← left_distrib (8 - k) k a, sub_add_cancel_pure k 8 hk]
  have hkey : ((8 - k) * a + k * b) + k * a = 8 * a + k * b := by
    calc
      ((8 - k) * a + k * b) + k * a = (8 - k) * a + (k * b + k * a) := Nat.add_assoc _ _ _
      _ = (8 - k) * a + (k * a + k * b) := by rw [Nat.add_comm (k * b) (k * a)]
      _ = ((8 - k) * a + k * a) + k * b := (Nat.add_assoc _ _ _).symm
      _ = 8 * a + k * b := by rw [hsplit]
  have h2 : ((8 - k) * a + k * b) + k * (a + b) = 8 * a + k * b + k * b := by
    rw [right_distrib k a b, ← Nat.add_assoc ((8 - k) * a + k * b) (k * a) (k * b), hkey]
  have hrhs : 8 * a + k * b + k * b = 2 * (4 * a + k * b) := by
    rw [Nat.add_assoc (8 * a) (k * b) (k * b)]
    rw [right_distrib 2 (4 * a) (k * b), ← mul_assoc_pure 2 4 a]
    rw [two_mul_pure (k * b)]
  have hmul_comm : ∀ x y : Nat, x * y = y * x := by
    intro x y
    induction y with
    | zero => exact (mul_zero_left_pure x).symm
    | succ i ih =>
      change x * i + x = (i + 1) * x
      rw [left_distrib, ih, mul_one_left_pure]
  have hkm : k * (2 * m) = 2 * (k * m) := by
    rw [← mul_assoc_pure k 2 m, hmul_comm k 2, mul_assoc_pure 2 k m]
  rw [hab, hkm, hrhs] at h2
  have hrem := congrArg rem2 h2
  rw [rem2_add_two_mul ((8 - k) * a + k * b) (k * m), rem2_two_mul (4 * a + k * b)] at hrem
  exact hrem

theorem mod2_supertrace_diff_even :
    ∀ p q : Nat, rem2 (2 * p - 2 * q) = 0 := by
  intro p q
  rw [mul_sub_two_pure p q, rem2_two_mul (p - q)]

-- Section D: Canonical scalar energy-density and non-phantom bounds

theorem canonical_nonphantom_eos :
    ∀ vpot kin : Nat, vpot ≤ vpot + 2 * kin := by
  intro vpot kin
  exact Nat.le_add_right vpot (2 * kin)

theorem canonical_density_dominates_potential :
    ∀ vbase vphi kin : Nat, vbase + vphi ≤ vbase + vphi + kin := by
  intro vbase vphi kin
  exact Nat.le_add_right (vbase + vphi) kin

theorem canonical_kinetic_monotone_shift :
    ∀ v k1 k2 : Nat, k1 ≤ k2 → v + k1 ≤ v + k2 := by
  intro v k1 k2 h
  exact Nat.add_le_add_left h v

theorem canonical_positive_vbase_floor :
    ∀ vbase vphi kin : Nat, vbase ≤ (vbase + vphi) + kin := by
  intro vbase vphi kin
  exact Nat.le_trans (Nat.le_add_right vbase vphi) (Nat.le_add_right (vbase + vphi) kin)

theorem canonical_hubble_energy_additive :
    ∀ om orad ode dphi : Nat, (om + orad) + (ode + dphi) = ((om + orad) + ode) + dphi := by
  intro om orad ode dphi
  exact (Nat.add_assoc (om + orad) ode dphi).symm

theorem canonical_ads_offset_positivity :
    ∀ vneg vphi kin : Nat, vneg < vphi → 0 < (vphi - vneg) + kin := by
  intro vneg vphi kin h
  have hpos : 0 < vphi - vneg := sub_pos_pure vneg vphi h
  exact Nat.lt_of_lt_of_le hpos (Nat.le_add_right (vphi - vneg) kin)

end Wave57AuditXB1
