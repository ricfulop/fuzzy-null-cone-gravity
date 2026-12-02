/-
  Wave 10 Pillar 4 Formal Verification Suite (Pure Lean 4.36.0 `Init`, Zero `Mathlib`, Zero `sorry`).
  All proofs depend only on standard Lean core axioms (`[]`, `[propext]`, `[propext, Quot.sound]`,
  or `[propext, Classical.choice, Quot.sound]`).

  Five Core Theorems:
    1. `vz_modular_variance_strain_scaling`
    2. `non_phantom_dark_energy_from_gsl` (+ `phantom_requires_positive_bulk_entropy`)
    3. `cpl_non_phantom_endpoint_conditions` (+ `cpl_z0_to_3_non_phantom_conditions`)
    4. `area_gap_qnm_frequency_ratio_bound`
    5. `planck_suppression_honesty_bound`
-/

namespace Wave10Pillar4

-- =============================================================================
-- Theorem 1: Verlinde-Zurek Modular Variance & SI Strain-Bandwidth Scaling
-- =============================================================================

private theorem eq_of_pos_mul_eq {k x y : Int} (hk : 0 < k) (h : k * x = k * y) : x = y := by
  have hdiff : k * (x - y) = 0 := by
    rw [Int.mul_sub, h, Int.sub_self]
  rcases Int.mul_eq_zero.mp hdiff with hk0 | hxy
  · omega
  · omega

private theorem le_of_pos_mul_le_right {k x y : Int} (hk : 0 < k) (h : x * k ≤ y * k) : x ≤ y := by
  by_cases hxy : x ≤ y
  · exact hxy
  · have hgt : 0 < x - y := by omega
    have hprod : 0 < (x - y) * k := Int.mul_pos hgt hk
    have hexp : (x - y) * k = x * k - y * k := Int.sub_mul x y k
    omega

theorem vz_modular_variance_strain_scaling
    (S_diam alpha_VZ alpha_eff var_K_cl var_K_tot : Int)
    (l_Pl_red L c pi delta_L_sq S_h_pk df_eff : Int)
    (hS : 0 < S_diam)
    (hclk : 0 ≤ var_K_cl)
    (hvar_tot : var_K_tot = alpha_VZ * S_diam + var_K_cl)
    (heff : alpha_eff * S_diam = var_K_tot)
    (_hL : 0 < L)
    (hc : 0 < c)
    (hpi : 0 < pi)
    (h_dl : 4 * pi * delta_L_sq = alpha_eff * l_Pl_red * L)
    (h_sh : 8 * pi * pi * c * S_h_pk = alpha_eff * l_Pl_red)
    (h_bw : L * df_eff = 2 * pi * c) :
    alpha_VZ ≤ alpha_eff ∧ L * L * S_h_pk * df_eff = delta_L_sq := by
  have hmul : alpha_VZ * S_diam ≤ alpha_eff * S_diam := by
    rw [heff, hvar_tot]
    omega
  have halpha : alpha_VZ ≤ alpha_eff := le_of_pos_mul_le_right hS hmul
  have h8pos : 0 < 8 * pi * pi * c := by
    have h1 : 0 < 8 * pi := Int.mul_pos (by omega) hpi
    have h2 : 0 < 8 * pi * pi := Int.mul_pos h1 hpi
    exact Int.mul_pos h2 hc
  have h_lhs : 8 * pi * pi * c * (L * L * S_h_pk * df_eff) =
      8 * pi * pi * c * delta_L_sq := by
    calc
      8 * pi * pi * c * (L * L * S_h_pk * df_eff)
        = (8 * pi * pi * c * S_h_pk) * (L * (L * df_eff)) := by grind
      _ = (alpha_eff * l_Pl_red) * (L * (2 * pi * c)) := by rw [h_sh, h_bw]
      _ = 2 * pi * c * (alpha_eff * l_Pl_red * L) := by grind
      _ = 2 * pi * c * (4 * pi * delta_L_sq) := by rw [h_dl]
      _ = 8 * pi * pi * c * delta_L_sq := by grind
  exact ⟨halpha, eq_of_pos_mul_eq h8pos h_lhs⟩

-- =============================================================================
-- Theorem 2: Non-Phantom Dark Energy from Bridge A + Wave 7 GSL Monotonicity
-- =============================================================================

private theorem nonneg_of_pos_mul_nonneg {a x : Int} (ha : 0 < a) (h : 0 ≤ a * x) : 0 ≤ x := by
  by_cases hx : 0 ≤ x
  · exact hx
  · have hneg : 0 < -x := by omega
    have hpos : 0 < a * (-x) := Int.mul_pos ha hneg
    have hflip : a * (-x) = -(a * x) := Int.mul_neg a x
    omega

private theorem pos_of_pos_mul_pos {a x : Int} (ha : 0 < a) (h : 0 < a * x) : 0 < x := by
  by_cases hx : 0 < x
  · exact hx
  · have hle : 0 ≤ -x := by omega
    have hnonneg : 0 ≤ a * (-x) := Int.mul_nonneg (by omega) hle
    have hflip : a * (-x) = -(a * x) := Int.mul_neg a x
    omega

theorem non_phantom_dark_energy_from_gsl
    (S_dS Lam dS_dS dS_bulk dLam H one_plus_w : Int)
    (hS : 0 < S_dS)
    (hLam : 0 < Lam)
    (hH : 0 < H)
    (hgsl : 0 ≤ dS_dS + dS_bulk)
    (hdiff : dS_dS * Lam + S_dS * dLam = 0)
    (hcont : dLam = -(3 * H * one_plus_w * Lam))
    (hbulk0 : dS_bulk = 0) :
    dLam ≤ 0 ∧ 0 ≤ one_plus_w := by
  have hdS_nonneg : 0 ≤ dS_dS := by omega
  have hdS_Lam : 0 ≤ dS_dS * Lam := Int.mul_nonneg hdS_nonneg (by omega)
  have hS_neg_dLam : 0 ≤ S_dS * (-dLam) := by
    have heq : S_dS * (-dLam) = dS_dS * Lam := by
      rw [Int.mul_neg]
      omega
    rw [heq]
    exact hdS_Lam
  have hneg_dLam : 0 ≤ -dLam := nonneg_of_pos_mul_nonneg hS hS_neg_dLam
  have hdLam_le : dLam ≤ 0 := by omega
  have h3HLam_pos : 0 < 3 * H * Lam := by
    have h1 : 0 < 3 * H := Int.mul_pos (by omega) hH
    exact Int.mul_pos h1 hLam
  have hmul_w : 0 ≤ (3 * H * Lam) * one_plus_w := by
    have heq : (3 * H * Lam) * one_plus_w = -dLam := by
      rw [hcont]
      grind
    rw [heq]
    exact hneg_dLam
  exact ⟨hdLam_le, nonneg_of_pos_mul_nonneg h3HLam_pos hmul_w⟩

theorem phantom_requires_positive_bulk_entropy
    (S_dS Lam dS_dS dS_bulk dLam H one_plus_w : Int)
    (hS : 0 < S_dS)
    (hLam : 0 < Lam)
    (hH : 0 < H)
    (hgsl : 0 ≤ dS_dS + dS_bulk)
    (hdiff : dS_dS * Lam + S_dS * dLam = 0)
    (hcont : dLam = -(3 * H * one_plus_w * Lam))
    (hphantom : one_plus_w < 0) :
    0 < dLam ∧ dS_dS < 0 ∧ 0 < dS_bulk := by
  have h3HLam_pos : 0 < 3 * H * Lam := Int.mul_pos (Int.mul_pos (by omega) hH) hLam
  have hdLam_pos : 0 < dLam := by
    have hneg_w : 0 < -one_plus_w := by omega
    have hp : 0 < (3 * H * Lam) * (-one_plus_w) := Int.mul_pos h3HLam_pos hneg_w
    have heq : dLam = (3 * H * Lam) * (-one_plus_w) := by
      rw [hcont]
      grind
    rw [heq]
    exact hp
  have hS_dLam_pos : 0 < S_dS * dLam := Int.mul_pos hS hdLam_pos
  have hneg_dS_pos : 0 < (-dS_dS) * Lam := by
    have heq : (-dS_dS) * Lam = S_dS * dLam := by
      rw [Int.neg_mul]
      omega
    rw [heq]
    exact hS_dLam_pos
  have hneg_dS : 0 < -dS_dS := by
    rw [Int.mul_comm] at hneg_dS_pos
    exact pos_of_pos_mul_pos hLam hneg_dS_pos
  have hdS_neg : dS_dS < 0 := by omega
  have hbulk_pos : 0 < dS_bulk := by omega
  exact ⟨hdLam_pos, hdS_neg, hbulk_pos⟩

-- =============================================================================
-- Theorem 3: CPL Non-Phantom Endpoint Conditions on a in [0, 1] and z in [0, 3]
-- =============================================================================

/-- Cleared-denominator CPL condition: for a = p / q with 0 <= p <= q and q > 0,
    q * (w_0 + w_a * (1 - p/q) + 1) = p * (w_0 + 1) + (q - p) * (w_0 + w_a + 1). -/
theorem cpl_non_phantom_endpoint_conditions
    (w0 wa p q : Int)
    (hp0 : 0 ≤ p)
    (hpq : p ≤ q)
    (hw0 : 0 ≤ w0 + 1)
    (hw_end : 0 ≤ w0 + wa + 1) :
    0 ≤ q * (w0 + 1) + (q - p) * wa := by
  have hident : q * (w0 + 1) + (q - p) * wa = p * (w0 + 1) + (q - p) * (w0 + wa + 1) := by
    grind
  have hqp : 0 ≤ q - p := by omega
  have t1 : 0 ≤ p * (w0 + 1) := Int.mul_nonneg hp0 hw0
  have t2 : 0 ≤ (q - p) * (w0 + wa + 1) := Int.mul_nonneg hqp hw_end
  rw [hident]
  exact Int.add_nonneg t1 t2

/-- Observational redshift window z in [0, 3] (a = p/q in [1/4, 1], i.e. q <= 4*p, p <= q):
    w_0 >= -1 and 4*w_0 + 3*w_a + 4 >= 0 implies w(z) >= -1 across all z in [0, 3]. -/
theorem cpl_z0_to_3_non_phantom_conditions
    (w0 wa p q : Int)
    (hq4p : q ≤ 4 * p)
    (hpq : p ≤ q)
    (hw0 : 0 ≤ w0 + 1)
    (hw3 : 0 ≤ 4 * w0 + 3 * wa + 4) :
    0 ≤ 3 * (q * (w0 + 1) + (q - p) * wa) := by
  have hident :
      3 * (q * (w0 + 1) + (q - p) * wa) =
      (4 * p - q) * (w0 + 1) + (q - p) * (4 * w0 + 3 * wa + 4) := by
    grind
  have h1 : 0 ≤ 4 * p - q := by omega
  have h2 : 0 ≤ q - p := by omega
  have t1 : 0 ≤ (4 * p - q) * (w0 + 1) := Int.mul_nonneg h1 hw0
  have t2 : 0 ≤ (q - p) * (4 * w0 + 3 * wa + 4) := Int.mul_nonneg h2 hw3
  rw [hident]
  exact Int.add_nonneg t1 t2

-- =============================================================================
-- Theorem 4: U_q(sl_2)_k Area-Gap vs. Schwarzschild QNM Frequency Bounds
-- =============================================================================

theorem sqrt3_and_sqrt2_rational_brackets :
    (1732050 : Int) * 1732050 < 3 * 1000000000000 ∧
    3 * 1000000000000 < (1732051 : Int) * 1732051 ∧
    (1414213 : Int) * 1414213 < 2 * 1000000000000 ∧
    2 * 1000000000000 < (1414214 : Int) * 1414214 := by
  decide

theorem area_gap_qnm_frequency_ratio_bound
    (gamma_u s3_u s2_u om220_kappa_u om220_rs_u : Int)
    (hg : 274066 ≤ gamma_u ∧ gamma_u ≤ 274067)
    (hs3 : 1732050 ≤ s3_u ∧ s3_u ≤ 1732051)
    (hs2 : 1414213 ≤ s2_u ∧ s2_u ≤ 1414214)
    (hq_exact : 1494686 ≤ om220_kappa_u ∧ om220_kappa_u ≤ 1494687)
    (hq_rs : 747343 ≤ om220_rs_u ∧ om220_rs_u ≤ 747344) :
    (474 * 1000000000 < gamma_u * s3_u ∧ gamma_u * s3_u < 475 * 1000000000) ∧
    (387 * 1000000000 < gamma_u * s2_u ∧ gamma_u * s2_u < 388 * 1000000000) ∧
    (317 * (om220_kappa_u * 1000000) < 1000 * (gamma_u * s3_u) ∧
     1000 * (gamma_u * s3_u) < 318 * (om220_kappa_u * 1000000)) ∧
    (635 * (om220_rs_u * 1000000) < 1000 * (gamma_u * s3_u) ∧
     1000 * (gamma_u * s3_u) < 636 * (om220_rs_u * 1000000)) ∧
    gamma_u * s2_u < gamma_u * s3_u := by
  have h1 : (274066 : Int) * 1732050 ≤ gamma_u * s3_u :=
    Int.mul_le_mul hg.1 hs3.1 (by omega) (by omega)
  have h2 : gamma_u * s3_u ≤ (274067 : Int) * 1732051 :=
    Int.mul_le_mul hg.2 hs3.2 (by omega) (by omega)
  have h3 : (274066 : Int) * 1414213 ≤ gamma_u * s2_u :=
    Int.mul_le_mul hg.1 hs2.1 (by omega) (by omega)
  have h4 : gamma_u * s2_u ≤ (274067 : Int) * 1414214 :=
    Int.mul_le_mul hg.2 hs2.2 (by omega) (by omega)
  have hq1 : 317 * (om220_kappa_u * 1000000) ≤ 317 * (1494687 * 1000000) := by omega
  have hq2 : 318 * (1494686 * 1000000) ≤ 318 * (om220_kappa_u * 1000000) := by omega
  have hr1 : 635 * (om220_rs_u * 1000000) ≤ 635 * (747344 * 1000000) := by omega
  have hr2 : 636 * (747343 * 1000000) ≤ 636 * (om220_rs_u * 1000000) := by omega
  have hs_cmp : gamma_u * s2_u < gamma_u * s3_u := by
    have hlt : 0 < gamma_u * (s3_u - s2_u) := Int.mul_pos (by omega) (by omega)
    have hexp : gamma_u * (s3_u - s2_u) = gamma_u * s3_u - gamma_u * s2_u :=
      Int.mul_sub gamma_u s3_u s2_u
    omega
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, hs_cmp⟩ <;> omega

-- =============================================================================
-- Theorem 5: Planck-Suppression Honesty Bound (Channels 3, 4b, 5a -> Tier C)
-- =============================================================================

private theorem pow6_monotone_nonneg {a b : Int} (ha : 0 ≤ a) (hab : a ≤ b) :
    a * a * a * a * a * a ≤ b * b * b * b * b * b := by
  have hb : 0 ≤ b := Int.le_trans ha hab
  have ha2 : 0 ≤ a * a := Int.mul_nonneg ha ha
  have hb2 : 0 ≤ b * b := Int.mul_nonneg hb hb
  have hab2 : a * a ≤ b * b := Int.mul_le_mul hab hab ha hb
  have hb4 : 0 ≤ b * b * (b * b) := Int.mul_nonneg hb2 hb2
  have hab4 : a * a * (a * a) ≤ b * b * (b * b) := Int.mul_le_mul hab2 hab2 ha2 hb2
  have hab6 : a * a * (a * a) * (a * a) ≤ b * b * (b * b) * (b * b) :=
    Int.mul_le_mul hab4 hab2 ha2 hb4
  grind

theorem planck_suppression_honesty_bound
    (H_inf M_new K M_new_Rs dn_grav dn_qed : Int)
    (hH : 0 ≤ H_inf)
    (hK : 0 ≤ K)
    (hsep : K * H_inf ≤ M_new)
    (hMR : (10 : Int) ^ 38 ≤ M_new_Rs)
    (hixpe_grav : dn_grav ≤ 8 * 7 * 3)
    (hixpe_qed : 4 * (10 : Int) ^ 72 ≤ dn_qed) :
    (K * K * K * K * K * K) * (H_inf * H_inf * H_inf * H_inf * H_inf * H_inf) ≤
      M_new * M_new * M_new * M_new * M_new * M_new ∧
    (10 : Int) ^ 150 < M_new_Rs * M_new_Rs * M_new_Rs * M_new_Rs * M_new_Rs * M_new_Rs ∧
    (10 : Int) ^ 70 * dn_grav < dn_qed := by
  have hKH : 0 ≤ K * H_inf := Int.mul_nonneg hK hH
  have hpow : (K * H_inf) * (K * H_inf) * (K * H_inf) * (K * H_inf) * (K * H_inf) * (K * H_inf) ≤
      M_new * M_new * M_new * M_new * M_new * M_new := pow6_monotone_nonneg hKH hsep
  have hreorg :
      (K * K * K * K * K * K) * (H_inf * H_inf * H_inf * H_inf * H_inf * H_inf) =
      (K * H_inf) * (K * H_inf) * (K * H_inf) * (K * H_inf) * (K * H_inf) * (K * H_inf) := by
    grind
  have hr6 : (10 : Int) ^ 228 ≤ M_new_Rs * M_new_Rs * M_new_Rs * M_new_Rs * M_new_Rs * M_new_Rs := by
    have h6 := pow6_monotone_nonneg (by decide : (0 : Int) ≤ (10 : Int) ^ 38) hMR
    have hp228 : (10 : Int) ^ 228 =
        (10 : Int) ^ 38 * (10 : Int) ^ 38 * (10 : Int) ^ 38 *
        (10 : Int) ^ 38 * (10 : Int) ^ 38 * (10 : Int) ^ 38 := by decide
    rw [hp228]
    exact h6
  have h150_lt_228 : (10 : Int) ^ 150 < (10 : Int) ^ 228 := by decide
  have h_ixpe_mul : (10 : Int) ^ 70 * dn_grav ≤ (10 : Int) ^ 70 * 168 := by
    have h168 : dn_grav ≤ 168 := by omega
    exact Int.mul_le_mul_of_nonneg_left h168 (by decide : (0 : Int) ≤ (10 : Int) ^ 70)
  have h_ixpe_gap : (10 : Int) ^ 70 * 168 < 4 * (10 : Int) ^ 72 := by decide
  refine ⟨?_, ?_, ?_⟩
  · rw [hreorg]
    exact hpow
  · exact Int.lt_of_lt_of_le h150_lt_228 hr6
  · exact Int.lt_of_lt_of_le (Int.lt_of_le_of_lt h_ixpe_mul h_ixpe_gap) hixpe_qed

theorem channel3_bk18_r4_tier_c_witness :
    let H_max : Int := 4705 * (10 : Int) ^ 10
    let M_min : Int := 768 * (10 : Int) ^ 15
    (10 : Int) ^ 25 * (H_max * H_max * H_max * H_max * H_max * H_max) <
      M_min * M_min * M_min * M_min * M_min * M_min := by
  decide

-- Axiom audit checks (all standard Lean 4 Init axioms only)
#print axioms vz_modular_variance_strain_scaling
#print axioms non_phantom_dark_energy_from_gsl
#print axioms phantom_requires_positive_bulk_entropy
#print axioms cpl_non_phantom_endpoint_conditions
#print axioms cpl_z0_to_3_non_phantom_conditions
#print axioms sqrt3_and_sqrt2_rational_brackets
#print axioms area_gap_qnm_frequency_ratio_bound
#print axioms planck_suppression_honesty_bound
#print axioms channel3_bk18_r4_tier_c_witness

end Wave10Pillar4
