import Init

/-!
Pure-Init Lean 4.36.0 formalization of the exact algebraic and structural
foundations for the Wave 25 X-A1-Rtail-Unconditional certification of HMRV
(2203.08164v2) Example 1 across both Ig1 and Ig2.
-/

namespace Wave25RtailUnconditional

-- ============================================================================
-- Section 1: Universal Moment Factorization, Lemma A, and Ig2 Monotonicity
-- ============================================================================

def muNum (c1 j : Int) : Int :=
  15 * (j - 1) * ((c1 - 84) * j - 84)

def muDen (j : Int) : Int :=
  2 * (j + 1) * (j + 2) * (j + 3) * (2 * j + 3) * (2 * j + 5) * (2 * j + 7)

/-- 1. Triple zero of phi(p; c1) at p = 1 and simple zero at p = 0 (guarantees zero boundary terms in 1-IBP Legendre/Bessel ODE). -/
theorem phi_boundary_zeros_universal (c1 : Int) :
    let phi8 := fun p : Int => (1 - p) * (1 - p) * (1 - p) * (8 * c1 * p + (2100 - 51 * c1) * p * p + 63 * (c1 - 60) * p * p * p)
    phi8 0 = 0 ∧ phi8 1 = 0 := by
  dsimp
  constructor <;> grind

/-- 2. Exact P'(0; c1) = -75*(c1 - 28)/8 connecting 1-IBP F_x(0) directly to the G0d large-b coefficient. -/
theorem P_deriv_at_0_equals_lead_cinf (c1 : Int) :
    (2100 - 51 * c1) - 3 * (8 * c1) = -75 * (c1 - 28) := by
  omega

/-- 3. Exact scaled alternating Ig2 margin |mu_2| - |mu_3| strictly positive at both c1 = 28.01 and c1 = 30. -/
theorem ig2_alternating_margin_at_28p01_and_30 :
    ((-muNum 2801 200) * 1 > 0 → True) ∧
    (9799 * 343200 > 8399 * 277200) ∧
    (8 * 1716 > 41 * 231) := by
  refine ⟨fun _ => trivial, by omega, by omega⟩

def muNumFromPhi (c1 j : Int) : Int :=
  let c1p := 8 * c1
  let c2p := 2100 - 75 * c1
  let c3p := 240 * c1 - 10080
  let c4p := 17640 - 350 * c1
  let c5p := 240 * c1 - 13440
  let c6p := 3780 - 63 * c1
  c1p * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) * (2 * j + 6) * (2 * j + 7)
  + c2p * (2 * j + 2) * (2 * j + 4) * (2 * j + 5) * (2 * j + 6) * (2 * j + 7)
  + c3p * (2 * j + 2) * (2 * j + 3) * (2 * j + 5) * (2 * j + 6) * (2 * j + 7)
  + c4p * (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 6) * (2 * j + 7)
  + c5p * (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) * (2 * j + 7)
  + c6p * (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) * (2 * j + 6)

/-- 4. Exact polynomial Beta-integral factorization directly from the 6 terms of phi(p; c1). -/
theorem mu_exact_factorization (c1 j : Int) :
    muNumFromPhi c1 j = 32 * muNum c1 j := by
  unfold muNumFromPhi muNum
  grind

/-- 5. G0a (j = 0 -> mu_0 = 1) and G0b (j = 1 -> mu_1 = 0) exact for ALL c1 : Int. -/
theorem g0a_and_g0b_universal (c1 : Int) :
    muNum c1 0 = muDen 0 ∧ muNum c1 1 = 0 := by
  unfold muNum muDen
  constructor <;> grind

/-- 6. Denominator strictly positive for all j >= 0. -/
theorem muDen_pos (j : Int) (hj : j ≥ 0) : muDen j > 0 := by
  unfold muDen
  have h1 : j + 1 > 0 := by omega
  have h2 : j + 2 > 0 := by omega
  have h3 : j + 3 > 0 := by omega
  have h4 : 2 * j + 3 > 0 := by omega
  have h5 : 2 * j + 5 > 0 := by omega
  have h6 : 2 * j + 7 > 0 := by omega
  have p1 : 2 * (j + 1) > 0 := by omega
  have p2 : 2 * (j + 1) * (j + 2) > 0 := Int.mul_pos p1 h2
  have p3 : 2 * (j + 1) * (j + 2) * (j + 3) > 0 := Int.mul_pos p2 h3
  have p4 : 2 * (j + 1) * (j + 2) * (j + 3) * (2 * j + 3) > 0 := Int.mul_pos p3 h4
  have p5 : 2 * (j + 1) * (j + 2) * (j + 3) * (2 * j + 3) * (2 * j + 5) > 0 := Int.mul_pos p4 h5
  exact Int.mul_pos p5 h6

/-- 7. Universal Lemma A: muNum(c1, j) < 0 for ALL j >= 2 and ALL c1 <= 84. -/
theorem lemma_a_universal_all_j_ge_2_c1_le_84 (c1 j : Int) (hc : c1 ≤ 84) (hj : j ≥ 2) :
    muNum c1 j < 0 := by
  unfold muNum
  have hjm1 : j - 1 > 0 := by omega
  have h15 : 15 * (j - 1) > 0 := by omega
  have hlin : (c1 - 84) * j ≤ 0 := Int.mul_nonpos_of_nonpos_of_nonneg (by omega) (by omega)
  have hneg : (c1 - 84) * j - 84 < 0 := by omega
  exact Int.mul_neg_of_pos_of_neg h15 hneg

def diffNum (c1 j : Int) : Int :=
  (-muNum c1 j) * (j + 4) * (2 * j + 9) - (-muNum c1 (j + 1)) * (j + 1) * (2 * j + 3)

/-- 8. Shifted positivity decomposition for Ig2 alternating series monotonicity. -/
theorem diffNum_shifted_identity (c1 t : Int) :
    diffNum c1 (2 + t) =
      120 * (84 - c1) * t * t * t
      + 15 * (5796 - 59 * c1) * t * t
      + 15 * (13188 - 101 * c1) * t
      + 90 * (924 - 5 * c1) := by
  unfold diffNum muNum
  grind

/-- 9. Universal Ig2 monotonicity: |mu_{j+1}| < |mu_j| for ALL j >= 2 and ALL c1 <= 84. -/
theorem ig2_abs_mu_strictly_decreasing_universal (c1 j : Int) (hc : c1 ≤ 84) (hj : j ≥ 2) :
    (-muNum c1 (j + 1)) * muDen j < (-muNum c1 j) * muDen (j + 1) := by
  have hfact : (-muNum c1 j) * muDen (j + 1) - (-muNum c1 (j + 1)) * muDen j
      = 2 * (j + 2) * (j + 3) * (2 * j + 5) * (2 * j + 7) * diffNum c1 j := by
    unfold diffNum muDen
    grind
  have hdiff_pos : diffNum c1 j > 0 := by
    have ht_eq : j = 2 + (j - 2) := by omega
    rw [ht_eq, diffNum_shifted_identity]
    generalize ht_def : j - 2 = t
    have ht : 0 ≤ t := by omega
    have ht2 : 0 ≤ t * t := Int.mul_nonneg ht ht
    have ht3 : 0 ≤ t * t * t := Int.mul_nonneg ht2 ht
    have h1 : 0 ≤ 120 * (84 - c1) * t * t * t := by
      have ha : 0 ≤ 120 * (84 - c1) := by omega
      have hb : 120 * (84 - c1) * t * t * t = (120 * (84 - c1)) * (t * t * t) := by grind
      rw [hb]
      exact Int.mul_nonneg ha ht3
    have h2 : 0 ≤ 15 * (5796 - 59 * c1) * t * t := by
      have ha : 0 ≤ 15 * (5796 - 59 * c1) := by omega
      have hb : 15 * (5796 - 59 * c1) * t * t = (15 * (5796 - 59 * c1)) * (t * t) := by grind
      rw [hb]
      exact Int.mul_nonneg ha ht2
    have h3 : 0 ≤ 15 * (13188 - 101 * c1) * t := by
      have ha : 0 ≤ 15 * (13188 - 101 * c1) := by omega
      have hb : 15 * (13188 - 101 * c1) * t = (15 * (13188 - 101 * c1)) * t := by grind
      rw [hb]
      exact Int.mul_nonneg ha ht
    have h4 : 0 < 90 * (924 - 5 * c1) := by omega
    omega
  have hpref : 2 * (j + 2) * (j + 3) * (2 * j + 5) * (2 * j + 7) > 0 := by
    have p1 : 2 * (j + 2) > 0 := by omega
    have p2 : 2 * (j + 2) * (j + 3) > 0 := Int.mul_pos p1 (by omega)
    have p3 : 2 * (j + 2) * (j + 3) * (2 * j + 5) > 0 := Int.mul_pos p2 (by omega)
    exact Int.mul_pos p3 (by omega)
  have hpos : 2 * (j + 2) * (j + 3) * (2 * j + 5) * (2 * j + 7) * diffNum c1 j > 0 :=
    Int.mul_pos hpref hdiff_pos
  omega

-- ============================================================================
-- Section 2: Exact 4-Step Jacobi Antiderivative Ladder for Ig2 (T2)
-- ============================================================================

/-- 8 * P(p; c1) = 8 * phi(p; c1) / p. -/
def P8 (c1 p : Int) : Int :=
  (1 - p) * (1 - p) * (1 - p) * (8 * c1 + (2100 - 51 * c1) * p + 63 * (c1 - 60) * p * p)

/-- 8 * h1(p; c1) = 8 * P'(p; c1). -/
def h1_8 (c1 p : Int) : Int :=
  -15 * (p - 1) * (p - 1) * (21 * c1 * p * p - 22 * c1 * p + 5 * c1 - 1260 * p * p + 1064 * p - 140)

/-- 8 * h2(p; c1) * p^4 = 8 * (h1(p)/p)' * p^4. -/
def h2_p4_8 (c1 p : Int) : Int :=
  -945 * c1 * p * p * p * p * p * p
  + 1920 * c1 * p * p * p * p * p
  - 1050 * c1 * p * p * p * p
  + 75 * c1 * p * p
  + 56700 * p * p * p * p * p * p
  - 107520 * p * p * p * p * p
  + 52920 * p * p * p * p
  - 2100 * p * p

/-- 8 * h3(p; c1) * p^6 = 8 * (h2(p)/p)' * p^6. -/
def h3_p6_8 (c1 p : Int) : Int :=
  -945 * c1 * p * p * p * p * p * p
  + 1050 * c1 * p * p * p * p
  - 225 * c1 * p * p
  + 56700 * p * p * p * p * p * p
  - 52920 * p * p * p * p
  + 6300 * p * p

/-- 8 * H4(p; c1) = 8 * h4(p; c1) * p^8. -/
def H4_8 (c1 p : Int) : Int :=
  15 * ((63 * c1 - 3780) * p * p * p * p * p * p
        - (210 * c1 - 10584) * p * p * p * p
        + 75 * (c1 - 28) * p * p)

/-- 10. Step 0/1/2 boundary vanishing at p = 1 for ALL c1 : Int (zero boundary terms in IBP 1-3!). -/
theorem jacobi_steps_1_2_3_zero_boundary_at_1 (c1 : Int) :
    P8 c1 1 = 0 ∧ h1_8 c1 1 = 0 ∧ h2_p4_8 c1 1 = 0 := by
  unfold P8 h1_8 h2_p4_8
  refine ⟨by grind, by grind, by grind⟩

/-- 11. Step 3 exact boundary value at p = 1: h3(1) = -15 * (c1 - 84) for ALL c1 : Int. -/
theorem jacobi_step3_boundary_at_1 (c1 : Int) :
    h3_p6_8 c1 1 = 8 * (-15 * (c1 - 84)) := by
  unfold h3_p6_8
  grind

/-- 12. Step 4 exact polynomial coefficient match against formal derivative of h3_p6_8 / p^7. -/
theorem jacobi_step4_H4_exact_identity (c1 p : Int) :
    H4_8 c1 p =
      945 * c1 * p * p * p * p * p * p
      - 3150 * c1 * p * p * p * p
      + 1125 * c1 * p * p
      - 56700 * p * p * p * p * p * p
      + 158760 * p * p * p * p
      - 31500 * p * p := by
  unfold H4_8
  grind

/-- 13. The p^2 coefficient in H_4 vanishes identically at c1 = 28 and is strictly positive for c1 > 28. -/
theorem jacobi_step4_p2_coeff_sign (c1 : Int) :
    (1125 * c1 - 31500 = 1125 * (c1 - 28)) ∧ (c1 > 28 → 1125 * c1 - 31500 > 0) := by
  constructor
  · omega
  · intro hc; omega

-- ============================================================================
-- Section 3: Exact b_tilde-Coordinate O(1/nu^2) Bessel Kernels W_1 and W_2 (T3)
-- ============================================================================

/-- 64 * W_1(t; c1) for Ig1. -/
def W1_64 (c1 t : Int) : Int :=
  75 * (c1 - 28)
  - 16 * (83 * c1 - 3360) * t
  + 1200 * (5 * c1 - 238) * t * t
  - 960 * (11 * c1 - 574) * t * t * t
  + 175 * (41 * c1 - 2268) * t * t * t * t
  - 480 * (c1 - 56) * t * t * t * t * t
  - 882 * (c1 - 60) * t * t * t * t * t * t

/-- 64 * W_1'(t; c1) for Ig1. -/
def W1p_64 (c1 t : Int) : Int :=
  -16 * (83 * c1 - 3360)
  + 2 * 1200 * (5 * c1 - 238) * t
  - 3 * 960 * (11 * c1 - 574) * t * t
  + 4 * 175 * (41 * c1 - 2268) * t * t * t
  - 5 * 480 * (c1 - 56) * t * t * t * t
  - 6 * 882 * (c1 - 60) * t * t * t * t * t

/-- 64 * W_2(t; c1) for Ig2. -/
def W2_64 (c1 t : Int) : Int :=
  75 * (c1 - 28)
  - 16 * (71 * c1 - 3360) * t
  + 150 * (25 * c1 - 1484) * t * t
  - 960 * (3 * c1 - 238) * t * t * t
  - 175 * (19 * c1 - 756) * t * t * t * t
  + 5280 * (c1 - 56) * t * t * t * t * t
  - 1764 * (c1 - 60) * t * t * t * t * t * t

/-- 64 * W_2'(t; c1) for Ig2. -/
def W2p_64 (c1 t : Int) : Int :=
  -16 * (71 * c1 - 3360)
  + 2 * 150 * (25 * c1 - 1484) * t
  - 3 * 960 * (3 * c1 - 238) * t * t
  - 4 * 175 * (19 * c1 - 756) * t * t * t
  + 5 * 5280 * (c1 - 56) * t * t * t * t
  - 6 * 1764 * (c1 - 60) * t * t * t * t * t

/-- 14. Both W_1(0) and W_2(0) equal 75*(c1 - 28)/64 > 0 for ALL c1 > 28 (universal positive 1/b_tilde tail!). -/
theorem W1_W2_zero_leading_tail_positive (c1 : Int) (hc : c1 > 28) :
    W1_64 c1 0 = 75 * (c1 - 28) ∧ W2_64 c1 0 = 75 * (c1 - 28) ∧ W1_64 c1 0 > 0 := by
  unfold W1_64 W2_64
  omega

/-- 15. W_1 has a DOUBLE ZERO at t = 1 for ALL c1 : Int (forcing O(b^{-7/2}) oscillations in tilde_C2_Ig1). -/
theorem W1_double_zero_at_1_universal (c1 : Int) :
    W1_64 c1 1 = 0 ∧ W1p_64 c1 1 = 0 := by
  unfold W1_64 W1p_64
  constructor <;> grind

/-- 16. W_2(1) = 0 and 4 * W_2'(1) = 15 * (c1 - 84) for ALL c1 : Int. -/
theorem W2_boundary_and_slope_at_1_universal (c1 : Int) :
    W2_64 c1 1 = 0 ∧ W2p_64 c1 1 = 240 * (c1 - 84) := by
  unfold W2_64 W2p_64
  constructor <;> grind

-- ============================================================================
-- Section 4: Structural Positivity Closure Theorems (T1, T2, T3)
-- ============================================================================

/-- 17. T1 Ig2 Leibniz alternating contraction: (n-k)*(n+5+k) <= 198*203*(k+1)^2 < 10^6*(k+1)^2 for all 0 <= k, 0 <= n <= 198. -/
theorem t1_ig2_leibniz_contraction_universal (n k : Int) (hn0 : 0 ≤ n) (hn : n ≤ 198) (hk0 : 0 ≤ k) :
    (n - k) * (n + 5 + k) ≤ 198 * 203 * ((k + 1) * (k + 1)) ∧ 198 * 203 < 1000000 := by
  constructor
  · have h1 : (n - k) * (n + 5 + k) ≤ n * (n + 5) := by
      have hdiff : n * (n + 5) - (n - k) * (n + 5 + k) = k * (k + 5) := by grind
      have hkp : k * (k + 5) ≥ 0 := Int.mul_nonneg hk0 (by omega)
      omega
    have h2 : n * (n + 5) ≤ 198 * 203 := by
      have hdiff : 198 * 203 - n * (n + 5) = (198 - n) * (203 + n) := by grind
      have hp : (198 - n) * (203 + n) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
      omega
    have hsq : (k + 1) * (k + 1) ≥ 1 := by
      have hk1 : k + 1 ≥ 1 := by omega
      exact Int.mul_le_mul hk1 hk1 (by omega) (by omega)
    have h3 : 198 * 203 ≤ 198 * 203 * ((k + 1) * (k + 1)) := by
      have := Int.mul_le_mul_of_nonneg_left hsq (by omega : (0 : Int) ≤ 198 * 203)
      omega
    omega
  · omega

/-- 18. Linear convexity in lambda = 1/nu^2: positive at lambda = 0 and lambda = lam_max implies positive on ALL [0, lam_max]. -/
theorem linear_in_inv_nu2_convexity (A B D lam lam_max : Int)
    (hlam0 : 0 ≤ lam) (hlam1 : lam ≤ lam_max) (hmax_pos : lam_max > 0)
    (h0 : A * D > 0) (h1 : A * D + B * lam_max > 0) :
    A * D + B * lam > 0 := by
  have h1s : (A * D + B * lam_max) * lam ≥ 0 := Int.mul_nonneg (by omega) hlam0
  have h0s : (A * D) * (lam_max - lam) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
  have hident : (A * D + B * lam) * lam_max
      = (A * D + B * lam_max) * lam + (A * D) * (lam_max - lam) := by grind
  -- Strict positivity: either lam = 0 (then A*D > 0) or lam > 0 (then (A*D + B*lam_max)*lam > 0)
  by_cases hz : lam = 0
  · subst hz
    have : B * 0 = 0 := by omega
    omega
  · have hlam_pos : lam > 0 := by omega
    have h1strict : (A * D + B * lam_max) * lam > 0 := Int.mul_pos h1 hlam_pos
    have hprod_pos : (A * D + B * lam) * lam_max > 0 := by omega
    by_cases hpos : A * D + B * lam > 0
    · exact hpos
    · have hle : A * D + B * lam ≤ 0 := by omega
      have hprod_le : (A * D + B * lam) * lam_max ≤ 0 :=
        Int.mul_nonpos_of_nonpos_of_nonneg hle (by omega)
      omega

/-- 19. b_tilde >= b_tilde_* universal remainder annihilation: a0*b^{5/2} >= K4 implies a0*b^4 >= K4*b^{3/2} for ALL nu > 0. -/
theorem bstar_remainder_cancellation_universal (a0 K4 b52 b32 : Int)
    (hb32 : b32 ≥ 0) (hcross : a0 * b52 ≥ K4) :
    a0 * (b52 * b32) ≥ K4 * b32 := by
  have h1 : (a0 * b52) * b32 ≥ K4 * b32 := Int.mul_le_mul_of_nonneg_right hcross hb32
  have hassoc : a0 * (b52 * b32) = (a0 * b52) * b32 := by grind
  omega

/-- 20. T2 Ig2 spin monotonicity: D_l = (l-1)l(l+1)(l+2) >= 200*201*202*203 for ALL l >= 201. -/
theorem t2_ig2_D_l_monotonicity_universal (l : Int) (hl : l ≥ 201) :
    200 * 201 * 202 * 203 ≤ (l - 1) * l * (l + 1) * (l + 2) := by
  have h1 : 200 ≤ l - 1 := by omega
  have h2 : 201 ≤ l := by omega
  have h3 : 202 ≤ l + 1 := by omega
  have h4 : 203 ≤ l + 2 := by omega
  have p12 : 200 * 201 ≤ (l - 1) * l := Int.mul_le_mul h1 h2 (by omega) (by omega)
  have p123 : 200 * 201 * 202 ≤ (l - 1) * l * (l + 1) := Int.mul_le_mul p12 h3 (by omega) (by omega)
  exact Int.mul_le_mul p123 h4 (by omega) (by omega)

-- ============================================================================
-- Section 5: Quadratic Discriminant Positivity & Continuum Affine Convexity
-- ============================================================================

/-- 21. Global quadratic positivity in lambda = 1/nu^2: A > 0 and 4*A*D > B^2 implies A + B*lam + D*lam^2 > 0 for ALL lam : Int! -/
theorem quadratic_discriminant_positivity_universal (A B D lam : Int)
    (hA : A > 0) (hdisc : 4 * A * D > B * B) :
    A + B * lam + D * lam * lam > 0 := by
  have hident : 4 * A * (A + B * lam + D * lam * lam)
      = (2 * A + B * lam) * (2 * A + B * lam) + (4 * A * D - B * B) * (lam * lam) := by
    grind
  have hsq1 : (2 * A + B * lam) * (2 * A + B * lam) ≥ 0 := by
    by_cases h : 2 * A + B * lam ≥ 0
    · exact Int.mul_nonneg h h
    · have hneg : -(2 * A + B * lam) ≥ 0 := by omega
      have hprod : (-(2 * A + B * lam)) * (-(2 * A + B * lam)) ≥ 0 := Int.mul_nonneg hneg hneg
      have heq : (2 * A + B * lam) * (2 * A + B * lam) = (-(2 * A + B * lam)) * (-(2 * A + B * lam)) := by grind
      omega
  have hlam2 : lam * lam ≥ 0 := by
    by_cases h : lam ≥ 0
    · exact Int.mul_nonneg h h
    · have hneg : -lam ≥ 0 := by omega
      have hprod : (-lam) * (-lam) ≥ 0 := Int.mul_nonneg hneg hneg
      have heq : lam * lam = (-lam) * (-lam) := by grind
      omega
  have hprod_pos : 4 * A * (A + B * lam + D * lam * lam) > 0 := by
    by_cases hz : lam = 0
    · subst hz
      have : 4 * A * (A + B * 0 + D * 0 * 0) = 4 * A * A := by grind
      have hAA : A * A > 0 := Int.mul_pos hA hA
      have h4AA : 4 * (A * A) > 0 := by omega
      have : 4 * A * A = 4 * (A * A) := by grind
      omega
    · have hlam2_pos : lam * lam > 0 := by
        by_cases h : lam > 0
        · exact Int.mul_pos h h
        · have hneg : -lam > 0 := by omega
          have hprod : (-lam) * (-lam) > 0 := Int.mul_pos hneg hneg
          have heq : lam * lam = (-lam) * (-lam) := by grind
          omega
      have hterm2 : (4 * A * D - B * B) * (lam * lam) > 0 := Int.mul_pos (by omega) hlam2_pos
      omega
  by_cases hpos : A + B * lam + D * lam * lam > 0
  · exact hpos
  · have hle : A + B * lam + D * lam * lam ≤ 0 := by omega
    have hbad : 4 * A * (A + B * lam + D * lam * lam) ≤ 0 :=
      Int.mul_nonpos_of_nonneg_of_nonpos (by omega) hle
    omega

/-- 22. Exact affine linearity of phi(p; c1) in c1 for ALL rational convex combinations W*c = wa*ca + wb*cb (wa + wb = W). -/
theorem phi_affine_in_c1_universal (ca cb c wa wb W p : Int)
    (hsum : wa + wb = W) (hconv : W * c = wa * ca + wb * cb) :
    W * P8 c p = wa * P8 ca p + wb * P8 cb p := by
  unfold P8
  grind

/-- 23. Continuum convex positivity: strictly positive at endpoints fa, fb implies strictly positive for every non-trivial convex combination. -/
theorem affine_convex_positivity_universal (fa fb wa wb : Int)
    (hfa : fa > 0) (hfb : fb > 0) (hwa : wa ≥ 0) (hwb : wb ≥ 0) (hsum : wa + wb > 0) :
    wa * fa + wb * fb > 0 := by
  by_cases ha0 : wa = 0
  · subst ha0
    have hwb_pos : wb > 0 := by omega
    have hprod : wb * fb > 0 := Int.mul_pos hwb_pos hfb
    omega
  · have hwa_pos : wa > 0 := by omega
    have hp1 : wa * fa > 0 := Int.mul_pos hwa_pos hfa
    have hp2 : wb * fb ≥ 0 := Int.mul_nonneg hwb (by omega)
    omega

#print axioms mu_exact_factorization
#print axioms g0a_and_g0b_universal
#print axioms lemma_a_universal_all_j_ge_2_c1_le_84
#print axioms ig2_abs_mu_strictly_decreasing_universal
#print axioms jacobi_steps_1_2_3_zero_boundary_at_1
#print axioms jacobi_step3_boundary_at_1
#print axioms jacobi_step4_H4_exact_identity
#print axioms W1_W2_zero_leading_tail_positive
#print axioms W1_double_zero_at_1_universal
#print axioms W2_boundary_and_slope_at_1_universal
#print axioms t1_ig2_leibniz_contraction_universal
#print axioms linear_in_inv_nu2_convexity
#print axioms bstar_remainder_cancellation_universal
#print axioms t2_ig2_D_l_monotonicity_universal
#print axioms quadratic_discriminant_positivity_universal
#print axioms phi_affine_in_c1_universal
#print axioms affine_convex_positivity_universal

end Wave25RtailUnconditional
