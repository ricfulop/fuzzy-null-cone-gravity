/-!
Pure-Init Lean 4.36.0 formalization for Wave 25 X-E-Cosmo-Pressure cross-family audit.

Certifies:
  Part I   (T1 E-cosmo): Exact algebraic monotonicity of NO & IO neutrino mass sums,
           exact IO sign reversal in Delta m^2_21 (proving anti-diagonal box extrema),
           and non-vacuous 9-digit integer-square brackets for NuFIT 6.0 floors,
           DESI DR2 degenerate-prior (0.0642 eV) vs physical oscillation-prior
           (0.101 eV NO / 0.133 eV IO) lightest-mass ceilings, and ordering ladder.
  Part II  (T1/E-Schema): Strict contact-safe interval trichotomy.
  Part III (T2 E-axion-pressure): Pointwise and arbitrary-cohort weighted two-sided
           energy-correction sandwich 1/2*(1 - 3w) <= (rho - rho_massless)/rho <= 1 - 3w,
           exact single-momentum cutoff algebra & rational brackets, and strict
           monotonicity of discrete 3w(q) in mass squared across any positive quadrature grid.
  Part IV  (Audit Gate): 5-class grade-driven verdict precedence and reachability.

Zero imports (pure Init), complete kernel-checked proofs, zero compiler warnings.
-/

namespace XECosmoPressureAudit

-- ============================================================================
-- Helper lemmas: exact square-root monotonicity over ordered integers
-- ============================================================================

private theorem mul_le_mul_nonneg {a b c d : Int}
    (ha : 0 ≤ a) (hc : 0 ≤ c) (hab : a ≤ b) (hcd : c ≤ d) : a * c ≤ b * d := by
  have hb : 0 ≤ b := Int.le_trans ha hab
  have h1 : a * c ≤ b * c := Int.mul_le_mul_of_nonneg_right hab hc
  have h2 : b * c ≤ b * d := Int.mul_le_mul_of_nonneg_left hcd hb
  exact Int.le_trans h1 h2

private theorem diff_sq (a b : Int) : b * b - a * a = (b - a) * (b + a) := by
  have h1 : (b - a) * (b + a) = b * (b + a) - a * (b + a) := Int.sub_mul b a (b + a)
  have h2 : b * (b + a) = b * b + b * a := Int.mul_add b b a
  have h3 : a * (b + a) = a * b + a * a := Int.mul_add a b a
  have h4 : b * a = a * b := Int.mul_comm b a
  omega

private theorem sq_lt_sq_nonneg {a b : Int} (ha : 0 ≤ a) (hab : a < b) : a * a < b * b := by
  have h1 : 0 < b - a := by omega
  have h2 : 0 < b + a := by omega
  have h3 : 0 < (b - a) * (b + a) := Int.mul_pos h1 h2
  have h4 : b * b - a * a = (b - a) * (b + a) := diff_sq a b
  omega

private theorem sq_le_sq_nonneg {a b : Int} (ha : 0 ≤ a) (hab : a ≤ b) : a * a ≤ b * b :=
  mul_le_mul_nonneg ha ha hab hab

/-- Theorem 1: Strict square-root monotonicity for nonnegative right-hand side. -/
theorem lt_of_sq_lt_nonneg {a b : Int} (hb : 0 ≤ b) (h : a * a < b * b) : a < b := by
  by_cases hba : b ≤ a
  · have hsq : b * b ≤ a * a := sq_le_sq_nonneg hb hba
    omega
  · omega

/-- Theorem 2: Weak square-root monotonicity for nonnegative right-hand side. -/
theorem le_of_sq_le_nonneg {a b : Int} (hb : 0 ≤ b) (h : a * a ≤ b * b) : a ≤ b := by
  by_cases hab : a ≤ b
  · exact hab
  · have hlt : b < a := by omega
    have hsq : b * b < a * a := sq_lt_sq_nonneg hb hlt
    omega

private theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hnx hnx
    have heq : (-x) * (-x) = x * x := by rw [Int.neg_mul_neg]
    omega

-- ============================================================================
-- Part I: T1 E-cosmo neutrino oscillation monotonicity & IO sign reversal
-- ============================================================================

/-- Theorem 3: Normal Ordering sum strictly increases with Delta m^2_21. -/
theorem no_sum_strict_mono_d21 {m1 m2 m2' m3 d21 d21' : Int}
    (hm2' : 0 ≤ m2')
    (h2 : m2 * m2 = m1 * m1 + d21) (h2' : m2' * m2' = m1 * m1 + d21')
    (hd : d21 < d21') :
    m1 + m2 + m3 < m1 + m2' + m3 := by
  have hsq : m2 * m2 < m2' * m2' := by omega
  have hlt : m2 < m2' := lt_of_sq_lt_nonneg hm2' hsq
  omega

/-- Theorem 4: Normal Ordering sum strictly increases with Delta m^2_31. -/
theorem no_sum_strict_mono_d31 {m1 m2 m3 m3' d31 d31' : Int}
    (hm3' : 0 ≤ m3')
    (h3 : m3 * m3 = m1 * m1 + d31) (h3' : m3' * m3' = m1 * m1 + d31')
    (hd : d31 < d31') :
    m1 + m2 + m3 < m1 + m2 + m3' := by
  have hsq : m3 * m3 < m3' * m3' := by omega
  have hlt : m3 < m3' := lt_of_sq_lt_nonneg hm3' hsq
  omega

/-- Theorem 5: Normal Ordering sum strictly increases with lightest mass m1. -/
theorem no_sum_strict_mono_m1 {m1 m1' m2 m2' m3 m3' d21 d31 : Int}
    (hm1 : 0 ≤ m1) (hm2' : 0 ≤ m2') (hm3' : 0 ≤ m3')
    (h2 : m2 * m2 = m1 * m1 + d21) (h2' : m2' * m2' = m1' * m1' + d21)
    (h3 : m3 * m3 = m1 * m1 + d31) (h3' : m3' * m3' = m1' * m1' + d31)
    (hm : m1 < m1') :
    m1 + m2 + m3 < m1' + m2' + m3' := by
  have hm1sq : m1 * m1 < m1' * m1' := sq_lt_sq_nonneg hm1 hm
  have hlt2 : m2 < m2' := lt_of_sq_lt_nonneg hm2' (by omega)
  have hlt3 : m3 < m3' := lt_of_sq_lt_nonneg hm3' (by omega)
  omega

/-- Theorem 6: Exact IO sign reversal — Inverted Ordering sum STRICTLY DECREASES in Delta m^2_21.
    Refutes D04 ("both minima increase in each splitting") and certifies D10. -/
theorem io_sum_strict_anti_mono_d21 {m3 m1 m1' m2 d21 d21' d32 : Int}
    (hm1 : 0 ≤ m1)
    (h1 : m1 * m1 = m3 * m3 + d32 - d21) (h1' : m1' * m1' = m3 * m3 + d32 - d21')
    (hd : d21 < d21') :
    m3 + m1' + m2 < m3 + m1 + m2 := by
  have hsq : m1' * m1' < m1 * m1 := by omega
  have hlt : m1' < m1 := lt_of_sq_lt_nonneg hm1 hsq
  omega

/-- Theorem 7: Inverted Ordering sum strictly increases with |Delta m^2_32|. -/
theorem io_sum_strict_mono_d32 {m3 m1 m1' m2 m2' d21 d32 d32' : Int}
    (hm1' : 0 ≤ m1') (hm2' : 0 ≤ m2')
    (h1 : m1 * m1 = m3 * m3 + d32 - d21) (h1' : m1' * m1' = m3 * m3 + d32' - d21)
    (h2 : m2 * m2 = m3 * m3 + d32) (h2' : m2' * m2' = m3 * m3 + d32')
    (hd : d32 < d32') :
    m3 + m1 + m2 < m3 + m1' + m2' := by
  have hlt1 : m1 < m1' := lt_of_sq_lt_nonneg hm1' (by omega)
  have hlt2 : m2 < m2' := lt_of_sq_lt_nonneg hm2' (by omega)
  omega

/-- Theorem 8: Anti-diagonal box extrema for Inverted Ordering.
    Over any box [d21_lo, d21_hi] x [d32_lo, d32_hi], the IO sum is minimized at
    (d21_hi, d32_lo) and maximized at (d21_lo, d32_hi). -/
theorem io_box_corner_min_and_max
    {m3 d21_lo d21 d21_hi d32_lo d32 d32_hi : Int}
    {m1_min m2_min m1 m2 m1_max m2_max : Int}
    (hnn : 0 ≤ m1 ∧ 0 ≤ m2 ∧ 0 ≤ m1_max ∧ 0 ≤ m2_max)
    (hbox : d21_lo ≤ d21 ∧ d21 ≤ d21_hi ∧ d32_lo ≤ d32 ∧ d32 ≤ d32_hi)
    (hmin : m1_min * m1_min = m3 * m3 + d32_lo - d21_hi ∧ m2_min * m2_min = m3 * m3 + d32_lo)
    (hmid : m1 * m1 = m3 * m3 + d32 - d21 ∧ m2 * m2 = m3 * m3 + d32)
    (hmax : m1_max * m1_max = m3 * m3 + d32_hi - d21_lo ∧ m2_max * m2_max = m3 * m3 + d32_hi) :
    m3 + m1_min + m2_min ≤ m3 + m1 + m2 ∧ m3 + m1 + m2 ≤ m3 + m1_max + m2_max := by
  rcases hnn with ⟨h1mid, h2mid, h1max, h2max⟩
  rcases hbox with ⟨h21l, h21u, h32l, h32u⟩
  rcases hmin with ⟨hmin1, hmin2⟩
  rcases hmid with ⟨hmid1, hmid2⟩
  rcases hmax with ⟨hmax1, hmax2⟩
  have le1a : m1_min ≤ m1 := le_of_sq_le_nonneg h1mid (by omega)
  have le2a : m2_min ≤ m2 := le_of_sq_le_nonneg h2mid (by omega)
  have le1b : m1 ≤ m1_max := le_of_sq_le_nonneg h1max (by omega)
  have le2b : m2 ≤ m2_max := le_of_sq_le_nonneg h2max (by omega)
  omega

-- ============================================================================
-- Exact non-vacuous integer-square brackets (units: 1 neV = 10^-9 eV)
-- ============================================================================

/-- Non-vacuous exact bracket: lo < sqrt(D) < hi for positive integer D. -/
abbrev StrictSqrtBracket (D lo hi : Int) : Prop :=
  0 ≤ lo ∧ lo * lo < D ∧ D < hi * hi

/-- NuFIT 6.0 IC24 with SK-atm splittings in neV^2 (1 eV^2 = 10^18 neV^2). -/
def nufit6_d21_neV2 : Int := 74900000000000      -- 7.49e-5 eV^2
def nufit6_d31_neV2 : Int := 2513000000000000    -- 2.513e-3 eV^2
def nufit6_d32_neV2 : Int := 2484000000000000    -- 2.484e-3 eV^2
def nufit6_d32m21_neV2 : Int := nufit6_d32_neV2 - nufit6_d21_neV2 -- 2.4091e-3 eV^2

/-- Theorem 9: Certified 9-digit bracket for NuFIT 6.0 IC24 NO oscillation floor:
    0.058784309 eV < sum_min_NO < 0.058784311 eV. -/
theorem nufit6_ic24_no_floor_certified :
    StrictSqrtBracket nufit6_d21_neV2 8654478 8654479 ∧
    StrictSqrtBracket nufit6_d31_neV2 50129831 50129832 ∧
    8654478 + 50129831 = (58784309 : Int) ∧
    8654479 + 50129832 = (58784311 : Int) := by
  decide

/-- Theorem 10: Certified 9-digit bracket for NuFIT 6.0 IC24 IO oscillation floor:
    0.098922325 eV < sum_min_IO < 0.098922328 eV. -/
theorem nufit6_ic24_io_floor_certified :
    StrictSqrtBracket nufit6_d32_neV2 49839743 49839744 ∧
    StrictSqrtBracket nufit6_d32m21_neV2 49082583 49082584 ∧
    49839743 + 49082583 = (98922326 : Int) ∧
    49839744 + 49082584 = (98922328 : Int) := by
  decide

/-- Theorem 11: Certified bracket for T1's degenerate-prior ceiling m1_max(0.0642 eV):
    sum_NO(4.249 meV) < 0.0642 eV < sum_NO(4.250 meV). -/
theorem nufit6_m1_max_deg00642_bracket :
    -- At m1 = 4.249 meV (4_249_000 neV), upper sum < 64_200_000 neV
    StrictSqrtBracket (4249000 * 4249000 + nufit6_d21_neV2) 9641265 9641266 ∧
    StrictSqrtBracket (4249000 * 4249000 + nufit6_d31_neV2) 50309581 50309582 ∧
    4249000 + 9641266 + 50309582 < (64200000 : Int) ∧
    -- At m1 = 4.250 meV (4_250_000 neV), lower sum > 64_200_000 neV
    StrictSqrtBracket (4250000 * 4250000 + nufit6_d21_neV2) 9641706 9641707 ∧
    StrictSqrtBracket (4250000 * 4250000 + nufit6_d31_neV2) 50309666 50309667 ∧
    (64200000 : Int) < 4250000 + 9641706 + 50309666 := by
  decide

/-- Theorem 12: Certified physical oscillation-prior NO ceiling (DESI DR2 Eq. 25, 0.101 eV):
    sum_NO(22.25 meV) < 0.101 eV < sum_NO(22.27 meV), proving > 5x relaxation over 4.25 meV. -/
theorem nufit6_m1_max_phys_osc0101_gt_22mev :
    StrictSqrtBracket (22250000 * 22250000 + nufit6_d21_neV2) 23873887 23873888 ∧
    StrictSqrtBracket (22250000 * 22250000 + nufit6_d31_neV2) 54845806 54845807 ∧
    22250000 + 23873888 + 54845807 < (101000000 : Int) ∧
    StrictSqrtBracket (22270000 * 22270000 + nufit6_d21_neV2) 23892528 23892529 ∧
    StrictSqrtBracket (22270000 * 22270000 + nufit6_d31_neV2) 54853923 54853924 ∧
    (101000000 : Int) < 22270000 + 23892528 + 54853923 ∧
    5 * (4250000 : Int) < 22250000 := by
  decide

/-- Theorem 13: Certified physical oscillation-prior IO ceiling (DESI DR2 Eq. 27, 0.133 eV):
    sum_IO(23.48 meV) < 0.133 eV < sum_IO(23.50 meV), refuting "IO empty under LCDM". -/
theorem nufit6_m3_max_phys_osc0133_gt_23mev :
    StrictSqrtBracket (23480000 * 23480000 + nufit6_d32_neV2) 55093651 55093652 ∧
    StrictSqrtBracket (23480000 * 23480000 + nufit6_d32m21_neV2) 54409653 54409654 ∧
    23480000 + 55093652 + 54409654 < (133000000 : Int) ∧
    StrictSqrtBracket (23500000 * 23500000 + nufit6_d32_neV2) 55102177 55102178 ∧
    StrictSqrtBracket (23500000 * 23500000 + nufit6_d32m21_neV2) 54418287 54418288 ∧
    (133000000 : Int) < 23500000 + 55102177 + 54418287 := by
  decide

/-- Theorem 14: Strict DESI DR2 cosmological ordering ladder in neV:
    FC (53 meV) < NO floor < deg-prior LCDM (64.2 meV) < IO floor
    < phys-prior NO (101 meV) < phys-prior IO (133 meV) < w0waCDM (163 meV). -/
theorem desi_ordering_ladder_and_fc_flag :
    (53000000 : Int) < 58784309 ∧
    (58784311 : Int) < 64200000 ∧
    (64200000 : Int) < 98922326 ∧
    (98922328 : Int) < 101000000 ∧
    (101000000 : Int) < 133000000 ∧
    (133000000 : Int) < 163000000 := by
  decide

-- ============================================================================
-- Part II: Strict contact-safe interval disposition trichotomy
-- ============================================================================

inductive IntervalStatus where
  | Compatible
  | Incompatible
  | Unresolved
  deriving DecidableEq, Repr

/-- Fail-closed strict upper-bound interval classifier (matches Link 4 E-Schema policy):
    strictly below B -> Compatible; strictly above B -> Incompatible;
    any contact or straddle (including [B, B]) -> Unresolved. -/
def classifyUpperInterval (lo hi B : Int) : IntervalStatus :=
  if hi < B then .Compatible
  else if B < lo then .Incompatible
  else .Unresolved

/-- Theorem 15: Exact-contact and straddle safety of strict interval classification. -/
theorem strict_interval_trichotomy_contact_safe (lo hi B : Int) (hord : lo ≤ hi) :
    classifyUpperInterval B B B = .Unresolved ∧
    (lo ≤ B → B ≤ hi → classifyUpperInterval lo hi B = .Unresolved) ∧
    (hi < B → classifyUpperInterval lo hi B = .Compatible) ∧
    (B < lo → classifyUpperInterval lo hi B = .Incompatible) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold classifyUpperInterval; simp
  · intro h1 h2
    unfold classifyUpperInterval
    have hlt1 : ¬ (hi < B) := by omega
    have hlt2 : ¬ (B < lo) := by omega
    simp [hlt1, hlt2]
  · intro h1
    unfold classifyUpperInterval
    simp [h1]
  · intro h1
    unfold classifyUpperInterval
    have hlt1 : ¬ (hi < B) := by omega
    simp [hlt1, h1]

-- ============================================================================
-- Part III: T2 E-axion-pressure universal two-sided energy sandwich & monotonicity
-- ============================================================================

/-- Theorem 16: Exact pointwise two-sided energy-correction sandwich for a relativistic cohort:
    for p >= 0, m >= 0, E > 0 with E^2 = p^2 + m^2,
      m^2 <= 2 * E * (E - p)   AND   E * (E - p) <= m^2,
    i.e., (1/2)*(m^2/E) <= E - p <= m^2/E. -/
theorem pointwise_energy_correction_two_sided {p m E : Int}
    (hp : 0 ≤ p) (hE : 0 < E) (hdisp : E * E = p * p + m * m) :
    m * m ≤ 2 * E * (E - p) ∧ E * (E - p) ≤ m * m := by
  have hp_le_E : p ≤ E := by
    have hsq : p * p ≤ E * E := by
      have hm2 : 0 ≤ m * m := sq_nonneg m
      omega
    exact le_of_sq_le_nonneg (by omega) hsq
  have h1 : E * (E - p) = E * E - E * p := Int.mul_sub E E p
  have h2 : p * (E - p) = p * E - p * p := Int.mul_sub p E p
  have hcomm : p * E = E * p := Int.mul_comm p E
  have hdiff_nonneg : 0 ≤ E - p := by omega
  have hp_diff : 0 ≤ p * (E - p) := Int.mul_nonneg hp hdiff_nonneg
  have hsq_diff : 0 ≤ (E - p) * (E - p) := sq_nonneg (E - p)
  have hexpand : (E - p) * (E - p) = E * (E - p) - p * (E - p) := Int.sub_mul E p (E - p)
  have h2E : 2 * E * (E - p) = E * (E - p) + E * (E - p) := by
    rw [Int.mul_assoc, Int.two_mul]
  constructor <;> omega

/-- Scaled cohort entry with common positive denominator D for exact trace t = D * m^2 / E. -/
structure ScaledCohort (D m : Int) where
  w : Int
  p : Int
  E : Int
  t : Int
  hw : 0 ≤ w
  hp : 0 ≤ p
  hE : 0 < E
  hdisp : E * E = p * p + m * m
  htrace : E * t = D * (m * m)

def totalTrace {D m : Int} : List (ScaledCohort D m) → Int
  | [] => 0
  | c :: cs => c.w * c.t + totalTrace cs

def totalDeltaRho {D m : Int} : List (ScaledCohort D m) → Int
  | [] => 0
  | c :: cs => c.w * (c.E - c.p) + totalDeltaRho cs

/-- Theorem 17: Universal discrete two-sided energy-correction sandwich across ANY
    nonnegative quadrature spectrum (lifting Theorem 16 by list induction):
      (1/2) * (1 - 3w) <= (rho - rho_massless) / rho <= 1 - 3w
    (written denominator-free as totalTrace <= 2*D*totalDeltaRho <= 2*totalTrace). -/
theorem weighted_cohort_energy_sandwich {D m : Int} (hD : 0 < D) (cs : List (ScaledCohort D m)) :
    totalTrace cs ≤ 2 * D * totalDeltaRho cs ∧ D * totalDeltaRho cs ≤ totalTrace cs := by
  induction cs with
  | nil =>
    simp [totalTrace, totalDeltaRho]
  | cons c rest ih =>
    rcases ih with ⟨ih_lo, ih_hi⟩
    have hpt := pointwise_energy_correction_two_sided c.hp c.hE c.hdisp
    rcases hpt with ⟨hpt_lo, hpt_hi⟩
    have hct_eq : c.E * c.t = D * (m * m) := c.htrace
    have hlo_scaled : c.E * c.t ≤ c.E * (2 * D * (c.E - c.p)) := by
      have hd1 : D * (m * m) ≤ D * (2 * c.E * (c.E - c.p)) :=
        Int.mul_le_mul_of_nonneg_left hpt_lo (by omega)
      have hre : D * (2 * c.E * (c.E - c.p)) = c.E * (2 * D * (c.E - c.p)) := by
        have a1 : 2 * c.E = c.E * 2 := Int.mul_comm 2 c.E
        have a2 : D * (c.E * 2 * (c.E - c.p)) = D * (c.E * (2 * (c.E - c.p))) := by
          rw [Int.mul_assoc c.E 2 (c.E - c.p)]
        have a3 : D * (c.E * (2 * (c.E - c.p))) = (D * c.E) * (2 * (c.E - c.p)) := by
          rw [Int.mul_assoc]
        have a4 : D * c.E = c.E * D := Int.mul_comm D c.E
        have a5 : (c.E * D) * (2 * (c.E - c.p)) = c.E * (D * (2 * (c.E - c.p))) := by
          rw [Int.mul_assoc]
        have a6 : D * (2 * (c.E - c.p)) = (D * 2) * (c.E - c.p) := by rw [Int.mul_assoc]
        have a7 : D * 2 = 2 * D := Int.mul_comm D 2
        rw [a1, a2, a3, a4, a5, a6, a7]
      omega
    have hhi_scaled : c.E * (D * (c.E - c.p)) ≤ c.E * c.t := by
      have hd2 : D * (c.E * (c.E - c.p)) ≤ D * (m * m) :=
        Int.mul_le_mul_of_nonneg_left hpt_hi (by omega)
      have hre : D * (c.E * (c.E - c.p)) = c.E * (D * (c.E - c.p)) := by
        rw [← Int.mul_assoc, Int.mul_comm D c.E, Int.mul_assoc]
      omega
    have hct_lo : c.t ≤ 2 * D * (c.E - c.p) := by
      by_cases h : c.t ≤ 2 * D * (c.E - c.p)
      · exact h
      · have hgt : 2 * D * (c.E - c.p) < c.t := by omega
        have hm := Int.mul_lt_mul_of_pos_left hgt c.hE
        omega
    have hct_hi : D * (c.E - c.p) ≤ c.t := by
      by_cases h : D * (c.E - c.p) ≤ c.t
      · exact h
      · have hgt : c.t < D * (c.E - c.p) := by omega
        have hm := Int.mul_lt_mul_of_pos_left hgt c.hE
        omega
    have hw_lo : c.w * c.t ≤ c.w * (2 * D * (c.E - c.p)) :=
      Int.mul_le_mul_of_nonneg_left hct_lo c.hw
    have hw_hi : c.w * (D * (c.E - c.p)) ≤ c.w * c.t :=
      Int.mul_le_mul_of_nonneg_left hct_hi c.hw
    have ha_lo : 2 * D * (c.w * (c.E - c.p)) = c.w * (2 * D * (c.E - c.p)) := by
      rw [← Int.mul_assoc, Int.mul_comm (2 * D) c.w, Int.mul_assoc]
    have ha_hi : D * (c.w * (c.E - c.p)) = c.w * (D * (c.E - c.p)) := by
      rw [← Int.mul_assoc, Int.mul_comm D c.w, Int.mul_assoc]
    have hdist_lo : 2 * D * (c.w * (c.E - c.p) + totalDeltaRho rest) =
        2 * D * (c.w * (c.E - c.p)) + 2 * D * totalDeltaRho rest :=
      Int.mul_add (2 * D) _ _
    have hdist_hi : D * (c.w * (c.E - c.p) + totalDeltaRho rest) =
        D * (c.w * (c.E - c.p)) + D * totalDeltaRho rest :=
      Int.mul_add D _ _
    simp only [totalTrace, totalDeltaRho]
    omega

/-- Theorem 18: Exact single-momentum pressure-deficit identity and certified brackets:
    q^2/(1 + q^2) = eps <-> q^2 = eps/(1 - eps),
    exact q = 1/3 at eps = 1/10, and 0.10050378 < sqrt(1/99) < 0.10050379 at eps = 1/100. -/
theorem single_momentum_cutoff_iff_and_brackets (q_num q_den eps_num eps_den : Int) :
    (q_num * eps_den = eps_num * (q_den + q_num) ↔ q_num * (eps_den - eps_num) = eps_num * q_den) ∧
    ((1 : Int) * 10 = 1 * (9 + 1)) ∧
    ((10050378 : Int) * 10050378 * 99 < 100000000 * 100000000) ∧
    ((100000000 : Int) * 100000000 < 10050379 * 10050379 * 99) := by
  refine ⟨?_, by decide, by decide, by decide⟩
  have h1 : eps_num * (q_den + q_num) = eps_num * q_den + eps_num * q_num := Int.mul_add _ _ _
  have h2 : q_num * (eps_den - eps_num) = q_num * eps_den - q_num * eps_num := Int.mul_sub _ _ _
  have h3 : q_num * eps_num = eps_num * q_num := Int.mul_comm _ _
  constructor <;> intro h <;> omega

/-- Cohort pair evaluated at two masses m1 < m2 with common positive scale D for p^2/E. -/
structure MassPairCohort (D m1 m2 : Int) where
  w : Int
  p : Int
  E1 : Int
  E2 : Int
  s1 : Int
  s2 : Int
  hw : 0 < w
  hp : 0 < p
  hE1 : 0 < E1
  hE2 : 0 < E2
  hd1 : E1 * E1 = p * p + m1 * m1
  hd2 : E2 * E2 = p * p + m2 * m2
  hs1 : E1 * s1 = D * (p * p)
  hs2 : E2 * s2 = D * (p * p)

def sumE1 {D m1 m2 : Int} : List (MassPairCohort D m1 m2) → Int
  | [] => 0
  | c :: cs => c.w * c.E1 + sumE1 cs

def sumE2 {D m1 m2 : Int} : List (MassPairCohort D m1 m2) → Int
  | [] => 0
  | c :: cs => c.w * c.E2 + sumE2 cs

def sumS1 {D m1 m2 : Int} : List (MassPairCohort D m1 m2) → Int
  | [] => 0
  | c :: cs => c.w * c.s1 + sumS1 cs

def sumS2 {D m1 m2 : Int} : List (MassPairCohort D m1 m2) → Int
  | [] => 0
  | c :: cs => c.w * c.s2 + sumS2 cs

private theorem pair_sums_ordered {D m1 m2 : Int} (hD : 0 < D) (hm : m1 * m1 < m2 * m2)
    (cs : List (MassPairCohort D m1 m2)) (hne : cs ≠ []) :
    0 < sumE1 cs ∧ sumE1 cs < sumE2 cs ∧ 0 < sumS2 cs ∧ sumS2 cs < sumS1 cs := by
  induction cs with
  | nil => contradiction
  | cons c rest ih =>
    have hcE1 := c.hE1
    have hcE2 := c.hE2
    have hcd1 := c.hd1
    have hcd2 := c.hd2
    have hcs1 := c.hs1
    have hcs2 := c.hs2
    have hE1_lt_E2 : c.E1 < c.E2 :=
      lt_of_sq_lt_nonneg (by omega) (by omega)
    have hpp_pos : 0 < c.p * c.p := Int.mul_pos c.hp c.hp
    have hDpp_pos : 0 < D * (c.p * c.p) := Int.mul_pos hD hpp_pos
    have hs2_pos : 0 < c.s2 := by
      by_cases h : 0 < c.s2
      · exact h
      · have hle : c.s2 ≤ 0 := by omega
        have hm0 : c.E2 * c.s2 ≤ c.E2 * 0 := Int.mul_le_mul_of_nonneg_left hle (by omega)
        omega
    have hs2_lt_s1 : c.s2 < c.s1 := by
      have h1 : c.E1 * c.s2 < c.E2 * c.s2 := Int.mul_lt_mul_of_pos_right hE1_lt_E2 hs2_pos
      have h2 : c.E1 * c.s2 < c.E1 * c.s1 := by omega
      by_cases h : c.s2 < c.s1
      · exact h
      · have hle : c.s1 ≤ c.s2 := by omega
        have hm0 := Int.mul_le_mul_of_nonneg_left hle (by omega : 0 ≤ c.E1)
        omega
    have hwE1 : 0 < c.w * c.E1 := Int.mul_pos c.hw hcE1
    have hwE_lt : c.w * c.E1 < c.w * c.E2 := Int.mul_lt_mul_of_pos_left hE1_lt_E2 c.hw
    have hws2 : 0 < c.w * c.s2 := Int.mul_pos c.hw hs2_pos
    have hws_lt : c.w * c.s2 < c.w * c.s1 := Int.mul_lt_mul_of_pos_left hs2_lt_s1 c.hw
    cases rest with
    | nil =>
      simp only [sumE1, sumE2, sumS1, sumS2]
      omega
    | cons r rs =>
      have hsub := ih (by simp)
      rcases hsub with ⟨a, b, c0, d⟩
      simp only [sumE1, sumE2, sumS1, sumS2] at a b c0 d ⊢
      omega

/-- Theorem 19: Strict monotonicity of discrete 3w(q) in mass squared across ANY nonempty
    positive quadrature grid: for m1^2 < m2^2,
      (sum w_i p_i^2 / E2_i) * (sum w_i E1_i) < (sum w_i p_i^2 / E1_i) * (sum w_i E2_i),
    certifying 3w(m2) < 3w(m1) and uniqueness of the bisection cutoff root. -/
theorem discrete_three_w_strictly_decreasing {D m1 m2 : Int}
    (hD : 0 < D) (hm : m1 * m1 < m2 * m2)
    (cs : List (MassPairCohort D m1 m2)) (hne : cs ≠ []) :
    sumS2 cs * sumE1 cs < sumS1 cs * sumE2 cs := by
  have h := pair_sums_ordered hD hm cs hne
  rcases h with ⟨hE1_pos, hE_lt, hS2_pos, hS_lt⟩
  have h1 : sumS2 cs * sumE1 cs < sumS2 cs * sumE2 cs :=
    Int.mul_lt_mul_of_pos_left hE_lt hS2_pos
  have h2 : sumS2 cs * sumE2 cs < sumS1 cs * sumE2 cs :=
    Int.mul_lt_mul_of_pos_right hS_lt (by omega)
  exact Int.lt_trans h1 h2

-- ============================================================================
-- Part IV: 5-class grade-driven audit verdict precedence and reachability
-- ============================================================================

inductive ProbeGrade where
  | Pass
  | MinorNote
  | MajorDefect
  | CriticalFail
  | Open
  | NotRun
  deriving DecidableEq, Repr

inductive AuditVerdict where
  | Confirmed
  | ConfirmedMinor
  | AmendedMajor
  | RejectedCritical
  | Incomplete
  deriving DecidableEq, Repr

def classifyAudit (grades : List ProbeGrade) (crit maj minCount : Nat) : AuditVerdict :=
  if grades.isEmpty || grades.any (fun g => g == .Open || g == .NotRun) then
    .Incomplete
  else if crit ≥ 1 || grades.any (fun g => g == .CriticalFail) then
    .RejectedCritical
  else if maj ≥ 1 || grades.any (fun g => g == .MajorDefect) then
    .AmendedMajor
  else if minCount ≥ 1 || grades.any (fun g => g == .MinorNote) then
    .ConfirmedMinor
  else
    .Confirmed

/-- Theorem 20: All 5 audit verdict classes are reachable and obey strict precedence. -/
theorem verdict_precedence_certified :
    classifyAudit [.Pass, .Pass, .Pass, .Pass, .Pass, .Pass] 0 0 0 = .Confirmed ∧
    classifyAudit [.MinorNote, .Pass, .Pass, .Pass, .Pass, .Pass] 0 0 1 = .ConfirmedMinor ∧
    classifyAudit [.MinorNote, .MajorDefect, .MinorNote, .MinorNote, .Pass, .Pass] 0 1 3 = .AmendedMajor ∧
    classifyAudit [.CriticalFail, .MajorDefect, .Pass, .Pass, .Pass, .Pass] 1 1 0 = .RejectedCritical ∧
    classifyAudit [.CriticalFail, .Open, .Pass, .Pass, .Pass, .Pass] 1 0 0 = .Incomplete ∧
    classifyAudit [] 0 0 0 = .Incomplete := by
  decide

-- Audit axiom transparency for all 20 theorems
#print axioms lt_of_sq_lt_nonneg
#print axioms le_of_sq_le_nonneg
#print axioms no_sum_strict_mono_d21
#print axioms no_sum_strict_mono_d31
#print axioms no_sum_strict_mono_m1
#print axioms io_sum_strict_anti_mono_d21
#print axioms io_sum_strict_mono_d32
#print axioms io_box_corner_min_and_max
#print axioms nufit6_ic24_no_floor_certified
#print axioms nufit6_ic24_io_floor_certified
#print axioms nufit6_m1_max_deg00642_bracket
#print axioms nufit6_m1_max_phys_osc0101_gt_22mev
#print axioms nufit6_m3_max_phys_osc0133_gt_23mev
#print axioms desi_ordering_ladder_and_fc_flag
#print axioms strict_interval_trichotomy_contact_safe
#print axioms pointwise_energy_correction_two_sided
#print axioms weighted_cohort_energy_sandwich
#print axioms single_momentum_cutoff_iff_and_brackets
#print axioms discrete_three_w_strictly_decreasing
#print axioms verdict_precedence_certified

end XECosmoPressureAudit
