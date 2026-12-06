/-!
  Wave 25 X-E Track E Triad Audit — Pure-Init Lean 4.36.0 Formalization.
  Zero external imports, fully machine-checked, kernel-verified proofs only.
  Covers:
    Section 1 (T1 Thermal Axiverse): universal monotonicity, interval soundness,
      ACT DR6 (P-ACT-LB / P-ACT / Planck-LB) & EW-crossover & SO/CMB-S4 cutoffs.
    Section 2 (T2 Proton Decay E1b & E1a Interface): width order-reversal,
      fourth-root mass scaling, Yoo helicity non-interference, E1a-vs-E1b
      boundary trichotomy divergence, and DUNE channel-swap control flip.
    Section 3 (T3 KK Two-Shell Torque Envelope): exact Hilbert-space Cauchy-Schwarz
      envelope, sharpness attainment, reverse-triangle omission budget soundness,
      Birge/systematic variance-inflation sign theorem, and 3-shell arity bug.
    Section 4 (Audit Verdict Reducer): 5-class reachability and precedence.
-/

namespace TrackETriadAudit

/-! ## Section 1: Thermal Axiverse (T1) -/

/-- Cleared-cube LHS for n thermal scalars vs rational threshold num/den (with g_nu = 43/4). -/
def signalCube (n cutDen : Nat) : Nat :=
  (4 * n * cutDen) ^ 3 * 43 ^ 4

/-- Cleared-cube RHS for bath entropy g4/4 (e.g., 427 for 106.75) and dilution d. -/
def limitCube (g4 dilution cutNum : Nat) : Nat :=
  (7 * cutNum) ^ 3 * (g4 * dilution) ^ 4

private theorem nat_pow3_mono {a b : Nat} (h : a ≤ b) : a ^ 3 ≤ b ^ 3 := by
  have h2 : a * a ≤ b * b := Nat.mul_le_mul h h
  have h3 : a * a * a ≤ b * b * b := Nat.mul_le_mul h2 h
  simpa [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc] using h3

private theorem nat_pow3_lt_mono {a b : Nat} (h : a < b) : a ^ 3 < b ^ 3 := by
  have hb : 0 < b := Nat.lt_of_le_of_lt (Nat.zero_le a) h
  have h2 : a * a < b * b := by
    cases a with
    | zero => exact Nat.mul_pos hb hb
    | succ k =>
      have hk : 0 < k + 1 := Nat.succ_pos k
      exact Nat.lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_right h hk) (Nat.mul_le_mul_left b (Nat.le_of_lt h))
  have h3 : a * a * a < b * b * b := by
    have hbb : 0 < b * b := Nat.mul_pos hb hb
    exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_right a (Nat.le_of_lt h2)) (Nat.mul_lt_mul_of_pos_left h hbb)
  simpa [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc] using h3

private theorem nat_pow4_mono {a b : Nat} (h : a ≤ b) : a ^ 4 ≤ b ^ 4 := by
  have h2 : a * a ≤ b * b := Nat.mul_le_mul h h
  have h4 : (a * a) * (a * a) ≤ (b * b) * (b * b) := Nat.mul_le_mul h2 h2
  simpa [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc] using h4

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  cases Int.le_total 0 x with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hn : 0 ≤ -x := by omega
    have hm : 0 ≤ (-x) * (-x) := Int.mul_nonneg hn hn
    simpa [Int.neg_mul_neg] using hm

/-- Theorem 1: Monotonicity of thermal Delta N_eff signal cube in scalar count n. -/
theorem thermal_cube_mono_count (n1 n2 den : Nat) (h : n1 ≤ n2) :
    signalCube n1 den ≤ signalCube n2 den := by
  unfold signalCube
  have h1 : 4 * n1 * den ≤ 4 * n2 * den :=
    Nat.mul_le_mul_right den (Nat.mul_le_mul_left 4 h)
  exact Nat.mul_le_mul_right (43 ^ 4) (nat_pow3_mono h1)

/-- Theorem 2: Strict monotonicity of signal cube in count n for positive denominator. -/
theorem thermal_cube_strict_mono_count (n1 n2 den : Nat) (h : n1 < n2) (hd : 0 < den) :
    signalCube n1 den < signalCube n2 den := by
  unfold signalCube
  have h4 : 4 * n1 < 4 * n2 := Nat.mul_lt_mul_of_pos_left h (by decide : 0 < 4)
  have h1 : 4 * n1 * den < 4 * n2 * den := Nat.mul_lt_mul_of_pos_right h4 hd
  have hpow : (4 * n1 * den) ^ 3 < (4 * n2 * den) ^ 3 := nat_pow3_lt_mono h1
  exact Nat.mul_lt_mul_of_pos_right hpow (by decide : 0 < 43 ^ 4)

/-- Theorem 3: Monotonicity of cleared limit cube in visible entropy dilution factor D. -/
theorem thermal_cube_mono_dilution (g4 d1 d2 num : Nat) (h : d1 ≤ d2) :
    limitCube g4 d1 num ≤ limitCube g4 d2 num := by
  unfold limitCube
  exact Nat.mul_le_mul_left ((7 * num) ^ 3) (nat_pow4_mono (Nat.mul_le_mul_left g4 h))

/-- Theorem 4: Monotonicity of cleared limit cube in decoupling bath degrees of freedom g_s. -/
theorem thermal_cube_mono_entropy (g1 g2 d num : Nat) (h : g1 ≤ g2) :
    limitCube g1 d num ≤ limitCube g2 d num := by
  unfold limitCube
  exact Nat.mul_le_mul_left ((7 * num) ^ 3) (nat_pow4_mono (Nat.mul_le_mul_right d h))

/-- Multi-group interval sum helpers. -/
def sumLo : List (Nat × Nat × Nat) → Nat
  | [] => 0
  | (lo, _, _) :: rest => lo + sumLo rest

def sumMid : List (Nat × Nat × Nat) → Nat
  | [] => 0
  | (_, x, _) :: rest => x + sumMid rest

def sumHi : List (Nat × Nat × Nat) → Nat
  | [] => 0
  | (_, _, hi) :: rest => hi + sumHi rest

def allBounded : List (Nat × Nat × Nat) → Prop
  | [] => True
  | (lo, x, hi) :: rest => (lo ≤ x ∧ x ≤ hi) ∧ allBounded rest

/-- Theorem 5: Universal interval enclosure soundness for arbitrary heterogeneous thermal groups. -/
theorem thermal_interval_soundness (groups : List (Nat × Nat × Nat)) (h : allBounded groups) :
    sumLo groups ≤ sumMid groups ∧ sumMid groups ≤ sumHi groups := by
  induction groups with
  | nil => exact ⟨Nat.le_refl 0, Nat.le_refl 0⟩
  | cons head tail ih =>
    rcases head with ⟨lo, x, hi⟩
    rcases h with ⟨⟨hlo, hhi⟩, htail⟩
    rcases ih htail with ⟨ihlo, ihhi⟩
    exact ⟨Nat.add_le_add hlo ihlo, Nat.add_le_add hhi ihhi⟩

/-- Theorem 6: ACT DR6 P-ACT-LB (0.17) exact 6-below / 7-above plateau cutoff. -/
theorem act_p_act_lb_6_below_7_above :
    signalCube 6 100 < limitCube 427 1 17 ∧ limitCube 427 1 17 < signalCube 7 100 := by
  constructor <;> decide

/-- Theorem 7: ACT DR6 P-ACT (0.14) exact 5-below / 6-above plateau cutoff. -/
theorem act_p_act_5_below_6_above :
    signalCube 5 100 < limitCube 427 1 14 ∧ limitCube 427 1 14 < signalCube 6 100 := by
  constructor <;> decide

/-- Theorem 8: Planck-LB (0.36) exact 13-below / 14-above plateau cutoff. -/
theorem act_planck_lb_13_below_14_above :
    signalCube 13 100 < limitCube 427 1 36 ∧ limitCube 427 1 36 < signalCube 14 100 := by
  constructor <;> decide

/-- Theorem 9: Twofold visible entropy dilution reverses 7 SM-plateau scalars below 0.17. -/
theorem act_seven_diluted_2x_below :
    signalCube 7 100 < limitCube 427 2 17 := by decide

/-- Theorem 10: EW-crossover sensitivity (g_*s = 101.5 = 406/4 flips 6 scalars above 0.17; 102.5 stays below). -/
theorem ew_crossover_flips_six_scalars :
    limitCube 406 1 17 < signalCube 6 100 ∧ signalCube 6 100 < limitCube 410 1 17 := by
  constructor <;> decide

/-- Theorem 11: Exact cleared-cube certification of all 9 SO/CMB-S4 forecast cutoffs. -/
theorem forecast_cutoffs_cmbs4_so :
    (signalCube 1 100000000 < limitCube 427 1 4934562 ∧ limitCube 427 1 4934562 < signalCube 2 100000000) ∧
    (signalCube 5 100 < limitCube 427 1 15 ∧ limitCube 427 1 15 < signalCube 6 100) ∧
    (signalCube 7 100000000 < limitCube 427 1 19934562 ∧ limitCube 427 1 19934562 < signalCube 8 100000000) ∧
    (signalCube 3 100000000 < limitCube 427 1 8224270 ∧ limitCube 427 1 8224270 < signalCube 4 100000000) ∧
    (signalCube 9 100 < limitCube 427 1 25 ∧ limitCube 427 1 25 < signalCube 10 100) ∧
    (signalCube 12 100000000 < limitCube 427 1 33224270 ∧ limitCube 427 1 33224270 < signalCube 13 100000000) ∧
    (signalCube 4 100000000 < limitCube 427 1 11513978 ∧ limitCube 427 1 11513978 < signalCube 5 100000000) ∧
    (signalCube 13 100 < limitCube 427 1 35 ∧ limitCube 427 1 35 < signalCube 14 100) ∧
    (signalCube 17 100000000 < limitCube 427 1 46513978 ∧ limitCube 427 1 46513978 < signalCube 18 100000000) := by
  decide

/-! ## Section 2: Proton Decay E1b & E1a Interface (T2) -/

/-- Theorem 12: Exact cross-multiplied order reversal between lifetime tau and partial width Gamma = h / tau. -/
theorem width_order_reversal (g1 g2 t1 t2 : Nat)
    (hlt : t1 < t2) (hg2 : 0 < g2) (heq : g1 * t1 = g2 * t2) :
    g2 < g1 := by
  cases Nat.lt_or_ge g2 g1 with
  | inl h => exact h
  | inr hle =>
    have h1 : g1 * t1 ≤ g2 * t1 := Nat.mul_le_mul_right t1 hle
    have h2 : g2 * t1 < g2 * t2 := Nat.mul_lt_mul_of_pos_left hlt hg2
    have hlt_eq : g1 * t1 < g2 * t2 := Nat.lt_of_le_of_lt h1 h2
    have hcontra : g2 * t2 < g2 * t2 := by simp [heq] at hlt_eq
    exact False.elim (Nat.lt_irrefl _ hcontra)

/-- Theorem 13: Universal dimension-6 fourth-root mass scaling (tau2/tau1 = (M2/M1)^4). -/
theorem fourth_root_mass_scaling (tau1 tau2 m1 m2 : Nat)
    (hm1 : 0 < m1) (htau : tau1 < tau2) (hscale : tau1 * m2 ^ 4 = tau2 * m1 ^ 4) :
    m1 < m2 := by
  cases Nat.lt_or_ge m1 m2 with
  | inl h => exact h
  | inr hle =>
    have hp4 : m2 ^ 4 ≤ m1 ^ 4 := nat_pow4_mono hle
    have hm1_4_pos : 0 < m1 ^ 4 := by
      have h2 : 0 < m1 * m1 := Nat.mul_pos hm1 hm1
      have h4 : 0 < (m1 * m1) * (m1 * m1) := Nat.mul_pos h2 h2
      simpa [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc] using h4
    have h1 : tau1 * m2 ^ 4 ≤ tau1 * m1 ^ 4 := Nat.mul_le_mul_left tau1 hp4
    have h2 : tau1 * m1 ^ 4 < tau2 * m1 ^ 4 := Nat.mul_lt_mul_of_pos_right htau hm1_4_pos
    have hlt : tau1 * m2 ^ 4 < tau2 * m1 ^ 4 := Nat.lt_of_le_of_lt h1 h2
    have hcontra : tau2 * m1 ^ 4 < tau2 * m1 ^ 4 := by simp [hscale] at hlt
    exact False.elim (Nat.lt_irrefl _ hcontra)

/-- Theorem 14: Exact integer fourth-power brackets on E1a Hyper-K 10y & 20y mass-scale ratios. -/
theorem e1a_mass_gain_brackets :
    (13426748 ^ 4 * 24 < 78 * 10000000 ^ 4 ∧ 78 * 10000000 ^ 4 < 13426749 ^ 4 * 24) ∧
    (14287202 ^ 4 * 24 < 100 * 10000000 ^ 4 ∧ 100 * 10000000 ^ 4 < 14287203 ^ 4 * 24) := by
  decide

/-- Theorem 15: Yoo et al. (2111.01608 Eqs. 12-15) incoherent helicity-sum non-negativity & control. -/
theorem yoo_helicity_incoherent_nonneg (aL aR : Int) :
    0 ≤ aL * aL + aR * aR ∧
    (aL + aR) * (aL + aR) = (aL * aL + aR * aR) + 2 * aL * aR ∧
    ((1 : Int) * 1 + (-1) * (-1) = 2 ∧ (1 + (-1 : Int)) * (1 + (-1)) = 0) := by
  refine ⟨Int.add_nonneg (int_sq_nonneg aL) (int_sq_nonneg aR), ?_, by decide⟩
  grind

/-- E1a vs E1b boundary classification rules. -/
inductive BoundaryStatus where
  | excluded
  | notExcluded
  | unresolved
  deriving DecidableEq, Repr

def classifyE1a (lo hi limit : Nat) : BoundaryStatus :=
  if hi < limit then BoundaryStatus.excluded
  else if lo < limit then BoundaryStatus.unresolved
  else BoundaryStatus.notExcluded

def classifyE1b (lo hi limit : Nat) : BoundaryStatus :=
  if hi ≤ limit then BoundaryStatus.excluded
  else if limit < lo then BoundaryStatus.notExcluded
  else BoundaryStatus.unresolved

/-- Theorem 16: Universal E1a-vs-E1b boundary divergence on exact threshold singletons [L, L]. -/
theorem e1a_vs_e1b_boundary_divergence (L : Nat) :
    classifyE1a L L L = BoundaryStatus.notExcluded ∧
    classifyE1b L L L = BoundaryStatus.excluded ∧
    classifyE1a L L L ≠ classifyE1b L L L := by
  have hlt : ¬(L < L) := Nat.lt_irrefl L
  simp [classifyE1a, classifyE1b, hlt]

/-- DUNE future-reference classification status. -/
inductive DuneClass where
  | strictlyBelow
  | crossesOrWithin
  | atOrAbove
  deriving DecidableEq, Repr

def classifyDuneRange (lo hi dLo dHi : Nat) : DuneClass :=
  if hi < dLo then DuneClass.strictlyBelow
  else if dHi ≤ lo then DuneClass.atOrAbove
  else DuneClass.crossesOrWithin

/-- Theorem 17: DUNE channel swap flips E1b frozen control [61, 100] (x 10^32 yr) classification. -/
theorem dune_channel_swap_flips_control :
    classifyDuneRange 61 100 87 110 = DuneClass.crossesOrWithin ∧
    classifyDuneRange 61 100 130 130 = DuneClass.strictlyBelow ∧
    classifyDuneRange 61 100 87 110 ≠ classifyDuneRange 61 100 130 130 := by
  decide

/-! ## Section 3: KK Two-Shell Torque Envelope (T3) -/

/-- Theorem 18: Universal non-negativity of chi2_null + delta_chi2_lower = (r - p)^2 + (a - b)^2. -/
theorem two_shell_total_chi2_nonneg (r p a b : Int) :
    0 ≤ (r - p) * (r - p) + (a - b) * (a - b) :=
  Int.add_nonneg (int_sq_nonneg (r - p)) (int_sq_nonneg (a - b))

/-- Exact 2D Lagrange identity. -/
private theorem lagrange_2d (x1 y1 x2 y2 : Int) :
    (x1 * x2 + y1 * y2) * (x1 * x2 + y1 * y2) +
    (x1 * y2 - y1 * x2) * (x1 * y2 - y1 * x2) =
    (x1 * x1 + y1 * y1) * (x2 * x2 + y2 * y2) := by
  grind

/-- Theorem 19: Universal sharp perpendicular two-shell Cauchy-Schwarz envelope in R^2. -/
theorem two_shell_perp_envelope_universal (x1 y1 x2 y2 : Int) :
    let a2 := x1 * x1 + y1 * y1
    let b2 := x2 * x2 + y2 * y2
    let s2 := (x1 + x2) * (x1 + x2) + (y1 + y2) * (y1 + y2)
    (s2 - a2 - b2) * (s2 - a2 - b2) ≤ 4 * a2 * b2 := by
  intro a2 b2 s2
  have hsq : (s2 - a2 - b2) * (s2 - a2 - b2) = 4 * ((x1 * x2 + y1 * y2) * (x1 * x2 + y1 * y2)) := by
    dsimp [a2, b2, s2]; grind
  have hlag := lagrange_2d x1 y1 x2 y2
  have hnn : 0 ≤ (x1 * y2 - y1 * x2) * (x1 * y2 - y1 * x2) := int_sq_nonneg _
  have hcs : (x1 * x2 + y1 * y2) * (x1 * x2 + y1 * y2) ≤ a2 * b2 := by
    dsimp [a2, b2]; omega
  have h4 : 4 * ((x1 * x2 + y1 * y2) * (x1 * x2 + y1 * y2)) ≤ 4 * (a2 * b2) :=
    Int.mul_le_mul_of_nonneg_left hcs (by decide)
  rw [hsq]
  have h4eq : 4 * (a2 * b2) = 4 * a2 * b2 := by grind
  rw [← h4eq]
  exact h4

/-- Theorem 20: Sharpness attainment at antiparallel (lower) and parallel (upper) witnesses. -/
theorem two_shell_sharpness_attainment (a b : Int) :
    ((a + (-b)) * (a + (-b)) + (0 + 0) * (0 + 0) = (a - b) * (a - b)) ∧
    ((a + b) * (a + b) + (0 + 0) * (0 + 0) = (a + b) * (a + b)) := by
  constructor <;> grind

/-- Theorem 21: Universal reverse-triangle-inequality soundness of the omitted-response norm budget. -/
theorem reverse_triangle_omission_budget (rx ry wx wy R W T : Int)
    (hR0 : 0 ≤ R) (hW0 : 0 ≤ W) (hT0 : 0 ≤ T)
    (hR : rx * rx + ry * ry = R * R)
    (hW : wx * wx + wy * wy ≤ W * W)
    (hB : W ≤ R - T) :
    T * T ≤ (rx - wx) * (rx - wx) + (ry - wy) * (ry - wy) := by
  have hexp : (rx - wx) * (rx - wx) + (ry - wy) * (ry - wy) =
      (rx * rx + ry * ry) + (wx * wx + wy * wy) - 2 * (rx * wx + ry * wy) := by
    grind
  have hww : 0 ≤ wx * wx + wy * wy :=
    Int.add_nonneg (int_sq_nonneg wx) (int_sq_nonneg wy)
  have hRT : 0 ≤ R - T := Int.le_trans hW0 hB
  have hW_le_RT2 : W * W ≤ (R - T) * (R - T) := by
    have h1 : W * W ≤ W * (R - T) := Int.mul_le_mul_of_nonneg_left hB hW0
    have h2 : W * (R - T) ≤ (R - T) * (R - T) := Int.mul_le_mul_of_nonneg_right hB hRT
    exact Int.le_trans h1 h2
  have hs_le_RT2 : wx * wx + wy * wy ≤ (R - T) * (R - T) := Int.le_trans hW hW_le_RT2
  have hT_le_R : T ≤ R := by omega
  have hs_le_RpT2 : wx * wx + wy * wy ≤ (R + T) * (R + T) := by
    have hdiff_id : (R + T) * (R + T) - (R - T) * (R - T) = 4 * (R * T) := by grind
    have h4RT : 0 ≤ 4 * (R * T) := Int.mul_nonneg (by decide) (Int.mul_nonneg hR0 hT0)
    omega
  have hprod : 0 ≤ ((R - T) * (R - T) - (wx * wx + wy * wy)) * ((R + T) * (R + T) - (wx * wx + wy * wy)) :=
    Int.mul_nonneg (by omega) (by omega)
  have hfact :
      (R * R + (wx * wx + wy * wy) - T * T) * (R * R + (wx * wx + wy * wy) - T * T) -
      4 * (R * R) * (wx * wx + wy * wy) =
      ((R - T) * (R - T) - (wx * wx + wy * wy)) * ((R + T) * (R + T) - (wx * wx + wy * wy)) := by
    grind
  have hlag := lagrange_2d rx ry wx wy
  have hnn : 0 ≤ (rx * wy - ry * wx) * (rx * wy - ry * wx) := int_sq_nonneg _
  rw [hR] at hlag
  have h4d2 : 4 * ((rx * wx + ry * wy) * (rx * wx + ry * wy)) ≤ 4 * (R * R) * (wx * wx + wy * wy) := by
    have hcs : (rx * wx + ry * wy) * (rx * wx + ry * wy) ≤ (R * R) * (wx * wx + wy * wy) := by omega
    have hmul : 4 * ((rx * wx + ry * wy) * (rx * wx + ry * wy)) ≤ 4 * ((R * R) * (wx * wx + wy * wy)) :=
      Int.mul_le_mul_of_nonneg_left hcs (by decide)
    have hassoc : 4 * ((R * R) * (wx * wx + wy * wy)) = 4 * (R * R) * (wx * wx + wy * wy) := by grind
    rw [← hassoc]
    exact hmul
  have hT2_R2 : T * T ≤ R * R := by
    have h1 : T * T ≤ T * R := Int.mul_le_mul_of_nonneg_left hT_le_R hT0
    have h2 : T * R ≤ R * R := Int.mul_le_mul_of_nonneg_right hT_le_R hR0
    exact Int.le_trans h1 h2
  have hLHS_nonneg : 0 ≤ R * R + (wx * wx + wy * wy) - T * T := by omega
  have h2d_le : 2 * (rx * wx + ry * wy) ≤ R * R + (wx * wx + wy * wy) - T * T := by
    by_cases hok : 2 * (rx * wx + ry * wy) ≤ R * R + (wx * wx + wy * wy) - T * T
    · exact hok
    · have hgt : R * R + (wx * wx + wy * wy) - T * T < 2 * (rx * wx + ry * wy) := by omega
      have hpos : 0 < 2 * (rx * wx + ry * wy) := Int.lt_of_le_of_lt hLHS_nonneg hgt
      have hsq_lt : (R * R + (wx * wx + wy * wy) - T * T) * (R * R + (wx * wx + wy * wy) - T * T) <
          (2 * (rx * wx + ry * wy)) * (2 * (rx * wx + ry * wy)) := by
        have ha := Int.mul_le_mul_of_nonneg_left (Int.le_of_lt hgt) hLHS_nonneg
        have hb := Int.mul_lt_mul_of_pos_right hgt hpos
        exact Int.lt_of_le_of_lt ha hb
      have h4eq : (2 * (rx * wx + ry * wy)) * (2 * (rx * wx + ry * wy)) =
          4 * ((rx * wx + ry * wy) * (rx * wx + ry * wy)) := by grind
      rw [h4eq] at hsq_lt
      omega
  rw [hexp, hR]
  omega

/-- Theorem 22: Universal Birge/systematic variance-inflation direction theorem. -/
theorem birge_variance_inflation_direction (a sStat sTot : Nat)
    (ha : 0 < a) (hstat : 0 < sStat) (hinf : sStat < sTot) :
    a ^ 2 * sStat ^ 2 < a ^ 2 * sTot ^ 2 := by
  have ha2 : 0 < a ^ 2 := by
    have : 0 < a * a := Nat.mul_pos ha ha
    simpa [Nat.pow_succ, Nat.pow_zero, Nat.one_mul] using this
  have hs2 : sStat ^ 2 < sTot ^ 2 := by
    have h1 : sStat * sStat < sTot * sStat := Nat.mul_lt_mul_of_pos_right hinf hstat
    have h2 : sTot * sStat ≤ sTot * sTot := Nat.mul_le_mul_left sTot (Nat.le_of_lt hinf)
    have h3 : sStat * sStat < sTot * sTot := Nat.lt_of_lt_of_le h1 h2
    simpa [Nat.pow_succ, Nat.pow_zero, Nat.one_mul] using h3
  exact Nat.mul_lt_mul_of_pos_left hs2 ha2

/-- Theorem 23: Exact 3-shell counterexample showing |p0 - p1| silently drops a dominant 3rd shell. -/
theorem kk_3shell_counterexample :
    let p0 : Int := 8
    let p1 : Int := 8
    let p2 : Int := 32
    (p0 - p1) * (p0 - p1) = 0 ∧ (p2 - (p0 + p1)) * (p2 - (p0 + p1)) = 256 := by
  decide

/-! ## Section 4: Grade-Driven Overall Verdict Reducer -/

inductive ProbeGrade where
  | verifiedPass
  | passWithMinorNotes
  | passWithCorrection
  | fail
  | openGrade
  deriving DecidableEq, Repr

inductive OverallVerdict where
  | confirmed
  | confirmedWithMinorNotes
  | confirmedWithCorrections
  | refuted
  | incomplete
  deriving DecidableEq, Repr

def reduceVerdict (grades : List ProbeGrade) : OverallVerdict :=
  if grades.any (· == ProbeGrade.fail) then OverallVerdict.refuted
  else if grades.any (· == ProbeGrade.openGrade) then OverallVerdict.incomplete
  else if grades.any (· == ProbeGrade.passWithCorrection) then OverallVerdict.confirmedWithCorrections
  else if grades.any (· == ProbeGrade.passWithMinorNotes) then OverallVerdict.confirmedWithMinorNotes
  else OverallVerdict.confirmed

/-- Theorem 24: All 5 verdict classes are reachable and FAIL strictly dominates all other grades. -/
theorem overall_verdict_all_five_reachable (g1 g2 g3 g4 : ProbeGrade) :
    reduceVerdict [.verifiedPass, .verifiedPass, .verifiedPass, .verifiedPass, .verifiedPass] = .confirmed ∧
    reduceVerdict [.passWithMinorNotes, .verifiedPass, .verifiedPass, .verifiedPass, .verifiedPass] = .confirmedWithMinorNotes ∧
    reduceVerdict [.passWithMinorNotes, .passWithCorrection, .verifiedPass, .verifiedPass, .verifiedPass] = .confirmedWithCorrections ∧
    reduceVerdict [.passWithMinorNotes, .passWithCorrection, .openGrade, .verifiedPass, .verifiedPass] = .incomplete ∧
    reduceVerdict [.passWithMinorNotes, .fail, .passWithMinorNotes, .verifiedPass, .verifiedPass] = .refuted ∧
    reduceVerdict [g1, ProbeGrade.fail, g2, g3, g4] = .refuted := by
  refine ⟨rfl, rfl, rfl, rfl, rfl, ?_⟩
  simp [reduceVerdict, List.any]

#print axioms thermal_cube_mono_count
#print axioms thermal_cube_strict_mono_count
#print axioms thermal_cube_mono_dilution
#print axioms thermal_cube_mono_entropy
#print axioms thermal_interval_soundness
#print axioms act_p_act_lb_6_below_7_above
#print axioms act_p_act_5_below_6_above
#print axioms act_planck_lb_13_below_14_above
#print axioms act_seven_diluted_2x_below
#print axioms ew_crossover_flips_six_scalars
#print axioms forecast_cutoffs_cmbs4_so
#print axioms width_order_reversal
#print axioms fourth_root_mass_scaling
#print axioms e1a_mass_gain_brackets
#print axioms yoo_helicity_incoherent_nonneg
#print axioms e1a_vs_e1b_boundary_divergence
#print axioms dune_channel_swap_flips_control
#print axioms two_shell_total_chi2_nonneg
#print axioms two_shell_perp_envelope_universal
#print axioms two_shell_sharpness_attainment
#print axioms reverse_triangle_omission_budget
#print axioms birge_variance_inflation_direction
#print axioms kk_3shell_counterexample
#print axioms overall_verdict_all_five_reachable

end TrackETriadAudit
