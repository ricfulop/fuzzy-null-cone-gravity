/-!
Wave 17 Track 17F: exact arithmetic behind the calibrated echo search and the cosmology Monte Carlo.

Pure `Init` (Lean 4.36.0). What this file covers, and nothing more:
  1. rank-to-p conversions: a pooled rank p = (k+1)/(N+1) satisfies p ≤ 0.0027 = 27/10000 exactly when
     10000 (k+1) ≤ 27 (N+1); the attainable floor 1/(N+1) reaches 0.0027 iff N ≥ 370;
  2. the Westfall-Young familywise floors (m+1)/(N+1) at the two measured background sizes
     (GW150914: N = 3740, GW190519_153544: N = 907), and the Monte Carlo rank thresholds at 20,000
     simulations for 0.0027, the registered 0.00135 (3 sigma one-sided) and 0.0228 (2 sigma one-sided);
  3. Bonferroni over the 64-row bank needs N ≥ 23,703 background windows for one row to reach 0.0027;
  4. window-count arithmetic on a lattice of anchors with spacing D and window length W inside a clean span L
     (all in centiseconds): exactly (L - W)/D + 1 windows fit, so 370 windows need a span of 369 D + W;
  5. Sidak: 1 - (1-p)^m ≤ m p (Bernoulli), monotonicity in p, the two-event form 2p - p^2, a bracket of the
     two-event per-event threshold (0.0013509 passes, 0.0013510 fails), and the two-event value at each
     event's single-window floor.
It does NOT cover the echo statistic, the background's exchangeability, the bicubic emulator, or any
statement about gravitational physics. Floating-point inputs (window spacing, end times) enter only as
the rational or integer values written below.
-/

namespace Track17F

/-! ## 1. Rank to p -/

/-- `RankP k N`: the pooled p-value (k+1)/(N+1) is at most 27/10000 (cross-multiplied, exact). -/
def RankP (k N : Nat) : Prop := 10000 * (k + 1) ≤ 27 * (N + 1)

instance (k N : Nat) : Decidable (RankP k N) := inferInstanceAs (Decidable (_ ≤ _))

theorem rankP_iff_rat (k N : Nat) :
    RankP k N ↔ ((k + 1 : Nat) : Rat) / ((N + 1 : Nat) : Rat) ≤ 27 / 10000 := by
  unfold RankP
  have hN : (0 : Rat) < ((N + 1 : Nat) : Rat) := by
    have : (0 : Nat) < N + 1 := Nat.succ_pos N
    exact_mod_cast this
  have key : ((k + 1 : Nat) : Rat) / ((N + 1 : Nat) : Rat) ≤ 27 / 10000 ↔
      ((k + 1 : Nat) : Rat) ≤ 27 / 10000 * ((N + 1 : Nat) : Rat) := by
    rw [← Rat.not_lt, ← Rat.not_lt, Rat.lt_div_iff hN]
  rw [key]
  constructor
  · intro h
    have h' : ((10000 * (k + 1) : Nat) : Rat) ≤ ((27 * (N + 1) : Nat) : Rat) := by exact_mod_cast h
    push_cast at h' ⊢
    grind
  · intro h
    have h' : ((10000 * (k + 1) : Nat) : Rat) ≤ ((27 * (N + 1) : Nat) : Rat) := by
      push_cast at h ⊢
      grind
    exact_mod_cast h'

/-- More exceedances never help. -/
theorem rankP_antitone {k k' N : Nat} (h : k' ≤ k) (hp : RankP k N) : RankP k' N := by
  unfold RankP at *
  omega

/-- The single-window floor 1/(N+1) reaches 0.0027 iff N ≥ 370. -/
theorem floor_reaches_iff (N : Nat) : RankP 0 N ↔ 370 ≤ N := by
  unfold RankP
  omega

theorem attainable_iff (N : Nat) : (∃ k, RankP k N) ↔ 370 ≤ N := by
  constructor
  · rintro ⟨k, hk⟩
    unfold RankP at hk
    omega
  · intro h
    exact ⟨0, (floor_reaches_iff N).2 h⟩

/-- 369 background windows are not enough: the floor is 1/370 > 0.0027. -/
theorem n369_fails : ¬ RankP 0 369 := by decide

/-! ## 2. Familywise floors at the measured background sizes and the Monte Carlo threshold -/

/-- GW150914 (N = 3740): with m distinct row maximizers among the background, (m+1)/3741 ≤ 0.0027 iff m ≤ 9. -/
theorem fw_floor_GW150914 (m : Nat) : RankP m 3740 ↔ m ≤ 9 := by
  unfold RankP
  omega

/-- GW190519_153544 (N = 907): (m+1)/908 ≤ 0.0027 iff m ≤ 1. -/
theorem fw_floor_GW190519 (m : Nat) : RankP m 907 ↔ m ≤ 1 := by
  unfold RankP
  omega

/-- GW190519_153544, secondary transient-vetoed analysis (dossier v2.1; N = 887 after the |y| > 25 veto):
(m+1)/888 ≤ 0.0027 iff m ≤ 1. -/
theorem fw_floor_GW190519_vetoed (m : Nat) : RankP m 887 ↔ m ≤ 1 := by
  unfold RankP
  omega

/-- Cosmology Monte Carlo with 20,000 simulations: (k+1)/20001 ≤ 0.0027 iff k ≤ 53 exceedances. -/
theorem mc_threshold_20000 (k : Nat) : RankP k 20000 ↔ k ≤ 53 := by
  unfold RankP
  omega

/-- General rational threshold num/den: (k+1)/(N+1) ≤ num/den, cross-multiplied. -/
def RankPle (num den k N : Nat) : Prop := den * (k + 1) ≤ num * (N + 1)

/-- Registered cosmology rule (dossier v2): A_L-robust preference needs sup p ≤ 0.00135 (3 sigma one-sided);
with 20,000 simulations that is at most 26 exceedances. -/
theorem mc_3sigma_one_sided (k : Nat) : RankPle 135 100000 k 20000 ↔ k ≤ 26 := by
  unfold RankPle
  omega

/-- The preference is falsified for an SN sample if sup p > 0.0228 (2 sigma one-sided) under every
independent combination; with 20,000 simulations, p ≤ 0.0228 iff at most 455 exceedances. -/
theorem mc_2sigma_one_sided (k : Nat) : RankPle 228 10000 k 20000 ↔ k ≤ 455 := by
  unfold RankPle
  omega

/-- The 200,000-simulation supplement at the Lambda corner (decision D35): p ≤ 0.00135 iff at most 269
exceedances. -/
theorem mc_3sigma_200k (k : Nat) : RankPle 135 100000 k 200000 ↔ k ≤ 269 := by
  unfold RankPle
  omega

/-- The 200,000-simulation supplement: p ≤ 0.0228 iff at most 4,559 exceedances. -/
theorem mc_2sigma_200k (k : Nat) : RankPle 228 10000 k 200000 ↔ k ≤ 4559 := by
  unfold RankPle
  omega

/-! ## 3. Bonferroni over the bank -/

/-- `BonfP R k N`: R (k+1)/(N+1) ≤ 27/10000. -/
def BonfP (R k N : Nat) : Prop := 10000 * R * (k + 1) ≤ 27 * (N + 1)

theorem bonf_64_needs (N : Nat) : BonfP 64 0 N ↔ 23703 ≤ N := by
  unfold BonfP
  omega

theorem bonf_64_fails_GW150914 : ¬ BonfP 64 0 3740 := by
  unfold BonfP
  omega

/-! ## 4. Window counts on an anchor lattice (centiseconds) -/

/-- An anchor k·D with window length W fits in a clean span L iff k ≤ (L - W)/D. -/
theorem fits_iff (k D W L : Nat) (hD : 0 < D) (hW : W ≤ L) : k * D + W ≤ L ↔ k ≤ (L - W) / D := by
  rw [Nat.le_div_iff_mul_le hD]
  omega

theorem countP_range_le (n c : Nat) : (List.range n).countP (fun k => decide (k ≤ c)) = min n (c + 1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [List.range_succ, List.countP_append, ih]
    by_cases h : n ≤ c
    · simp [h]
      omega
    · simp [h]
      omega

/-- Among the first n lattice anchors, exactly min n ((L - W)/D + 1) windows fit. -/
theorem window_count (n D W L : Nat) (hD : 0 < D) (hW : W ≤ L) :
    (List.range n).countP (fun k => decide (k * D + W ≤ L)) = min n ((L - W) / D + 1) := by
  have h : (fun k => decide (k * D + W ≤ L)) = (fun k => decide (k ≤ (L - W) / D)) := by
    funext k
    simp only [decide_eq_decide]
    exact fits_iff k D W L hD hW
  rw [h, countP_range_le]

/-- 370 windows fit in a clean span L iff L ≥ 369 D + W. -/
theorem span_for_370 (D W L : Nat) (hD : 0 < D) (hW : W ≤ L) : 370 ≤ (L - W) / D + 1 ↔ 369 * D + W ≤ L := by
  have := fits_iff 369 D W L hD hW
  rw [Nat.mul_comm] at this
  omega

/-- GW150914: spacing 1.08 s, latest template end 1.10 s (rounded up): 370 windows need 399.62 s. -/
theorem span_GW150914 : 369 * 108 + 110 = 39962 := by decide

/-- GW190519_153544: spacing 2.84 s, latest template end 2.92 s (rounded up): 370 windows need 1050.88 s. -/
theorem span_GW190519 : 369 * 284 + 292 = 105088 := by decide

/-- A 4096 s span holds at most 3792 (GW150914) and 1442 (GW190519_153544) lattice windows. -/
theorem max_windows_4096 : (409600 - 110) / 108 + 1 = 3792 ∧ (409600 - 292) / 284 + 1 = 1442 := by decide

/-! ## 5. Sidak -/

/-- Sidak-corrected p for m independent looks. -/
def sidak (p : Rat) (m : Nat) : Rat := 1 - (1 - p) ^ m

theorem pow_nonneg' (x : Rat) (hx : 0 ≤ x) : ∀ m : Nat, 0 ≤ x ^ m
  | 0 => by
    rw [Rat.pow_zero]
    decide
  | m + 1 => by
    rw [Rat.pow_succ]
    exact Rat.mul_nonneg (pow_nonneg' x hx m) hx

/-- Bernoulli: 1 - m p ≤ (1 - p)^m for 0 ≤ p ≤ 1. -/
theorem bernoulli (p : Rat) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) : ∀ m : Nat, 1 - (m : Rat) * p ≤ (1 - p) ^ m
  | 0 => by
    rw [Rat.pow_zero]
    push_cast
    grind
  | m + 1 => by
    have ih := bernoulli p hp0 hp1 m
    have hq : 0 ≤ 1 - p := by grind
    have step : (1 - (m : Rat) * p) * (1 - p) ≤ (1 - p) ^ m * (1 - p) :=
      Rat.mul_le_mul_of_nonneg_right ih hq
    have hsq : 0 ≤ (m : Rat) * (p * p) := Rat.mul_nonneg (by exact_mod_cast Nat.zero_le m) (Rat.mul_nonneg hp0 hp0)
    rw [Rat.pow_succ]
    push_cast
    grind

/-- Sidak never exceeds Bonferroni. -/
theorem sidak_le_bonferroni (p : Rat) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (m : Nat) : sidak p m ≤ (m : Rat) * p := by
  unfold sidak
  have := bernoulli p hp0 hp1 m
  grind

/-- Sidak is monotone in the per-look p. -/
theorem sidak_mono (p q : Rat) (hpq : p ≤ q) (hq : q ≤ 1) : ∀ m : Nat, sidak p m ≤ sidak q m := by
  intro m
  unfold sidak
  suffices h : (1 - q) ^ m ≤ (1 - p) ^ m by grind
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Rat.pow_succ, Rat.pow_succ]
    have h1 : 0 ≤ 1 - q := by grind
    have h2 : (1 - q) ^ m * (1 - q) ≤ (1 - p) ^ m * (1 - q) := Rat.mul_le_mul_of_nonneg_right ih h1
    have h3 : (1 - p) ^ m * (1 - q) ≤ (1 - p) ^ m * (1 - p) :=
      Rat.mul_le_mul_of_nonneg_left (by grind) (pow_nonneg' (1 - p) (by grind) m)
    grind

theorem sidak_two (p : Rat) : sidak p 2 = 2 * p - p * p := by
  unfold sidak
  rw [Rat.pow_succ, Rat.pow_succ, Rat.pow_zero]
  grind

/-- Two events: a per-event p of 0.0013509 passes 0.0027 after Sidak ... -/
theorem sidak_two_pass : sidak (13509 / 10000000) 2 ≤ 27 / 10000 := by
  rw [sidak_two]
  decide +kernel

/-- ... and 0.0013510 fails, so the per-event threshold lies in [0.0013509, 0.0013510). -/
theorem sidak_two_fail : 27 / 10000 < sidak (13510 / 10000000) 2 := by
  rw [sidak_two]
  decide +kernel

/-- Every p at or below the bracket passes. -/
theorem sidak_two_pass_below (p : Rat) (h : p ≤ 13509 / 10000000) : sidak p 2 ≤ 27 / 10000 :=
  Rat.le_trans (sidak_mono p _ h (by decide +kernel) 2) sidak_two_pass

/-- Two-event Sidak at each event's single-window floor (exact). -/
theorem sidak_two_floor_GW150914 : sidak (1 / 3741) 2 = 7481 / 13995081 := by
  rw [sidak_two]
  decide +kernel

theorem sidak_two_floor_GW190519 : sidak (1 / 908) 2 = 1815 / 824464 := by
  rw [sidak_two]
  decide +kernel

end Track17F

#print axioms Track17F.rankP_iff_rat
#print axioms Track17F.attainable_iff
#print axioms Track17F.fw_floor_GW150914
#print axioms Track17F.fw_floor_GW190519
#print axioms Track17F.fw_floor_GW190519_vetoed
#print axioms Track17F.mc_threshold_20000
#print axioms Track17F.mc_3sigma_one_sided
#print axioms Track17F.mc_2sigma_one_sided
#print axioms Track17F.mc_3sigma_200k
#print axioms Track17F.mc_2sigma_200k
#print axioms Track17F.bonf_64_needs
#print axioms Track17F.window_count
#print axioms Track17F.span_for_370
#print axioms Track17F.max_windows_4096
#print axioms Track17F.sidak_le_bonferroni
#print axioms Track17F.sidak_mono
#print axioms Track17F.sidak_two_pass
#print axioms Track17F.sidak_two_fail
#print axioms Track17F.sidak_two_pass_below
#print axioms Track17F.sidak_two_floor_GW150914
#print axioms Track17F.sidak_two_floor_GW190519
