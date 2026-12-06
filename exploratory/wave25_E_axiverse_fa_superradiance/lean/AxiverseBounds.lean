/-
Pure Init Lean 4.36.0 formalization of exact algebraic bounds and Day-0
conservative verdict lattice properties for Wave 25 Lane E-Axiverse-fa.
Kernel-checked using only Lean core axioms.
-/

namespace AxiverseBounds

/-- Cross-multiplied Kerr superradiance condition monotonicity:
if 0 < r2 <= r1 and a1 <= a2, then alpha * (2 * r1) < a1 implies alpha * (2 * r2) < a2. -/
theorem kerr_sr_threshold_sound
    (alpha a1 a2 r1 r2 : Nat)
    (ha : a1 <= a2)
    (hr : r2 <= r1)
    (hcut : alpha * (2 * r1) < a1) :
    alpha * (2 * r2) < a2 := by
  have hmul : alpha * (2 * r2) <= alpha * (2 * r1) := by
    apply Nat.mul_le_mul_left
    exact Nat.mul_le_mul_left 2 hr
  exact Nat.lt_of_lt_of_le (Nat.lt_of_le_of_lt hmul hcut) ha

/-- Monotonicity of superradiant phase-space window:
smaller gravitational parameter alpha' <= alpha preserves the threshold. -/
theorem kerr_sr_alpha_monotone
    (alpha1 alpha2 a r_plus : Nat)
    (halpha : alpha1 <= alpha2)
    (hcut : alpha2 * (2 * r_plus) < a) :
    alpha1 * (2 * r_plus) < a := by
  have hmul : alpha1 * (2 * r_plus) <= alpha2 * (2 * r_plus) :=
    Nat.mul_le_mul_right (2 * r_plus) halpha
  exact Nat.lt_of_le_of_lt hmul hcut

/-- Unquenched BHSR box soundness: if f_lo <= f, f_cd <= f_cd_max, and
f_lo > k * f_cd_max with k >= 2, then f > f_cd and f_lo^2 <= f^2 (tau_sd <= tau_sd_max). -/
theorem spindown_unquenched_interval_sound
    (f_lo f f_cd f_cd_max k : Nat)
    (hf : f_lo <= f)
    (hcd : f_cd <= f_cd_max)
    (hk : 2 <= k)
    (hcd_pos : 0 < f_cd_max)
    (hmargin : k * f_cd_max < f_lo) :
    f_cd < f /\ f_lo * f_lo <= f * f := by
  constructor
  · have h1 : f_cd_max < k * f_cd_max := by
      have h2 : 1 * f_cd_max < 2 * f_cd_max := by omega
      have h3 : 2 * f_cd_max <= k * f_cd_max := Nat.mul_le_mul_right f_cd_max hk
      omega
    have h4 : f_cd_max < f_lo := Nat.lt_trans h1 hmargin
    exact Nat.lt_of_le_of_lt hcd (Nat.lt_of_lt_of_le h4 hf)
  · exact Nat.mul_le_mul hf hf

/-- Deep-quenched BHSR box soundness (0.05 * f_CD_min rule):
if f <= f_hi, f_cd_min <= f_cd, and 20 * f_hi < f_cd_min, then 20 * f < f_cd and f < f_cd. -/
theorem quenched_interval_sound
    (f f_hi f_cd_min f_cd : Nat)
    (hf : f <= f_hi)
    (hcd : f_cd_min <= f_cd)
    (hquench : 20 * f_hi < f_cd_min) :
    20 * f < f_cd /\ f < f_cd := by
  have h20 : 20 * f <= 20 * f_hi := Nat.mul_le_mul_left 20 hf
  have hlt : 20 * f < f_cd := Nat.lt_of_le_of_lt (Nat.le_trans h20 (Nat.le_refl _)) (Nat.lt_of_lt_of_le hquench hcd)
  constructor
  · exact hlt
  · omega

/-- QCD axion cooling interval exclusion soundness:
m_a = C / f_a > M_cut across [f_lo, f_hi] when M_cut * f_hi < C_lo <= C. -/
theorem qcd_cooling_exclusion_sound
    (C_lo C M_cut f f_hi : Nat)
    (hC : C_lo <= C)
    (hf : f <= f_hi)
    (hexcl : M_cut * f_hi < C_lo) :
    M_cut * f < C := by
  have hmul : M_cut * f <= M_cut * f_hi := Nat.mul_le_mul_left M_cut hf
  exact Nat.lt_of_le_of_lt hmul (Nat.lt_of_lt_of_le hexcl hC)

/-- QCD axion cooling interval survival soundness:
m_a = C / f_a < M_cut across [f_lo, f_hi] when C <= C_hi < M_cut * f_lo. -/
theorem qcd_cooling_survival_sound
    (C C_hi M_cut f_lo f : Nat)
    (hC : C <= C_hi)
    (hf : f_lo <= f)
    (hsurv : C_hi < M_cut * f_lo) :
    C < M_cut * f := by
  have hmul : M_cut * f_lo <= M_cut * f := Nat.mul_le_mul_left M_cut hf
  exact Nat.lt_of_le_of_lt hC (Nat.lt_of_lt_of_le hsurv hmul)

/-- Concrete KSVZ NS cooling controls (scaled units 1e-10 eV * GeV):
C_lo = 56278 * 10^14, C_hi = 57722 * 10^14, M_cut = 16 * 10^7 (16 meV).
Control 1: f_hi = 2 * 10^8 GeV -> M_cut * f_hi < C_lo (excluded).
Control 2: f_lo = 8 * 10^15 GeV -> C_hi < M_cut * f_lo (survives). -/
theorem qcd_ksvz_controls_certified :
    (160000000 : Nat) * 200000000 < (56278 : Nat) * 100000000000000 /\
    (57722 : Nat) * 100000000000000 < (160000000 : Nat) * 8000000000000000 := by
  decide

/-- Instanton monotonic box soundness:
for monotone h (in Lambda_UV) and antitone g (in tau_a),
[lam_lo, lam_hi] x [tau_lo, tau_hi] is enclosed by [h lam_lo * g tau_hi, h lam_hi * g tau_lo]. -/
theorem instanton_monotonic_box_sound
    (h g : Nat -> Nat)
    (lam_lo lam lam_hi tau_lo tau tau_hi : Nat)
    (h_mono : forall x y, x <= y -> h x <= h y)
    (g_anti : forall x y, x <= y -> g y <= g x)
    (hlam1 : lam_lo <= lam) (hlam2 : lam <= lam_hi)
    (htau1 : tau_lo <= tau) (htau2 : tau <= tau_hi) :
    h lam_lo * g tau_hi <= h lam * g tau /\
    h lam * g tau <= h lam_hi * g tau_lo := by
  have hh1 : h lam_lo <= h lam := h_mono lam_lo lam hlam1
  have hh2 : h lam <= h lam_hi := h_mono lam lam_hi hlam2
  have gg1 : g tau_hi <= g tau := g_anti tau tau_hi htau2
  have gg2 : g tau <= g tau_lo := g_anti tau_lo tau htau1
  exact ⟨Nat.mul_le_mul hh1 gg1, Nat.mul_le_mul hh2 gg2⟩

inductive SubVerdict where
  | excluded95
  | flagged
  | within
  | open_
  | notApplicable
  deriving DecidableEq, Repr

inductive OverallVerdict where
  | excluded
  | survivesDay0
  | flaggedFollowup
  | open_
  deriving DecidableEq, Repr

def hasSub (target b q u : SubVerdict) : Bool :=
  (b == target) || (q == target) || (u == target)

def allWithinOrNA (b q u : SubVerdict) : Bool :=
  ((b == SubVerdict.within) || (b == SubVerdict.notApplicable)) &&
  ((q == SubVerdict.within) || (q == SubVerdict.notApplicable)) &&
  ((u == SubVerdict.within) || (u == SubVerdict.notApplicable))

def reduceOverall (b q u : SubVerdict) : OverallVerdict :=
  if hasSub SubVerdict.excluded95 b q u then
    OverallVerdict.excluded
  else if hasSub SubVerdict.open_ b q u then
    OverallVerdict.open_
  else if !(hasSub SubVerdict.within b q u || hasSub SubVerdict.flagged b q u) then
    OverallVerdict.open_
  else if hasSub SubVerdict.flagged b q u then
    OverallVerdict.flaggedFollowup
  else if allWithinOrNA b q u then
    OverallVerdict.survivesDay0
  else
    OverallVerdict.open_

/-- Any EXCLUDED_95 sub-corridor forces overall EXCLUDED. -/
theorem day0_excl_dominates (b q u : SubVerdict)
    (hex : b = SubVerdict.excluded95 \/ q = SubVerdict.excluded95 \/ u = SubVerdict.excluded95) :
    reduceOverall b q u = OverallVerdict.excluded := by
  cases b <;> cases q <;> cases u <;> simp [reduceOverall, hasSub] at * <;> rfl

/-- Fail-closed OPEN rule: with no EXCLUDED_95, any OPEN sub-corridor forces overall OPEN. -/
theorem day0_open_fail_closed (b q u : SubVerdict)
    (hno : b != SubVerdict.excluded95 /\ q != SubVerdict.excluded95 /\ u != SubVerdict.excluded95)
    (hopen : b = SubVerdict.open_ \/ q = SubVerdict.open_ \/ u = SubVerdict.open_) :
    reduceOverall b q u = OverallVerdict.open_ := by
  cases b <;> cases q <;> cases u <;> simp [reduceOverall, hasSub] at *

/-- SURVIVES_DAY0 soundness: requires at least one WITHIN_SCREEN and all three in {WITHIN_SCREEN, NOT_APPLICABLE}. -/
theorem day0_survives_iff_all_within (b q u : SubVerdict) :
    reduceOverall b q u = OverallVerdict.survivesDay0 ->
    (b = SubVerdict.within \/ q = SubVerdict.within \/ u = SubVerdict.within) /\
    (b = SubVerdict.within \/ b = SubVerdict.notApplicable) /\
    (q = SubVerdict.within \/ q = SubVerdict.notApplicable) /\
    (u = SubVerdict.within \/ u = SubVerdict.notApplicable) := by
  cases b <;> cases q <;> cases u <;> simp [reduceOverall, hasSub, allWithinOrNA]

end AxiverseBounds
