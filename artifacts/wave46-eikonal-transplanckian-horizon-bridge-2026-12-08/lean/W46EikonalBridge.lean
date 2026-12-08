/-
W46-EIKONAL-BRIDGE Pure-Init Lean 4.36.0 Certificate.

Certifies the exact algebraic, order-theoretic, and scaling backbone of Wave 46 Track 3:
1. Eikonal Contraction & Multi-Channel Dissipative Unitarity:
   - Exact Q[i] norm-squared multiplicativity and unit-circle identity |e^{2i a}|^2 = 1.
   - Exact Taylor-exponential lower bound 1 + x <= expPoly N x for all N >= 1 and x >= 0,
     certifying |e^{2i(a + i b)}|^2 = (e^{-2b})^2 <= 1 for all b >= 0 (strictly < 1 for b > 0)
     and exact violation > 1 for b < 0.
   - Exact elastic optical-theorem saturation Im T - |T|^2 = 0 for S = e^{2i a} (b = 0),
     contrasted with unresummed Born unitarity violation |1 + 2i delta|^2 = 1 + 4 delta^2 > 1.
   - Exact multi-channel Lumer-Phillips dissipativity identity <v, (A + A^dag) v> = -4 <v, H_I v> <= 0
     for A = 2i H_R - 2 H_I with Hermitian H_R, H_I and PSD 2x2 / 3x3 H_I (even when [H_R, H_I] != 0).
2. CEMZ Shapiro Causality Monotonicity & Birefringent Negative Control:
   - Exact 1PM Shapiro monotonicity 0 < E_1 < E_2 => G_N E_1^2 L < G_N E_2^2 L and positive delay
     d delta_0 / dE = 2 G_N E L > 0.
   - Exact 3PM ACV/DHRV massless time-delay positivity d delta_2 / dE = 8 G_N^3 E^3 / b^2 > 0
     and exact deflection angle ratio Theta_3PM / Theta_1PM = (4/3 x^3) / (2 x) = (2/3) x^2.
   - Exact UV-softened derivative positivity G_N (I - 1/(2 Y_0)) > 0 whenever I > 1/(2 Y_0).
   - Exact CEMZ birefringent negative control: splitting [[t0, d], [d, t0]] produces a negative
     eigenvalue t0 - d < 0 (superluminal time advance) whenever d > t0 > 0.
3. Exact R_s vs ell_UV Crossover & Classical Collapse Breakdown Algebra:
   - Exact R_s(E) = 2 G_N E = E / (4 pi M_P^2) and crossover equivalence
     R_s(E) = ell_UV <=> E = 4 pi M_P^2 / M_UV, strictly decreasing in M_UV.
   - Exact horizon area at R_s = ell_UV: A_Pl = 32 pi^2 (M_P / M_UV)^2.
   - Exact breakdown condition 0 < b < R_s <=> (R_s / b)^2 > 1, and exact horizon-boundary values
     at b = R_s ((R_s/b)^2 = 1, Theta_1PM = 2, Theta_3PM/Theta_1PM = 2/3).
4. Exact A(s) = 16 pi G_N^2 s -> k(A) = floor(A/4) Bridge Scaling to W45-PRINCIPAL3D:
   - Exact Planck-area identity A_Pl = (16 pi G_N^2 s) / G_N = 16 pi G_N s = 2 s / M_P^2.
   - Exact W45-PRINCIPAL3D rung entries: E = 8 M_P => A_Pl = 128, k = 32, p = 34;
     E = 10 M_P => A_Pl = 200, k = 50, p = 52; A = 65536 => k = 16384, p = 16386.
   - Exact scaling orders at b = eta R_s: G_N^2 s / b^2 = 1/(4 eta^2) = O(A^0),
     G_N / b^2 = 4 pi / (eta^2 A_Pl) = O(A^-1), (G_N / b^2)^2 = 16 pi^2 / (eta^4 A_Pl^2) = O(A^-2),
     and O(A^-2) strict subdominance c2 / A^2 < c1 / A for all A > c2 / c1.
   - Exact SM48 species-cell headroom (> 6x above Bekenstein-Hawking minimum cell area 200 ln 2)
     and exact finite-area boundary exponent identity (1 + 1/u)/(1 + 2/u) = 1 - 1/(u + 2) < 1.

Pure Init only (zero imports, zero sorry, zero custom axioms, zero native_decide).
-/

open Lean.Grind

namespace W46EikonalBridge

/-! ## Helper Lemmas over Rat and Nat -/

theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Rat.mul_nonneg hx hx
  · have hneg : 0 ≤ -x := by grind
    have hmul : 0 ≤ (-x) * (-x) := Rat.mul_nonneg hneg hneg
    have heq : (-x) * (-x) = x * x := by grind
    grind

theorem rat_sq_pos {x : Rat} (hx : x ≠ 0) : 0 < x * x := by
  by_cases hpos : 0 < x
  · have h1 := Rat.mul_lt_mul_of_pos_left hpos hpos
    grind
  · have hneg : 0 < -x := by grind
    have h1 := Rat.mul_lt_mul_of_pos_left hneg hneg
    have heq : (-x) * (-x) = x * x := by grind
    grind

theorem rat_mul_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have h1 := Rat.mul_lt_mul_of_pos_left hb ha
  grind

theorem rat_inv_pos {b : Rat} (hb : 0 < b) : 0 < b⁻¹ := by
  by_cases h : 0 < b⁻¹
  · exact h
  · have hneg : 0 ≤ -b⁻¹ := by grind
    have hbp : 0 ≤ b := by grind
    have hmul : 0 ≤ b * (-b⁻¹) := Rat.mul_nonneg hbp hneg
    have hne : b ≠ 0 := by grind
    have heq : b * (-b⁻¹) = -1 := by grind
    grind

theorem rat_div_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hinv := rat_inv_pos hb
  have hmul := rat_mul_pos ha hinv
  have heq : a / b = a * b⁻¹ := by grind
  grind

theorem rat_div_nonneg {a b : Rat} (ha : 0 ≤ a) (hb : 0 < b) : 0 ≤ a / b := by
  have hinv : 0 ≤ b⁻¹ := by
    have hp := rat_inv_pos hb
    grind
  have hmul := Rat.mul_nonneg ha hinv
  have heq : a / b = a * b⁻¹ := by grind
  grind

theorem rat_div_le_one {a b : Rat} (hb : 0 < b) (hab : a ≤ b) : a / b ≤ 1 := by
  have hdiff : 0 ≤ b - a := by grind
  have hq := rat_div_nonneg hdiff hb
  have hne : b ≠ 0 := by grind
  have heq : (b - a) / b = 1 - a / b := by grind
  grind

theorem rat_div_lt_one {a b : Rat} (hb : 0 < b) (hab : a < b) : a / b < 1 := by
  have hdiff : 0 < b - a := by grind
  have hq := rat_div_pos hdiff hb
  have hne : b ≠ 0 := by grind
  have heq : (b - a) / b = 1 - a / b := by grind
  grind

theorem rat_one_lt_div {a b : Rat} (hb : 0 < b) (hba : b < a) : 1 < a / b := by
  have hdiff : 0 < a - b := by grind
  have hq := rat_div_pos hdiff hb
  have hne : b ≠ 0 := by grind
  have heq : (a - b) / b = a / b - 1 := by grind
  grind

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ k ih =>
    unfold fact
    exact Nat.mul_pos (Nat.succ_pos k) ih

def ratPow (x : Rat) : Nat → Rat
  | 0 => 1
  | n + 1 => x * ratPow x n

theorem ratPow_nonneg {x : Rat} (hx : 0 ≤ x) (n : Nat) : 0 ≤ ratPow x n := by
  induction n with
  | zero =>
    unfold ratPow
    grind
  | succ k ih =>
    unfold ratPow
    exact Rat.mul_nonneg hx ih

/-- Truncated exponential series expPoly N x = sum_{k=0}^{N} x^k / k! over Rat. -/
def expPoly : Nat → Rat → Rat
  | 0, _ => 1
  | n + 1, x => expPoly n x + ratPow x (n + 1) / (fact (n + 1) : Rat)

theorem expPoly_one_add_le (N : Nat) (hN : 1 ≤ N) {x : Rat} (hx : 0 ≤ x) :
    1 + x ≤ expPoly N x := by
  induction N with
  | zero => omega
  | succ k ih =>
    cases k with
    | zero =>
      simp [expPoly, ratPow, fact]
      grind
    | succ m =>
      have hm : 1 ≤ m + 1 := by omega
      have hprev := ih hm
      unfold expPoly
      have hnum : 0 ≤ ratPow x (m + 2) := ratPow_nonneg hx (m + 2)
      have hden_nat : 0 < fact (m + 2) := fact_pos (m + 2)
      have hden : (0 : Rat) < (fact (m + 2) : Rat) := by
        exact_mod_cast hden_nat
      have hterm : 0 ≤ ratPow x (m + 2) / (fact (m + 2) : Rat) := rat_div_nonneg hnum hden
      grind

/-! ## 1. Eikonal Contraction & Multi-Channel Dissipative Unitarity -/

structure RatC where
  re : Rat
  im : Rat

def RatC.mul (z w : RatC) : RatC :=
  ⟨z.re * w.re - z.im * w.im, z.re * w.im + z.im * w.re⟩

def RatC.normSq (z : RatC) : Rat :=
  z.re * z.re + z.im * z.im

theorem ratC_normSq_mul (z w : RatC) :
    (z.mul w).normSq = z.normSq * w.normSq := by
  unfold RatC.mul RatC.normSq
  grind

/-- Exact algebraic factorization |e^{2i(a + ib)}|^2 = |e^{2ia}|^2 * r^2 = r^2 for unit-circle u. -/
theorem eikonal_polar_normSq (c s r : Rat) (hunit : c * c + s * s = 1) :
    (RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq = r * r := by
  have h := ratC_normSq_mul ⟨c, s⟩ ⟨r, 0⟩
  unfold RatC.normSq at h ⊢
  grind

/-- Exact eikonal amplitude contraction: for any N >= 1 and b >= 0,
    r = 1 / expPoly N (2*b) satisfies 0 < r <= 1 and |u * r|^2 <= 1. -/
theorem eikonal_contraction_nonneg (N : Nat) (hN : 1 ≤ N) (c s b : Rat)
    (hunit : c * c + s * s = 1) (hb : 0 ≤ b) :
    let e2b := expPoly N (2 * b)
    let r := 1 / e2b
    0 < r ∧ r ≤ 1 ∧ (RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq ≤ 1 := by
  have h2b : 0 ≤ 2 * b := by grind
  have hge : 1 + 2 * b ≤ expPoly N (2 * b) := expPoly_one_add_le N hN h2b
  have hpos : 0 < expPoly N (2 * b) := by grind
  have h1le : 1 ≤ expPoly N (2 * b) := by grind
  have hr_pos : 0 < 1 / expPoly N (2 * b) := rat_div_pos (by grind) hpos
  have hr_le : 1 / expPoly N (2 * b) ≤ 1 := rat_div_le_one hpos h1le
  have hns : (RatC.mul ⟨c, s⟩ ⟨1 / expPoly N (2 * b), 0⟩).normSq =
      (1 / expPoly N (2 * b)) * (1 / expPoly N (2 * b)) :=
    eikonal_polar_normSq c s (1 / expPoly N (2 * b)) hunit
  have hr_nonneg : 0 ≤ 1 / expPoly N (2 * b) := by grind
  have hdiff : 0 ≤ 1 - 1 / expPoly N (2 * b) := by grind
  have hprod : 0 ≤ (1 / expPoly N (2 * b)) * (1 - 1 / expPoly N (2 * b)) :=
    Rat.mul_nonneg hr_nonneg hdiff
  refine ⟨hr_pos, hr_le, ?_⟩
  grind

/-- Strict inelastic contraction: for b > 0, |e^{2i(a + ib)}|^2 = (e^{-2b})^2 < 1 strictly. -/
theorem eikonal_strict_absorption (N : Nat) (hN : 1 ≤ N) (c s b : Rat)
    (hunit : c * c + s * s = 1) (hb : 0 < b) :
    let r := 1 / expPoly N (2 * b)
    r < 1 ∧ (RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq < 1 := by
  have h2b : 0 ≤ 2 * b := by grind
  have hge : 1 + 2 * b ≤ expPoly N (2 * b) := expPoly_one_add_le N hN h2b
  have hgt : 1 < expPoly N (2 * b) := by grind
  have hpos : 0 < expPoly N (2 * b) := by grind
  have hr_lt : 1 / expPoly N (2 * b) < 1 := rat_div_lt_one hpos hgt
  have hr_pos : 0 < 1 / expPoly N (2 * b) := rat_div_pos (by grind) hpos
  have hns := eikonal_polar_normSq c s (1 / expPoly N (2 * b)) hunit
  have hdiff : 0 < 1 - 1 / expPoly N (2 * b) := by grind
  have hprod : 0 < (1 / expPoly N (2 * b)) * (1 - 1 / expPoly N (2 * b)) :=
    rat_mul_pos hr_pos hdiff
  exact ⟨hr_lt, by grind⟩

/-- Exact unitarity violation under negative absorption b < 0: e^{-2b} = expPoly N (2*(-b)) > 1. -/
theorem eikonal_negative_absorption_violates (N : Nat) (hN : 1 ≤ N) (b : Rat) (hb : b < 0) :
    1 < expPoly N (-2 * b) := by
  have hpos : 0 ≤ -2 * b := by grind
  have hge := expPoly_one_add_le N hN hpos
  grind

/-- Exact elastic optical theorem for S = e^{2i a} (b = 0):
    T = (S - 1) / (2i) = (s/2, (1 - c)/2) satisfies Im(T) - |T|^2 = 0 identically. -/
theorem eikonal_elastic_optical_saturation (c s : Rat) (hunit : c * c + s * s = 1) :
    let t_re := s / 2
    let t_im := (1 - c) / 2
    t_im - (t_re * t_re + t_im * t_im) = 0 := by
  grind

/-- Unresummed real Born amplitude S_Born = 1 + 2i delta ALWAYS violates unitarity for delta != 0. -/
theorem born_real_violates_unitarity (delta : Rat) (hd : delta ≠ 0) :
    1 < (RatC.normSq ⟨1, 2 * delta⟩) := by
  unfold RatC.normSq
  have hsq : 0 < delta * delta := rat_sq_pos hd
  grind

/-- Exact 2x2 Lumer-Phillips dissipative quadratic form identity:
    For Hermitian H_R, H_I and A = 2i H_R - 2 H_I, (A + A^dag) = -4 H_I,
    so Re <v, (A + A^dag) v> = -4 <v, H_I v> <= 0 whenever H_I is PSD (h11 >= 0, h22 >= 0, det >= 0). -/
theorem lumer_phillips_2x2_dissipative (h11 h12 h22 v1 v2 : Rat)
    (h11_nn : 0 ≤ h11) (h22_nn : 0 ≤ h22) (hdet : h12 * h12 ≤ h11 * h22) :
    -4 * (h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2) ≤ 0 := by
  by_cases h0 : h11 = 0
  · have h12z : h12 = 0 := by
      by_cases h12ne : h12 = 0
      · exact h12ne
      · have hpos := rat_sq_pos h12ne
        grind
    have hv2 : 0 ≤ v2 * v2 := rat_sq_nonneg v2
    have hq : 0 ≤ h22 * (v2 * v2) := Rat.mul_nonneg h22_nn hv2
    have hq2 : h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2 = h22 * (v2 * v2) := by
      rw [h0, h12z]; grind
    grind
  · have h11_pos : 0 < h11 := by grind
    have hsq1 : 0 ≤ (h11 * v1 + h12 * v2) * (h11 * v1 + h12 * v2) :=
      rat_sq_nonneg (h11 * v1 + h12 * v2)
    have hsq2 : 0 ≤ (h11 * h22 - h12 * h12) * (v2 * v2) :=
      Rat.mul_nonneg (by grind) (rat_sq_nonneg v2)
    have hid :
        h11 * (h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2)
        = (h11 * v1 + h12 * v2) * (h11 * v1 + h12 * v2)
          + (h11 * h22 - h12 * h12) * (v2 * v2) := by
      grind
    have hmul_nn : 0 ≤ h11 * (h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2) := by grind
    have hq_nn : 0 ≤ h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2 := by
      have hdiv := rat_div_nonneg hmul_nn h11_pos
      have hne : h11 ≠ 0 := by grind
      have heq : (h11 * (h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2)) / h11
          = h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2 := by grind
      grind
    grind

/-- Exact 3x3 diagonally-dominant PSD dissipativity for the coupled {hh, gg, psipsi} eikonal block:
    when |h_ij| <= eps_ij and h_ii >= sum_{j != i} |h_ij|, -4 <v, H_I v> <= 0 for all v. -/
theorem lumer_phillips_3x3_diag_dom (h11 h22 h33 h12 h13 h23 a12 a13 a23 v1 v2 v3 : Rat)
    (hb12 : -a12 ≤ h12 ∧ h12 ≤ a12)
    (hb13 : -a13 ≤ h13 ∧ h13 ≤ a13)
    (hb23 : -a23 ≤ h23 ∧ h23 ≤ a23)
    (hd1 : a12 + a13 ≤ h11)
    (hd2 : a12 + a23 ≤ h22)
    (hd3 : a13 + a23 ≤ h33) :
    -4 * (h11 * v1 * v1 + h22 * v2 * v2 + h33 * v3 * v3
          + 2 * h12 * v1 * v2 + 2 * h13 * v1 * v3 + 2 * h23 * v2 * v3) ≤ 0 := by
  have ha12 : 0 ≤ a12 := by grind
  have ha13 : 0 ≤ a13 := by grind
  have ha23 : 0 ≤ a23 := by grind
  -- Elementary bound: a * (x^2 + y^2) + 2 h x y >= 0 whenever -a <= h <= a!
  have pair_nn : ∀ a h x y : Rat, -a ≤ h → h ≤ a → 0 ≤ a * (x * x + y * y) + 2 * h * x * y := by
    intro a h x y hlo hhi
    have hsq_p : 0 ≤ (x + y) * (x + y) := rat_sq_nonneg (x + y)
    have hsq_m : 0 ≤ (x - y) * (x - y) := rat_sq_nonneg (x - y)
    have h1 : 0 ≤ (a + h) * ((x + y) * (x + y)) := Rat.mul_nonneg (by grind) hsq_p
    have h2 : 0 ≤ (a - h) * ((x - y) * (x - y)) := Rat.mul_nonneg (by grind) hsq_m
    grind
  have p12 := pair_nn a12 h12 v1 v2 hb12.1 hb12.2
  have p13 := pair_nn a13 h13 v1 v3 hb13.1 hb13.2
  have p23 := pair_nn a23 h23 v2 v3 hb23.1 hb23.2
  have r1 : 0 ≤ (h11 - a12 - a13) * (v1 * v1) := Rat.mul_nonneg (by grind) (rat_sq_nonneg v1)
  have r2 : 0 ≤ (h22 - a12 - a23) * (v2 * v2) := Rat.mul_nonneg (by grind) (rat_sq_nonneg v2)
  have r3 : 0 ≤ (h33 - a13 - a23) * (v3 * v3) := Rat.mul_nonneg (by grind) (rat_sq_nonneg v3)
  grind

/-! ## 2. CEMZ Shapiro Causality Monotonicity & Negative Control -/

/-- Exact 1PM Shapiro phase monotonicity: delta_0(E) = G_N * E^2 * L strictly increases with E > 0. -/
theorem shapiro_1pm_strict_monotonicity (G_N L E1 E2 : Rat)
    (hG : 0 < G_N) (hL : 0 < L) (hE1 : 0 < E1) (hE12 : E1 < E2) :
    G_N * (E1 * E1) * L < G_N * (E2 * E2) * L := by
  have hdiff : 0 < E2 - E1 := by grind
  have hsum : 0 < E2 + E1 := by grind
  have hsq : 0 < (E2 - E1) * (E2 + E1) := rat_mul_pos hdiff hsum
  have hgl : 0 < G_N * L := rat_mul_pos hG hL
  have htot : 0 < (G_N * L) * ((E2 - E1) * (E2 + E1)) := rat_mul_pos hgl hsq
  grind

/-- Exact 1PM Shapiro time delay d(delta_0)/dE = 2 G_N E L > 0 (zero superluminal time advance). -/
theorem shapiro_1pm_time_delay_pos (G_N L E : Rat)
    (hG : 0 < G_N) (hL : 0 < L) (hE : 0 < E) :
    0 < 2 * G_N * E * L := by
  have h1 := rat_mul_pos hG hE
  have h2 := rat_mul_pos h1 hL
  grind

/-- Exact 3PM ACV/DHRV massless time-delay contribution d(2 G_N^3 E^4 / b^2)/dE = 8 G_N^3 E^3 / b^2 > 0. -/
theorem shapiro_3pm_time_delay_pos (G_N E b : Rat)
    (hG : 0 < G_N) (hE : 0 < E) (hb : 0 < b) :
    0 < 8 * (G_N * G_N * G_N) * (E * E * E) / (b * b) := by
  have hG3 := rat_mul_pos (rat_mul_pos hG hG) hG
  have hE3 := rat_mul_pos (rat_mul_pos hE hE) hE
  have hnum := rat_mul_pos (by grind : (0 : Rat) < 8) (rat_mul_pos hG3 hE3)
  have hden := rat_mul_pos hb hb
  have hres := rat_div_pos hnum hden
  grind

/-- Exact 3PM-to-1PM ACV massless deflection angle ratio:
    Theta_1PM = 2 x, Theta_3PM = (4/3) x^3 => Theta_3PM / Theta_1PM = (2/3) x^2. -/
theorem acv_3pm_over_1pm_ratio (x : Rat) (hx : x ≠ 0) :
    ((4 / 3 : Rat) * (x * x * x)) / (2 * x) = (2 / 3 : Rat) * (x * x) := by
  grind

/-- Exact UV-softened Shapiro derivative positivity:
    d Re delta_ACV / ds = G_N (I - e_fac / (2 Y_0)) > 0 whenever I > 1/(2 Y_0) and 0 <= e_fac <= 1. -/
theorem uv_softened_shapiro_pos (G_N I Y0 e_fac : Rat)
    (hG : 0 < G_N) (hY : 0 < Y0) (he1 : e_fac ≤ 1)
    (hI : 1 / (2 * Y0) < I) :
    0 < G_N * (I - e_fac / (2 * Y0)) := by
  have h2Y : 0 < 2 * Y0 := by grind
  have hle : e_fac / (2 * Y0) ≤ 1 / (2 * Y0) := by
    have hd : 0 ≤ (1 - e_fac) / (2 * Y0) := rat_div_nonneg (by grind) h2Y
    have hne : 2 * Y0 ≠ 0 := by grind
    have heq : (1 - e_fac) / (2 * Y0) = 1 / (2 * Y0) - e_fac / (2 * Y0) := by grind
    grind
  have hpos : 0 < I - e_fac / (2 * Y0) := by grind
  exact rat_mul_pos hG hpos

/-- Exact CEMZ negative control theorem: a birefringent symmetric 2x2 time-delay matrix
    [[t0, d], [d, t0]] has eigenvalues t0 + d and t0 - d; whenever d > t0 > 0, the lower
    eigenvalue is strictly negative (superluminal time advance). -/
theorem cemz_birefringent_negative_control (t0 d : Rat) (hd : t0 < d) :
    (t0 - d < 0)
    ∧ ((t0 + d) + (t0 - d) = 2 * t0)
    ∧ ((t0 + d) * (t0 - d) = t0 * t0 - d * d) := by
  grind

/-! ## 3. Exact R_s vs ell_UV Crossover & Classical Collapse Breakdown Algebra -/

/-- Exact Schwarzschild radius and UV-length crossover equivalence:
    With G_N = 1 / (8 pi M_P^2), R_s(E) = 2 G_N E = E / (4 pi M_P^2), so
    R_s(E) = 1 / M_UV <=> E = 4 pi M_P^2 / M_UV. -/
theorem rs_eq_ell_uv_crossover_iff (pi_v M_P M_UV E : Rat)
    (hpi : pi_v ≠ 0) (hMP : M_P ≠ 0) (hMUV : M_UV ≠ 0) :
    let G_N := 1 / (8 * pi_v * M_P * M_P)
    let R_s := 2 * G_N * E
    let ell_UV := 1 / M_UV
    (R_s = ell_UV) ↔ (E = 4 * pi_v * M_P * M_P / M_UV) := by
  constructor
  · intro h
    grind
  · intro h
    grind

/-- Strict monotonicity of the UV-length crossover scale in M_UV:
    0 < M1 < M2 => E_cross(M2) < E_cross(M1). -/
theorem rs_eq_ell_uv_decreasing_in_MUV (pi_v M_P M1 M2 : Rat)
    (hpi : 0 < pi_v) (hMP : 0 < M_P) (hM1 : 0 < M1) (h12 : M1 < M2) :
    4 * pi_v * M_P * M_P / M2 < 4 * pi_v * M_P * M_P / M1 := by
  have hM2 : 0 < M2 := by grind
  have hnum : 0 < 4 * pi_v * M_P * M_P :=
    rat_mul_pos (rat_mul_pos (rat_mul_pos (by grind : (0 : Rat) < 4) hpi) hMP) hMP
  have hdiff : 0 < M2 - M1 := by grind
  have hden : 0 < M1 * M2 := rat_mul_pos hM1 hM2
  have hpos := rat_div_pos (rat_mul_pos hnum hdiff) hden
  have hne1 : M1 ≠ 0 := by grind
  have hne2 : M2 ≠ 0 := by grind
  have hid : 4 * pi_v * M_P * M_P / M1 - 4 * pi_v * M_P * M_P / M2
      = (4 * pi_v * M_P * M_P * (M2 - M1)) / (M1 * M2) := by grind
  grind

/-- Exact classical eikonal breakdown equivalence inside the Schwarzschild horizon:
    For b > 0 and R_s > 0, b < R_s <=> 1 < (R_s / b)^2. -/
theorem classical_breakdown_inside_horizon (b R_s : Rat) (hb : 0 < b) (hR : 0 < R_s) :
    (b < R_s) ↔ (1 < (R_s / b) * (R_s / b)) := by
  constructor
  · intro hlt
    have hgt1 : 1 < R_s / b := rat_one_lt_div hb hlt
    have hpos : 0 < R_s / b := rat_div_pos hR hb
    have hmul : 0 < (R_s / b - 1) * (R_s / b + 1) := rat_mul_pos (by grind) (by grind)
    grind
  · intro hsq
    by_cases hle : R_s ≤ b
    · have hle1 : R_s / b ≤ 1 := rat_div_le_one hb hle
      have hpos : 0 < R_s / b := rat_div_pos hR hb
      have hnonneg : 0 ≤ (1 - R_s / b) * (1 + R_s / b) :=
        Rat.mul_nonneg (by grind) (by grind)
      grind
    · grind

/-- Exact horizon-boundary (b = R_s) breakdown values:
    (R_s / R_s)^2 = 1, Theta_1PM = 2, Theta_3PM = 4/3, Theta_3PM / Theta_1PM = 2/3. -/
theorem horizon_boundary_breakdown_values (R_s : Rat) (hR : R_s ≠ 0) :
    (R_s / R_s) * (R_s / R_s) = 1
    ∧ 2 * (R_s / R_s) = 2
    ∧ (4 / 3 : Rat) * (R_s / R_s) * (R_s / R_s) * (R_s / R_s) = 4 / 3
    ∧ ((4 / 3 : Rat) / 2) = 2 / 3 := by
  grind

/-! ## 4. Exact A(s) = 16 pi G_N^2 s -> k(A) = floor(A/4) Bridge to W45-PRINCIPAL3D -/

/-- Exact Schwarzschild horizon area identity:
    A_phys = 4 pi R_s^2 = 16 pi G_N^2 s, so A_Pl = A_phys / G_N = 16 pi G_N s = 2 s / M_P^2
    when G_N = 1 / (8 pi M_P^2), and S_BH = A_Pl / 4 = s / (2 M_P^2). -/
theorem horizon_area_planck_identity (pi_v M_P s : Rat)
    (hpi : pi_v ≠ 0) (hMP : M_P ≠ 0) :
    let G_N := 1 / (8 * pi_v * M_P * M_P)
    let A_phys := 16 * pi_v * G_N * G_N * s
    let A_Pl := A_phys / G_N
    A_Pl = 2 * s / (M_P * M_P) ∧ A_Pl / 4 = s / (2 * M_P * M_P) := by
  grind

/-- Exact horizon area at the UV-length crossover E = 4 pi M_P^2 / M_UV:
    A_Pl = 2 E^2 / M_P^2 = 32 pi^2 (M_P / M_UV)^2. -/
theorem horizon_area_at_uv_crossover (pi_v M_P M_UV : Rat)
    (hMP : M_P ≠ 0) (hMUV : M_UV ≠ 0) :
    let E := 4 * pi_v * M_P * M_P / M_UV
    2 * (E * E) / (M_P * M_P) = 32 * (pi_v * pi_v) * ((M_P / M_UV) * (M_P / M_UV)) := by
  grind

/-- Exact W45-PRINCIPAL3D horizon-ladder mapping values:
    E = 8 M_P -> A_Pl = 128, k = 32, p = 34 (exact first rung of W45-PRINCIPAL3D);
    E = 10 M_P -> A_Pl = 200, k = 50, p = 52;
    A_Pl = 65536 -> k = 16384, p = 16386 (exact top rung of W45-PRINCIPAL3D). -/
theorem principal3d_rung_entries :
    (2 * (8 * 8) = 128 ∧ 128 / 4 = 32 ∧ 128 / 4 + 2 = 34)
    ∧ (2 * (10 * 10) = 200 ∧ 200 / 4 = 50 ∧ 200 / 4 + 2 = 52)
    ∧ (65536 / 4 = 16384 ∧ 65536 / 4 + 2 = 16386) := by
  decide

/-- Exact scaling orders at b = eta * R_s(s) in terms of A_Pl = 16 pi G_N s:
    * Quantum 1-loop phase magnitude G_N^2 s / b^2 = 1 / (4 eta^2) = O(A^0),
    * Relative 1-loop quantum correction G_N / b^2 = 4 pi / (eta^2 A_Pl) = O(A^-1),
    * Two-loop quantum correction (G_N / b^2)^2 = 16 pi^2 / (eta^4 A_Pl^2) = O(A^-2). -/
theorem pm_quantum_scaling_orders_at_Rs (pi_v G_N s eta : Rat)
    (hpi : pi_v ≠ 0) (hG : G_N ≠ 0) (hs : s ≠ 0) (heta : eta ≠ 0) :
    let R_s_sq := 4 * G_N * G_N * s
    let b_sq := eta * eta * R_s_sq
    let A_Pl := 16 * pi_v * G_N * s
    (G_N * G_N * s) / b_sq = 1 / (4 * eta * eta)
    ∧ G_N / b_sq = (4 * pi_v) / (eta * eta * A_Pl)
    ∧ (G_N / b_sq) * (G_N / b_sq) = (16 * pi_v * pi_v) / (eta * eta * eta * eta * A_Pl * A_Pl) := by
  grind

/-- Exact O(A^-2) commutator defect subdominance theorem:
    For any c1, c2 > 0 and A > c2 / c1, c2 / A^2 < c1 / A strictly. -/
theorem comm_defect_subdominant_to_o1_over_A (c1 c2 A : Rat)
    (hc1 : 0 < c1) (hc2 : 0 < c2) (hA : c2 / c1 < A) :
    c2 / (A * A) < c1 / A := by
  have hc2_over_c1_pos : 0 < c2 / c1 := rat_div_pos hc2 hc1
  have hA_pos : 0 < A := by grind
  have hA_ne : A ≠ 0 := by grind
  have hc1_ne : c1 ≠ 0 := by grind
  have hdiff_pos : 0 < A - c2 / c1 := by grind
  have hnum_pos : 0 < c1 * (A - c2 / c1) := rat_mul_pos hc1 hdiff_pos
  have hA2_pos : 0 < A * A := rat_mul_pos hA_pos hA_pos
  have hq_pos : 0 < (c1 * (A - c2 / c1)) / (A * A) := rat_div_pos hnum_pos hA2_pos
  have hid : (c1 * (A - c2 / c1)) / (A * A) = c1 / A - c2 / (A * A) := by grind
  grind

/-- Exact W45-PRINCIPAL3D Planck-cell species prefactor and SM48 species-cell headroom:
    With N_f = 48 Weyl modes + 2 chiral corner sectors, 4 * (N_f + 2) = 200.
    For ln 2 < 694/1000, pi > 314/100, and SM48 species ceiling Lambda_sp / M_P < 165/1000,
    the SM48 species cell area a_sp = 8 pi (M_P / Lambda_sp)^2 strictly exceeds 6 * (200 ln 2),
    certifying > 6x headroom below Bekenstein-Hawking entropy saturation. -/
theorem sm48_species_cell_headroom_exact (ln2 pi_v lam_ratio : Rat)
    (hln2_hi : ln2 < 694 / 1000)
    (hpi_lo : 314 / 100 < pi_v)
    (hlam_pos : 0 < lam_ratio) (hlam_hi : lam_ratio < 165 / 1000) :
    4 * (48 + 2) = 200
    ∧ 6 * (200 * ln2) < (8 * pi_v) / (lam_ratio * lam_ratio) := by
  refine ⟨by decide, ?_⟩
  have hleft : 6 * (200 * ln2) < 8328 / 10 := by grind
  have hnum_lo : 8 * (314 / 100 : Rat) < 8 * pi_v := by grind
  have hlam_sq_pos : 0 < lam_ratio * lam_ratio := rat_mul_pos hlam_pos hlam_pos
  have hlam_sq_hi : lam_ratio * lam_ratio < (165 / 1000 : Rat) * (165 / 1000) := by
    have hd : 0 < (165 / 1000 : Rat) - lam_ratio := by grind
    have hs : 0 < (165 / 1000 : Rat) + lam_ratio := by grind
    have hp := rat_mul_pos hd hs
    grind
  have hmul : (8328 / 10 : Rat) * (lam_ratio * lam_ratio) < 8 * pi_v := by
    have hb1 : (8328 / 10 : Rat) * ((165 / 1000 : Rat) * (165 / 1000)) < 8 * (314 / 100 : Rat) := by grind
    have hb2 : (8328 / 10 : Rat) * (lam_ratio * lam_ratio)
        < (8328 / 10 : Rat) * ((165 / 1000 : Rat) * (165 / 1000)) :=
      Rat.mul_lt_mul_of_pos_left hlam_sq_hi (by grind)
    grind
  have hdiff : 0 < 8 * pi_v - (8328 / 10 : Rat) * (lam_ratio * lam_ratio) := by grind
  have hq : 0 < (8 * pi_v - (8328 / 10 : Rat) * (lam_ratio * lam_ratio)) / (lam_ratio * lam_ratio) :=
    rat_div_pos hdiff hlam_sq_pos
  have hne : lam_ratio * lam_ratio ≠ 0 := by grind
  have hid : (8 * pi_v - (8328 / 10 : Rat) * (lam_ratio * lam_ratio)) / (lam_ratio * lam_ratio)
      = (8 * pi_v) / (lam_ratio * lam_ratio) - 8328 / 10 := by grind
  grind

/-- Exact finite-area boundary exponent identity for N_cell(A) ~ (sqrt(A) + 1)^2:
    With u = sqrt(A) > 0, alpha(u) = (1 + 1/u)/(1 + 2/u) = 1 - 1/(u + 2) < 1,
    strictly increasing toward 1 as u grows. -/
theorem principal3d_boundary_alpha_monotone (u1 u2 : Rat)
    (hu1 : 0 < u1) (h12 : u1 < u2) :
    let a1 := (1 + 1 / u1) / (1 + 2 / u1)
    let a2 := (1 + 1 / u2) / (1 + 2 / u2)
    a1 = 1 - 1 / (u1 + 2) ∧ a1 < a2 ∧ a2 < 1 := by
  have hu2 : 0 < u2 := by grind
  have hu1_ne : u1 ≠ 0 := by grind
  have hu2_ne : u2 ≠ 0 := by grind
  have hu1p2 : 0 < u1 + 2 := by grind
  have hu2p2 : 0 < u2 + 2 := by grind
  have h1ne : u1 + 2 ≠ 0 := by grind
  have h2ne : u2 + 2 ≠ 0 := by grind
  have hd1_pos : 0 < 1 + 2 / u1 := by
    have h := rat_div_pos (by grind : (0 : Rat) < 2) hu1
    grind
  have hd2_pos : 0 < 1 + 2 / u2 := by
    have h := rat_div_pos (by grind : (0 : Rat) < 2) hu2
    grind
  have hd1_ne : 1 + 2 / u1 ≠ 0 := by grind
  have hd2_ne : 1 + 2 / u2 ≠ 0 := by grind
  have hprod_pos : 0 < (u1 + 2) * (u2 + 2) := rat_mul_pos hu1p2 hu2p2
  have hprod_ne : (u1 + 2) * (u2 + 2) ≠ 0 := by grind
  have h1 : (1 + 1 / u1) / (1 + 2 / u1) = 1 - 1 / (u1 + 2) := by
    have hc : (1 + 1 / u1) * (u1 + 2) = (1 + 2 / u1) * (u1 + 1) := by grind
    have hstep : (1 + 1 / u1) / (1 + 2 / u1) = (u1 + 1) / (u1 + 2) := by grind
    grind
  have h2 : (1 + 1 / u2) / (1 + 2 / u2) = 1 - 1 / (u2 + 2) := by
    have hc : (1 + 1 / u2) * (u2 + 2) = (1 + 2 / u2) * (u2 + 1) := by grind
    have hstep : (1 + 1 / u2) / (1 + 2 / u2) = (u2 + 1) / (u2 + 2) := by grind
    grind
  have hinv2 : 0 < 1 / (u2 + 2) := rat_div_pos (by grind) hu2p2
  have hdiff : 0 < (u2 - u1) / ((u1 + 2) * (u2 + 2)) :=
    rat_div_pos (by grind) hprod_pos
  have hid : 1 / (u1 + 2) - 1 / (u2 + 2) = (u2 - u1) / ((u1 + 2) * (u2 + 2)) := by
    have hm : (1 / (u1 + 2) - 1 / (u2 + 2)) * ((u1 + 2) * (u2 + 2)) = u2 - u1 := by grind
    grind
  refine ⟨h1, ?_, ?_⟩
  · rw [h1, h2]; grind
  · rw [h2]; grind

end W46EikonalBridge
