/-
W26-3D certificate (Lean 4.36.0, pure Init, no imports).

Single-exponent dilaton lemma. With W = d exp(-alpha S) G(moduli), K_S = -ln(S + Sbar),
x = 2 alpha Re S and c = A_T - 3 >= -3 (A_T = moduli F-term ratio), the dilaton potential is
V = alpha exp(-x) B P(c,x) / x with P = (1+x)^2 + c, and dV/dx = alpha B exp(-x) N(c,x) / x^2.
At a root of N the second derivative is alpha B exp(-x) N'(c,x) / x^2, with N' = Nd below.
Statements about pi or exp take rational bounds as hypotheses.
-/

namespace W26D

/-- numerator of dV/dx, up to the positive factor alpha B exp(-x) / x^2 -/
def N (c x : Rat) : Rat := -(x * x * x + x * x + (1 + c) * x + (1 + c))

/-- d N / d x -/
def Nd (c x : Rat) : Rat := -(3 * (x * x) + 2 * x + (1 + c))

/-- bracket of the potential, V proportional to exp(-x) P / x -/
def P (c x : Rat) : Rat := (1 + x) * (1 + x) + c

/-- N is the numerator of (exp(-x) P / x)' : x (P' - P) - P with P' = 2 (1 + x). -/
theorem thm_dV_numerator (c x : Rat) :
    x * (2 * (1 + x) - P c x) - P c x = N c x := by
  unfold N P; grind

/-- N factorises. -/
theorem thm_N_factor (c x : Rat) : N c x = -((x + 1) * (x * x + 1 + c)) := by
  unfold N; grind

/-- Runaway: for c >= -1 the potential is strictly decreasing in Re S. -/
theorem thm_runaway (c x : Rat) (hx : 0 < x) (hc : -1 ≤ c) : N c x < 0 := by
  rw [thm_N_factor]
  have h1 : 0 < x + 1 := by grind
  have hxx : 0 < x * x := Rat.mul_pos hx hx
  have h2 : 0 < x * x + 1 + c := by grind
  have h3 : 0 < (x + 1) * (x * x + 1 + c) := Rat.mul_pos h1 h2
  grind

/-- The only positive stationary point satisfies x^2 = -(1 + c). -/
theorem thm_stationary_root (c x : Rat) (hx : 0 < x) (h0 : N c x = 0) :
    x * x = -(1 + c) := by
  rw [thm_N_factor] at h0
  have h1 : (x + 1) * (x * x + 1 + c) = 0 := by grind
  rcases Rat.mul_eq_zero.mp h1 with h | h
  · grind
  · grind

/-- The stationary point is a strict maximum along Re S. -/
theorem thm_max_second (c x : Rat) (hx : 0 < x) (hr : x * x = -(1 + c)) : Nd c x < 0 := by
  unfold Nd
  have hxx : 0 < x * x := Rat.mul_pos hx hx
  grind

/-- At the stationary point the potential is positive (a dS maximum): P = 2 x > 0. -/
theorem thm_ds_value (c x : Rat) (hx : 0 < x) (hr : x * x = -(1 + c)) :
    P c x = 2 * x ∧ 0 < P c x := by
  unfold P
  constructor <;> grind

/-- Strong-coupling confinement: if V_F is non-decreasing at x (so a non-increasing
    additive term can balance it), then x^2 <= 2. -/
theorem thm_strong_coupling (c x : Rat) (hx : 0 < x) (hc : -3 ≤ c) (hN : 0 ≤ N c x) :
    x * x ≤ 2 := by
  rw [thm_N_factor] at hN
  have h1 : 0 < x + 1 := by grind
  apply Classical.byContradiction
  intro hn
  have h2 : 0 < x * x + 1 + c := by grind
  have h3 : 0 < (x + 1) * (x * x + 1 + c) := Rat.mul_pos h1 h2
  grind

/-- With x = 8 pi^2 Re S (alpha = 4 pi^2) and pi^2 >= 9, x^2 <= 2 forces Re S < 1/50,
    hence g_s = 1/sqrt(Re S) > sqrt(50) > 7. -/
theorem thm_gs_bound (p2 s x : Rat) (hp : 9 ≤ p2) (hs : 0 ≤ s) (hxdef : x = 8 * p2 * s)
    (hxx : x * x ≤ 2) : s < 1 / 50 := by
  have hss : 0 ≤ s * s := Rat.mul_nonneg hs hs
  have hp2 : 81 ≤ p2 * p2 := by
    have h9 : (0 : Rat) ≤ p2 - 9 := by grind
    have := Rat.mul_nonneg h9 h9
    grind
  have hm : 81 * (s * s) ≤ p2 * p2 * (s * s) := by
    have hd : 0 ≤ (p2 * p2 - 81) * (s * s) := Rat.mul_nonneg (by grind) hss
    grind
  have hx2 : x * x = 64 * (p2 * p2 * (s * s)) := by rw [hxdef]; grind
  have hsq : s * s ≤ 2 / 5184 := by grind
  apply Classical.byContradiction
  intro hn
  have hge : 1 / 50 ≤ s := by grind
  have h0 : (0 : Rat) ≤ s - 1 / 50 := by grind
  have hq := Rat.mul_nonneg h0 h0
  grind

/-- Hidden condensing factors of DFP Class 0 / 1b: SO(4)^4 = SU(2)^8 at level 1, as
    (Kac-Moody level k, dual Coxeter number h). Exponent alpha = 8 pi^2 k / h. -/
def hiddenClass0 : List (Nat × Nat) := List.replicate 8 (1, 2)

/-- DFP Class 2a: SO(2)^4 x SO(4)^2; only the four SU(2)_1 factors condense. -/
def hiddenClass2a : List (Nat × Nat) := List.replicate 4 (1, 2)

/-- Every condensing factor has k/h = 1/2, i.e. alpha = 4 pi^2. -/
theorem thm_exponents_half :
    (hiddenClass0.all fun p => p.1 * 2 == p.2) = true ∧
    (hiddenClass2a.all fun p => p.1 * 2 == p.2) = true := by
  decide

/-- No two condensing factors have different exponents, so no racetrack exists in-model. -/
theorem thm_no_racetrack :
    (hiddenClass0.all fun p => hiddenClass0.all fun q => p.1 * q.2 == q.1 * p.2) = true := by
  decide

/-- Field-basis counts: real moduli (4,4,4), (2,2,4), (0,0,4) give 6, 4, 2 complex moduli and
    14, 10, 6 real DOF with the dilaton; the 26-DOF premise does not match Class 0. -/
theorem thm_dof_counts :
    4 + 4 + 4 = 2 * 6 ∧ 2 * (6 + 1) = 14 ∧ (14 : Nat) ≠ 26 ∧
    2 + 2 + 4 = 2 * 4 ∧ 2 * (4 + 1) = 10 ∧
    0 + 0 + 4 = 2 * 2 ∧ 2 * (2 + 1) = 6 := by
  decide

/-- N = 0 dilaton tadpole: V = Lambda / s^2 takes equal values at two distinct positive s
    only if Lambda = 0 (no plateau, hence no stationary point, for Lambda != 0). -/
theorem thm_tadpole (L s1 s2 : Rat) (h1 : 0 < s1) (h2 : 0 < s2) (hne : s1 ≠ s2)
    (heq : L * (s2 * s2) = L * (s1 * s1)) : L = 0 := by
  have hprod : L * ((s2 - s1) * (s2 + s1)) = 0 := by grind
  rcases Rat.mul_eq_zero.mp hprod with h | h
  · exact h
  · rcases Rat.mul_eq_zero.mp h with h' | h'
    · exact absurd (by grind) hne
    · grind

/-- BF bound from positivity: an AdS point with all m^2 > 0 satisfies m^2 > (3/4) V0. -/
theorem thm_bf (lam V0 : Rat) (hl : 0 < lam) (hv : V0 < 0) : 3 / 4 * V0 < lam := by
  grind

/-- Class A (F_S = 0) points: V = m32sq (A_T - 3) < 0 whenever A_T < 3 (AdS). -/
theorem thm_classA_ads (m AT : Rat) (hm : 0 < m) (_ha : 0 ≤ AT) (hb : AT ≤ 3 / 10) :
    m * (AT - 3) < 0 := by
  have h : 0 < m * (3 - AT) := Rat.mul_pos hm (by grind)
  grind

/-- Flux constant: with exp(-4 pi^2) <= 8/10^18 and alpha <= 40, the Class A value
    |h| = exp(-alpha Re S)(1 + 2 alpha Re S) at Re S = 1 is below 10^-15. -/
theorem thm_flux_threshold (E a : Rat) (hE0 : 0 ≤ E) (hE : E ≤ 8 / 10 ^ 18) (_ha0 : 0 ≤ a)
    (ha : a ≤ 40) : E * (1 + 2 * a) < 1 / 10 ^ 15 := by
  have h1 : E * (1 + 2 * a) ≤ E * 81 := Rat.mul_le_mul_of_nonneg_left (by grind) hE0
  grind

end W26D
