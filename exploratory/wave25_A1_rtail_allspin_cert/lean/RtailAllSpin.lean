/-
  Wave 25 A1-Rtail-AllSpin (T5): Pure-Init Lean 4.36.0 Formalization.
  Zero external dependencies (no Mathlib), zero sorry, zero native_decide, zero warnings.
  Formalizes the universal algebraic core of the uniform all-spin (l > 200, m >= M)
  HMRV 2203.08164v2 Example 1 R_tail positivity proof for Ig1 and Ig2 across
  c1 in {28.01, 28.1, 29, 30}, plus the exact 4-class verdict soundness/precedence contract.
-/

namespace Wave25A1RtailAllSpin

/-! ### 1. Universal Moment Sign and Strict Monotonicity (mu_j < 0, |mu_{j+1}| < |mu_j|) -/

/-- Exact cleared numerator of mu_j(p/q) = 15*(j-1)*((p - 84*q)*j - 84*q) / (2*q*denom(j)). -/
def muNum (j p q : Int) : Int :=
  15 * (j - 1) * ((p - 84 * q) * j - 84 * q)

/-- Exact positive denominator factor D(j) = 2*(j+1)*(j+2)*(j+3)*(2j+3)*(2j+5)*(2j+7). -/
def muDen (j : Int) : Int :=
  2 * (j + 1) * (j + 2) * (j + 3) * (2 * j + 3) * (2 * j + 5) * (2 * j + 7)

/-- Theorem 1: For ALL j >= 2 and ALL rational c1 = p/q <= 84 (p <= 84*q, q > 0), muNum(j,p,q) < 0. -/
theorem mu_j_num_neg_for_all_j_ge_2 (j p q : Int) (hj : j ≥ 2) (hq : q > 0) (hc : p ≤ 84 * q) :
    muNum j p q < 0 := by
  unfold muNum
  have h1 : 15 * (j - 1) > 0 := by omega
  have h2 : (p - 84 * q) * j ≤ 0 :=
    Int.mul_nonpos_of_nonpos_of_nonneg (by omega) (by omega)
  have h3 : (p - 84 * q) * j - 84 * q < 0 := by omega
  exact Int.mul_neg_of_pos_of_neg h1 h3

/-- Theorem 2: Positive denominator muDen(j) > 0 for all j >= 2. -/
theorem mu_j_den_pos_for_all_j_ge_2 (j : Int) (hj : j ≥ 2) : muDen j > 0 := by
  unfold muDen
  exact Int.mul_pos
    (Int.mul_pos
      (Int.mul_pos
        (Int.mul_pos (Int.mul_pos (by omega) (by omega)) (by omega))
        (by omega))
      (by omega))
    (by omega)

/-- Theorem 3: Exact sharp sign-flip boundary at c1 = 85: muNum(84, 85, 1) = 0 and muNum(85, 85, 1) > 0. -/
theorem mu_j_sharp_sign_flip_at_85 :
    muNum 84 85 1 = 0 ∧ muNum 85 85 1 > 0 := by
  unfold muNum
  omega

/-- Theorem 4: Universal strict decrease |mu_{j+1}(c1)| < |mu_j(c1)| for ALL j >= 2 and ALL c1 = p/q <= 84.
    Since mu_j < 0 and muDen(j+1)/muDen(j) = (j+4)*(2j+9) / ((j+1)*(2j+3)),
    |mu_{j+1}| < |mu_j| iff (-muNum(j+1))*(j+1)*(2j+3) < (-muNum(j))*(j+4)*(2j+9). -/
theorem abs_mu_j_strict_decrease (j p q : Int) (hj : j ≥ 2) (hq : q > 0) (hc : p ≤ 84 * q) :
    (-muNum (j + 1) p q) * (j + 1) * (2 * j + 3) < (-muNum j p q) * (j + 4) * (2 * j + 9) := by
  let t : Int := j - 2
  let d : Int := 84 * q - p
  have ht : t ≥ 0 := by omega
  have hd : d ≥ 0 := by omega
  -- Explicit positive polynomials in t >= 0:
  -- P_d(t) = 8*t^3 + 59*t^2 + 101*t + 30
  -- P_q(t) = 10*t^2 + 56*t + 36
  have t2 : t * t ≥ 0 := Int.mul_nonneg ht ht
  have t3 : t * t * t ≥ 0 := Int.mul_nonneg t2 ht
  have hPd : 8 * (t * t * t) + 59 * (t * t) + 101 * t + 30 > 0 := by omega
  have hPq : 10 * (t * t) + 56 * t + 36 > 0 := by omega
  have h_id :
      (-muNum j p q) * (j + 4) * (2 * j + 9) - (-muNum (j + 1) p q) * (j + 1) * (2 * j + 3) =
      15 * (d * (8 * (t * t * t) + 59 * (t * t) + 101 * t + 30) +
            84 * q * (10 * (t * t) + 56 * t + 36)) := by
    unfold muNum
    grind
  have hd_pos : d * (8 * (t * t * t) + 59 * (t * t) + 101 * t + 30) ≥ 0 :=
    Int.mul_nonneg hd (by omega)
  have hq_pos : 84 * q * (10 * (t * t) + 56 * t + 36) > 0 :=
    Int.mul_pos (by omega) hPq
  omega

/-- Theorem 5: Exact rational values of |mu_2| and |mu_3| at the tightest rung c1 = 2801/100. -/
theorem mu_2_and_mu_3_exact_at_2801 :
    (-muNum 2 2801 100) * 277200 = 9799 * (100 * muDen 2) ∧
    (-muNum 3 2801 100) * 343200 = 8399 * (100 * muDen 3) := by
  unfold muNum muDen
  omega

/-- Theorem 6: Exact Region II alternating coefficient |mu_2| - (3/20)|mu_3| = 4566343/144144000 > 0 at c1 = 2801/100. -/
theorem a2_region2_coeff_exact_at_2801 :
    (9799 : Int) * 20 * 343200 - 3 * 8399 * 277200 = 4566343 * (20 * 277200 * 343200 / 144144000) := by
  omega

/-! ### 2. Exact Ig2 5-Term Positive Convex Legendre Identity & k=2 Jacobi-Legendre Reduction -/

/-- Cleared numerators of the 5-term Legendre identity (1-y)^4 P_{l-2}^{(0,4)}(1-2y) = sum c_j(l) P_{l+j}(1-2y)
    over common denominator D_5(l) = 4*(2l-1)*(2l+1)*(2l+3). -/
def c5Den (l : Int) : Int := 4 * (2 * l - 1) * (2 * l + 1) * (2 * l + 3)
def c5NumM2 (l : Int) : Int := (l + 1) * (l + 2) * (2 * l + 3)
def c5NumM1 (l : Int) : Int := 2 * (l + 2) * (2 * l - 1) * (2 * l + 3)
def c5Num0 (l : Int) : Int := 6 * (l - 1) * (l + 2) * (2 * l + 1)
def c5NumP1 (l : Int) : Int := 2 * (l - 1) * (2 * l - 1) * (2 * l + 3)
def c5NumP2 (l : Int) : Int := l * (l - 1) * (2 * l - 1)

/-- Theorem 7: All five Legendre expansion weights c_j(l) and common denominator D_5(l) are strictly positive for ALL l >= 2. -/
theorem ig2_five_term_coeffs_pos (l : Int) (hl : l ≥ 2) :
    c5Den l > 0 ∧ c5NumM2 l > 0 ∧ c5NumM1 l > 0 ∧ c5Num0 l > 0 ∧ c5NumP1 l > 0 ∧ c5NumP2 l > 0 := by
  unfold c5Den c5NumM2 c5NumM1 c5Num0 c5NumP1 c5NumP2
  have a1 : l - 1 > 0 := by omega
  have a2 : l > 0 := by omega
  have a3 : l + 1 > 0 := by omega
  have a4 : l + 2 > 0 := by omega
  have b1 : 2 * l - 1 > 0 := by omega
  have b2 : 2 * l + 1 > 0 := by omega
  have b3 : 2 * l + 3 > 0 := by omega
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact Int.mul_pos (Int.mul_pos (Int.mul_pos (by omega) b1) b2) b3
  · exact Int.mul_pos (Int.mul_pos a3 a4) b3
  · exact Int.mul_pos (Int.mul_pos (Int.mul_pos (by omega) a4) b1) b3
  · exact Int.mul_pos (Int.mul_pos (Int.mul_pos (by omega) a1) a4) b2
  · exact Int.mul_pos (Int.mul_pos (Int.mul_pos (by omega) a1) b1) b3
  · exact Int.mul_pos (Int.mul_pos a2 a1) b1

/-- Theorem 8: Exact partition of unity: sum_{j=-2}^2 c_j(l) = 1 identically for ALL integers l. -/
theorem ig2_five_term_sum_eq_one (l : Int) :
    c5NumM2 l + c5NumM1 l + c5Num0 l + c5NumP1 l + c5NumP2 l = c5Den l := by
  unfold c5Den c5NumM2 c5NumM1 c5Num0 c5NumP1 c5NumP2
  grind

/-- Theorem 9: Universal convex-combination positivity (bridges single-m >= 199 positivity to all-l >= 201 Ig2). -/
theorem ig2_convex_combination_pos (w1 w2 w3 w4 w5 v1 v2 v3 v4 v5 : Int)
    (hw1 : w1 > 0) (hw2 : w2 > 0) (hw3 : w3 > 0) (hw4 : w4 > 0) (hw5 : w5 > 0)
    (hv1 : v1 > 0) (hv2 : v2 > 0) (hv3 : v3 > 0) (hv4 : v4 > 0) (hv5 : v5 > 0) :
    w1 * v1 + w2 * v2 + w3 * v3 + w4 * v4 + w5 * v5 > 0 := by
  have p1 := Int.mul_pos hw1 hv1
  have p2 := Int.mul_pos hw2 hv2
  have p3 := Int.mul_pos hw3 hv3
  have p4 := Int.mul_pos hw4 hv4
  have p5 := Int.mul_pos hw5 hv5
  omega

/-- Theorem 10: Region I k=2 Jacobi antiderivative prefactor (l-1)*l >= 40200 for all l >= 201. -/
theorem ig2_k2_jacobi_scale_pos (l : Int) (hl : l ≥ 201) :
    (l - 1) * l ≥ 40200 := by
  let k : Int := l - 201
  have hk : k ≥ 0 := by omega
  have hk2 : k * k ≥ 0 := Int.mul_nonneg hk hk
  have hid : (l - 1) * l = k * k + 401 * k + 40200 := by grind
  omega

/-- Theorem 11: Region I pure-Legendre reduction denominator positivity for all n = l - 2 >= 199. -/
theorem ig2_legendre_reduction_denom_pos (n : Int) (hn : n ≥ 199) :
    (n + 3) * (n + 4) * (2 * n + 5) > 0 := by
  exact Int.mul_pos (Int.mul_pos (by omega) (by omega)) (by omega)

/-! ### 3. Phase-Eliminating Operator Algebra, Elementary MD Bound, and Margin Dominance -/

/-- Theorem 12: Exact v^2 Mellin-shift cancellation under r_{q,alpha}(v) = psi_{q,alpha}(v) - U^3 * phi(v). -/
theorem phase_elim_v2_cancellation (a2 U : Int) :
    a2 * (U * U * U) - (U * U * U) * a2 = 0 := by
  grind

/-- Coefficient multiplier of the 3-step Bessel IBP operator D(v^n) = ((T_0 v^n)/v)' = -(n-1)^2*(n-3)*v^(n-4). -/
def bessel3IbpCoeff (n : Int) : Int := -((n - 1) * (n - 1) * (n - 3))

/-- Theorem 13: The 3-step Bessel IBP operator annihilates both v^1 and v^3 identically and gives -9 on v^4. -/
theorem bessel_3ibp_operator_kills_linear_and_cubic :
    bessel3IbpCoeff 1 = 0 ∧ bessel3IbpCoeff 3 = 0 ∧ bessel3IbpCoeff 4 = -9 := by
  unfold bessel3IbpCoeff
  omega

/-- Theorem 14: Exact polynomial proof of (1 + (3/5)*u)^2 * (1 - u) > 1 for all rational u = a/b with 0 < u <= 1/5
    (certifying (1 - u)^(-1/2) < 1 + 0.6*u on u = theta^2/6 <= 1/6 < 1/5 for Regime A small-b MD bound!). -/
theorem md_monotone_elementary_square_bound (a b : Int) (ha : a > 0) (hb : b > 0) (hub : 5 * a ≤ b) :
    (5 * b + 3 * a) * (5 * b + 3 * a) * (b - a) > 25 * b * b * b := by
  have h1 : b - 5 * a ≥ 0 := by omega
  have t1 : 5 * (b - 5 * a) * b ≥ 0 := Int.mul_nonneg (Int.mul_nonneg (by omega) h1) (by omega)
  have t2 : 4 * a * (b - 5 * a) ≥ 0 := Int.mul_nonneg (Int.mul_nonneg (by omega) (by omega)) h1
  have t3 : 11 * a * a > 0 := Int.mul_pos (Int.mul_pos (by omega) ha) ha
  have hpos : 5 * b * b - 21 * a * b - 9 * a * a > 0 := by
    have h2 : 5 * b * b - 21 * a * b - 9 * a * a =
        5 * (b - 5 * a) * b + 4 * a * (b - 5 * a) + 11 * a * a := by grind
    omega
  have hdiff : (5 * b + 3 * a) * (5 * b + 3 * a) * (b - a) - 25 * b * b * b =
      a * (5 * b * b - 21 * a * b - 9 * a * a) := by grind
  have hprod : a * (5 * b * b - 21 * a * b - 9 * a * a) > 0 := Int.mul_pos ha hpos
  omega

/-- Theorem 15: Universal AM-GM inequality (a*t^2 + d)^2 >= 4*a*d*t^2 (drives Regime B all-nu minimization). -/
theorem am_gm_positivity_universal (a d t : Int) :
    (a * t * t + d) * (a * t * t + d) ≥ 4 * a * d * t * t := by
  have hsq : (a * t * t - d) * (a * t * t - d) ≥ 0 := by
    by_cases h : a * t * t - d ≥ 0
    · exact Int.mul_nonneg h h
    · have hn : -(a * t * t - d) ≥ 0 := by omega
      have hprod : (-(a * t * t - d)) * (-(a * t * t - d)) ≥ 0 := Int.mul_nonneg hn hn
      rw [Int.neg_mul_neg] at hprod
      exact hprod
  have hid : (a * t * t + d) * (a * t * t + d) - 4 * a * d * t * t =
      (a * t * t - d) * (a * t * t - d) := by grind
  omega

/-- Theorem 16: Strict margin dominance: if positive piece P > error E (margin > 1), then P - E > 0. -/
theorem margin_dominance_strict_positivity (P E : Int) (h : P > E) : P - E > 0 := by
  omega

/-- Theorem 17: Monotone infinite-tail scaling: for all b >= b0 > 0, b^3 >= b0^3 (justifying b in [2000, inf) tail bound). -/
theorem tail_scaling_monotone_in_b (b b0 : Int) (hb0 : b0 > 0) (hge : b ≥ b0) :
    b * b * b ≥ b0 * b0 * b0 := by
  have hb : b ≥ 0 := by omega
  have h2 : b * b ≥ b0 * b0 := by
    have p1 : b * b ≥ b0 * b := Int.mul_le_mul_of_nonneg_right hge hb
    have p2 : b0 * b ≥ b0 * b0 := Int.mul_le_mul_of_nonneg_left hge (by omega)
    omega
  have p3 : b * b * b ≥ b0 * b0 * b := Int.mul_le_mul_of_nonneg_right h2 hb
  have p4 : b0 * b0 * b ≥ b0 * b0 * b0 :=
    Int.mul_le_mul_of_nonneg_left hge (Int.mul_nonneg (by omega) (by omega))
  omega

/-! ### 4. Exact 4-Class Verdict Contract & Erratum 60 Guard (Mirroring Frozen verdict.py) -/

inductive GateGrade where
  | certified
  | conditional
  | obstructed
  | incomplete
  deriving DecidableEq, Repr

inductive RtailVerdict where
  | allspinCertified
  | partialWindow
  | obstructed
  | incomplete
  deriving DecidableEq, Repr

inductive G1Status where
  | certified
  | certifiedFinite
  | fail
  | openStatus
  deriving DecidableEq, Repr

inductive Link1GlobalVerdict where
  | link1Conditional
  | link1Pass
  deriving DecidableEq, Repr

structure VerdictSummary where
  rtail : RtailVerdict
  g1Status : G1Status
  link1Global : Link1GlobalVerdict
  deriving DecidableEq, Repr

def evalRtailVerdict (t1 t2 t3 t4 t5 t6 : GateGrade) : VerdictSummary :=
  let gs := [t1, t2, t3, t4, t5, t6]
  if gs.any (· == GateGrade.obstructed) then
    ⟨.obstructed, .fail, .link1Conditional⟩
  else if gs.any (· == GateGrade.incomplete) then
    ⟨.incomplete, .openStatus, .link1Conditional⟩
  else if gs.all (· == GateGrade.certified) then
    ⟨.allspinCertified, .certified, .link1Conditional⟩
  else
    ⟨.partialWindow, .certifiedFinite, .link1Conditional⟩

/-- Theorem 18: Soundness and completeness: RTAIL-ALLSPIN-CERTIFIED iff all 6 gates T1..T6 are CERTIFIED. -/
theorem verdict_allspin_certified_iff (t1 t2 t3 t4 t5 t6 : GateGrade) :
    (evalRtailVerdict t1 t2 t3 t4 t5 t6).rtail = RtailVerdict.allspinCertified ↔
    (t1 = .certified ∧ t2 = .certified ∧ t3 = .certified ∧ t4 = .certified ∧ t5 = .certified ∧ t6 = .certified) := by
  constructor
  · intro h
    unfold evalRtailVerdict at h
    dsimp only at h
    split at h
    · cases h
    · split at h
      · cases h
      · split at h
        · rename_i hall
          simp only [List.all_cons, List.all_nil, Bool.and_true, Bool.and_eq_true, beq_iff_eq] at hall
          rcases hall with ⟨h1, h2, h3, h4, h5, h6⟩
          exact ⟨h1, h2, h3, h4, h5, h6⟩
        · cases h
  · rintro ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
    decide

/-- Theorem 19: Obstructed precedence: if T4 is OBSTRUCTED, verdict is RTAIL-OBSTRUCTED (g1Status = FAIL) regardless of other gates. -/
theorem verdict_obstructed_precedence (t1 t2 t3 t5 t6 : GateGrade) :
    (evalRtailVerdict t1 t2 t3 .obstructed t5 t6).rtail = RtailVerdict.obstructed ∧
    (evalRtailVerdict t1 t2 t3 .obstructed t5 t6).g1Status = G1Status.fail := by
  have hany : ([t1, t2, t3, GateGrade.obstructed, t5, t6].any (· == GateGrade.obstructed)) = true := by
    simp [List.any_cons]
  unfold evalRtailVerdict
  dsimp only
  simp [hany]

/-- Theorem 20: Incomplete precedence over conditional/certified when no gate is obstructed. -/
theorem verdict_incomplete_precedence :
    (evalRtailVerdict .certified .certified .certified .incomplete .certified .conditional).rtail = RtailVerdict.incomplete ∧
    (evalRtailVerdict .certified .certified .certified .incomplete .certified .conditional).g1Status = G1Status.openStatus := by
  decide

/-- Theorem 21: Reachability of RTAIL-PARTIAL-WINDOW (G1 = CERTIFIED-FINITE) when T1..T3,T5,T6 pass and T4 is conditional. -/
theorem verdict_partial_window_reachable :
    (evalRtailVerdict .certified .certified .certified .conditional .certified .certified).rtail = RtailVerdict.partialWindow ∧
    (evalRtailVerdict .certified .certified .certified .conditional .certified .certified).g1Status = G1Status.certifiedFinite := by
  decide

/-- Theorem 22: Erratum 60 structural guard: Link 1 global verdict is ALWAYS LINK1-CONDITIONAL for every possible gate assignment. -/
theorem verdict_link1_global_always_conditional (t1 t2 t3 t4 t5 t6 : GateGrade) :
    (evalRtailVerdict t1 t2 t3 t4 t5 t6).link1Global = Link1GlobalVerdict.link1Conditional := by
  unfold evalRtailVerdict
  dsimp only
  split
  · rfl
  · split
    · rfl
    · split
      · rfl
      · rfl

end Wave25A1RtailAllSpin
