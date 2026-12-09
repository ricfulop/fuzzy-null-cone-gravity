/-
W49-XCOSMO Probe P1: arithmetic certificates for the beta_lambda_S scaling of the
Delta lambda_H = 0.05 singlet corridor (pure Init, Lean 4.36.0, no imports).

Normalisation: V = lambda_H |H|^4 + (lambda_HS / 2) |H|^2 S^2 + (lambda_S / 4) S^4,
16 pi^2 beta_lambda_S = 18 lambda_S^2 + 2 lambda_HS^2 at one loop, and the
corridor holds lambda_HS^2 = 4 lambda_S Delta lambda_H with Delta lambda_H = 1/20.
Real-number inputs enter as scaled integers; the two transcendental inputs
ln(M_P / M_S) = 26.218... <= 26.3 and 16 pi^2 = 157.91... >= 157.9 are stated
in the docstrings, not proved here.
-/

namespace CorridorBeta

/-- Corridor portal identity: 20 lambda_HS^2 = 4 lambda_S (Delta lambda_H = 1/20)
    gives 2 lambda_HS^2 = (2/5) lambda_S, so the portal part of the one-loop
    beta function is linear in lambda_S. -/
theorem portal_term_linear (ls lhs2 : Nat) (h : 20 * lhs2 = 4 * ls) :
    5 * (2 * lhs2) = 2 * ls := by
  omega

/-- One-loop running rate: with lambda_S = n * 1e-9 and lambda_S <= 1e-3
    (n <= 10^6), (18 lambda_S^2 + 2 lambda_HS^2) / lambda_S = 18 lambda_S + 2/5
    is at most 0.418 (all terms scaled by 1e9). -/
theorem one_loop_rate_bound (n : Int) (h0 : 0 ≤ n) (h1 : n ≤ 1000000) :
    18 * n + 400000000 ≤ 418000000 := by
  omega

/-- One-loop log growth from M_S to M_P: 0.418 * 26.3 / 157.9 <= 0.0697
    (cross-multiplied integers). -/
theorem one_loop_log_growth_bound : (418 * 263 : Nat) * 10000 ≤ 697 * 1579 * 1000 := by
  decide

/-- Two-loop gauge-Yukawa coefficient of lambda_HS^2 in 16 pi^2 beta_lambda_S:
    K = (12/5) g1^2 + 12 g2^2 - 4 Y2 with g1^2, g2^2 in [0, 1/2] and Y2 in [0, 3];
    in units A = 10 g1^2, B = 10 g2^2, Y = 10 Y2 one has 100 K = 24 A + 120 B - 40 Y,
    so -12 <= K <= 7.2. -/
theorem two_loop_coefficient_bound (A B Y : Int)
    (hA0 : 0 ≤ A) (hA1 : A ≤ 5) (hB0 : 0 ≤ B) (hB1 : B ≤ 5) (hY0 : 0 ≤ Y) (hY1 : Y ≤ 30) :
    -1200 ≤ 24 * A + 120 * B - 40 * Y ∧ 24 * A + 120 * B - 40 * Y ≤ 720 := by
  omega

/-- Leading two-loop to one-loop ratio: |K| lambda_HS^2 / (16 pi^2 * (2/5) lambda_S)
    = |K| / (2 * 157.9) <= 12 / 315.8 < 0.04 (cross-multiplied, scaled by 10). -/
theorem two_loop_relative_bound : (12 * 100 * 10 : Nat) < 4 * 3158 := by
  decide

/-- A total growth factor of at most 1.08 from M_S to the inflation scale cannot lift
    any lambda_S(M_S) <= 1.43e-6 above 1.55e-6 (lambda_S in units of 1e-8). -/
theorem growth_cannot_reach_ceiling (n : Nat) (h : n ≤ 143) : 108 * n < 155 * 100 := by
  omega

/-- The W48 benchmark lambda_S(M_S) = 5e-7 sits below 1.43e-6 (units of 1e-8). -/
theorem benchmark_inside_growth_margin : (50 : Nat) ≤ 143 := by
  decide

/-- Species ceiling on xi for C1a_N1: Lambda_sp = 3.9938890005e16 GeV and
    M_P = 2.43536e18 GeV give 60 <= M_P / Lambda_sp <= 61 (both scaled by 1e-6). -/
theorem xi_ceiling_bracket_n1 :
    60 * 39938890005 ≤ (2435360000000 : Nat) ∧ (2435360000000 : Nat) ≤ 61 * 39938890005 := by
  decide

/-- Species ceiling on xi for C1a_N2: Lambda_sp = 4.0234372875e16 GeV gives
    60 <= M_P / Lambda_sp <= 61. -/
theorem xi_ceiling_bracket_n2 :
    60 * 40234372875 ≤ (2435360000000 : Nat) ∧ (2435360000000 : Nat) ≤ 61 * 40234372875 := by
  decide

end CorridorBeta
