import Init

set_option warningAsError true

-- A, B, D are scaled by six at the reference radius.
def v6 (a b d : Int) : Int := a - b + d
def d6 (a b d : Int) : Int := -9*a + 18*b - 21*d
def h6 (a b d : Int) : Int := 81*a - 324*b + 441*d

theorem stationary_value (a b d : Int) (h : d6 a b d = 0) :
    6 * v6 a b d = 3 * a - d := by
  simp [v6, d6] at *
  omega

theorem stationary_hessian (a b d : Int) (h : d6 a b d = 0) :
    h6 a b d = 63 * d - 81 * a := by
  simp [h6, d6] at *
  omega

theorem positive_minimum_window (a b d : Int) (h : d6 a b d = 0) :
    (0 < v6 a b d ∧ 0 < h6 a b d) ↔ (9 * a < 7 * d ∧ d < 3 * a) := by
  simp [v6, h6, d6] at *
  omega

theorem stationary_benchmark : d6 6 17 12 = 0 := by decide
theorem positive_benchmark : v6 6 17 12 = 1 := by decide
theorem hessian_benchmark : h6 6 17 12 = 270 := by decide
theorem canonical_benchmark : 2 * (270 : Int) * 7 = 10 * 6 * 63 := by decide
theorem excluded_upper_edge : v6 6 24 18 = 0 := by decide
theorem excluded_lower_edge : h6 7 14 9 = 0 := by decide
theorem no_casimir_stationarity (a d : Int) (ha : 0 < a) (hd : 0 ≤ d) :
    d6 a 0 d < 0 := by
  simp [d6]
  omega

-- Phase velocities after multiplying all coefficients by 12 and factoring pi.
theorem meson_phase_alignment : (9 : Int) - 3 = 6 := by decide

-- The two-modulus translation multiplies both light condensates by -1.
theorem relative_phase_flip : 5 * (5 : Int) - 5 = 2 * 10 := by decide

theorem matrix_negative_control :
    (7 : Int) * 7 - 12 * 12 = -95 := by decide
theorem raw_impact_conversion : (16812 : Int) - 1 = 16811 := by decide
theorem heavy_channel_headroom : (504 : Int) < 6444 := by decide
theorem fermionic_channel_headroom : (504 : Int) < 16811 := by decide
