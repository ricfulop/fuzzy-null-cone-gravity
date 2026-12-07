import Init

namespace Wave42

-- All equalities with denominators are cleared by strictly positive factors.
theorem weylCount : (4 + 3 * 48 + 12 * 12 : Int) * 30 = 73 * 120 := by decide

theorem reciprocalCutPos (re im : Int) (h : 0 < im) :
    0 < re * re + im * im ∧ 0 < im := by
  have hr : 0 ≤ re * re := by
    by_cases h : 0 ≤ re
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  have hi := Int.mul_pos h h
  omega

theorem noPositiveKL (im spectral norm : Int) (hi : 0 < im)
    (hs : 0 ≤ spectral) (hn : 0 < norm) (cutEq : im = -(spectral * norm)) :
    False := by
  have h := Int.mul_nonneg hs (Int.le_of_lt hn)
  omega

theorem floorReciprocalBound (norm floor sqIm : Int)
    (hcut : floor ≤ sqIm) (hmod : sqIm ≤ norm) :
    floor ≤ norm := by
  exact Int.le_trans hcut hmod

theorem euclideanKernelLower (x t : Int) (hx : 2 ≤ x)
    (ht : 1 ≤ t) (htx : t ≤ x) :
    (t + x) * (t + 1) ≤ (2 * x) * (2 * t) ∧ 2 * x ≤ 4 * (x - 1) := by
  constructor
  · have ha : t + x ≤ 2 * x := by omega
    have hb : t + 1 ≤ 2 * t := by omega
    have ht1 : 0 ≤ t + 1 := by omega
    have hx2 : 0 ≤ 2 * x := by omega
    exact Int.le_trans (Int.mul_le_mul_of_nonneg_right ha ht1)
      (Int.mul_le_mul_of_nonneg_left hb hx2)
  · omega

def bandsSum (piece : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => bandsSum piece n + piece n

theorem bandAccumulation (bands : Nat) (k : Int) (piece : Nat → Int)
    (hk : ∀ j, k ≤ piece j) :
    (bands : Int) * k ≤ bandsSum piece bands := by
  induction bands with
  | zero => simp [bandsSum]
  | succ n ih =>
    simp only [bandsSum, Int.natCast_succ, Int.add_mul, Int.one_mul]
    have h := hk n
    omega

theorem noPositiveSuperconvergence (atom continuum : Int)
    (ha : 0 < atom) (hc : 0 ≤ continuum) : atom + continuum ≠ 0 := by omega

theorem scalarOpticalNumerator (a v : Int) (ha : 0 ≤ a) (hud : a ≤ v) :
    0 ≤ a * v - a * a := by
  have h := Int.mul_le_mul_of_nonneg_left hud ha
  omega

theorem scalarFlavorNorm : (3 : Int)^4 + 2 * (3 * 4)^2 + 4^4 = 5^4 := by decide

theorem restrictedDualCertificate (lambda : Int) : -(0 * lambda) = 0 ∧ -(1 : Int) < 0 := by
  simp

end Wave42
