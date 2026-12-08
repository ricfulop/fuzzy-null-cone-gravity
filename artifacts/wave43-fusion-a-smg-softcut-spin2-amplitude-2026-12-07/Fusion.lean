import Init

namespace Wave43

theorem anomalyCount : (4 + 3*48 + 12*12 : Int)*30 = 73*120 := by decide

-- Positive cut and positive unit pole require incompatible KL signs.
theorem klCutConflict (cut mass norm : Int) (hc : 0 < cut)
    (hm : 0 ≤ mass) (hn : 0 < norm) (hes : cut = -(mass*norm)) : False := by
  have hp := Int.mul_nonneg hm (Int.le_of_lt hn)
  omega

theorem pickAtomStrict (atom continuum slope : Int) (ha : 0 < atom)
    (hc : 0 ≤ continuum) (hs : 0 ≤ slope) : 0 < atom + continuum + slope := by
  omega

theorem compactGapBranch (offset edge : Int) :
    (offset ≤ 0 ∧ 0 ≤ offset) ∨ edge ≤ offset ↔ offset = 0 ∨ edge ≤ offset := by
  omega

theorem momentNumerator (x y : Int) : 2*x + 3*y - (x + y) = x + 2*y := by omega

-- Denominator 24 clears the rational integral for a0-a4.
theorem legendreDifference : (4 : Int)*(35 + 15) = 25*8 := by decide

-- A_j=3*a_j and B_j=9*b_j. Each row evaluates a positive-semidefinite
-- block on the integer vector (2,-25) or (2,25).
theorem opticalDual (a0 a4 b0 b4 : Int) (h : a0 - a4 = 25)
    (hb0 : b0 = 0) (hb4 : b4 = 0)
    (h0 : 0 ≤ 4*b0 - 100*a0 + 625)
    (h4 : 0 ≤ 4*b4 + 100*a4 + 625) : False := by omega

theorem dualTrace : (-100*25 + 625 + 625 : Int) = -1250 := by decide

theorem sharpLocalOpticalFloor : (25 : Int)^2 = 625 := by decide

-- Denominator 12 clears the P2 projection on the MPS preserving moments.
theorem mpsSpinTwoOrthogonal : (6 - 9 + 3 : Int) = 0 := by decide

end Wave43
