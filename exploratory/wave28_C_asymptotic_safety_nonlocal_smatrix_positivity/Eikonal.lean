import Init

-- d and a are scaled diagonal and nonnegative off-diagonal magnitude.
theorem lowerSign (d a : Int) : d - a < 0 ↔ d < a := by omega

theorem bothModes (d a : Int) (ha : 0 ≤ a) :
    (0 ≤ d - a ∧ 0 ≤ d + a) ↔ a ≤ d := by omega

theorem zeroCubic (d : Int) (hd : 0 ≤ d) : 0 ≤ d - 0 := by omega

theorem cutoffWindow (d a : Int) (hd : 8 ≤ d) (ha : a ≤ 1) :
    0 < d - a := by omega

theorem controlledAdvance (d : Int) (hd : d ≤ 15) : d - 400 < 0 := by omega

-- All closed fractions are cross-multiplied using positive denominators.
theorem logTenLower : (2 : Int) * 81 < 3*2*(27+1) := by decide

theorem localSpinTwoResidue : (-1 : Int) < 0 := by decide

theorem padeResidue : (-10 : Int) * (-5) * 371 = 25 * 53 * 14 := by decide

-- Largest coupled witness g3 penalty, for a unit algebraic correction.
theorem unitCubicPenalty : (3 : Int) < 26000 := by decide
