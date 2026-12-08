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

theorem witnessOffset0 : (25 : Int) < 8403 := by decide
theorem witnessOffset1 : (40320 : Int) < 10937303 := by decide
theorem witnessOffset2 : (12600000 : Int) < 2389692719 := by decide
theorem witnessOffset3 : (125 : Int) < 155469 := by decide
theorem witnessOffset4 : (19250 : Int) < 15027449 := by decide
theorem witnessOffset5 : (5 : Int) < 994 := by decide
theorem witnessOffset6 : (5544000000 : Int) < 1210774941589 := by decide
theorem witnessOffset7 : (280 : Int) < 21559 := by decide
theorem witnessOffset8 : (92400000 : Int) < 64232030299 := by decide
theorem witnessOffset9 : (92400000 : Int) < 67860409999 := by decide
theorem witnessOffset10 : (92400000 : Int) < 69567882799 := by decide
