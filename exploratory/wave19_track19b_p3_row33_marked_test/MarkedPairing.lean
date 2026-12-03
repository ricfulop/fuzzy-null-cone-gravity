import Init

set_option warningAsError true

-- Arithmetic only. The surface, intersection numbers and transport are
-- established outside Lean.
theorem markFourG : (8 - 6 - 1 : Int) = 1 := by decide
theorem markFourX : (1 + 2 * (-1) : Int) = -1 := by decide
theorem markResidue : (-1 : Int) % 4 = 3 := by decide
theorem markNotDivisible (k : Int) : 4 * k ≠ -1 := by omega

#print axioms markFourG
#print axioms markFourX
#print axioms markResidue
#print axioms markNotDivisible
