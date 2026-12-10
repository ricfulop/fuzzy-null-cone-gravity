set_option autoImplicit false

-- A positive diagonal and nonnegative mixed coefficients give a lower
-- bound for the two-field orthant. The separate witness tests the limits
-- of knowing only diagonal signs.
theorem pairPositive (x y a b c : Nat) :
    a*x*x + b*y*y ≤ a*x*x + b*y*y + c*x*y :=
  Nat.le_add_right _ _

theorem diagonalSignsInsufficient :
    (0 : Int) < 143 && (0 : Int) < 500 && (143 + 500 - 700 : Int) < 0 := by decide

theorem ehSpinorSum : (4 + 7 : Nat) = 11 := by decide
theorem ehSpinorDifference : (4 - 7 : Int) = -3 := by decide
theorem ehScalarSum : (7 + 1 : Nat) * 45 = 2 * 180 := by decide
theorem ehScalarDifference : (7 - 1 : Nat) * 30 = 180 := by decide
theorem betaOppositeWeights : (1 : Int) * 720 = 2 * 360 := by decide

-- Clear denominators in the Feynman-parameter integrals of the s² term.
theorem spinorPolarizationMoment :
    (8 : Int) * (35 - 84 + 70 - 20) = 8 := by decide
theorem scalarPolarizationMoment :
    (70 - 315 + 546 - 420 + 120 : Int) = 1 := by decide

theorem curvatureScaling : (2 + 2 : Nat) = 4 := by decide
theorem photonMomentScaling : (6 : Nat) ≠ 4 := by decide
theorem cubicCurvatureConvention :
    (2 : Nat) * 40320 = 315 * 4 * 64 := by decide
theorem curvatureSpecies : (1 - 24 - 48 + 1 + 4 + 4 : Int) = -62 := by decide

theorem protonSpeciesNoOverlap :
    (1049 : Nat) < 1110 := by decide
theorem nestedGrid : (5^3 : Nat) + 218 = 7^3 := by decide
theorem thermalMassWindow : (400 : Nat) < 1483 := by decide
theorem mixingBoundRounding :
    (3170000 : Nat) * 247 * 100000 < 10000000^2 - 126^2 := by decide
theorem singleFlavorRank : (1 : Nat) < 3 := by decide
theorem crossedScalarMoment : (1 : Nat) * 50400 = 2 * 25200 := by decide
theorem crossedHeavyFermionMoment : (13 : Nat) * 38400 = 26 * 19200 := by decide
theorem fixedPhaseEmptyTolerance : (6120000 : Nat) - 6117671 > 6 := by decide

theorem exactMajoranaSelection : (2 * 1 : Nat) % 3 ≠ 0 := by decide

#print axioms pairPositive
#print axioms diagonalSignsInsufficient
#print axioms ehSpinorSum
#print axioms ehSpinorDifference
#print axioms ehScalarSum
#print axioms ehScalarDifference
#print axioms betaOppositeWeights
#print axioms spinorPolarizationMoment
#print axioms scalarPolarizationMoment
#print axioms curvatureScaling
#print axioms photonMomentScaling
#print axioms cubicCurvatureConvention
#print axioms curvatureSpecies
#print axioms protonSpeciesNoOverlap
#print axioms nestedGrid
#print axioms thermalMassWindow
#print axioms mixingBoundRounding
#print axioms singleFlavorRank
#print axioms crossedScalarMoment
#print axioms crossedHeavyFermionMoment
#print axioms fixedPhaseEmptyTolerance
#print axioms exactMajoranaSelection
