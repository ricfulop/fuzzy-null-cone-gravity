-- Lean arithmetic for the stated finite-domain obstructions.

theorem noPositiveBraneCasimirMinimum (a c : Int)
    (hStationary : 2 * a + 6 * c = 0)
    (hPositive : a + c > 0) : 4 * a + 36 * c < 0 := by omega

theorem twentyFiveDegreeEnvelope (bound b1 b2 b3 : Nat)
    (h1 : b1 ≤ 5 * bound) (h2 : b2 ≤ 12 * bound) (h3 : b3 ≤ 8 * bound) :
    b1 + b2 + b3 ≤ 25 * bound := by omega

theorem allN4RadiiAboveWeakWarpMeVScreen (radiusTenths : Nat)
    (h : 10 ≤ radiusTenths) : 2 < radiusTenths := by omega

theorem noBaryonTrialityViolationThroughDimensionNine (quarks antiQuarks : Nat)
    (hDimension : quarks + antiQuarks ≤ 6)
    (multiple : Int)
    (hTriality : (quarks : Int) - (antiQuarks : Int) = 9 * multiple) :
    quarks = antiQuarks := by omega

theorem bMinusLAllowsQQQL : 3 * (1 : Int) - 3 = 0 := by decide

theorem n4DiracLightModeBelowAtmosphericFloor (mMicroEv : Nat)
    (h : mMicroEv ≤ 19733) : mMicroEv < 50000 := by omega

theorem singleRangeNormsDoNotFixCombination :
    (5 : Int)^2 + 0^2 = 0^2 + 5^2 ∧
    (5 : Int)^2 + 0^2 = 3^2 + 4^2 ∧
    (5 : Int)^2 + 5^2 ≠ (5 + 3)^2 + 4^2 := by decide

theorem b3SpinAnomalies :
    (20 * (153 : Nat)) % 18 = 0 ∧ (2 * (45 : Nat)) % 3 = 0 := by decide

theorem p6SpinAnomalies :
    (56 * (1602 : Nat)) % 36 = 0 ∧ (2 * (90 : Nat)) % 6 = 0 := by decide

#print axioms noPositiveBraneCasimirMinimum
#print axioms twentyFiveDegreeEnvelope
#print axioms allN4RadiiAboveWeakWarpMeVScreen
#print axioms noBaryonTrialityViolationThroughDimensionNine
#print axioms bMinusLAllowsQQQL
#print axioms n4DiracLightModeBelowAtmosphericFloor
#print axioms singleRangeNormsDoNotFixCombination
#print axioms b3SpinAnomalies
#print axioms p6SpinAnomalies
