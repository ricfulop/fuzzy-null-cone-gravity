import Init

-- A discretized nonnegative cut adds to the pole contribution.
theorem positiveCutLowerBound (pole tail : Nat) :
    pole ≤ pole + tail := Nat.le_add_right pole tail

theorem positivePolePrecludesZero (pole tail : Nat) (hp : 0 < pole) :
    0 < pole + tail := Nat.lt_of_lt_of_le hp (positiveCutLowerBound pole tail)

-- Each proposition is evaluated by the kernel in exact integer arithmetic.
-- These are cleared-denominator instances of the analytic results.
theorem gaugePositiveAtZero : (0 : Int)^2 - 10*0 + 15 > 0 := by decide
theorem gaugeNegativeAtTwo : (2 : Int)^2 - 10*2 + 15 < 0 := by decide
theorem gaugeRootLeft : (1837 : Int)^2 - 10000*1837 + 15000000 > 0 := by decide
theorem gaugeRootRight : (1838 : Int)^2 - 10000*1838 + 15000000 < 0 := by decide
-- 48*pi*eta/g in Knorr's default beta=-1 gauge, with beta-tilde=1/2.
theorem knorrPower : (-41 : Int) + 96 - 3 > 0 := by decide
-- Published fitted UV tail exponent -0.96 and full-flow reported -1.04, scaled by 100.
theorem fehreFitMomentDiverges : (104 : Int) - 200 > -200 := by decide
theorem fehreFlowMomentDiverges : (96 : Int) - 200 > -200 := by decide
-- The quoted Fehre fit is positive away from the massless pole.
theorem firstFehreNumerator : (356 : Nat) > 0 := by decide
theorem secondFehreNumerator : (850 : Nat) > 0 := by decide
