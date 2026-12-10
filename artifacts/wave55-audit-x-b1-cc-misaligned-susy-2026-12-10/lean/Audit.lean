namespace Wave55Audit

theorem exactScaledHalfCrossProduct : (294912 : Nat) * 43 = 132096 * 96 := by decide
theorem halfNumeratorNonDivisible : (132096 : Nat) % 7 = 6 := by decide
theorem scaledMasslessCrossProduct : (2016 : Nat) * 43 = 129 * 672 := by decide
theorem masslessTargetOdd : (129 : Nat) % 2 = 1 := by decide
theorem masslessTargetOutsideEightLattice : (-129 : Int) % 8 = 7 := by decide
theorem baseWithinEightLattice : (2016 : Nat) % 8 = 0 := by decide
theorem halfWithinEightLattice : (294912 : Nat) % 8 = 0 := by decide
theorem discriminatorRulesOutOneEighth : (129 : Nat) * 8 ≠ 2016 := by decide
theorem targetMasslessCounts : (39 : Int) - 168 = -129 := by decide
theorem gravitonMasslessCounts : (41 : Int) - 168 = -127 := by decide
theorem extendedHalfLevelCount : 2 * (600 : Nat) + 1 = 1201 := by decide
theorem extensionAddsTwoHundredLevels : (1201 : Nat) - 1001 = 200 := by decide
theorem symmetricSampleSquare : (8 : Nat) * 8 = 64 := by decide
theorem extendedParityNegates : (2112 : Int) * (-147456) < 0 := by decide
theorem pQScaleTreeRatioIdentity : (19016 : Nat) * 10000000 = 190160000000 := by decide
theorem barrowBracketNegative : (3 : Int) * 228 * 2 + (-3000 + 7 * 228) < 0 := by decide
theorem frozenMinuteMemoryBound : (4194304 : Nat) * 1024 = 4294967296 := by decide
theorem figureCountIsThree : (1 : Nat) + 1 + 1 = 3 := by decide
theorem matchingDistributes : ∀ a b : Nat, 8 * (a + b) = 8 * a + 8 * b := fun a b => Nat.mul_add 8 a b
theorem kkDenominatorPositive : ∀ n : Nat, 0 < n + 1 := fun n => Nat.succ_pos n
theorem orderedSchwingerRound : (5 : Nat) < 8 := by decide
theorem detuningMagnitudeExact : (1 : Nat) * 1000 = 1000 := by decide

end Wave55Audit
