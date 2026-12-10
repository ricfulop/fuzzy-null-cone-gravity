/-! Finite arithmetic and logical statements used by the independent audit. -/
namespace HorizonAudit

theorem j3_positive : (96 * 48 - 2560 : Int) > 0 := by decide

theorem j3_normalization : (72 * (96 * 48 - 2560) : Int) = 147456 := by decide

theorem j3_residue : (384^2 : Int) = 72 * (96 * 48 - 2560) := by decide

theorem legacy_negative : (-1 : Int) < 0 := by decide

theorem slope_rejection (n : Nat) (h : 2 ≤ n) : ¬ n < 2 := by omega

theorem ceilingBelowSpecies : (10492224237219270 : Nat) < 39890272957338536 := by decide

theorem alphaRational : (2 * 1000 + 1 : Nat) = 2001 := by decide

theorem ceilingEnergyLower :
    (10492224237219270^2 * 2001 * 1000^2 : Nat) >
    2 * (135 * 2435360000000000000)^2 := by decide

theorem ceilingEnergyUpper :
    (10492224237219270^2 * 2001 * 1000^2 : Nat) <
    2 * (137 * 2435360000000000000)^2 := by decide

theorem areaRungOne : (2^21 / 4 + 2 : Nat) = 524290 := by decide

theorem areaRungTwo : (2^22 / 4 + 2 : Nat) = 1048578 := by decide

theorem pagePairCount : (4 * 32 : Nat) = 128 := by decide

theorem fixedControlOrder : (6 : Nat) - 2 = 4 := by decide

theorem residueGridCount : (6 + 8 + 10 + 12 + 14 : Nat) = 50 := by decide

theorem transportTally : (2 * 12 : Nat) = 24 := by decide

end HorizonAudit
