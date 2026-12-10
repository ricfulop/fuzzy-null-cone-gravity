/- Integer checks for the Wave 55 pinned rollup.
   Regge maximum uses 1e-9 units, Page spread 1e-18, anchor drift 1e-19.
   Disk secants use 1e-4, Barrow w_a 1e-6, and cancellation dex 1e-2.
   Ground arithmetic witnesses only. The physical claims have separate source pins. -/
namespace Wave55Master
theorem regressionCount : 36 + 18 + 10 + 5 + 1 + 38 = 108 := by decide
theorem rotatedPagePairs : 4 * 128 = 512 := by decide
theorem dressedReggeGrid : 48 * 4 = 192 := by decide
theorem dressedReggeMargin : 1999090205 < 2000000000 := by decide
theorem entanglementSpreadBound : 74163 < 74200 := by decide
theorem wardBound : 0 < 1 := by decide
theorem gauntQuarticSplit : 69 + 36 = 105 := by decide
theorem gauntUnprojectedNorm : 3 * 1225 = 105 * 35 := by decide
theorem quarticHalfProductFitsBand : 2 * 1 ≤ 2 := by decide
theorem sexticHalfProductExceedsBand : 3 * 1 > 2 := by decide
theorem runningScaleSign : (1 : Int) * (-2) < 0 := by decide
theorem cavityInverseSquare : 8 ^ 2 * 4 = 4 ^ 2 * 16 := by decide
theorem auditAnchorGrid : 2 * 4 = 8 := by decide
theorem anchorResolutionBound : 167936 < 168000 := by decide
theorem diskUpperMargin : 18262 < 20000 := by decide
theorem diskLowerMargin : 0 < 11567 := by decide
theorem insideVsTopShell : 1400408 < 164949530126774000000 := by decide
theorem slabDimension : 48 * 10 = 480 := by decide
theorem rescaleGroundState : (43 : Int) * (-2016) = (-129) * 672 := by decide
theorem rescaleHalfLevel : (43 : Int) * (-294912) * 7 = (-132096) * 672 := by decide
theorem rescaleHalfNonintegral : 132096 % 7 ≠ 0 := by decide
theorem barrowSign : (-12831 : Int) < 0 := by decide
theorem properTimeOrdering : 3398 < 6135 := by decide
theorem desyThreshold : 618 < 2019 := by decide
#print axioms regressionCount
#print axioms rotatedPagePairs
#print axioms dressedReggeGrid
#print axioms dressedReggeMargin
#print axioms entanglementSpreadBound
#print axioms wardBound
#print axioms gauntQuarticSplit
#print axioms gauntUnprojectedNorm
#print axioms quarticHalfProductFitsBand
#print axioms sexticHalfProductExceedsBand
#print axioms runningScaleSign
#print axioms cavityInverseSquare
#print axioms auditAnchorGrid
#print axioms anchorResolutionBound
#print axioms diskUpperMargin
#print axioms diskLowerMargin
#print axioms insideVsTopShell
#print axioms slabDimension
#print axioms rescaleGroundState
#print axioms rescaleHalfLevel
#print axioms rescaleHalfNonintegral
#print axioms barrowSign
#print axioms properTimeOrdering
#print axioms desyThreshold
end Wave55Master
