import Init

namespace Wave19F

-- All identities are in units of the DR2 measurement variance.
-- Central effective volumes are V2, (2/3)V2, and (5/3)V2.
def oldYears : Nat := 3
def fullYears : Nat := 5
def incrementYears : Nat := fullYears - oldYears
def centralCrossNumerator : Nat := 3
def routeCount : Nat := 2
def cosmologyCount : Nat := 4
def localSlots : Nat := routeCount * cosmologyCount
def rhoDenominator : Nat := 100
def rhoALimit : Nat := 2
def rhoBLow : Nat := 60
def rhoBHigh : Nat := 85

theorem incrementVariance : oldYears * 2 = incrementYears * 3 := by decide
theorem fullVariance : oldYears * 5 = fullYears * 3 := by decide
theorem crossEqualsFullVariance : centralCrossNumerator = oldYears := by decide
theorem nestedSchurVariance :
    25 * (oldYears * fullYears - centralCrossNumerator ^ 2) = 6 * fullYears ^ 2 := by decide
theorem positiveConditionalVarianceOnBands :
    rhoALimit ^ 2 < rhoDenominator ^ 2 ∧ rhoBHigh ^ 2 < rhoDenominator ^ 2 := by decide
theorem nestedCentralInsideBand :
    fullYears * rhoBLow ^ 2 < oldYears * rhoDenominator ^ 2 ∧
    oldYears * rhoDenominator ^ 2 < fullYears * rhoBHigh ^ 2 := by decide
theorem familywiseAllocation : localSlots = 8 := by decide

#print axioms incrementVariance
#print axioms fullVariance
#print axioms crossEqualsFullVariance
#print axioms nestedSchurVariance
#print axioms positiveConditionalVarianceOnBands
#print axioms nestedCentralInsideBand
#print axioms familywiseAllocation

end Wave19F
