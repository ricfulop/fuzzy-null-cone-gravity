def bosons : Nat := 28 + 1 + 2 + 8
def fermions : Nat := 90 + 6 + 48 + 24
def speciesWeight : Nat := 292 + 1 + 2 + 72 + 36 + 8
def pqCharges : Int × Int × Int := (1, 1, 0)
def discreteLeptonCharge : Nat := 1
def boxCardinality (extent : Nat) : Nat := (2 * extent + 1) ^ 3

theorem supertraceCount : (bosons : Int) - (fermions : Int) = -129 := by decide
theorem uvRadiationCount : 8 * bosons + 7 * fermions = 8 * 186 := by decide
theorem speciesCount : speciesWeight = 411 := by decide
theorem pqInvariantMass : pqCharges.1 - pqCharges.2.1 + pqCharges.2.2 = 0 := by decide
theorem pqInvariantDecay : pqCharges.2.2 = 0 := by decide
theorem pqColorAnomaly : pqCharges.2.1 - pqCharges.2.2 = 1 := by decide
theorem forbidsMajorana : (2 * discreteLeptonCharge) % 3 ≠ 0 := by decide
theorem twoSigmaGrid : boxCardinality 2 = 125 := by decide
theorem threeSigmaGrid : boxCardinality 3 = 343 := by decide

-- This is the Taylor power, so the coefficient has dimension GeV^(-2*d).
def fourPhotonPower : Nat := 3
def amdG3GeVPower : Nat := 4
theorem distinctG3Units : 2 * fourPhotonPower ≠ amdG3GeVPower := by decide

#print axioms supertraceCount
#print axioms uvRadiationCount
#print axioms speciesCount
#print axioms pqInvariantMass
#print axioms pqInvariantDecay
#print axioms pqColorAnomaly
#print axioms forbidsMajorana
#print axioms twoSigmaGrid
#print axioms threeSigmaGrid
#print axioms distinctG3Units
