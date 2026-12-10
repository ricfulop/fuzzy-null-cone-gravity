def bosons : Nat := 28 + 1 + 2 + 8
def fermions : Nat := 90 + 6 + 48 + 24
def speciesWeight : Nat := 292 + 1 + 2 + 72 + 36 + 8
def reheatQuarters : Nat := 427 + 4 + 8 + 16 + 252
def pqCharges : Int × Int × Int := (1, 1, 0)
def discreteLeptonCharge : Nat := 1
def boxCardinality (extent : Nat) : Nat := (2 * extent + 1) ^ 3

def fourPhotonPower : Nat := 3
def amdG3GeVPower : Nat := 4
def gravR3MassPower : Nat := 2
def gravR3PlanckPower : Nat := 2
def heavySignedDofSum : Int := 1 + (-24) + (-48) + 1 + 4 + 4

theorem supertraceCount : (bosons : Int) - (fermions : Int) = -129 := by decide
theorem uvRadiationCount : 8 * bosons + 7 * fermions = 8 * 186 := by decide
theorem speciesCount : speciesWeight = 411 := by decide
theorem reheatGstarCount : reheatQuarters = 4 * 176 + 3 := by decide
theorem pqInvariantMass : pqCharges.1 - pqCharges.2.1 + pqCharges.2.2 = 0 := by decide
theorem pqInvariantDecay : pqCharges.2.2 = 0 := by decide
theorem pqColorAnomaly : pqCharges.2.1 - pqCharges.2.2 = 1 := by decide
theorem pqEmRatioTwoThirds : 3 * (2 * 1) = 2 * 3 := by decide
theorem forbidsMajorana : (2 * discreteLeptonCharge) % 3 ≠ 0 := by decide
theorem twoSigmaGrid : boxCardinality 2 = 125 := by decide
theorem threeSigmaGrid : boxCardinality 3 = 343 := by decide
theorem distinctG3Units : 2 * fourPhotonPower ≠ amdG3GeVPower := by decide
theorem gravG3UnitMatch : gravR3MassPower + gravR3PlanckPower = amdG3GeVPower := by decide
theorem gravG3SusyCancellation : (2 : Int) + (-2) = 0 := by decide
theorem gravG3HeavySpectrumSum : heavySignedDofSum = -62 := by decide
theorem cR2F2ScalarSum : (1 + 2) * 50400 = 151200 := by decide
theorem cR2F2DiracSum : (14 + 19) * 100800 = 11 * 302400 := by decide
theorem cHpsiScalarSum : (1 + 2) * 3200 = 9600 := by decide
theorem cHpsiDiracVLSum : 6 * 6400 = 38400 ∧ 6 + 7 = 13 := by decide
theorem c4psiDiracScalarRatio : 2 * 210 = 12 * 35 := by decide

#print axioms supertraceCount
#print axioms uvRadiationCount
#print axioms speciesCount
#print axioms reheatGstarCount
#print axioms pqInvariantMass
#print axioms pqInvariantDecay
#print axioms pqColorAnomaly
#print axioms pqEmRatioTwoThirds
#print axioms forbidsMajorana
#print axioms twoSigmaGrid
#print axioms threeSigmaGrid
#print axioms distinctG3Units
#print axioms gravG3UnitMatch
#print axioms gravG3SusyCancellation
#print axioms gravG3HeavySpectrumSum
#print axioms cR2F2ScalarSum
#print axioms cR2F2DiracSum
#print axioms cHpsiScalarSum
#print axioms cHpsiDiracVLSum
#print axioms c4psiDiracScalarRatio
