import Init

namespace ThermalAxiverse

-- These cross-multiplied cubes use g_nu / g_plateau = 43 / 427.
def signalCube (count cutDen : Nat) : Nat :=
  (4 * count * cutDen)^3 * 43^4

def limitCube (dilution cutNum : Nat) : Nat :=
  (7 * cutNum)^3 * (427 * dilution)^4

theorem sixBelow : signalCube 6 100 < limitCube 1 17 := by decide
theorem sevenAbove : limitCube 1 17 < signalCube 7 100 := by decide
theorem sevenDilutedBelow : signalCube 7 100 < limitCube 2 17 := by decide

#print axioms sixBelow
#print axioms sevenAbove
#print axioms sevenDilutedBelow

end ThermalAxiverse
