set_option warningAsError true

theorem charmCharge : (3 : Int) + (-13) + 0 = -10 := by decide
theorem spurionRestoresCharge : (3 : Int) + (-13) + 0 + 10 = 0 := by decide
theorem portalHasMixedCharge : (10 : Int) - 0 = 10 := by decide
theorem stateCount : 3 + 19 + 32 + 15 = 69 := by decide
theorem centralGrid : 5 ^ 3 = 125 := by decide
theorem extendedGrid : 7 ^ 3 = 343 := by decide
theorem degenerateGrid : 3 ^ 3 = 27 := by decide
theorem scalarChirality : 9600 + 4800 = 9600 * 4800 / 3200 := by decide
theorem quadraticChirality : 38400 = 6 * 6400 := by decide
theorem vacuumContactMoment : 12 * 768 = 18 * 512 := by decide
theorem crossedContactMoment : 18 + 2 * 6 = 30 := by decide
theorem asymmetryCeilingDisjoint : ∀ (scaledEta : Nat), scaledEta ≤ 513 → 611 ≤ scaledEta → False := by omega
theorem sChannelPhaseWithinUnit : 765 < 1000 := by decide
theorem doubleCountedPhaseAboveUnit : 1193 > 1000 := by decide
theorem normalizedCrossingsWithinUnit : 647 < 1000 := by decide
theorem neffUnderGate : 139 < 170 := by decide

theorem extendedCoordinates : 3 + 274 + 89 = 366 := by decide
theorem thresholdStripes : 5 * 74 = 343 + 27 := by decide
theorem reportedRows : 343 + 125 + 27 = 495 := by decide
theorem signedQuarkDegrees : -((2 : Int) * 3 * 2 * 4) = -48 := by decide
theorem scalarAllPlusNormalization : 2 * 40320 = 315 * 4 * 64 := by decide
theorem portalShiftBudget : 297 < 100000 := by decide

#print axioms extendedCoordinates
#print axioms thresholdStripes
#print axioms reportedRows
#print axioms signedQuarkDegrees
#print axioms scalarAllPlusNormalization
#print axioms portalShiftBudget
#print axioms charmCharge
#print axioms spurionRestoresCharge
#print axioms portalHasMixedCharge
#print axioms stateCount
#print axioms centralGrid
#print axioms extendedGrid
#print axioms degenerateGrid
#print axioms scalarChirality
#print axioms quadraticChirality
#print axioms vacuumContactMoment
#print axioms crossedContactMoment
#print axioms asymmetryCeilingDisjoint
#print axioms sChannelPhaseWithinUnit
#print axioms doubleCountedPhaseAboveUnit
#print axioms normalizedCrossingsWithinUnit
#print axioms neffUnderGate
