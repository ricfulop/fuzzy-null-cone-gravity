import Init

def einstein : Nat := 2
def powers : List Nat := [6, 10, 12, 14]

theorem oneInsertionDegrees : powers.map (einstein + ·) = [8, 12, 14, 16] := by decide

theorem twoInsertionFloor : einstein + 6 + 6 = 14 := by decide

theorem absentAtSixAndTen :
    ¬ ((powers.map (einstein + ·)).contains 6) ∧
    ¬ ((powers.map (einstein + ·)).contains 10) := by decide

-- In the equal-helicity J=0, cf3 cell [1,33/32] the integrated weight
-- times pi is theta * (1 - (32 / 33)^4) / 2. Clear positive denominators.
def cellDenominator : Nat := 2 * 1000000 * 33^4
def cellNumerator : Nat := 33^4 - 32^4

theorem sampleLowerVertex :
    cellNumerator * 2371842000000 = 137345 * cellDenominator := by decide

theorem sampleUpperVertex :
    (1000000 - 1) * cellNumerator * 2371842000000 =
    137344862655 * cellDenominator := by decide

theorem ladderOrdering : (1 : Nat) < 1 * 4 ∧ (1 : Nat) < 4 ∧
    (4 : Nat) < 16 ∧ (16 : Nat) < 64 ∧ (64 : Nat) < 256 := by decide

-- The rational coefficient and central-target bounds are checked in Python.
-- Here the projected ladder comparisons are cross-multiplied by 20, 2, or 10.
theorem budget64FitsInner : 20 + 64 < 73 * 20 ∧ 20 + 64 < 171 * 20 ∧
    2 + 64 < 53 * 2 ∧ 10 + 64 < 129 * 10 := by decide

theorem budget256LeavesThirdInnerRow : 256 * 3 > 54 * 10 + 10 := by decide

#print axioms budget64FitsInner
#print axioms budget256LeavesThirdInnerRow
#print axioms oneInsertionDegrees
#print axioms twoInsertionFloor
#print axioms absentAtSixAndTen
#print axioms sampleLowerVertex
#print axioms sampleUpperVertex
#print axioms ladderOrdering
