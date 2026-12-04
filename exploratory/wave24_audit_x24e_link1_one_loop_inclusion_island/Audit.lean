import Init

def einstein : Nat := 2
def powers : List Nat := [6, 10, 12, 14]

theorem oneInsertionDegrees : powers.map (einstein + ·) = [8, 12, 14, 16] := by decide

theorem twoInsertionFloor : einstein + 6 + 6 = 14 := by decide

theorem absentAtSixAndTen :
    ¬ ((powers.map (einstein + ·)).contains 6) ∧
    ¬ ((powers.map (einstein + ·)).contains 10) := by decide

-- Equal-helicity J=0, cf3. Divide by the same pi upper bound on both
-- sides. For the cell [1,33/32], integrate the x^-5 capped kernel.
def cell (theta : Rat) : Rat := theta * (1 - (32 / 33 : Rat)^4) / 2
def d : Rat := 1 / 1000000

theorem sampleLowerVertex : cell d = 137345 / 2371842000000 := by decide

theorem sampleUpperVertex : cell (1-d) = 137344862655 / 2371842000000 := by decide

theorem ladderOrdering : (1/4 : Rat) < 1 ∧ (1 : Rat) < 4 ∧ (4 : Rat) < 16 ∧
    (16 : Rat) < 64 ∧ (64 : Rat) < 256 := by decide

-- The row coefficient and central-target bounds used here are checked in Python.
theorem budget64FitsInner :
    (1 : Rat) + 64 / 20 < 73 ∧ (1 : Rat) + 64 / 20 < 171 ∧
    (1 : Rat) + 64 / 2 < 53 ∧ (1 : Rat) + 64 / 10 < 129 := by decide

theorem budget256LeavesThirdInnerRow :
    (256 : Rat) * (3 / 10) - 1 > 54 := by decide

#print axioms budget64FitsInner
#print axioms budget256LeavesThirdInnerRow
#print axioms oneInsertionDegrees
#print axioms twoInsertionFloor
#print axioms absentAtSixAndTen
#print axioms sampleLowerVertex
#print axioms sampleUpperVertex
#print axioms ladderOrdering
