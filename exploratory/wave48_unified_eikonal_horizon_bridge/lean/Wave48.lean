def cells (j : Nat) : Nat := 2 * ((j + 1) ^ 2 / 2)
def level (area : Nat) : Nat := area / 4
def pOf (area : Nat) : Nat := level area + 2

theorem impactGridSize : 165 * 3 * 78 = 38610 := by decide
theorem windowGridSize : 292 * 78 = 22776 := by decide
theorem firstHighRung : 836341 < 2 ^ 20 := by decide
theorem nextHighRung : 2 ^ 20 < 2 ^ 21 := by decide
theorem pAtTwenty : pOf (2 ^ 20) = 262146 := by decide
theorem pAtTwentyOne : pOf (2 ^ 21) = 524290 := by decide

def floorAtCellBounds (j area : Nat) : Prop :=
  j * j * 66555 ≤ area ∧ area < (j + 1) * (j + 1) * 66554

theorem cellsAt23 : floorAtCellBounds 11 (2 ^ 23) ∧ cells 11 = 144 := by
  unfold floorAtCellBounds
  decide
theorem cellsAt24 : floorAtCellBounds 15 (2 ^ 24) ∧ cells 15 = 256 := by
  unfold floorAtCellBounds
  decide
theorem cellsAt25 : floorAtCellBounds 22 (2 ^ 25) ∧ cells 22 = 528 := by
  unfold floorAtCellBounds
  decide
theorem cellsAt26 : floorAtCellBounds 31 (2 ^ 26) ∧ cells 31 = 1024 := by
  unfold floorAtCellBounds
  decide

theorem signedCycle : (-1 : Int) ^ 3 * 1 * 3 * 12 = -36 := by decide
theorem rankOneTrace : -(1 + 3 + 12 : Int) = -16 := by decide

theorem alphaSpinLanger : 2 * 52 + 1 = 105 := by decide
