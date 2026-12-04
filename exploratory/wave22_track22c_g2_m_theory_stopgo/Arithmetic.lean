import Init

-- Arithmetic on source data, without a formalization of geometry or the EFT.
theorem joyceResolution :
    3 * 16 / 4 = (12 : Nat) ∧ 0 + 12 = (12 : Nat) ∧
      7 + 12 * 3 = (43 : Nat) := by decide

theorem weightedA4 :
    Nat.gcd 5 10 = 5 ∧ (1 + 4) % 5 = 0 ∧
      20 / 5 = (4 : Nat) ∧ 20 / 10 = (2 : Nat) ∧
      1 + 4 + 5 = (10 : Nat) ∧ 7 - 1 = (6 : Nat) := by decide

theorem localGUTIndex :
    (4 : Int) - 2 = 2 ∧ 3 + 2 - 4 = (1 : Int) := by decide

theorem conditionalProtonCharges :
    (5 * 1 - 2 : Int) % 4 = 3 ∧ (5 * 1 : Int) % 4 = 1 ∧
      (5 * 1 - 3 : Int) % 2 = 0 ∧ (5 * 1 : Int) % 2 = 1 := by decide

#print axioms joyceResolution
#print axioms weightedA4
#print axioms localGUTIndex
#print axioms conditionalProtonCharges
