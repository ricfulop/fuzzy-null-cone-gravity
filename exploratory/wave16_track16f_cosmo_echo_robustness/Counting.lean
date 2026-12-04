import Init

theorem slide_floor {k n : Nat} : 0 < k + 1 ∧ 0 < n + 1 := by
  constructor <;> omega

theorem slide_upper {k n : Nat} (h : k ≤ n) : k + 1 ≤ n + 1 := by
  omega

-- Multiply through by the positive rank denominator and by 20 for 5 percent.
theorem slide_5percent {k : Nat} :
    20 * (k + 1) ≤ 4097 ↔ k ≤ 203 := by omega

theorem legacy_order : (3 : Nat) * 73 < 11 * 73 := by decide

theorem delta_difference (base restricted free : Int) :
    (restricted - base) - (free - base) = restricted - free := by omega

#print axioms slide_floor
#print axioms slide_upper
#print axioms slide_5percent
#print axioms legacy_order
#print axioms delta_difference
