import Init

-- Per-stage ceilings in whole CPU seconds; this theorem checks the serialized ledger arithmetic.
theorem observed_budget : 1 + 9 + 96 + 587 + 3650 + 3043 = 7386 ∧ 7386 ≤ 28680 := by decide
#print axioms observed_budget
