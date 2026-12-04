import Init

-- Cleared denominators: Weyl and complex scalar increments to SM b.
theorem splitB : (41 + 4 = 45) ∧ (-19 + 8 + 4 : Int) = -7 ∧ (-7 + 2 : Int) = -5 := by decide

-- Hypercharge in equal-coupling normalization, squared Cartan norms.
-- Flipped: Y=(X-Y5)/5, k_X=40, k_Y5=5/3.
theorem flippedLevel : (120 + 5 : Int) = 25 * 5 := by decide
-- Pati–Salam: Y=T3R+(B-L)/2, k=1+2/3.
theorem psLevel : (3 + 2 : Int) = 5 := by decide

-- Minimal flipped family, including the SU(5) representation dimensions.
theorem flippedAnomalies :
    (3 * 1 + 1 * (-3) : Int) = 0 ∧
    (10 * 1 + 5 * (-3) + 5 : Int) = 0 ∧
    (10 * 1^3 + 5 * (-3)^3 + 5^3 : Int) = 0 := by decide

-- Integer 3(B-L) charges of colorless neutral singlets in the stated BHOP class.
theorem bhopBreaking :
    ((-3 : Int) % 2 = 1) ∧ ((3 : Int) % 2 = 1) := by decide

-- Odd matter and even Higgs: three-matter RPV forbidden, four-matter QQQL allowed.
theorem parityCharges :
    (1 + 1 + 1) % 2 = 1 ∧ (1 + 1 + 1 + 1) % 2 = 0 := by decide

-- Rank lattice example, in covering-space convention.
theorem dp5Capacity : (20 + 68 : Int) / 2 + (8 - 4) - 8 = 40 := by decide

#print axioms splitB
#print axioms flippedLevel
#print axioms psLevel
#print axioms flippedAnomalies
#print axioms bhopBreaking
#print axioms parityCharges
#print axioms dp5Capacity
