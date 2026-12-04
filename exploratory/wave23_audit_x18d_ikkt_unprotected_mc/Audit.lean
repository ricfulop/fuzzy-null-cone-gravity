import Init

def saddleTrace (n : Rat) (omega : Rat) : Rat :=
  (3 * omega / 8)^2 * n * (n^2 - 1) / 12

theorem su3Saddle : saddleTrace 3 8 = 18 ∧ saddleTrace 3 (21/5) = 3969/800 ∧
    saddleTrace 3 2 = 9/8 := by decide +kernel

theorem su4Saddle : saddleTrace 4 8 = 45 ∧ saddleTrace 4 (21/5) = 3969/320 := by decide +kernel

theorem mixedSaddle : saddleTrace 2 8 = 9/2 ∧ saddleTrace 3 8 = 4 * saddleTrace 2 8 := by decide +kernel

theorem transverseSpinSum :
    (3 : Rat) / ((3/8)^2 * 2 + 1/32) + 5 / ((3/8)^2 * 6 + 1/32) = 536/35 := by decide +kernel

theorem compareLongitudinalDecomposition :
    (6032 : Rat)/945 + 1688/189 = 536/35 := by decide +kernel

theorem wardFactors :
    (18 : Rat) * (3^2-1) = 144 ∧ (144 : Rat)/4 = 36 ∧ (3 : Rat)/32/4 = 3/128 := by decide +kernel

#print axioms su3Saddle
#print axioms su4Saddle
#print axioms mixedSaddle
#print axioms transverseSpinSum
#print axioms compareLongitudinalDecomposition
#print axioms wardFactors
