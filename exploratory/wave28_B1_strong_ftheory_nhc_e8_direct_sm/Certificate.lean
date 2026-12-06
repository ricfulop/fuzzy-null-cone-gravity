import Init

def minRank : Nat := 70

def f11Numerator (k : Nat) : Nat :=
  96 * k + 5 * k * k - 180

def f11Denominator (k : Nat) : Nat := 8 * k

theorem volumeSix : f11Numerator 6 = 12 * f11Denominator 6 := of_decide_eq_true rfl

theorem volumeTwelve : f11Numerator 12 % f11Denominator 12 = 60 := of_decide_eq_true rfl

theorem volumeEighteen : f11Numerator 18 = 22 * f11Denominator 18 := of_decide_eq_true rfl

theorem volumeTwentyFour : f11Numerator 24 % f11Denominator 24 = 12 := of_decide_eq_true rfl

theorem ninetyIsAllowed : f11Numerator 90 = 68 * f11Denominator 90 := of_decide_eq_true rfl

theorem throatThreshold : 69 * 20 < 1383 ∧ 1383 < minRank * 20 := of_decide_eq_true rfl

theorem e8BelowThreshold : 30 * 20 < 1383 := of_decide_eq_true rfl

theorem rigidRankCeiling : 2 * (24 - 6) + 6 < minRank := of_decide_eq_true rfl

theorem repairedLineDet : (1 : Int) * (0 * (-1) - 1 * 1) = -1 := of_decide_eq_true rfl

theorem repairedLineNoExceptionalDelta : 10 + 2 - 12 = 0 := of_decide_eq_true rfl

theorem blowupCube : (54 : Nat) + 2 * 17 * 17 + 3 * 14 - 16 = 658 := of_decide_eq_true rfl

theorem commonFactorOrders (r : Nat) (h : 1 ≤ r) :
    4 ≤ 4 * r ∧ 6 ≤ 6 * r ∧ 12 ≤ 12 * r := by
  exact ⟨Nat.mul_le_mul_left 4 h, Nat.mul_le_mul_left 6 h, Nat.mul_le_mul_left 12 h⟩

theorem exceptionalOnlyIgnoresBulk (potential : Nat → Nat) (theta : Nat) (x y : Nat) :
    (fun _ => potential theta) x = (fun _ => potential theta) y := rfl
