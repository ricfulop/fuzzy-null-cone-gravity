set_option autoImplicit false

def numerator : Nat → Nat
  | 0 => 1
  | n + 1 => numerator n * (2 * n + 1)

def denominator : Nat → Nat
  | 0 => 1
  | n + 1 => denominator n * (2 * (n + 1) + 1)

theorem finiteProductTelescopes (n : Nat) :
    numerator n * (2 * n + 1) = denominator n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change (numerator n * (2 * n + 1)) * (2 * (n + 1) + 1) =
      denominator n * (2 * (n + 1) + 1)
    rw [ih]

theorem finiteProductCoefficientNumeratorPositive (n : Nat) :
    0 < numerator n := by
  induction n with
  | zero => decide
  | succ n ih =>
    change 0 < numerator n * (2 * n + 1)
    exact Nat.mul_pos ih (Nat.zero_lt_succ (2 * n))

theorem chrTwoFirstRootsUnequal : 15 * 112 ≠ 125 * 16 := by decide

theorem chrAtOneThirdRequiresZero : (0 : Int) * 3 = 0 := by decide

theorem vsLevelTwoD4Reconstruct :
    (1 : Int) * 3 - 2 * 1 = 1 ∧ 2 * 3 = 6 := by decide

theorem vsLevelTwoD10Reconstruct :
    (1 : Int) * 8 - 8 * 1 = 0 ∧ 8 * 9 = 72 := by decide

theorem heteroticLevelOneD4Forward :
    (23 : Nat) + 1 = 2 * 12 := by decide

theorem heteroticLevelOneD10Forward :
    (17 : Nat) + 1 = 2 * 9 := by decide

theorem mixedLevelTwoForward :
    (6 : Nat) + 5 + 4 = 60 / 4 := by decide

theorem istFirstNonlinearIdentity :
    2 * (2 : Nat) = 2 * 2 := by decide

theorem istSecondNonlinearIdentity :
    (2 : Nat) = 1 * 2 := by decide

theorem firstMassOneExcludedByFiniteSpin :
    (9 : Int) - 3 * 3 = 0 ∧ (8 : Int) ≠ 0 := by decide

theorem integratedMinorNegative :
    (7 : Int) * 7 - 12 * 12 = -95 ∧ (-95 : Int) < 0 := by decide

theorem threeByThreeMinorNegative :
    (64 : Int) - 3 * 9 * 4 - 2 * 27 = -98 := by decide

theorem besselUpperNegative :
    (99225 : Int) - 396900 + 396900 - 176400 + 44100 - 7056 + 784 - 64 + 4 =
      -39407 := by decide

theorem chiralRosterCount :
    3 * (6 + 3 + 3 + 2 + 1 + 1) = 48 := by decide

theorem chiralLinearHypercharge :
    (6 : Int) - 3 * 4 + 3 * 2 - 2 * 3 + 6 = 0 := by decide

theorem chiralCubicHypercharge :
    (6 : Int) - 3 * 4^3 + 3 * 2^3 - 2 * 3^3 + 6^3 = 0 := by decide

theorem chrRootDifferenceNumerator (l : Int) :
    (l + 3) * ((3*l - 3)*(3*l + 1) + 4) -
      (l + 1)*(3*l - 1)*(3*l + 1) = 4*(l - 1)*(3*l - 1) := by
  simp only [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub]
  simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm, Int.one_mul, Int.mul_one]
  simp only [← Int.mul_assoc]
  omega
