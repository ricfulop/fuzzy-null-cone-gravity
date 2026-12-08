import Init

namespace Wave47

theorem wallSlope : (1 / 25 : Rat) / (1 / 19500) = 780 := by decide +kernel

theorem strictSlot : (2 : Nat) + 2 ≠ 6 + 2 := by decide +kernel

theorem scalarFermionVectorWeights :
    ((4 + 3 * 48 + 12 * 12 : Rat) / 120, (3 * 48 : Rat) / 120) =
      (73 / 30, 6 / 5) := by decide +kernel

theorem tensorCount : 2 * 48 * 48 = 4608 := by decide +kernel

theorem balancedCurrentCharge (a b : Int) : a + (-a) + b + (-b) = 0 := by omega

theorem elasticCurrentCharge (a b : Int) : a + b + (-a) + (-b) = 0 := by omega

theorem forbiddenOperators :
    ((3 + 0 : Int), (1 + 0 : Int), (-1 - 1 - 1 : Int), (-1 : Int)) =
      (3, 1, -3, -1) := by decide +kernel

theorem leadingBlockPhase :
    ((1 : Rat) * 1 * 1 + 2 * (1) * (-1) * (-1) - 1 - 1 - 1,
      (1 : Rat) * 1 * 1 + 2 * (1) * (-1) * (1) - 1 - 1 - 1) =
      (0, -4) := by decide +kernel

-- A real entry stores a + b*sqrt(3) as (a,b). This proves signed outer-product
-- entries directly. It uses no approximation to sqrt(3).
abbrev S3 := Int × Int
def multiply (x y : S3) : S3 :=
  (x.1*y.1 + 3*x.2*y.2, x.1*y.2 + x.2*y.1)
def negative (x : S3) : S3 := (-x.1,-x.2)
def outer (x y : S3) : S3 := negative (multiply x y)
def scalarV : S3 := (1,0)
def fermionV : S3 := (0,-1)
def vectorV : S3 := (0,2)

theorem annihilationDiagonals :
    (outer scalarV scalarV, outer fermionV fermionV, outer vectorV vectorV) =
      ((-1,0),(-3,0),(-12,0)) := by decide +kernel

theorem annihilationOffDiagonals :
    (outer scalarV fermionV, outer scalarV vectorV, outer fermionV vectorV) =
      ((0,1),(0,-2),(6,0)) := by decide +kernel

theorem annihilationCycle :
    multiply (multiply (outer scalarV fermionV) (outer fermionV vectorV))
      (outer vectorV scalarV) = (-36,0) := by decide +kernel

theorem residueNormalization :
    [(1 / (1*2) : Rat), 1/(2*6), 1/(6*24), 1/(24*120)] =
      [1/2, 1/12, 1/144, 1/2880] := by decide +kernel

theorem residueNormalizationSquared :
    [(1 / (2*2) : Rat), 1/(6*6), 1/(24*24), 1/(120*120)] =
      [1/4, 1/36, 1/576, 1/14400] := by decide +kernel

theorem coveredIR : (1 : Nat) < 4 ∧ 4 < 5 := by decide +kernel

end Wave47
