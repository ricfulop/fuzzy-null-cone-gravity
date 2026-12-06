import Init

namespace Track26

def adjudicate (valid contour gem convergence continuation spinTwo : Bool) : Nat :=
  if !valid then 0 else
  if contour && gem then
    if convergence && continuation && spinTwo then 5 else 4
  else if contour then 2 else if gem then 3 else 1

theorem invalid : adjudicate false true true true true true = 0 := by decide
theorem hold : adjudicate true false false true true true = 1 := by decide
theorem contourOnly : adjudicate true true false true true true = 2 := by decide
theorem gemOnly : adjudicate true false true true true true = 3 := by decide
theorem preliminary : adjudicate true true true true true false = 4 := by decide
theorem linkTwoPass : adjudicate true true true true true true = 5 := by decide

theorem needsConvergence (continuation spinTwo : Bool) :
    adjudicate true true true false continuation spinTwo = 4 := rfl

theorem needsContinuation (spinTwo : Bool) :
    adjudicate true true true true false spinTwo = 4 := rfl

def adjointDim (n : Nat) : Nat := n*n-1

theorem contourDimensions :
    (10 * adjointDim 3, 10 * adjointDim 4, 10 * adjointDim 5) = (80, 150, 240) := by decide

theorem wardTargets :
    (18 * adjointDim 3, 18 * adjointDim 4, 18 * adjointDim 5) = (144, 270, 432) := by decide

theorem pfaffianDegrees :
    (8 * adjointDim 3, 8 * adjointDim 4, 8 * adjointDim 5) = (64, 120, 192) := by decide

def vertices (quartic twiceYukawa : Nat) := quartic + twiceYukawa

def edges (quartic twiceYukawa : Nat) := 2*quartic + 3*twiceYukawa/2

def planarFaces (quartic twiceYukawa : Nat) := edges quartic twiceYukawa + 2 - vertices quartic twiceYukawa

theorem pureQuarticOrderThree : planarFaces 3 0 = 5 := by decide
theorem pureYukawaOrderThree : planarFaces 0 6 = 5 := by decide
theorem mixedOrderThree : planarFaces 1 4 = 5 := by decide

end Track26
