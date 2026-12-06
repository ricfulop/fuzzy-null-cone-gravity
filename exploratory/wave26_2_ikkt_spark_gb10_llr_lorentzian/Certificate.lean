import Init

namespace Wave26Link2

def finitePilot (kernel refinement density signedCorrelator : Bool) : Bool :=
  kernel && refinement && density && signedCorrelator

theorem finiteReachable : finitePilot true true true true = true := by decide
theorem kernelRequired : finitePilot false true true true = false := by decide
theorem refinementRequired : finitePilot true false true true = false := by decide
theorem densityRequired : finitePilot true true false true = false := by decide
theorem signedCorrelatorRequired : finitePilot true true true false = false := by decide

def adjointDimension (n : Nat) := n*n - 1
def fermionDimension (n : Nat) := 16 * adjointDimension n
def pfDegree (n : Nat) := fermionDimension n / 2

theorem sizes : [3, 4, 5, 6, 8].map fermionDimension = [128, 240, 384, 560, 1008] := by
  decide

theorem pfDegrees : [4, 5].map pfDegree = [120, 192] := by decide

theorem pairedSteps {steps : Nat} : (2*steps) * 2 = (4*steps) * 1 := by omega

def diagonal (a trace : Int) := 3*a - trace

theorem traceZero (a b c : Int) :
    diagonal a (a+b+c) + diagonal b (a+b+c) + diagonal c (a+b+c) = 0 := by
  simp only [diagonal]
  omega

theorem isotropicShift (a b c shift : Int) :
    diagonal (a+shift) ((a+shift)+(b+shift)+(c+shift)) = diagonal a (a+b+c) := by
  simp only [diagonal]
  omega

def minkowskiPairSum (space time : Int) := space - time

theorem spatialOnly (space : Int) : minkowskiPairSum space 0 = space := by
  simp [minkowskiPairSum]

theorem temporalOnly (temporal : Int) : minkowskiPairSum 0 temporal = -temporal := by
  simp [minkowskiPairSum]

theorem samePairCancels (pair : Int) : minkowskiPairSum pair pair = 0 := by
  simp [minkowskiPairSum]

end Wave26Link2
