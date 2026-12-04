import Init

def determinant3 (a b c d e f g h i : Int) : Int :=
  a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

theorem rankMinor : determinant3 (-4) 4 4 4 (-4) 4 4 4 (-4) = 256 := by decide

theorem kernelSuffices (h : Int) :
    (12 * h + h * (-4) + h * (-4) + h * (-4) = 0) ∧
    (16 + (-4)*(-4) + 4*(-4) + 4*(-4) = 0) := by omega

theorem kernelNecessary (s u v w : Int)
    (h1 : 16*s-4*u+4*v+4*w=0)
    (h2 : 16*s+4*u-4*v+4*w=0)
    (h3 : 16*s+4*u+4*v-4*w=0) :
    u = -4*s ∧ v = -4*s ∧ w = -4*s := by omega

theorem coverRatio : (192 : Int) * 10 = 640 * 3 := by decide

theorem spin2Bound (x : Int) (hx : 2 < x) :
    60*x < 4*(16*x-2) := by omega

theorem spin2Boundary : (60 : Int)*2 = 4*(16*2-2) := by decide

def fw (a b c d : Int) : List Int :=
  [96*a+8*b+8*c+8*d, 16*a-4*b+4*c+4*d,
   16*a+4*b-4*c+4*d, 16*a+4*b+4*c-4*d]

theorem obstructionA : fw 0 0 (-3) 3 = [0,0,24,-24] := by decide
theorem obstructionH1 : fw 0 (-2) 0 2 = [0,16,0,-16] := by decide
theorem obstructionH2 : fw 0 (-2) 2 0 = [0,16,-16,0] := by decide
theorem orbitGauging : fw (-1) 4 4 4 = [0,0,0,0] := by decide

def orbitClasses : List (Int × Int) :=
  [(1,0),(0,1),(1,1),(-1,0),(0,-1),(-1,-1)]

theorem intersectionBound :
    orbitClasses.all (fun x =>
      orbitClasses.all (fun y => (x.1*y.2-x.2*y.1).natAbs ≤ 1)) = true := by decide

#print axioms rankMinor
#print axioms kernelSuffices
#print axioms kernelNecessary
#print axioms coverRatio
#print axioms spin2Bound
#print axioms spin2Boundary
#print axioms obstructionA
#print axioms obstructionH1
#print axioms obstructionH2
#print axioms orbitGauging
#print axioms intersectionBound
