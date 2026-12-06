import Init

def f33 (s t u : Rat) : Rat := -(s*s+t*t+u*u)/120
def f34 (s t u : Rat) : Rat := (s*s+t*t+u*u)/(360*(s*t*u)^2)

theorem f33Crossing : f33 5 (-15) 10 = -35/12 ∧ f33 5 (-15) 10 = f33 10 5 (-15) := by decide +kernel
theorem f34Crossing : f34 5 (-15) 10 = 7/4050000 ∧ f34 5 (-15) 10 = f34 10 5 (-15) := by decide +kernel

def loopEnd (q : Rat) : Rat := -(1/(180*q^3))/(q/2)-(1/(180*q^2))/(q/2)^2
def treeEnd (q : Rat) : Rat := 2/q^3

theorem loopResiduesCancel :
    f34 (1/8) (-1/4) (1/8) + 2*loopEnd (1/4) = 0 ∧
    f34 (1/32) (-1/16) (1/32) + 2*loopEnd (1/16) = 0 := by decide +kernel

theorem treeResiduesCancel :
    (1:Rat)/((1/8)*(-1/4)*(1/8)) + 2*treeEnd (1/4) = 0 ∧
    (1:Rat)/((1/32)*(-1/16)*(1/32)) + 2*treeEnd (1/16) = 0 := by decide +kernel

def determinant (a b c d : Rat) : Rat := a*d-b*c
theorem rankOne : (2:Rat) ≠ 0 ∧ determinant 0 2 0 0 = 0 := by decide +kernel

inductive C5 where
  | invalid | undecided | pass
  deriving DecidableEq

def classify (encodings : Nat) (l : Rat) (verified fits : Bool) : C5 :=
  if encodings != 1 || decide (l < -10) || decide (l > -42587/10000) then .invalid
  else if verified && fits then .pass
  else .undecided

theorem contradictoryCutoffs : classify 2 (-6) true true = .invalid := by decide +kernel
theorem belowWindow : classify 1 (-11) true true = .invalid := by decide +kernel
theorem bareKeyhole : classify 1 (-6) false true = .undecided := by decide +kernel

inductive Grade where
  | certified | conditional | obstructed
  deriving DecidableEq, BEq

inductive Link1 where
  | pass | conditional | fail
  deriving DecidableEq

def link1 (grades : List Grade) (verifiedRoles : Nat) : Link1 :=
  if grades.contains .obstructed then .fail
  else if grades.length == 7 && grades.all (· == .certified) && verifiedRoles == 6 then .pass
  else .conditional

theorem linkNeedsArtifacts : link1 (List.replicate 7 .certified) 0 = .conditional := by decide
theorem linkPassReachable : link1 (List.replicate 7 .certified) 6 = .pass := by decide
theorem linkGradeFlip : link1 (.conditional :: List.replicate 6 .certified) 6 = .conditional := by decide

#print axioms f33Crossing
#print axioms f34Crossing
#print axioms loopResiduesCancel
#print axioms treeResiduesCancel
#print axioms rankOne
#print axioms contradictoryCutoffs
#print axioms belowWindow
#print axioms bareKeyhole
#print axioms linkNeedsArtifacts
#print axioms linkPassReachable
#print axioms linkGradeFlip
