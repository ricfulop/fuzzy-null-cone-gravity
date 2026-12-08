import Init

-- Finite arithmetic witnesses. The curved-background argument is external.
def lrCharges : List Int := [1, 1, -1, -1]
def scCharges : List Int := [-3, -3, 3, 3]
def firstChern : List Int := [-1, 0, 1, 0]
def kernel : List Int := [3, 1, 0, 0, 0, 0, 0, 1]
def wilsonShift : Int := -1
def smCenters : List Int := [6, -6, 0, 0, 6, 0]
def quarkY : List Int := [1, 1, -4, 2]
def leptonY : List Int := [-3, -3, 6, 0]
def families : Int := 3
def leptonNoSinglet : List Int := [1, 1, 2]
def probeSign : Int := -1

theorem cancelLift : lrCharges.sum = 0 ∧ (lrCharges.map fun x => x*x*x).sum = 0 := by decide

theorem cancelSpinC :
    ((lrCharges.zip scCharges).map fun (l, s) => l*s*s).sum = 0 ∧
    ((lrCharges.zip scCharges).map fun (l, s) => l*l*s).sum = 0 ∧
    ((((lrCharges.zip scCharges).map fun (l, s) => l*s).zip firstChern).map
      fun (ls, b) => ls*b).sum = 0 := by decide

theorem weakTrace :
    (firstChern.zip lrCharges).map (fun (b, l) => b*l) = [-1, 0, -1, 0] := by decide

theorem gramRow :
    kernel = ((List.range 8).map fun j =>
      ((if j == 0 then 2 else if j == 1 || j == 7 then 1 else 0) : Int) +
      (if j == 0 then 1 else 0)) := by decide

theorem gaussMove :
    ((3 + 1 + wilsonShift : Int) % 8 = 3) ∧
    (3 + wilsonShift - 3) % 8 = 7 := by decide

theorem everyQuotient :
    smCenters.map (fun c => c % 1) = [0, 0, 0, 0, 0, 0] ∧
    smCenters.map (fun c => c % 2) = [0, 0, 0, 0, 0, 0] ∧
    smCenters.map (fun c => c % 3) = [0, 0, 0, 0, 0, 0] ∧
    smCenters.map (fun c => c % 6) = [0, 0, 0, 0, 0, 0] := by decide

theorem quarticCharges : quarkY.sum = 0 ∧ leptonY.sum = 0 ∧ lrCharges.sum % 3 = 0 := by decide

theorem lensNegativeControl :
    ((leptonNoSinglet.map fun x => families*x*x*x).sum % 9 = 3) ∧
    (families * (-1 : Int)) % 3 = 0 := by decide

theorem compositeZero :
    (1 : Int) * probeSign + 1 = 0 ∧ probeSign * probeSign = 1 := by decide

#print axioms cancelLift
#print axioms cancelSpinC
#print axioms weakTrace
#print axioms gramRow
#print axioms gaussMove
#print axioms everyQuotient
#print axioms quarticCharges
#print axioms lensNegativeControl
#print axioms compositeZero
