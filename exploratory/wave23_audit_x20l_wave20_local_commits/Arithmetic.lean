def corners : List Nat := [1, 3, 8, 10]
def tops : List (Nat × Nat) :=
  (List.range 4).flatMap fun i => (List.range 4).map fun j => (i,j)

def oneCut : List ((Nat × Nat) × Nat) :=
  tops.flatMap fun t => corners.map fun a => (t,a)

def twoCut : List ((Nat × Nat) × Nat × Nat) :=
  tops.flatMap fun t => corners.flatMap fun a =>
    (corners.filter (fun b => a < b)).map fun b => (t,a,b)

theorem deletionCounts : oneCut.length = 64 ∧ twoCut.length = 96 := by decide

theorem equalityOrbitCounts : 8 * 1 = 8 ∧ 8 * 4 = 32 := by decide

theorem c04Udd (nA nB : Nat) (h : nA + nB = 3) (n : Int)
    (downB : nB = 0 ∨ -1 % n = 0 ∨ -2 % n = 0)
    (nlarge : 2 ≤ n) :
    2 ≤ nA ∨ (2 ≤ nB ∧ -2 % n = 0) := by
  have notOne : (-1 : Int) % n ≠ 0 := by
    intro hmod
    have hdvd : n ∣ (1 : Int) := by
      have hdvdNeg : n ∣ (-1 : Int) := Int.dvd_of_emod_eq_zero hmod
      simpa using Int.dvd_neg.mpr hdvdNeg
    have nle := Int.le_of_dvd (by decide : (0 : Int) < 1) hdvd
    omega
  omega

theorem hitBasesShift : (-12 : Int) * 5 = -2 * 30 := by decide
theorem p3Shift : (-12 : Int) * 16 = -3 * 64 := by decide

theorem hitBasesObstruction (z : Int) : 30 * z ≠ -12 := by omega
theorem p3Obstruction (z : Int) : 64 * z ≠ -12 := by omega

theorem hitBasesTadpole : (27 : Int) * 5 - 3 = 132 := by decide
theorem p3Tadpole : (44 : Int) * 32 - 9 = 1399 := by decide

#print axioms deletionCounts
#print axioms equalityOrbitCounts
#print axioms c04Udd
#print axioms hitBasesShift
#print axioms p3Shift
#print axioms hitBasesObstruction
#print axioms p3Obstruction
#print axioms hitBasesTadpole
#print axioms p3Tadpole
