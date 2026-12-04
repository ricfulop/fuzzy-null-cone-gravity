import Init

namespace Track23B

-- BEGIN INPUT
def basis : List Nat := [18446744073709551615, 255, 17298321770687692995, 1085363112162422988, 72053196041752560, 13619162367211506176, 15037796249833328896, 567730647092241408, 7660904167263698688]
def phases : List (List Nat) := [[1, 0, 1, 1, 0, 0, 1, 0, 1], [0, 0, 1, 1, 0, 0, 0, 1, 1], [1, 0, 1, 1, 1, 1, 0, 0, 1], [1, 0, 1, 1, 1, 1, 1, 0, 0], [0, 1, 1, 1, 0, 0, 1, 1, 0], [0, 0, 1, 1, 1, 1, 1, 0, 0], [1, 0, 0, 0, 1, 1, 0, 0, 0], [0, 1, 1, 0, 1, 0, 0, 1, 1], [1, 1, 0, 1, 1, 0, 0, 1, 1]]
def leftMask : Nat := 1048575
def rightMask : Nat := 18446744073708503040
def qqql : List (List Int) := [[-1, -1, 1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], [-1, 1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], [1, -1, -1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1], [1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1]]
def uude : List (List Int) := [[-1, 1, 1, -1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1], [1, -1, 1, -1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1], [1, 1, -1, 1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], [-1, -1, -1, 1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]]
def vevs : List (List Int) := [[-1, -1, -1, -1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1], [-1, -1, -1, -1, 1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0], [-1, -1, -1, -1, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0], [-1, -1, -1, -1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0], [-1, -1, -1, -1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0], [-1, -1, -1, -1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], [0, 0, 0, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, -2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, -2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, -2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, -2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 2, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [1, 1, 1, 1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1], [1, 1, 1, 1, -1, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0], [1, 1, 1, 1, -1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0], [1, 1, 1, 1, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0], [1, 1, 1, 1, -1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0], [1, 1, 1, 1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]]
-- END INPUT
set_option maxHeartbeats 0
set_option maxRecDepth 20000

def pop (x : Nat) : Nat := (List.range 64).countP x.testBit

def dot2 (a b : Nat) : Int :=
  Int.ofNat (pop (a &&& b &&& leftMask)) - Int.ofNat (pop (a &&& b &&& rightMask))

def inds := List.range 9

def basisCongruences : Bool := inds.all fun i =>
  let a := basis[i]!
  (dot2 a a % 8 == 0) && inds.all (fun j => dot2 a basis[j]! % 4 == 0)

def quartets : Bool := inds.all fun i =>
  inds.all fun j => inds.all fun k => inds.all fun l =>
    if i ≤ j && j ≤ k && k ≤ l then
      pop (basis[i]! &&& basis[j]! &&& basis[k]! &&& basis[l]!) % 2 == 0
    else true

def ggsoRules : Bool := inds.all fun i =>
  let a := basis[i]!
  let row := phases[i]!
  (row[i]! == (1 + row[0]! + ((dot2 a a / 8) % 2).toNat) % 2) &&
  inds.all (fun j => (row[j]! + phases[j]![i]!) % 2 == ((dot2 a basis[j]! / 4) % 2).toNat)

def sector (a : Nat) : Nat :=
  inds.foldl (fun acc i => if a.testBit i then acc ^^^ basis[i]! else acc) 0

def spinExp (a : Nat) : Nat := if (sector a).testBit 6 then 1 else 0

def rowExp (a i : Nat) : Nat :=
  let composed := inds.foldl (fun v k =>
      if a.testBit k then v + phases[i]![k]! + spinExp (2^i) else v) (spinExp (2^i))
  (composed + ((dot2 (sector a) basis[i]! / 4) % 2).toNat + spinExp a) % 2

def phaseExp (a b : Nat) : Nat :=
  (inds.foldl (fun t i => if b.testBit i then t + rowExp a i else t) (spinExp a)) % 2

def sumCols (rows : List (List Int)) (width : Nat) : List Int :=
  (List.range width).map fun j => rows.foldl (fun a r => a + r[j]!) 0

def hyper12 (q : List Int) : Int := -2*(q[0]!+q[1]!+q[2]!) + 3*(q[3]!-q[4]!)

theorem basis_congruences : basisCongruences = true := by decide
theorem fourfold_overlaps : quartets = true := by decide
theorem ggso_generator_arithmetic : ggsoRules = true := by decide
theorem basis_rank : ((List.range 512).map sector).eraseDups.length = 512 := by decide
theorem family_sector_phase_controls :
    [phaseExp 4 2, phaseExp 8 2, phaseExp 16 2, phaseExp 4 480, phaseExp 8 480, phaseExp 16 480] =
    [0, 0, 1, 1, 1, 1] := by decide
theorem charge_witnesses : sumCols qqql 19 = List.replicate 19 0 ∧
    sumCols uude 19 = List.replicate 19 0 := by decide
theorem neutral_vevs : vevs.all (fun q => hyper12 q == 0) = true := by decide

#print axioms basis_congruences
#print axioms fourfold_overlaps
#print axioms ggso_generator_arithmetic
#print axioms basis_rank
#print axioms family_sector_phase_controls
#print axioms charge_witnesses
#print axioms neutral_vevs

end Track23B
