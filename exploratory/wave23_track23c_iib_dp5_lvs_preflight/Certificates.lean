import Init

namespace Wave23C

abbrev Poly := List (Int × List Nat)

def exponentVectors : Nat → Nat → List (List Nat)
  | 0, d => if d == 0 then [[]] else []
  | r+1, d => (List.range (d+1)).flatMap fun k =>
      (exponentVectors r (d-k)).map fun tail => k :: tail

def times (p q : Poly) : Poly :=
  p.flatMap fun (a,e) => q.map fun (b,f) => (a*b, List.zipWith Nat.add e f)

def scaled (k : Int) (p : Poly) : Poly := p.map fun (a,e) => (k*a,e)

def linear (coeffs : List Int) : Poly :=
  (coeffs.zip ((List.range 4).map fun j => (List.range 4).map fun i => if i == j then 1 else 0)).filter
    fun (k,_) => k != 0

def monomialProduct (ps : List Poly) : Poly :=
  ps.foldl times [(1,[0,0,0,0])]

-- Certificate data generated from the independently reconstructed SR presentation.
-- BEGIN GENERATED
def ambientValues : List (List Nat × Int) := [
  ([0, 0, 0, 5], 1),
  ([0, 0, 1, 4], 0),
  ([0, 0, 2, 3], 0),
  ([0, 0, 3, 2], 0),
  ([0, 0, 4, 1], 0),
  ([0, 0, 5, 0], 17),
  ([0, 1, 0, 4], 0),
  ([0, 1, 1, 3], 0),
  ([0, 1, 2, 2], 0),
  ([0, 1, 3, 1], 0),
  ([0, 1, 4, 0], 0),
  ([0, 2, 0, 3], 0),
  ([0, 2, 1, 2], 0),
  ([0, 2, 2, 1], 0),
  ([0, 2, 3, 0], 0),
  ([0, 3, 0, 2], 0),
  ([0, 3, 1, 1], 0),
  ([0, 3, 2, 0], 0),
  ([0, 4, 0, 1], 0),
  ([0, 4, 1, 0], 0),
  ([0, 5, 0, 0], 1),
  ([1, 0, 0, 4], -1),
  ([1, 0, 1, 3], 0),
  ([1, 0, 2, 2], 0),
  ([1, 0, 3, 1], 0),
  ([1, 0, 4, 0], -5),
  ([1, 1, 0, 3], 0),
  ([1, 1, 1, 2], 0),
  ([1, 1, 2, 1], 0),
  ([1, 1, 3, 0], 0),
  ([1, 2, 0, 2], 0),
  ([1, 2, 1, 1], 0),
  ([1, 2, 2, 0], 0),
  ([1, 3, 0, 1], 0),
  ([1, 3, 1, 0], 0),
  ([1, 4, 0, 0], -1),
  ([2, 0, 0, 3], 1),
  ([2, 0, 1, 2], 0),
  ([2, 0, 2, 1], 0),
  ([2, 0, 3, 0], 1),
  ([2, 1, 0, 2], 0),
  ([2, 1, 1, 1], 0),
  ([2, 1, 2, 0], 0),
  ([2, 2, 0, 1], 0),
  ([2, 2, 1, 0], 0),
  ([2, 3, 0, 0], 1),
  ([3, 0, 0, 2], -1),
  ([3, 0, 1, 1], 0),
  ([3, 0, 2, 0], 0),
  ([3, 1, 0, 1], 0),
  ([3, 1, 1, 0], 0),
  ([3, 2, 0, 0], -1),
  ([4, 0, 0, 1], 1),
  ([4, 0, 1, 0], 0),
  ([4, 1, 0, 0], 1),
  ([5, 0, 0, 0], -2)]

def cones : List (List Nat) := [[0, 1, 4, 5, 6], [0, 1, 4, 5, 7], [0, 1, 4, 6, 7], [0, 1, 5, 6, 7], [0, 2, 4, 5, 6], [0, 2, 4, 5, 8], [0, 2, 4, 6, 7], [0, 2, 4, 7, 8], [0, 2, 5, 6, 7], [0, 2, 5, 7, 8], [0, 3, 4, 5, 7], [0, 3, 4, 5, 8], [0, 3, 4, 7, 8], [0, 3, 5, 7, 8], [1, 4, 5, 6, 7], [2, 4, 5, 6, 8], [2, 4, 6, 7, 8], [2, 5, 6, 7, 8], [3, 4, 5, 7, 8], [4, 5, 6, 7, 8]]

def sr : List (List Nat) := [[1, 2], [1, 3], [1, 8], [2, 3], [3, 6], [0, 6, 8], [2, 4, 5, 7], [0, 4, 5, 6, 7], [0, 4, 5, 7, 8]]

def weights : List (List Int) := [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [2, 1, 1, 1], [2, 1, 1, 1], [1, 0, 0, 1], [1, 0, 1, 0], [1, 1, 0, 0]]

def equationWeight : List Int := [4, 2, 2, 2]
-- END GENERATED

def divisors : List Poly := weights.map linear
def divisor (i : Nat) : Poly := divisors[i]!
def eqClass : Poly := linear equationWeight
def integrateAmbient (p : Poly) : Int :=
  (p.map fun (a,e) => a * (((ambientValues.find? fun x => x.1 == e).getD ([],0)).2)).sum

def integrateCY (p : Poly) : Int := integrateAmbient (times (times eqClass eqClass) p)

def ambientChecks : Bool :=
  cones.all (fun c => integrateAmbient (monomialProduct (c.map divisor)) == 1) &&
  sr.all (fun s => (exponentVectors 4 (5-s.length)).all fun e =>
    integrateAmbient (times [(1,e)] (monomialProduct (s.map divisor))) == 0)

set_option maxRecDepth 40000
set_option maxHeartbeats 1500000

theorem chowFunctionalChecks : ambientChecks = true := by decide

def basis : List Poly := [linear [1,1,1,1], divisor 1, divisor 2, divisor 3]
def dbasis (i : Nat) : Poly := basis[i]!

def ambientPairs : List (Nat × Nat) :=
  (List.range 9).flatMap fun i => ((List.range 9).filter (i < ·)).map (i, ·)

def pairC2 (p : Poly) : Int :=
  (ambientPairs.map fun (i,j) => integrateCY (monomialProduct [divisor i, divisor j, p])).sum -
    integrateCY (monomialProduct [eqClass, eqClass, p])

def triple (i j k : Nat) : Int :=
  integrateCY (monomialProduct [dbasis i, dbasis j, dbasis k])

def cubicChecks : Bool :=
  (List.range 4).all fun i => (List.range 4).all fun j => (List.range 4).all fun k =>
    triple i j k == if i == j && j == k then 4 else 0

theorem tripleIntersectionChecks : cubicChecks = true := by decide

theorem c2Pairings : (basis.map pairC2) = [40,4,4,4] := by decide

def cube (p : Poly) : Int := integrateCY (monomialProduct [p,p,p])
def surfaceEuler (p : Poly) : Int := cube p + pairC2 p
def chiHol (p : Poly) : Int := (surfaceEuler p + cube p) / 12
def dpH11 (p : Poly) : Int := surfaceEuler p - 2

theorem delPezzoNumericalChecks :
    ([1,2,3].map fun i => (cube (dbasis i), chiHol (dbasis i), dpH11 (dbasis i))) =
    [(4,1,6),(4,1,6),(4,1,6)] := by decide

def o7 : Poly := divisor 4
def twiceFlux : Poly := linear [1,0,1,1]
def fourFluxSquare : Int := integrateCY (monomialProduct [o7,twiceFlux,twiceFlux])
def hiddenChargeTimes24 : Int := -4*surfaceEuler o7-8*surfaceEuler o7-24*fourFluxSquare
def twiceLocalD3 : Int :=
  (List.zipWith Int.mul [12,8,13,7,12,8,7,13] [0,0,-1,-1,0,2,1,1]).sum

theorem coveringTadpoleChecks :
    (cube o7, surfaceEuler o7, fourFluxSquare, hiddenChargeTimes24 / 24,
      twiceLocalD3 / 2, -hiddenChargeTimes24 / 24 - twiceLocalD3 / 2) =
    (20,88,4,-48,8,40) := by decide

#print axioms chowFunctionalChecks
#print axioms tripleIntersectionChecks
#print axioms c2Pairings
#print axioms delPezzoNumericalChecks
#print axioms coveringTadpoleChecks

end Wave23C
