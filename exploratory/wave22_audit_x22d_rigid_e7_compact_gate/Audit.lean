import Init

namespace X22D

abbrev Row := Int × Int × Int

def pairs (xs : List α) : List (α × α) :=
  match xs with
  | [] => []
  | x :: ys => ys.map (fun y => (x,y)) ++ pairs ys

def triples (xs : List α) : List (α × α × α) :=
  match xs with
  | [] => []
  | x :: ys => (pairs ys).map (fun (y,z) => (x,y,z)) ++ triples ys

def minorsTwo (x y : Row) : List Int :=
  [x.1*y.2.1-x.2.1*y.1, x.1*y.2.2-x.2.2*y.1, x.2.1*y.2.2-x.2.2*y.2.1]

def det (x y z : Row) : Int :=
  x.1*(y.2.1*z.2.2-y.2.2*z.2.1)
  - x.2.1*(y.1*z.2.2-y.2.2*z.1)
  + x.2.2*(y.1*z.2.1-y.2.1*z.1)

def gcdAbs (xs : List Int) : Nat :=
  xs.foldl (fun d x => Nat.gcd d x.natAbs) 0

def divisors (rows : List Row) : Nat × Nat × Nat :=
  (gcdAbs (rows.flatMap (fun (i,j,k) => [i,j,k])),
   gcdAbs ((pairs rows).flatMap (fun (x,y) => minorsTwo x y)),
   gcdAbs ((triples rows).map (fun (x,y,z) => det x y z)))

def rowsP : List Row := [(3,-6,6),(-4,3,0),(-5,5,2),(6,-5,-2)]
def rowsB : List Row := [(1,-4,2),(3,1,-9),(6,-5,-1),(-6,4,4)]
def rowsC : List Row := [(1,-2,-2),(3,-8,9),(6,-6,1),(-6,8,-4)]

theorem smithP : divisors rowsP = (1,1,6) := by decide
theorem smithB : divisors rowsB = (1,1,4) := by decide
theorem smithC : divisors rowsC = (1,1,4) := by decide

def charge (c x : Row) : Int :=
  c.1*x.1 + c.2.1*x.2.1 + c.2.2*x.2.2

def annihilates (c : Row) (m : Int) (rows : List Row) : Bool :=
  rows.all (fun x => charge c x % m == 0)

theorem chars : (annihilates (0,2,1) 6 rowsP &&
    annihilates (2,1,3) 4 rowsB && annihilates (2,1,2) 4 rowsC) = true := by decide

def blocks : List Int := [-4,3,4,0]
def permutedBlocks : List Int := [0,-4,3,4]

def excess (xs : List Int) : Nat :=
  (xs.map Int.natAbs).sum - xs.sum.natAbs

theorem exotics : 5 * excess blocks = 40 ∧ excess permutedBlocks = 8 := by decide
theorem rpvAfterBreaking : ([2,2,2,2] : List Nat).map (· % 2) = [0,0,0,0] := by decide
def euler (a b c d e : Int) : Int := 6*(2*a + 60*b - 135*c + 100*d - 24*e)
def halfSquares : List Int := [32,45,45]

theorem chi : euler 24 (-16) (-20) (-20) (-17) = 1176 := by decide
theorem d3 : halfSquares.map (fun g => 1176/24 - g - 4) = [13,0,0] := by decide

end X22D
