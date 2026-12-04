import Init

namespace Track22A

abbrev Char3 := Nat × Nat

def inv (c : Char3) : Char3 := ((3 - c.1) % 3, (3 - c.2) % 3)

def mul (a b : Char3) : Char3 := ((a.1 + b.1) % 3, (a.2 + b.2) % 3)

def allChars : List Char3 :=
  [(0,0), (0,1), (0,2), (1,0), (1,1), (1,2), (2,0), (2,1), (2,2)]

def count (r : List Char3) (c : Char3) : Nat := (r.filter (· == c)).length

def projected (r action : List Char3) : List Nat := action.map (fun c => count r (inv c))

def w1Length : Int := 3
def w2Length : Int := 6
def coverDegree : Int := 9
def chiCover : Int := -3 * (w1Length + w2Length)

theorem index_counts : (2 * chiCover, chiCover, -chiCover / coverDegree) = (-54,-27,3) := by decide

def visibleC2 : Int × Int × Int := (w1Length - 2, w2Length - 2, 4)

def remainderC2 : Int × Int × Int :=
  let (c1,c2,c12) := visibleC2
  (12 - c1, 12 - c2, -c12)

def pairAtDivisors (a : Int × Int × Int) : Int × Int × Int :=
  let (u,v,w) := a
  (3*v + 3*w, 3*u + 3*w, 9*w)

theorem anomaly_c2_counts :
    remainderC2 = (11,8,-4) ∧ pairAtDivisors remainderC2 = (12,21,-36) := by decide

theorem anomaly_line_and_brane :
    (11+1+18, 8+4+36, (-4 : Int)+4) = (30,48,0) ∧
    pairAtDivisors (30,48,0) = (9*16,9*10,0) := by decide

def vModule : List Char3 := allChars ++ allChars ++ allChars
def vDual : List Char3 := []
def wedgeBase : List Char3 := [(0,1),(0,2),(2,1)]
def wedgeFibre : List Char3 := [(1,2)]
def wedgeModule := wedgeBase ++ wedgeFibre

theorem extension_and_end_blocks :
    3 * 6 / 9 = (2 : Nat) ∧ 9 * 6 / 9 = (6 : Nat) ∧
    (4 * 3 - 3, 4 * 6 - 3) = ((9 : Nat),(21 : Nat)) ∧
    ([1,3,3,2,2,3,2,3,2] : List Nat).foldl (· + ·) 0 = 21 := by decide

theorem cohomology_multiplicities :
    allChars.map (count vModule) = [3,3,3,3,3,3,3,3,3] ∧
    allChars.map (count vDual) = [0,0,0,0,0,0,0,0,0] ∧
    allChars.map (count wedgeModule) = [0,1,1,0,0,1,0,1,0] := by decide

def printedSpinor : List Char3 := [(1,2),(2,2),(2,0),(0,0),(0,2),(0,1)]
def printedTriplet : Char3 := (2,2)
def printedVector : List Char3 := [(0,2),(0,1),printedTriplet,inv printedTriplet]
def requiredTriplet : Char3 := inv (mul (1,2) (1,2))
def spinorRetainedVector : List Char3 := [(0,2),(0,1),requiredTriplet,inv requiredTriplet]
def vectorRetainedSpinor : List Char3 := [(2,2),(1,2),(1,0),(0,0),(0,2),(0,1)]

theorem common_lift_obstruction :
    mul (mul (1,2) (1,2)) printedTriplet = (1,0) ∧ requiredTriplet = (1,2) := by decide

theorem projection_counts :
    projected vModule printedSpinor = [3,3,3,3,3,3] ∧
    projected vModule vectorRetainedSpinor = [3,3,3,3,3,3] ∧
    projected vDual (printedSpinor.map inv) = [0,0,0,0,0,0] ∧
    projected wedgeModule printedVector = [1,1,0,0] ∧
    projected wedgeModule spinorRetainedVector = [1,1,1,1] := by decide

def xbQ : Int := 1
def xbU : Int := -1
def xbD : Int := -1
def xbL : Int := -3
def xbE : Int := 3
def xbN : Int := 3
def xbH : Int := 0

def rpv : List Int := [xbL+xbQ+xbD, xbL+xbL+xbE, xbU+xbD+xbD, xbL+xbH]

theorem charge_and_remnant :
    rpv = [-3,-3,-3,-3] ∧ rpv.map (· % xbN) = [0,0,0,0] ∧
    xbN + xbU + xbD + xbD = 0 ∧
    3*xbQ + xbL = 0 ∧ 2*xbU + xbD + xbE = 0 := by decide

theorem bl_anomalies :
    2*xbQ + xbU + xbD = 0 ∧ 3*xbQ + xbL = 0 ∧
    6*xbQ + 3*xbU + 3*xbD + 2*xbL + xbE + xbN = 0 ∧
    6*xbQ^3 + 3*xbU^3 + 3*xbD^3 + 2*xbL^3 + xbE^3 + xbN^3 = 0 := by decide

#print axioms index_counts
#print axioms anomaly_c2_counts
#print axioms anomaly_line_and_brane
#print axioms extension_and_end_blocks
#print axioms cohomology_multiplicities
#print axioms common_lift_obstruction
#print axioms projection_counts
#print axioms charge_and_remnant
#print axioms bl_anomalies

end Track22A
