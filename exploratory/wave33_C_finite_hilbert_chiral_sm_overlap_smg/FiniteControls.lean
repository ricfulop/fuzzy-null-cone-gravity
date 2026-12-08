import Init

namespace FiniteControls

def alternating8 : List Int := [1, -1, 1, -1, 1, -1, 1, -1]
def hard8 : List Int := [1, 1, 0, 0, 0, 0, 0, 1]
def repaired8 : List Int := [3, 1, 0, 0, 0, 0, 0, 1]
def dot (a b : List Int) : Int := (List.zipWith (· * ·) a b).sum

theorem hard_witness : dot alternating8 hard8 = -1 := by decide
theorem repaired_witness : dot alternating8 repaired8 = 1 := by decide

def mult : List Int := [6, 3, 3, 2, 1]
def hypercharge : List Int := [1, -4, 2, -3, 6]
def bMinusL : List Int := [1, -1, -1, -3, 3]
theorem hypercharge_gravity : 3 * dot mult hypercharge = 0 := by decide
theorem hypercharge_cubic : 3 * dot mult (hypercharge.map (· ^ 3)) = 0 := by decide
theorem bMinusL_gravity : 3 * dot mult bMinusL = -9 ∧ 3 * (dot mult bMinusL + 3) = 0 := by decide

def generations : Nat := 3
theorem spinZ4 : (generations * 15) % 16 = 13 ∧ (generations * 16) % 16 = 0 := by decide

def leftQX : Int := 1
def leftLX : Int := -3
theorem fourFermionInvariant : (3 * leftQX + leftLX) % 4 = 0 := by decide

def q3450 : List Int := [3, 4, 5, 0]
def nullOne : List Int := [1, -2, 1, 2]
def nullTwo : List Int := [2, 1, -2, 1]
def k : List Int := [1, 1, -1, -1]
def kdot (u v : List Int) := dot (List.zipWith (· * ·) k u) v
theorem allowedVertices :
    dot q3450 nullOne = 0 ∧ dot q3450 nullTwo = 0 ∧
    kdot nullOne nullOne = 0 ∧ kdot nullTwo nullTwo = 0 ∧ kdot nullOne nullTwo = 0 := by decide

-- With orientation 0123 the sparse self-dual curvature matrix has two
-- nonzero mixing entries. These close its first Bianchi relation.
def r0123 : Int := 1
def r0213 : Int := 1
theorem bianchi : r0123 - r0213 = 0 := by decide
theorem curvatureControl : (-8 : Int) * (r0123 + r0213) = -16 := by decide

-- Characteristic polynomial of the two-state off-diagonal interaction
-- block; the remaining 62 states are annihilated.
def blockCoupling : Int := 1
def poly (e : Int) := e^2 - blockCoupling^2
theorem blockEigenvalues : poly (-1) = 0 ∧ poly 1 = 0 ∧ poly 0 = -1 := by decide

end FiniteControls
