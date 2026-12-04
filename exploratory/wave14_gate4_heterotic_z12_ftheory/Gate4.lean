import Init

set_option warningAsError true

namespace Wave14Gate4

def shift (k : Nat) (cs : List Nat) : List Nat :=
  cs.map fun n => (k + n) % 12

def invariants (w : Nat) (cs : List Nat) : Nat :=
  (shift w cs |>.filter (· == 0)).length

def n1 : Nat := 3
def n2 : Nat := 4
def k : Nat := 4
def twist : Nat := (7 * (n1+n2)) % 12
def eulerChars : List Nat := [0, 2, 3, 4, 6, 8, 9, 10]
def extras10 : List Nat := shift twist (eulerChars.filter fun n => n != n1 && n != n2)

-- Kernel characters on the ambient product, supplied by Braun et al. §4.4.
def wedgeDual : List Nat := shift (2*(n1+n2)) [10, 11]
def higgsPairs : Nat := invariants (3*k) wedgeDual

theorem determinant_character : (5*twist+n1+n2) % 12 = 0 := by decide

theorem no_vectorlike_tens :
    invariants k extras10 = 0 ∧ invariants (8*k) extras10 = 0 ∧
    invariants (6*k) extras10 = 0 := by decide

theorem doublet_triplet_splitting :
    wedgeDual = [0, 1] ∧ higgsPairs = 1 ∧ invariants (10*k) wedgeDual = 0 := by decide

abbrev MatrixI := List (List Int)

def transpose (a : MatrixI) : MatrixI :=
  (List.range (a.headD []).length).map fun j => a.map fun row => row[j]?.getD 0

def mul (a b : MatrixI) : MatrixI :=
  a.map fun row =>
    transpose b |>.map fun col => (List.zipWith (· * ·) row col).foldl (· + ·) 0

-- A = generator - I on the integral toric relation lattice, basis of Eq. 2.4.
def actionMinusOne : MatrixI :=
  [[-1, 0, 0, 0, 0, 1, 0, 0], [0, -1, 0, 0, 0, 0, 1, 0],
   [0, 0, -1, 0, 1, 0, 0, 1], [0, 0, 0, -1, 0, 0, 0, -1],
   [0, 1, 0, -1, -1, 0, 0, 0], [0, 0, 1, 1, 0, -1, 0, 0],
   [1, 0, 0, 0, 0, 0, -1, 0], [0, 0, 0, 1, 0, 0, 0, -1]]

def basis : MatrixI :=
  List.zipWith (fun x row => x :: row.drop 1) [0, 0, 0, 1, 0, 0, 0, 0] actionMinusOne

def basisInverse : MatrixI :=
  [[2, 2, 2, 1, 2, 2, 2, 1], [0, -1, 0, 0, 0, 0, -1, 0],
   [0, -1, -1, 0, -1, 0, -1, -1], [1, 1, 1, 0, 1, 1, 1, 1],
   [-1, -2, -1, 0, -2, -1, -2, -1], [1, 0, 0, 0, 0, 0, 0, 0],
   [0, 0, 0, 0, 0, 0, -1, 0], [1, 1, 1, 0, 1, 1, 1, 0]]

def identity (n : Nat) : MatrixI :=
  (List.range n).map fun i => (List.range n).map fun j => if i == j then 1 else 0

def relativeImage : MatrixI :=
  List.zipWith (fun x row => x :: row.drop 1) [0, -1, -1, 0, -1, -1, -1, 0] (identity 8)

theorem coinvariant_integral_basis :
    mul basis basisInverse = identity 8 ∧ mul basisInverse basis = identity 8 ∧
    mul basisInverse actionMinusOne = relativeImage := by decide

def pairSum : List Int → Int
  | [] => 0
  | head :: tail => head * tail.foldl (· + ·) 0 + pairSum tail

def chernDifferenceFactor : Int := pairSum [1, 1, 1, 4, 5]

theorem chern_twist_factor : chernDifferenceFactor = 50 := by decide

-- Inputs: H^4 identified with Int after the integral coinvariant calculation
-- and Cartan–Leray. The square of the flat character is killed by 12.
theorem integral_chern_anomaly (c2TX flatSquare c2Hidden : Int)
    (hflat : 12*flatSquare = 0) (hHidden : 12*c2Hidden = 0) :
    (c2TX + chernDifferenceFactor*flatSquare) + c2Hidden = c2TX := by
  rw [chern_twist_factor]
  omega

def operatorHypercharges : List (List Int) :=
  [[1, -4, 3], [1, 2, -3], [-3, 6, -3], [-3, 3, -3, 3],
   [1, 1, 1, -3], [-4, -4, 2, 6]]

def total (charges : List Int) : Int := charges.foldl (· + ·) 0

def wilsonOfHypercharge (q : Int) : Int := ((k : Int) * q) % 12

theorem charge_conservation :
    operatorHypercharges.map total = List.replicate 6 0 ∧
    operatorHypercharges.map (fun qs => total (qs.map wilsonOfHypercharge) % 12) =
      List.replicate 6 0 ∧
    operatorHypercharges.map (fun qs => total (qs.map fun q => -wilsonOfHypercharge q) % 12) =
      List.replicate 6 0 := by decide

def det3 (m : MatrixI) : Int :=
  match m with
  | [[a,b,c],[d,e,f],[g,h,i]] => a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
  | _ => 0

def diag3 (x y z : Int) : MatrixI := [[x,0,0],[0,y,0],[0,0,z]]

-- Numerator of a plane rotation with half-angle tangent p/q. The
-- positive common denominator p²+q² leaves the rank of its numerator intact.
def r12 (p q : Int) : MatrixI :=
  [[q*q-p*p, 2*p*q, 0], [-2*p*q, q*q-p*p, 0], [0, 0, q*q+p*p]]
def r23 (p q : Int) : MatrixI :=
  [[q*q+p*p, 0, 0], [0, q*q-p*p, 2*p*q], [0, -2*p*q, q*q-p*p]]
def r13 (p q : Int) : MatrixI :=
  [[q*q-p*p, 0, 2*p*q], [0, q*q+p*p, 0], [-2*p*q, 0, q*q-p*p]]

def ckmNum : MatrixI := mul (mul (r23 1 49) (r13 1 550)) (r12 4 35)
def pmnsNum : MatrixI := mul (mul (r23 9 20) (r13 3 40)) (r12 3 10)

-- Numerators of EFT controls only. The down texture is V_CKM D and
-- the effective neutrino texture is U_PMNS D U_PMNS^T.
theorem eft_control_yukawas_rank_three :
    det3 (diag3 1 (5^4) (5^8)) ≠ 0 ∧
    det3 (mul ckmNum (diag3 1 (5^2) (5^4))) ≠ 0 ∧
    det3 (diag3 1 (5^3) (5^5)) ≠ 0 ∧
    det3 (mul (mul pmnsNum (diag3 1 (5^2) (5^3))) (transpose pmnsNum)) ≠ 0 := by decide

theorem hidden_d8_counts :
    4 * (8 + 4 * (8 * 7 / 2) : Nat) = 480 ∧
    4 * (8 + 4 * (8 * 7 / 2) + 128 : Nat) = 992 := by decide

end Wave14Gate4

#print axioms Wave14Gate4.determinant_character
#print axioms Wave14Gate4.no_vectorlike_tens
#print axioms Wave14Gate4.doublet_triplet_splitting
#print axioms Wave14Gate4.coinvariant_integral_basis
#print axioms Wave14Gate4.chern_twist_factor
#print axioms Wave14Gate4.integral_chern_anomaly
#print axioms Wave14Gate4.charge_conservation
#print axioms Wave14Gate4.eft_control_yukawas_rank_three
#print axioms Wave14Gate4.hidden_d8_counts
