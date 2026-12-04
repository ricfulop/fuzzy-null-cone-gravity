import Init

-- Concrete integer and rational arithmetic from the independently reconstructed fan.
-- The geometric and effective-action hypotheses are external to these theorems.
def dot (a b : List Int) : Int := (a.zipWith (· * ·) b).foldl (· + ·) 0
def lin (weights : List Int) (rows : List (List Int)) : List Int :=
  (rows.head!.zipIdx).map fun (_, j) => dot weights (rows.map (·[j]!))
def volumeMatrix : List (List Int) := [[0, 0, 1, 0, 0, 0, 0, 1], [0, 0, 0, 0, 0, 0, 0, 0], [1, 0, -2, 0, 6, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 6, 0, -12, 0, 6, 0], [0, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 6, 0, -12, 6], [1, 0, 0, 0, 0, 0, 6, -2]]
def stretch : List Int := [1, 1, 3, 1, 3, 3, 4, 6]
def K : List Int := [0, 0, 0, 1, 1, 2, 2, 3]
def tight : List (List Int) := [[0, -2, 1, 0, 0, 0, 0, 0], [0, 0, 0, -2, 0, 1, 0, 0], [0, 0, 0, 0, 0, 1, 1, -1], [0, 0, 0, 0, 1, 0, -2, 1], [0, 0, 0, 1, 0, -2, 0, 1], [0, 0, 0, 1, 0, 0, 0, 0], [0, 0, 1, 0, -2, 0, 1, 0], [0, 1, -1, 0, 1, 0, 0, 0], [0, 1, 0, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0, 0]]
def loose : List (List Int) := [[1, -6, 4, 0, 0, 0, 0, 0], [1, 0, -2, 0, 6, 0, 0, 0], [1, 0, 0, -4, 0, 2, 0, 0], [1, 0, 0, 0, 0, -6, 0, 4], [1, 0, 0, 0, 0, 0, 6, -2], [1, 0, 0, 0, 2, 0, 2, 0], [1, 2, 0, 0, 0, 0, 0, 0]]
def certificate : List (List Int) := [[4, 0, 0, 0, 0, 0, 0, 0, 2, 1], [4, 0, 0, 0, 0, 0, 0, 6, 2, 1], [0, 2, 0, 0, 0, 0, 0, 0, 0, 1], [0, 2, 0, 0, 4, 0, 0, 0, 0, 1], [0, 2, 6, 0, 4, 0, 0, 0, 0, 1], [4, 0, 0, 0, 0, 0, 2, 6, 2, 1], [0, 0, 0, 0, 0, 0, 0, 0, 2, 1]]
def kSquaredDegrees : List Int := [3, 0, 3, 0, 0, 6, 0, 0, 0, 0, 6]
def c2Degrees : List Int := [9, -2, 9, -4, -4, 4, -4, 8, -4, 8, 4]

theorem anticanonical_cube : dot K (volumeMatrix.map (dot K)) = 18 ∧
    kSquaredDegrees.foldl (· + ·) 0 = 18 := by decide
theorem chern_bookkeeping : c2Degrees.foldl (· + ·) 0 = 24 ∧
    (7 + 5) * (24 : Int) + 3 * 5 * 18 = 558 ∧ -(2 * 5 : Int) = -10 := by decide
theorem stretch_walls : tight.map (dot stretch) = List.replicate 10 1 ∧
    loose.map (dot stretch) = [7,13,3,7,13,15,3] ∧
    certificate.map (fun ws => lin ws tight) = loose ∧
    (certificate.flatten.all (· ≥ 0)) = true := by decide
theorem stretch_obstruction : dot stretch (volumeMatrix.map (dot stretch)) = 2 * 84 ∧
    (26 : Int) < 84 ∧ (26 : Int) * 42 = 13 * 84 := by decide
theorem volume_supremum_squared : (2 * 26 : Int)^3 * 81 = 17576 * (36 * 18) := by decide
theorem correction_ratio_pi_bracket :
    (10 : Int) * 18 * 208 = 45 * 32 * 26 ∧
    (45 : Int) * 20 * 100^2 < 208 * 4 * 314^2 := by decide
theorem tadpole : (558 : Int) * 4 = 24 * 93 ∧
    (45 : Int) * 4 = 5 * (2 * 18) ∧
    (93 : Int) - 5 = 4 * 22 ∧ (76 : Int) > 3 * 22 ∧
    (63 : Int) ≤ 3 * 22 := by decide

def Q : List Int := [1, 1, 1, 1]
def U : List Int := [-4, -1, 0, -1]
def D : List Int := [2, -1, 0, -1]
def L : List Int := [-3, 0, 1, 0]
def E : List Int := [6, 0, 0, 0]
def Hu : List Int := [3, 0, 1, 0]
def Hd : List Int := [-3, 0, 1, 0]
def conjugate (v : List Int) : List Int := [-v[0]!, -v[1]!, v[2]!, -v[3]!]
def charge (fields : List (List Int)) : List Int :=
  ([0,1,2,3] : List Nat).map fun j => (fields.map (·[j]!)).foldl (· + ·) 0
def neutral (fields : List (List Int)) : Bool :=
  let q := charge fields
  q[0]! == 0 && q[1]! % 3 == 0 && q[2]! % 2 == 0
def z6 (v : List Int) : Bool := (v[0]! + 2*v[1]! + 3*v[2]!) % 6 == 0
theorem centers : ([Q,U,D,L,E,Hu,Hd].all z6) = true := by decide
theorem select_UDD : neutral [U, D, D] = true ∧ (charge [U, D, D])[3]! = -3 := by decide
theorem select_LQD : neutral [L, Q, D] = true ∧ (charge [L, Q, D])[3]! = 0 := by decide
theorem select_LLE : neutral [L, L, E] = true ∧ (charge [L, L, E])[3]! = 0 := by decide
theorem select_QQQL : neutral [Q, Q, Q, L] = true ∧ (charge [Q, Q, Q, L])[3]! = 3 := by decide
theorem select_UUDE : neutral [U, U, D, E] = true ∧ (charge [U, U, D, E])[3]! = -3 := by decide
theorem select_QQQHd : neutral [Q, Q, Q, Hd] = true ∧ (charge [Q, Q, Q, Hd])[3]! = 3 := by decide
theorem select_QQDdagger : neutral [Q, Q, conjugate D] = true ∧ (charge [Q, Q, conjugate D])[3]! = 3 := by decide
theorem select_qqql : neutral [Q, Q, Q, L] = true ∧ (charge [Q, Q, Q, L])[3]! = 3 := by decide
theorem select_duql : neutral [conjugate D, conjugate U, Q, L] = true ∧ (charge [conjugate D, conjugate U, Q, L])[3]! = 3 := by decide
theorem select_qque : neutral [Q, Q, conjugate U, conjugate E] = true ∧ (charge [Q, Q, conjugate U, conjugate E])[3]! = 3 := by decide
theorem select_duue : neutral [conjugate D, conjugate U, conjugate U, conjugate E] = true ∧ (charge [conjugate D, conjugate U, conjugate U, conjugate E])[3]! = 3 := by decide

#print axioms anticanonical_cube
#print axioms chern_bookkeeping
#print axioms stretch_walls
#print axioms stretch_obstruction
#print axioms volume_supremum_squared
#print axioms correction_ratio_pi_bracket
#print axioms tadpole
#print axioms centers
#print axioms select_UDD
#print axioms select_LQD
#print axioms select_LLE
#print axioms select_QQQL
#print axioms select_UUDE
#print axioms select_QQQHd
#print axioms select_QQDdagger
#print axioms select_qqql
#print axioms select_duql
#print axioms select_qque
#print axioms select_duue
