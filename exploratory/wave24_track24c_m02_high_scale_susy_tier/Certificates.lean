import Init

-- Charges are integers in the (6Y, 3(B-L)) normalization.
def Q : Int × Int := (1, 1)
def U : Int × Int := (-4, -1)
def D : Int × Int := (2, -1)
def L : Int × Int := (-3, -3)
def E : Int × Int := (6, 3)
def N : Int × Int := (0, 3)
def Hu : Int × Int := (3, 0)

def sumCharge (fields : List (Int × Int)) : Int × Int :=
  fields.foldl (fun a b => (a.1+b.1, a.2+b.2)) (0, 0)

theorem bhop_rpv :
    ([sumCharge [Q,L,D], sumCharge [L,L,E], sumCharge [U,D,D], sumCharge [L,Hu]] :
      List (Int × Int)) = [(0,-3),(0,-3),(0,-3),(0,-3)] ∧
    sumCharge [N,U,D,D] = (0,0) ∧
    sumCharge [N,L,Hu] = (0,0) ∧ N.2 % 2 = 1 := by decide

theorem bhop_neutral_dim5 :
    sumCharge [Q,Q,Q,L] = (0,0) ∧ sumCharge [U,U,D,E] = (0,0) := by decide

def trYTheta : Int := 3 * (6*Q.1*Q.2 + 3*U.1*U.2 + 3*D.1*D.2 + 2*L.1*L.2 + E.1*E.2)
theorem bhop_mixed_trace : trYTheta = 144 := by decide

def yEmbedding : List Int := [-2,-2,-2,3,3]
theorem normalizedY :
    yEmbedding.sum = 0 ∧ (yEmbedding.map fun x => x*x).sum * 2 * 3 = 5 * 36 := by decide

-- T_1 and C_1 from the chiral representations, in units of 1/60.
def YIndices : List (Int × Int) := [(6,1),(48,16),(12,4),(18,9),(36,36)]
theorem gauge_b1_and_B11 :
    (3 * (YIndices.map Prod.fst).sum + 2*18) * 5 = 33 * 60 ∧
    4 * (3 * (YIndices.map fun x => x.1*x.2).sum + 2*18*9) * 25 = 199 * 60^2 := by decide

-- In units 1/5, using adjoint/vector coefficients -3 C_A and matter indices above.
def MSSMb : Int × Int × Int := (33, 5, -15)
theorem string_threshold_relative_slopes :
    MSSMb.1 - MSSMb.2.1 = 28 ∧ MSSMb.2.2 - MSSMb.2.1 = -20 := by decide

-- Exact normalization of the MS-bar to DR-bar finite correction in units 1/(12pi).
def drShift : List Int := [0,-2,-3]
theorem dimensional_reduction_shift :
    drShift = [0,-2,-3] ∧ (drShift[0]! - drShift[1]!) = 2 ∧
    (drShift[2]! - drShift[1]!) = -1 := by decide

-- X22B residue arithmetic using the generator (4,14,9,9,9) on the m8 sheet.
def m8Ten : Int := 14
def m8MatterFiveBar : Int := 4 + 14
def m8Hd : Int := 9 + 9
theorem m8_exact_residues :
    (m8Ten + 2*m8MatterFiveBar) % 15 = 5 ∧
    (2*m8Ten - m8Hd) % 15 = 10 ∧
    (m8Ten + m8MatterFiveBar + m8Hd) % 15 = 5 ∧
    (3*m8Ten + m8MatterFiveBar) % 15 = 0 ∧
    (m8MatterFiveBar - m8Hd) % 15 = 0 := by decide

#print axioms bhop_rpv
#print axioms bhop_neutral_dim5
#print axioms bhop_mixed_trace
#print axioms normalizedY
#print axioms gauge_b1_and_B11
#print axioms string_threshold_relative_slopes
#print axioms dimensional_reduction_shift
#print axioms m8_exact_residues
