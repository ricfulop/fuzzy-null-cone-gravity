/-
Wave 21 Track 21C: exact tier A certificates for the rigid E7 model of arXiv:2401.00040.

Pure Lean 4 core (no Mathlib), no native_decide. What this file certifies:
  * Theta = -C phi M (rows 4,5,6) recomputed from the doubled flux data of P0, B45, C45,
    with rows 1,2,3,7 vanishing (massless SU(5) Cartan, hence massless hypercharge);
  * the instanton/Stuckelberg charge generators (sigma, E1, E2, F columns and the sigma_A column);
  * the Dynkin charges (a4,a5,a6) of every tier A operator from doubled b-charges;
  * P0 (paper flux): mu and every dimension-4 operator lie OUTSIDE the charge lattice L
    (no integer solution, omega), yet QLd - mu and LHu - 2 mu lie INSIDE L (explicit witness):
    any mu source dresses the forbidden operators (tier A STOP for P0);
  * B45 and C45: QLd, LLe, udd, LHu lie outside L (omega) while mu, the Yukawas and QQQL lie
    inside L (witness): the exact remnant forbids R-parity violation and allows mu (tier A PASS);
  * tadpoles (32, 45, remainder 4), the 56 chiral indices, and an explicit primitive Kahler point
    for each coset.
  * Task 4: the dP6 embedding reproduces the Gram matrix and K pairings, C_rem = x3 - x4 is
    orthogonal to every restricted ambient class (massless hypercharge), and 2 QLd, 2 LHu are in L
    for B45 and C45 (R-parity-odd operators in the order-2 class of Z4).
What it does NOT certify: the toric intersection numbers (input M is checked in Python by two
independent routes), the scan's completeness, the integral-Lefschetz assumption G003, the
quantization coset F002, G4 + c2/2 integrality, or any tier B number.
-/

set_option maxRecDepth 20000

namespace Track21C

def dot : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

def col (B : List (List Int)) (j : Nat) : List Int := B.map (fun r => r.getD j 0)

def matMul (A B : List (List Int)) : List (List Int) :=
  A.map (fun row => (List.range ((B.headD []).length)).map (fun j => dot row (col B j)))

def neg (A : List (List Int)) : List (List Int) := A.map (fun r => r.map (fun x => -x))

/-- E7 Cartan matrix, Fig. 1 labelling: chain 1-2-3-4-5-6, node 7 attached to node 3. -/
def cartan : List (List Int) :=
  [[ 2,-1, 0, 0, 0, 0, 0],
   [-1, 2,-1, 0, 0, 0, 0],
   [ 0,-1, 2,-1, 0, 0,-1],
   [ 0, 0,-1, 2,-1, 0, 0],
   [ 0, 0, 0,-1, 2,-1, 0],
   [ 0, 0, 0, 0,-1, 2, 0],
   [ 0, 0,-1, 0, 0, 0, 2]]

/-- Gram matrix Sigma.D_a.D_b on (sigma, E1, E2, F). -/
def gram : List (List Int) :=
  [[-2, 1, 1, 0], [1, -1, 0, 1], [1, 0, -1, 1], [0, 1, 1, -1]]

/-- Doubled flux rows (2 phi): rows 1..7 from doubled n2 = 2n, phi5, doubled f6 = 2 phi6. -/
def flux2 (n2 p5 f6 : List Int) : List (List Int) :=
  [n2.map (2 * ·), n2.map (4 * ·), n2.map (6 * ·), n2.map (5 * ·),
   p5.map (2 * ·), f6, n2.map (3 * ·)]

/-- Doubled Theta: 2 Theta = -(C (2 phi)) M. -/
def theta2 (n2 p5 f6 : List Int) : List (List Int) := neg (matMul (matMul cartan (flux2 n2 p5 f6)) gram)

-- flux data (doubled where half-integral)
def p0n2  : List Int := [0, -3, 0, 3]
def p0p5  : List Int := [0, -5, 2, 3]
def p0f6  : List Int := [2, -7, 2, -1]
def b45n2 : List Int := [0, -1, 4, -3]
def b45p5 : List Int := [-1, -1, 6, -1]
def b45f6 : List Int := [0, -5, 10, 3]
def c45f6 : List Int := [-2, 3, 2, -5]

theorem p0_theta :
    theta2 p0n2 p0p5 p0f6 =
      [[0,0,0,0],[0,0,0,0],[0,0,0,0],[6,-8,-10,12],[-12,6,10,-10],[12,0,4,-4],[0,0,0,0]] := by decide

theorem b45_theta :
    theta2 b45n2 b45p5 b45f6 =
      [[0,0,0,0],[0,0,0,0],[0,0,0,0],[2,6,12,-12],[-8,2,-10,8],[4,-18,-2,8],[0,0,0,0]] := by decide

theorem c45_theta :
    theta2 b45n2 b45p5 c45f6 =
      [[0,0,0,0],[0,0,0,0],[0,0,0,0],[2,6,12,-12],[-4,-16,-12,16],[-4,18,2,-8],[0,0,0,0]] := by decide

/-- Charge vectors (a4,a5,a6). -/
structure V3 where
  x : Int
  y : Int
  z : Int
deriving DecidableEq, Repr

def comb (g0 g1 g2 g3 g4 : V3) (c0 c1 c2 c3 c4 : Int) : V3 :=
  ⟨c0 * g0.x + c1 * g1.x + c2 * g2.x + c3 * g3.x + c4 * g4.x,
   c0 * g0.y + c1 * g1.y + c2 * g2.y + c3 * g3.y + c4 * g4.y,
   c0 * g0.z + c1 * g1.z + c2 * g2.z + c3 * g3.z + c4 * g4.z⟩

/-- Generators from Theta: column alpha of rows 4,5,6, and sigma_A = -4 sigma - 3 E1. -/
def gensOf (t2 : List (List Int)) : List V3 :=
  let c := fun (j : Nat) => V3.mk ((t2.getD 3 []).getD j 0 / 2) ((t2.getD 4 []).getD j 0 / 2) ((t2.getD 5 []).getD j 0 / 2)
  [c 0, c 1, c 2, c 3,
   V3.mk (-4 * (c 0).x - 3 * (c 1).x) (-4 * (c 0).y - 3 * (c 1).y) (-4 * (c 0).z - 3 * (c 1).z)]

def P0g0 : V3 := ⟨3, -6, 6⟩
def P0g1 : V3 := ⟨-4, 3, 0⟩
def P0g2 : V3 := ⟨-5, 5, 2⟩
def P0g3 : V3 := ⟨6, -5, -2⟩
def P0g4 : V3 := ⟨0, 15, -24⟩
def Bg0 : V3 := ⟨1, -4, 2⟩
def Bg1 : V3 := ⟨3, 1, -9⟩
def Bg2 : V3 := ⟨6, -5, -1⟩
def Bg3 : V3 := ⟨-6, 4, 4⟩
def Bg4 : V3 := ⟨-13, 13, 19⟩
def Cg0 : V3 := ⟨1, -2, -2⟩
def Cg1 : V3 := ⟨3, -8, 9⟩
def Cg2 : V3 := ⟨6, -6, 1⟩
def Cg3 : V3 := ⟨-6, 8, -4⟩
def Cg4 : V3 := ⟨-13, 32, -19⟩

theorem p0_gens : gensOf (theta2 p0n2 p0p5 p0f6) = [P0g0, P0g1, P0g2, P0g3, P0g4] := by decide
theorem b45_gens : gensOf (theta2 b45n2 b45p5 b45f6) = [Bg0, Bg1, Bg2, Bg3, Bg4] := by decide
theorem c45_gens : gensOf (theta2 b45n2 b45p5 c45f6) = [Cg0, Cg1, Cg2, Cg3, Cg4] := by decide

/-- Theta is integral: every entry of rows 4,5,6 of 2 Theta is even. -/
theorem thetas_integral :
    ((theta2 p0n2 p0p5 p0f6).flatten ++ (theta2 b45n2 b45p5 b45f6).flatten ++
      (theta2 b45n2 b45p5 c45f6).flatten).all (fun v => v % 2 == 0) = true := by decide

/-- Dynkin charges of an SM-singlet operator from doubled b-charges (b2 = 2b):
    a4 = -4 b4/5 + b5, a5 = b4 - 2 b5 + b6, a6 = b5 - 2 b6 (exact divisions checked separately). -/
def dyn (b4 b5 b6 : Int) : V3 := ⟨(-4 * b4 + 5 * b5) / 10, (b4 - 2 * b5 + b6) / 2, (b5 - 2 * b6) / 2⟩
def exact (b4 b5 b6 : Int) : Bool := (-4 * b4 + 5 * b5) % 10 == 0 && (b4 - 2 * b5 + b6) % 2 == 0 && (b5 - 2 * b6) % 2 == 0

-- doubled field charges (b4,b5,b6)
def add3 (a b : Int × Int × Int) : Int × Int × Int := (a.1 + b.1, a.2.1 + b.2.1, a.2.2 + b.2.2)
def Q2 : Int × Int × Int := (3, 2, 1)
def Hu2 : Int × Int × Int := (-6, -4, -2)
def dA : Int × Int × Int := (1, 2, 1)
def dB : Int × Int × Int := (1, 0, 1)
def dC : Int × Int × Int := (1, 0, -1)
def hd (d : Int × Int × Int) : Int × Int × Int := (-(Q2.1 + d.1), -(Q2.2.1 + d.2.1), -(Q2.2.2 + d.2.2))
def dynOf (b : Int × Int × Int) : V3 := dyn b.1 b.2.1 b.2.2
def exactOf (b : Int × Int × Int) : Bool := exact b.1 b.2.1 b.2.2

def QLd (d : Int × Int × Int) := add3 Q2 (add3 d d)          -- Q, L, d^c with L = d^c copy
def LLe (d : Int × Int × Int) := add3 d (add3 d Q2)          -- e^c has the Q charges
def udd (d : Int × Int × Int) := add3 Q2 (add3 d d)          -- u^c has the Q charges
def LHu (d : Int × Int × Int) := add3 d Hu2
def muHH (d : Int × Int × Int) := add3 Hu2 (hd d)
def yQuHu := add3 Q2 (add3 Q2 Hu2)
def yQdHd (d : Int × Int × Int) := add3 Q2 (add3 d (hd d))
def yLeHd (d : Int × Int × Int) := add3 d (add3 Q2 (hd d))
def QQQL (d : Int × Int × Int) := add3 Q2 (add3 Q2 (add3 Q2 d))

theorem charges_exact :
    [QLd dA, LLe dA, LHu dA, muHH dA, QQQL dA, QLd dB, LLe dB, LHu dB, muHH dB, QQQL dB,
     QLd dC, LLe dC, LHu dC, muHH dC, QQQL dC].all exactOf = true := by decide

theorem yukawas_neutral :
    [yQuHu, yQdHd dA, yLeHd dA, yQdHd dB, yLeHd dB, yQdHd dC, yLeHd dC].all (· == (0, 0, 0)) = true := by decide

theorem p0_charges :
    dynOf (QLd dA) = ⟨1, -2, 0⟩ ∧ dynOf (LLe dA) = ⟨1, -2, 0⟩ ∧ dynOf (udd dA) = ⟨1, -2, 0⟩ ∧
    dynOf (LHu dA) = ⟨1, -1, 0⟩ ∧ dynOf (muHH dA) = ⟨0, 1, 0⟩ ∧ dynOf (QQQL dA) = ⟨0, -1, 0⟩ := by decide

theorem b45_charges :
    dynOf (QLd dB) = ⟨-1, 2, -2⟩ ∧ dynOf (LLe dB) = ⟨-1, 2, -2⟩ ∧ dynOf (LHu dB) = ⟨0, 1, -1⟩ ∧
    dynOf (muHH dB) = ⟨1, -1, 1⟩ ∧ dynOf (QQQL dB) = ⟨-1, 1, -1⟩ := by decide

theorem c45_charges :
    dynOf (QLd dC) = ⟨-1, 0, 2⟩ ∧ dynOf (LLe dC) = ⟨-1, 0, 2⟩ ∧ dynOf (LHu dC) = ⟨0, 0, 1⟩ ∧
    dynOf (muHH dC) = ⟨1, 0, -1⟩ ∧ dynOf (QQQL dC) = ⟨-1, 0, 1⟩ := by decide

/-! ### P0: STOP. mu and R-parity violation share one class. -/

theorem p0_mu_not_in_L (c0 c1 c2 c3 c4 : Int) :
    comb P0g0 P0g1 P0g2 P0g3 P0g4 c0 c1 c2 c3 c4 ≠ ⟨0, 1, 0⟩ := by
  intro h
  simp only [comb, P0g0, P0g1, P0g2, P0g3, P0g4, V3.mk.injEq] at h
  omega

theorem p0_rpv_not_in_L (c0 c1 c2 c3 c4 : Int) :
    comb P0g0 P0g1 P0g2 P0g3 P0g4 c0 c1 c2 c3 c4 ≠ ⟨1, -2, 0⟩ := by
  intro h
  simp only [comb, P0g0, P0g1, P0g2, P0g3, P0g4, V3.mk.injEq] at h
  omega

theorem p0_lhu_not_in_L (c0 c1 c2 c3 c4 : Int) :
    comb P0g0 P0g1 P0g2 P0g3 P0g4 c0 c1 c2 c3 c4 ≠ ⟨1, -1, 0⟩ := by
  intro h
  simp only [comb, P0g0, P0g1, P0g2, P0g3, P0g4, V3.mk.injEq] at h
  omega

/-- QLd - mu = (1,-3,0) and LHu - 2 mu = (1,-3,0) are in L: any mu source dresses them. -/
theorem p0_rpv_minus_mu_in_L : comb P0g0 P0g1 P0g2 P0g3 P0g4 0 (-1) (-3) (-3) 0 = ⟨1, -3, 0⟩ := by decide

/-- 3 mu is in L (mu has order 3 in Z6), and e4 = (1,0,0) = Theta_E2 + Theta_F is in L. -/
theorem p0_three_mu_in_L : comb P0g0 P0g1 P0g2 P0g3 P0g4 0 1 4 4 0 = ⟨0, 3, 0⟩ := by decide
theorem p0_e4_in_L : comb P0g0 P0g1 P0g2 P0g3 P0g4 0 0 1 1 0 = ⟨1, 0, 0⟩ := by decide

/-- Smith certificate for P0: U A V = diag(1,1,6) with U and V unimodular (determinants +-1). -/
def p0A : List (List Int) := [[3, -4, -5, 6, 0], [-6, 3, 5, -5, 15], [6, 0, 2, -2, -24]]
def p0U : List (List Int) := [[0, 1, -2], [1, 5, -10], [0, 2, -5]]
def p0V : List (List Int) :=
  [[0, 0, 0, 1, 0], [0, 0, 1, 7, -25], [1, 1, -14, 7, -28], [0, 1, -11, 10, -40], [0, 0, 0, 0, 1]]

def det3 (m : List (List Int)) : Int :=
  let a := fun i j => (m.getD i []).getD j 0
  a 0 0 * (a 1 1 * a 2 2 - a 1 2 * a 2 1) - a 0 1 * (a 1 0 * a 2 2 - a 1 2 * a 2 0)
    + a 0 2 * (a 1 0 * a 2 1 - a 1 1 * a 2 0)

def minor (m : List (List Int)) (j : Nat) : List (List Int) :=
  (m.drop 1).map (fun r => (r.take j) ++ (r.drop (j + 1)))

def detN : Nat → List (List Int) → Int
  | 0, _ => 1
  | k + 1, m =>
    ((List.range (k + 1)).map (fun j =>
      (if j % 2 == 0 then 1 else -1) * ((m.headD []).getD j 0) * detN k (minor m j))).foldl (· + ·) 0

theorem p0_smith :
    matMul (matMul p0U p0A) p0V = [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 6, 0, 0]] ∧
    (det3 p0U = 1 ∨ det3 p0U = -1) ∧ (detN 5 p0V = 1 ∨ detN 5 p0V = -1) := by decide

theorem p0_generators_match_A :
    p0A = [[P0g0.x, P0g1.x, P0g2.x, P0g3.x, P0g4.x], [P0g0.y, P0g1.y, P0g2.y, P0g3.y, P0g4.y],
           [P0g0.z, P0g1.z, P0g2.z, P0g3.z, P0g4.z]] := by decide

/-! ### B45 and C45: PASS. R-parity violation and LHu are forbidden, mu is allowed. -/

theorem b45_rpv_not_in_L (c0 c1 c2 c3 c4 : Int) :
    comb Bg0 Bg1 Bg2 Bg3 Bg4 c0 c1 c2 c3 c4 ≠ ⟨-1, 2, -2⟩ := by
  intro h
  simp only [comb, Bg0, Bg1, Bg2, Bg3, Bg4, V3.mk.injEq] at h
  omega

theorem b45_lhu_not_in_L (c0 c1 c2 c3 c4 : Int) :
    comb Bg0 Bg1 Bg2 Bg3 Bg4 c0 c1 c2 c3 c4 ≠ ⟨0, 1, -1⟩ := by
  intro h
  simp only [comb, Bg0, Bg1, Bg2, Bg3, Bg4, V3.mk.injEq] at h
  omega

theorem b45_mu_in_L : comb Bg0 Bg1 Bg2 Bg3 Bg4 1 4 9 11 0 = ⟨1, -1, 1⟩ := by decide
theorem b45_qqql_in_L : comb Bg0 Bg1 Bg2 Bg3 Bg4 (-1) (-4) (-9) (-11) 0 = ⟨-1, 1, -1⟩ := by decide

theorem c45_rpv_not_in_L (c0 c1 c2 c3 c4 : Int) :
    comb Cg0 Cg1 Cg2 Cg3 Cg4 c0 c1 c2 c3 c4 ≠ ⟨-1, 0, 2⟩ := by
  intro h
  simp only [comb, Cg0, Cg1, Cg2, Cg3, Cg4, V3.mk.injEq] at h
  omega

theorem c45_lhu_not_in_L (c0 c1 c2 c3 c4 : Int) :
    comb Cg0 Cg1 Cg2 Cg3 Cg4 c0 c1 c2 c3 c4 ≠ ⟨0, 0, 1⟩ := by
  intro h
  simp only [comb, Cg0, Cg1, Cg2, Cg3, Cg4, V3.mk.injEq] at h
  omega

theorem c45_mu_in_L : comb Cg0 Cg1 Cg2 Cg3 Cg4 4 15 32 40 0 = ⟨1, 0, -1⟩ := by decide

/-- Since mu is in L, no spurion is needed for mu; the forbidden operators are not in L, so no
    allowed coupling can dress them (coincidence check of X21A passes for B45 and C45). -/
theorem b45_tier_a_core :
    (∀ c0 c1 c2 c3 c4 : Int, comb Bg0 Bg1 Bg2 Bg3 Bg4 c0 c1 c2 c3 c4 ≠ dynOf (QLd dB)) ∧
    (∀ c0 c1 c2 c3 c4 : Int, comb Bg0 Bg1 Bg2 Bg3 Bg4 c0 c1 c2 c3 c4 ≠ dynOf (LHu dB)) ∧
    comb Bg0 Bg1 Bg2 Bg3 Bg4 1 4 9 11 0 = dynOf (muHH dB) := by
  refine ⟨?_, ?_, by decide⟩
  · intro c0 c1 c2 c3 c4
    have h : dynOf (QLd dB) = ⟨-1, 2, -2⟩ := by decide
    rw [h]; exact b45_rpv_not_in_L c0 c1 c2 c3 c4
  · intro c0 c1 c2 c3 c4
    have h : dynOf (LHu dB) = ⟨0, 1, -1⟩ := by decide
    rw [h]; exact b45_lhu_not_in_L c0 c1 c2 c3 c4

/-! ### Tadpoles, chiral indices, primitivity (exact arithmetic on doubled data). -/

/-- tad4 = sum C_ij (2phi)_ia M_ab (2phi)_jb = 4 phi.C.phi.M, so the vertical tadpole -phi.C.phi.M/2 = -tad4/8. -/
def tad4 (n2 p5 f6 : List Int) : Int :=
  let F := flux2 n2 p5 f6
  let CF := matMul cartan F
  let FM := matMul F gram
  ((List.range 7).map (fun i => dot (CF.getD i []) (FM.getD i []))).foldl (· + ·) 0

-- vertical tadpole = -tad4 / 8
theorem tadpoles : tad4 p0n2 p0p5 p0f6 = -256 ∧ tad4 b45n2 b45p5 b45f6 = -360 ∧
    tad4 b45n2 b45p5 c45f6 = -360 := by decide

/-- remainder tadpole phi_r^T C phi_r = 4 (times -C_rem^2/2 = 1). -/
theorem remainder_tadpole : dot [2,4,6,4,2,1,3] ((matMul cartan [[2],[4],[6],[4],[2],[1],[3]]).map (·.headD 0)) = 4 := by decide

/-- 4 x chi56(b) from doubled flux and doubled b: chi = b . Theta_{.,C56} with
    Theta_{i,C56} = -(C phi)_i . (D_alpha . C56), D_alpha . C56 = (5,3,0,1). -/
def chi56x4 (n2 p5 f6 : List Int) (b : Int × Int × Int) : Int :=
  let CF := matMul cartan (flux2 n2 p5 f6)
  let t := fun i => -(dot (CF.getD i []) [5, 3, 0, 1])
  b.1 * t 3 + b.2.1 * t 4 + b.2.2 * t 5

theorem p0_chirality :
    chi56x4 p0n2 p0p5 p0f6 Q2 = 12 ∧ chi56x4 p0n2 p0p5 p0f6 dA = 12 ∧
    chi56x4 p0n2 p0p5 p0f6 dB = 0 ∧ chi56x4 p0n2 p0p5 p0f6 dC = 0 := by decide

theorem b45_chirality :
    chi56x4 b45n2 b45p5 b45f6 Q2 = 12 ∧ chi56x4 b45n2 b45p5 b45f6 dB = 12 ∧
    chi56x4 b45n2 b45p5 b45f6 dA = 0 ∧ chi56x4 b45n2 b45p5 b45f6 dC = 0 := by decide

theorem c45_chirality :
    chi56x4 b45n2 b45p5 c45f6 Q2 = 12 ∧ chi56x4 b45n2 b45p5 c45f6 dC = 12 ∧
    chi56x4 b45n2 b45p5 c45f6 dA = 0 ∧ chi56x4 b45n2 b45p5 c45f6 dB = 0 := by decide

/-- Primitivity weights w = (u1 + u2 + 2u3, u2 + u4, u1 + u4, u3 + u4) with u = (t1, t2+3t5, t3+t5, t4). -/
def wts (u : List Int) : List Int :=
  let g := fun i => u.getD i 0
  [g 0 + g 1 + 2 * g 2, g 1 + g 3, g 0 + g 3, g 2 + g 3]

def kahlerOK (t : List Int) : Bool := t.all (· > 0)
def uOf (t : List Int) : List Int :=
  let g := fun i => t.getD i 0
  [g 0, g 1 + 3 * g 4, g 2 + g 4, g 3]

/-- P0: t = (6,3,5,2,1) (u = 3*(2,2,2,2/3) -> u = (6,6,6,2)); B45, C45: t = (6,15,1,3,1) (u = (6,18,2,3)). -/
theorem primitive_points :
    kahlerOK [6, 3, 5, 2, 1] = true ∧ kahlerOK [6, 15, 1, 3, 1] = true ∧
    dot p0n2 (wts (uOf [6, 3, 5, 2, 1])) = 0 ∧ dot p0p5 (wts (uOf [6, 3, 5, 2, 1])) = 0 ∧
    dot p0f6 (wts (uOf [6, 3, 5, 2, 1])) = 0 ∧
    dot b45n2 (wts (uOf [6, 15, 1, 3, 1])) = 0 ∧ dot b45p5 (wts (uOf [6, 15, 1, 3, 1])) = 0 ∧
    dot b45f6 (wts (uOf [6, 15, 1, 3, 1])) = 0 ∧ dot c45f6 (wts (uOf [6, 15, 1, 3, 1])) = 0 := by decide

/-- Quantization coset (App. B): doubled n_E1, n_F and doubled phi6_E1, phi6_F are odd,
    doubled n_sigma, n_E2, phi6_sigma, phi6_E2 are even. -/
def cosetOK (n2 f6 : List Int) : Bool :=
  n2.getD 1 0 % 2 != 0 && n2.getD 3 0 % 2 != 0 && n2.getD 0 0 % 2 == 0 && n2.getD 2 0 % 2 == 0 &&
  f6.getD 1 0 % 2 != 0 && f6.getD 3 0 % 2 != 0 && f6.getD 0 0 % 2 == 0 && f6.getD 2 0 % 2 == 0

theorem quantization : cosetOK p0n2 p0f6 = true ∧ cosetOK b45n2 b45f6 = true ∧ cosetOK b45n2 c45f6 = true := by
  decide

/-! ### Task 4: massless hypercharge on dP6, and the order-2 R-parity class of B45 and C45. -/

/-- dP6 Picard lattice, basis (h, x1..x6), form diag(1,-1,...,-1). -/
def ip : List Int → List Int → Int
  | x :: xs, y :: ys => x * y - dot xs ys
  | _, _ => 0

/-- Images of F_sigma, F_E1, F_E2, F_F and sigma_A|Sigma = -(4 F_sigma + 3 F_E1). -/
def img : List (List Int) :=
  [[2,-1,-1,-1,-1,-1,-1], [0,1,0,0,0,0,0], [0,0,1,0,0,0,0], [1,-1,-1,0,0,0,0], [-8,1,4,4,4,4,4]]
def kdp6 : List Int := [-3,1,1,1,1,1,1]
def crem : List Int := [0,0,0,1,-1,0,0]

/-- The embedding reproduces the Gram matrix and the canonical pairings (0,-1,-1,-1). -/
theorem dp6_gram :
    (List.range 4).map (fun i => (List.range 4).map (fun j => ip (img.getD i []) (img.getD j []))) = gram := by
  decide
theorem dp6_canonical : (List.range 4).map (fun i => ip (img.getD i []) kdp6) = [0, -1, -1, -1] := by decide

/-- C_rem = x3 - x4 is orthogonal to every restricted ambient class (and to K), with C_rem^2 = -2:
the hypercharge flux on C_rem has no Stuckelberg coupling to the ambient axions. -/
theorem hypercharge_massless :
    img.map (fun v => ip v crem) = [0, 0, 0, 0, 0] ∧ ip crem crem = -2 ∧ ip crem kdp6 = 0 := by decide

/-- 2 QLd and 2 LHu lie in L for B45 and C45: with the non-membership theorems, the R-parity-odd
operators sit in the order-2 class of Z4 (matter-parity pattern on the checked operators). -/
theorem b45_rpv_order_two : comb Bg0 Bg1 Bg2 Bg3 Bg4 (-2) (-6) (-14) (-17) 0 = ⟨-2, 4, -4⟩ ∧
    comb Bg0 Bg1 Bg2 Bg3 Bg4 0 2 4 5 0 = ⟨0, 2, -2⟩ := by decide
theorem c45_rpv_order_two : comb Cg0 Cg1 Cg2 Cg3 Cg4 (-8) (-28) (-60) (-75) 0 = ⟨-2, 0, 4⟩ ∧
    comb Cg0 Cg1 Cg2 Cg3 Cg4 0 2 4 5 0 = ⟨0, 0, 2⟩ := by decide

end Track21C
