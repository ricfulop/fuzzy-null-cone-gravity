/-
Wall 2 Formal Theorems: Non-String 4D Matrix Gravity Beyond Phase-Quenched Euclidean HMC
Pure Lean 4.36.0 Init only (no Mathlib). Zero sorry, zero warnings.
-/

namespace Wall2MatrixGravity

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -a := by omega
    have hnn : 0 ≤ (-a) * (-a) := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hnn
    exact hnn

/-- Weighted empirical measure moments over (weight, x) pairs. -/
def moment0 : List (Int × Int) → Int
  | [] => 0
  | (w, _) :: rest => w + moment0 rest

def moment2 : List (Int × Int) → Int
  | [] => 0
  | (w, x) :: rest => w * (x * x) + moment2 rest

def moment4 : List (Int × Int) → Int
  | [] => 0
  | (w, x) :: rest => w * ((x * x) * (x * x)) + moment4 rest

def hankelQuadSum (a b : Int) : List (Int × Int) → Int
  | [] => 0
  | (w, x) :: rest => w * ((a + b * (x * x)) * (a + b * (x * x))) + hankelQuadSum a b rest

def allWeightsNonneg : List (Int × Int) → Prop
  | [] => True
  | (w, _) :: rest => 0 ≤ w ∧ allWeightsNonneg rest

private theorem hankel_quad_sum_eq (a b : Int) :
    ∀ xs : List (Int × Int),
      a * a * moment0 xs + 2 * a * b * moment2 xs + b * b * moment4 xs = hankelQuadSum a b xs
  | [] => by simp [moment0, moment2, moment4, hankelQuadSum]
  | (w, x) :: rest => by
      have ih : a * a * moment0 rest + 2 * a * b * moment2 rest + b * b * moment4 rest =
          hankelQuadSum a b rest := hankel_quad_sum_eq a b rest
      simp only [moment0, moment2, moment4, hankelQuadSum]
      grind

private theorem hankel_quad_sum_nonneg (a b : Int) :
    ∀ xs : List (Int × Int), allWeightsNonneg xs → 0 ≤ hankelQuadSum a b xs
  | [], _ => by simp [hankelQuadSum]
  | (w, x) :: rest, ⟨hw, hrest⟩ => by
      have ih : 0 ≤ hankelQuadSum a b rest := hankel_quad_sum_nonneg a b rest hrest
      have hsq : 0 ≤ (a + b * (x * x)) * (a + b * (x * x)) := int_sq_nonneg (a + b * (x * x))
      have hterm : 0 ≤ w * ((a + b * (x * x)) * (a + b * (x * x))) := Int.mul_nonneg hw hsq
      simp only [hankelQuadSum]
      omega

/-- Theorem 1: Hankel 2x2 quadratic-form PSD soundness over any non-negative discrete measure. -/
theorem hankel_quadratic_form_nonneg (xs : List (Int × Int)) (hpos : allWeightsNonneg xs)
    (a b : Int) :
    0 ≤ a * a * moment0 xs + 2 * a * b * moment2 xs + b * b * moment4 xs := by
  rw [hankel_quad_sum_eq a b xs]
  exact hankel_quad_sum_nonneg a b xs hpos

/-- Theorem 2: Moment Cauchy-Schwarz inequality t2^2 <= t0 * t4 from Hankel PSD. -/
theorem hankel_moment_cauchy_schwarz (xs : List (Int × Int)) (hpos : allWeightsNonneg xs)
    (hm0 : 0 < moment0 xs) :
    moment2 xs * moment2 xs ≤ moment0 xs * moment4 xs := by
  have hq : 0 ≤ (moment2 xs) * (moment2 xs) * moment0 xs +
      2 * (moment2 xs) * (-moment0 xs) * moment2 xs +
      (-moment0 xs) * (-moment0 xs) * moment4 xs :=
    hankel_quadratic_form_nonneg xs hpos (moment2 xs) (-moment0 xs)
  have hid : (moment2 xs) * (moment2 xs) * moment0 xs +
      2 * (moment2 xs) * (-moment0 xs) * moment2 xs +
      (-moment0 xs) * (-moment0 xs) * moment4 xs =
      moment0 xs * (moment0 xs * moment4 xs - moment2 xs * moment2 xs) := by
    grind
  rw [hid] at hq
  rcases Int.le_total (moment2 xs * moment2 xs) (moment0 xs * moment4 xs) with h | h
  · exact h
  · have hcases : moment0 xs * moment4 xs = moment2 xs * moment2 xs ∨
        moment0 xs * moment4 xs < moment2 xs * moment2 xs := by omega
    rcases hcases with heq | hlt
    · omega
    · have hm0_ge1 : 1 ≤ moment0 xs := by omega
      have hdiff_ge1 : 1 ≤ moment2 xs * moment2 xs - moment0 xs * moment4 xs := by omega
      have hprod_ge1 : 1 ≤ moment0 xs * (moment2 xs * moment2 xs - moment0 xs * moment4 xs) := by
        have hmul : 0 ≤ (moment0 xs - 1) * (moment2 xs * moment2 xs - moment0 xs * moment4 xs - 1) :=
          Int.mul_nonneg (by omega) (by omega)
        have hid2 : moment0 xs * (moment2 xs * moment2 xs - moment0 xs * moment4 xs) =
            (moment0 xs - 1) * (moment2 xs * moment2 xs - moment0 xs * moment4 xs - 1) +
            (moment0 xs - 1) + (moment2 xs * moment2 xs - moment0 xs * moment4 xs - 1) + 1 := by
          grind
        omega
      have hneg_prod : moment0 xs * (moment0 xs * moment4 xs - moment2 xs * moment2 xs) =
          -(moment0 xs * (moment2 xs * moment2 xs - moment0 xs * moment4 xs)) := by
        grind
      omega

/-- Concrete 2x2 matrix over Z[i] = Int x Int to certify su(2) commutator trace identity. -/
structure GInt where
  re : Int
  im : Int
  deriving DecidableEq

def gintAdd (a b : GInt) : GInt := ⟨a.re + b.re, a.im + b.im⟩
def gintSub (a b : GInt) : GInt := ⟨a.re - b.re, a.im - b.im⟩
def gintMul (a b : GInt) : GInt := ⟨a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re⟩

structure Mat2C where
  a00 : GInt
  a01 : GInt
  a10 : GInt
  a11 : GInt

def mat2Mul (A B : Mat2C) : Mat2C :=
  ⟨gintAdd (gintMul A.a00 B.a00) (gintMul A.a01 B.a10),
   gintAdd (gintMul A.a00 B.a01) (gintMul A.a01 B.a11),
   gintAdd (gintMul A.a10 B.a00) (gintMul A.a11 B.a10),
   gintAdd (gintMul A.a10 B.a01) (gintMul A.a11 B.a11)⟩

def mat2Sub (A B : Mat2C) : Mat2C :=
  ⟨gintSub A.a00 B.a00, gintSub A.a01 B.a01, gintSub A.a10 B.a10, gintSub A.a11 B.a11⟩

def mat2Comm (A B : Mat2C) : Mat2C := mat2Sub (mat2Mul A B) (mat2Mul B A)

def mat2TrRe (A : Mat2C) : Int := A.a00.re + A.a11.re

def su2VecMat (x y z : Int) : Mat2C :=
  ⟨⟨z, 0⟩, ⟨x, -y⟩, ⟨x, y⟩, ⟨-z, 0⟩⟩

structure Vec3 where
  x : Int
  y : Int
  z : Int

def cross3 (a b : Vec3) : Vec3 :=
  ⟨a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x⟩

def normSq3 (v : Vec3) : Int := v.x * v.x + v.y * v.y + v.z * v.z

/-- Theorem 3: Exact 2x2 su(2) Pauli matrix commutator trace identity:
    -Re Tr([X(a), X(b)]^2) = 8 * |a x b|^2 >= 0. -/
theorem su2_matrix_comm_trace_eq_cross (a b : Vec3) :
    let X := su2VecMat a.x a.y a.z
    let Y := su2VecMat b.x b.y b.z
    let C := mat2Comm X Y
    (8 * normSq3 (cross3 a b) = -(mat2TrRe (mat2Mul C C))) ∧
    (0 ≤ -(mat2TrRe (mat2Mul C C))) := by
  intro X Y C
  have hid : 8 * normSq3 (cross3 a b) = -(mat2TrRe (mat2Mul C C)) := by
    simp only [X, Y, C, su2VecMat, mat2Comm, mat2Sub, mat2Mul, mat2TrRe,
               gintAdd, gintSub, gintMul, cross3, normSq3]
    grind
  have h1 : 0 ≤ (cross3 a b).x * (cross3 a b).x := int_sq_nonneg _
  have h2 : 0 ≤ (cross3 a b).y * (cross3 a b).y := int_sq_nonneg _
  have h3 : 0 ≤ (cross3 a b).z * (cross3 a b).z := int_sq_nonneg _
  refine ⟨hid, ?_⟩
  have hn : 0 ≤ normSq3 (cross3 a b) := by
    simp only [normSq3]
    omega
  omega

def eucYmAction (v0 v1 v2 v3 : Vec3) : Int :=
  normSq3 (cross3 v1 v2) + normSq3 (cross3 v1 v3) + normSq3 (cross3 v2 v3) +
  normSq3 (cross3 v0 v1) + normSq3 (cross3 v0 v2) + normSq3 (cross3 v0 v3)

def lorYmAction (v0 v1 v2 v3 : Vec3) : Int :=
  (normSq3 (cross3 v1 v2) + normSq3 (cross3 v1 v3) + normSq3 (cross3 v2 v3)) -
  (normSq3 (cross3 v0 v1) + normSq3 (cross3 v0 v2) + normSq3 (cross3 v0 v3))

private theorem normSq3_nonneg (v : Vec3) : 0 ≤ normSq3 v := by
  have hx : 0 ≤ v.x * v.x := int_sq_nonneg v.x
  have hy : 0 ≤ v.y * v.y := int_sq_nonneg v.y
  have hz : 0 ≤ v.z * v.z := int_sq_nonneg v.z
  simp only [normSq3]
  omega

/-- Theorem 4: Euclidean 4D Yang-Mills action is everywhere non-negative, while
    Lorentzian (-,+,+,+) Yang-Mills action is strictly indefinite with explicit
    constructive su(2) witness quadruples giving S_Lor < 0, S_Lor = 0, and S_Lor > 0. -/
theorem ym_euclidean_nonneg_vs_lorentzian_indefinite :
    (∀ v0 v1 v2 v3 : Vec3, 0 ≤ eucYmAction v0 v1 v2 v3) ∧
    (lorYmAction ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨0, 0, 0⟩ ⟨0, 0, 0⟩ = -1) ∧
    (lorYmAction ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨1, 0, 0⟩ ⟨0, 0, 0⟩ = 0) ∧
    (lorYmAction ⟨0, 0, 0⟩ ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨0, 0, 0⟩ = 1) := by
  refine ⟨?_, by decide, by decide, by decide⟩
  intro v0 v1 v2 v3
  have h12 : 0 ≤ normSq3 (cross3 v1 v2) := normSq3_nonneg _
  have h13 : 0 ≤ normSq3 (cross3 v1 v3) := normSq3_nonneg _
  have h23 : 0 ≤ normSq3 (cross3 v2 v3) := normSq3_nonneg _
  have h01 : 0 ≤ normSq3 (cross3 v0 v1) := normSq3_nonneg _
  have h02 : 0 ≤ normSq3 (cross3 v0 v2) := normSq3_nonneg _
  have h03 : 0 ≤ normSq3 (cross3 v0 v3) := normSq3_nonneg _
  simp only [eucYmAction]
  omega

/-- Theorem 5: Exact SO(3) Frobenius-quadrupole orthogonal decomposition (cleared by factor 6):
    6 * sum_{i,j} T_{ij}^2 = 2 * (Tr T)^2 + 3*(T11-T22)^2 + (T11+T22-2*T33)^2 + 12*(T12^2+T13^2+T23^2). -/
theorem so3_frobenius_quadrupole_decomposition (t11 t22 t33 t12 t13 t23 : Int) :
    let trT := t11 + t22 + t33
    let frobSq := t11 * t11 + t22 * t22 + t33 * t33 + 2 * (t12 * t12 + t13 * t13 + t23 * t23)
    let sixQ2 := 3 * ((t11 - t22) * (t11 - t22)) +
                 ((t11 + t22 - 2 * t33) * (t11 + t22 - 2 * t33)) +
                 12 * (t12 * t12 + t13 * t13 + t23 * t23)
    (6 * frobSq = 2 * (trT * trT) + sixQ2) ∧
    (0 ≤ sixQ2) ∧
    (2 * (trT * trT) ≤ 6 * frobSq) := by
  intro trT frobSq sixQ2
  have hid : 6 * frobSq = 2 * (trT * trT) + sixQ2 := by
    dsimp only [trT, frobSq, sixQ2]
    grind
  have hq1 : 0 ≤ (t11 - t22) * (t11 - t22) := int_sq_nonneg _
  have hq2 : 0 ≤ (t11 + t22 - 2 * t33) * (t11 + t22 - 2 * t33) := int_sq_nonneg _
  have hq3 : 0 ≤ t12 * t12 := int_sq_nonneg _
  have hq4 : 0 ≤ t13 * t13 := int_sq_nonneg _
  have hq5 : 0 ≤ t23 * t23 := int_sq_nonneg _
  have hqnonneg : 0 ≤ sixQ2 := by
    dsimp only [sixQ2]
    omega
  refine ⟨hid, hqnonneg, ?_⟩
  omega

/-- Theorem 6: Exact SO(3) isotropy equivalence: Q = 0 iff T = (Tr T / 3) * I_3. -/
theorem so3_quadrupole_zero_iff_isotropic (t11 t22 t33 t12 t13 t23 : Int) :
    let trT := t11 + t22 + t33
    (t11 - t22 = 0 ∧ t11 + t22 - 2 * t33 = 0 ∧ t12 = 0 ∧ t13 = 0 ∧ t23 = 0) ↔
    (3 * t11 = trT ∧ 3 * t22 = trT ∧ 3 * t33 = trT ∧ t12 = 0 ∧ t13 = 0 ∧ t23 = 0) := by
  intro trT
  dsimp only [trT]
  constructor
  · rintro ⟨h1, h2, h3, h4, h5⟩
    refine ⟨by omega, by omega, by omega, h3, h4, h5⟩
  · rintro ⟨h1, h2, h3, h4, h5, h6⟩
    refine ⟨by omega, by omega, h4, h5, h6⟩

/-- Finite-sum complex-phase ensemble: list of (w_re, w_im, obs). -/
def sumObs : List (Int × Int × Int) → Int
  | [] => 0
  | (_, _, o) :: rest => o + sumObs rest

def exactZRe : List (Int × Int × Int) → Int
  | [] => 0
  | (wr, _, _) :: rest => wr + exactZRe rest

def exactZIm : List (Int × Int × Int) → Int
  | [] => 0
  | (_, wi, _) :: rest => wi + exactZIm rest

def exactNumRe : List (Int × Int × Int) → Int
  | [] => 0
  | (wr, _, o) :: rest => wr * o + exactNumRe rest

def exactNumIm : List (Int × Int × Int) → Int
  | [] => 0
  | (_, wi, o) :: rest => wi * o + exactNumIm rest

def allModSqEq (m2 : Int) : List (Int × Int × Int) → Prop
  | [] => True
  | (wr, wi, _) :: rest => (wr * wr + wi * wi = m2) ∧ allModSqEq m2 rest

def pqNumUniform (modW : Int) : List (Int × Int × Int) → Int
  | [] => 0
  | (_, _, o) :: rest => modW * o + pqNumUniform modW rest

private theorem pq_num_eq_mul_sum_obs (modW : Int) :
    ∀ xs : List (Int × Int × Int), pqNumUniform modW xs = modW * sumObs xs
  | [] => by simp [pqNumUniform, sumObs]
  | (_, _, o) :: rest => by
      have ih : pqNumUniform modW rest = modW * sumObs rest := pq_num_eq_mul_sum_obs modW rest
      simp only [pqNumUniform, sumObs]
      grind

/-- Theorem 7: Complex-phase reweighting bias theorem & constructive Pythagorean witness.
    Any equal-modulus ensemble with zero unweighted observable sum satisfies <O>_PQ = 0,
    while the constructive witness [(5,0,2), (3,4,-1), (3,-4,-1)] (all |w|=5) has
    Z_PQ = 15 > 0, PQ numerator = 0, Z_exact = 11 > 0, and exact numerator = 4 != 0. -/
theorem complex_phase_reweighting_bias :
    (∀ (modW : Int) (xs : List (Int × Int × Int)),
      sumObs xs = 0 → pqNumUniform modW xs = 0) ∧
    (let w : List (Int × Int × Int) := [(5, 0, 2), (3, 4, -1), (3, -4, -1)]
     allModSqEq 25 w ∧
     pqNumUniform 5 w = 0 ∧
     exactZRe w = 11 ∧
     exactZIm w = 0 ∧
     exactNumRe w = 4 ∧
     exactNumIm w = 0) := by
  refine ⟨?_, ?_⟩
  · intro modW xs hs
    rw [pq_num_eq_mul_sum_obs modW xs, hs]
    exact Int.mul_zero modW
  · dsimp only
    refine ⟨?_, by decide, by decide, by decide, by decide, by decide⟩
    simp only [allModSqEq]
    refine ⟨by omega, by omega, by omega, trivial⟩

end Wall2MatrixGravity

#print axioms Wall2MatrixGravity.hankel_quadratic_form_nonneg
#print axioms Wall2MatrixGravity.hankel_moment_cauchy_schwarz
#print axioms Wall2MatrixGravity.su2_matrix_comm_trace_eq_cross
#print axioms Wall2MatrixGravity.ym_euclidean_nonneg_vs_lorentzian_indefinite
#print axioms Wall2MatrixGravity.so3_frobenius_quadrupole_decomposition
#print axioms Wall2MatrixGravity.so3_quadrupole_zero_iff_isotropic
#print axioms Wall2MatrixGravity.complex_phase_reweighting_bias
