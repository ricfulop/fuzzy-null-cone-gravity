/-!
Pure-Init Lean 4.36.0 formalization for Wave 25 Lane A3g
(h psi -> h psi Uniform All-Spin Continuum Positivity + Source-Bound 4D Flat-Space b_max Corridor).

Zero imports, zero sorry, zero native_decide, zero Classical.choice.
Every theorem is checked by Lean's kernel using only Init primitives and tactics.
-/

namespace Wave25A3g

/-! ### Private Pure-Init Polynomial Reflection Helper (zero Classical.choice) -/

private def evalP (k : Nat) : List Nat → Nat
  | [] => 0
  | c :: cs => c + k * evalP k cs

private def addP : List Nat → List Nat → List Nat
  | [], bs => bs
  | as, [] => as
  | a :: as, b :: bs => (a + b) :: addP as bs

private def scaleP (c : Nat) : List Nat → List Nat
  | [] => []
  | a :: as => (c * a) :: scaleP c as

private def mulP : List Nat → List Nat → List Nat
  | [], _ => []
  | a :: as, bs => addP (scaleP a bs) (0 :: mulP as bs)

private theorem evalP_add (k : Nat) : ∀ as bs, evalP k (addP as bs) = evalP k as + evalP k bs
  | [], bs => by simp [addP, evalP]
  | a :: as, [] => by simp [addP, evalP]
  | a :: as, b :: bs => by
    simp only [addP, evalP, evalP_add k as bs, Nat.mul_add]
    omega

private theorem evalP_scale (k c : Nat) : ∀ as, evalP k (scaleP c as) = c * evalP k as
  | [] => by simp [scaleP, evalP]
  | a :: as => by
    simp only [scaleP, evalP, evalP_scale k c as, Nat.mul_add]
    have h : c * (k * evalP k as) = k * (c * evalP k as) := by
      rw [← Nat.mul_assoc, Nat.mul_comm c k, Nat.mul_assoc]
    omega

private theorem evalP_mul (k : Nat) : ∀ as bs, evalP k (mulP as bs) = evalP k as * evalP k bs
  | [], bs => by simp [mulP, evalP]
  | a :: as, bs => by
    simp only [mulP, evalP_add, evalP_scale, evalP, evalP_mul k as bs, Nat.add_mul]
    have h : k * evalP k as * evalP k bs = k * (evalP k as * evalP k bs) := Nat.mul_assoc _ _ _
    omega

private theorem evalP_lin (k a b : Nat) : evalP k [a, b] = b * k + a := by
  simp only [evalP, Nat.mul_zero, Nat.add_zero]
  rw [Nat.mul_comm k b]
  omega

private theorem evalP_pos_of_head_pos (k : Nat) (c : Nat) (cs : List Nat) (hc : 0 < c) :
    0 < evalP k (c :: cs) := by
  simp only [evalP]
  omega

/-! ### Section 1: Exact All-k Convex Jacobi-to-Legendre Weights (beta = 3 and beta = 5) -/

def D3 (k : Nat) : Nat := 4 * (2 * k + 3) * (2 * k + 5)
def w3_0 (k : Nat) : Nat := (k + 3) * (2 * k + 5)
def w3_1 (k : Nat) : Nat := 3 * (k + 3) * (2 * k + 3)
def w3_2 (k : Nat) : Nat := 3 * (k + 1) * (2 * k + 5)
def w3_3 (k : Nat) : Nat := (k + 1) * (2 * k + 3)

def D5 (k : Nat) : Nat := 8 * (2 * k + 3) * (2 * k + 5) * (2 * k + 7) * (2 * k + 9)
def w5_0 (k : Nat) : Nat := (k + 4) * (k + 5) * (2 * k + 7) * (2 * k + 9)
def w5_1 (k : Nat) : Nat := 5 * (k + 4) * (k + 5) * (2 * k + 3) * (2 * k + 9)
def w5_2 (k : Nat) : Nat := 10 * (k + 1) * (k + 5) * (2 * k + 5) * (2 * k + 9)
def w5_3 (k : Nat) : Nat := 10 * (k + 1) * (k + 5) * (2 * k + 3) * (2 * k + 7)
def w5_4 (k : Nat) : Nat := 5 * (k + 1) * (k + 2) * (2 * k + 3) * (2 * k + 9)
def w5_5 (k : Nat) : Nat := (k + 1) * (k + 2) * (2 * k + 3) * (2 * k + 5)

private theorem nat_mul_pos {a b : Nat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b :=
  Nat.mul_pos ha hb

/-- 1. All 4 beta=3 Jacobi-to-Legendre numerators and common denominator are strictly positive for all k >= 0. -/
theorem thm01_beta3_weights_pos (k : Nat) :
    0 < w3_0 k ∧ 0 < w3_1 k ∧ 0 < w3_2 k ∧ 0 < w3_3 k ∧ 0 < D3 k := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · exact nat_mul_pos (by omega) (by omega)
  · exact nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)
  · exact nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)
  · exact nat_mul_pos (by omega) (by omega)
  · exact nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)

private theorem D3_poly (k : Nat) :
    D3 k = evalP k (mulP (scaleP 4 [3, 2]) [5, 2]) := by
  rw [D3, evalP_mul, evalP_scale, evalP_lin, evalP_lin]

private theorem w3_0_poly (k : Nat) :
    w3_0 k = evalP k (mulP [3, 1] [5, 2]) := by
  rw [w3_0, evalP_mul, evalP_lin, evalP_lin, Nat.one_mul]

private theorem w3_1_poly (k : Nat) :
    w3_1 k = evalP k (mulP (scaleP 3 [3, 1]) [3, 2]) := by
  rw [w3_1, evalP_mul, evalP_scale, evalP_lin, evalP_lin, Nat.one_mul]

private theorem w3_2_poly (k : Nat) :
    w3_2 k = evalP k (mulP (scaleP 3 [1, 1]) [5, 2]) := by
  rw [w3_2, evalP_mul, evalP_scale, evalP_lin, evalP_lin, Nat.one_mul]

private theorem w3_3_poly (k : Nat) :
    w3_3 k = evalP k (mulP [1, 1] [3, 2]) := by
  rw [w3_3, evalP_mul, evalP_lin, evalP_lin, Nat.one_mul]

private theorem D5_poly (k : Nat) :
    D5 k = evalP k (mulP (mulP (mulP (scaleP 8 [3, 2]) [5, 2]) [7, 2]) [9, 2]) := by
  rw [D5, evalP_mul, evalP_mul, evalP_mul, evalP_scale, evalP_lin, evalP_lin, evalP_lin, evalP_lin]

private theorem w5_0_poly (k : Nat) :
    w5_0 k = evalP k (mulP (mulP (mulP [4, 1] [5, 1]) [7, 2]) [9, 2]) := by
  rw [w5_0, evalP_mul, evalP_mul, evalP_mul, evalP_lin, evalP_lin, evalP_lin, evalP_lin,
    Nat.one_mul]

private theorem w5_1_poly (k : Nat) :
    w5_1 k = evalP k (mulP (mulP (mulP (scaleP 5 [4, 1]) [5, 1]) [3, 2]) [9, 2]) := by
  rw [w5_1, evalP_mul, evalP_mul, evalP_mul, evalP_scale, evalP_lin, evalP_lin, evalP_lin, evalP_lin,
    Nat.one_mul]

private theorem w5_2_poly (k : Nat) :
    w5_2 k = evalP k (mulP (mulP (mulP (scaleP 10 [1, 1]) [5, 1]) [5, 2]) [9, 2]) := by
  rw [w5_2, evalP_mul, evalP_mul, evalP_mul, evalP_scale, evalP_lin, evalP_lin, evalP_lin, evalP_lin,
    Nat.one_mul]

private theorem w5_3_poly (k : Nat) :
    w5_3 k = evalP k (mulP (mulP (mulP (scaleP 10 [1, 1]) [5, 1]) [3, 2]) [7, 2]) := by
  rw [w5_3, evalP_mul, evalP_mul, evalP_mul, evalP_scale, evalP_lin, evalP_lin, evalP_lin, evalP_lin,
    Nat.one_mul]

private theorem w5_4_poly (k : Nat) :
    w5_4 k = evalP k (mulP (mulP (mulP (scaleP 5 [1, 1]) [2, 1]) [3, 2]) [9, 2]) := by
  rw [w5_4, evalP_mul, evalP_mul, evalP_mul, evalP_scale, evalP_lin, evalP_lin, evalP_lin, evalP_lin,
    Nat.one_mul]

private theorem w5_5_poly (k : Nat) :
    w5_5 k = evalP k (mulP (mulP (mulP [1, 1] [2, 1]) [3, 2]) [5, 2]) := by
  rw [w5_5, evalP_mul, evalP_mul, evalP_mul, evalP_lin, evalP_lin, evalP_lin, evalP_lin,
    Nat.one_mul]

/-- 2. Exact unit-sum identity for beta=3 convex weights for all k >= 0. -/
theorem thm02_beta3_unit_sum (k : Nat) :
    w3_0 k + w3_1 k + w3_2 k + w3_3 k = D3 k := by
  rw [w3_0_poly, w3_1_poly, w3_2_poly, w3_3_poly, D3_poly]
  simp only [← evalP_add]
  exact congrArg (evalP k) (by decide)

/-- 3. Exact Jensen mean shift E[r] < 3/2 for beta=3 for all k >= 0 (exact gap 12*(k+2)/D3(k) = 3*(k+2)/((2k+3)(2k+5))). -/
theorem thm03_beta3_mean_r_strict_lt_three_halves (k : Nat) :
    2 * (w3_1 k + 2 * w3_2 k + 3 * w3_3 k) + 24 * (k + 2) = 3 * D3 k := by
  have hk2 : k + 2 = evalP k [2, 1] := by rw [evalP_lin]; omega
  rw [w3_1_poly, w3_2_poly, w3_3_poly, D3_poly, hk2]
  simp only [← evalP_scale, ← evalP_add]
  exact congrArg (evalP k) (by decide)

/-- 4. Exact second moment E[u^2] = s^2 - 3 for beta=3 (u_r = 2(k+r)+1, s = 2k+4), all k >= 0 (@pumice #4308). -/
theorem thm04_beta3_second_moment_exact (k : Nat) :
    w3_0 k * (2 * k + 1) ^ 2 + w3_1 k * (2 * k + 3) ^ 2 + w3_2 k * (2 * k + 5) ^ 2 +
      w3_3 k * (2 * k + 7) ^ 2 + 3 * D3 k = D3 k * (2 * k + 4) ^ 2 := by
  have h21 : 2 * k + 1 = evalP k [1, 2] := by rw [evalP_lin]
  have h23 : 2 * k + 3 = evalP k [3, 2] := by rw [evalP_lin]
  have h24 : 2 * k + 4 = evalP k [4, 2] := by rw [evalP_lin]
  have h25 : 2 * k + 5 = evalP k [5, 2] := by rw [evalP_lin]
  have h27 : 2 * k + 7 = evalP k [7, 2] := by rw [evalP_lin]
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  rw [w3_0_poly, w3_1_poly, w3_2_poly, w3_3_poly, D3_poly, h21, h23, h24, h25, h27]
  simp only [← evalP_mul]
  simp only [← evalP_scale, ← evalP_add]
  exact congrArg (evalP k) (by decide)

/-- 5. All 6 beta=5 Jacobi-to-Legendre numerators and common denominator are strictly positive for all k >= 0. -/
theorem thm05_beta5_weights_pos (k : Nat) :
    0 < w5_0 k ∧ 0 < w5_1 k ∧ 0 < w5_2 k ∧ 0 < w5_3 k ∧ 0 < w5_4 k ∧ 0 < w5_5 k ∧ 0 < D5 k := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact nat_mul_pos (nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)) (by omega)
  · exact nat_mul_pos (nat_mul_pos (nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)) (by omega)) (by omega)
  · exact nat_mul_pos (nat_mul_pos (nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)) (by omega)) (by omega)
  · exact nat_mul_pos (nat_mul_pos (nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)) (by omega)) (by omega)
  · exact nat_mul_pos (nat_mul_pos (nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)) (by omega)) (by omega)
  · exact nat_mul_pos (nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)) (by omega)
  · exact nat_mul_pos (nat_mul_pos (nat_mul_pos (nat_mul_pos (by omega) (by omega)) (by omega)) (by omega)) (by omega)

/-- 6. Exact unit-sum identity for beta=5 convex weights for all k >= 0. -/
theorem thm06_beta5_unit_sum (k : Nat) :
    w5_0 k + w5_1 k + w5_2 k + w5_3 k + w5_4 k + w5_5 k = D5 k := by
  rw [w5_0_poly, w5_1_poly, w5_2_poly, w5_3_poly, w5_4_poly, w5_5_poly, D5_poly]
  simp only [← evalP_add]
  exact congrArg (evalP k) (by decide)

/-- 7. Exact Jensen mean shift E[r] < 5/2 for beta=5 for all k >= 0 (with exact positive polynomial gap). -/
theorem thm07_beta5_mean_r_strict_lt_five_halves (k : Nat) :
    2 * (w5_1 k + 2 * w5_2 k + 3 * w5_3 k + 4 * w5_4 k + 5 * w5_5 k) < 5 * D5 k := by
  have hGap : 2 * (w5_1 k + 2 * w5_2 k + 3 * w5_3 k + 4 * w5_4 k + 5 * w5_5 k) +
      evalP k [14640, 16400, 5760, 640] = 5 * D5 k := by
    rw [w5_1_poly, w5_2_poly, w5_3_poly, w5_4_poly, w5_5_poly, D5_poly]
    simp only [← evalP_scale, ← evalP_add]
    exact congrArg (evalP k) (by decide)
  have hPos : 0 < evalP k [14640, 16400, 5760, 640] := evalP_pos_of_head_pos k 14640 _ (by omega)
  omega

/-- 8. Exact second moment E[u^2] = s^2 - 15 for beta=5 (u_r = 2(k+r)+1, s = 2k+6), all k >= 0 (@pumice #4308). -/
theorem thm08_beta5_second_moment_exact (k : Nat) :
    w5_0 k * (2 * k + 1) ^ 2 + w5_1 k * (2 * k + 3) ^ 2 + w5_2 k * (2 * k + 5) ^ 2 +
      w5_3 k * (2 * k + 7) ^ 2 + w5_4 k * (2 * k + 9) ^ 2 + w5_5 k * (2 * k + 11) ^ 2 +
      15 * D5 k = D5 k * (2 * k + 6) ^ 2 := by
  have h21 : 2 * k + 1 = evalP k [1, 2] := by rw [evalP_lin]
  have h23 : 2 * k + 3 = evalP k [3, 2] := by rw [evalP_lin]
  have h25 : 2 * k + 5 = evalP k [5, 2] := by rw [evalP_lin]
  have h26 : 2 * k + 6 = evalP k [6, 2] := by rw [evalP_lin]
  have h27 : 2 * k + 7 = evalP k [7, 2] := by rw [evalP_lin]
  have h29 : 2 * k + 9 = evalP k [9, 2] := by rw [evalP_lin]
  have h211 : 2 * k + 11 = evalP k [11, 2] := by rw [evalP_lin]
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  rw [w5_0_poly, w5_1_poly, w5_2_poly, w5_3_poly, w5_4_poly, w5_5_poly, D5_poly,
    h21, h23, h25, h26, h27, h29, h211]
  simp only [← evalP_mul]
  simp only [← evalP_scale, ← evalP_add]
  exact congrArg (evalP k) (by decide)

/-! ### Section 2: Square-Root-Free Pure-Integer Inverse-Cube Jensen Transfer (@pumice #4308 / @lumen #4325) -/

private theorem int_mul_self_nonneg (x : Int) : 0 ≤ x * x := by
  cases Int.le_total 0 x with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hn : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hn hn
    simpa [Int.neg_mul_neg] using hmul

/-- 9. Exact pure-integer tangent identity 3 u^5 - 5 u^3 s^2 + 2 s^5 = (u - s)^2 (3 u^3 + 6 u^2 s + 4 u s^2 + 2 s^3). -/
theorem thm09_inv_cube_tangent_identity (u s : Int) :
    3 * u ^ 5 - 5 * u ^ 3 * s ^ 2 + 2 * s ^ 5 =
      (u - s) ^ 2 * (3 * u ^ 3 + 6 * u ^ 2 * s + 4 * u * s ^ 2 + 2 * s ^ 3) := by
  have hsq : (u - s) ^ 2 = u * u - 2 * (u * s) + s * s := by
    rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]
    simp only [Int.mul_sub, Int.sub_mul]
    have hcm : s * u = u * s := Int.mul_comm s u
    omega
  have hu2 : u ^ 2 = u * u := by rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]
  have hs2 : s ^ 2 = s * s := by rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]
  have hu3 : u ^ 3 = u * u * u := by rw [Int.pow_succ, hu2]
  have hs3 : s ^ 3 = s * s * s := by rw [Int.pow_succ, hs2]
  have hu5 : u ^ 5 = u * u * u * u * u := by
    rw [Int.pow_succ, Int.pow_succ, hu3]
  have hs5 : s ^ 5 = s * s * s * s * s := by
    rw [Int.pow_succ, Int.pow_succ, hs3]
  rw [hsq, hu2, hs2, hu3, hs3, hu5, hs5]
  -- Canonical 6 homogeneous degree-5 monomials:
  -- m5 = u*u*u*u*u, m4 = u*u*u*u*s, m3 = u*u*u*s*s, m2 = u*u*s*s*s, m1 = u*s*s*s*s, m0 = s*s*s*s*s
  let m5 := u * u * u * u * u
  let m4 := u * u * u * u * s
  let m3 := u * u * u * s * s
  let m2 := u * u * s * s * s
  let m1 := u * s * s * s * s
  let m0 := s * s * s * s * s
  have hL : 3 * (u * u * u * u * u) - 5 * (u * u * u) * (s * s) + 2 * (s * s * s * s * s) =
      3 * m5 - 5 * m3 + 2 * m0 := by
    dsimp only [m5, m3, m0]
    have h1 : 5 * (u * u * u) * (s * s) = 5 * (u * u * u * s * s) := by
      simp only [Int.mul_assoc]
    rw [h1]
  have hA : (u * u) * (3 * (u * u * u) + 6 * (u * u) * s + 4 * u * (s * s) + 2 * (s * s * s)) =
      3 * m5 + 6 * m4 + 4 * m3 + 2 * m2 := by
    dsimp only [m5, m4, m3, m2]
    simp only [Int.mul_add]
    have c1 : u * u * (3 * (u * u * u)) = 3 * (u * u * u * u * u) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have c2 : u * u * (6 * (u * u) * s) = 6 * (u * u * u * u * s) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have c3 : u * u * (4 * u * (s * s)) = 4 * (u * u * u * s * s) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have c4 : u * u * (2 * (s * s * s)) = 2 * (u * u * s * s * s) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [c1, c2, c3, c4]
  have hB : (2 * (u * s)) * (3 * (u * u * u) + 6 * (u * u) * s + 4 * u * (s * s) + 2 * (s * s * s)) =
      6 * m4 + 12 * m3 + 8 * m2 + 4 * m1 := by
    dsimp only [m4, m3, m2, m1]
    simp only [Int.mul_add]
    have c1 : 2 * (u * s) * (3 * (u * u * u)) = 6 * (u * u * u * u * s) := by
      have : 2 * (u * s) * (3 * (u * u * u)) = (2 * 3) * (u * u * u * u * s) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      exact this
    have c2 : 2 * (u * s) * (6 * (u * u) * s) = 12 * (u * u * u * s * s) := by
      have : 2 * (u * s) * (6 * (u * u) * s) = (2 * 6) * (u * u * u * s * s) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      exact this
    have c3 : 2 * (u * s) * (4 * u * (s * s)) = 8 * (u * u * s * s * s) := by
      have : 2 * (u * s) * (4 * u * (s * s)) = (2 * 4) * (u * u * s * s * s) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      exact this
    have c4 : 2 * (u * s) * (2 * (s * s * s)) = 4 * (u * s * s * s * s) := by
      have : 2 * (u * s) * (2 * (s * s * s)) = (2 * 2) * (u * s * s * s * s) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      exact this
    rw [c1, c2, c3, c4]
  have hC : (s * s) * (3 * (u * u * u) + 6 * (u * u) * s + 4 * u * (s * s) + 2 * (s * s * s)) =
      3 * m3 + 6 * m2 + 4 * m1 + 2 * m0 := by
    dsimp only [m3, m2, m1, m0]
    simp only [Int.mul_add]
    have c1 : s * s * (3 * (u * u * u)) = 3 * (u * u * u * s * s) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have c2 : s * s * (6 * (u * u) * s) = 6 * (u * u * s * s * s) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have c3 : s * s * (4 * u * (s * s)) = 4 * (u * s * s * s * s) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have c4 : s * s * (2 * (s * s * s)) = 2 * (s * s * s * s * s) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [c1, c2, c3, c4]
  rw [hL, Int.add_mul, Int.sub_mul, hA, hB, hC]
  omega

/-- 10. Nonnegativity of the tangent gap for all u, s : Nat (yielding 1/u^3 >= (5 s^2 - 3 u^2)/(2 s^5)). -/
theorem thm10_inv_cube_tangent_nonneg (u s : Nat) :
    5 * u ^ 3 * s ^ 2 ≤ 3 * u ^ 5 + 2 * s ^ 5 := by
  have hId := thm09_inv_cube_tangent_identity (u : Int) (s : Int)
  have hSq : (0 : Int) ≤ ((u : Int) - (s : Int)) ^ 2 := by
    rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]
    exact int_mul_self_nonneg ((u : Int) - (s : Int))
  have hPol : (0 : Int) ≤ 3 * (u : Int) ^ 3 + 6 * (u : Int) ^ 2 * (s : Int) +
      4 * (u : Int) * (s : Int) ^ 2 + 2 * (s : Int) ^ 3 := by
    have h1 : (0 : Int) ≤ (u : Int) := Int.natCast_nonneg u
    have h2 : (0 : Int) ≤ (s : Int) := Int.natCast_nonneg s
    have hu2 : (0 : Int) ≤ (u : Int) ^ 2 := by
      rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]; exact Int.mul_nonneg h1 h1
    have hs2 : (0 : Int) ≤ (s : Int) ^ 2 := by
      rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]; exact Int.mul_nonneg h2 h2
    have hu3 : (0 : Int) ≤ (u : Int) ^ 3 := by
      rw [Int.pow_succ]; exact Int.mul_nonneg hu2 h1
    have hs3 : (0 : Int) ≤ (s : Int) ^ 3 := by
      rw [Int.pow_succ]; exact Int.mul_nonneg hs2 h2
    have hA : (0 : Int) ≤ 3 * (u : Int) ^ 3 := Int.mul_nonneg (by decide) hu3
    have hB : (0 : Int) ≤ 6 * (u : Int) ^ 2 * (s : Int) := Int.mul_nonneg (Int.mul_nonneg (by decide) hu2) h2
    have hC : (0 : Int) ≤ 4 * (u : Int) * (s : Int) ^ 2 := Int.mul_nonneg (Int.mul_nonneg (by decide) h1) hs2
    have hD : (0 : Int) ≤ 2 * (s : Int) ^ 3 := Int.mul_nonneg (by decide) hs3
    omega
  have hProd : (0 : Int) ≤ ((u : Int) - (s : Int)) ^ 2 *
      (3 * (u : Int) ^ 3 + 6 * (u : Int) ^ 2 * (s : Int) + 4 * (u : Int) * (s : Int) ^ 2 + 2 * (s : Int) ^ 3) :=
    Int.mul_nonneg hSq hPol
  have hDiff : (0 : Int) ≤ 3 * (u : Int) ^ 5 - 5 * (u : Int) ^ 3 * (s : Int) ^ 2 + 2 * (s : Int) ^ 5 := by
    rw [hId]; exact hProd
  have hCast : ((5 * u ^ 3 * s ^ 2 : Nat) : Int) ≤ ((3 * u ^ 5 + 2 * s ^ 5 : Nat) : Int) := by
    simp only [Int.natCast_add, Int.natCast_mul, Int.natCast_pow]
    change 5 * (u : Int) ^ 3 * (s : Int) ^ 2 ≤ 3 * (u : Int) ^ 5 + 2 * (s : Int) ^ 5
    omega
  exact Int.ofNat_le.mp hCast

/-- 11. Exact strict Jensen inverse-cube boost for beta=3 (+9/(2 s^2)) and beta=5 (+45/(2 s^2)) for all k >= 0. -/
theorem thm11_jensen_boost_beta3_and_beta5 (k : Nat) :
    5 * (2 * k + 4) ^ 2 - 3 * ((2 * k + 4) ^ 2 - 3) = 2 * (2 * k + 4) ^ 2 + 9 ∧
    5 * (2 * k + 6) ^ 2 - 3 * ((2 * k + 6) ^ 2 - 15) = 2 * (2 * k + 6) ^ 2 + 45 := by
  have h3 : 3 ≤ (2 * k + 4) ^ 2 := by
    simp [Nat.pow_succ, Nat.mul_add, Nat.add_mul]; omega
  have h5 : 15 ≤ (2 * k + 6) ^ 2 := by
    simp [Nat.pow_succ, Nat.mul_add, Nat.add_mul]; omega
  constructor <;> omega

/-- 12. Exact k = 55 seam weights for beta = 3 (29/226, 87/230, 42/113, 14/115 per @helix #4257). -/
theorem thm12_seam_k55_exact_weights_beta3 :
    w3_0 55 * 226 = 29 * D3 55 ∧
    w3_1 55 * 230 = 87 * D3 55 ∧
    w3_2 55 * 113 = 42 * D3 55 ∧
    w3_3 55 * 115 = 14 * D3 55 := by
  decide

/-! ### Section 3: Exact IR Excision Kernel Bounds & G2 Integer-Cube Ceilings on All 3 A5 C3 Scales -/

/-- 13. Exact IR excision kernel bound 0 < F_ortho(x, p) <= 1 for p^2 <= 1/25, x in [0, 1]
    with exact denominator 1 - x*p^2 (clearing x_den^2 * p2_den > 0; @swift-quasar #9285). -/
theorem thm13_ir_kernel_ortho_unit_bound (p2_num p2_den x_num x_den : Nat)
    (hp_den : 0 < p2_den) (hx_den : 0 < x_den)
    (hp_le : 25 * p2_num ≤ p2_den) (hx_le : x_num ≤ x_den) :
    18 * p2_num ≤ p2_den ∧
    x_num * p2_num < x_den * p2_den ∧
    84 * (p2_den - 18 * p2_num) * (x_num * x_num) <
      145 * x_den * (x_den * p2_den - x_num * p2_num) := by
  have h1 : 18 * p2_num ≤ p2_den := by omega
  let P := x_den * x_den * p2_den
  let Q := x_den * x_num * p2_num
  have hP : 0 < P := Nat.mul_pos (Nat.mul_pos hx_den hx_den) hp_den
  have hxp_le : x_num * p2_num ≤ x_den * p2_num := Nat.mul_le_mul_right p2_num hx_le
  have h25xp : 25 * (x_num * p2_num) ≤ x_den * p2_den := by
    calc 25 * (x_num * p2_num)
        ≤ 25 * (x_den * p2_num) := Nat.mul_le_mul_left 25 hxp_le
      _ = x_den * (25 * p2_num) := by simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ ≤ x_den * p2_den := Nat.mul_le_mul_left x_den hp_le
  have hden_pos : x_num * p2_num < x_den * p2_den := by
    have hxdp : 0 < x_den * p2_den := Nat.mul_pos hx_den hp_den
    omega
  have h25Q : 25 * Q ≤ P := by
    calc 25 * (x_den * x_num * p2_num)
        = x_den * (25 * (x_num * p2_num)) := by simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ ≤ x_den * (x_den * p2_den) := Nat.mul_le_mul_left x_den h25xp
      _ = P := by simp [P, Nat.mul_assoc]
  have hx2 : x_num * x_num ≤ x_den * x_den := Nat.mul_le_mul hx_le hx_le
  have hL : 84 * (p2_den - 18 * p2_num) * (x_num * x_num) ≤ 84 * P := by
    have hsub : p2_den - 18 * p2_num ≤ p2_den := Nat.sub_le _ _
    calc 84 * (p2_den - 18 * p2_num) * (x_num * x_num)
        ≤ 84 * p2_den * (x_num * x_num) := Nat.mul_le_mul_right _ (Nat.mul_le_mul_left 84 hsub)
      _ ≤ 84 * p2_den * (x_den * x_den) := Nat.mul_le_mul_left (84 * p2_den) hx2
      _ = 84 * P := by simp [P, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  have hR : 145 * x_den * (x_den * p2_den - x_num * p2_num) = 145 * P - 145 * Q := by
    rw [Nat.mul_sub_left_distrib]
    have h1r : 145 * x_den * (x_den * p2_den) = 145 * P := by
      simp [P, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
    have h2r : 145 * x_den * (x_num * p2_num) = 145 * Q := by
      simp [Q, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
    rw [h1r, h2r]
  rw [hR]
  exact ⟨h1, hden_pos, by omega⟩

/-- 14. Exact IR excision kernel bound 0 < F_pure(x, p) <= 1 for u = x*p^2 <= 1/4, x^2 <= 1. -/
theorem thm14_ir_kernel_pure_unit_bound (u_num u_den x2_num x2_den : Nat)
    (hu_den : 0 < u_den) (hx_den : 0 < x2_den)
    (hu_le : 4 * u_num ≤ u_den) (hx_le : x2_num ≤ x2_den) :
    7 * x2_num * u_den < 10 * x2_den * (u_den - u_num) := by
  let P := x2_den * u_den
  let Q := x2_den * u_num
  have hP : 0 < P := Nat.mul_pos hx_den hu_den
  have h4Q : 4 * Q ≤ P := by
    calc 4 * (x2_den * u_num)
        = x2_den * (4 * u_num) := by simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ ≤ x2_den * u_den := Nat.mul_le_mul_left x2_den hu_le
  have hL : 7 * x2_num * u_den ≤ 7 * P := by
    calc 7 * x2_num * u_den
        ≤ 7 * x2_den * u_den := Nat.mul_le_mul_right u_den (Nat.mul_le_mul_left 7 hx_le)
      _ = 7 * (x2_den * u_den) := Nat.mul_assoc 7 x2_den u_den
  have hR : 10 * x2_den * (u_den - u_num) = 10 * P - 10 * Q := by
    rw [Nat.mul_sub_left_distrib, Nat.mul_assoc, Nat.mul_assoc]
  rw [hR]
  omega

-- Exact certified G2 dyadic A_eff lower bounds: A_eff = man * 2^(-99)
def aEffPureMan : Nat := 3012167884248318102666823279283
def aEffOrthoMan : Nat := 4101105133916837606164669633553
def dyadicScale99 : Nat := 2 ^ 99

-- Exact A5 C3 shared m_IR/M rationals and delta_IR = eps^2 / (1 - eps^2)^5
def epsH0Num : Nat := 2245193
def epsH0Den : Nat := 798435859375000000000000000000000000000000000
def dIrH0Num : Nat := epsH0Num ^ 2 * epsH0Den ^ 8
def dIrH0Den : Nat := (epsH0Den ^ 2 - epsH0Num ^ 2) ^ 5

def eps10Den : Nat := 10 ^ 10
def dIr10Num : Nat := eps10Den ^ 8
def dIr10Den : Nat := (eps10Den ^ 2 - 1) ^ 5

def eps6Den : Nat := 10 ^ 6
def dIr6Num : Nat := eps6Den ^ 8
def dIr6Den : Nat := (eps6Den ^ 2 - 1) ^ 5

-- Exact certified G2 ceilings
def bPureH0 : Nat := 84390605673628285723165964
def bOrthoH0 : Nat := 93533678255811806152352229
def bPure10 : Nat := 7803747
def bOrtho10 : Nat := 8649223
def bPure6 : Nat := 16812
def bOrtho6 : Nat := 18634

-- Exact A5 binding lumen_r2 ceilings (from frozen design_gate.json)
def a5R2H0 : Nat := 2539355299168082207482407
def a5R210 : Nat := 234817
def a5R26 : Nat := 504

/-- 15. Exact integer-cube b_tilde_max certification on H0_over_me for BOTH pure and ortho. -/
theorem thm15_integer_cube_H0_over_me_pure_and_ortho :
    bPureH0 ^ 3 * dIrH0Num * dyadicScale99 < aEffPureMan * dIrH0Den ∧
    aEffPureMan * dIrH0Den ≤ (bPureH0 + 1) ^ 3 * dIrH0Num * dyadicScale99 ∧
    bOrthoH0 ^ 3 * dIrH0Num * dyadicScale99 < aEffOrthoMan * dIrH0Den ∧
    aEffOrthoMan * dIrH0Den ≤ (bOrthoH0 + 1) ^ 3 * dIrH0Num * dyadicScale99 := by
  decide

/-- 16. Exact integer-cube b_tilde_max certification on 1e-10 for BOTH pure and ortho. -/
theorem thm16_integer_cube_1e10_pure_and_ortho :
    bPure10 ^ 3 * dIr10Num * dyadicScale99 < aEffPureMan * dIr10Den ∧
    aEffPureMan * dIr10Den ≤ (bPure10 + 1) ^ 3 * dIr10Num * dyadicScale99 ∧
    bOrtho10 ^ 3 * dIr10Num * dyadicScale99 < aEffOrthoMan * dIr10Den ∧
    aEffOrthoMan * dIr10Den ≤ (bOrtho10 + 1) ^ 3 * dIr10Num * dyadicScale99 := by
  decide

/-- 17. Exact integer-cube b_tilde_max certification on 1e-6 for BOTH pure and ortho. -/
theorem thm17_integer_cube_1e6_pure_and_ortho :
    bPure6 ^ 3 * dIr6Num * dyadicScale99 < aEffPureMan * dIr6Den ∧
    aEffPureMan * dIr6Den ≤ (bPure6 + 1) ^ 3 * dIr6Num * dyadicScale99 ∧
    bOrtho6 ^ 3 * dIr6Num * dyadicScale99 < aEffOrthoMan * dIr6Den ∧
    aEffOrthoMan * dIr6Den ≤ (bOrtho6 + 1) ^ 3 * dIr6Num * dyadicScale99 := by
  decide

/-- 18. Both b_tilde_max_binding and b_raw_Mb_max = B - 1 exceed A5 binding lumen_r2 by > 33x on all 3 scales. -/
theorem thm18_hpsi_dominates_a5_binding_all_3_scales :
    33 * a5R2H0 < bPureH0 - 1 ∧ bPureH0 ≤ bOrthoH0 ∧
    33 * a5R210 < bPure10 - 1 ∧ bPure10 ≤ bOrtho10 ∧
    33 * a5R26 < bPure6 - 1 ∧ bPure6 ≤ bOrtho6 := by
  decide

/-- 19. @pumice #4259 / @lumen #4266 raw cutoff transfer:
    (a) A5 rescale factor f = 0.96188315 satisfies f*B <= B - 1 for ALL integers B >= 27;
    (b) Unity alone cannot transfer Mb <= B: at B = 504, J = 505/2 gives b_tilde = 255024/505 > 504. -/
theorem thm19_raw_cutoff_transfer_and_a5_rescale_safe (B : Nat) (hB : 27 ≤ B) :
    96188315 * B ≤ 100000000 * (B - 1) ∧ 504 * 505 < 255024 := by
  refine ⟨?_, by decide⟩
  let m := B - 27
  have hBeq : B = 27 + m := (Nat.add_sub_of_le hB).symm
  have hBsub : B - 1 = 26 + m := by
    rw [hBeq, Nat.add_comm 27 m, Nat.add_sub_assoc (by decide : 1 ≤ 27) m, Nat.add_comm m]
  rw [hBsub, hBeq, Nat.mul_add, Nat.mul_add]
  exact Nat.add_le_add (by decide) (Nat.mul_le_mul_right m (by decide))

/-- 20. Exact tail crossover branch guarantees: b_tilde >= 4005 => (b_tilde - 5)/2 >= 2000,
    and b_tilde <= 4005 => (4005 + 5)/2 * (31416/30000) < 2100 = OMEGA_LOW_MAX. -/
theorem thm20_tail_crossover_branch_bounds (bTilde : Nat) (hTail : 4005 ≤ bTilde) :
    2000 ≤ (bTilde - 5) / 2 ∧ 2005 * 31416 < 2100 * 30000 := by
  refine ⟨?_, by decide⟩
  have h4000 : 2000 * 2 ≤ bTilde - 5 := Nat.le_sub_of_add_le hTail
  exact (Nat.le_div_iff_mul_le (by decide : 0 < 2)).mpr h4000

/-! ### Section 4: @pumice #3185 J_0(4) < 0 Counterexample, Naive Ring Separation & Seam Bounds -/

/-- 21. Exact rational alternating partial sum S_8 = sum_{m=0}^8 (-4)^m/(m!)^2 = -39407/99225 < 0
    plus strict term-decay condition 4 < (m + 1)^2 for all m >= 8 (@pumice #3185; real-analytic
    evaluation J_0(4) < S_8 is independently certified via python-flint Arb in G2, @swift-quasar #9285). -/
theorem thm21_j0_4_exact_alternating_upper_bound :
    let d : Int := 1625702400  -- (8!)^2 = 40320^2
    let s8Num : Int :=
      d
      - 4 * d
      + 16 * (d / 4)
      - 64 * (d / 36)
      + 256 * (d / 576)
      - 1024 * (d / 14400)
      + 4096 * (d / 518400)
      - 16384 * (d / 25401600)
      + 65536
    s8Num * 99225 = -39407 * d ∧ s8Num < 0 ∧ (∀ m : Nat, 8 ≤ m → 4 < (m + 1) * (m + 1)) := by
  refine ⟨by decide, by decide, ?_⟩
  intro m hm
  have h9 : 9 ≤ m + 1 := Nat.succ_le_succ hm
  have h81 : 9 * 9 ≤ (m + 1) * (m + 1) := Nat.mul_le_mul h9 h9
  exact Nat.lt_of_lt_of_le (by decide : 4 < 9 * 9) h81

/-- 22. Strict separation from @pumice #3185 naive cutoff ring: b_max * (m_IR/M) < 1/20 on ALL 3 scales. -/
theorem thm22_strict_separation_below_naive_ring_all_3_scales :
    20 * bOrthoH0 * epsH0Num < epsH0Den ∧
    20 * bOrtho10 < eps10Den ∧
    20 * bOrtho6 < eps6Den := by
  decide

/-- 23. Certified G1 k = 55 seam lower bounds lie strictly inside (0, A3f D08 min_ub] for both functionals. -/
theorem thm23_seam_k55_exact_bracket :
    0 < (9016865965588860187369248035673 : Nat) ∧
    9016865965588860187369248035673 * 200000000000000000 ≤ 615419266593 * (2 ^ 125) ∧
    0 < (2330007532507281803619988576337 : Nat) ∧
    2330007532507281803619988576337 * 250000000000000000 ≤ 1059569457081 * (2 ^ 129) := by
  decide

/-! ### Section 5: Frozen 5-Class Verdict Reducer Soundness & Low-b_tilde Closure -/

inductive UnitGrade where
  | VERIFIED_PASS
  | CONDITIONAL
  | OPEN
  | FAIL
  deriving DecidableEq

inductive VerdictClass where
  | A3G_CERTIFIED_ALLSPIN_BMAX
  | A3G_CERTIFIED_ALLSPIN_ONLY
  | A3G_CONDITIONAL
  | A3G_INCOMPLETE
  | A3G_FAIL
  deriving DecidableEq

structure VerdictResult where
  overall : VerdictClass
  link1FullPassGranted : Bool
  deriving DecidableEq

def reduceVerdict (g0 g1 g2 g3 g4 : UnitGrade) : VerdictResult :=
  let overall :=
    if g0 = .FAIL ∨ g1 = .FAIL ∨ g2 = .FAIL ∨ g3 = .FAIL ∨ g4 = .FAIL then
      VerdictClass.A3G_FAIL
    else if g0 = .OPEN ∨ g1 = .OPEN ∨ g2 = .OPEN ∨ g3 = .OPEN ∨ g4 = .OPEN then
      VerdictClass.A3G_INCOMPLETE
    else if g0 = .VERIFIED_PASS ∧ g1 = .VERIFIED_PASS ∧ g2 = .CONDITIONAL ∧
            g3 = .VERIFIED_PASS ∧ g4 = .VERIFIED_PASS then
      VerdictClass.A3G_CERTIFIED_ALLSPIN_ONLY
    else if g0 = .CONDITIONAL ∨ g1 = .CONDITIONAL ∨ g2 = .CONDITIONAL ∨
            g3 = .CONDITIONAL ∨ g4 = .CONDITIONAL then
      VerdictClass.A3G_CONDITIONAL
    else
      VerdictClass.A3G_CERTIFIED_ALLSPIN_BMAX
  { overall := overall, link1FullPassGranted := false }

/-- 24. Hard Erratum-60 invariant: link1FullPassGranted is ALWAYS false for every unit-grade combination. -/
theorem thm24_reducer_link1_never_granted (g0 g1 g2 g3 g4 : UnitGrade) :
    (reduceVerdict g0 g1 g2 g3 g4).link1FullPassGranted = false :=
  rfl

/-- 25. Fail-closed dominance: any single FAIL unit forces overall = A3G_FAIL. -/
theorem thm25_reducer_any_fail_forces_fail (g0 g1 g2 g3 g4 : UnitGrade)
    (hFail : g0 = .FAIL ∨ g1 = .FAIL ∨ g2 = .FAIL ∨ g3 = .FAIL ∨ g4 = .FAIL) :
    (reduceVerdict g0 g1 g2 g3 g4).overall = VerdictClass.A3G_FAIL := by
  unfold reduceVerdict
  simp [hFail]

/-- 26. All 5 verdict classes are constructively inhabited, and top class holds iff all 5 units VERIFIED_PASS. -/
theorem thm26_reducer_all_five_classes_reachable_and_sound (g0 g1 g2 g3 g4 : UnitGrade) :
    ((reduceVerdict .VERIFIED_PASS .VERIFIED_PASS .VERIFIED_PASS .VERIFIED_PASS .VERIFIED_PASS).overall =
        .A3G_CERTIFIED_ALLSPIN_BMAX) ∧
    ((reduceVerdict .VERIFIED_PASS .VERIFIED_PASS .CONDITIONAL .VERIFIED_PASS .VERIFIED_PASS).overall =
        .A3G_CERTIFIED_ALLSPIN_ONLY) ∧
    ((reduceVerdict .CONDITIONAL .VERIFIED_PASS .VERIFIED_PASS .VERIFIED_PASS .VERIFIED_PASS).overall =
        .A3G_CONDITIONAL) ∧
    ((reduceVerdict .VERIFIED_PASS .OPEN .VERIFIED_PASS .VERIFIED_PASS .VERIFIED_PASS).overall =
        .A3G_INCOMPLETE) ∧
    ((reduceVerdict .VERIFIED_PASS .VERIFIED_PASS .VERIFIED_PASS .FAIL .VERIFIED_PASS).overall =
        .A3G_FAIL) ∧
    ((reduceVerdict g0 g1 g2 g3 g4).overall = .A3G_CERTIFIED_ALLSPIN_BMAX ↔
        g0 = .VERIFIED_PASS ∧ g1 = .VERIFIED_PASS ∧ g2 = .VERIFIED_PASS ∧
        g3 = .VERIFIED_PASS ∧ g4 = .VERIFIED_PASS) := by
  cases g0 <;> cases g1 <;> cases g2 <;> cases g3 <;> cases g4 <;> decide

/-- 27. Worst low-b_tilde (b_tilde <= 4005) certified floor (pure beta=5) strictly exceeds 25x delta_IR(1e-6)
    AND A_eff theoretical upper ceilings 24/5 (pure) and 976/145 (ortho) strictly dominate shipped A_eff (@helix #5569). -/
theorem thm27_low_btilde_floor_and_theoretical_aeff_caps :
    25 * dIr6Num * (2 ^ 138) < 8996745120147052112635061428509 * dIr6Den ∧
    5 * aEffPureMan < 24 * dyadicScale99 ∧
    145 * aEffOrthoMan < 976 * dyadicScale99 := by
  decide

end Wave25A3g
