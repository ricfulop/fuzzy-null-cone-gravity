namespace Wave9Wall2

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -a := by omega
    have hnn : 0 ≤ (-a) * (-a) := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hnn
    exact hnn

structure Mat2 (R : Type) where
  a00 : R
  a01 : R
  a10 : R
  a11 : R

def m2Add (A B : Mat2 Int) : Mat2 Int :=
  ⟨A.a00 + B.a00, A.a01 + B.a01, A.a10 + B.a10, A.a11 + B.a11⟩

def m2Scale (c : Int) (A : Mat2 Int) : Mat2 Int :=
  ⟨c * A.a00, c * A.a01, c * A.a10, c * A.a11⟩

def m2Mul (A B : Mat2 Int) : Mat2 Int :=
  ⟨A.a00 * B.a00 + A.a01 * B.a10, A.a00 * B.a01 + A.a01 * B.a11,
   A.a10 * B.a00 + A.a11 * B.a10, A.a10 * B.a01 + A.a11 * B.a11⟩

def m2Det (A : Mat2 Int) : Int := A.a00 * A.a11 - A.a01 * A.a10

def m2Tr (A : Mat2 Int) : Int := A.a00 + A.a11

def m2Adj (A : Mat2 Int) : Mat2 Int :=
  ⟨A.a11, -A.a01, -A.a10, A.a00⟩

def m2FrobSq (A : Mat2 Int) : Int :=
  A.a00 * A.a00 + A.a01 * A.a01 + A.a10 * A.a10 + A.a11 * A.a11

theorem m2_det_mul (A B : Mat2 Int) : m2Det (m2Mul A B) = m2Det A * m2Det B := by
  dsimp only [m2Det, m2Mul]
  grind

/-- Theorem 1: Holomorphic Jacobi first-variation identity, SL(2) gauge conjugation invariance,
    and exact adjoint-matrix skew-symmetry for totally antisymmetric structure constants. -/
theorem holomorphic_jacobi_and_sl2_invariance
    (M B P Q : Mat2 Int) (eps : Int) (hPQ : m2Det P * m2Det Q = 1)
    (f : Nat → Nat → Nat → Int)
    (hf_skew : ∀ i j c : Nat, f j i c = -f i j c)
    (z : Nat → Int) :
    (m2Det (m2Add M (m2Scale eps B)) =
      m2Det M + eps * m2Tr (m2Mul (m2Adj M) B) + eps * eps * m2Det B) ∧
    (m2Det (m2Mul (m2Mul P M) Q) = m2Det M) ∧
    (∀ i j c : Nat, (-f j i c * z c) = -(-f i j c * z c)) := by
  refine ⟨?_, ?_, ?_⟩
  · dsimp only [m2Det, m2Add, m2Scale, m2Tr, m2Mul, m2Adj]
    grind
  · rw [m2_det_mul, m2_det_mul]
    have hassoc : m2Det P * m2Det M * m2Det Q = (m2Det P * m2Det Q) * m2Det M := by grind
    rw [hassoc, hPQ, Int.one_mul]
  · intro i j c
    rw [hf_skew i j c]
    grind

structure Vec2 where
  x : Int
  y : Int

def v2NormSq (v : Vec2) : Int := v.x * v.x + v.y * v.y

def m2Apply (A : Mat2 Int) (v : Vec2) : Vec2 :=
  ⟨A.a00 * v.x + A.a01 * v.y, A.a10 * v.x + A.a11 * v.y⟩

private theorem m2_adj_mul_self (A : Mat2 Int) (v : Vec2) :
    m2Apply (m2Adj A) (m2Apply A v) = ⟨m2Det A * v.x, m2Det A * v.y⟩ := by
  dsimp only [m2Apply, m2Adj, m2Det]
  have h1 : A.a11 * (A.a00 * v.x + A.a01 * v.y) + -A.a01 * (A.a10 * v.x + A.a11 * v.y) =
      (A.a00 * A.a11 - A.a01 * A.a10) * v.x := by grind
  have h2 : -A.a10 * (A.a00 * v.x + A.a01 * v.y) + A.a00 * (A.a10 * v.x + A.a11 * v.y) =
      (A.a00 * A.a11 - A.a01 * A.a10) * v.y := by grind
  rw [h1, h2]

private theorem m2_cauchy_schwarz_frob (A : Mat2 Int) (w : Vec2) :
    v2NormSq (m2Apply A w) ≤ m2FrobSq A * v2NormSq w := by
  dsimp only [v2NormSq, m2Apply, m2FrobSq]
  have hdiff :
      (A.a00 * A.a00 + A.a01 * A.a01 + A.a10 * A.a10 + A.a11 * A.a11) * (w.x * w.x + w.y * w.y) -
      ((A.a00 * w.x + A.a01 * w.y) * (A.a00 * w.x + A.a01 * w.y) +
       (A.a10 * w.x + A.a11 * w.y) * (A.a10 * w.x + A.a11 * w.y)) =
      (A.a00 * w.y - A.a01 * w.x) * (A.a00 * w.y - A.a01 * w.x) +
      (A.a10 * w.y - A.a11 * w.x) * (A.a10 * w.y - A.a11 * w.x) := by
    grind
  have h1 := int_sq_nonneg (A.a00 * w.y - A.a01 * w.x)
  have h2 := int_sq_nonneg (A.a10 * w.y - A.a11 * w.x)
  omega

/-- Theorem 2: Exact inverse-gap singular-drift bound (cleared of division by det M):
    if nonzero v witnesses ||M v||^2 <= s^2 ||v||^2, then
      s^2 * ||adj(M)||_F^2 >= (det M)^2,
    i.e., ||M^{-1}||_F >= 1 / |s|, forcing drift blowup as sigma_min -> 0. -/
theorem singular_drift_inverse_gap_bound
    (M : Mat2 Int) (v : Vec2) (sSq : Int)
    (hv_pos : 0 < v2NormSq v)
    (hs : v2NormSq (m2Apply M v) ≤ sSq * v2NormSq v) :
    (m2Det M * m2Det M) ≤ sSq * m2FrobSq (m2Adj M) := by
  have hadj := m2_adj_mul_self M v
  have hnorm_lhs : v2NormSq (m2Apply (m2Adj M) (m2Apply M v)) =
      (m2Det M * m2Det M) * v2NormSq v := by
    rw [hadj]
    dsimp only [v2NormSq]
    grind
  have hcs := m2_cauchy_schwarz_frob (m2Adj M) (m2Apply M v)
  have hfrob_nonneg : 0 ≤ m2FrobSq (m2Adj M) := by
    dsimp only [m2FrobSq, m2Adj]
    have h1 := int_sq_nonneg M.a11
    have h2 := int_sq_nonneg (-M.a01)
    have h3 := int_sq_nonneg (-M.a10)
    have h4 := int_sq_nonneg M.a00
    omega
  have hmul : m2FrobSq (m2Adj M) * v2NormSq (m2Apply M v) ≤
      m2FrobSq (m2Adj M) * (sSq * v2NormSq v) :=
    Int.mul_le_mul_of_nonneg_left hs hfrob_nonneg
  have hcomb : (m2Det M * m2Det M) * v2NormSq v ≤ (sSq * m2FrobSq (m2Adj M)) * v2NormSq v := by
    have hr : m2FrobSq (m2Adj M) * (sSq * v2NormSq v) = (sSq * m2FrobSq (m2Adj M)) * v2NormSq v := by
      grind
    omega
  rcases Int.le_total (m2Det M * m2Det M) (sSq * m2FrobSq (m2Adj M)) with hok | hbad
  · exact hok
  · have hdiff_pos : 0 < (m2Det M * m2Det M) - (sSq * m2FrobSq (m2Adj M)) ∨
        (m2Det M * m2Det M) = (sSq * m2FrobSq (m2Adj M)) := by omega
    rcases hdiff_pos with hgt | heq
    · have h1 : 1 ≤ (m2Det M * m2Det M) - (sSq * m2FrobSq (m2Adj M)) := by omega
      have hv1 : 1 ≤ v2NormSq v := by omega
      have hm := Int.mul_nonneg (by omega : 0 ≤ (m2Det M * m2Det M) - (sSq * m2FrobSq (m2Adj M)) - 1)
                                (by omega : 0 ≤ v2NormSq v - 1)
      have hid : ((m2Det M * m2Det M) - (sSq * m2FrobSq (m2Adj M))) * v2NormSq v =
          ((m2Det M * m2Det M) - (sSq * m2FrobSq (m2Adj M)) - 1) * (v2NormSq v - 1) +
          ((m2Det M * m2Det M) - (sSq * m2FrobSq (m2Adj M)) - 1) + (v2NormSq v - 1) + 1 := by
        grind
      have hsub : ((m2Det M * m2Det M) - (sSq * m2FrobSq (m2Adj M))) * v2NormSq v =
          (m2Det M * m2Det M) * v2NormSq v - (sSq * m2FrobSq (m2Adj M)) * v2NormSq v := by
        grind
      omega
    · omega

def worldlineHopEdges (nt : Nat) : Nat := 2 * nt

def denseAllPairsEdges (nt : Nat) : Nat := nt * (nt - 1)

def hopEnergy : List Int → Int
  | [] => 0
  | [_] => 0
  | x :: y :: rest => (y - x) * (y - x) + hopEnergy (y :: rest)

def allEqualDiffZero : List Int → Prop
  | [] => True
  | [_] => True
  | x :: y :: rest => (y - x = 0) ∧ allEqualDiffZero (y :: rest)

private theorem hop_energy_nonneg : ∀ xs : List Int, 0 ≤ hopEnergy xs
  | [] => by simp [hopEnergy]
  | [_] => by simp [hopEnergy]
  | x :: y :: rest => by
      have ih := hop_energy_nonneg (y :: rest)
      have hsq := int_sq_nonneg (y - x)
      simp only [hopEnergy]
      omega

private theorem hop_energy_zero_iff : ∀ xs : List Int, hopEnergy xs = 0 ↔ allEqualDiffZero xs
  | [] => by simp [hopEnergy, allEqualDiffZero]
  | [_] => by simp [hopEnergy, allEqualDiffZero]
  | x :: y :: rest => by
      have ih := hop_energy_zero_iff (y :: rest)
      have hsq := int_sq_nonneg (y - x)
      have hrest := hop_energy_nonneg (y :: rest)
      simp only [hopEnergy, allEqualDiffZero]
      constructor
      · intro hsum
        have hz1 : (y - x) * (y - x) = 0 := by omega
        have hz2 : hopEnergy (y :: rest) = 0 := by omega
        have hxy : y - x = 0 := by
          rcases Int.mul_eq_zero.mp hz1 with h | h <;> exact h
        exact ⟨hxy, ih.mp hz2⟩
      · rintro ⟨hxy, hrest_eq⟩
        have hz1 : (y - x) * (y - x) = 0 := by rw [hxy]; exact Int.mul_zero 0
        have hz2 : hopEnergy (y :: rest) = 0 := ih.mpr hrest_eq
        omega

/-- Theorem 3: Nearest-neighbor worldline chain has strictly fewer directed edges (2*Nt)
    than dense all-to-all slice couplings Nt*(Nt-1) for all Nt >= 4 (e.g. Nt = 8, 16),
    and the lattice kinetic energy is non-negative and vanishes iff slices are constant. -/
theorem worldline_chain_sparsity_and_kinetic_positivity (nt : Nat) (hnt : 4 ≤ nt) (xs : List Int) :
    (worldlineHopEdges nt < denseAllPairsEdges nt) ∧
    (worldlineHopEdges 8 = 16 ∧ denseAllPairsEdges 8 = 56) ∧
    (worldlineHopEdges 16 = 32 ∧ denseAllPairsEdges 16 = 240) ∧
    (0 ≤ hopEnergy xs ∧ (hopEnergy xs = 0 ↔ allEqualDiffZero xs)) := by
  refine ⟨?_, ⟨by decide, by decide⟩, ⟨by decide, by decide⟩,
    ⟨hop_energy_nonneg xs, hop_energy_zero_iff xs⟩⟩
  dsimp only [worldlineHopEdges, denseAllPairsEdges]
  have h1 : 3 ≤ nt - 1 := by omega
  have hm : 3 * nt ≤ (nt - 1) * nt := Nat.mul_le_mul_right nt h1
  have hcomm : (nt - 1) * nt = nt * (nt - 1) := Nat.mul_comm (nt - 1) nt
  omega

/-- Theorem 4: Ordered 9D inertia eigenvalues l1 >= l2 >= l3 >= l4 >= ... >= l9 >= 0
    satisfy exact quadrupole sum-of-squares lower bound 9 * Tr(h9^2) >= 18 * (l3 - l4)^2,
    plus strict non-isotropy whenever l3 > l4 (and ratio preservation l1*l4 >= l3*l9). -/
theorem so9_to_so3_anisotropy_separation
    (l1 l2 l3 l4 l5 l6 l7 l8 l9 : Int)
    (h12 : l1 ≥ l2) (h23 : l2 ≥ l3) (h34 : l3 ≥ l4) (h45 : l4 ≥ l5)
    (h56 : l5 ≥ l6) (h67 : l6 ≥ l7) (h78 : l7 ≥ l8) (h89 : l8 ≥ l9) (h90 : l9 ≥ 0) :
    let trG := l1 + l2 + l3 + l4 + l5 + l6 + l7 + l8 + l9
    let trG2 := l1^2 + l2^2 + l3^2 + l4^2 + l5^2 + l6^2 + l7^2 + l8^2 + l9^2
    let nine_h2 := 9 * trG2 - trG * trG
    (nine_h2 ≥ 18 * ((l3 - l4) * (l3 - l4))) ∧
    (l3 > l4 → 18 ≤ nine_h2) ∧
    (l1 * l4 ≥ l3 * l9) := by
  intro trG trG2 nine_h2
  have hsos_id :
      nine_h2 =
        (l1-l2)^2 + (l1-l3)^2 + (l1-l4)^2 + (l1-l5)^2 + (l1-l6)^2 + (l1-l7)^2 + (l1-l8)^2 + (l1-l9)^2 +
        (l2-l3)^2 + (l2-l4)^2 + (l2-l5)^2 + (l2-l6)^2 + (l2-l7)^2 + (l2-l8)^2 + (l2-l9)^2 +
        (l3-l4)^2 + (l3-l5)^2 + (l3-l6)^2 + (l3-l7)^2 + (l3-l8)^2 + (l3-l9)^2 +
        (l4-l5)^2 + (l4-l6)^2 + (l4-l7)^2 + (l4-l8)^2 + (l4-l9)^2 +
        (l5-l6)^2 + (l5-l7)^2 + (l5-l8)^2 + (l5-l9)^2 +
        (l6-l7)^2 + (l6-l8)^2 + (l6-l9)^2 +
        (l7-l8)^2 + (l7-l9)^2 +
        (l8-l9)^2 := by
    dsimp only [nine_h2, trG, trG2]
    grind
  have cross_ge : ∀ a b : Int, a ≥ l3 → l4 ≥ b → (a - b)^2 ≥ (l3 - l4)^2 := by
    intro a b ha hb
    have hdiff : (a - b)^2 - (l3 - l4)^2 = ((a - b) - (l3 - l4)) * ((a - b) + (l3 - l4)) := by grind
    have hm := Int.mul_nonneg (by omega : 0 ≤ (a - b) - (l3 - l4)) (by omega : 0 ≤ (a - b) + (l3 - l4))
    omega
  have c14 := cross_ge l1 l4 (by omega) (by omega); have c15 := cross_ge l1 l5 (by omega) (by omega)
  have c16 := cross_ge l1 l6 (by omega) (by omega); have c17 := cross_ge l1 l7 (by omega) (by omega)
  have c18 := cross_ge l1 l8 (by omega) (by omega); have c19 := cross_ge l1 l9 (by omega) (by omega)
  have c24 := cross_ge l2 l4 (by omega) (by omega); have c25 := cross_ge l2 l5 (by omega) (by omega)
  have c26 := cross_ge l2 l6 (by omega) (by omega); have c27 := cross_ge l2 l7 (by omega) (by omega)
  have c28 := cross_ge l2 l8 (by omega) (by omega); have c29 := cross_ge l2 l9 (by omega) (by omega)
  have c34 := cross_ge l3 l4 (by omega) (by omega); have c35 := cross_ge l3 l5 (by omega) (by omega)
  have c36 := cross_ge l3 l6 (by omega) (by omega); have c37 := cross_ge l3 l7 (by omega) (by omega)
  have c38 := cross_ge l3 l8 (by omega) (by omega); have c39 := cross_ge l3 l9 (by omega) (by omega)
  have n12 := int_sq_nonneg (l1 - l2); have n13 := int_sq_nonneg (l1 - l3); have n23 := int_sq_nonneg (l2 - l3)
  have n45 := int_sq_nonneg (l4 - l5); have n46 := int_sq_nonneg (l4 - l6); have n47 := int_sq_nonneg (l4 - l7)
  have n48 := int_sq_nonneg (l4 - l8); have n49 := int_sq_nonneg (l4 - l9); have n56 := int_sq_nonneg (l5 - l6)
  have n57 := int_sq_nonneg (l5 - l7); have n58 := int_sq_nonneg (l5 - l8); have n59 := int_sq_nonneg (l5 - l9)
  have n67 := int_sq_nonneg (l6 - l7); have n68 := int_sq_nonneg (l6 - l8); have n69 := int_sq_nonneg (l6 - l9)
  have n78 := int_sq_nonneg (l7 - l8); have n79 := int_sq_nonneg (l7 - l9); have n89 := int_sq_nonneg (l8 - l9)
  have e_sq : ∀ x : Int, x^2 = x * x := fun x => by grind
  have hbound : nine_h2 ≥ 18 * ((l3 - l4) * (l3 - l4)) := by
    rw [hsos_id]
    simp only [e_sq] at c14 c15 c16 c17 c18 c19 c24 c25 c26 c27 c28 c29 c34 c35 c36 c37 c38 c39 ⊢
    omega
  refine ⟨hbound, ?_, ?_⟩
  · intro hgt
    have hgap1 : 1 ≤ l3 - l4 := by omega
    have hsq1 : 1 ≤ (l3 - l4) * (l3 - l4) := by
      have hm := Int.mul_nonneg (by omega : 0 ≤ l3 - l4 - 1) (by omega : 0 ≤ l3 - l4 - 1)
      have hid : (l3 - l4) * (l3 - l4) = (l3 - l4 - 1) * (l3 - l4 - 1) + 2 * (l3 - l4 - 1) + 1 := by grind
      omega
    omega
  · have hl13 : l1 ≥ l3 := by omega
    have hl49 : l4 ≥ l9 := by omega
    have hl3n : l3 ≥ 0 := by omega
    have ha : l1 * l4 - l3 * l9 = (l1 - l3) * l4 + l3 * (l4 - l9) := by grind
    have h1 := Int.mul_nonneg (by omega : 0 ≤ l1 - l3) (by omega : 0 ≤ l4)
    have h2 := Int.mul_nonneg hl3n (by omega : 0 ≤ l4 - l9)
    omega

def specCorr (t : Nat) : List (Int × Int) → Int
  | [] => 0
  | (w, r) :: rest => w * (r ^ t) + specCorr t rest

def validSpecWeights : List (Int × Int) → Prop
  | [] => True
  | (w, r) :: rest => (0 ≤ w ∧ 0 ≤ r ∧ r ≤ 1) ∧ validSpecWeights rest

private theorem pow_nonneg_of_nonneg (r : Int) (hr : 0 ≤ r) : ∀ t : Nat, 0 ≤ r ^ t
  | 0 => by simp
  | t + 1 => by
      have ih := pow_nonneg_of_nonneg r hr t
      rw [Int.pow_succ]
      exact Int.mul_nonneg ih hr

private theorem spec_corr_nonneg (t : Nat) : ∀ xs : List (Int × Int), validSpecWeights xs → 0 ≤ specCorr t xs
  | [], _ => by simp [specCorr]
  | (w, r) :: rest, ⟨⟨hw, hr0, _⟩, hrest⟩ => by
      have ih := spec_corr_nonneg t rest hrest
      have hp := pow_nonneg_of_nonneg r hr0 t
      have hm := Int.mul_nonneg hw hp
      simp only [specCorr]
      omega

private theorem spec_corr_convex (t : Nat) :
    ∀ xs : List (Int × Int), validSpecWeights xs →
      2 * specCorr (t + 1) xs ≤ specCorr t xs + specCorr (t + 2) xs
  | [], _ => by simp [specCorr]
  | (w, r) :: rest, ⟨⟨hw, hr0, _⟩, hrest⟩ => by
      have ih := spec_corr_convex t rest hrest
      have hp := pow_nonneg_of_nonneg r hr0 t
      have hsq := int_sq_nonneg (1 - r)
      have hid : w * (r ^ t) + w * (r ^ (t + 2)) - 2 * (w * (r ^ (t + 1))) =
          w * ((r ^ t) * ((1 - r) * (1 - r))) := by
        have hp1 : r ^ (t + 1) = (r ^ t) * r := Int.pow_succ r t
        have hp2 : r ^ (t + 2) = (r ^ t) * r * r := by
          rw [Int.pow_succ, Int.pow_succ]
        rw [hp1, hp2]
        grind
      have hprod : 0 ≤ w * ((r ^ t) * ((1 - r) * (1 - r))) :=
        Int.mul_nonneg hw (Int.mul_nonneg hp hsq)
      simp only [specCorr]
      omega

/-- Theorem 5: Spin-2 quadrupole Frobenius trace positivity, spectral correlator positivity
    and discrete convexity, plus cleared susceptibility-gap monotonicity:
    if chi2 * m2Sq = chi0 * m0Sq with chi2 > 0 and m0Sq > 0,
    then chi2 <= chi0 iff m0Sq <= m2Sq. -/
theorem spin2_quadrupole_trace_positivity_and_gap
    (t11 t22 t33 t12 t13 t23 : Int)
    (xs : List (Int × Int)) (hxs : validSpecWeights xs) (t : Nat)
    (chi0 chi2 m0Sq m2Sq : Int)
    (hchi2 : 0 < chi2)
    (hm0 : 0 < m0Sq)
    (hrel : chi2 * m2Sq = chi0 * m0Sq) :
    (0 ≤ 3 * (t11 - t22)^2 + (t11 + t22 - 2 * t33)^2 + 12 * (t12^2 + t13^2 + t23^2)) ∧
    (0 ≤ specCorr t xs) ∧
    (2 * specCorr (t + 1) xs ≤ specCorr t xs + specCorr (t + 2) xs) ∧
    (chi2 ≤ chi0 ↔ m0Sq ≤ m2Sq) := by
  have hq1 := int_sq_nonneg (t11 - t22)
  have hq2 := int_sq_nonneg (t11 + t22 - 2 * t33)
  have hq3 := int_sq_nonneg t12
  have hq4 := int_sq_nonneg t13
  have hq5 := int_sq_nonneg t23
  have hqnonneg : 0 ≤ 3 * (t11 - t22)^2 + (t11 + t22 - 2 * t33)^2 + 12 * (t12^2 + t13^2 + t23^2) := by
    have e_sq : ∀ x : Int, x^2 = x * x := fun x => by grind
    simp only [e_sq]
    omega
  refine ⟨hqnonneg, spec_corr_nonneg t xs hxs, spec_corr_convex t xs hxs, ?_⟩
  constructor
  · intro hle
    rcases Int.le_total m0Sq m2Sq with hok | hbad
    · exact hok
    · have hcases : m2Sq = m0Sq ∨ m2Sq < m0Sq := by omega
      rcases hcases with heq | hlt
      · omega
      · have h1 : chi2 * m2Sq < chi2 * m0Sq := by
          have hm := Int.mul_pos hchi2 (by omega : 0 < m0Sq - m2Sq)
          have hstep : chi2 * m0Sq - chi2 * m2Sq = chi2 * (m0Sq - m2Sq) := by grind
          omega
        have h2 : chi2 * m0Sq ≤ chi0 * m0Sq := by
          have hm := Int.mul_nonneg (by omega : 0 ≤ chi0 - chi2) (by omega : 0 ≤ m0Sq)
          have hstep : chi0 * m0Sq - chi2 * m0Sq = (chi0 - chi2) * m0Sq := by grind
          omega
        omega
  · intro hle
    rcases Int.le_total chi2 chi0 with hok | hbad
    · exact hok
    · have hcases : chi0 = chi2 ∨ chi0 < chi2 := by omega
      rcases hcases with heq | hlt
      · omega
      · have h1 : chi0 * m0Sq < chi2 * m0Sq := by
          have hm := Int.mul_pos (by omega : 0 < chi2 - chi0) hm0
          have hstep : chi2 * m0Sq - chi0 * m0Sq = (chi2 - chi0) * m0Sq := by grind
          omega
        have h2 : chi2 * m0Sq ≤ chi2 * m2Sq := by
          have hm := Int.mul_nonneg (by omega : 0 ≤ chi2) (by omega : 0 ≤ m2Sq - m0Sq)
          have hstep : chi2 * m2Sq - chi2 * m0Sq = chi2 * (m2Sq - m0Sq) := by grind
          omega
        omega

/-- Exact rational-cleared trust-audit record for fermionic / worldline CLM ensembles. -/
structure DualTrustRecord where
  expDecay : Bool
  pNum : Int
  pDen : Int
  nhNum : Int
  nhDen : Int
  nHermBoundedFlag : Bool
  sminNum : Int
  sminDen : Int
  sminThreshNum : Int
  sminThreshDen : Int
  singularDriftFlag : Bool

def nnsTrustOk (r : DualTrustRecord) : Prop :=
  r.expDecay = true ∨ (0 < r.pDen ∧ 3 * r.pDen < r.pNum)

def nHermTrustOk (r : DualTrustRecord) : Prop :=
  r.nHermBoundedFlag = true ∧ 0 < r.nhDen ∧ 2 * r.nhNum < 5 * r.nhDen

def fermionSingularTrustOk (r : DualTrustRecord) : Prop :=
  r.singularDriftFlag = false ∧ 0 < r.sminDen ∧ 0 < r.sminThreshDen ∧
  r.sminThreshNum * r.sminDen ≤ r.sminNum * r.sminThreshDen

def clmDualTrusted (r : DualTrustRecord) : Prop :=
  nnsTrustOk r ∧ nHermTrustOk r ∧ fermionSingularTrustOk r

/-- Theorem 6: Dual-trust conjunction exclusion: neither slow NNS drift tail (p_drift <= 3),
    nor N_Herm runaway (N_Herm >= 2.5), nor singular fermion drift (sigma_min below floor or
    singularDriftFlag = true) can pass clmDualTrusted. -/
theorem dual_trust_conjunction_exclusion (r : DualTrustRecord) :
    ((r.expDecay = false ∧ 0 < r.pDen ∧ r.pNum ≤ 3 * r.pDen) → ¬ clmDualTrusted r) ∧
    ((0 < r.nhDen ∧ 5 * r.nhDen ≤ 2 * r.nhNum) → ¬ clmDualTrusted r) ∧
    ((r.singularDriftFlag = true) → ¬ clmDualTrusted r) ∧
    ((0 < r.sminDen ∧ 0 < r.sminThreshDen ∧ r.sminNum * r.sminThreshDen < r.sminThreshNum * r.sminDen) →
      ¬ clmDualTrusted r) ∧
    (clmDualTrusted r → nnsTrustOk r ∧ nHermTrustOk r ∧ fermionSingularTrustOk r) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rintro ⟨hexp, hpden, hp⟩ ⟨hnns, _, _⟩
    rcases hnns with heq | ⟨_, hgt⟩
    · rw [hexp] at heq; exact Bool.noConfusion heq
    · omega
  · rintro ⟨hden, hnh⟩ ⟨_, ⟨_, _, hlt⟩, _⟩
    omega
  · intro hsf ⟨_, _, ⟨hsf_false, _⟩⟩
    rw [hsf] at hsf_false
    exact Bool.noConfusion hsf_false
  · rintro ⟨hd1, hd2, hlt⟩ ⟨_, _, ⟨_, _, _, hge⟩⟩
    omega
  · exact id

end Wave9Wall2

#print axioms Wave9Wall2.holomorphic_jacobi_and_sl2_invariance
#print axioms Wave9Wall2.singular_drift_inverse_gap_bound
#print axioms Wave9Wall2.worldline_chain_sparsity_and_kinetic_positivity
#print axioms Wave9Wall2.so9_to_so3_anisotropy_separation
#print axioms Wave9Wall2.spin2_quadrupole_trace_positivity_and_gap
#print axioms Wave9Wall2.dual_trust_conjunction_exclusion
