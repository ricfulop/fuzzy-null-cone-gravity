/-
W44-LORENTZ3D Lean core (pure Init, Lean 4.36.0).

1. Chebyshev q-numbers [0] = 0, [1] = 1, [n + 2] = x [n + 1] - [n] (x = [2]_q): the spin-j module
   relation [u + d][u + 1] - [u][u + d + 1] = [d] behind [E, F] = [2 A_z]_q, the classical limit, and
   the weight closure of the coproduct.
2. The 15 Lorentz commutators of L_i = A_i + B_i, K_i = I (B_i - A_i) in any ring with a central I,
   I^2 = -1, from the U_q(sl2)_A (x) U_q(sl2)_B relations written as [A_x, A_y] = I (A_z - dA),
   [A_y, A_z] = I A_x, [A_z, A_x] = I A_y (same for B with dB) and [A_i, B_j] = 0: eleven hold exactly,
   [L_x, L_y], [K_x, K_y] carry the defect dA + dB and [L_x, K_y], [L_y, K_x] carry dA - dB.
3. Weight-shift no-go for the Lorentz star (A_z^* = B_z): an invariant Hermitian form has G_uv = 0
   unless a_u = b_v, so a weight vector with a_u != b_u is isotropic; a root vector E_A changes a and
   not b, so any module on which E_A acts nontrivially has no positive-definite invariant form, and a
   positive-semidefinite invariant form vanishes on every isotropic row.
4. IR Hermiticity: K_z eigenvalues -I(a - b) give the bound 2|a - b| in every positive inner product;
   the exact maxima over the declared modules (f 1, g 4, gf 5, gg 8) do not depend on p.
5. Theorem A (tr(rho L D) = I (tr rho Y^2 + tr rho L^2) for [rho, X] = 0) and its six 3+1D instances
   (boost a, transverse rotation b); the trace no-go tr(Y^2) = -tr(L^2) when D = 0; the transverse
   floor j(j + 1) - m^2 >= j >= k0.
6. Koszul grading: tri(m + n) = tri m + tri n + m n, the graded tensor-product sign cancels the
   Fermi-loop sign in each chiral sector, the full-word sign differs by (-1)^(n_L n_R); ghost totals
   1012 (naive) and 484 (full word) over the doubled corner n_L, n_R <= 8.
7. Chirality: doubled B weights of products of left-handed Weyl fermions and gravitons are even
   (Gamma_B = +1, no mirror component); no intertwiner f -> fbar; anomaly sums of the 48 components.
Statements about pi or about operators on Hilbert spaces enter only through hypotheses; nothing here
uses Mathlib.
-/

open Lean.Grind

namespace W44Lorentz3D

/-! ## 1. Chebyshev q-numbers -/

section QNumbers

variable {R : Type} [CommRing R]

def qn (x : R) : Nat → R
  | 0 => 0
  | 1 => 1
  | n + 2 => x * qn x (n + 1) - qn x n

theorem qn_zero (x : R) : qn x 0 = 0 := rfl
theorem qn_one (x : R) : qn x 1 = 1 := rfl
theorem qn_succ_succ (x : R) (n : Nat) : qn x (n + 2) = x * qn x (n + 1) - qn x n := rfl

/-- Spin-j module relation: with u = j - m and d = 2m, E F - F E acts on |m> by
    [u + d][u + 1] - [u][u + d + 1] = [d] = [2m]_q. -/
theorem su2_module_relation (x : R) (d : Nat) : ∀ u : Nat,
    qn x (u + d) * qn x (u + 1) - qn x u * qn x (u + d + 1) = qn x d
  | 0 => by
      rw [Nat.zero_add, qn_zero, qn_one]
      grind
  | u + 1 => by
      have ih := su2_module_relation x d u
      have e1 : u + 1 + d = (u + d) + 1 := by omega
      have e2 : u + 1 + 1 = u + 2 := by omega
      have e3 : u + d + 1 + 1 = (u + d) + 2 := by omega
      rw [e1, e2, e3, qn_succ_succ x u, qn_succ_succ x (u + d)]
      grind

/-- Weight closure of the symmetric coproduct on weight vectors: with a = q^(2 m1), b = q^(2 m2),
    (a - a^-1) b + a^-1 (b - b^-1) = a b - (a b)^-1, i.e. Delta reproduces [2(m1 + m2)]_q. -/
theorem hopf_weight_closure (a ia b ib : R) : (a - ia) * b + ia * (b - ib) = a * b - ia * ib := by
  grind

end QNumbers

/-- Classical limit x = 2: [n] = n, so every defect vanishes at q = 1. -/
theorem qn_classical : ∀ n : Nat, qn (2 : Int) n = n
  | 0 => rfl
  | 1 => rfl
  | n + 2 => by
      rw [qn_succ_succ, qn_classical (n + 1), qn_classical n]
      omega

/-- Spin 1/2 is undeformed: delta(1/2) = 1/2 - [1]/2 = 0 because [1] = 1 for every q. -/
theorem spin_half_undeformed {R : Type} [CommRing R] (x : R) : qn x 1 - 1 = 0 := by
  rw [qn_one]
  grind

/-! ## 2. The 15 Lorentz commutators -/

section Lorentz

variable {R : Type} [Ring R]

theorem mul_sub_distrib (a b c : R) : a * (b - c) = a * b - a * c := by
  rw [Ring.sub_eq_add_neg, Semiring.left_distrib, Ring.mul_neg, ← Ring.sub_eq_add_neg]

theorem sub_mul_distrib (a b c : R) : (a - b) * c = a * c - b * c := by
  rw [Ring.sub_eq_add_neg, Semiring.right_distrib, Ring.neg_mul, ← Ring.sub_eq_add_neg]

def br (a b : R) : R := a * b - b * a

theorem br_self (a : R) : br a a = 0 := by
  unfold br
  grind

theorem br_antisymm (a b : R) : br b a = -br a b := by
  unfold br
  grind

theorem br_I_right (I a b : R) (hIc : ∀ y : R, I * y = y * I) : br a (I * b) = I * br a b := by
  unfold br
  have h1 : a * (I * b) = I * (a * b) := by
    rw [← Semiring.mul_assoc, ← hIc a, Semiring.mul_assoc]
  have h2 : I * b * a = I * (b * a) := Semiring.mul_assoc I b a
  rw [h1, h2, mul_sub_distrib]

theorem br_I_left (I a b : R) (hIc : ∀ y : R, I * y = y * I) : br (I * a) b = I * br a b := by
  unfold br
  have h1 : b * (I * a) = I * (b * a) := by
    rw [← Semiring.mul_assoc, ← hIc b, Semiring.mul_assoc]
  have h2 : I * a * b = I * (a * b) := Semiring.mul_assoc I a b
  rw [h1, h2, mul_sub_distrib]

theorem II (I x : R) (hI2 : I * I = -1) : I * (I * x) = -x := by
  rw [← Semiring.mul_assoc, hI2, Ring.neg_mul, Semiring.one_mul]

/-- [L_i, L_j] for L = A + B when the cross brackets vanish. -/
theorem br_LL (a b c d : R) (h1 : br a d = 0) (h2 : br b c = 0) :
    br (a + b) (c + d) = br a c + br b d := by
  unfold br at *
  simp only [Semiring.left_distrib, Semiring.right_distrib]
  grind

/-- [L_i, K_j] for K_j = I (d - c) (d the B part, c the A part) when the cross brackets vanish. -/
theorem br_LK (I a b c d : R) (hIc : ∀ y : R, I * y = y * I) (h1 : br a d = 0) (h2 : br b c = 0) :
    br (a + b) (I * (d - c)) = I * (br b d - br a c) := by
  have e : br (a + b) (d - c) = br b d - br a c := by
    unfold br at *
    simp only [Semiring.left_distrib, Semiring.right_distrib, mul_sub_distrib, sub_mul_distrib]
    grind
  rw [br_I_right I _ _ hIc, e]

/-- [K_i, K_j] for K = I (B - A) when the cross brackets vanish. -/
theorem br_KK (I a b c d : R) (hIc : ∀ y : R, I * y = y * I) (hI2 : I * I = -1)
    (h1 : br a d = 0) (h2 : br b c = 0) :
    br (I * (b - a)) (I * (d - c)) = -(br b d + br a c) := by
  have e : br (b - a) (d - c) = br b d + br a c := by
    unfold br at *
    simp only [mul_sub_distrib, sub_mul_distrib]
    grind
  rw [br_I_left I _ _ hIc, br_I_right I _ _ hIc, II I _ hI2, e]

/-- U_q(sl2)_A (x) U_q(sl2)_B in Cartesian form with the q-deformation of [X_x, X_y] = I X_z
    isolated in dA, dB (dA = A_z - [2 A_z]_q/2 on weight vectors). -/
structure QLorentz (R : Type) [Ring R] where
  I : R
  a1 : R
  a2 : R
  a3 : R
  b1 : R
  b2 : R
  b3 : R
  dA : R
  dB : R
  hI2 : I * I = -1
  hIc : ∀ y : R, I * y = y * I
  hA12 : br a1 a2 = I * (a3 - dA)
  hA23 : br a2 a3 = I * a1
  hA31 : br a3 a1 = I * a2
  hB12 : br b1 b2 = I * (b3 - dB)
  hB23 : br b2 b3 = I * b1
  hB31 : br b3 b1 = I * b2
  x11 : br a1 b1 = 0
  x12 : br a1 b2 = 0
  x13 : br a1 b3 = 0
  x21 : br a2 b1 = 0
  x22 : br a2 b2 = 0
  x23 : br a2 b3 = 0
  x31 : br a3 b1 = 0
  x32 : br a3 b2 = 0
  x33 : br a3 b3 = 0

namespace QLorentz

variable (Q : QLorentz R)

def L1 : R := Q.a1 + Q.b1
def L2 : R := Q.a2 + Q.b2
def L3 : R := Q.a3 + Q.b3
def K1 : R := Q.I * (Q.b1 - Q.a1)
def K2 : R := Q.I * (Q.b2 - Q.a2)
def K3 : R := Q.I * (Q.b3 - Q.a3)

theorem cross (a b : R) (h : br a b = 0) : br b a = 0 := by
  rw [br_antisymm, h]
  grind

theorem IIx (x : R) : Q.I * (Q.I * x) = -x := II Q.I x Q.hI2

/-- [L_x, L_y] = I L_z - I (dA + dB): deformed. -/
theorem LxLy : br Q.L1 Q.L2 = Q.I * Q.L3 - Q.I * (Q.dA + Q.dB) := by
  unfold L1 L2 L3
  rw [br_LL _ _ _ _ Q.x12 (cross _ _ Q.x21), Q.hA12, Q.hB12]
  simp only [Semiring.left_distrib, mul_sub_distrib] <;> grind

/-- [L_y, L_z] = I L_x: exact. -/
theorem LyLz : br Q.L2 Q.L3 = Q.I * Q.L1 := by
  unfold L1 L2 L3
  rw [br_LL _ _ _ _ Q.x23 (cross _ _ Q.x32), Q.hA23, Q.hB23, Semiring.left_distrib]

/-- [L_z, L_x] = I L_y: exact. -/
theorem LzLx : br Q.L3 Q.L1 = Q.I * Q.L2 := by
  unfold L1 L2 L3
  rw [br_LL _ _ _ _ Q.x31 (cross _ _ Q.x13), Q.hA31, Q.hB31, Semiring.left_distrib]

/-- [L_x, K_x] = 0: exact. -/
theorem LxKx : br Q.L1 Q.K1 = 0 := by
  unfold L1 K1
  rw [br_LK _ _ _ _ _ Q.hIc Q.x11 (cross _ _ Q.x11), br_self, br_self]
  simp only [mul_sub_distrib, Semiring.mul_zero] <;> grind

/-- [L_y, K_y] = 0: exact. -/
theorem LyKy : br Q.L2 Q.K2 = 0 := by
  unfold L2 K2
  rw [br_LK _ _ _ _ _ Q.hIc Q.x22 (cross _ _ Q.x22), br_self, br_self]
  simp only [mul_sub_distrib, Semiring.mul_zero] <;> grind

/-- [L_z, K_z] = 0: exact. -/
theorem LzKz : br Q.L3 Q.K3 = 0 := by
  unfold L3 K3
  rw [br_LK _ _ _ _ _ Q.hIc Q.x33 (cross _ _ Q.x33), br_self, br_self]
  simp only [mul_sub_distrib, Semiring.mul_zero] <;> grind

/-- [L_x, K_y] = I K_z - (dA - dB): deformed. -/
theorem LxKy : br Q.L1 Q.K2 = Q.I * Q.K3 - (Q.dA - Q.dB) := by
  unfold L1 K2 K3
  rw [br_LK _ _ _ _ _ Q.hIc Q.x12 (cross _ _ Q.x21), Q.hA12, Q.hB12]
  simp only [mul_sub_distrib, Q.IIx] <;> grind

/-- [L_y, K_x] = -I K_z + (dA - dB): deformed. -/
theorem LyKx : br Q.L2 Q.K1 = -(Q.I * Q.K3) + (Q.dA - Q.dB) := by
  unfold L2 K1 K3
  rw [br_LK _ _ _ _ _ Q.hIc Q.x21 (cross _ _ Q.x12), br_antisymm Q.b1 Q.b2, br_antisymm Q.a1 Q.a2,
    Q.hA12, Q.hB12]
  simp only [mul_sub_distrib, Ring.mul_neg, Q.IIx] <;> grind

/-- [L_x, K_z] = -I K_y: exact. -/
theorem LxKz : br Q.L1 Q.K3 = -(Q.I * Q.K2) := by
  unfold L1 K2 K3
  rw [br_LK _ _ _ _ _ Q.hIc Q.x13 (cross _ _ Q.x31), br_antisymm Q.b3 Q.b1, br_antisymm Q.a3 Q.a1,
    Q.hA31, Q.hB31]
  simp only [mul_sub_distrib, Ring.mul_neg, Q.IIx] <;> grind

/-- [L_z, K_x] = I K_y: exact. -/
theorem LzKx : br Q.L3 Q.K1 = Q.I * Q.K2 := by
  unfold L3 K1 K2
  rw [br_LK _ _ _ _ _ Q.hIc Q.x31 (cross _ _ Q.x13), Q.hA31, Q.hB31]
  simp only [mul_sub_distrib, Q.IIx] <;> grind

/-- [L_y, K_z] = I K_x: exact. -/
theorem LyKz : br Q.L2 Q.K3 = Q.I * Q.K1 := by
  unfold L2 K1 K3
  rw [br_LK _ _ _ _ _ Q.hIc Q.x23 (cross _ _ Q.x32), Q.hA23, Q.hB23]
  simp only [mul_sub_distrib, Q.IIx] <;> grind

/-- [L_z, K_y] = -I K_x: exact. -/
theorem LzKy : br Q.L3 Q.K2 = -(Q.I * Q.K1) := by
  unfold L3 K1 K2
  rw [br_LK _ _ _ _ _ Q.hIc Q.x32 (cross _ _ Q.x23), br_antisymm Q.b2 Q.b3, br_antisymm Q.a2 Q.a3,
    Q.hA23, Q.hB23]
  simp only [mul_sub_distrib, Ring.mul_neg, Q.IIx] <;> grind

/-- [K_x, K_y] = -I L_z + I (dA + dB): deformed. -/
theorem KxKy : br Q.K1 Q.K2 = -(Q.I * Q.L3) + Q.I * (Q.dA + Q.dB) := by
  unfold K1 K2 L3
  rw [br_KK _ _ _ _ _ Q.hIc Q.hI2 Q.x12 (cross _ _ Q.x21), Q.hA12, Q.hB12]
  simp only [Semiring.left_distrib, mul_sub_distrib] <;> grind

/-- [K_y, K_z] = -I L_x: exact. -/
theorem KyKz : br Q.K2 Q.K3 = -(Q.I * Q.L1) := by
  unfold K2 K3 L1
  rw [br_KK _ _ _ _ _ Q.hIc Q.hI2 Q.x23 (cross _ _ Q.x32), Q.hA23, Q.hB23]
  simp only [Semiring.left_distrib] <;> grind

/-- [K_z, K_x] = -I L_y: exact. -/
theorem KzKx : br Q.K3 Q.K1 = -(Q.I * Q.L2) := by
  unfold K3 K1 L2
  rw [br_KK _ _ _ _ _ Q.hIc Q.hI2 Q.x31 (cross _ _ Q.x13), Q.hA31, Q.hB31]
  simp only [Semiring.left_distrib] <;> grind

/-- At dA = dB = 0 (q = 1) the four deformed relations are the classical so(3,1) relations. -/
theorem classical_limit (h0A : Q.dA = 0) (h0B : Q.dB = 0) :
    br Q.L1 Q.L2 = Q.I * Q.L3 ∧ br Q.L1 Q.K2 = Q.I * Q.K3 ∧ br Q.L2 Q.K1 = -(Q.I * Q.K3) ∧
      br Q.K1 Q.K2 = -(Q.I * Q.L3) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Q.LxLy, h0A, h0B]
    simp only [Semiring.add_zero, Semiring.mul_zero] <;> grind
  · rw [Q.LxKy, h0A, h0B]
    grind
  · rw [Q.LyKx, h0A, h0B]
    grind
  · rw [Q.KxKy, h0A, h0B]
    simp only [Semiring.add_zero, Semiring.mul_zero] <;> grind

/-- The deformation is visible: if dA + dB != 0 then [L_x, L_y] != I L_z (the defect operator of the
    pair (L_x, L_y) is exactly -I (dA + dB), and I is invertible). -/
theorem LxLy_defect_ne (hne : Q.dA + Q.dB ≠ 0) : br Q.L1 Q.L2 ≠ Q.I * Q.L3 := by
  intro h
  have h1 : Q.I * (Q.dA + Q.dB) = 0 := by
    have := Q.LxLy
    rw [h] at this
    grind
  have h2 : Q.I * (Q.I * (Q.dA + Q.dB)) = 0 := by
    rw [h1, Semiring.mul_zero]
  rw [Q.IIx] at h2
  exact hne (by grind)

end QLorentz

end Lorentz

/-! ## 3. Weight-shift no-go for the Lorentz star -/

/-- Cartan support: A_z^dagger G = G B_z on weight vectors gives a G_uv = G_uv b; if a != b then G_uv = 0. -/
theorem cartan_support (a b g : Rat) (h : a * g = g * b) (hne : a ≠ b) : g = 0 := by
  have h1 : (a - b) * g = 0 := by grind
  rcases Rat.mul_eq_zero.mp h1 with h2 | h2
  · exact absurd (by grind : a = b) hne
  · exact h2

/-- A positive-definite invariant form forces a_u = b_u on every weight vector. -/
theorem posdef_forces_equal_weights {n : Nat} (a b : Fin n → Rat) (G : Fin n → Fin n → Rat)
    (hinv : ∀ u v, a u * G u v = G u v * b v) (hpos : ∀ u, 0 < G u u) : ∀ u, a u = b u := by
  intro u
  apply Classical.byContradiction
  intro hne
  have h0 := cartan_support (a u) (b u) (G u u) (hinv u u) hne
  have := hpos u
  grind

/-- A root vector E_A shifts the A weight by one and fixes the B weight: the two weight vectors it
    connects cannot both satisfy a = b. -/
theorem root_vector_isotropic (au bu aw bw : Rat) (ha : aw = au + 1) (hb : bw = bu) :
    au ≠ bu ∨ aw ≠ bw := by
  apply Classical.byContradiction
  intro h
  have h1 : au = bu := Classical.byContradiction fun hn => h (Or.inl hn)
  have h2 : aw = bw := Classical.byContradiction fun hn => h (Or.inr hn)
  grind

/-- Weight-shift no-go: on any module where E_A has a nonzero matrix element between weight vectors
    u -> w, no Lorentz-star-invariant Hermitian form is positive definite. -/
theorem weight_shift_nogo {n : Nat} (a b : Fin n → Rat) (G : Fin n → Fin n → Rat)
    (hinv : ∀ u v, a u * G u v = G u v * b v) (u w : Fin n) (ha : a w = a u + 1) (hb : b w = b u) :
    ¬ (∀ v, 0 < G v v) := by
  intro hpos
  have he := posdef_forces_equal_weights a b G hinv hpos
  rcases root_vector_isotropic (a u) (b u) (a w) (b w) ha hb with h | h
  · exact h (he u)
  · exact h (he w)

/-- Positive semidefinite 2 x 2 restriction with an isotropic diagonal entry: the whole row vanishes.
    (Q(s, t) = s^2 G_uu + 2 s t G_uv + t^2 G_vv >= 0 for all s, t and G_uu = 0 force G_uv = 0.) -/
theorem psd_isotropic_row (guu guv gvv : Rat)
    (hpsd : ∀ s t : Rat, 0 ≤ s * s * guu + 2 * s * t * guv + t * t * gvv) (h0 : guu = 0) : guv = 0 := by
  have hv : 0 ≤ gvv := by
    have := hpsd 0 1
    grind
  have hq := hpsd (-(gvv + 1) * guv) (guv * guv)
  have e : (-(gvv + 1) * guv) * (-(gvv + 1) * guv) * guu + 2 * (-(gvv + 1) * guv) * (guv * guv) * guv
      + (guv * guv) * (guv * guv) * gvv = -((guv * guv) * (guv * guv)) * (gvv + 2) := by
    rw [h0]
    grind
  rw [e] at hq
  have hsq : 0 ≤ guv * guv := by
    rcases (Rat.le_total : (0 : Rat) ≤ guv ∨ guv ≤ 0) with h | h
    · exact Rat.mul_nonneg h h
    · have h' : 0 ≤ -guv := by grind
      have := Rat.mul_nonneg h' h'
      grind
  have h4 : 0 ≤ (guv * guv) * (guv * guv) := Rat.mul_nonneg hsq hsq
  have h2 : (0 : Rat) < gvv + 2 := by grind
  have h5 : (guv * guv) * (guv * guv) = 0 := by
    apply Classical.byContradiction
    intro hne
    have hp : 0 < (guv * guv) * (guv * guv) := by grind
    have := Rat.mul_pos hp h2
    grind
  rcases Rat.mul_eq_zero.mp h5 with h | h
  · rcases Rat.mul_eq_zero.mp h with h' | h' <;> exact h'
  · rcases Rat.mul_eq_zero.mp h with h' | h' <;> exact h'

/-! ## 4. IR Hermiticity bound -/

/-- Doubled weights (2a, 2b) of the declared IR modules. -/
def wF : List (Int × Int) := [(1, 0), (-1, 0)]
def wG : List (Int × Int) :=
  [(4, 0), (2, 0), (0, 0), (-2, 0), (-4, 0), (0, 4), (0, 2), (0, 0), (0, -2), (0, -4)]

def sumset (xs ys : List (Int × Int)) : List (Int × Int) :=
  xs.flatMap (fun x => ys.map (fun y => (x.1 + y.1, x.2 + y.2)))

def iabs (z : Int) : Int := if z < 0 then -z else z

/-- max |2a - 2b| over a weight list: the Hermiticity lower bound 2 max |a - b|. -/
def lb : List (Int × Int) → Int
  | [] => 0
  | x :: xs => max (iabs (x.1 - x.2)) (lb xs)

/-- IR Hermiticity bound. If K_z psi = lambda psi with lambda = -I (a - b) and ||psi|| = 1 in a positive
    inner product, then <psi, (K_z - K_z^dagger) psi> = lambda - conj(lambda) = (0, -2 (a - b)) as a pair
    (re, im), and Cauchy-Schwarz |<psi, X psi>|^2 <= ||X psi||^2 gives ||(K_z - K_z^dagger) psi||^2 >= 4 (a - b)^2. -/
theorem herm_defect_lower_bound (a b zr zi d2 : Rat)
    (hre : zr = 0 - 0) (him : zi = (-(a - b)) - (a - b))
    (hcs : zr * zr + zi * zi ≤ d2) : 4 * ((a - b) * (a - b)) ≤ d2 := by
  subst hre him
  grind

theorem lb_f : lb wF = 1 := by decide
theorem lb_g : lb wG = 4 := by decide
theorem lb_gf : lb (sumset wG wF) = 5 := by decide
theorem lb_gg : lb (sumset wG wG) = 8 := by decide +kernel

/-! ## 5. Theorem A in 3+1D, the trace no-go and the transverse floor -/

section TheoremA

variable {R : Type} [Ring R]

/-- Core identity for an additive, I-linear map phi with phi (M X) = phi (X M). -/
theorem trace_identity (phi : R → R) (I L X Y : R)
    (hadd : ∀ a b, phi (a + b) = phi a + phi b)
    (hneg : ∀ a, phi (-a) = -phi a)
    (hI : ∀ a, phi (I * a) = I * phi a)
    (hcent : ∀ M, phi (M * X) = phi (X * M))
    (hIc : ∀ a, I * a = a * I)
    (hY : L * X - X * L = I * Y) :
    phi (L * (X * Y - Y * X + I * L)) = I * (phi (Y * Y) + phi (L * L)) := by
  have hsub : ∀ a b, phi (a - b) = phi a - phi b := by
    intro a b
    rw [Ring.sub_eq_add_neg, hadd, hneg, ← Ring.sub_eq_add_neg]
  have e1 : L * (X * Y - Y * X + I * L) = (L * X * Y - L * Y * X) + I * (L * L) := by
    rw [Semiring.left_distrib, mul_sub_distrib, Semiring.mul_assoc L X Y, Semiring.mul_assoc L Y X,
      ← Semiring.mul_assoc L I L, ← hIc L, Semiring.mul_assoc]
  have e2 : phi (L * Y * X) = phi (X * L * Y) := by
    rw [hcent (L * Y), ← Semiring.mul_assoc]
  have e3 : phi (L * X * Y) - phi (X * L * Y) = I * phi (Y * Y) := by
    rw [← hsub, ← sub_mul_distrib, hY, Semiring.mul_assoc, hI]
  rw [e1, hadd, hsub, e2, e3, hI, Semiring.left_distrib]

/-- Theorem A identity: tr(rho L D) = I (tr(rho Y^2) + tr(rho L^2)) with D = [X, Y] + I L, for any
    rho commuting with X and an exact relation [L, X] = I Y. -/
theorem theorem_A (tr : R → R) (rho I L X Y : R)
    (hadd : ∀ a b, tr (a + b) = tr a + tr b)
    (hneg : ∀ a, tr (-a) = -tr a)
    (hI : ∀ a, tr (I * a) = I * tr a)
    (hcyc : ∀ a b, tr (a * b) = tr (b * a))
    (hIc : ∀ a, I * a = a * I)
    (hcomm : rho * X = X * rho)
    (hY : L * X - X * L = I * Y) :
    tr (rho * (L * (X * Y - Y * X + I * L))) = I * (tr (rho * (Y * Y)) + tr (rho * (L * L))) := by
  have hcent : ∀ M, tr (rho * (M * X)) = tr (rho * (X * M)) := by
    intro M
    calc tr (rho * (M * X)) = tr ((rho * M) * X) := by rw [Semiring.mul_assoc]
      _ = tr (X * (rho * M)) := hcyc _ _
      _ = tr ((X * rho) * M) := by rw [Semiring.mul_assoc]
      _ = tr ((rho * X) * M) := by rw [hcomm]
      _ = tr (rho * (X * M)) := by rw [Semiring.mul_assoc]
  apply trace_identity (fun M => tr (rho * M)) I L X Y
  · intro a b
    show tr (rho * (a + b)) = tr (rho * a) + tr (rho * b)
    rw [Semiring.left_distrib, hadd]
  · intro a
    show tr (rho * -a) = -tr (rho * a)
    rw [Ring.mul_neg, hneg]
  · intro a
    show tr (rho * (I * a)) = I * tr (rho * a)
    rw [← Semiring.mul_assoc, ← hIc rho, Semiring.mul_assoc, hI]
  · exact hcent
  · exact hIc
  · exact hY

/-- A trace functional on R: additive, odd, I-linear and cyclic. -/
structure TraceFn (R : Type) [Ring R] (I : R) where
  tr : R → R
  hadd : ∀ a b, tr (a + b) = tr a + tr b
  hneg : ∀ a, tr (-a) = -tr a
  hI : ∀ a, tr (I * a) = I * tr a
  hcyc : ∀ a b, tr (a * b) = tr (b * a)

/-- Six generators with exact vector relations [L_b, K_a] = I eps_bac K_c (the q-GN comparison model:
    rotations are classical and K is a vector operator). -/
structure VectorOps (R : Type) [Ring R] where
  I : R
  Lx : R
  Ly : R
  Lz : R
  Kx : R
  Ky : R
  Kz : R
  hIc : ∀ y : R, I * y = y * I
  zx : Lx * Kz - Kz * Lx = I * (-Ky)
  zy : Ly * Kz - Kz * Ly = I * Kx
  xy : Ly * Kx - Kx * Ly = I * (-Kz)
  xz : Lz * Kx - Kx * Lz = I * Ky
  yx : Lx * Ky - Ky * Lx = I * Kz
  yz : Lz * Ky - Ky * Lz = I * (-Kx)

/-- Theorem A for boost z and rotation x (Y = -K_y). -/
theorem theorem_A_zx (V : VectorOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kz = V.Kz * rho) :
    T.tr (rho * (V.Lx * (V.Kz * (-V.Ky) - (-V.Ky) * V.Kz + V.I * V.Lx))) =
      V.I * (T.tr (rho * ((-V.Ky) * (-V.Ky))) + T.tr (rho * (V.Lx * V.Lx))) :=
  theorem_A T.tr rho V.I V.Lx V.Kz (-V.Ky) T.hadd T.hneg T.hI T.hcyc V.hIc h V.zx

/-- Theorem A for boost z and rotation y (Y = K_x). -/
theorem theorem_A_zy (V : VectorOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kz = V.Kz * rho) :
    T.tr (rho * (V.Ly * (V.Kz * V.Kx - V.Kx * V.Kz + V.I * V.Ly))) =
      V.I * (T.tr (rho * (V.Kx * V.Kx)) + T.tr (rho * (V.Ly * V.Ly))) :=
  theorem_A T.tr rho V.I V.Ly V.Kz V.Kx T.hadd T.hneg T.hI T.hcyc V.hIc h V.zy

/-- Theorem A for boost x and rotation y (Y = -K_z). -/
theorem theorem_A_xy (V : VectorOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kx = V.Kx * rho) :
    T.tr (rho * (V.Ly * (V.Kx * (-V.Kz) - (-V.Kz) * V.Kx + V.I * V.Ly))) =
      V.I * (T.tr (rho * ((-V.Kz) * (-V.Kz))) + T.tr (rho * (V.Ly * V.Ly))) :=
  theorem_A T.tr rho V.I V.Ly V.Kx (-V.Kz) T.hadd T.hneg T.hI T.hcyc V.hIc h V.xy

/-- Theorem A for boost x and rotation z (Y = K_y). -/
theorem theorem_A_xz (V : VectorOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kx = V.Kx * rho) :
    T.tr (rho * (V.Lz * (V.Kx * V.Ky - V.Ky * V.Kx + V.I * V.Lz))) =
      V.I * (T.tr (rho * (V.Ky * V.Ky)) + T.tr (rho * (V.Lz * V.Lz))) :=
  theorem_A T.tr rho V.I V.Lz V.Kx V.Ky T.hadd T.hneg T.hI T.hcyc V.hIc h V.xz

/-- Theorem A for boost y and rotation x (Y = K_z). -/
theorem theorem_A_yx (V : VectorOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Ky = V.Ky * rho) :
    T.tr (rho * (V.Lx * (V.Ky * V.Kz - V.Kz * V.Ky + V.I * V.Lx))) =
      V.I * (T.tr (rho * (V.Kz * V.Kz)) + T.tr (rho * (V.Lx * V.Lx))) :=
  theorem_A T.tr rho V.I V.Lx V.Ky V.Kz T.hadd T.hneg T.hI T.hcyc V.hIc h V.yx

/-- Theorem A for boost y and rotation z (Y = -K_x). -/
theorem theorem_A_yz (V : VectorOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Ky = V.Ky * rho) :
    T.tr (rho * (V.Lz * (V.Ky * (-V.Kx) - (-V.Kx) * V.Ky + V.I * V.Lz))) =
      V.I * (T.tr (rho * ((-V.Kx) * (-V.Kx))) + T.tr (rho * (V.Lz * V.Lz))) :=
  theorem_A T.tr rho V.I V.Lz V.Ky (-V.Kx) T.hadd T.hneg T.hI T.hcyc V.hIc h V.yz

/-- Trace no-go: with rho = 1 and an exact D = [X, Y] + I L = 0, I (tr Y^2 + tr L^2) = 0, hence
    tr(Y^2) = -tr(L^2) (multiply by I, I^2 = -1). -/
theorem trace_nogo (tr : R → R) (I L X Y : R)
    (hadd : ∀ a b, tr (a + b) = tr a + tr b)
    (hneg : ∀ a, tr (-a) = -tr a)
    (hI : ∀ a, tr (I * a) = I * tr a)
    (hcyc : ∀ a b, tr (a * b) = tr (b * a))
    (hIc : ∀ a, I * a = a * I) (hI2 : I * I = -1) (hzero : tr 0 = 0)
    (hY : L * X - X * L = I * Y) (hD : X * Y - Y * X + I * L = 0) :
    tr (Y * Y) = -tr (L * L) := by
  have h := theorem_A tr 1 I L X Y hadd hneg hI hcyc hIc (by rw [Semiring.one_mul, Semiring.mul_one]) hY
  rw [hD, Semiring.mul_zero, Semiring.one_mul, Semiring.one_mul, Semiring.one_mul, hzero] at h
  have h2 : I * (I * (tr (Y * Y) + tr (L * L))) = 0 := by
    rw [← h, Semiring.mul_zero]
  rw [II I _ hI2] at h2
  grind

end TheoremA

/-- No positive inner product makes both K_c and L_b Hermitian when tr(K_c^2) = -tr(L_b^2) and
    L_b != 0: Hermitian operators in a positive inner product have tr(X^2) >= 0, and tr(L_b^2) > 0. -/
theorem trace_nogo_positivity (tK tL : Rat) (hrel : tK = -tL) (hK : 0 ≤ tK) (hL : 0 < tL) : False := by
  grind

/-- Transverse floor: on shell j (doubled J = 2j >= 0) with |m| <= j (doubled M), the eigenvalue of
    L^2 - L_a^2, j(j + 1) - m^2, is at least j: J(J + 2) - M^2 >= 2J. -/
theorem transverse_floor (J M : Int) (hM : M * M ≤ J * J) : 2 * J ≤ J * (J + 2) - M * M := by
  have e : J * (J + 2) = J * J + 2 * J := by grind
  rw [e]
  grind

/-- Shells start at k0, so the transverse sum is at least k0 (graviton 2, Weyl 1/2) in every state. -/
theorem transverse_floor_k0 (J K0 M : Int) (hJ : K0 ≤ J) (hM : M * M ≤ J * J) :
    2 * K0 ≤ J * (J + 2) - M * M := by
  have h := transverse_floor J M hM
  grind

/-! ## 6. Koszul grading of the doubled corner -/

/-- tri n = n (n - 1)/2, the number of transpositions that reverse n points. -/
def tri : Nat → Nat
  | 0 => 0
  | n + 1 => tri n + n

theorem tri_succ (n : Nat) : tri (n + 1) = tri n + n := rfl

/-- Concatenating two fermion strings: tri(m + n) = tri m + tri n + m n. -/
theorem tri_add (m : Nat) : ∀ n : Nat, tri (m + n) = tri m + tri n + m * n
  | 0 => by simp [tri]
  | n + 1 => by
      have ih := tri_add m n
      have e : m + (n + 1) = (m + n) + 1 := by omega
      rw [e, tri_succ, tri_succ, ih, Nat.mul_succ]
      omega

/-- The Koszul sign (-1)^(n(n-1)/2) equals the Fermi-loop sign (-1)^floor(n/2). -/
theorem koszul_eq_fermi_loop : ∀ n : Nat, tri n % 2 = n / 2 % 2
  | 0 => rfl
  | n + 1 => by
      have ih := koszul_eq_fermi_loop n
      have hs := tri_succ n
      have h4 : n % 4 = 0 ∨ n % 4 = 1 ∨ n % 4 = 2 ∨ n % 4 = 3 := by omega
      rcases h4 with h | h | h | h <;> omega

/-- Graded tensor product: (-1)^(tri n_L + tri n_R) times the naive sign (-1)^(floor(n_L/2) + floor(n_R/2))
    is +1, so the graded doubled pairing is congruent to the bosonic one in every sector. -/
theorem graded_sign_cancels (nL nR : Nat) : (tri nL + tri nR + nL / 2 + nR / 2) % 2 = 0 := by
  have h1 := koszul_eq_fermi_loop nL
  have h2 := koszul_eq_fermi_loop nR
  omega

/-- Full-word sign: (-1)^tri(n_L + n_R) differs from the graded sign by (-1)^(n_L n_R). -/
theorem fullword_cross_sign (nL nR : Nat) : tri (nL + nR) % 2 = (tri nL + tri nR + nL * nR) % 2 := by
  rw [tri_add]

/-- The cross sign is -1 exactly when both sectors carry an odd number of fermions. -/
theorem cross_odd_iff (nL nR : Nat) : nL * nR % 2 = 1 ↔ (nL % 2 = 1 ∧ nR % 2 = 1) := by
  rw [Nat.mul_mod]
  have h1 : nL % 2 = 0 ∨ nL % 2 = 1 := by omega
  have h2 : nR % 2 = 0 ∨ nR % 2 = 1 := by omega
  rcases h1 with h | h <;> rcases h2 with h' | h' <;> simp [h, h']

/-- Ballot numbers: link states on n points with n mod 2 through-lines. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

def linkDim (n : Nat) : Nat := binom n (n / 2) - (if n < 2 then 0 else binom n (n / 2 - 1))

theorem linkDim_values : (List.range 9).map linkDim = [1, 1, 1, 2, 2, 5, 5, 14, 14] := by decide

/-- Sum of linkDim n_L * linkDim n_R over 0 <= n_L, n_R <= 8 with a predicate on the pair. -/
def pairSum (P : Nat → Nat → Bool) : Nat :=
  ((List.range 9).flatMap (fun a => (List.range 9).map (fun b => (a, b)))).foldl
    (fun acc ab => if P ab.1 ab.2 && (ab.1 + ab.2 != 0) then acc + linkDim ab.1 * linkDim ab.2 else acc) 0

/-- Naive Fermi-loop pairing: every link state of the sectors with floor(n_L/2) + floor(n_R/2) odd is a
    ghost: 1012 per area. -/
theorem naive_ghosts_per_area : pairSum (fun a b => (a / 2 + b / 2) % 2 == 1) = 1012 := by decide +kernel

/-- Full-word Koszul convention: the sectors with n_L and n_R both odd: 484 per area. -/
theorem fullword_ghosts_per_area : pairSum (fun a b => a % 2 == 1 && b % 2 == 1) = 484 := by decide +kernel

/-- Graded tensor product: no ghost sector. -/
theorem graded_ghosts_per_area :
    pairSum (fun a b => (tri a + tri b + a / 2 + b / 2) % 2 == 1) = 0 := by decide +kernel

/-- One spin-2 puncture (four A strands) leaves the Fermi-loop parity of the A sector unchanged. -/
theorem mixed_graviton_parity (nf : Nat) : (nf + 4) / 2 % 2 = tri nf % 2 := by
  have h := koszul_eq_fermi_loop nf
  omega

/-! ## 7. Chirality and matter -/

/-- Doubled B weights of the left-handed Weyl fermion f = (1/2, 0) and of the graviton (2,0) + (0,2). -/
def bF : List Int := [0, 0]
def bG : List Int := [0, 0, 0, 0, 0, 4, 2, 0, -2, -4]

abbrev allEven (xs : List Int) : Prop := ∀ x ∈ xs, x % 2 = 0

theorem bF_even : allEven bF := by decide
theorem bG_even : allEven bG := by decide

/-- A product weight vector picks one weight from each factor; its doubled B weight is the sum. If every
    choice is even, the sum is even, so Gamma_B = exp(i pi (2b)) = +1. -/
theorem sum_even : ∀ xs : List Int, allEven xs → xs.sum % 2 = 0
  | [] => fun _ => rfl
  | x :: xs => fun h => by
      have hx := h x List.mem_cons_self
      have ih := sum_even xs (fun y hy => h y (List.mem_cons_of_mem x hy))
      rw [List.sum_cons]
      omega

/-- No mirror component: a (0, 1/2) component needs an odd doubled B weight, impossible in any product of
    left-handed Weyl fermions and gravitons. -/
theorem no_mirror (xs : List Int) (h : allEven xs) : xs.sum % 2 ≠ 1 := by
  have := sum_even xs h
  omega

/-- No intertwiner f -> fbar: T A_z(f) = A_z(fbar) T with A_z(f) = diag(1/2, -1/2), A_z(fbar) = 0 forces
    T = 0 (entries of the 2 x 2 matrix T). -/
theorem weyl_no_intertwiner (t11 t12 t21 t22 : Rat)
    (h11 : t11 * (1 / 2) = 0) (h12 : t12 * (-1 / 2) = 0) (h21 : t21 * (1 / 2) = 0) (h22 : t22 * (-1 / 2) = 0) :
    t11 = 0 ∧ t12 = 0 ∧ t21 = 0 ∧ t22 = 0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- One family of 16 left-handed Weyl components with nu^c: (multiplicity, 6 Y, 3 (B - L)). -/
def family : List (Nat × Int × Int) := [(6, 1, 1), (3, -4, -1), (3, 2, -1), (2, -3, -3), (1, 6, 3), (1, 0, 3)]

def wsum (f : Int × Int → Int) : List (Nat × Int × Int) → Int
  | [] => 0
  | (m, y, b) :: xs => (m : Int) * f (y, b) + wsum f xs

def components : List (Nat × Int × Int) → Nat
  | [] => 0
  | (m, _, _) :: xs => m + components xs

theorem components_48 : 3 * components family = 48 := by decide

theorem anomaly_Y : 3 * wsum (fun z => z.1) family = 0 := by decide
theorem anomaly_Y3 : 3 * wsum (fun z => z.1 * z.1 * z.1) family = 0 := by decide
theorem anomaly_BL : 3 * wsum (fun z => z.2) family = 0 := by decide
theorem anomaly_BL3 : 3 * wsum (fun z => z.2 * z.2 * z.2) family = 0 := by decide
theorem anomaly_Y2BL : 3 * wsum (fun z => z.1 * z.1 * z.2) family = 0 := by decide
theorem anomaly_YBL2 : 3 * wsum (fun z => z.1 * z.2 * z.2) family = 0 := by decide

end W44Lorentz3D
