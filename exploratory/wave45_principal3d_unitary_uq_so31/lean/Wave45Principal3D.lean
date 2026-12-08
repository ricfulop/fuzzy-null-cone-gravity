/-
W45-PRINCIPAL3D Lean core (pure Init, Lean 4.36.0).

1. Chebyshev q-numbers [0] = 0, [1] = 1, [n + 2] = x [n + 1] - [n] (x = [2]_q = q + 1/q): the spin-j module
   relation, the weight closure of the Drinfeld-Jimbo coproduct, the classical limit x = 2, positivity and
   monotonicity for x >= 2, and the first-order law [n] = n + e (n^3 - n)/6 at x = 2 + e, e^2 = 0, which with
   the two cubic identities gives the (pi/p)^2 laws of the four deformed commutators.
2. The 15 Lorentz commutators of L = A + B, K = I (B - A) from the U_q(sl2)_A (x) U_q(sl2)_B relations:
   eleven exact, four carrying dA + dB or dA - dB; the boost K_z = I (B_z - A_z) is not deformed.
3. Truncation (compression) algebra: P X P is Hermitian when P and X are (exact Hermiticity of the truncated
   principal series); the compressed commutator equals P [X, Y] P minus the leak terms
   P X (1 - P) Y P - P Y (1 - P) X P; a leak that starts and ends on the top shell T is supported on T (the UV
   edge); the polynomial identities behind the edge law [K_x, K_y] + I L_z = I (2J + 3) |C_(J+1)|^2 L_z P_top;
   |C_j|^2 >= 0; the exact graviton edge norms J (2J + 3) |C_(J+1)|^2 on the ten rungs and their increase.
4. Star structure: E_A^dagger = F_B for the Curtright-Zachos map; the Drinfeld-Jimbo coproduct is
   star-compatible when the star maps q^(A_z) to q^(B_z) (real q), and the star sends it to the coproduct
   with exchanged q-powers when it maps q^(A_z) to q^(-B_z) (|q| = 1).
5. Exact obstructions (theorems named nogo_*): the W44 weight-shift no-go for finite modules with the IR
   floors 1, 4, 5, 8 it implies, the |q| = 1 star compatibility forcing q^(2b) = 1 on a weight b, and the trace
   no-go for exact relations among Hermitian operators on a finite-dimensional space (a truncation is not a
   module).
6. Theorem A: tr(rho L D) = I (tr rho Y^2 + tr rho L^2) with Y = -I [L, X] and D = [X, Y] + I L for any rho
   commuting with X, in all six (boost, rotation) pairs; the transverse floor j (j + 1) - m^2 >= j >= |k0|.
7. Koszul signs: the outgoing sign eps(n, t) = (-1)^(tri n + tri t) equals (-1)^((n - t)/2); the inherited
   sign (-1)^(tri n) gives a negative-definite sector exactly when t mod 4 is 2 or 3; sector and ghost counts
   (21 sectors / 923 states for n <= 12, 120 / 912 on the doubled corner, none for the outgoing sign); the
   charged gff norm [5]_q/[3]_q is even in the loop value, positive for x >= 2 and 5/3 at q = 1.
8. Chirality and matter: no mirror component; the Casimir L.K = k0 rho separates (1/2, 1) from (-1/2, 1);
   (k0, rho) and (-k0, -rho) have equal Gel'fand-Naimark coefficients (the rho = 0 control); abelian and
   nonabelian anomaly sums of the 48 Weyl components.
9. Area: exact ballot gluing on every split of 2m <= 24 points; the truncated graviton dimension (N + 3)^2 - 4.
Statements about pi or about operators on Hilbert spaces enter only through hypotheses; nothing here
uses Mathlib.
-/

open Lean.Grind

namespace W45Principal3D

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

/-- Weight closure of the Drinfeld-Jimbo coproduct Delta(E) = E (x) q^(X_z) + q^(-X_z) (x) E on weight vectors:
    with a = q^(2 m1), b = q^(2 m2), (a - a^-1) b + a^-1 (b - b^-1) = a b - (a b)^-1. -/
theorem hopf_weight_closure (a ia b ib : R) : (a - ia) * b + ia * (b - ib) = a * b - ia * ib := by
  grind

theorem qn_three (x : R) : qn x 3 = x * x - 1 := by
  simp only [qn]
  grind

theorem qn_five (x : R) : qn x 5 = x * x * x * x - 3 * (x * x) + 1 := by
  simp only [qn]
  grind

/-- First-order coefficient of [n] at x = 2 + e. -/
def lin : Nat → R
  | 0 => 0
  | 1 => 0
  | n + 2 => 2 * lin (n + 1) - lin n + qn 2 (n + 1)

theorem lin_succ_succ (n : Nat) : (lin (n + 2) : R) = 2 * lin (n + 1) - lin n + qn 2 (n + 1) := rfl

/-- [n] at x = 2 + e with e^2 = 0: [n] = [n]_(q = 1) + e lin n. -/
theorem qn_first_order (e : R) (he : e * e = 0) : ∀ n : Nat, qn (2 + e) n = qn 2 n + e * lin n
  | 0 => by
      show (0 : R) = 0 + e * 0
      grind
  | 1 => by
      show (1 : R) = 1 + e * 0
      grind
  | n + 2 => by
      have h1 := qn_first_order e he (n + 1)
      have h0 := qn_first_order e he n
      rw [qn_succ_succ, h1, h0, qn_succ_succ (2 : R) n, lin_succ_succ]
      grind

/-- Cubic identities in the doubled Cartan weights a2 = L + I K = 2 A_z and b2 = L - I K = 2 B_z (L_z and K_z
    commute): with delta(x) = ([2x]_q - 2x)/2 = e (8x^3 - 2x)/12 + O(e^2), delta_A + delta_B is
    e (L^3 - 3 K^2 L - L)/6 and delta_A - delta_B is I e (3 L^2 K - K^3 - K)/6. -/
theorem cubic_law_sum (I l k : R) (hI : I * I = -1) :
    (l + I * k) * (l + I * k) * (l + I * k) + (l - I * k) * (l - I * k) * (l - I * k)
      - ((l + I * k) + (l - I * k)) = 2 * (l * l * l - 3 * (k * k * l) - l) := by
  grind

theorem cubic_law_diff (I l k : R) (hI : I * I = -1) :
    (l + I * k) * (l + I * k) * (l + I * k) - (l - I * k) * (l - I * k) * (l - I * k)
      - ((l + I * k) - (l - I * k)) = 2 * I * (3 * (l * l * k) - k * k * k - k) := by
  grind

/-- The boost K_z = I (B_z - A_z) is the undeformed compressed boost: with 2 A_z = L + I K and
    2 B_z = L - I K, I (2 B_z - 2 A_z) = 2 K. -/
theorem boost_z_undeformed (I l k : R) (hI : I * I = -1) : I * ((l - I * k) - (l + I * k)) = 2 * k := by
  grind

end QNumbers

/-- Classical limit x = 2: [n] = n, so every defect vanishes at q = 1. -/
theorem qn_classical : ∀ n : Nat, qn (2 : Int) n = n
  | 0 => rfl
  | 1 => rfl
  | n + 2 => by
      rw [qn_succ_succ, qn_classical (n + 1), qn_classical n]
      omega

/-- 6 lin n = n^3 - n: [n]_q = n + e (n^3 - n)/6 + O(e^2) with e = q + 1/q - 2 = (pi/p)^2 + O(p^-4). -/
theorem lin_closed : ∀ n : Nat, 6 * (lin n : Int) = (n : Int) * n * n - n
  | 0 => by decide
  | 1 => by decide
  | n + 2 => by
      have h1 := lin_closed (n + 1)
      have h0 := lin_closed n
      rw [lin_succ_succ, qn_classical (n + 1)]
      push_cast at *
      grind

/-- Spin 1/2 is undeformed: [1] = 1 for every q. -/
theorem spin_half_undeformed {R : Type} [CommRing R] (x : R) : qn x 1 - 1 = 0 := by
  rw [qn_one]
  grind

/-- Real q: x = q + 1/q >= 2 gives [n + 1] - [n] >= 1 and [n] >= 0, so every [n + 1] is positive. -/
theorem qn_monotone (x : Rat) (hx : 2 ≤ x) : ∀ n : Nat, 1 ≤ qn x (n + 1) - qn x n ∧ 0 ≤ qn x n
  | 0 => by
      show 1 ≤ (1 : Rat) - 0 ∧ (0 : Rat) ≤ 0
      constructor <;> grind
  | n + 1 => by
      obtain ⟨h1, h2⟩ := qn_monotone x hx n
      have hpos : 0 ≤ qn x (n + 1) := by grind
      have hm := Rat.mul_nonneg (by grind : (0 : Rat) ≤ x - 2) hpos
      show 1 ≤ qn x (n + 2) - qn x (n + 1) ∧ 0 ≤ qn x (n + 1)
      rw [qn_succ_succ]
      constructor <;> grind

theorem qn_pos (x : Rat) (hx : 2 ≤ x) (n : Nat) : 0 < qn x (n + 1) := by
  obtain ⟨h1, h2⟩ := qn_monotone x hx n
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

/-- U_q(sl2)_A (x) U_q(sl2)_B in Cartesian form with the q-deformation of [X_x, X_y] = I X_z isolated in dA,
    dB (dA = A_z - [2 A_z]_q/2 on weight vectors). -/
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

/-- The deformation is visible: if dA + dB != 0 then [L_x, L_y] != I L_z. -/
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

/-! ## 3. Truncation algebra and the UV edge -/

/-- An additive, anti-multiplicative star (the adjoint). -/
structure Star (R : Type) [Ring R] where
  st : R → R
  hmul : ∀ a b, st (a * b) = st b * st a
  hadd : ∀ a b, st (a + b) = st a + st b

/-- Exact Hermiticity of a truncation: the compression P X P of a Hermitian X by a Hermitian projection is
    Hermitian. Every Hermiticity defect of the q = 1 design is therefore exactly 0. -/
theorem compression_hermitian (S : Star R) (P X : R) (hP : S.st P = P) (hX : S.st X = X) :
    S.st (P * X * P) = P * X * P := by
  rw [S.hmul, S.hmul, hP, hX, Semiring.mul_assoc]

/-- The compressed commutator is P [X, Y] P minus the leak terms through 1 - P. -/
theorem compression_commutator (P X Y : R) (hP : P * P = P) :
    (P * X * P) * (P * Y * P) - (P * Y * P) * (P * X * P)
      = P * (X * Y - Y * X) * P - (P * X * (1 - P) * Y * P - P * Y * (1 - P) * X * P) := by
  have hPP : ∀ z : R, P * (P * z) = P * z := by
    intro z
    rw [← Semiring.mul_assoc, hP]
  simp only [Semiring.mul_assoc, hPP, mul_sub_distrib, sub_mul_distrib, Semiring.mul_one]
  grind

/-- Edge confinement: if the leak out of the truncation starts on the top shell (A = T A) and the leak back
    ends on it (B = B T), the leak term A B is supported on the top shell. K moves j by at most one, so only
    the top shell leaks, and every commutator defect of the q = 1 design lives on the UV edge. -/
theorem edge_confinement (T A B : R) (hA : A = T * A) (hB : B = B * T) : A * B = T * (A * B) * T := by
  calc A * B = (T * A) * (B * T) := by rw [← hA, ← hB]
    _ = T * (A * B) * T := by simp only [Semiring.mul_assoc]

/-- Curtright-Zachos star: E_A = E_A^cl phi(A_z) and F_B = phi(B_z) F_B^cl; if (E_A^cl)^dagger = F_B^cl and
    phi(A_z)^dagger = phi(B_z) (real Taylor coefficients at real q and A_z^dagger = B_z), then
    E_A^dagger = F_B. -/
theorem cz_star (S : Star R) (Ecl Fcl phiA phiB : R) (hE : S.st Ecl = Fcl) (hphi : S.st phiA = phiB) :
    S.st (Ecl * phiA) = phiB * Fcl := by
  rw [S.hmul, hE, hphi]

end Lorentz

/-- L_z part of the edge law: K_- (1 - P) K_+ - K_+ (1 - P) K_- on |J, m> of the top shell is
    |C_(J+1)|^2 ((J + m + 1)(J + m + 2) - (J - m + 1)(J - m + 2)) = |C_(J+1)|^2 2 m (2J + 3). -/
theorem edge_law_z (J m : Rat) :
    (J + m + 1) * (J + m + 2) - (J - m + 1) * (J - m + 2) = 2 * m * (2 * J + 3) := by
  grind

/-- L_+ part of the edge law: the two leak paths through shell J + 1 factor through
    sqrt((J - m)(J + m + 1)) with coefficients J + m + 2 and J + 1 - m, which add to 2J + 3. -/
theorem edge_law_factor_plus (J m : Rat) :
    ((J + m + 1) * (J + m + 2)) * ((J + 1) * (J + 1) - (m + 1) * (m + 1))
      = (J + m + 2) * (J + m + 2) * ((J - m) * (J + m + 1)) := by
  grind

theorem edge_law_factor_minus (J m : Rat) :
    ((J + 1) * (J + 1) - m * m) * ((J + 1 - m) * (J - m))
      = (J + 1 - m) * (J + 1 - m) * ((J - m) * (J + m + 1)) := by
  grind

theorem edge_law_plus (J m : Rat) : (J + m + 2) + (J + 1 - m) = 2 * J + 3 := by
  grind

theorem sq_nonneg' (a : Rat) : 0 ≤ a * a := by
  rcases (Rat.le_total : (0 : Rat) ≤ a ∨ a ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -a := by grind
    have := Rat.mul_nonneg h' h'
    grind

/-- |C_j|^2 = (j^2 - k0^2)(j^2 + rho^2)/(j^2 (4 j^2 - 1)) >= 0 on the shells j >= |k0|, j >= 1. -/
theorem c2_nonneg (j k0 rho c2 : Rat) (hj : 1 ≤ j) (hk : k0 * k0 ≤ j * j)
    (hc : c2 * (j * j * (4 * (j * j) - 1)) = (j * j - k0 * k0) * (j * j + rho * rho)) : 0 ≤ c2 := by
  have hj1 := sq_nonneg' (j - 1)
  have hr := sq_nonneg' rho
  have hjj : 1 ≤ j * j := by grind
  have hden : 0 < j * j * (4 * (j * j) - 1) := Rat.mul_pos (by grind) (by grind)
  have hnum := Rat.mul_nonneg (by grind : (0 : Rat) ≤ j * j - k0 * k0) (by grind : (0 : Rat) ≤ j * j + rho * rho)
  apply Classical.byContradiction
  intro hn
  have hneg := Rat.mul_pos (by grind : (0 : Rat) < -c2) hden
  grind

/-- Graviton edge norm J (2J + 3) |C_(J+1)|^2 (k0 = 2, rho = 1) as numerator and denominator. -/
def eNum (J : Int) : Int := J * (2 * J + 3) * ((J + 1) * (J + 1) - 4) * ((J + 1) * (J + 1) + 1)
def eDen (J : Int) : Int := (J + 1) * (J + 1) * (4 * (J + 1) * (J + 1) - 1)

/-- (J_max, numerator, denominator) on the ten rungs A = 128 ... 65536 (J_max = 2 + N(A), N(A) = 5 ... 14). -/
def edgeRungs : List (Int × Int × Int) :=
  [(7, 455, 16), (8, 50512, 1377), (9, 21816, 475), (10, 47580, 847), (11, 55825, 828), (12, 13464, 169),
   (13, 40976, 441), (14, 699244, 6525), (15, 242865, 1984), (16, 440800, 3179)]

theorem edge_rung_values : edgeRungs.all (fun r => eNum r.1 * r.2.2 == r.2.1 * eDen r.1) = true := by
  decide +kernel

theorem edge_rungs_increasing :
    (List.range 9).all (fun i => eNum (i + 7) * eDen (i + 8) < eNum (i + 8) * eDen (i + 7)) = true := by
  decide +kernel

/-! ## 4. Hopf star compatibility -/

section HopfStar

variable {R T : Type} [Ring R] [Ring T]

/-- Two-particle star data: the star of T acts factorwise on the two commuting tensor legs i1, i2. -/
structure TensorStar (R T : Type) [Ring R] [Ring T] where
  stR : R → R
  stT : T → T
  i1 : R → T
  i2 : R → T
  hmulT : ∀ a b, stT (a * b) = stT b * stT a
  haddT : ∀ a b, stT (a + b) = stT a + stT b
  h1 : ∀ a, stT (i1 a) = i1 (stR a)
  h2 : ∀ a, stT (i2 a) = i2 (stR a)
  hcomm : ∀ a b, i1 a * i2 b = i2 b * i1 a

/-- Drinfeld-Jimbo coproduct Delta(Y) = Y (x) q^(X_z) + q^(-X_z) (x) Y. -/
def cop (S : TensorStar R T) (Y k ki : R) : T := S.i1 Y * S.i2 k + S.i1 ki * S.i2 Y

/-- Real q: the star maps q^(+-A_z) to q^(+-B_z), so Delta(E_A)^dagger = Delta(F_B). -/
theorem coproduct_star_real (S : TensorStar R T) (E F qA qAi qB qBi : R)
    (hE : S.stR E = F) (hq : S.stR qA = qB) (hqi : S.stR qAi = qBi) :
    S.stT (cop S E qA qAi) = cop S F qB qBi := by
  unfold cop
  rw [S.haddT, S.hmulT, S.hmulT, S.h1, S.h2, S.h1, S.h2, hE, hq, hqi, ← S.hcomm, ← S.hcomm]

/-- |q| = 1: the star maps q^(+-A_z) to q^(-+B_z), so Delta(E_A)^dagger is the coproduct of F_B with
    exchanged q-powers. -/
theorem coproduct_star_unit_circle (S : TensorStar R T) (E F qA qAi qB qBi : R)
    (hE : S.stR E = F) (hq : S.stR qA = qBi) (hqi : S.stR qAi = qB) :
    S.stT (cop S E qA qAi) = cop S F qBi qB := by
  unfold cop
  rw [S.haddT, S.hmulT, S.hmulT, S.h1, S.h2, S.h1, S.h2, hE, hq, hqi, ← S.hcomm, ← S.hcomm]

end HopfStar

/-! ## 5. Exact obstructions -/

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

/-- A root vector E_A shifts the A weight by one and fixes the B weight. -/
theorem root_vector_isotropic (au bu aw bw : Rat) (ha : aw = au + 1) (hb : bw = bu) :
    au ≠ bu ∨ aw ≠ bw := by
  apply Classical.byContradiction
  intro h
  have h1 : au = bu := Classical.byContradiction fun hn => h (Or.inl hn)
  have h2 : aw = bw := Classical.byContradiction fun hn => h (Or.inr hn)
  grind

/-- W44 weight-shift no-go: on a finite module with a weight basis where E_A has a nonzero matrix element
    u -> w, no Lorentz-star-invariant Hermitian form is positive definite. The principal series escapes it:
    its A_z, B_z have no real weight basis with a_u = conj(b_u) shifted by E_A inside a finite module. -/
theorem nogo_weight_shift {n : Nat} (a b : Fin n → Rat) (G : Fin n → Fin n → Rat)
    (hinv : ∀ u v, a u * G u v = G u v * b v) (u w : Fin n) (ha : a w = a u + 1) (hb : b w = b u) :
    ¬ (∀ v, 0 < G v v) := by
  intro hpos
  have he := posdef_forces_equal_weights a b G hinv hpos
  rcases root_vector_isotropic (a u) (b u) (a w) (b w) ha hb with h | h
  · exact h (he u)
  · exact h (he w)

/-- Doubled weights (2a, 2b) of the W44 finite modules. -/
def wF : List (Int × Int) := [(1, 0), (-1, 0)]
def wG : List (Int × Int) :=
  [(4, 0), (2, 0), (0, 0), (-2, 0), (-4, 0), (0, 4), (0, 2), (0, 0), (0, -2), (0, -4)]

def sumset (xs ys : List (Int × Int)) : List (Int × Int) :=
  xs.flatMap (fun x => ys.map (fun y => (x.1 + y.1, x.2 + y.2)))

def iabs (z : Int) : Int := if z < 0 then -z else z

/-- max |2a - 2b| over a weight list: the W44 Hermiticity floor 2 max |a - b|. -/
def lb : List (Int × Int) → Int
  | [] => 0
  | x :: xs => max (iabs (x.1 - x.2)) (lb xs)

/-- W44 floor: an eigenvector of K_z with eigenvalue -I (a - b), a != b, has
    ||(K_z - K_z^dagger) psi||^2 >= 4 (a - b)^2 in every positive inner product. -/
theorem nogo_finite_module_floor (a b zr zi d2 : Rat)
    (hre : zr = 0 - 0) (him : zi = (-(a - b)) - (a - b))
    (hcs : zr * zr + zi * zi ≤ d2) : 4 * ((a - b) * (a - b)) ≤ d2 := by
  subst hre him
  grind

theorem lb_f : lb wF = 1 := by decide
theorem lb_g : lb wG = 4 := by decide
theorem lb_gf : lb (sumset wG wF) = 5 := by decide
theorem lb_gg : lb (sumset wG wG) = 8 := by decide +kernel

/-- |q| = 1: Hopf-star compatibility on a weight b requires the star image q^(-b) of q^(b) to equal q^(b), so
    q^(2b) = 1; for p > 2 this fails on the weight b = 1/2 (q^(2b) = q, the first weight of a Weyl fermion). -/
theorem nogo_unit_circle_star {R : Type} [Ring R] (k ki : R) (hinv : k * ki = 1) (hcompat : ki = k) :
    k * k = 1 := by
  rw [hcompat] at hinv
  exact hinv

section TraceNogo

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

/-- Theorem A identity: tr(rho L D) = I (tr(rho Y^2) + tr(rho L^2)) with D = [X, Y] + I L, for any rho
    commuting with X and [L, X] = I Y. -/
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

/-- Trace no-go: with rho = 1 and an exact D = [X, Y] + I L = 0, tr(Y^2) = -tr(L^2). -/
theorem nogo_trace_finite (tr : R → R) (I L X Y : R)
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

end TraceNogo

/-- A finite truncation cannot carry exact Lorentz relations with Hermitian generators: Hermitian operators in
    a positive inner product have tr(X^2) >= 0, tr(L_b^2) > 0 for L_b != 0, contradicting tr(Y^2) = -tr(L^2).
    So the q = 1 truncation must break a relation somewhere, and it does so only on the UV edge. -/
theorem nogo_trace_positivity (tK tL : Rat) (hrel : tK = -tL) (hK : 0 ≤ tK) (hL : 0 < tL) : False := by
  grind

/-! ## 6. Theorem A in all six boost/rotation pairs and the transverse floor -/

section TheoremA

variable {R : Type} [Ring R]

/-- A trace functional on R: additive, odd, I-linear and cyclic. -/
structure TraceFn (R : Type) [Ring R] (I : R) where
  tr : R → R
  hadd : ∀ a b, tr (a + b) = tr a + tr b
  hneg : ∀ a, tr (-a) = -tr a
  hI : ∀ a, tr (I * a) = I * tr a
  hcyc : ∀ a b, tr (a * b) = tr (b * a)

/-- Y = -I [L, X]. -/
def yop (I L X : R) : R := -(I * (L * X - X * L))

theorem yop_relation (I L X : R) (hI2 : I * I = -1) : L * X - X * L = I * yop I L X := by
  unfold yop
  rw [Ring.mul_neg, ← Semiring.mul_assoc, hI2, Ring.neg_mul, Semiring.one_mul]
  grind

/-- Theorem A with Y = -I [L, X]: no relation among the generators is assumed, so it holds for the deformed
    design and for the truncations alike. -/
theorem theorem_A_def (T : TraceFn R I) (rho L X : R) (hIc : ∀ a, I * a = a * I) (hI2 : I * I = -1)
    (hcomm : rho * X = X * rho) :
    T.tr (rho * (L * (X * yop I L X - yop I L X * X + I * L))) =
      I * (T.tr (rho * (yop I L X * yop I L X)) + T.tr (rho * (L * L))) :=
  theorem_A T.tr rho I L X (yop I L X) T.hadd T.hneg T.hI T.hcyc hIc hcomm (yop_relation I L X hI2)

/-- Six Hermitian generators (no relations assumed). -/
structure SixOps (R : Type) [Ring R] where
  I : R
  Lx : R
  Ly : R
  Lz : R
  Kx : R
  Ky : R
  Kz : R
  hIc : ∀ y : R, I * y = y * I
  hI2 : I * I = -1

/-- The Theorem A statement for boost X, transverse rotation L. -/
abbrev ThmA (V : SixOps R) (T : TraceFn R V.I) (rho L X : R) : Prop :=
  T.tr (rho * (L * (X * yop V.I L X - yop V.I L X * X + V.I * L))) =
    V.I * (T.tr (rho * (yop V.I L X * yop V.I L X)) + T.tr (rho * (L * L)))

theorem theorem_A_zx (V : SixOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kz = V.Kz * rho) :
    ThmA V T rho V.Lx V.Kz := theorem_A_def T rho V.Lx V.Kz V.hIc V.hI2 h

theorem theorem_A_zy (V : SixOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kz = V.Kz * rho) :
    ThmA V T rho V.Ly V.Kz := theorem_A_def T rho V.Ly V.Kz V.hIc V.hI2 h

theorem theorem_A_xy (V : SixOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kx = V.Kx * rho) :
    ThmA V T rho V.Ly V.Kx := theorem_A_def T rho V.Ly V.Kx V.hIc V.hI2 h

theorem theorem_A_xz (V : SixOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Kx = V.Kx * rho) :
    ThmA V T rho V.Lz V.Kx := theorem_A_def T rho V.Lz V.Kx V.hIc V.hI2 h

theorem theorem_A_yx (V : SixOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Ky = V.Ky * rho) :
    ThmA V T rho V.Lx V.Ky := theorem_A_def T rho V.Lx V.Ky V.hIc V.hI2 h

theorem theorem_A_yz (V : SixOps R) (T : TraceFn R V.I) (rho : R) (h : rho * V.Ky = V.Ky * rho) :
    ThmA V T rho V.Lz V.Ky := theorem_A_def T rho V.Lz V.Ky V.hIc V.hI2 h

end TheoremA

/-- Transverse floor: on shell j (doubled J = 2j >= 0) with |m| <= j (doubled M), the eigenvalue of
    L^2 - L_a^2, j(j + 1) - m^2, is at least j: J(J + 2) - M^2 >= 2J. -/
theorem transverse_floor (J M : Int) (hM : M * M ≤ J * J) : 2 * J ≤ J * (J + 2) - M * M := by
  have e : J * (J + 2) = J * J + 2 * J := by grind
  rw [e]
  grind

/-- Shells start at j = |k0|, so the transverse sum is at least |k0| (|m| in the Gel'fand-Naimark label). -/
theorem transverse_floor_k0 (J K0 M : Int) (hJ : K0 ≤ J) (hM : M * M ≤ J * J) :
    2 * K0 ≤ J * (J + 2) - M * M := by
  have h := transverse_floor J M hM
  grind

/-! ## 7. Koszul signs and sewing -/

/-- tri n = n (n - 1)/2, the number of transpositions that reverse n points: rev(n) = (-1)^(tri n). -/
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

/-- The reversal sign (-1)^(n(n-1)/2) equals (-1)^floor(n/2). -/
theorem koszul_eq_fermi_loop : ∀ n : Nat, tri n % 2 = n / 2 % 2
  | 0 => rfl
  | n + 1 => by
      have ih := koszul_eq_fermi_loop n
      have hs := tri_succ n
      have h4 : n % 4 = 0 ∨ n % 4 = 1 ∨ n % 4 = 2 ∨ n % 4 = 3 := by omega
      rcases h4 with h | h | h | h <;> omega

/-- Outgoing sign identity: eps(n, t) = rev(n) rev(t) = (-1)^(tri (t + 2k) + tri t) = (-1)^k with
    k = (n - t)/2, the loop-parity sign that relates the Fermi Gram G(-delta) to S G(delta) S. -/
theorem outgoing_sign_identity (t k : Nat) : (tri (t + 2 * k) + tri t) % 2 = k % 2 := by
  rw [tri_add]
  have h := koszul_eq_fermi_loop (2 * k)
  have e : 2 * k / 2 = k := by omega
  rw [e] at h
  have e2 : t * (2 * k) = 2 * (t * k) := by rw [Nat.mul_left_comm]
  rw [e2]
  omega

/-- Inherited sign: rev(n) times the loop-parity sign is -1 exactly when t mod 4 is 2 or 3. -/
theorem inherited_negative_iff (t k : Nat) :
    (tri (t + 2 * k) + k) % 2 = 1 ↔ (t % 4 = 2 ∨ t % 4 = 3) := by
  have h1 := outgoing_sign_identity t k
  have h2 := koszul_eq_fermi_loop t
  constructor <;> intro h <;> omega

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

def descFact (n : Nat) : Nat → Nat
  | 0 => 1
  | k + 1 => (n - k) * descFact n k

def binom (n k : Nat) : Nat := if k ≤ n then descFact n k / fact k else 0

/-- Number of link states on n points with t through-lines (n - t even, t <= n). -/
def linkDim (n t : Nat) : Nat :=
  let k := (n - t) / 2
  binom n k - (if k = 0 then 0 else binom n (k - 1))

def sectorsOf (n : Nat) : List (Nat × Nat) :=
  ((List.range (n + 1)).filter (fun t => (n - t) % 2 == 0)).map (fun t => (n, t))

/-- The f^n sectors (n, t) with 1 <= n <= 12. -/
def fSectors : List (Nat × Nat) := (List.range 12).flatMap (fun i => sectorsOf (i + 1))

def ghostSectors (neg : Nat → Nat → Bool) : List (Nat × Nat) := fSectors.filter (fun s => neg s.1 s.2)

def dimSum (xs : List (Nat × Nat)) : Nat := xs.foldl (fun acc s => acc + linkDim s.1 s.2) 0

/-- Sign of the sewing form relative to the positive Gram S G(delta) S: inherited rev(n) times the loop
    parity (-1)^((n - t)/2), outgoing rev(n) rev(t) times the same parity. -/
def inherited (n t : Nat) : Bool := (tri n + (n - t) / 2) % 2 == 1
def outgoing (n t : Nat) : Bool := (tri n + tri t + (n - t) / 2) % 2 == 1

theorem fSectors_count : fSectors.length = 48 ∧ dimSum fSectors = 1911 := by decide +kernel

theorem inherited_sectors :
    ghostSectors inherited = [(2, 2), (3, 3), (4, 2), (5, 3), (6, 2), (6, 6), (7, 3), (7, 7), (8, 2), (8, 6),
      (9, 3), (9, 7), (10, 2), (10, 6), (10, 10), (11, 3), (11, 7), (11, 11), (12, 2), (12, 6), (12, 10)] := by
  decide +kernel

theorem inherited_ghost_states : dimSum (ghostSectors inherited) = 923 := by decide +kernel

theorem outgoing_no_ghost_sector : ghostSectors outgoing = [] := by decide +kernel

/-- Doubled corner: n_L, n_R <= 6 with (0, 0) excluded; an empty side is the single sector (0, 0). -/
def sideSectors : List (Nat × Nat) := (0, 0) :: (List.range 6).flatMap (fun i => sectorsOf (i + 1))

def doubled : List ((Nat × Nat) × (Nat × Nat)) :=
  (sideSectors.flatMap (fun l => sideSectors.map (fun r => (l, r)))).filter (fun lr => lr.1.1 + lr.2.1 != 0)

def dimD (lr : (Nat × Nat) × (Nat × Nat)) : Nat := linkDim lr.1.1 lr.1.2 * linkDim lr.2.1 lr.2.2

/-- Inherited doubled sector: negative definite when exactly one side has tri t odd. -/
def negD (lr : (Nat × Nat) × (Nat × Nat)) : Bool := (tri lr.1.2 + tri lr.2.2) % 2 == 1

theorem doubled_counts : doubled.length = 255 ∧ doubled.foldl (fun a x => a + dimD x) 0 = 1848 := by
  decide +kernel

theorem doubled_inherited_ghosts :
    (doubled.filter negD).length = 120 ∧ (doubled.filter negD).foldl (fun a x => a + dimD x) 0 = 912 := by
  decide +kernel

/-- Charged gff (two Fermi strands, two through-lines): inherited sign rev(2) = -1, outgoing sign
    rev(2) rev(2) = +1. -/
theorem charged_gff_signs : tri 2 % 2 = 1 ∧ (tri 2 + tri 2) % 2 = 0 := by decide

/-- The charged norm v^T G v = [5]_q/[3]_q = (x^4 - 3x^2 + 1)/(x^2 - 1) is even in the loop value x. -/
theorem charged_norm_even {R : Type} [CommRing R] (x : R) : qn (-x) 5 = qn x 5 ∧ qn (-x) 3 = qn x 3 := by
  rw [qn_five, qn_five, qn_three, qn_three]
  constructor <;> grind

/-- With y = x^2 - 4: [5] = y^2 + 5y + 5 and [3] = y + 3, both positive for y >= 0. -/
theorem charged_y_shift {R : Type} [CommRing R] (x y : R) (hy : y = x * x - 4) :
    qn x 5 = y * y + 5 * y + 5 ∧ qn x 3 = y + 3 := by
  rw [qn_five, qn_three, hy]
  constructor <;> grind

/-- Positivity: if n [3] = [5] at a loop value x >= 2, then n > 0 (the charged sector is not a ghost under
    the outgoing sign). -/
theorem charged_norm_pos (x n : Rat) (hx : 2 ≤ x) (hn : n * qn x 3 = qn x 5) : 0 < n := by
  rw [qn_five, qn_three] at hn
  have h0 : 0 ≤ x - 2 := by grind
  have hy : 0 ≤ x * x - 4 := by
    have := Rat.mul_nonneg h0 h0
    grind
  have hyy := Rat.mul_nonneg hy hy
  have h3 : 0 < x * x - 1 := by grind
  have h5 : 0 < x * x * x * x - 3 * (x * x) + 1 := by grind
  apply Classical.byContradiction
  intro hneg
  have h1 : 0 ≤ -n := by grind
  have h2 := Rat.mul_nonneg h1 (by grind : (0 : Rat) ≤ x * x - 1)
  grind

/-- q = 1 (x = 2): [5] = 5 and [3] = 3, so the charged norm is 5/3. -/
theorem charged_norm_q1 : qn (2 : Rat) 5 = 5 ∧ qn (2 : Rat) 3 = 3 := by
  rw [qn_five, qn_three]
  constructor <;> grind

/-! ## 8. Chirality and matter -/

/-- Doubled B weights of the left-handed Weyl fermion f = (1/2, 0) and of the graviton (2,0) + (0,2). -/
def bF : List Int := [0, 0]
def bG : List Int := [0, 0, 0, 0, 0, 4, 2, 0, -2, -4]

abbrev allEven (xs : List Int) : Prop := ∀ x ∈ xs, x % 2 = 0

theorem bF_even : allEven bF := by decide
theorem bG_even : allEven bG := by decide

theorem sum_even : ∀ xs : List Int, allEven xs → xs.sum % 2 = 0
  | [] => fun _ => rfl
  | x :: xs => fun h => by
      have hx := h x List.mem_cons_self
      have ih := sum_even xs (fun y hy => h y (List.mem_cons_of_mem x hy))
      rw [List.sum_cons]
      omega

/-- No mirror component: a (0, 1/2) component needs an odd doubled B weight. -/
theorem no_mirror (xs : List Int) (h : allEven xs) : xs.sum % 2 ≠ 1 := by
  have := sum_even xs h
  omega

/-- The chirality Casimir C2 = L.K = k0 rho is central; an intertwiner T with T C(f) = C(fbar) T between
    (k0, rho) and (-k0, rho) vanishes when k0 rho != 0 (entrywise statement). -/
theorem casimir_separates (t k0 rho : Rat) (h : t * (k0 * rho) = (-k0 * rho) * t) (hk : k0 ≠ 0)
    (hr : rho ≠ 0) : t = 0 := by
  have h1 : (2 * k0 * rho) * t = 0 := by grind
  rcases Rat.mul_eq_zero.mp h1 with h2 | h2
  · rcases Rat.mul_eq_zero.mp h2 with h3 | h3
    · exact absurd (by grind : k0 = 0) hk
    · exact absurd h3 hr
  · exact h2

/-- Casimir gap |C(f) - C(fbar)| = 2 |k0| rho = rho for the Weyl fermion k0 = 1/2. -/
theorem casimir_gap (rho : Rat) : (1 / 2) * rho - (-(1 / 2)) * rho = rho := by
  grind

/-- (k0, rho) and (-k0, -rho) have equal Gel'fand-Naimark coefficients (numerators of A_j and |C_j|^2), so
    at rho = 0 the pair (1/2, 0), (-1/2, 0) is equivalent: the one-dimensional control intertwiner. -/
theorem gn_equivalence (j k0 rho : Rat) :
    (-k0) * (-rho) = k0 * rho ∧
      (j * j - (-k0) * (-k0)) * (j * j + (-rho) * (-rho)) = (j * j - k0 * k0) * (j * j + rho * rho) := by
  constructor <;> grind

/-- One family of 16 left-handed Weyl components with nu^c: (SU(3) anomaly index c3 (+1 for 3, -1 for 3bar,
    0 for singlets), SU(2) dimension d2, 6 Y, 3 (B - L)). -/
def family : List (Int × Int × Int × Int) :=
  [(1, 2, 1, 1), (-1, 1, -4, -1), (-1, 1, 2, -1), (0, 2, -3, -3), (0, 1, 6, 3), (0, 1, 0, 3)]

def colors (c3 : Int) : Int := if c3 = 0 then 1 else 3

def mult (c : Int × Int × Int × Int) : Int := colors c.1 * c.2.1

def colored (c : Int × Int × Int × Int) : Int := if c.1 = 0 then 0 else 1

def doublet (c : Int × Int × Int × Int) : Int := if c.2.1 = 2 then 1 else 0

def wsum (f : Int × Int × Int × Int → Int) : List (Int × Int × Int × Int) → Int
  | [] => 0
  | c :: cs => f c + wsum f cs

theorem components_48 : 3 * wsum mult family = 48 := by decide
theorem anomaly_grav_Y : wsum (fun c => mult c * c.2.2.1) family = 0 := by decide
theorem anomaly_Y3 : wsum (fun c => mult c * (c.2.2.1 * c.2.2.1 * c.2.2.1)) family = 0 := by decide
theorem anomaly_grav_BL : wsum (fun c => mult c * c.2.2.2) family = 0 := by decide
theorem anomaly_BL3 : wsum (fun c => mult c * (c.2.2.2 * c.2.2.2 * c.2.2.2)) family = 0 := by decide
theorem anomaly_Y2BL : wsum (fun c => mult c * (c.2.2.1 * c.2.2.1 * c.2.2.2)) family = 0 := by decide
theorem anomaly_YBL2 : wsum (fun c => mult c * (c.2.2.1 * c.2.2.2 * c.2.2.2)) family = 0 := by decide
theorem anomaly_su3_su3_Y : wsum (fun c => colored c * c.2.1 * c.2.2.1) family = 0 := by decide
theorem anomaly_su3_su3_BL : wsum (fun c => colored c * c.2.1 * c.2.2.2) family = 0 := by decide
theorem anomaly_su3_cubed : wsum (fun c => c.1 * c.2.1) family = 0 := by decide
theorem anomaly_su2_su2_Y : wsum (fun c => doublet c * colors c.1 * c.2.2.1) family = 0 := by decide
theorem anomaly_su2_su2_BL : wsum (fun c => doublet c * colors c.1 * c.2.2.2) family = 0 := by decide
theorem doublets_per_family : wsum (fun c => doublet c * colors c.1) family = 4 := by decide

/-! ## 9. Area -/

def catalan (n : Nat) : Nat := binom (2 * n) n / (n + 1)

/-- Gluing a and b points: link states with matched through-lines. -/
def glue (a b : Nat) : Nat :=
  ((List.range (min a b + 1)).filter (fun t => (a - t) % 2 == 0 && (b - t) % 2 == 0)).foldl
    (fun acc t => acc + linkDim a t * linkDim b t) 0

def gluingOK (m : Nat) : Bool := (List.range (2 * m + 1)).all (fun a => glue a (2 * m - a) == catalan m)

/-- Exact ballot gluing: for every split a + b = 2m <= 24, sum_t linkDim(a, t) linkDim(b, t) = Catalan(m). -/
theorem ballot_gluing : (List.range 13).all gluingOK = true := by decide +kernel

theorem catalan_values : (List.range 8).map catalan = [1, 1, 2, 5, 14, 42, 132, 429] := by decide +kernel

/-- Dimension of the truncated graviton (k0 = 2) with N shells above j = 2: sum_(j = 2)^(2 + N) (2j + 1). -/
def dimG : Nat → Nat
  | 0 => 5
  | N + 1 => dimG N + (2 * (N + 3) + 1)

theorem dimG_closed : ∀ N : Nat, dimG N + 4 = (N + 3) * (N + 3)
  | 0 => rfl
  | N + 1 => by
      have ih := dimG_closed N
      show dimG N + (2 * (N + 3) + 1) + 4 = (N + 1 + 3) * (N + 1 + 3)
      have e : (N + 1 + 3) * (N + 1 + 3) = (N + 3) * (N + 3) + (2 * (N + 3) + 1) := by
        rw [Nat.add_assoc N 1 3, Nat.add_comm 1 3, ← Nat.add_assoc N 3 1, Nat.add_mul, Nat.mul_add,
          Nat.mul_one, Nat.one_mul]
        omega
      omega

/-- Top rung (N = 14): dim g = 285 and D_gg = 285^2 = 81225. -/
theorem dimG_top : dimG 14 = 285 ∧ dimG 14 * dimG 14 = 81225 := by decide

end W45Principal3D
