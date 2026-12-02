/-
  Formal Lean 4.36.0 Certificates for Wave 12 Pillar 3:
  Finite-N Matrix Quantum Gravity Chaos, SFF Plateau, Symplectic Gauss Conservation,
  ETH Scar Outlier Variance Separation, and SU(3) Cayley-Hamilton Trace Identity.

  Pure Lean 4.36.0 core `Init` (zero external dependencies, zero `sorry`):
    ELAN_OFFLINE=1 /Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean \
      wave12_pillar3_matrix_chaos_theorems.lean
-/

namespace Wave12Pillar3

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -a := by omega
    have hnn := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hnn
    exact hnn

private theorem int_nonneg_pow4 (a : Int) : 0 ≤ a * a * a * a := by
  have h2 : 0 ≤ a * a := int_sq_nonneg a
  have h4 : 0 ≤ (a * a) * (a * a) := Int.mul_nonneg h2 h2
  have hassoc : (a * a) * (a * a) = a * a * a * a := by
    rw [← Int.mul_assoc]
  rw [← hassoc]
  exact h4

-- ============================================================================
-- Theorem 1: MSS Chaos Bound Monotonicity & Sub-MSS Quarter-Power Dominance
-- ============================================================================

/-- Rational / integer-scaled MSS chaos bound B(T) = 2 * pi_num * T / pi_den
    is strictly monotone in temperature T, positive for T > 0, and strictly dominates
    classical Yang-Mills Gur-Ari-Hanada-Shenker scaling lam^4 <= c * T at large T:
    whenever lam >= 0, T >= 1, lam^4 <= c * T, and c <= 16 * T^3 (corresponding to
    lam <= 2*T < 2*pi*T since pi > 3), we get lam <= 2*T and (with pi_num > 3 * pi_den)
    pi_den * lam < 2 * pi_num * T. -/
theorem mss_chaos_bound_scaling_monotone
    (pi_num pi_den T1 T2 c lam : Int)
    (h_pi_lb : 3 * pi_den < pi_num)
    (h_pi_den : 0 < pi_den)
    (hT1 : 0 < T1)
    (hT_le : T1 ≤ T2)
    (hlam : 0 ≤ lam)
    (h_gahs : lam * lam * lam * lam ≤ c * T2)
    (h_regime : c ≤ 16 * T2 * T2 * T2) :
    (2 * pi_num * T1 ≤ 2 * pi_num * T2) ∧
    (lam ≤ 2 * T2) ∧
    (pi_den * lam < 2 * pi_num * T2) := by
  have hT2_pos : 0 < T2 := by omega
  have hpi_pos : 0 < 2 * pi_num := by omega
  have h_mono : 2 * pi_num * T1 ≤ 2 * pi_num * T2 :=
    Int.mul_le_mul_of_nonneg_left hT_le (by omega)
  have hcT2 : c * T2 ≤ (16 * T2 * T2 * T2) * T2 :=
    Int.mul_le_mul_of_nonneg_right h_regime (by omega)
  have h_pow_le : lam * lam * lam * lam ≤ (2 * T2) * (2 * T2) * (2 * T2) * (2 * T2) := by
    have hrhs : (2 * T2) * (2 * T2) * (2 * T2) * (2 * T2) = (16 * T2 * T2 * T2) * T2 := by grind
    rw [hrhs]
    exact Int.le_trans h_gahs hcT2
  have h_lam_le : lam ≤ 2 * T2 := by
    rcases Int.le_total lam (2 * T2) with h | hgt
    · exact h
    · by_cases heq : lam = 2 * T2
      · rw [heq]
        exact Int.le_refl _
      · exfalso
        have h_lt : 2 * T2 < lam := by omega
        have h2T_nn : 0 ≤ 2 * T2 := by omega
        have h_sq_lt : (2 * T2) * (2 * T2) < lam * lam := by
          have h1 : (2 * T2) * (2 * T2) ≤ (2 * T2) * lam :=
            Int.mul_le_mul_of_nonneg_left (by omega) h2T_nn
          have h2 : (2 * T2) * lam < lam * lam :=
            Int.mul_lt_mul_of_pos_right h_lt (by omega)
          omega
        have h_4_lt : (2 * T2) * (2 * T2) * ((2 * T2) * (2 * T2)) < (lam * lam) * (lam * lam) := by
          have hpos_rhs : 0 < lam * lam := Int.mul_pos (by omega) (by omega)
          have h1 : (2 * T2) * (2 * T2) * ((2 * T2) * (2 * T2)) ≤ (2 * T2) * (2 * T2) * (lam * lam) :=
            Int.mul_le_mul_of_nonneg_left (by omega) (Int.mul_nonneg h2T_nn h2T_nn)
          have h2 : (2 * T2) * (2 * T2) * (lam * lam) < (lam * lam) * (lam * lam) :=
            Int.mul_lt_mul_of_pos_right h_sq_lt hpos_rhs
          omega
        have hl1 : (2 * T2) * (2 * T2) * ((2 * T2) * (2 * T2)) = (2 * T2) * (2 * T2) * (2 * T2) * (2 * T2) := by grind
        have hl2 : (lam * lam) * (lam * lam) = lam * lam * lam * lam := by grind
        rw [hl1, hl2] at h_4_lt
        omega
  have h_mul_den : pi_den * lam ≤ pi_den * (2 * T2) :=
    Int.mul_le_mul_of_nonneg_left h_lam_le (by omega)
  have h_pi_T : (3 * pi_den) * (2 * T2) < pi_num * (2 * T2) :=
    Int.mul_lt_mul_of_pos_right h_pi_lb (by omega)
  have h_bridge : pi_den * (2 * T2) < 2 * pi_num * T2 := by
    have h_eq1 : 2 * pi_num * T2 = pi_num * (2 * T2) := by grind
    have h_eq2 : (3 * pi_den) * (2 * T2) = 3 * (pi_den * (2 * T2)) := by grind
    have h_pos_pt : 0 < pi_den * (2 * T2) := Int.mul_pos h_pi_den (by omega)
    omega
  exact ⟨h_mono, h_lam_le, Int.lt_of_le_of_lt h_mul_den h_bridge⟩

-- ============================================================================
-- Theorem 2: SFF Plateau Cauchy-Schwarz Lower Bound on Nondegenerate Spectrum
-- ============================================================================

def listSum : List Int → Int
  | [] => 0
  | x :: xs => x + listSum xs

def listSumSq : List Int → Int
  | [] => 0
  | x :: xs => x * x + listSumSq xs

/-- Exact Lagrange / Cauchy-Schwarz algebraic identity for lists:
    len(w) * sum(w_i^2) - (sum w_i)^2 >= 0, giving the exact SFF diagonal
    plateau lower bound g_plateau = sum(w_i^2) / (sum w_i)^2 >= 1 / N. -/
theorem sff_plateau_lower_bound_nondegenerate (ws : List Int) :
    (listSum ws) * (listSum ws) ≤ (ws.length : Int) * listSumSq ws := by
  induction ws with
  | nil => simp [listSum, listSumSq]
  | cons x xs ih =>
    have hlen : ((x :: xs).length : Int) = (xs.length : Int) + 1 := by simp
    simp only [listSum, listSumSq]
    rw [hlen]
    -- Need: (x + S)^2 <= (n + 1) * (x^2 + Q)
    -- Proof: (n+1)*(x^2 + Q) - (x + S)^2 = (n*Q - S^2) + (n*x^2 - 2*x*S + Q)
    --Wait: n*x^2 - 2*x*S + Q >= 0 because S^2 <= n*Q => sum_{y in xs} (x - y)^2 = n*x^2 - 2*x*S + Q!
    have hshift : ∀ (ys : List Int) (c : Int),
        0 ≤ (ys.length : Int) * (c * c) - 2 * c * listSum ys + listSumSq ys := by
      intro ys c
      induction ys with
      | nil => simp [listSum, listSumSq]
      | cons y yss ihy =>
        have hly : ((y :: yss).length : Int) = (yss.length : Int) + 1 := by simp
        simp only [listSum, listSumSq]
        rw [hly]
        have hsq : 0 ≤ (c - y) * (c - y) := int_sq_nonneg (c - y)
        have hexp : ((yss.length : Int) + 1) * (c * c) - 2 * c * (y + listSum yss) + (y * y + listSumSq yss) =
            ((yss.length : Int) * (c * c) - 2 * c * listSum yss + listSumSq yss) + (c - y) * (c - y) := by grind
        rw [hexp]
        omega
    have hrem := hshift xs x
    have hid : ((xs.length : Int) + 1) * (x * x + listSumSq xs) - (x + listSum xs) * (x + listSum xs) =
        ((xs.length : Int) * listSumSq xs - listSum xs * listSum xs) +
        ((xs.length : Int) * (x * x) - 2 * x * listSum xs + listSumSq xs) := by grind
    omega

-- ============================================================================
-- Theorem 3: Symplectic Drift + Kick Gauss-Law Commutator Conservation Step
-- ============================================================================

class MatrixRingAlg (R : Type u) where
  add : R → R → R
  sub : R → R → R
  mul : R → R → R
  neg : R → R
  smul : Int → R → R
  zero : R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  add_zero : ∀ a : R, add a zero = a
  sub_eq_add_neg : ∀ a b : R, sub a b = add a (neg b)
  add_neg : ∀ a : R, add a (neg a) = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : R, mul (add a b) c = add (mul a c) (mul b c)
  mul_neg_left : ∀ a b : R, mul (neg a) b = neg (mul a b)
  mul_neg_right : ∀ a b : R, mul a (neg b) = neg (mul a b)
  smul_mul_left : ∀ (k : Int) (a b : R), mul (smul k a) b = smul k (mul a b)
  smul_mul_right : ∀ (k : Int) (a b : R), mul a (smul k b) = smul k (mul a b)
  smul_add : ∀ (k : Int) (a b : R), smul k (add a b) = add (smul k a) (smul k b)
  neg_neg : ∀ a : R, neg (neg a) = a

section SymplecticGauss

variable {R : Type u} [M : MatrixRingAlg R]
open MatrixRingAlg

def rComm (A B : R) : R := sub (mul A B) (mul B A)

private theorem r_neg_add (u v : R) : neg (add u v) = add (neg u) (neg v) := by
  have hsum : add (add u v) (add (neg u) (neg v)) = zero := by
    calc add (add u v) (add (neg u) (neg v))
      _ = add u (add v (add (neg u) (neg v))) := add_assoc u v _
      _ = add u (add (add v (neg u)) (neg v)) := by rw [← add_assoc v (neg u) (neg v)]
      _ = add u (add (add (neg u) v) (neg v)) := by rw [add_comm v (neg u)]
      _ = add u (add (neg u) (add v (neg v))) := by rw [add_assoc (neg u) v (neg v)]
      _ = add u (add (neg u) zero) := by rw [add_neg v]
      _ = add u (neg u) := by rw [add_zero]
      _ = zero := add_neg u
  calc neg (add u v)
    _ = add (neg (add u v)) zero := (add_zero _).symm
    _ = add (neg (add u v)) (add (add u v) (add (neg u) (neg v))) := by rw [hsum]
    _ = add (add (neg (add u v)) (add u v)) (add (neg u) (neg v)) := by rw [← add_assoc]
    _ = add (add (add u v) (neg (add u v))) (add (neg u) (neg v)) := by rw [add_comm (neg (add u v)) (add u v)]
    _ = add zero (add (neg u) (neg v)) := by rw [add_neg]
    _ = add (add (neg u) (neg v)) zero := add_comm _ _
    _ = add (neg u) (neg v) := add_zero _

private theorem r_smul_zero (k : Int) : smul k (zero : R) = zero := by
  have ha : smul k (add (zero : R) zero) = add (smul k zero) (smul k zero) := smul_add k zero zero
  rw [add_zero] at ha
  calc smul k (zero : R)
    _ = add (smul k zero) zero := (add_zero _).symm
    _ = add (smul k zero) (add (smul k zero) (neg (smul k zero))) := by rw [add_neg]
    _ = add (add (smul k zero) (smul k zero)) (neg (smul k zero)) := by rw [← add_assoc]
    _ = add (smul k zero) (neg (smul k zero)) := by rw [← ha]
    _ = zero := add_neg _

private theorem r_smul_neg (k : Int) (x : R) : smul k (neg x) = neg (smul k x) := by
  have hsum : add (smul k x) (smul k (neg x)) = zero := by
    rw [← smul_add, add_neg, r_smul_zero]
  calc smul k (neg x)
    _ = add (smul k (neg x)) zero := (add_zero _).symm
    _ = add (smul k (neg x)) (add (smul k x) (neg (smul k x))) := by rw [add_neg]
    _ = add (add (smul k (neg x)) (smul k x)) (neg (smul k x)) := by rw [← add_assoc]
    _ = add (add (smul k x) (smul k (neg x))) (neg (smul k x)) := by rw [add_comm (smul k (neg x))]
    _ = add zero (neg (smul k x)) := by rw [hsum]
    _ = add (neg (smul k x)) zero := add_comm _ _
    _ = neg (smul k x) := add_zero _

private theorem rComm_self (A : R) : rComm A A = zero := by
  unfold rComm
  rw [sub_eq_add_neg, add_neg]

private theorem rComm_add_left (A B C : R) :
    rComm (add A B) C = add (rComm A C) (rComm B C) := by
  unfold rComm
  rw [right_distrib, left_distrib]
  simp only [sub_eq_add_neg]
  rw [r_neg_add]
  calc add (add (mul A C) (mul B C)) (add (neg (mul C A)) (neg (mul C B)))
    _ = add (mul A C) (add (mul B C) (add (neg (mul C A)) (neg (mul C B)))) := add_assoc _ _ _
    _ = add (mul A C) (add (add (mul B C) (neg (mul C A))) (neg (mul C B))) := by rw [← add_assoc (mul B C)]
    _ = add (mul A C) (add (add (neg (mul C A)) (mul B C)) (neg (mul C B))) := by rw [add_comm (mul B C)]
    _ = add (mul A C) (add (neg (mul C A)) (add (mul B C) (neg (mul C B)))) := by rw [add_assoc (neg (mul C A))]
    _ = add (add (mul A C) (neg (mul C A))) (add (mul B C) (neg (mul C B))) := by rw [← add_assoc]

private theorem rComm_add_right (A B C : R) :
    rComm A (add B C) = add (rComm A B) (rComm A C) := by
  unfold rComm
  rw [left_distrib, right_distrib]
  simp only [sub_eq_add_neg]
  rw [r_neg_add]
  calc add (add (mul A B) (mul A C)) (add (neg (mul B A)) (neg (mul C A)))
    _ = add (mul A B) (add (mul A C) (add (neg (mul B A)) (neg (mul C A)))) := add_assoc _ _ _
    _ = add (mul A B) (add (add (mul A C) (neg (mul B A))) (neg (mul C A))) := by rw [← add_assoc (mul A C)]
    _ = add (mul A B) (add (add (neg (mul B A)) (mul A C)) (neg (mul C A))) := by rw [add_comm (mul A C)]
    _ = add (mul A B) (add (neg (mul B A)) (add (mul A C) (neg (mul C A)))) := by rw [add_assoc (neg (mul B A))]
    _ = add (add (mul A B) (neg (mul B A))) (add (mul A C) (neg (mul C A))) := by rw [← add_assoc]

private theorem rComm_smul_left (k : Int) (A B : R) :
    rComm (smul k A) B = smul k (rComm A B) := by
  unfold rComm
  rw [smul_mul_left, smul_mul_right, sub_eq_add_neg, sub_eq_add_neg, smul_add, r_smul_neg]

private theorem rComm_smul_right (k : Int) (A B : R) :
    rComm A (smul k B) = smul k (rComm A B) := by
  unfold rComm
  rw [smul_mul_right, smul_mul_left, sub_eq_add_neg, sub_eq_add_neg, smul_add, r_smul_neg]

/-- Exact symplectic Gauss-law conservation theorem for 3-matrix drift + kick steps:
    (1) Drift X_i -> X_i + h * P_i preserves every [X_i, P_i] identically.
    (2) Kick P_i -> P_i + h * F_i preserves G = sum_{i=1}^3 [X_i, P_i] identically
        whenever the force obeys gauge covariance sum_i [X_i, F_i] = 0. -/
theorem gauss_law_commutator_conservation_step
    (h : Int) (X1 X2 X3 P1 P2 P3 F1 F2 F3 : R)
    (h_cov : add (add (rComm X1 F1) (rComm X2 F2)) (rComm X3 F3) = zero) :
    (rComm (add X1 (smul h P1)) P1 = rComm X1 P1) ∧
    (add (add (rComm X1 (add P1 (smul h F1)))
              (rComm X2 (add P2 (smul h F2))))
         (rComm X3 (add P3 (smul h F3))) =
     add (add (rComm X1 P1) (rComm X2 P2)) (rComm X3 P3)) := by
  have h_drift : rComm (add X1 (smul h P1)) P1 = rComm X1 P1 := by
    rw [rComm_add_left, rComm_smul_left, rComm_self, r_smul_zero, add_zero]
  have h_kick :
      add (add (rComm X1 (add P1 (smul h F1)))
               (rComm X2 (add P2 (smul h F2))))
          (rComm X3 (add P3 (smul h F3))) =
      add (add (rComm X1 P1) (rComm X2 P2)) (rComm X3 P3) := by
    rw [rComm_add_right, rComm_add_right, rComm_add_right]
    rw [rComm_smul_right, rComm_smul_right, rComm_smul_right]
    have hgroup : ∀ a1 a2 a3 b1 b2 b3 : R,
        add (add (add a1 b1) (add a2 b2)) (add a3 b3) =
        add (add (add a1 a2) a3) (add (add b1 b2) b3) := by
      intro a1 a2 a3 b1 b2 b3
      have h1 : add (add a1 b1) (add a2 b2) = add (add a1 a2) (add b1 b2) := by
        calc add (add a1 b1) (add a2 b2)
          _ = add a1 (add b1 (add a2 b2)) := add_assoc _ _ _
          _ = add a1 (add (add b1 a2) b2) := by rw [← add_assoc b1 a2 b2]
          _ = add a1 (add (add a2 b1) b2) := by rw [add_comm b1 a2]
          _ = add a1 (add a2 (add b1 b2)) := by rw [add_assoc a2 b1 b2]
          _ = add (add a1 a2) (add b1 b2) := (add_assoc a1 a2 _).symm
      rw [h1]
      calc add (add (add a1 a2) (add b1 b2)) (add a3 b3)
        _ = add (add a1 a2) (add (add b1 b2) (add a3 b3)) := add_assoc _ _ _
        _ = add (add a1 a2) (add (add (add b1 b2) a3) b3) := by rw [← add_assoc (add b1 b2) a3 b3]
        _ = add (add a1 a2) (add (add a3 (add b1 b2)) b3) := by rw [add_comm (add b1 b2) a3]
        _ = add (add a1 a2) (add a3 (add (add b1 b2) b3)) := by rw [add_assoc a3 (add b1 b2) b3]
        _ = add (add (add a1 a2) a3) (add (add b1 b2) b3) := (add_assoc (add a1 a2) a3 _).symm
    rw [hgroup, ← smul_add, ← smul_add, h_cov, r_smul_zero, add_zero]
  exact ⟨h_drift, h_kick⟩

end SymplecticGauss

-- ============================================================================
-- Theorem 4: ETH Scar Outlier Variance Separation Theorem
-- ============================================================================

private theorem var_inflation_id (m S Q x_scar : Int) :
    m * ((m + 1) * (Q + x_scar * x_scar) - (S + x_scar) * (S + x_scar)) -
    (m + 1) * (m * Q - S * S) =
    (m * x_scar - S) * (m * x_scar - S) := by
  grind

/-- Exact finite-sample ETH variance and scar-outlier separation:
    Given m bulk thermal eigenstates with sum S and sum-of-squares Q (so m^2 * sigma_ETH^2 = m*Q - S^2),
    (1) variance numerator varNum_bulk = m*Q - S^2 >= 0;
    (2) adding a scar outlier x_scar satisfies exact algebraic identity
        m * varNum_plus - (m + 1) * varNum_bulk = (m * x_scar - S)^2 >= 0;
    (3) if |m * x_scar - S|^2 > k^2 * varNum_bulk, then m * varNum_plus > (m + 1 + k^2) * varNum_bulk. -/
theorem eth_outlier_variance_separation
    (bulk : List Int) (x_scar k : Int)
    (_hm : 0 < (bulk.length : Int))
    (_hk : 0 ≤ k) :
    let m : Int := bulk.length
    let S : Int := listSum bulk
    let Q : Int := listSumSq bulk
    let varNum_bulk : Int := m * Q - S * S
    let varNum_plus : Int := (m + 1) * (Q + x_scar * x_scar) - (S + x_scar) * (S + x_scar)
    (0 ≤ varNum_bulk) ∧
    (m * varNum_plus - (m + 1) * varNum_bulk = (m * x_scar - S) * (m * x_scar - S)) ∧
    (0 ≤ (m * x_scar - S) * (m * x_scar - S)) ∧
    ((m * x_scar - S) * (m * x_scar - S) > (k * k) * varNum_bulk →
      m * varNum_plus > (m + 1 + k * k) * varNum_bulk) := by
  intro m S Q varNum_bulk varNum_plus
  have hcs := sff_plateau_lower_bound_nondegenerate bulk
  have hvb : 0 ≤ varNum_bulk := by
    dsimp only [varNum_bulk, m, Q, S]
    omega
  have hid : m * varNum_plus - (m + 1) * varNum_bulk =
      (m * x_scar - S) * (m * x_scar - S) := by
    exact var_inflation_id m S Q x_scar
  have hsq : 0 ≤ (m * x_scar - S) * (m * x_scar - S) := int_sq_nonneg (m * x_scar - S)
  refine ⟨hvb, hid, hsq, ?_⟩
  intro h_out
  have h_mul : (m + 1 + k * k) * varNum_bulk = (m + 1) * varNum_bulk + (k * k) * varNum_bulk :=
    Int.add_mul (m + 1) (k * k) varNum_bulk
  omega

-- ============================================================================
-- Theorem 5: Universal SU(3) (sl_3) Cayley-Hamilton Trace & Matrix Identity
-- ============================================================================

structure Cpx where
  re : Int
  im : Int
  deriving DecidableEq

def cZero : Cpx := ⟨0, 0⟩
def cAdd (a b : Cpx) : Cpx := ⟨a.re + b.re, a.im + b.im⟩
def cSub (a b : Cpx) : Cpx := ⟨a.re - b.re, a.im - b.im⟩
def cMul (a b : Cpx) : Cpx := ⟨a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re⟩
def cScale (k : Int) (a : Cpx) : Cpx := ⟨k * a.re, k * a.im⟩

def Mat3C := Fin 3 → Fin 3 → Cpx

def mAdd (A B : Mat3C) : Mat3C := fun i j => cAdd (A i j) (B i j)
def mSub (A B : Mat3C) : Mat3C := fun i j => cSub (A i j) (B i j)
def mScaleC (z : Cpx) (A : Mat3C) : Mat3C := fun i j => cMul z (A i j)
def mMul (A B : Mat3C) : Mat3C :=
  fun i j => cAdd (cAdd (cMul (A i 0) (B 0 j)) (cMul (A i 1) (B 1 j))) (cMul (A i 2) (B 2 j))
def mTr (A : Mat3C) : Cpx := cAdd (cAdd (A 0 0) (A 1 1)) (A 2 2)
def mId : Mat3C
  | 0, 0 => ⟨1, 0⟩
  | 1, 1 => ⟨1, 0⟩
  | 2, 2 => ⟨1, 0⟩
  | _, _ => cZero

private theorem fin3_allC (P : Fin 3 → Fin 3 → Prop)
    (h00 : P 0 0) (h01 : P 0 1) (h02 : P 0 2)
    (h10 : P 1 0) (h11 : P 1 1) (h12 : P 1 2)
    (h20 : P 2 0) (h21 : P 2 1) (h22 : P 2 2) :
    ∀ i j : Fin 3, P i j := by
  intro i j
  rcases i with ⟨iv, hi⟩
  rcases j with ⟨jv, hj⟩
  match iv, jv with
  | 0, 0 => exact h00 | 0, 1 => exact h01 | 0, 2 => exact h02
  | 1, 0 => exact h10 | 1, 1 => exact h11 | 1, 2 => exact h12
  | 2, 0 => exact h20 | 2, 1 => exact h21 | 2, 2 => exact h22
  | _ + 3, _ => omega
  | _, _ + 3 => omega

/-- Universal Cayley-Hamilton identity for EVERY traceless 3x3 complex integer matrix A:
      Tr(A) = 0  ==>  6 * A^3 - 3 * Tr(A^2) * A - 2 * Tr(A^3) * I_3 = 0
    AND the exact quartic trace identity:
      Tr(A) = 0  ==>  2 * Tr(A^4) = (Tr(A^2))^2. -/
theorem su3_cayley_hamilton_trace_identity
    (a00r a00i a01r a01i a02r a02i
     a10r a10i a11r a11i a12r a12i
     a20r a20i a21r a21i a22r a22i : Int)
    (htr_r : a00r + a11r + a22r = 0)
    (htr_i : a00i + a11i + a22i = 0) :
    let A : Mat3C := fun i j => match i, j with
      | 0, 0 => ⟨a00r, a00i⟩ | 0, 1 => ⟨a01r, a01i⟩ | 0, 2 => ⟨a02r, a02i⟩
      | 1, 0 => ⟨a10r, a10i⟩ | 1, 1 => ⟨a11r, a11i⟩ | 1, 2 => ⟨a12r, a12i⟩
      | 2, 0 => ⟨a20r, a20i⟩ | 2, 1 => ⟨a21r, a21i⟩ | 2, 2 => ⟨a22r, a22i⟩
    let A2 := mMul A A
    let A3 := mMul A2 A
    let A4 := mMul A3 A
    let tr2 := mTr A2
    let tr3 := mTr A3
    (∀ i j : Fin 3,
      mSub (mSub (mScaleC ⟨6, 0⟩ A3) (mScaleC (cScale 3 tr2) A))
           (mScaleC (cScale 2 tr3) mId) i j = cZero) ∧
    (cScale 2 (mTr A4) = cMul tr2 tr2) := by
  intro A A2 A3 A4 tr2 tr3
  have h22r : a22r = -(a00r + a11r) := by omega
  have h22i : a22i = -(a00i + a11i) := by omega
  constructor
  · apply fin3_allC
    all_goals {
      dsimp only [mSub, mScaleC, mId, mMul, mTr, cSub, cAdd, cMul, cScale, cZero, A, A2, A3, tr2, tr3]
      simp only [h22r, h22i]
      grind
    }
  · dsimp only [mTr, mMul, cAdd, cMul, cScale, A, A2, A3, A4, tr2]
    simp only [h22r, h22i]
    grind

-- ============================================================================
-- Theorem 6 (Stage 2): Scar Cutoff Spacing Stability & Myers Barrier Threshold
-- ============================================================================

private theorem int_pow4_mono {a b : Int} (ha : 0 ≤ a) (hab : a ≤ b) :
    a * a * a * a ≤ b * b * b * b := by
  have hb : 0 ≤ b := Int.le_trans ha hab
  have ha2 : 0 ≤ a * a := Int.mul_nonneg ha ha
  have h2 : a * a ≤ b * b := by
    have h1 : a * a ≤ a * b := Int.mul_le_mul_of_nonneg_left hab ha
    have h2' : a * b ≤ b * b := Int.mul_le_mul_of_nonneg_right hab hb
    exact Int.le_trans h1 h2'
  have hb2 : 0 ≤ b * b := Int.mul_nonneg hb hb
  have h4 : (a * a) * (a * a) ≤ (b * b) * (b * b) := by
    have p1 : (a * a) * (a * a) ≤ (a * a) * (b * b) := Int.mul_le_mul_of_nonneg_left h2 ha2
    have p2 : (a * a) * (b * b) ≤ (b * b) * (b * b) := Int.mul_le_mul_of_nonneg_right h2 hb2
    exact Int.le_trans p1 p2
  have hl : (a * a) * (a * a) = a * a * a * a := by grind
  have hr : (b * b) * (b * b) = b * b * b * b := by grind
  rw [← hl, ← hr]
  exact h4

/-- Stage 2 theorem unifying:
    (1) Scar breather spacing stability under Fock cutoff refinement:
        if |E1_hi - E1_lo| <= d1 and |E0_hi - E0_lo| <= d0, then the breather spacing
        Delta = E1 - E0 satisfies -(d0 + d1) <= (E1_hi - E0_hi) - (E1_lo - E0_lo) <= d0 + d1;
    (2) BMN fuzzy-sphere saddle-barrier trapping monotonicity in mass mu and rank N >= 2:
        for 0 <= mu1 <= mu2 and 2 <= N1 <= N2,
        thresh <= mu1^4 * (N1^2 - 1)  ==>  thresh <= mu2^4 * (N1^2 - 1) <= mu2^4 * (N2^2 - 1). -/
theorem bmn_scar_cutoff_stability_and_myers_threshold
    (E0_lo E0_hi E1_lo E1_hi d0 d1 : Int)
    (mu1 mu2 N1 N2 thresh : Int)
    (hd0_lo : -d0 ≤ E0_hi - E0_lo)
    (hd0_hi : E0_hi - E0_lo ≤ d0)
    (hd1_lo : -d1 ≤ E1_hi - E1_lo)
    (hd1_hi : E1_hi - E1_lo ≤ d1)
    (hmu1 : 0 ≤ mu1)
    (hmu_le : mu1 ≤ mu2)
    (hN1 : 2 ≤ N1)
    (hN_le : N1 ≤ N2)
    (h_trap : thresh ≤ (mu1 * mu1 * mu1 * mu1) * (N1 * N1 - 1)) :
    (-(d0 + d1) ≤ (E1_hi - E0_hi) - (E1_lo - E0_lo) ∧
     (E1_hi - E0_hi) - (E1_lo - E0_lo) ≤ d0 + d1) ∧
    (thresh ≤ (mu2 * mu2 * mu2 * mu2) * (N1 * N1 - 1) ∧
     (mu2 * mu2 * mu2 * mu2) * (N1 * N1 - 1) ≤ (mu2 * mu2 * mu2 * mu2) * (N2 * N2 - 1)) := by
  have h_sp_lo : -(d0 + d1) ≤ (E1_hi - E0_hi) - (E1_lo - E0_lo) := by omega
  have h_sp_hi : (E1_hi - E0_hi) - (E1_lo - E0_lo) ≤ d0 + d1 := by omega
  have hmu_pow : mu1 * mu1 * mu1 * mu1 ≤ mu2 * mu2 * mu2 * mu2 := int_pow4_mono hmu1 hmu_le
  have hN1_nn : 0 ≤ N1 := by omega
  have hN2_nn : 0 ≤ N2 := by omega
  have hN1_sq_pos : 0 ≤ N1 * N1 - 1 := by
    have hs : 2 * 2 ≤ N1 * N1 := by
      have s1 : 2 * 2 ≤ 2 * N1 := Int.mul_le_mul_of_nonneg_left hN1 (by omega)
      have s2 : 2 * N1 ≤ N1 * N1 := Int.mul_le_mul_of_nonneg_right hN1 hN1_nn
      exact Int.le_trans s1 s2
    omega
  have hN_sq_le : N1 * N1 - 1 ≤ N2 * N2 - 1 := by
    have s1 : N1 * N1 ≤ N1 * N2 := Int.mul_le_mul_of_nonneg_left hN_le hN1_nn
    have s2 : N1 * N2 ≤ N2 * N2 := Int.mul_le_mul_of_nonneg_right hN_le hN2_nn
    omega
  have hmu2_pow_nn : 0 ≤ mu2 * mu2 * mu2 * mu2 := int_nonneg_pow4 mu2
  have h_mon_mu : (mu1 * mu1 * mu1 * mu1) * (N1 * N1 - 1) ≤ (mu2 * mu2 * mu2 * mu2) * (N1 * N1 - 1) :=
    Int.mul_le_mul_of_nonneg_right hmu_pow hN1_sq_pos
  have h_mon_N : (mu2 * mu2 * mu2 * mu2) * (N1 * N1 - 1) ≤ (mu2 * mu2 * mu2 * mu2) * (N2 * N2 - 1) :=
    Int.mul_le_mul_of_nonneg_left hN_sq_le hmu2_pow_nn
  exact ⟨⟨h_sp_lo, h_sp_hi⟩, ⟨Int.le_trans h_trap h_mon_mu, h_mon_N⟩⟩

end Wave12Pillar3

#print axioms Wave12Pillar3.mss_chaos_bound_scaling_monotone
#print axioms Wave12Pillar3.sff_plateau_lower_bound_nondegenerate
#print axioms Wave12Pillar3.gauss_law_commutator_conservation_step
#print axioms Wave12Pillar3.eth_outlier_variance_separation
#print axioms Wave12Pillar3.su3_cayley_hamilton_trace_identity
#print axioms Wave12Pillar3.bmn_scar_cutoff_stability_and_myers_threshold
