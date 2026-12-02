/-!
Wave 11 Pillar 2: Formal algebraic and analytic invariants in pure Init Lean 4.36.0
for S^4_N Hilbert dimension & SO(5) Casimir spin-2 gap scaling, unique D=10 one-loop
supertrace protection, finite-dimensional Lorentzian BRST no-ghost positivity,
10D Majorana-Weyl Pfaffian parity symmetry, 4D Seeley-DeWitt induced G_N cancellation,
and bulk S^4_n (O(n^3), O(n^6)) vs 2D horizon (O(n^2)) DOF scaling inequalities.
-/

namespace Wave11Pillar2

section IntHelpers

def sumFin : (m : Nat) → (Fin m → Int) → Int
  | 0, _ => 0
  | k + 1, f => sumFin k (fun i => f i.castSucc) + f (Fin.last k)

def sumFinNat : (m : Nat) → (Fin m → Nat) → Nat
  | 0, _ => 0
  | k + 1, f => sumFinNat k (fun i => f i.castSucc) + f (Fin.last k)

theorem sumFin_zero {m : Nat} : sumFin m (fun _ => 0) = 0 := by
  induction m with
  | zero => rfl
  | succ k ih => simp [sumFin, ih]

theorem sumFin_nonneg {m : Nat} (f : Fin m → Int) (hf : ∀ i, 0 ≤ f i) :
    0 ≤ sumFin m f := by
  induction m with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin]
    have h1 := ih (fun i => f i.castSucc) (fun i => hf i.castSucc)
    have h2 := hf (Fin.last k)
    omega

theorem sumFin_add {m : Nat} (f g : Fin m → Int) :
    sumFin m (fun i => f i + g i) = sumFin m f + sumFin m g := by
  induction m with
  | zero => simp [sumFin]
  | succ k ih =>
    simp [sumFin, ih]
    omega

theorem sumFin_neg {m : Nat} (f : Fin m → Int) :
    sumFin m (fun i => -f i) = -sumFin m f := by
  induction m with
  | zero => simp [sumFin]
  | succ k ih =>
    simp [sumFin, ih]
    omega

theorem sumFin_scale {m : Nat} (c : Int) (f : Fin m → Int) :
    sumFin m (fun i => c * f i) = c * sumFin m f := by
  induction m with
  | zero => simp [sumFin]
  | succ k ih => simp [sumFin, ih, Int.mul_add]

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  rcases Int.le_total 0 x with hx | hx
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hnx hnx
    have heq : (-x) * (-x) = x * x := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    omega

theorem int_sq_pos_of_ne_zero {x : Int} (hx : x ≠ 0) : 0 < x * x := by
  rcases Int.lt_trichotomy x 0 with hlt | heq | hgt
  · have hnx : 0 < -x := by omega
    have hmul : 0 < (-x) * (-x) := Int.mul_pos hnx hnx
    have heq2 : (-x) * (-x) = x * x := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    omega
  · exact absurd heq hx
  · exact Int.mul_pos hgt hgt

theorem int_mul_sq (a b : Int) : (a * b) * (a * b) = (a * a) * (b * b) := by
  rw [Int.mul_assoc a b (a * b), Int.mul_comm b (a * b), Int.mul_assoc a b b,
      ← Int.mul_assoc a a (b * b)]

theorem int_two_mul_le_add_of_sq_le (u v w : Int) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hsq : w * w ≤ u * v) : 2 * w ≤ u + v := by
  rcases Int.le_total w 0 with hw | hw
  · omega
  · rcases Int.lt_trichotomy (u + v) (2 * w) with hlt | heq | hgt
    · have hpos1 : 0 < 2 * w - (u + v) := by omega
      have hpos2 : 0 < 2 * w + (u + v) := by omega
      have hdiff_pos : 0 < (2 * w - (u + v)) * (2 * w + (u + v)) := Int.mul_pos hpos1 hpos2
      have h1 : (2 * w - (u + v)) * (2 * w + (u + v)) = 4 * (w * w) - (u + v) * (u + v) := by
        have ha : (2 * w) * (2 * w) = 4 * (w * w) := by
          rw [int_mul_sq 2 w]
          omega
        have hu2w : (2 * w) * u = u * (2 * w) := Int.mul_comm _ _
        have hv2w : (2 * w) * v = v * (2 * w) := Int.mul_comm _ _
        simp only [Int.sub_mul, Int.mul_add, Int.add_mul, hu2w, hv2w, ha]
        omega
      have huv_sq : (u - v) * (u - v) + 4 * (u * v) = (u + v) * (u + v) := by
        rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_add]
        have hcm : v * u = u * v := Int.mul_comm v u
        omega
      have hnonneg_uv : 0 ≤ (u - v) * (u - v) := int_sq_nonneg (u - v)
      have h4 : 4 * (w * w) ≤ 4 * (u * v) := by omega
      omega
    · omega
    · omega

theorem sumFin_cauchy_schwarz {m : Nat} (a b : Fin m → Int) :
    sumFin m (fun i => a i * b i) * sumFin m (fun i => a i * b i) ≤
      sumFin m (fun i => a i * a i) * sumFin m (fun i => b i * b i) := by
  induction m with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin]
    let sab := sumFin k (fun i => a i.castSucc * b i.castSucc)
    let saa := sumFin k (fun i => a i.castSucc * a i.castSucc)
    let sbb := sumFin k (fun i => b i.castSucc * b i.castSucc)
    let x := a (Fin.last k)
    let y := b (Fin.last k)
    have hih : sab * sab ≤ saa * sbb := ih (fun i => a i.castSucc) (fun i => b i.castSucc)
    have hsaa : 0 ≤ saa := sumFin_nonneg _ (fun i => int_sq_nonneg _)
    have hsbb : 0 ≤ sbb := sumFin_nonneg _ (fun i => int_sq_nonneg _)
    have hxx : 0 ≤ x * x := int_sq_nonneg x
    have hyy : 0 ≤ y * y := int_sq_nonneg y
    have h1 : 0 ≤ saa * (y * y) := Int.mul_nonneg hsaa hyy
    have h2 : 0 ≤ sbb * (x * x) := Int.mul_nonneg hsbb hxx
    have hxxyy : (x * y) * (x * y) = (x * x) * (y * y) := int_mul_sq x y
    have hprod_sq : (sab * (x * y)) * (sab * (x * y)) ≤ (saa * (y * y)) * (sbb * (x * x)) := by
      have hL : (sab * (x * y)) * (sab * (x * y)) = (sab * sab) * ((x * x) * (y * y)) := by
        rw [int_mul_sq sab (x * y), hxxyy]
      have hR : (saa * (y * y)) * (sbb * (x * x)) = (saa * sbb) * ((x * x) * (y * y)) := by
        rw [Int.mul_assoc saa (y * y) (sbb * (x * x)), Int.mul_comm (y * y) (sbb * (x * x)),
            Int.mul_assoc sbb (x * x) (y * y), ← Int.mul_assoc saa sbb ((x * x) * (y * y))]
      rw [hL, hR]
      exact Int.mul_le_mul_of_nonneg_right hih (Int.mul_nonneg hxx hyy)
    have hcross := int_two_mul_le_add_of_sq_le (saa * (y * y)) (sbb * (x * x)) (sab * (x * y)) h1 h2 hprod_sq
    have hLHS : (sab + x * y) * (sab + x * y) = sab * sab + 2 * (sab * (x * y)) + (x * x) * (y * y) := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, hxxyy]
      have hxy : (x * y) * sab = sab * (x * y) := Int.mul_comm _ _
      omega
    have hRHS : (saa + x * x) * (sbb + y * y) = saa * sbb + saa * (y * y) + sbb * (x * x) + (x * x) * (y * y) := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have hc : (x * x) * sbb = sbb * (x * x) := Int.mul_comm _ _
      omega
    change (sab + x * y) * (sab + x * y) ≤ (saa + x * x) * (sbb + y * y)
    omega

end IntHelpers

section S4HilbertAndSpin2

theorem sumFinNat_succ (m : Nat) (f : Fin (m + 1) → Nat) :
    sumFinNat (m + 1) f = sumFinNat m (fun i => f i.castSucc) + f (Fin.last m) :=
  rfl

/-- Sum of SO(5) -> SU(2)_L x SU(2)_R slice dimensions over k = 0..n:
sum_{k=0}^n (k + 1) * (n - k + 1). -/
def sliceSum (n : Nat) : Nat :=
  sumFinNat (n + 1) (fun k => (k.val + 1) * (n - k.val + 1))

def sumLinear (n : Nat) : Nat :=
  sumFinNat (n + 1) (fun k => k.val + 1)

theorem sumLinear_formula (n : Nat) : 2 * sumLinear n = (n + 1) * (n + 2) := by
  induction n with
  | zero => rfl
  | succ m ih =>
    unfold sumLinear at ih ⊢
    rw [sumFinNat_succ (m + 1) (fun k => k.val + 1)]
    simp only [Fin.val_castSucc, Fin.val_last]
    have hstep : 2 * (sumFinNat (m + 1) (fun k => k.val + 1) + (m + 1 + 1)) =
        2 * sumFinNat (m + 1) (fun k => k.val + 1) + 2 * (m + 2) := by omega
    rw [hstep, ih]
    have hmul : (m + 1 + 1) * (m + 1 + 2) = (m + 1) * (m + 2) + 2 * (m + 2) := by
      change (m + 2) * ((m + 1) + 2) = (m + 1) * (m + 2) + 2 * (m + 2)
      rw [Nat.mul_comm (m + 2) ((m + 1) + 2), Nat.add_mul]
    omega

theorem sumFinNat_add {m : Nat} (f g : Fin m → Nat) :
    sumFinNat m (fun i => f i + g i) = sumFinNat m f + sumFinNat m g := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [sumFinNat, ih]
    omega

/-- Exact S^4_N Hilbert-space dimension theorem via SO(5) -> SU(2)_L x SU(2)_R slice sum:
6 * sum_{k=0}^n (k+1)*(n-k+1) = (n+1)*(n+2)*(n+3). -/
theorem s4_hilbert_dim_slice_sum (n : Nat) :
    6 * sliceSum n = (n + 1) * (n + 2) * (n + 3) := by
  induction n with
  | zero => rfl
  | succ m ih =>
    unfold sliceSum at ih ⊢
    rw [sumFinNat_succ (m + 1) (fun k => (k.val + 1) * (m + 1 - k.val + 1))]
    simp only [Fin.val_castSucc, Fin.val_last]
    have hdecomp : (fun k : Fin (m + 1) => (k.val + 1) * (m + 1 - k.val + 1)) =
        (fun k : Fin (m + 1) => (k.val + 1) * (m - k.val + 1) + (k.val + 1)) := by
      funext k
      have hk : k.val ≤ m := Nat.le_of_lt_succ k.isLt
      have hsub : m + 1 - k.val + 1 = (m - k.val + 1) + 1 := by omega
      rw [hsub, Nat.mul_add, Nat.mul_one]
    rw [hdecomp, sumFinNat_add]
    have hlin := sumLinear_formula m
    unfold sumLinear at hlin
    have hlast : (m + 1 + 1) * (m + 1 - (m + 1) + 1) = m + 2 := by
      have : m + 1 - (m + 1) = 0 := Nat.sub_self (m + 1)
      rw [this]
      omega
    rw [hlast]
    have h6 : 6 * (sumFinNat (m + 1) (fun k => (k.val + 1) * (m - k.val + 1)) +
        sumFinNat (m + 1) (fun k => k.val + 1) + (m + 2)) =
        6 * sumFinNat (m + 1) (fun k => (k.val + 1) * (m - k.val + 1)) +
        3 * (2 * sumFinNat (m + 1) (fun k => k.val + 1)) + 6 * (m + 2) := by omega
    rw [h6, ih, hlin]
    have h1 : (m + 1) * (m + 2) * (m + 3) = (m + 2) * ((m + 1) * (m + 3)) := by
      rw [Nat.mul_comm (m + 1) (m + 2), Nat.mul_assoc]
    have h2 : 3 * ((m + 1) * (m + 2)) = (m + 2) * (3 * (m + 1)) := by
      rw [Nat.mul_comm (m + 1) (m + 2), ← Nat.mul_assoc, Nat.mul_comm 3 (m + 2), Nat.mul_assoc]
    have h3 : 6 * (m + 2) = (m + 2) * 6 := Nat.mul_comm 6 (m + 2)
    have h4 : (m + 1 + 1) * (m + 1 + 2) * (m + 1 + 3) = (m + 2) * ((m + 3) * (m + 4)) := by
      rw [Nat.mul_assoc (m + 2) (m + 3) (m + 4)]
    have h5 : (m + 1) * (m + 3) + 3 * (m + 1) + 6 = (m + 3) * (m + 4) := by
      have hm3 : m * 3 = 3 * m := Nat.mul_comm m 3
      have hm4 : m * 4 = 4 * m := Nat.mul_comm m 4
      simp only [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul, hm3, hm4]
      omega
    have h6_eq : (m + 2) * ((m + 1) * (m + 3)) + (m + 2) * (3 * (m + 1)) + (m + 2) * 6 =
        (m + 2) * ((m + 1) * (m + 3) + 3 * (m + 1) + 6) := by
      rw [Nat.mul_add (m + 2), Nat.mul_add (m + 2)]
    rw [h1, h2, h3, h6_eq, h5, ← h4]

def s4CasimirFactor (n : Nat) : Nat := n * (n + 4)

def s4Spin2GapNum (R_sq_num : Nat) : Nat := 8 * R_sq_num

def s4Spin2GapDen (R_sq_den n : Nat) : Nat := R_sq_den * s4CasimirFactor n

/-- Algebraic monotonicity and asymptotic vanishing of the rational gap function 8 * R^2 / (n * (n + 4)):
strictly decreasing in n >= 1, below arbitrary eps > 0 and below any positive gap m^2 for large n.
(Matching the live S^4_N Hessian eigenvalues against 8/(n(n+4)) is verified numerically in module2a.) -/
theorem s4_spin2_casimir_gap_scaling
    (R_sq_num R_sq_den eps_num eps_den m_sq_num m_sq_den : Nat)
    (hR_num : 0 < R_sq_num) (hR_den : 0 < R_sq_den)
    (heps_num : 0 < eps_num) (_heps_den : 0 < eps_den)
    (hm_num : 0 < m_sq_num) (_hm_den : 0 < m_sq_den) :
    (∀ n : Nat, 1 ≤ n →
      s4Spin2GapNum R_sq_num * (R_sq_den * (n * (n + 4))) =
        8 * R_sq_num * s4Spin2GapDen R_sq_den n) ∧
    (∀ n m : Nat, 1 ≤ n → n < m →
      s4Spin2GapNum R_sq_num * s4Spin2GapDen R_sq_den n <
        s4Spin2GapNum R_sq_num * s4Spin2GapDen R_sq_den m) ∧
    (∃ n0 : Nat, 1 ≤ n0 ∧ ∀ n : Nat, n0 ≤ n →
      s4Spin2GapNum R_sq_num * eps_den < eps_num * s4Spin2GapDen R_sq_den n) ∧
    (∃ n1 : Nat, 1 ≤ n1 ∧ ∀ n : Nat, n1 ≤ n →
      s4Spin2GapNum R_sq_num * m_sq_den < m_sq_num * s4Spin2GapDen R_sq_den n) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro n _
    rfl
  · intro n m hn hnm
    have hcas : n * (n + 4) < m * (m + 4) := by
      have h1 : n * (n + 4) < m * (n + 4) := Nat.mul_lt_mul_of_pos_right hnm (by omega)
      have h2 : m * (n + 4) < m * (m + 4) := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
      omega
    have hden : s4Spin2GapDen R_sq_den n < s4Spin2GapDen R_sq_den m := by
      unfold s4Spin2GapDen s4CasimirFactor
      exact Nat.mul_lt_mul_of_pos_left hcas hR_den
    unfold s4Spin2GapNum
    exact Nat.mul_lt_mul_of_pos_left hden (by omega)
  · refine ⟨8 * R_sq_num * eps_den + 1, by omega, ?_⟩
    intro n hn
    have hmul : (8 * R_sq_num * eps_den + 1) * (8 * R_sq_num * eps_den + 1) ≤ n * n :=
      Nat.mul_le_mul hn hn
    have hsq_ge : 8 * R_sq_num * eps_den < n * (n + 4) := by
      have h1 : 8 * R_sq_num * eps_den + 1 ≤ (8 * R_sq_num * eps_den + 1) * 1 := by omega
      have h2 : (8 * R_sq_num * eps_den + 1) * 1 ≤ (8 * R_sq_num * eps_den + 1) * (8 * R_sq_num * eps_den + 1) :=
        Nat.mul_le_mul_left _ (by omega)
      have h3 : n * n ≤ n * (n + 4) := Nat.mul_le_mul_left n (by omega)
      omega
    have h_scale : 8 * R_sq_num * eps_den < (eps_num * R_sq_den) * (n * (n + 4)) :=
      Nat.lt_of_lt_of_le hsq_ge (Nat.le_mul_of_pos_left _ (Nat.mul_pos heps_num hR_den))
    unfold s4Spin2GapNum s4Spin2GapDen s4CasimirFactor
    rw [Nat.mul_assoc eps_num R_sq_den (n * (n + 4))] at h_scale
    exact h_scale
  · refine ⟨8 * R_sq_num * m_sq_den + 1, by omega, ?_⟩
    intro n hn
    have hmul : (8 * R_sq_num * m_sq_den + 1) * (8 * R_sq_num * m_sq_den + 1) ≤ n * n :=
      Nat.mul_le_mul hn hn
    have hsq_ge : 8 * R_sq_num * m_sq_den < n * (n + 4) := by
      have h1 : 8 * R_sq_num * m_sq_den + 1 ≤ (8 * R_sq_num * m_sq_den + 1) * 1 := by omega
      have h2 : (8 * R_sq_num * m_sq_den + 1) * 1 ≤ (8 * R_sq_num * m_sq_den + 1) * (8 * R_sq_num * m_sq_den + 1) :=
        Nat.mul_le_mul_left _ (by omega)
      have h3 : n * n ≤ n * (n + 4) := Nat.mul_le_mul_left n (by omega)
      omega
    have h_scale : 8 * R_sq_num * m_sq_den < (m_sq_num * R_sq_den) * (n * (n + 4)) :=
      Nat.lt_of_lt_of_le hsq_ge (Nat.le_mul_of_pos_left _ (Nat.mul_pos hm_num hR_den))
    unfold s4Spin2GapNum s4Spin2GapDen s4CasimirFactor
    rw [Nat.mul_assoc m_sq_num R_sq_den (n * (n + 4))] at h_scale
    exact h_scale

end S4HilbertAndSpin2

section S4OneLoopSupertrace

def s4StrM0 (D nSu : Int) : Int :=
  (D - 2 - (D - 2)) * nSu

def s4StrM2 (D trK1 : Int) : Int :=
  (D - 2 - (D - 2)) * trK1

/-- Twice the 4th-moment 1-loop supertrace 2*STr(M^4) on S^4_N embedded in D dimensions
with ghost trace trK2 = Tr(K_gh^2) and squared field strength F2 = ||F||_F^2 >= 0. -/
def s4TwoStrM4 (D trK2 F2 : Int) : Int :=
  (2 * (D * trK2 + 4 * F2)) - (2 * (2 * trK2)) - (2 * ((D - 2) * trK2) + (D - 2) * F2)

/-- Algebraic D=10 supertrace polynomial identity for the parametrized 1-loop multiplet trace sums:
for s4StrM0 = ((D-2)-(D-2))*nSu, s4StrM2 = ((D-2)-(D-2))*trK1, and
2*STr(M^4) = 2*(D*trK2 + 4*F2) - 4*trK2 - 2*(D-2)*trK2 - (D-2)*F2,
the quartic moment collapses to (10 - D)*F2 and vanishes iff D = 10 for F2 > 0.
(That S^4_N satisfies these trace identities is verified via explicit matrix traces in module2a.) -/
theorem s4_d10_one_loop_supertrace_protection (D trK1 trK2 F2 nSu : Int) (hF2 : 0 < F2) :
    s4StrM0 D nSu = 0 ∧
    s4StrM2 D trK1 = 0 ∧
    s4TwoStrM4 D trK2 F2 = (10 - D) * F2 ∧
    (s4TwoStrM4 D trK2 F2 = 0 ↔ D = 10) := by
  have h0 : s4StrM0 D nSu = 0 := by
    unfold s4StrM0
    have hzero : D - 2 - (D - 2) = 0 := by omega
    rw [hzero, Int.zero_mul]
  have h2 : s4StrM2 D trK1 = 0 := by
    unfold s4StrM2
    have hzero : D - 2 - (D - 2) = 0 := by omega
    rw [hzero, Int.zero_mul]
  have h4 : s4TwoStrM4 D trK2 F2 = (10 - D) * F2 := by
    unfold s4TwoStrM4
    have ha : (D - 2) * trK2 = D * trK2 - 2 * trK2 := Int.sub_mul D 2 trK2
    have hb : (D - 2) * F2 = D * F2 - 2 * F2 := Int.sub_mul D 2 F2
    have hc : (10 - D) * F2 = 10 * F2 - D * F2 := Int.sub_mul 10 D F2
    rw [ha, hb, hc]
    omega
  refine ⟨h0, h2, h4, ?_⟩
  rw [h4]
  constructor
  · intro hzero
    rcases Int.lt_trichotomy D 10 with hlt | heq | hgt
    · have hpos : 0 < (10 - D) * F2 := Int.mul_pos (by omega) hF2
      omega
    · exact heq
    · have hneg : (10 - D) * F2 < 0 := by
        have : 0 < (D - 10) * F2 := Int.mul_pos (by omega) hF2
        have hrel : (10 - D) * F2 = -((D - 10) * F2) := by
          have : 10 - D = -(D - 10) := by omega
          rw [this, Int.neg_mul]
        omega
      omega
  · intro hD
    rw [hD]
    simp

end S4OneLoopSupertrace

section LorentzianBRSTNoGhost

/-- Lorentzian Krein kinetic norm -(v0^2) + sum_{i=1}^m v_sp[i]^2 for signature (-, +, ..., +). -/
def kreinNorm {m : Nat} (v0 : Int) (vsp : Fin m → Int) : Int :=
  -(v0 * v0) + sumFin m (fun i => vsp i * vsp i)

/-- Arbitrary-dimension Lorentzian Krein / Cauchy-Schwarz positivity under Lorenz constraint:
(1) Unconstrained timelike fluctuations v0 != 0 (vsp = 0) carry negative Krein norm (ghosts).
(2) Under Lorenz constraint k0 * v0 = sum ksp[i] * vsp[i] for any non-spacelike momentum
    |ksp|^2 <= k0^2 (k0 > 0), Krein norm is strictly non-negative (>= 0).
(3) Purely spatial fluctuations (v0 = 0, nonzero vsp) are strictly positive (> 0).
(Spin-2 tensor BRST quotient and finite-N Sylvester inertia are verified numerically in module2a.) -/
theorem lorentzian_brst_no_ghost_positivity {m : Nat} :
    (∀ v0 : Int, v0 ≠ 0 → kreinNorm (m := m) v0 (fun _ => 0) < 0) ∧
    (∀ (k0 : Int) (ksp : Fin m → Int) (v0 : Int) (vsp : Fin m → Int),
      0 < k0 →
      sumFin m (fun i => ksp i * ksp i) ≤ k0 * k0 →
      k0 * v0 = sumFin m (fun i => ksp i * vsp i) →
      0 ≤ kreinNorm v0 vsp) ∧
    (∀ (vsp : Fin m → Int) (i0 : Fin m), vsp i0 ≠ 0 →
      0 < kreinNorm 0 vsp) := by
  refine ⟨?_, ?_, ?_⟩
  · intro v0 hv0
    unfold kreinNorm
    have hzero : sumFin m (fun _ => (0 : Int) * 0) = 0 := by
      have : (fun _ : Fin m => (0 : Int) * 0) = (fun _ => 0) := by funext _; rfl
      rw [this, sumFin_zero]
    have hpos := int_sq_pos_of_ne_zero hv0
    rw [hzero]
    omega
  · intro k0 ksp v0 vsp hk0 htimelike hlorenz
    have hk0sq : 0 < k0 * k0 := Int.mul_pos hk0 hk0
    have hcs := sumFin_cauchy_schwarz ksp vsp
    have hk0v0 : (k0 * v0) * (k0 * v0) = (k0 * k0) * (v0 * v0) := int_mul_sq k0 v0
    have hvsp_nn : 0 ≤ sumFin m (fun i => vsp i * vsp i) := sumFin_nonneg _ (fun i => int_sq_nonneg _)
    have hbound1 : (k0 * k0) * (v0 * v0) ≤
        sumFin m (fun i => ksp i * ksp i) * sumFin m (fun i => vsp i * vsp i) := by
      rw [← hk0v0, hlorenz]
      exact hcs
    have hbound2 : sumFin m (fun i => ksp i * ksp i) * sumFin m (fun i => vsp i * vsp i) ≤
        (k0 * k0) * sumFin m (fun i => vsp i * vsp i) :=
      Int.mul_le_mul_of_nonneg_right htimelike hvsp_nn
    have hscaled : 0 ≤ (k0 * k0) * kreinNorm v0 vsp := by
      unfold kreinNorm
      rw [Int.mul_add, Int.mul_neg]
      omega
    rcases Int.lt_trichotomy (kreinNorm v0 vsp) 0 with hkn | heq | hgt
    · have hmul_neg : (k0 * k0) * kreinNorm v0 vsp < 0 := by
        have : 0 < (k0 * k0) * (-(kreinNorm v0 vsp)) := Int.mul_pos hk0sq (by omega)
        rw [Int.mul_neg] at this
        omega
      omega
    · omega
    · omega
  · intro vsp i0 hi0
    unfold kreinNorm
    have hsq_pos : 0 < vsp i0 * vsp i0 := int_sq_pos_of_ne_zero hi0
    have hsum_ge : ∀ (k : Nat) (f : Fin k → Int) (j : Fin k), (∀ i, 0 ≤ f i) → f j ≤ sumFin k f := by
      intro k f j hf
      induction k with
      | zero => exact Fin.elim0 j
      | succ p ih =>
        simp only [sumFin]
        have hj_le : j.val ≤ p := Nat.le_of_lt_succ j.isLt
        rcases Nat.eq_or_lt_of_le hj_le with hj_eq | hj_lt
        · have hlast : j = Fin.last p := Fin.ext (by simp [hj_eq])
          rw [hlast]
          have h1 := sumFin_nonneg (fun i => f i.castSucc) (fun i => hf i.castSucc)
          omega
        · let j0 : Fin p := ⟨j.val, hj_lt⟩
          have hj_cast : j = j0.castSucc := Fin.ext rfl
          rw [hj_cast]
          have h1 := ih (fun i => f i.castSucc) j0 (fun i => hf i.castSucc)
          have h2 := hf (Fin.last p)
          omega
    have hge := hsum_ge m (fun i => vsp i * vsp i) i0 (fun i => int_sq_nonneg _)
    omega

end LorentzianBRSTNoGhost

section PfaffianParityAndBulkHorizonScaling

theorem minus_one_pow_even (k : Nat) : ((-1 : Int) ^ (2 * k)) = 1 := by
  induction k with
  | zero => rfl
  | succ m ih =>
    have hpow : 2 * (m + 1) = 2 * m + 2 := by omega
    rw [hpow, Int.pow_succ, Int.pow_succ, ih]
    rfl

abbrev Mat (n : Nat) := Fin n → Fin n → Int

def matMul {n : Nat} (A B : Mat n) : Mat n :=
  fun i j => sumFin n (fun k => A i k * B k j)

def matTranspose {n : Nat} (A : Mat n) : Mat n :=
  fun i j => A j i

def matNeg {n : Nat} (A : Mat n) : Mat n :=
  fun i j => -A i j

theorem matTranspose_neg {n : Nat} (A : Mat n) : matTranspose (matNeg A) = matNeg (matTranspose A) := by
  rfl

def matAdd {n : Nat} (A B : Mat n) : Mat n :=
  fun i j => A i j + B i j

theorem matNeg_neg {n : Nat} (A : Mat n) : matNeg (matNeg A) = A := by
  funext i j
  exact Int.neg_neg (A i j)

theorem matMul_neg_mid {n : Nat} (U X V : Mat n) :
    matMul U (matMul (matNeg X) V) = matNeg (matMul U (matMul X V)) := by
  funext r c
  simp only [matMul, matNeg]
  rw [← sumFin_neg]
  congr 1
  funext k
  have hinner : sumFin n (fun l => -X k l * V l c) = -sumFin n (fun l => X k l * V l c) := by
    rw [← sumFin_neg]
    congr 1
    funext l
    exact Int.neg_mul (X k l) (V l c)
  rw [hinner, Int.mul_neg]

theorem matMul_add_mid {n : Nat} (U X Y V : Mat n) :
    matMul U (matMul (matAdd X Y) V) = matAdd (matMul U (matMul X V)) (matMul U (matMul Y V)) := by
  funext r c
  simp only [matMul, matAdd]
  rw [← sumFin_add]
  congr 1
  funext k
  have hinner : sumFin n (fun l => (X k l + Y k l) * V l c) =
      sumFin n (fun l => X k l * V l c) + sumFin n (fun l => Y k l * V l c) := by
    rw [← sumFin_add]
    congr 1
    funext l
    exact Int.add_mul (X k l) (Y k l) (V l c)
  rw [hinner, Int.mul_add]

theorem matCongruence_skew {n : Nat} (R U : Mat n) (h_skew : matTranspose R = matNeg R) :
    matTranspose (matMul U (matMul R (matTranspose U))) =
      matNeg (matMul U (matMul R (matTranspose U))) := by
  funext r c
  simp only [matTranspose, matMul, matNeg]
  have h_inner : ∀ k l, -R k l = R l k := by
    intro k l
    have hrc := congrFun (congrFun h_skew l) k
    simp only [matTranspose, matNeg] at hrc
    omega
  have hterm1 : sumFin n (fun k => U c k * sumFin n (fun l => R k l * U r l)) =
      sumFin n (fun k => sumFin n (fun l => U c k * (R k l * U r l))) := by
    congr 1
    funext k
    rw [← sumFin_scale]
  have hterm2 : -sumFin n (fun k => U r k * sumFin n (fun l => R k l * U c l)) =
      sumFin n (fun k => sumFin n (fun l => U r k * (-R k l * U c l))) := by
    rw [← sumFin_neg]
    congr 1
    funext k
    have hneg_prod : -(U r k * sumFin n (fun l => R k l * U c l)) =
        U r k * (-sumFin n (fun l => R k l * U c l)) := (Int.mul_neg (U r k) _).symm
    rw [hneg_prod, ← sumFin_neg, ← sumFin_scale]
    congr 1
    funext l
    congr 1
    exact (Int.neg_mul (R k l) (U c l)).symm
  have hswap : (m k : Nat) → (f : Fin m → Fin k → Int) →
      sumFin m (fun i => sumFin k (fun j => f i j)) =
        sumFin k (fun j => sumFin m (fun i => f i j)) := by
    intro m
    induction m with
    | zero => intro k f; simp [sumFin, sumFin_zero]
    | succ p ih =>
      intro k f
      simp only [sumFin]
      rw [ih k (fun i j => f i.castSucc j), ← sumFin_add]
  rw [hterm1, hterm2, hswap n n (fun k l => U r k * (-R k l * U c l))]
  congr 1
  funext k
  congr 1
  funext l
  rw [h_inner l k]
  rw [Int.mul_comm (U c k) (R k l * U r l), Int.mul_comm (R k l) (U r l),
      Int.mul_assoc (U r l) (R k l) (U c k)]

/-- Complex matrix split into real and imaginary parts: M = re + i * im. -/
structure CMat (n : Nat) where
  re : Mat n
  im : Mat n

def cmatConj {n : Nat} (M : CMat n) : CMat n :=
  ⟨M.re, matNeg M.im⟩

def cmatNeg {n : Nat} (M : CMat n) : CMat n :=
  ⟨matNeg M.re, matNeg M.im⟩

def cmatCongruence {n : Nat} (U : Mat n) (M : CMat n) : CMat n :=
  ⟨matMul U (matMul M.re (matTranspose U)), matMul U (matMul M.im (matTranspose U))⟩

/-- Block decomposition of 10D Majorana-Weyl operator D_F(X0, Xa, XI) = R0(X0) + i*(A_ext(Xa) + A_int(XI)). -/
def dirac10 {n : Nat} (R0 Aext Aint : Mat n) : CMat n :=
  ⟨R0, matAdd Aext Aint⟩

def pfaffian2 (A : Mat 2) : Int := A 0 1
def det2 (U : Mat 2) : Int := U 0 0 * U 1 1 - U 0 1 * U 1 0
def pfaffian4 (A : Mat 4) : Int :=
  A 0 1 * A 2 3 - A 0 2 * A 1 3 + A 0 3 * A 1 2

theorem sumFin2 (f : Fin 2 → Int) : sumFin 2 f = f 0 + f 1 := by
  simp only [sumFin, Int.zero_add]
  rfl

/-- Concrete Pfaffian congruence and negation laws + 10D Majorana-Weyl Dirac conjugation/parity
identities + even-amplitude cubic vanishing theorem:
(1) Concrete alternating Pfaffian laws: pfaffian2(U A U^T) = det2(U) * pfaffian2(A) for any 2x2
    skew-symmetric A and arbitrary U; pfaffian4(-A) = pfaffian4(A).
(2) Sign & reality powers in dim 16*d_su: (-1)^(8*d_su) = 1 and i^(8*d_su) = (-1)^(4*d_su) = 1.
(3) On D_F = R0 + i*(A_ext + A_int), time-flip equals negative conjugation (-D_F(-X0) = D_F^*),
    and congruence by U satisfying U R0 U^T = R0, U A_ext U^T = A_ext, U A_int U^T = -A_int gives
    U (-D_F(-X0, Xa, XI)) U^T = D_F(X0, -Xa, XI) while preserving skew-symmetry.
(4) Any cubic polynomial amplitude a0 + a1*lam + a2*lam^2 + a3*lam^3 that is even at lam = 1, 2
    (as forced by |Pf(-lam)|^2 = |Pf(lam)|^2) has vanishing linear and cubic coefficients (a1 = 0, a3 = 0). -/
theorem pfaffian_parity_symmetry_no_go (d_su m : Nat)
    (A2 U2 : Mat 2) (hA2_00 : A2 0 0 = 0) (hA2_11 : A2 1 1 = 0) (hA2_skew : A2 1 0 = -A2 0 1)
    (A4 : Mat 4)
    (R0 Aext Aint U : Mat m)
    (h_skew_R0 : matTranspose R0 = matNeg R0)
    (h_U_R0 : matMul U (matMul R0 (matTranspose U)) = R0)
    (h_U_Aext : matMul U (matMul Aext (matTranspose U)) = Aext)
    (h_U_Aint : matMul U (matMul Aint (matTranspose U)) = matNeg Aint) :
    pfaffian2 (matMul U2 (matMul A2 (matTranspose U2))) = det2 U2 * pfaffian2 A2 ∧
    pfaffian4 (matNeg A4) = pfaffian4 A4 ∧
    (((-1 : Int) ^ (8 * d_su)) = 1 ∧ ((-1 : Int) ^ (4 * d_su)) = 1) ∧
    (cmatNeg (dirac10 (matNeg R0) Aext Aint) = cmatConj (dirac10 R0 Aext Aint) ∧
     cmatCongruence U (cmatNeg (dirac10 (matNeg R0) Aext Aint)) = dirac10 R0 (matNeg Aext) Aint ∧
     matTranspose (cmatCongruence U (dirac10 R0 Aext Aint)).re =
       matNeg (cmatCongruence U (dirac10 R0 Aext Aint)).re) ∧
    (∀ a0 a1 a2 a3 : Int,
      a0 + a1 * 1 + a2 * 1 + a3 * 1 = a0 + a1 * (-1) + a2 * 1 + a3 * (-1) →
      a0 + a1 * 2 + a2 * 4 + a3 * 8 = a0 + a1 * (-2) + a2 * 4 + a3 * (-8) →
      a1 = 0 ∧ a3 = 0) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · unfold pfaffian2 det2 matMul matTranspose
    rw [sumFin2, sumFin2, sumFin2]
    rw [hA2_00, hA2_11, hA2_skew]
    have hm00 : (0 : Int) * U2 1 0 = 0 := Int.zero_mul _
    have hm11 : (0 : Int) * U2 1 1 = 0 := Int.zero_mul _
    rw [hm00, hm11, Int.zero_add, Int.add_zero]
    have ht1 : U2 0 0 * (A2 0 1 * U2 1 1) = (U2 0 0 * U2 1 1) * A2 0 1 := by
      rw [Int.mul_comm (A2 0 1) (U2 1 1), ← Int.mul_assoc]
    have ht2 : U2 0 1 * (-A2 0 1 * U2 1 0) = -((U2 0 1 * U2 1 0) * A2 0 1) := by
      rw [Int.neg_mul, Int.mul_neg, Int.mul_comm (A2 0 1) (U2 1 0), ← Int.mul_assoc]
    rw [ht1, ht2, Int.sub_mul]
    omega
  · unfold pfaffian4 matNeg
    have p1 : (-A4 0 1) * (-A4 2 3) = A4 0 1 * A4 2 3 := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    have p2 : (-A4 0 2) * (-A4 1 3) = A4 0 2 * A4 1 3 := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    have p3 : (-A4 0 3) * (-A4 1 2) = A4 0 3 * A4 1 2 := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rw [p1, p2, p3]
  · constructor
    · have h8 : 8 * d_su = 2 * (4 * d_su) := by omega
      rw [h8]
      exact minus_one_pow_even (4 * d_su)
    · have h4 : 4 * d_su = 2 * (2 * d_su) := by omega
      rw [h4]
      exact minus_one_pow_even (2 * d_su)
  · refine ⟨?_, ?_, ?_⟩
    · unfold cmatNeg cmatConj dirac10
      rw [matNeg_neg]
    · unfold cmatCongruence cmatNeg dirac10
      rw [matNeg_neg, h_U_R0, matMul_neg_mid, matMul_add_mid, h_U_Aext, h_U_Aint]
      congr 1
      funext r c
      simp only [matNeg, matAdd]
      omega
    · exact matCongruence_skew R0 U h_skew_R0
  · intro a0 a1 a2 a3 h1 h2
    omega

/-- Cleared-denominator 4D Seeley-DeWitt a_1 induced 1/(16 pi G_N^ind) polynomial weights (times 6):
4D gauge vector + 2 ghosts = -4, 10D MW spinor (4 Weyl) = +4, 6 scalars = +6*(1 - 6*xi).
Also proves quadratic proxy convexity (a-delta)^2 + (a+delta)^2 > 2*a^2 for delta > 0;
transcendental x*log(x) convexity on actual KK flux spectra is verified numerically in module2b. -/
theorem induced_gn_a1_weights_and_flux_convexity (a delta : Int) (hdelta : 0 < delta) :
    ((-4 : Int) + 6 * 0 + 4 = 0) ∧
    ((-4 : Int) + 6 * 1 + 4 = 6) ∧
    (2 * (a * a) < (a - delta) * (a - delta) + (a + delta) * (a + delta)) := by
  refine ⟨rfl, rfl, ?_⟩
  have h1 : (a - delta) * (a - delta) + (a + delta) * (a + delta) =
      2 * (a * a) + 2 * (delta * delta) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_add]
    have hcm : delta * a = a * delta := Int.mul_comm delta a
    omega
  have hpos : 0 < 2 * (delta * delta) := by
    have := Int.mul_pos hdelta hdelta
    omega
  omega

/-- Bulk S^4_n (dim H_n ~ n^3/6, End ~ n^6/36) vs 2D horizon S^2_{n+1} (dim End = (n+1)^2)
and equatorial X_5=0 slice ((n/2+1)*(n - n/2 + 1) ~ n^2/4) DOF scaling inequalities. -/
theorem s4_bulk_vs_horizon_dof_inequalities (n : Nat) (hn : 2 ≤ n) :
    (n + 1) * (n + 1) < sliceSum n ∧
    4 * ((n / 2 + 1) * (n - n / 2 + 1)) ≤ (n + 2) * (n + 2) ∧
    sliceSum n < sliceSum n * sliceSum n := by
  have h6 := s4_hilbert_dim_slice_sum n
  have h_gt : 6 * ((n + 1) * (n + 1)) < (n + 1) * (n + 2) * (n + 3) := by
    have hinner : 6 * (n + 1) < (n + 2) * (n + 3) := by
      have hmul : (n + 2) * (n + 3) = n * n + 5 * n + 6 := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
        omega
      have hn2 : 2 * n ≤ n * n := Nat.mul_le_mul_right n hn
      omega
    have hscale := Nat.mul_lt_mul_of_pos_left hinner (by omega : 0 < n + 1)
    have hL : (n + 1) * (6 * (n + 1)) = 6 * ((n + 1) * (n + 1)) := by
      rw [Nat.mul_comm (n + 1) (6 * (n + 1)), Nat.mul_assoc 6 (n + 1) (n + 1)]
    have hR : (n + 1) * ((n + 2) * (n + 3)) = (n + 1) * (n + 2) * (n + 3) := by
      rw [Nat.mul_assoc]
    omega
  have h_slice_lt : (n + 1) * (n + 1) < sliceSum n := by omega
  have h_eq_bound : 4 * ((n / 2 + 1) * (n - n / 2 + 1)) ≤ (n + 2) * (n + 2) := by
    have hsq_le : ∀ a b : Nat, a ≤ b → 4 * (a * b) ≤ (a + b) * (a + b) := by
      intro a b hab
      let d := b - a
      have hb : b = a + d := (Nat.add_sub_of_le hab).symm
      rw [hb]
      have hda : d * a = a * d := Nat.mul_comm d a
      change 4 * (a * (a + d)) ≤ (a + (a + d)) * (a + (a + d))
      simp only [Nat.add_mul, Nat.mul_add, hda]
      omega
    have hsq_ineq : ∀ x y : Nat, 4 * (x * y) ≤ (x + y) * (x + y) := by
      intro x y
      rcases Nat.le_total x y with hxy | hyx
      · exact hsq_le x y hxy
      · rw [Nat.mul_comm x y, Nat.add_comm x y]
        exact hsq_le y x hyx
    have hxy := hsq_ineq (n / 2 + 1) (n - n / 2 + 1)
    have hsum_eq : (n / 2 + 1) + (n - n / 2 + 1) = n + 2 := by omega
    rw [hsum_eq] at hxy
    exact hxy
  have h_end_gt : sliceSum n < sliceSum n * sliceSum n := by
    have h3 : 3 ≤ n + 1 := by omega
    have h1 : 3 * 3 ≤ (n + 1) * (n + 1) := Nat.mul_le_mul h3 h3
    have hs : 2 ≤ sliceSum n := by omega
    have hm : 2 * sliceSum n ≤ sliceSum n * sliceSum n := Nat.mul_le_mul_right _ hs
    omega
  exact ⟨h_slice_lt, h_eq_bound, h_end_gt⟩

end PfaffianParityAndBulkHorizonScaling

end Wave11Pillar2

#print axioms Wave11Pillar2.s4_hilbert_dim_slice_sum
#print axioms Wave11Pillar2.s4_spin2_casimir_gap_scaling
#print axioms Wave11Pillar2.s4_d10_one_loop_supertrace_protection
#print axioms Wave11Pillar2.lorentzian_brst_no_ghost_positivity
#print axioms Wave11Pillar2.pfaffian_parity_symmetry_no_go
#print axioms Wave11Pillar2.induced_gn_a1_weights_and_flux_convexity
#print axioms Wave11Pillar2.s4_bulk_vs_horizon_dof_inequalities
