/-
W43-FUSION-B Lean core (pure Init, Lean 4.36.0).

1. Chebyshev q-numbers [0] = 0, [1] = 1, [n + 2] = x [n + 1] - [n] (x = [2]_q = 2 cos(pi/p)):
   the product rule, the B2 lattice weights [n + 1]^2 - [n]^2 = [2n + 1], the closed-form level differences
   [n + d]^2 - [n]^2 = [d][2n + d], and the U_q(su(1,1)) module relation.
2. Hopf closure on weight vectors: with a = q^(2 m1), b = q^(2 m2) and inverses ia, ib,
   (a - ia) b + ia (b - ib) = a b - ia ib, i.e. Delta reproduces [2(m1 + m2)]_q; the primitive coproduct
   does not (explicit rational witness).
3. Fermi statistics of edge fermions: the Koszul sign of reversing n odd points, (-1)^(n(n-1)/2), has
   the parity of floor(n/2), the Fermi-loop sign of the twisted Temperley-Lieb Gram; the graded pairing
   cancels it, the naive pairing flips the Gram exactly for n = 2, 3 mod 4 (625 link states per area
   over n = 2..14); one spin-2 puncture (four strands) leaves the parity unchanged.
4. Full-Hopf certificate: the smallest weight M* = p/2 + 1 above p/2 lies in (p/2, p), the weight
   multiplicity of D_2 (x) D_2 jumps there, and an invariant form with h(J+v, J+v) = c h(v, v), c < 0,
   cannot be positive definite; physical-sector Shapovalov arguments stay in (0, p).
5. B2 algebra: telescoping weights, negative residues, the ghost residue sum, the task-map bound,
   INV-3's boxes miss the ghost window.
6. Braiding: the lowest two-fermion braiding eigenvalue q^(1/2) is never -1 (no intrinsic Fermi sign).
7. Theorem A identity in a noncommutative ring (restated from W42-INV2 for the coproduct generators)
   and the helicity floor sum w l^2 >= kappa^2 sum w.
Statements about pi take rational bounds as hypotheses; nothing here uses Mathlib.
-/

open Lean.Grind

namespace W43FusionB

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

/-- [a + 1][b + 1] - [a][b] = [a + b + 1]. -/
theorem cheb (x : R) (b : Nat) : ∀ a : Nat, qn x (a + 1) * qn x (b + 1) - qn x a * qn x b = qn x (a + b + 1)
  | 0 => by
      rw [qn_zero, qn_one, Nat.zero_add]
      grind
  | 1 => by
      have e : 1 + b + 1 = b + 2 := by omega
      rw [e, qn_succ_succ x b, qn_one, qn_succ_succ x 0, qn_one, qn_zero]
      grind
  | a + 2 => by
      have h1 := cheb x b (a + 1)
      have e1 : a + 1 + b + 1 = (a + b) + 2 := by omega
      have e2 : a + 2 + b + 1 = (a + b + 1) + 2 := by omega
      rw [e1] at h1
      rw [e2, qn_succ_succ x (a + b + 1), qn_succ_succ x (a + 1), qn_succ_succ x a]
      rw [qn_succ_succ x a] at h1
      have e3 : a + b + 1 + 1 = (a + b) + 2 := by omega
      rw [e3, qn_succ_succ x (a + b)]
      rw [qn_succ_succ x (a + b)] at h1
      have h0 := cheb x b a
      grind

/-- B2 lattice weights: [n + 1]^2 - [n]^2 = [2n + 1], so r_n is proportional to [2n - 1]. -/
theorem sq_diff (x : R) (n : Nat) : qn x (n + 1) * qn x (n + 1) - qn x n * qn x n = qn x (2 * n + 1) := by
  have h := cheb x n n
  have e : n + n + 1 = 2 * n + 1 := by omega
  rw [e] at h
  exact h

/-- Closed-form level differences used by the B2 solver: [n + d]^2 - [n]^2 = [d][2n + d]. -/
theorem level_diff (x : R) (n : Nat) : ∀ d : Nat,
    qn x (n + d) * qn x (n + d) - qn x n * qn x n = qn x d * qn x (2 * n + d)
  | 0 => by
      rw [Nat.add_zero, qn_zero]
      grind
  | d + 1 => by
      have ih := level_diff x n d
      have hs := sq_diff x (n + d)
      have hc := cheb x (2 * n + d) d
      have e1 : n + (d + 1) = n + d + 1 := by omega
      have e2 : 2 * (n + d) + 1 = d + (2 * n + d) + 1 := by omega
      have e3 : 2 * n + (d + 1) = 2 * n + d + 1 := by omega
      rw [e2] at hs
      rw [e1, e3]
      grind

/-- U_q(su(1,1)) helicity module: [n][c + n - 1] - [n + 1][c + n] = -[c + 2n] (c = 2 kappa >= 1). -/
theorem su11_relation (x : R) (c n : Nat) (hc : 1 ≤ c) :
    qn x n * qn x (c + n - 1) - qn x (n + 1) * qn x (c + n) = -(qn x (c + 2 * n)) := by
  have h := cheb x (c + n - 1) n
  have e1 : c + n - 1 + 1 = c + n := by omega
  have e2 : n + (c + n - 1) + 1 = c + 2 * n := by omega
  rw [e1, e2] at h
  grind

/-- Hopf closure on weight vectors: Delta reproduces [2(m1 + m2)]_q up to the factor q - q^-1. -/
theorem hopf_weight_closure (a ia b ib : R) : (a - ia) * b + ia * (b - ib) = a * b - ia * ib := by
  grind

end QNumbers

/-- Classical limit x = 2: [n] = n. -/
theorem qn_classical : ∀ n : Nat, qn (2 : Int) n = n
  | 0 => rfl
  | 1 => rfl
  | n + 2 => by
      rw [qn_succ_succ, qn_classical (n + 1), qn_classical n]
      omega

/-- The primitive coproduct does not close: at a = b = 2 (inverses 1/2) the sum of single-particle
    terms differs from the two-particle term. -/
theorem primitive_nonclosure_witness :
    ((2 : Rat) - 1 / 2) + ((2 : Rat) - 1 / 2) ≠ (2 : Rat) * 2 - (1 / 2) * (1 / 2) := by
  decide +kernel

/-! ## 3. Fermi statistics: Koszul grading versus the Fermi-loop sign -/

/-- tri n = n (n - 1)/2, the number of transpositions that reverse n points. -/
def tri : Nat → Nat
  | 0 => 0
  | n + 1 => tri n + n

theorem tri_succ (n : Nat) : tri (n + 1) = tri n + n := rfl

theorem tri_two_mul : ∀ n : Nat, 2 * tri n + n = n * n
  | 0 => rfl
  | n + 1 => by
      have ih := tri_two_mul n
      have hs := tri_succ n
      have e : (n + 1) * (n + 1) = n * n + 2 * n + 1 := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
        omega
      omega

/-- The Koszul sign (-1)^(n(n-1)/2) equals the Fermi-loop sign (-1)^floor(n/2). -/
theorem koszul_eq_fermi_loop : ∀ n : Nat, tri n % 2 = n / 2 % 2
  | 0 => rfl
  | n + 1 => by
      have ih := koszul_eq_fermi_loop n
      have hs := tri_succ n
      have h4 : n % 4 = 0 ∨ n % 4 = 1 ∨ n % 4 = 2 ∨ n % 4 = 3 := by omega
      rcases h4 with h | h | h | h <;> omega

/-- The graded pairing cancels the Fermi-loop sign: Koszul sign times (-1)^floor(n/2) = +1. -/
theorem graded_sign_cancels (n : Nat) : (tri n + n / 2) % 2 = 0 := by
  have h := koszul_eq_fermi_loop n
  omega

/-- The naive (ungraded) Gram is minus a congruent copy of the bosonic Gram exactly for n = 2, 3 mod 4. -/
theorem naive_flip_classes (n : Nat) : n / 2 % 2 = 1 ↔ (n % 4 = 2 ∨ n % 4 = 3) := by
  omega

/-- One spin-2 puncture (four strands) plus n_f fermion points: the Fermi-loop parity floor((n_f + 4)/2)
    still equals the Koszul parity of the n_f fermions. -/
theorem mixed_graviton_parity (nf : Nat) : (nf + 4) / 2 % 2 = tri nf % 2 := by
  have h := koszul_eq_fermi_loop nf
  omega

/-- Ballot numbers: link states on n points with n mod 2 through-lines. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

def linkDim (n : Nat) : Nat := binom n (n / 2) - binom n (n / 2 - 1)

/-- Naive ghosts per area over n = 2..14: every link state at n = 2, 3, 6, 7, 10, 11, 14 (625 in all). -/
theorem naive_ghosts_per_area :
    linkDim 2 + linkDim 3 + linkDim 6 + linkDim 7 + linkDim 10 + linkDim 11 + linkDim 14 = 625 := by
  decide

theorem link_dims_small : linkDim 10 = 42 ∧ linkDim 11 = 132 ∧ linkDim 14 = 429 := by
  decide

/-! ## 4. Full-Hopf certificate and the physical sector -/

/-- The smallest integer weight above p/2 lies strictly inside (p/2, p) and above the lowest weight 4. -/
theorem sign_window (p : Nat) (hp : 8 ≤ p) :
    p < 2 * (p / 2 + 1) ∧ 2 * (p / 2 + 1) < 2 * p ∧ 5 ≤ p / 2 + 1 := by
  omega

/-- cnt d s a = #{n1 < a : n1 <= s, s <= n1 + (d - 1)}: pairs (n1, s - n1) in a d x d weight table. -/
def cnt (d s : Nat) : Nat → Nat
  | 0 => 0
  | a + 1 => cnt d s a + (if a ≤ s ∧ s ≤ a + (d - 1) then 1 else 0)

theorem cnt_closed (d s : Nat) (hs : s < d) : ∀ a : Nat, a ≤ d → cnt d s a = min a (s + 1)
  | 0 => fun _ => by simp [cnt]
  | a + 1 => fun ha => by
      have ih := cnt_closed d s hs a (by omega)
      simp only [cnt]
      by_cases h : a ≤ s
      · have hc : a ≤ s ∧ s ≤ a + (d - 1) := ⟨h, by omega⟩
        rw [ite_eq_left_iff.mpr (fun hn => absurd hc hn), ih]
        omega
      · have hc : ¬(a ≤ s ∧ s ≤ a + (d - 1)) := fun hh => h hh.1
        rw [ite_eq_right_iff.mpr (fun hh => absurd hh hc), ih]
        omega

/-- Weight multiplicity jump of D_2 (x) D_2 (dimension p - 3 each) at M* = p/2 + 1 (s = M* - 4). -/
theorem mult_jump (p : Nat) (hp : 8 ≤ p) :
    cnt (p - 3) (p / 2 - 3) (p - 3) = cnt (p - 3) (p / 2 - 4) (p - 3) + 1 := by
  rw [cnt_closed (p - 3) (p / 2 - 3) (by omega) (p - 3) (Nat.le_refl _),
    cnt_closed (p - 3) (p / 2 - 4) (by omega) (p - 3) (Nat.le_refl _)]
  omega

/-- An invariant form with h(J+v, J+v) = c h(v, v), c < 0, is not positive definite. -/
theorem no_positive_invariant_form (c hv hu : Int) (hrel : hu = c * hv) (hc : c < 0) (hpos : 0 < hv) :
    hu < 0 := by
  rw [hrel]
  exact Int.mul_neg_of_neg_of_pos hc hpos

/-- Physical sector (2M < p): Shapovalov arguments s + 1 and 2M + s stay in (0, p) for s < p - 2M,
    and the next factor contains [p] = 0. -/
theorem physical_shapovalov (p m2 s : Nat) (hm : 1 ≤ m2) (hs : s + m2 < p) :
    (0 < s + 1 ∧ s + 1 < p) ∧ (0 < m2 + s ∧ m2 + s < p) := by
  omega

theorem physical_truncation (p m2 : Nat) (hm : m2 ≤ p) : m2 + (p - m2) = p := by
  omega

/-! ## 5. B2 algebra -/

def sumDiff (t : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => sumDiff t n + (t (n + 1) - t n)

/-- Telescoping: the cumulative weight of r_n = c (t_n - t_(n-1)) is c t, exactly. -/
theorem telescoping (t : Nat → Int) : ∀ n : Nat, sumDiff t n = t n - t 0
  | 0 => by simp [sumDiff]
  | n + 1 => by
      have ih := telescoping t n
      simp only [sumDiff]
      omega

/-- Residue of G = -1/(s^2 F) at a zero z with F'(z) > 0: r z^2 F'(z) = -1 forces r < 0 (a ghost). -/
theorem residue_negative (r z2 fp : Rat) (hz : 0 < z2) (hf : 0 < fp) (hr : r * (z2 * fp) = -1) : r < 0 := by
  have hp : 0 < z2 * fp := Rat.mul_pos hz hf
  apply Classical.byContradiction
  intro hn
  have h0 : 0 ≤ r := by grind
  have := Rat.mul_nonneg h0 (Rat.le_of_lt hp)
  grind

/-- Ghost residue sum S = 1/W - 1 with W = 1 + W', W' > 0: S (1 + W') = -W' forces S < 0. -/
theorem ghost_sum_negative (S w : Rat) (hw : 0 < w) (hs : S * (1 + w) = -w) : S < 0 := by
  apply Classical.byContradiction
  intro hn
  have h0 : 0 ≤ S := by grind
  have h1 : (0 : Rat) ≤ 1 + w := by grind
  have := Rat.mul_nonneg h0 h1
  grind

/-- Task map: W' = 73/(480 pi^2 k) < 1 for k >= 1, given the rational bound pi^2 > 9. -/
theorem task_map_W_lt_one (pisq k : Rat) (hpi : 9 < pisq) (hk : 1 ≤ k) : 73 < 480 * pisq * k := by
  have hpos : (0 : Rat) ≤ 480 * pisq := by grind
  have h1 := Rat.mul_le_mul_of_nonneg_left hk hpos
  grind

/-- INV-3's LEFT box (Re s in [-128, -1]) and UPPER box (Re s in [3, 11]) miss the real ghost window
    (0, 1/32] of the task map. -/
theorem inv3_boxes_blind (z : Rat) (hz : 0 < z) (hz1 : z ≤ 1 / 32) :
    ¬(-128 ≤ z ∧ z ≤ -1) ∧ ¬(3 ≤ z ∧ z ≤ 11) := by
  grind

/-! ## 6. Braiding statistics -/

/-- The lowest two-fermion braiding eigenvalue q^(1/2) = exp(i pi/(2p)) equals -1 only if
    1/(2p) is an odd integer, i.e. 1 = 2 p (2m + 1): impossible. -/
theorem twist_not_fermionic (p m : Int) : (1 : Int) ≠ 2 * (p * (2 * m + 1)) := by
  omega

/-! ## 7. Theorem A and the helicity floor -/

section NonCommutative

variable {R : Type} [Ring R]

theorem mul_sub_distrib (a b c : R) : a * (b - c) = a * b - a * c := by
  rw [Ring.sub_eq_add_neg, Semiring.left_distrib, Ring.mul_neg, ← Ring.sub_eq_add_neg]

theorem sub_mul_distrib (a b c : R) : (a - b) * c = a * c - b * c := by
  rw [Ring.sub_eq_add_neg, Semiring.right_distrib, Ring.neg_mul, ← Ring.sub_eq_add_neg]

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

/-- Theorem A identity: tr(rho L D) = I (tr(rho Y^2) + tr(rho L^2)) for [rho, X] = 0; it applies to the
    coproduct generators Delta(J0), Delta(K_x), Delta(K_y) because Delta is an algebra homomorphism. -/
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

end NonCommutative

/-- Weighted sums over (weight, helicity) pairs of a state's spectral decomposition. -/
def ws : List (Rat × Rat) → Rat
  | [] => 0
  | x :: xs => x.1 + ws xs

def wl2 : List (Rat × Rat) → Rat
  | [] => 0
  | x :: xs => x.1 * (x.2 * x.2) + wl2 xs

/-- Helicity floor: if every weight is nonnegative and every helicity is at least kappa >= 0, then
    sum w l^2 >= kappa^2 sum w (with sum w = 1: ||L||_rho >= kappa_tot). -/
theorem helicity_floor (κ : Rat) (hκ : 0 ≤ κ) : ∀ xs : List (Rat × Rat),
    (∀ x ∈ xs, 0 ≤ x.1 ∧ κ ≤ x.2) → κ * κ * ws xs ≤ wl2 xs
  | [] => fun _ => by simp [ws, wl2]
  | x :: xs => fun h => by
      have hx := h x (List.mem_cons_self)
      have ih := helicity_floor κ hκ xs (fun y hy => h y (List.mem_cons_of_mem x hy))
      have hl : 0 ≤ x.2 := by grind
      have h1 := Rat.mul_le_mul_of_nonneg_left hx.2 hκ
      have h2 := Rat.mul_le_mul_of_nonneg_left hx.2 hl
      have h3 : κ * κ ≤ x.2 * x.2 := by grind
      have h4 := Rat.mul_le_mul_of_nonneg_left h3 hx.1
      simp only [ws, wl2]
      grind

end W43FusionB
