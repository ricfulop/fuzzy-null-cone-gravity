/-
W42-INV2 Lean core (pure Init, Lean 4.36.0).

1. Theorem A, noncommutative part: for operators in any ring with a central unit I, a trace-like map
   that is cyclic and I-linear, and a state rho commuting with X, the identity
   tr(rho L D) = I (tr(rho Y Y) + tr(rho L L)) holds with Y defined by L X - X L = I Y and
   D = X Y - Y X + I L.
2. Theorem A, inequality part: a Cauchy-Schwarz inequality for finite real (rational) vectors and the
   floor ||L||^2 <= ||D||^2 whenever <u, v> >= ||u||^2.
3. Spin-2 IR corollary: j (j + 1) - m^2 >= j >= 2 on every shell j >= 2, hence ||L_z||_rho^2 >= 1 for
   a state invariant under rotations about x.
4. Mirror thermal floor of Invention 2A, given the rational hypothesis exp(-2 pi) <= 1/535.
5. Chebyshev q-number identities behind the exact closure of the q-deformed boost algebra (2B),
   the U_q(su(1,1)) and U_q(sl_2) register relations, and the classical limit [n] = n.
6. Exact baseline rationals of the 50/7 and 5 sqrt(109)/7 wall, and the relocation (slack) lemmas.
Statements about pi or exp take rational bounds as hypotheses; nothing here uses Mathlib.
-/

open Lean.Grind

namespace W42Inv2

/-! ## 1. Theorem A: the trace identity in a noncommutative ring -/

section NonCommutative

variable {R : Type} [Ring R]

theorem mul_sub_distrib (a b c : R) : a * (b - c) = a * b - a * c := by
  rw [Ring.sub_eq_add_neg, Semiring.left_distrib, Ring.mul_neg, ← Ring.sub_eq_add_neg]

theorem sub_mul_distrib (a b c : R) : (a - b) * c = a * c - b * c := by
  rw [Ring.sub_eq_add_neg, Semiring.right_distrib, Ring.neg_mul, ← Ring.sub_eq_add_neg]

/-- Core identity for any additive, I-linear map phi with phi (M X) = phi (X M). -/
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

/-- A state commuting with X turns a cyclic trace into a map with phi (M X) = phi (X M). -/
theorem centralizer_of_commuting (tr : R → R) (rho X : R)
    (hcyc : ∀ a b, tr (a * b) = tr (b * a))
    (hcomm : rho * X = X * rho) :
    ∀ M, tr (rho * (M * X)) = tr (rho * (X * M)) := by
  intro M
  calc tr (rho * (M * X)) = tr ((rho * M) * X) := by rw [Semiring.mul_assoc]
    _ = tr (X * (rho * M)) := hcyc _ _
    _ = tr ((X * rho) * M) := by rw [Semiring.mul_assoc]
    _ = tr ((rho * X) * M) := by rw [hcomm]
    _ = tr (rho * (X * M)) := by rw [Semiring.mul_assoc]

/-- Theorem A (identity): tr(rho L D) = I (tr(rho Y^2) + tr(rho L^2)) for [rho, X] = 0. -/
theorem theorem_A (tr : R → R) (rho I L X Y : R)
    (hadd : ∀ a b, tr (a + b) = tr a + tr b)
    (hneg : ∀ a, tr (-a) = -tr a)
    (hI : ∀ a, tr (I * a) = I * tr a)
    (hcyc : ∀ a b, tr (a * b) = tr (b * a))
    (hIc : ∀ a, I * a = a * I)
    (hcomm : rho * X = X * rho)
    (hY : L * X - X * L = I * Y) :
    tr (rho * (L * (X * Y - Y * X + I * L))) = I * (tr (rho * (Y * Y)) + tr (rho * (L * L))) := by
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
  · intro M
    exact centralizer_of_commuting tr rho X hcyc hcomm M
  · exact hIc
  · exact hY

end NonCommutative

/-! ## 2. Theorem A: Cauchy-Schwarz and the floor ||L|| <= ||D|| -/

def dot : List Rat → List Rat → Rat
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

def nsq (u : List Rat) : Rat := dot u u

theorem dot_cons (a b : Rat) (as bs : List Rat) : dot (a :: as) (b :: bs) = a * b + dot as bs := rfl

theorem sq_nonneg' (x : Rat) : 0 ≤ x * x := by
  rcases (Rat.le_total : (0 : Rat) ≤ x ∨ x ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : (0 : Rat) ≤ -x := by grind
    have := Rat.mul_nonneg h' h'
    grind

theorem nsq_nonneg : ∀ u : List Rat, 0 ≤ nsq u
  | [] => by decide +kernel
  | a :: as => by
      have ih := nsq_nonneg as
      have ha := sq_nonneg' a
      show 0 ≤ dot (a :: as) (a :: as)
      rw [dot_cons]
      exact (by unfold nsq at ih; grind)

theorem pos_of_mul_nonneg (A t : Rat) (hA : 0 < A) (h : 0 ≤ A * t) : 0 ≤ t := by
  apply Classical.byContradiction
  intro hn
  have ht : t < 0 := by grind
  have := Rat.mul_lt_mul_of_pos_left ht hA
  grind

/-- The cross-term bound 2 a b C <= a^2 B + b^2 A when 0 <= A, 0 <= B and C^2 <= A B. -/
theorem cross_bound (a b A B Cc : Rat) (hA : 0 ≤ A) (hB : 0 ≤ B) (hC : Cc * Cc ≤ A * B) :
    2 * a * b * Cc ≤ a * a * B + b * b * A := by
  rcases (Rat.le_total : A ≤ 0 ∨ 0 ≤ A) with h0 | _
  · have hA0 : A = 0 := Rat.le_antisymm h0 hA
    have hc2 : Cc * Cc ≤ 0 := by rw [hA0] at hC; grind
    have hcc := sq_nonneg' Cc
    have hc0 : Cc * Cc = 0 := Rat.le_antisymm hc2 hcc
    have hC0 : Cc = 0 := by
      rcases Rat.mul_eq_zero.mp hc0 with h | h <;> exact h
    have haB := Rat.mul_nonneg (sq_nonneg' a) hB
    rw [hC0, hA0]
    grind
  · rcases (Rat.le_total : A ≤ 0 ∨ 0 ≤ A) with h1 | _
    · have hA0 : A = 0 := Rat.le_antisymm h1 hA
      have hc2 : Cc * Cc ≤ 0 := by rw [hA0] at hC; grind
      have hc0 : Cc * Cc = 0 := Rat.le_antisymm hc2 (sq_nonneg' Cc)
      have hC0 : Cc = 0 := by
        rcases Rat.mul_eq_zero.mp hc0 with h | h <;> exact h
      have haB := Rat.mul_nonneg (sq_nonneg' a) hB
      rw [hC0, hA0]
      grind
    · have hpos : 0 < A ∨ A = 0 := by
        rcases (Rat.le_total : A ≤ 0 ∨ 0 ≤ A) with h2 | h2
        · exact Or.inr (Rat.le_antisymm h2 hA)
        · by_cases hz : A = 0
          · exact Or.inr hz
          · exact Or.inl (Rat.lt_of_le_of_ne h2 (fun e => hz e.symm))
      rcases hpos with hApos | hA0
      · have hgap : 0 ≤ A * B - Cc * Cc := by grind
        have t1 := Rat.mul_nonneg (sq_nonneg' a) hgap
        have t2 := sq_nonneg' (a * Cc - A * b)
        have key : A * (a * a * B + b * b * A - 2 * a * b * Cc)
            = (a * Cc - A * b) * (a * Cc - A * b) + a * a * (A * B - Cc * Cc) := by grind
        have hprod : 0 ≤ A * (a * a * B + b * b * A - 2 * a * b * Cc) := by rw [key]; grind
        have := pos_of_mul_nonneg A _ hApos hprod
        grind
      · have hc2 : Cc * Cc ≤ 0 := by rw [hA0] at hC; grind
        have hc0 : Cc * Cc = 0 := Rat.le_antisymm hc2 (sq_nonneg' Cc)
        have hC0 : Cc = 0 := by
          rcases Rat.mul_eq_zero.mp hc0 with h | h <;> exact h
        have haB := Rat.mul_nonneg (sq_nonneg' a) hB
        rw [hC0, hA0]
        grind

/-- Cauchy-Schwarz for finite rational vectors. -/
theorem cauchy_schwarz : ∀ u v : List Rat, dot u v * dot u v ≤ nsq u * nsq v
  | [], v => by
      have := nsq_nonneg v
      show dot [] v * dot [] v ≤ dot [] [] * nsq v
      simp only [dot]
      grind
  | _ :: _, [] => by
      show dot _ [] * dot _ [] ≤ nsq _ * dot [] []
      simp only [dot]
      grind
  | a :: as, b :: bs => by
      have ih := cauchy_schwarz as bs
      have hA := nsq_nonneg as
      have hB := nsq_nonneg bs
      have cb := cross_bound a b (nsq as) (nsq bs) (dot as bs) hA hB ih
      show dot (a :: as) (b :: bs) * dot (a :: as) (b :: bs) ≤ dot (a :: as) (a :: as) * dot (b :: bs) (b :: bs)
      rw [dot_cons, dot_cons, dot_cons]
      unfold nsq at ih hA hB cb
      grind

/-- Theorem A (floor): if s = <u, v> and ||u||^2 <= s then ||u||^2 <= ||v||^2. -/
theorem floor_of_identity (u v : List Rat) (s : Rat) (hs : s = dot u v) (hge : nsq u ≤ s) :
    nsq u ≤ nsq v := by
  have cs := cauchy_schwarz u v
  rw [← hs] at cs
  have hu := nsq_nonneg u
  have hv := nsq_nonneg v
  have hs0 : 0 ≤ s := by grind
  have sq1 : nsq u * nsq u ≤ s * nsq u := Rat.mul_le_mul_of_nonneg_right hge hu
  have sq2 : s * nsq u ≤ s * s := Rat.mul_le_mul_of_nonneg_left hge hs0
  have chain : nsq u * nsq u ≤ nsq u * nsq v := by grind
  rcases (Rat.le_total : nsq u ≤ 0 ∨ 0 ≤ nsq u) with h0 | _
  · have : nsq u = 0 := Rat.le_antisymm h0 hu
    grind
  · apply Classical.byContradiction
    intro hn
    have hlt : nsq v < nsq u := by grind
    have hpos : 0 < nsq u := by grind
    have := Rat.mul_lt_mul_of_pos_left hlt hpos
    grind

/-! ## 3. Spin-2 IR corollary -/

theorem shell_gap (j m : Int) (hlo : -j ≤ m) (hhi : m ≤ j) : j ≤ j * (j + 1) - m * m := by
  have h1 : 0 ≤ (j - m) * (j + m) := Int.mul_nonneg (by omega) (by omega)
  have h2 : (j - m) * (j + m) = j * j - m * m := by grind
  grind

theorem shell_gap_two (j m : Int) (hj : 2 ≤ j) (hlo : -j ≤ m) (hhi : m ≤ j) : 2 ≤ j * (j + 1) - m * m := by
  have := shell_gap j m hlo hhi
  omega

/-- Averaged form: Tr rho L_y^2 = Tr rho L_z^2 and Tr rho (L_y^2 + L_z^2) >= 2 give Tr rho L_z^2 >= 1. -/
theorem ir_floor (y z : Rat) (hsym : y = z) (hsum : 2 ≤ y + z) : 1 ≤ z := by grind

/-! ## 4. Mirror thermal floor of Invention 2A -/

/-- Stationary weights r^d over depths d = 0..N-1 times (1 - r) give this numerator. -/
theorem floor_numerator_identity (r : Rat) :
    (1 - r) * ((2725 / 49) * (1 + r + r * r) + (1296 / 49) * (r * r * r))
      = (2725 / 49) * (1 - r * r * r) + (1296 / 49) * (r * r * r - r * r * r * r) := by
  grind

/-- With exp(-2 pi) <= 1/535 as a hypothesis and normalization Z <= 1 (Z = 1 - r^N),
    7.457^2 Z stays below the numerator of the stationary probe defect squared. -/
theorem mirror_floor (r Z : Rat) (hr0 : 0 ≤ r) (hr : r ≤ 1 / 535) (hZ1 : Z ≤ 1) :
    (7457 / 1000) * (7457 / 1000) * Z
      < (2725 / 49) * (1 - r * r * r) + (1296 / 49) * (r * r * r - r * r * r * r) := by
  have h1 : r ≤ 1 := by grind
  have r2 : r * r ≤ (1 / 535) * (1 / 535) := by
    have a := Rat.mul_le_mul_of_nonneg_left hr hr0
    have b := Rat.mul_le_mul_of_nonneg_right hr (by decide +kernel : (0 : Rat) ≤ 1 / 535)
    grind
  have r2n : 0 ≤ r * r := Rat.mul_nonneg hr0 hr0
  have r3 : r * r * r ≤ (1 / 535) * (1 / 535) * (1 / 535) := by
    have a := Rat.mul_le_mul_of_nonneg_right r2 hr0
    have b := Rat.mul_le_mul_of_nonneg_left hr (by decide +kernel : (0 : Rat) ≤ (1 / 535) * (1 / 535))
    grind
  have r3n : 0 ≤ r * r * r := Rat.mul_nonneg r2n hr0
  have r4 : r * r * r * r ≤ r * r * r := by
    have := Rat.mul_le_mul_of_nonneg_left h1 r3n
    grind
  have hz : (7457 / 1000) * (7457 / 1000) * Z ≤ (7457 / 1000) * (7457 / 1000) := by
    have := Rat.mul_le_mul_of_nonneg_left hZ1 (by decide +kernel : (0 : Rat) ≤ (7457 / 1000) * (7457 / 1000))
    grind
  grind

/-- Ratio form: the stationary probe defect squared D, defined by D Z = numerator with 0 < Z <= 1,
    exceeds 7.457^2. -/
theorem mirror_floor_ratio (r Z D : Rat) (hr0 : 0 ≤ r) (hr : r ≤ 1 / 535) (hZ0 : 0 < Z) (hZ1 : Z ≤ 1)
    (hD : D * Z = (2725 / 49) * (1 - r * r * r) + (1296 / 49) * (r * r * r - r * r * r * r)) :
    (7457 / 1000) * (7457 / 1000) < D := by
  have hm := mirror_floor r Z hr0 hr hZ1
  apply Classical.byContradiction
  intro hn
  have hle : D ≤ (7457 / 1000) * (7457 / 1000) := by grind
  have := Rat.mul_le_mul_of_nonneg_right hle (Rat.le_of_lt hZ0)
  grind

/-! ## 5. Chebyshev q-numbers: [0] = 0, [1] = 1, [n + 2] = x [n + 1] - [n] with x = 2 cos(pi/p) -/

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
      have h0 := cheb x b a
      have e1 : a + 1 + b + 1 = (a + b) + 2 := by omega
      have e0 : a + b + 1 = (a + b) + 1 := rfl
      have e2 : a + 2 + b + 1 = (a + b + 1) + 2 := by omega
      rw [e1] at h1
      rw [e2, qn_succ_succ x (a + b + 1), qn_succ_succ x (a + 1), qn_succ_succ x a]
      rw [qn_succ_succ x a] at h1
      have e3 : a + b + 1 + 1 = (a + b) + 2 := by omega
      rw [e3, qn_succ_succ x (a + b)]
      rw [qn_succ_succ x (a + b)] at h1
      grind

/-- q-GN structure function: w(j) = [j - 2][j + 2] gives w(j + 1) - w(j) = [2 j + 1] (j = n + 2). -/
theorem qgn_structure (x : R) (n : Nat) :
    qn x (n + 1) * qn x (n + 5) - qn x n * qn x (n + 4) = qn x (2 * n + 5) := by
  have h := cheb x (n + 4) n
  have e : n + (n + 4) + 1 = 2 * n + 5 := by omega
  rw [e] at h
  exact h

/-- Finite closure at a root of unity: [p] = 0 cuts the coupling w(p - 2) = [p - 4][p]. -/
theorem truncation (x : R) (p : Nat) (hp : qn x p = 0) : qn x (p - 4) * qn x p = 0 := by
  rw [hp]
  grind

/-- U_q(su(1,1)) lowest-weight module: [n][c + n - 1] - [n + 1][c + n] = -[c + 2 n] (c = 2 kappa >= 1). -/
theorem su11_relation (x : R) (c n : Nat) (hc : 1 ≤ c) :
    qn x n * qn x (c + n - 1) - qn x (n + 1) * qn x (c + n) = -(qn x (c + 2 * n)) := by
  have h := cheb x (c + n - 1) n
  have e1 : c + n - 1 + 1 = c + n := by omega
  have e2 : n + (c + n - 1) + 1 = c + 2 * n := by omega
  rw [e1, e2] at h
  grind

/-- Register U_q(sl_2): [c + d][c + 1] - [c + d + 1][c] = [d]. -/
theorem register_comm (x : R) (d : Nat) : ∀ c : Nat,
    qn x (c + d) * qn x (c + 1) - qn x (c + d + 1) * qn x c = qn x d
  | 0 => by
      rw [Nat.zero_add, qn_one, qn_zero]
      grind
  | c + 1 => by
      have ih := register_comm x d c
      have e1 : c + 1 + d = c + d + 1 := by omega
      have e2 : c + 1 + 1 = c + 2 := rfl
      have e3 : c + d + 1 + 1 = (c + d) + 2 := by omega
      rw [e1, e2, e3, qn_succ_succ x c, qn_succ_succ x (c + d)]
      grind

end QNumbers

/-- Classical limit x = 2: [n] = n. -/
theorem qn_classical : ∀ n : Nat, qn (2 : Int) n = n
  | 0 => rfl
  | 1 => rfl
  | n + 2 => by
      rw [qn_succ_succ, qn_classical (n + 1), qn_classical n]
      omega

/-! ## 6. Exact baseline rationals and relocation lemmas -/

theorem baseline_norm_split : (50 / 7 : Rat) * (50 / 7) + (15 / 7) * (15 / 7) = 2725 / 49 := by decide +kernel
theorem baseline_radicand : (2725 : Nat) = 25 * 109 := by decide
theorem baseline_diagonal : -((-2 : Rat) + (-36 / 7)) = 50 / 7 := by decide +kernel
theorem baseline_total_commutator : (15 / 7 : Rat) + (-2) + (-36 / 7) = -5 := by decide +kernel
theorem baseline_depth3 : (36 / 7 : Rat) * (36 / 7) = 1296 / 49 := by decide +kernel
theorem baseline_square_gap : (2725 / 49 : Rat) - 1296 / 49 = 1429 / 49 := by decide +kernel
theorem baseline_wall_above_floor : (7457 / 1000 : Rat) * (7457 / 1000) < 2725 / 49 := by decide +kernel

theorem slack_conserved (Q b Δ : Int) : (b + Δ) - (Q + Δ) = b - Q := by omega
theorem admissible_preserved (Q b Δ : Int) (h : Q ≤ b) : Q + Δ ≤ b + Δ := by omega
theorem truncation_equiv (Q b Δ bmax : Int) : b + Δ ≤ bmax ↔ Q + Δ ≤ bmax - (b - Q) := by omega
theorem ir_frozen_at_top (b bmax Δ : Int) (htop : b = bmax) (hΔ : 3 ≤ Δ) : bmax < b + Δ := by omega
theorem clock_total_is_ceiling (h T Q : Int) (hT : T = Q + h) (hh : 0 ≤ h) : Q ≤ T := by omega

end W42Inv2
