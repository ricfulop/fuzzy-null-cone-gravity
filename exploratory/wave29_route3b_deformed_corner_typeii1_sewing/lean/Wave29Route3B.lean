/-!
# W29-R3B formal core (Lean 4.36.0, pure `Init`)

Finite-model statements behind the Route III-B verdict. Scope: finite matrices, finite fusion-path
counts and rational arithmetic. Nothing here proves four-dimensional quantum-gravitational
consistency.

1. Trace no-go: in any ring with a cyclic additive trace, the compressed boost relations force
   `tr(l * d) = tr(b * b) + tr(l * l)`; with Hilbert-Schmidt signs the defect `d` cannot vanish.
2. Thermal floor (detailed balance): weights `x^H` on a graded reservoir give
   `sum x^H r_H <= x^D sum x^H g_H` whenever depth-`D` states inject into level `H - D`; the
   Prop 3 probe defect in a geometric KMS state is then pinned above `7.457`.
3. Temperley-Lieb sewing Gram on six points: a ghost at `delta = 6/5`, positive definite at
   `delta = 2`, rank one at `delta = 1`.
4. SU(2)_k fusion paths: Ising counts, exact gluing (subdivision invariance), classical channel-cutoff
   loss, and strict internal-interface gain for bounded clock charges.
5. Wave 12 IR lock: scaling covariance, solvability for every level after removing Lambda, and
   the DEB pixel calibration being area independent.
-/

namespace W29R3B

open Lean.Grind

/-! ## 1. Trace no-go for finite-trace compressions of the boost algebra -/

theorem trace_nogo_identity {R S : Type} [Ring R] [CommRing S]
    (tr : R → S) (tr_add : ∀ x y, tr (x + y) = tr x + tr y)
    (tr_neg : ∀ x, tr (-x) = - tr x)
    (tr_cyc : ∀ x y, tr (x * y) = tr (y * x))
    (l a b d : R) (h1 : l * a - a * l = b) (h2 : a * b - b * a = -l + d) :
    tr (l * d) = tr (b * b) + tr (l * l) := by
  have hd : d = a * b - b * a + l := by grind
  have e1 : tr (l * d) = tr (l * (a * b)) - tr (l * (b * a)) + tr (l * l) := by
    rw [hd]
    have : l * (a * b - b * a + l) = l * (a * b) + (-(l * (b * a))) + l * l := by grind
    rw [this, tr_add, tr_add, tr_neg]
    grind
  have e2 : tr (l * (b * a)) = tr (a * l * b) := by
    rw [tr_cyc, show b * a * l = b * (a * l) by grind, tr_cyc]
  have e3 : tr ((l * a - a * l) * b) = tr (l * (a * b)) - tr (a * l * b) := by
    have : (l * a - a * l) * b = l * (a * b) + (-(a * l * b)) := by grind
    rw [this, tr_add, tr_neg]
    grind
  rw [h1] at e3
  grind

theorem trace_nogo_defect_ne_zero {R S : Type} [Ring R] [CommRing S]
    [LE S] [LT S] [Std.LawfulOrderLT S] [Std.IsLinearOrder S] [OrderedRing S]
    (tr : R → S) (tr_add : ∀ x y, tr (x + y) = tr x + tr y)
    (tr_neg : ∀ x, tr (-x) = - tr x)
    (tr_cyc : ∀ x y, tr (x * y) = tr (y * x))
    (tr_zero : tr 0 = 0)
    (l a b d : R) (h1 : l * a - a * l = b) (h2 : a * b - b * a = -l + d)
    (hb : tr (b * b) ≤ 0) (hl : tr (l * l) < 0) : d ≠ 0 := by
  intro hd0
  have key := trace_nogo_identity tr tr_add tr_neg tr_cyc l a b d h1 h2
  rw [hd0, show l * (0 : R) = 0 by grind, tr_zero] at key
  grind

/-- Hilbert-Schmidt step: if `|<l, d>| >= ||l||^2 > 0` and Cauchy-Schwarz holds, then
    `||d||^2 >= ||l||^2`. -/
theorem hs_defect_lower_bound (x nl nd : Rat) (hnl : 0 < nl) (hx : nl ≤ x)
    (hcs : x * x ≤ nl * nd) : nl ≤ nd := by
  have hx0 : 0 ≤ x := by grind
  have hsq : nl * nl ≤ x * x := by
    have h1 := Rat.mul_le_mul_of_nonneg_left hx (by grind : (0 : Rat) ≤ nl)
    have h2 := Rat.mul_le_mul_of_nonneg_left hx hx0
    grind
  apply Classical.byContradiction
  intro hn
  have hlt : nd < nl := by grind
  have := Rat.mul_lt_mul_of_pos_left hlt hnl
  grind

/-! ## 2. Thermal floor: detailed balance pins the clock to its floor -/

def rpow (x : Rat) : Nat → Rat
  | 0 => 1
  | n + 1 => rpow x n * x

theorem rpow_add (x : Rat) (n m : Nat) : rpow x (n + m) = rpow x n * rpow x m := by
  induction m with
  | zero => simp [rpow]
  | succ m ih =>
    show rpow x (n + m) * x = rpow x n * (rpow x m * x)
    rw [ih]; grind

theorem rpow_nonneg (x : Rat) (hx : 0 ≤ x) (n : Nat) : 0 ≤ rpow x n := by
  induction n with
  | zero => show (0 : Rat) ≤ 1; grind
  | succ n ih => exact Rat.mul_nonneg ih hx

/-- `wsum x f N = sum_{n < N} x^n f(n)` (the KMS weight of a graded count). -/
def wsum (x : Rat) (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n + 1 => wsum x f n + rpow x n * f n

theorem wsum_zero_below (x : Rat) (r : Nat → Rat) (D : Nat) (hlow : ∀ n, n < D → r n = 0) :
    ∀ N, N ≤ D → wsum x r N = 0 := by
  intro N
  induction N with
  | zero => intro _; rfl
  | succ N ih =>
    intro hN
    show wsum x r N + rpow x N * r N = 0
    rw [ih (by omega), hlow N (by omega)]
    grind

/-- Detailed balance: if the states of depth at least `D` at level `n + D` inject into level `n`
    (`r (n + D) <= g n`) and there are none below level `D`, their KMS weight is at most
    `x^D` times the total weight. -/
theorem floor_bound (x : Rat) (hx : 0 ≤ x) (D : Nat) (g r : Nat → Rat)
    (hr : ∀ n, r (n + D) ≤ g n) (hlow : ∀ n, n < D → r n = 0) :
    ∀ M, wsum x r (M + D) ≤ rpow x D * wsum x g M := by
  intro M
  induction M with
  | zero =>
    rw [Nat.zero_add, wsum_zero_below x r D hlow D (Nat.le_refl D)]
    show (0 : Rat) ≤ rpow x D * 0
    grind
  | succ M ih =>
    have hstep : wsum x r (M + 1 + D) = wsum x r (M + D) + rpow x (M + D) * r (M + D) := by
      rw [show M + 1 + D = (M + D) + 1 by omega]; rfl
    have hg : wsum x g (M + 1) = wsum x g M + rpow x M * g M := rfl
    have hpow : rpow x (M + D) = rpow x D * rpow x M := by
      rw [show M + D = D + M by omega, rpow_add]
    have hp : 0 ≤ rpow x (M + D) := rpow_nonneg x hx (M + D)
    have hterm : rpow x (M + D) * r (M + D) ≤ rpow x (M + D) * g M :=
      Rat.mul_le_mul_of_nonneg_left (hr M) hp
    rw [hstep, hg]
    grind

/-- Probe corollary. Clock-depth probabilities `p0..p3, p4` (the last for depth >= 4) of the
    geometric KMS state obey `p3 + p4 <= x^3` (floor bound), and the exact fibre defects are
    `d(0) = d(1) = d(2) = 2725/49`, `d(3)^2 = 1296/49`, `d(>=4) = 0`. With `x = e^(-2 pi) <= 1/535`
    the defect satisfies `||D psi||^2 >= (2725/49)(1 - x^3) > 7.457^2`. -/
theorem probe_pinned (x p0 p1 p2 p3 p4 : Rat) (hx0 : 0 ≤ x) (hx : x ≤ 1 / 535)
    (_h0 : 0 ≤ p0) (_h1 : 0 ≤ p1) (_h2 : 0 ≤ p2) (h3 : 0 ≤ p3) (_h4 : 0 ≤ p4)
    (hsum : p0 + p1 + p2 + p3 + p4 = 1) (htail : p3 + p4 ≤ rpow x 3) :
    (2725 / 49 : Rat) * (1 - rpow (1 / 535) 3) ≤ (p0 + p1 + p2) * (2725 / 49) + p3 * (1296 / 49) ∧
    (7457 / 1000 : Rat) * (7457 / 1000) < (p0 + p1 + p2) * (2725 / 49) + p3 * (1296 / 49) := by
  have hx3 : rpow x 3 ≤ rpow (1 / 535) 3 := by
    show rpow x 0 * x * x * x ≤ rpow (1 / 535) 0 * (1 / 535) * (1 / 535) * (1 / 535)
    simp only [rpow]
    have a1 := Rat.mul_le_mul_of_nonneg_left hx hx0
    have a2 := Rat.mul_le_mul_of_nonneg_left hx (Rat.mul_nonneg hx0 hx0)
    grind
  have hnum : (7457 / 1000 : Rat) * (7457 / 1000) < (2725 / 49 : Rat) * (1 - rpow (1 / 535) 3) := by
    decide +kernel
  constructor <;> grind

/-! ## 3. Temperley-Lieb sewing Gram on six points (five link states) -/

/-- Loop numbers between the five non-crossing pairings of six points. -/
def loops6 : List (List Nat) :=
  [[3, 2, 2, 1, 2], [2, 3, 1, 2, 1], [2, 1, 3, 2, 1], [1, 2, 2, 3, 2], [2, 1, 1, 2, 3]]

def qpow (d : Rat) : Nat → Rat
  | 0 => 1
  | n + 1 => qpow d n * d

def gram6 (d : Rat) : List (List Rat) := loops6.map (fun row => row.map (qpow d))

def dotR : List Rat → List Rat → Rat
  | a :: as, b :: bs => a * b + dotR as bs
  | _, _ => 0

def quadForm (g : List (List Rat)) (v : List Rat) : Rat :=
  dotR v (g.map (fun row => dotR row v))

/-- A negative-norm sewing state (ghost) off the Jones values: delta = 6/5. -/
theorem tl_ghost_at_six_fifths :
    quadForm (gram6 (6 / 5)) [-3, 2, 2, -3, 2] = -36 / 25 := by decide +kernel

/-- Positive definiteness at the classical value delta = 2 via an exact LDL^T certificate
    with pivots 8, 6, 6, 9/2, 4. -/
def ldlL : List (List Rat) :=
  [[1, 0, 0, 0, 0], [1/2, 1, 0, 0, 0], [1/2, 0, 1, 0, 0], [1/4, 1/2, 1/2, 1, 0], [1/2, 0, 0, 2/3, 1]]
def ldlD : List Rat := [8, 6, 6, 9/2, 4]

def ldlProduct : List (List Rat) :=
  (List.range 5).map (fun i => (List.range 5).map (fun j =>
    ((List.range 5).map (fun t =>
      ((ldlL.getD i []).getD t 0) * (ldlD.getD t 0) * ((ldlL.getD j []).getD t 0))).foldl (· + ·) 0))

theorem tl_gram_two_ldl : ldlProduct = gram6 2 := by decide +kernel

theorem tl_gram_two_pivots_positive : ldlD.all (fun p => decide (0 < p)) = true := by decide +kernel

theorem sq_nonneg_rat (s : Rat) : 0 ≤ s * s := by
  rcases (Rat.le_total : (0 : Rat) ≤ s ∨ s ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -s := by grind
    have := Rat.mul_nonneg h' h'
    grind

/-- At delta = 1 (k = 1) every loop weight is one, so the Gram is the rank-one form (sum v)^2. -/
theorem tl_gram_one_rank_one (v0 v1 v2 v3 v4 : Rat) :
    quadForm (gram6 1) [v0, v1, v2, v3, v4] = (v0 + v1 + v2 + v3 + v4) * (v0 + v1 + v2 + v3 + v4) ∧
    0 ≤ quadForm (gram6 1) [v0, v1, v2, v3, v4] := by
  have h : quadForm (gram6 1) [v0, v1, v2, v3, v4] =
      (v0 + v1 + v2 + v3 + v4) * (v0 + v1 + v2 + v3 + v4) := by
    simp only [quadForm, gram6, loops6, List.map, qpow, dotR]
    grind
  exact ⟨h, by rw [h]; exact sq_nonneg_rat _⟩

/-! ## 4. Fusion paths, exact gluing and internal-interface entropy -/

/-- One spin-1/2 fusion step on the A_(k+1) Dynkin diagram (labels are twice the spin). -/
def stepK (k : Nat) (v : List Nat) : List Nat :=
  (List.range (k + 1)).map (fun x =>
    (if x = 0 then 0 else v.getD (x - 1) 0) + (if x + 1 ≤ k then v.getD (x + 1) 0 else 0))

def pathsK (k : Nat) : Nat → List Nat
  | 0 => (List.range (k + 1)).map (fun x => if x = 0 then 1 else 0)
  | n + 1 => stepK k (pathsK k n)

/-- SU(2)_k singlet count (Verlinde number) of `n` spin-1/2 punctures. -/
def verl (k n : Nat) : Nat := (pathsK k n).getD 0 0

/-- Gluing two corners across one interface: sum over the interface channel. -/
def glued (k n1 n2 : Nat) : Nat :=
  ((pathsK k n1).zip (pathsK k n2)).foldl (fun acc p => acc + p.1 * p.2) 0

/-- Gluing with the interface channel capped at `cap` (classical SU(2) with a spin cutoff). -/
def gluedCap (k n1 n2 cap : Nat) : Nat :=
  ((List.range (k + 1)).map (fun x =>
    if x ≤ cap then (pathsK k n1).getD x 0 * (pathsK k n2).getD x 0 else 0)).foldl (· + ·) 0

theorem ising_counts :
    (List.range 12).all (fun m => verl 2 (2 * (m + 1)) == 2 ^ m) = true := by decide +kernel

theorem uq_gluing_exact_k2 :
    (List.range 11).all (fun a => (List.range 11).all (fun b => glued 2 a b == verl 2 (a + b))) = true := by
  decide +kernel

theorem uq_gluing_exact_k3 :
    (List.range 11).all (fun a => (List.range 11).all (fun b => glued 3 a b == verl 3 (a + b))) = true := by
  decide +kernel

theorem uq_gluing_exact_k4 :
    (List.range 11).all (fun a => (List.range 11).all (fun b => glued 4 a b == verl 4 (a + b))) = true := by
  decide +kernel

/-- Classical SU(2) (no truncation for 20 punctures, k = 40) with the interface channel capped at
    spin 2: the glued count drops below the single-corner Catalan count C_10 = 16796. -/
theorem classical_cutoff_loses_states : gluedCap 40 10 10 4 < verl 40 20 ∧ verl 40 20 = 16796 := by
  decide +kernel

/-- Bounded clock charges glued by matching keep one free label per internal cell, so the glued
    count strictly exceeds the single-corner count. -/
theorem matching_adds_internal_entropy (single d m : Nat) (hs : 0 < single) (hd : 2 ≤ d) (hm : 1 ≤ m) :
    single < single * d ^ m := by
  have h : d ^ 0 < d ^ m := Nat.pow_lt_pow_right (by omega) (by omega)
  have h1 : 1 < d ^ m := by simpa using h
  calc single = single * 1 := (Nat.mul_one single).symm
    _ < single * d ^ m := Nat.mul_lt_mul_of_pos_left h1 hs

/-! ## 5. Wave 12 IR lock: a re-encoding of the input horizon area -/

/-- Scaling covariance: `k(s Lambda) * s = k(Lambda)` for `k(Lambda) = 3 p / (gamma Lambda)`. -/
theorem lock_scaling (p g L s : Rat) (hg : 0 < g) (hL : 0 < L) (hs : 0 < s) :
    3 * p / (g * (s * L)) * s = 3 * p / (g * L) := by
  have h1 : g ≠ 0 := by grind
  have h2 : L ≠ 0 := by grind
  have h3 : s ≠ 0 := by grind
  grind

/-- Removing Lambda leaves every level solvable: for each k > 0 some Lambda > 0 satisfies the lock. -/
theorem lock_solvable_for_every_level (p g k : Rat) (hp : 0 < p) (hg : 0 < g) (hk : 0 < k) :
    ∃ L : Rat, 0 < L ∧ L * g * k = 3 * p := by
  have hgk : 0 < g * k := Rat.mul_pos hg hk
  have hne : g * k ≠ 0 := by grind
  have hprod : g * k * (3 * p / (g * k)) = 3 * p := by grind
  refine ⟨3 * p / (g * k), ?_, ?_⟩
  · apply Classical.byContradiction
    intro hn
    have hle : 3 * p / (g * k) ≤ 0 := by grind
    have := Rat.mul_le_mul_of_nonneg_left hle (by grind : (0 : Rat) ≤ g * k)
    grind
  · grind

/-- No selection: two different inputs give two different locked levels, both consistent. -/
theorem lock_no_selection :
    (1 : Rat) * 1 * 3 = 3 * 1 ∧ (3 : Rat) * 1 * 1 = 3 * 1 ∧ (3 : Rat) ≠ 1 := by decide +kernel

/-- DEB saturation fixes the pixel area, not the horizon area: with `N = A / (4 l)` cells of entropy
    `l` each, `S = A / 4` for every `A`. -/
theorem deb_calibration_area_independent (l A : Rat) (hl : 0 < l) :
    A / (4 * l) * l = A / 4 := by
  have h : l ≠ 0 := by grind
  grind

end W29R3B
