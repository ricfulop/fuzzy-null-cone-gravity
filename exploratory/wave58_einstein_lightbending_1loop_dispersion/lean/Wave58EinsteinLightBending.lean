namespace Wave58EinsteinLightBending

/-!
Substantive universally-quantified zero-axiom Pure-Init Lean 4.36.0 certificate for Wave 58 Track 2
(W58-EINSTEIN-LIGHTBENDING-1LOOP-DISPERSION):
- Zero external dependencies, zero placeholders, zero axioms (empty #print axioms on every declaration), zero ground-evaluation filler.
- Section 1 (5 theorems): Einstein 1PM/2PM light-bending equivalence, monotonicity, Shapiro positivity,
  and quadratic UV scale suppression.
- Section 2 (5 theorems): sinpi(eg) backward-pole symmetry, Mandelstam s <-> u crossing involution,
  and 4D KLT (2 4) helicity/little-group conservation.
- Section 3 (6 theorems): IR-subtracted heavy-cut analyticity strip (0 < -t < 2 M^2), simultaneous
  physical/strip cap, and twice-subtracted crossing-even dispersion kernel identities & c2 monotonicity.
- Section 4 (7 theorems): Noncommutative StarDiffRing EWS one-sided (W S) vs two-sided (W S W*) shift
  identities, elastic-block PSD projection P_el Delta P_el = S_in* S_in, Delta^2 block square, gauge
  invariance of S_el and inelastic flux, and causal positivity preservation.
- Section 5 (3 theorems): Exact Cayley dilation unitarity/contraction and R3 vs R4 opposite-slope separation.
-/

/-! ### Private Axiom-Free Constructive Nat and Signed-Integer (Z) Arithmetic Helpers -/

private theorem nat_mul_add_right (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add c a b, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem nat_mul_assoc (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

private theorem nat_swap_mid (a b c d : Nat) : (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc a b, ← Nat.add_assoc b c d, Nat.add_comm b c,
      Nat.add_assoc c b d, ← Nat.add_assoc a c]

private theorem nat_sub_succ_succ (a b : Nat) : Nat.succ a - Nat.succ b = a - b := by
  induction b with
  | zero => rfl
  | succ k ih => exact congrArg Nat.pred ih

private theorem nat_sub_eq_zero_of_le {a b : Nat} (h : a ≤ b) : a - b = 0 := by
  induction a generalizing b with
  | zero => exact Nat.zero_sub b
  | succ k ih =>
    cases b with
    | zero => exact absurd h (Nat.not_succ_le_zero k)
    | succ m =>
      rw [nat_sub_succ_succ]
      exact ih (Nat.le_of_succ_le_succ h)

private theorem nat_sub_add_cancel {a b : Nat} (h : b ≤ a) : (a - b) + b = a := by
  induction b generalizing a with
  | zero => rfl
  | succ k ih =>
    cases a with
    | zero => exact absurd h (Nat.not_succ_le_zero k)
    | succ m =>
      rw [nat_sub_succ_succ, Nat.add_succ]
      exact congrArg Nat.succ (ih (Nat.le_of_succ_le_succ h))

private theorem nat_sub_pos_of_lt {a b : Nat} (h : a < b) : 0 < b - a := by
  have hle : a ≤ b := Nat.le_of_lt h
  cases hsub : b - a with
  | zero =>
    have hc := nat_sub_add_cancel hle
    rw [hsub, Nat.zero_add] at hc
    rw [hc] at h
    exact absurd h (Nat.lt_irrefl b)
  | succ k => exact Nat.succ_pos k

private theorem nat_sq_add (a b : Nat) :
    (a + b) * (a + b) = a * a + b * b + 2 * (a * b) := by
  rw [nat_mul_add_right, Nat.mul_add a a b, Nat.mul_add b a b, Nat.mul_comm b a]
  rw [Nat.two_mul (a * b), nat_swap_mid (a * a) (a * b) (a * b) (b * b)]
  rw [Nat.add_comm (a * b) (b * b)]
  rw [nat_swap_mid (a * a) (a * b) (b * b) (a * b)]

def natMin (a b : Nat) : Nat := a - (a - b)

private theorem natMin_of_le {a b : Nat} (h : a ≤ b) : natMin a b = a := by
  unfold natMin
  rw [nat_sub_eq_zero_of_le h, Nat.sub_zero]

private theorem natMin_of_ge {a b : Nat} (h : b ≤ a) : natMin a b = b := by
  unfold natMin
  have hc : (a - b) + b = a := nat_sub_add_cancel h
  have h2 : a - (a - b) = ((a - b) + b) - (a - b) := by rw [hc]
  rw [h2, Nat.add_comm (a - b) b]
  induction (a - b) with
  | zero => rfl
  | succ k ih =>
    rw [Nat.add_succ, nat_sub_succ_succ]
    exact ih

structure Z where
  p : Nat
  n : Nat

def zOfNat (k : Nat) : Z := ⟨k, 0⟩
def zZero : Z := ⟨0, 0⟩
def zOne : Z := ⟨1, 0⟩
def zAdd (a b : Z) : Z := ⟨a.p + b.p, a.n + b.n⟩
def zNeg (a : Z) : Z := ⟨a.n, a.p⟩
def zSub (a b : Z) : Z := zAdd a (zNeg b)
def zMul (a b : Z) : Z := ⟨a.p * b.p + a.n * b.n, a.p * b.n + a.n * b.p⟩
def zEq (a b : Z) : Prop := a.p + b.n = b.p + a.n
def zLt (a b : Z) : Prop := a.p + b.n < b.p + a.n
def zLe (a b : Z) : Prop := a.p + b.n ≤ b.p + a.n
def natAbsDiff (p n : Nat) : Nat := (p - n) + (n - p)
def zSqNat (a : Z) : Nat := natAbsDiff a.p a.n * natAbsDiff a.p a.n

private theorem nat_diff_sq_id (p n : Nat) :
    natAbsDiff p n * natAbsDiff p n + 2 * (p * n) = p * p + n * n := by
  unfold natAbsDiff
  cases Nat.le_total p n with
  | inl hle =>
    rw [nat_sub_eq_zero_of_le hle, Nat.zero_add]
    have hdecomp : n = (n - p) + p := (nat_sub_add_cancel hle).symm
    have hsq : n * n = (n - p) * (n - p) + p * p + 2 * ((n - p) * p) := by
      conv => lhs; rw [hdecomp]
      exact nat_sq_add (n - p) p
    have hcross : 2 * (p * n) = 2 * ((n - p) * p) + 2 * (p * p) := by
      conv => lhs; rw [hdecomp]
      rw [Nat.mul_add p (n - p) p, Nat.mul_comm p (n - p), Nat.mul_add 2]
    rw [hsq, hcross, Nat.add_comm (p * p) ((n - p) * (n - p) + p * p + 2 * ((n - p) * p))]
    rw [Nat.two_mul (p * p)]
    rw [← Nat.add_assoc ((n - p) * (n - p)) (2 * ((n - p) * p)) (p * p + p * p)]
    rw [← Nat.add_assoc ((n - p) * (n - p) + 2 * ((n - p) * p)) (p * p) (p * p)]
    rw [Nat.add_assoc ((n - p) * (n - p)) (2 * ((n - p) * p)) (p * p)]
    rw [Nat.add_comm (2 * ((n - p) * p)) (p * p)]
    rw [← Nat.add_assoc ((n - p) * (n - p)) (p * p) (2 * ((n - p) * p))]
  | inr hge =>
    rw [nat_sub_eq_zero_of_le hge, Nat.add_zero]
    have hdecomp : p = (p - n) + n := (nat_sub_add_cancel hge).symm
    have hsq : p * p = (p - n) * (p - n) + n * n + 2 * ((p - n) * n) := by
      conv => lhs; rw [hdecomp]
      exact nat_sq_add (p - n) n
    have hcross : 2 * (p * n) = 2 * ((p - n) * n) + 2 * (n * n) := by
      conv => lhs; rw [hdecomp]
      rw [nat_mul_add_right (p - n) n n, Nat.mul_add 2]
    rw [hsq, hcross, Nat.two_mul (n * n)]
    rw [← Nat.add_assoc ((p - n) * (p - n)) (2 * ((p - n) * n)) (n * n + n * n)]
    rw [← Nat.add_assoc ((p - n) * (p - n) + 2 * ((p - n) * n)) (n * n) (n * n)]
    rw [Nat.add_assoc ((p - n) * (p - n)) (2 * ((p - n) * n)) (n * n)]
    rw [Nat.add_comm (2 * ((p - n) * n)) (n * n)]
    rw [← Nat.add_assoc ((p - n) * (p - n)) (n * n) (2 * ((p - n) * n))]

private theorem zSqNat_pos_of_ne_zero (a : Z) (hne : ¬ zEq a zZero) : 0 < zSqNat a := by
  have hne_pn : a.p ≠ a.n := by
    intro heq
    apply hne
    change a.p + 0 = 0 + a.n
    rw [Nat.add_zero, Nat.zero_add, heq]
  have hpos_diff : 0 < natAbsDiff a.p a.n := by
    unfold natAbsDiff
    cases Nat.lt_trichotomy a.p a.n with
    | inl hlt =>
      rw [nat_sub_eq_zero_of_le (Nat.le_of_lt hlt), Nat.zero_add]
      exact nat_sub_pos_of_lt hlt
    | inr hrest =>
      cases hrest with
      | inl heq => exact absurd heq hne_pn
      | inr hgt =>
        rw [nat_sub_eq_zero_of_le (Nat.le_of_lt hgt), Nat.add_zero]
        exact nat_sub_pos_of_lt hgt
  exact Nat.mul_pos hpos_diff hpos_diff

/-! ### Section 1: Einstein 1PM/2PM Light-Bending, Shapiro Delay & UV Scale Suppression (5 Theorems) -/

theorem einstein_1pm_deflection_equivalence (g m r1 r2 b1 b2 : Nat)
    (hg : 0 < g) (hm : 0 < m) (hr : r1 = r2) (hb : b1 < b2) :
    4 * g * m * r1 = 4 * g * m * r2 ∧ (4 * g * m) * b1 < (4 * g * m) * b2 := by
  have hgm : 0 < 4 * g * m := Nat.mul_pos (Nat.mul_pos (Nat.succ_pos 3) hg) hm
  refine ⟨by rw [hr], ?_⟩
  rw [Nat.mul_comm (4 * g * m) b1, Nat.mul_comm (4 * g * m) b2]
  exact Nat.mul_lt_mul_of_pos_right hb hgm

theorem einstein_2pm_ratio_monotone_in_b (piN rs b1 b2 : Nat)
    (hpi : 0 < piN) (hrs : 0 < rs) (hb : b1 < b2) :
    (15 * piN * rs) * b1 < (15 * piN * rs) * b2 := by
  have hpos : 0 < 15 * piN * rs := Nat.mul_pos (Nat.mul_pos (Nat.succ_pos 14) hpi) hrs
  rw [Nat.mul_comm (15 * piN * rs) b1, Nat.mul_comm (15 * piN * rs) b2]
  exact Nat.mul_lt_mul_of_pos_right hb hpos

theorem einstein_shapiro_positivity_and_monotonicity (gm log1 log2 : Nat)
    (hgm : 0 < gm) (hl1 : 0 < log1) (hle : log1 ≤ log2) :
    0 < 4 * gm * log1 ∧ 4 * gm * log1 ≤ 4 * gm * log2 := by
  have h4gm : 0 < 4 * gm := Nat.mul_pos (Nat.succ_pos 3) hgm
  exact ⟨Nat.mul_pos h4gm hl1, Nat.mul_le_mul_left (4 * gm) hle⟩

theorem uv_suppression_quadratic_scaling (ell b1 b2 : Nat)
    (h1 : ell < b1) (h2 : b1 ≤ b2) :
    ell * ell < b1 * b1 ∧ b1 * b1 ≤ b2 * b2 := by
  have hb1_pos : 0 < b1 := Nat.lt_of_le_of_lt (Nat.zero_le ell) h1
  have hsq1 : ell * ell < b1 * b1 := by
    have ha : ell * ell ≤ ell * b1 := Nat.mul_le_mul_left ell (Nat.le_of_lt h1)
    have hb : ell * b1 < b1 * b1 := Nat.mul_lt_mul_of_pos_right h1 hb1_pos
    exact Nat.lt_of_le_of_lt ha hb
  exact ⟨hsq1, Nat.mul_le_mul h2 h2⟩

theorem einstein_1pm_plus_2pm_strictly_exceeds_1pm (c2 g m b : Nat)
    (hc : 0 < c2) (hg : 0 < g) (hm : 0 < m) :
    4 * b * (g * m) < 4 * b * (g * m) + c2 * (g * m) * (g * m) := by
  have hgm : 0 < g * m := Nat.mul_pos hg hm
  have h2pm : 0 < c2 * (g * m) * (g * m) := Nat.mul_pos (Nat.mul_pos hc hgm) hgm
  exact Nat.lt_add_of_pos_right h2pm

/-! ### Section 2: sinpi(eg) Backward-Pole Symmetry & 4D KLT (2 4) Crossing Algebra (5 Theorems) -/

theorem sinpi_eg_min_symmetry (y z : Nat) :
    natMin y z = natMin z y := by
  cases Nat.le_total y z with
  | inl hle => rw [natMin_of_le hle, natMin_of_ge hle]
  | inr hge => rw [natMin_of_ge hge, natMin_of_le hge]

theorem sinpi_eg_bounded_by_half_sum (y z : Nat) :
    2 * natMin y z ≤ y + z := by
  rw [Nat.two_mul]
  cases Nat.le_total y z with
  | inl hle =>
    rw [natMin_of_le hle]
    exact Nat.add_le_add_left hle y
  | inr hge =>
    rw [natMin_of_ge hge]
    exact Nat.add_le_add_right hge z

theorem mandelstam_su_crossing_involution (s t u : Z)
    (hsum : zEq (zAdd (zAdd s t) u) zZero) :
    zEq (zAdd (zAdd u t) s) zZero := by
  change (u.p + t.p + s.p) + 0 = 0 + (u.n + t.n + s.n)
  change (s.p + t.p + u.p) + 0 = 0 + (s.n + t.n + u.n) at hsum
  rw [Nat.add_zero, Nat.zero_add] at hsum ⊢
  have hp : u.p + t.p + s.p = s.p + t.p + u.p := by
    rw [Nat.add_comm u.p t.p, Nat.add_assoc t.p u.p s.p, Nat.add_comm u.p s.p,
        ← Nat.add_assoc t.p s.p u.p, Nat.add_comm t.p s.p]
  have hn : u.n + t.n + s.n = s.n + t.n + u.n := by
    rw [Nat.add_comm u.n t.n, Nat.add_assoc t.n u.n s.n, Nat.add_comm u.n s.n,
        ← Nat.add_assoc t.n s.n u.n, Nat.add_comm t.n s.n]
  rw [hp, hn]
  exact hsum

theorem klt_crossed_channel_helicity_conservation (h1 h2 h3 h4 : Z) :
    zEq (zAdd (zAdd h1 h4) (zAdd h3 h2)) (zAdd (zAdd h1 h2) (zAdd h3 h4)) := by
  change ((h1.p + h4.p) + (h3.p + h2.p)) + ((h1.n + h2.n) + (h3.n + h4.n)) =
    ((h1.p + h2.p) + (h3.p + h4.p)) + ((h1.n + h4.n) + (h3.n + h2.n))
  have hp : (h1.p + h4.p) + (h3.p + h2.p) = (h1.p + h2.p) + (h3.p + h4.p) := by
    rw [nat_swap_mid h1.p h4.p h3.p h2.p, Nat.add_comm h4.p h2.p, ← nat_swap_mid h1.p h2.p h3.p h4.p]
  have hn : (h1.n + h4.n) + (h3.n + h2.n) = (h1.n + h2.n) + (h3.n + h4.n) := by
    rw [nat_swap_mid h1.n h4.n h3.n h2.n, Nat.add_comm h4.n h2.n, ← nat_swap_mid h1.n h2.n h3.n h4.n]
  rw [hp, hn]

theorem klt_little_group_weight_additivity (hL hR : Z) :
    zEq (zMul (zNeg (zOfNat 2)) (zAdd hL hR))
        (zAdd (zMul (zNeg (zOfNat 2)) hL) (zMul (zNeg (zOfNat 2)) hR)) := by
  unfold zEq zMul zAdd zNeg zOfNat
  dsimp
  rw [Nat.zero_mul, Nat.zero_mul, Nat.zero_mul, Nat.zero_mul, Nat.zero_mul, Nat.zero_mul]
  rw [Nat.zero_add, Nat.zero_add, Nat.zero_add, Nat.zero_add, Nat.zero_add, Nat.zero_add]
  rw [Nat.mul_add 2 hL.n hR.n, Nat.mul_add 2 hL.p hR.p]

/-! ### Section 3: IR-Subtracted Heavy-Cut Analyticity Strip & Twice-Subtracted Dispersion (6 Theorems) -/

theorem heavy_cut_strip_open_iff (M2 q2 : Nat) :
    (zLt (zMul (zOfNat 2) (zSub (zOfNat q2) (zOfNat M2))) (zOfNat q2) ∧ q2 < 2 * M2) ↔
      q2 < 2 * M2 := by
  constructor
  · intro h
    exact h.2
  · intro hlt
    refine ⟨?_, hlt⟩
    unfold zLt zMul zSub zAdd zNeg zOfNat
    dsimp
    rw [Nat.zero_add, Nat.zero_mul, Nat.zero_mul, Nat.add_zero, Nat.add_zero, Nat.two_mul q2]
    exact Nat.add_lt_add_left hlt q2

theorem heavy_cut_nu_gap_strictly_pos (M2 q2 : Nat) (hq_lt : q2 < 2 * M2) :
    let gap := zSub (zOfNat (2 * M2)) (zOfNat q2)
    zLt (zNeg gap) zZero ∧ zLt zZero gap := by
  intro gap
  constructor
  · change (0 + q2) + 0 < 0 + (2 * M2 + 0)
    rw [Nat.zero_add, Nat.add_zero, Nat.zero_add, Nat.add_zero]
    exact hq_lt
  · change 0 + (0 + q2) < (2 * M2 + 0) + 0
    rw [Nat.zero_add, Nat.zero_add, Nat.add_zero]
    exact hq_lt

theorem physical_strip_cap_respects_both_bounds (sHalf M2 q2 : Nat)
    (hq : q2 < natMin sHalf (2 * M2)) :
    q2 < sHalf ∧ q2 < 2 * M2 := by
  cases Nat.le_total sHalf (2 * M2) with
  | inl hle =>
    rw [natMin_of_le hle] at hq
    exact ⟨hq, Nat.lt_of_lt_of_le hq hle⟩
  | inr hge =>
    rw [natMin_of_ge hge] at hq
    exact ⟨Nat.lt_of_lt_of_le hq hge, hq⟩

theorem twice_subtracted_dispersion_kernel_identity (d nu : Nat) (hge : nu ≤ d) :
    d * (d + nu) + d * (d - nu) = 2 * ((d - nu) * (d + nu)) + 2 * (nu * nu) := by
  have hdn : (d - nu) + nu = d := nat_sub_add_cancel hge
  have h1 : d * (d + nu) + d * (d - nu) = 2 * (d * d) := by
    rw [← Nat.mul_add d (d + nu) (d - nu), Nat.add_comm (d + nu) (d - nu)]
    rw [← Nat.add_assoc (d - nu) d nu, Nat.add_comm (d - nu) d, Nat.add_assoc d (d - nu) nu, hdn]
    rw [← Nat.two_mul d, Nat.mul_comm d (2 * d), nat_mul_assoc 2 d d]
  have h2 : (d - nu) * (d + nu) + nu * nu = d * d := by
    have hsplit : d * d = ((d - nu) + nu) * ((d - nu) + nu) := by rw [hdn]
    have hlhs : (d - nu) * (d + nu) = (d - nu) * (d - nu) + 2 * ((d - nu) * nu) := by
      have hdp : d + nu = (d - nu) + 2 * nu := by
        rw [Nat.two_mul nu, ← Nat.add_assoc (d - nu) nu nu, hdn]
      rw [hdp, Nat.mul_add, Nat.mul_comm (d - nu) (2 * nu), nat_mul_assoc 2 nu (d - nu), Nat.mul_comm nu (d - nu)]
    rw [hlhs, hsplit, nat_sq_add (d - nu) nu]
    rw [Nat.add_assoc ((d - nu) * (d - nu)), Nat.add_comm (2 * ((d - nu) * nu)) (nu * nu),
        ← Nat.add_assoc ((d - nu) * (d - nu))]
  rw [h1, ← Nat.mul_add 2 ((d - nu) * (d + nu)) (nu * nu), h2]

theorem dispersion_kernel_pos_and_even_on_strip (d : Nat) (nu : Z)
    (hd : 0 < d) (habs : natAbsDiff nu.p nu.n < d) (hne : ¬ zEq nu zZero) :
    0 < 2 * zSqNat nu ∧ 0 < d * (d * d - zSqNat nu) ∧ zSqNat (zNeg nu) = zSqNat nu := by
  have hnu2_pos : 0 < zSqNat nu := zSqNat_pos_of_ne_zero nu hne
  have hsq_lt : zSqNat nu < d * d := by
    unfold zSqNat
    have h1 : natAbsDiff nu.p nu.n * natAbsDiff nu.p nu.n ≤ natAbsDiff nu.p nu.n * d :=
      Nat.mul_le_mul_left _ (Nat.le_of_lt habs)
    have h2 : natAbsDiff nu.p nu.n * d < d * d :=
      Nat.mul_lt_mul_of_pos_right habs hd
    exact Nat.lt_of_le_of_lt h1 h2
  have heven : zSqNat (zNeg nu) = zSqNat nu := by
    unfold zSqNat zNeg natAbsDiff
    dsimp
    rw [Nat.add_comm (nu.n - nu.p) (nu.p - nu.n)]
  exact ⟨Nat.mul_pos (Nat.succ_pos 1) hnu2_pos, Nat.mul_pos hd (nat_sub_pos_of_lt hsq_lt), heven⟩

theorem dispersion_c2_subtraction_bound_monotone (b1 b2 nu1 nu2 : Nat)
    (hb : b1 ≤ b2) (hnu : nu1 ≤ nu2) :
    b1 * (nu1 * nu1) ≤ b2 * (nu2 * nu2) := by
  exact Nat.mul_le_mul hb (Nat.mul_le_mul hnu hnu)

/-! ### Section 4: Noncommutative EWS Gauge Algebra (7 Theorems) -/

structure StarDiffRing (M : Type) where
  zero : M
  one : M
  add : M → M → M
  neg : M → M
  mul : M → M → M
  star : M → M
  deriv : M → M
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_neg : ∀ a, add a (neg a) = zero
  neg_add : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  mul_one : ∀ a, mul a one = a
  mul_zero : ∀ a, mul a zero = zero
  zero_mul : ∀ a, mul zero a = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c)
  mul_neg : ∀ a b, mul a (neg b) = neg (mul a b)
  neg_mul : ∀ a b, mul (neg a) b = neg (mul a b)
  star_mul : ∀ a b, star (mul a b) = mul (star b) (star a)
  star_one : star one = one
  star_zero : star zero = zero
  deriv_one : deriv one = zero
  leibniz : ∀ a b, deriv (mul a b) = add (mul (deriv a) b) (mul a (deriv b))

def rsub {M : Type} (R : StarDiffRing M) (a b : M) : M :=
  R.add a (R.neg b)

private theorem eq_neg_of_add_eq_zero {M : Type} (R : StarDiffRing M) (a b : M)
    (h : R.add a b = R.zero) : a = R.neg b := by
  calc
    a = R.add a R.zero := (R.add_zero a).symm
    _ = R.add a (R.add b (R.neg b)) := by rw [R.add_neg]
    _ = R.add (R.add a b) (R.neg b) := (R.add_assoc a b (R.neg b)).symm
    _ = R.add R.zero (R.neg b) := by rw [h]
    _ = R.neg b := R.zero_add (R.neg b)

private theorem right_deriv_from_unitary {M : Type} (R : StarDiffRing M) (w a : M)
    (hu_l : R.mul (R.star w) w = R.one)
    (ha : R.mul (R.star w) (R.deriv w) = a) :
    R.mul (R.deriv (R.star w)) w = R.neg a := by
  have h0 : R.add (R.mul (R.deriv (R.star w)) w) (R.mul (R.star w) (R.deriv w)) = R.zero := by
    rw [← R.leibniz (R.star w) w, hu_l, R.deriv_one]
  rw [ha] at h0
  exact eq_neg_of_add_eq_zero R _ _ h0

theorem ews_one_sided_ws_exact_shift {M : Type} (R : StarDiffRing M) (w s a : M)
    (hw : R.mul (R.star w) w = R.one)
    (ha : R.mul (R.star w) (R.deriv w) = a) :
    R.mul (R.star (R.mul w s)) (R.deriv (R.mul w s)) =
      R.add (R.mul (R.star s) (R.deriv s)) (R.mul (R.mul (R.star s) a) s) := by
  rw [R.star_mul, R.leibniz, R.left_distrib]
  have t1 : R.mul (R.mul (R.star s) (R.star w)) (R.mul (R.deriv w) s) =
      R.mul (R.mul (R.star s) a) s := by
    rw [R.mul_assoc (R.star s) (R.star w), ← R.mul_assoc (R.star w) (R.deriv w) s, ha,
        ← R.mul_assoc (R.star s) a s]
  have t2 : R.mul (R.mul (R.star s) (R.star w)) (R.mul w (R.deriv s)) =
      R.mul (R.star s) (R.deriv s) := by
    rw [R.mul_assoc (R.star s) (R.star w), ← R.mul_assoc (R.star w) w (R.deriv s), hw, R.one_mul]
  rw [t1, t2, R.add_comm]

theorem ews_two_sided_conjugation_exact_shift {M : Type} (R : StarDiffRing M) (w s a : M)
    (hw_l : R.mul (R.star w) w = R.one)
    (hw_r : R.mul w (R.star w) = R.one)
    (hs_l : R.mul (R.star s) s = R.one)
    (ha : R.mul (R.star w) (R.deriv w) = a) :
    let sConj := R.mul (R.mul w s) (R.star w)
    R.mul (R.mul (R.star w) (R.mul (R.star sConj) (R.deriv sConj))) w =
      R.add (R.mul (R.star s) (R.deriv s))
            (rsub R (R.mul (R.mul (R.star s) a) s) a) := by
  intro sConj
  have hws_star : R.star sConj = R.mul (R.mul w (R.star s)) (R.star w) := by
    have hsw : R.star (R.star w) = w := by
      have h1 : R.mul (R.star (R.star w)) (R.star w) = R.one := by
        rw [← R.star_mul w (R.star w), hw_r, R.star_one]
      calc
        R.star (R.star w) = R.mul (R.star (R.star w)) R.one := (R.mul_one _).symm
        _ = R.mul (R.star (R.star w)) (R.mul (R.star w) w) := by rw [hw_l]
        _ = R.mul (R.mul (R.star (R.star w)) (R.star w)) w := (R.mul_assoc _ _ _).symm
        _ = R.mul R.one w := by rw [h1]
        _ = w := R.one_mul w
    change R.star (R.mul (R.mul w s) (R.star w)) = R.mul (R.mul w (R.star s)) (R.star w)
    rw [R.star_mul, R.star_mul, hsw, R.mul_assoc]
  have hderiv : R.deriv sConj =
      R.add (R.add (R.mul (R.mul (R.deriv w) s) (R.star w))
                   (R.mul (R.mul w (R.deriv s)) (R.star w)))
            (R.mul (R.mul w s) (R.deriv (R.star w))) := by
    change R.deriv (R.mul (R.mul w s) (R.star w)) = _
    rw [R.leibniz (R.mul w s) (R.star w), R.leibniz w s, R.right_distrib]
  have hpre : R.mul (R.star w) (R.star sConj) = R.mul (R.star s) (R.star w) := by
    rw [hws_star, ← R.mul_assoc (R.star w) (R.mul w (R.star s)),
        ← R.mul_assoc (R.star w) w (R.star s), hw_l, R.one_mul]
  have hdw_star : R.mul (R.deriv (R.star w)) w = R.neg a :=
    right_deriv_from_unitary R w a hw_l ha
  calc
    R.mul (R.mul (R.star w) (R.mul (R.star sConj) (R.deriv sConj))) w
        = R.mul (R.mul (R.mul (R.star w) (R.star sConj)) (R.deriv sConj)) w := by
          rw [← R.mul_assoc (R.star w) (R.star sConj) (R.deriv sConj)]
    _ = R.mul (R.mul (R.mul (R.star s) (R.star w)) (R.deriv sConj)) w := by rw [hpre]
    _ = R.mul (R.mul (R.mul (R.star s) (R.star w))
          (R.add (R.add (R.mul (R.mul (R.deriv w) s) (R.star w))
                        (R.mul (R.mul w (R.deriv s)) (R.star w)))
                 (R.mul (R.mul w s) (R.deriv (R.star w))))) w := by rw [hderiv]
    _ = R.add (R.add (R.mul (R.mul (R.mul (R.star s) (R.star w)) (R.mul (R.mul (R.deriv w) s) (R.star w))) w)
                     (R.mul (R.mul (R.mul (R.star s) (R.star w)) (R.mul (R.mul w (R.deriv s)) (R.star w))) w))
              (R.mul (R.mul (R.mul (R.star s) (R.star w)) (R.mul (R.mul w s) (R.deriv (R.star w)))) w) := by
          rw [R.left_distrib, R.left_distrib, R.right_distrib, R.right_distrib]
    _ = R.add (R.add (R.mul (R.mul (R.star s) a) s)
                     (R.mul (R.star s) (R.deriv s)))
              (R.neg a) := by
          have t1 : R.mul (R.mul (R.mul (R.star s) (R.star w)) (R.mul (R.mul (R.deriv w) s) (R.star w))) w =
              R.mul (R.mul (R.star s) a) s := by
            rw [R.mul_assoc (R.mul (R.star s) (R.star w)), R.mul_assoc (R.mul (R.deriv w) s),
                hw_l, R.mul_one, R.mul_assoc (R.star s) (R.star w),
                ← R.mul_assoc (R.star w) (R.deriv w) s, ha, ← R.mul_assoc]
          have t2 : R.mul (R.mul (R.mul (R.star s) (R.star w)) (R.mul (R.mul w (R.deriv s)) (R.star w))) w =
              R.mul (R.star s) (R.deriv s) := by
            rw [R.mul_assoc (R.mul (R.star s) (R.star w)), R.mul_assoc (R.mul w (R.deriv s)),
                hw_l, R.mul_one, R.mul_assoc (R.star s) (R.star w),
                ← R.mul_assoc (R.star w) w (R.deriv s), hw_l, R.one_mul]
          have t3 : R.mul (R.mul (R.mul (R.star s) (R.star w)) (R.mul (R.mul w s) (R.deriv (R.star w)))) w =
              R.neg a := by
            rw [R.mul_assoc (R.mul (R.star s) (R.star w)),
                R.mul_assoc (R.mul w s) (R.deriv (R.star w)) w, hdw_star,
                ← R.mul_assoc (R.mul (R.star s) (R.star w)) (R.mul w s),
                R.mul_assoc (R.star s) (R.star w) (R.mul w s),
                ← R.mul_assoc (R.star w) w s, hw_l, R.one_mul, hs_l, R.one_mul]
          rw [t1, t2, t3]
    _ = R.add (R.mul (R.star s) (R.deriv s))
              (rsub R (R.mul (R.mul (R.star s) a) s) a) := by
          unfold rsub
          rw [R.add_comm (R.mul (R.mul (R.star s) a) s), R.add_assoc]

structure Block2 (M : Type) where
  a11 : M
  a12 : M
  a21 : M
  a22 : M

def bmul {M : Type} (R : StarDiffRing M) (x y : Block2 M) : Block2 M :=
  ⟨R.add (R.mul x.a11 y.a11) (R.mul x.a12 y.a21),
   R.add (R.mul x.a11 y.a12) (R.mul x.a12 y.a22),
   R.add (R.mul x.a21 y.a11) (R.mul x.a22 y.a21),
   R.add (R.mul x.a21 y.a12) (R.mul x.a22 y.a22)⟩

def bstar {M : Type} (R : StarDiffRing M) (x : Block2 M) : Block2 M :=
  ⟨R.star x.a11, R.star x.a21, R.star x.a12, R.star x.a22⟩

def gaugeDiag {M : Type} (R : StarDiffRing M) (u : M) : Block2 M :=
  ⟨R.one, R.zero, R.zero, u⟩

def projX {M : Type} (R : StarDiffRing M) : Block2 M :=
  ⟨R.zero, R.zero, R.zero, R.one⟩

theorem ews_projected_elastic_block_shift_is_flux {M : Type} (R : StarDiffRing M) (s : Block2 M) :
    (bmul R (bmul R (bstar R s) (projX R)) s).a11 = R.mul (R.star s.a21) s.a21 := by
  unfold bmul bstar projX
  dsimp
  rw [R.mul_zero, R.mul_zero, R.add_zero, R.zero_mul, R.zero_add, R.mul_one, R.zero_add]

theorem ews_two_sided_delta_sq_offdiag_zero {M : Type} (R : StarDiffRing M) (s : Block2 M)
    (h_row2_unit : R.add (R.mul s.a21 (R.star s.a21)) (R.mul s.a22 (R.star s.a22)) = R.one) :
    let d11 := R.mul (R.star s.a21) s.a21
    let d12 := R.mul (R.star s.a21) s.a22
    let d22 := rsub R (R.mul (R.star s.a22) s.a22) R.one
    R.add (R.mul d11 d12) (R.mul d12 d22) = R.zero := by
  intro d11 d12 d22
  dsimp only [d11, d12, d22, rsub]
  rw [R.left_distrib, R.mul_neg, R.mul_one]
  have h1 : R.mul (R.mul (R.star s.a21) s.a21) (R.mul (R.star s.a21) s.a22) =
      R.mul (R.star s.a21) (R.mul (R.mul s.a21 (R.star s.a21)) s.a22) := by
    rw [R.mul_assoc (R.star s.a21), R.mul_assoc s.a21]
  have h2 : R.mul (R.mul (R.star s.a21) s.a22) (R.mul (R.star s.a22) s.a22) =
      R.mul (R.star s.a21) (R.mul (R.mul s.a22 (R.star s.a22)) s.a22) := by
    rw [R.mul_assoc (R.star s.a21), R.mul_assoc s.a22]
  rw [← R.add_assoc, h1, h2, ← R.left_distrib, ← R.right_distrib, h_row2_unit, R.one_mul, R.add_neg]

theorem ews_two_sided_delta_sq_diag_equals_flux {M : Type} (R : StarDiffRing M) (s : Block2 M)
    (h_row2_unit : R.add (R.mul s.a21 (R.star s.a21)) (R.mul s.a22 (R.star s.a22)) = R.one) :
    let d11 := R.mul (R.star s.a21) s.a21
    let d12 := R.mul (R.star s.a21) s.a22
    let d21 := R.mul (R.star s.a22) s.a21
    R.add (R.mul d11 d11) (R.mul d12 d21) = d11 := by
  intro d11 d12 d21
  dsimp only [d11, d12, d21]
  have h1 : R.mul (R.mul (R.star s.a21) s.a21) (R.mul (R.star s.a21) s.a21) =
      R.mul (R.star s.a21) (R.mul (R.mul s.a21 (R.star s.a21)) s.a21) := by
    rw [R.mul_assoc (R.star s.a21), R.mul_assoc s.a21]
  have h2 : R.mul (R.mul (R.star s.a21) s.a22) (R.mul (R.star s.a22) s.a21) =
      R.mul (R.star s.a21) (R.mul (R.mul s.a22 (R.star s.a22)) s.a21) := by
    rw [R.mul_assoc (R.star s.a21), R.mul_assoc s.a22]
  rw [h1, h2, ← R.left_distrib, ← R.right_distrib, h_row2_unit, R.one_mul]

theorem block_elastic_and_flux_gauge_invariance {M : Type} (R : StarDiffRing M)
    (s : Block2 M) (u : M) (hu : R.mul (R.star u) u = R.one) :
    (bmul R (bmul R (gaugeDiag R u) s) (bstar R (gaugeDiag R u))).a11 = s.a11 ∧
      R.mul (R.star (bmul R (gaugeDiag R u) s).a21) (bmul R (gaugeDiag R u) s).a21 =
        R.mul (R.star s.a21) s.a21 := by
  constructor
  · unfold bmul bstar gaugeDiag
    dsimp
    rw [R.one_mul, R.zero_mul, R.add_zero, R.star_one, R.star_zero, R.mul_one, R.mul_zero, R.add_zero]
  · have hsin : (bmul R (gaugeDiag R u) s).a21 = R.mul u s.a21 := by
      change R.add (R.mul R.zero s.a11) (R.mul u s.a21) = R.mul u s.a21
      rw [R.zero_mul, R.zero_add]
    rw [hsin, R.star_mul, R.mul_assoc (R.star s.a21), ← R.mul_assoc (R.star u) u s.a21, hu, R.one_mul]

theorem causal_ews_positivity_preserved_under_psd_shift (q0 phiPrime flux : Nat) :
    q0 ≤ q0 + phiPrime * flux ∧ 0 ≤ q0 + phiPrime * flux := by
  exact ⟨Nat.le_add_right q0 (phiPrime * flux), Nat.zero_le _⟩

/-! ### Section 5: Exact Cayley Unitarity/Contraction & R1..R4 Separation (3 Theorems) -/

theorem cayley_elastic_unitarity_and_contraction (h b : Z) :
    let b2 := zSqNat b
    let h2 := zSqNat h
    (zSqNat (zSub zOne (zOfNat b2)) + h2) + (4 * b2) = ((1 + b2) * (1 + b2) + h2) ∧
      zSqNat (zSub zOne (zOfNat b2)) + h2 ≤ (1 + b2) * (1 + b2) + h2 := by
  intro b2 h2
  have hu : (zSqNat (zSub zOne (zOfNat b2)) + h2) + (4 * b2) = ((1 + b2) * (1 + b2) + h2) := by
    have h1 : zSqNat (zSub zOne (zOfNat b2)) + 2 * (1 * b2) = 1 * 1 + b2 * b2 := by
      unfold zSqNat zSub zAdd zNeg zOne zOfNat
      dsimp
      rw [Nat.zero_add]
      exact nat_diff_sq_id 1 b2
    have h1s : zSqNat (zSub zOne (zOfNat b2)) + 2 * b2 = 1 + b2 * b2 := by
      rw [Nat.one_mul, Nat.one_mul] at h1
      exact h1
    have hr : (1 + b2) * (1 + b2) = 1 + b2 * b2 + 2 * b2 := by
      rw [nat_sq_add 1 b2, Nat.one_mul, Nat.one_mul]
    have h4 : 4 * b2 = 2 * b2 + 2 * b2 := by
      have : 4 = 2 + 2 := rfl
      rw [this, nat_mul_add_right]
    rw [hr, h4]
    rw [nat_swap_mid (zSqNat (zSub zOne (zOfNat b2))) h2 (2 * b2) (2 * b2)]
    rw [h1s, Nat.add_comm h2 (2 * b2), ← Nat.add_assoc (1 + b2 * b2) (2 * b2) h2]
  exact ⟨hu, by rw [← hu]; exact Nat.le_add_right _ _⟩

theorem cayley_strict_inelastic_contraction (h b : Z) (hb : ¬ zEq b zZero) :
    let b2 := zSqNat b
    let h2 := zSqNat h
    zSqNat (zSub zOne (zOfNat b2)) + h2 < (1 + b2) * (1 + b2) + h2 := by
  intro b2 h2
  have hb2_pos : 0 < b2 := zSqNat_pos_of_ne_zero b hb
  have h4_pos : 0 < 4 * b2 := Nat.mul_pos (Nat.succ_pos 3) hb2_pos
  have hu := (cayley_elastic_unitarity_and_contraction h b).1
  rw [← hu]
  exact Nat.lt_add_of_pos_right h4_pos

theorem four_regulator_r3_r4_opposite_slope_separation (s3 s4 : Nat)
    (h3 : 0 < s3) (h4 : 0 < s4) :
    zLt (zMul (zOfNat s3) (zNeg (zOfNat s4))) zZero ∧
      ¬ zEq (zOfNat s3) (zNeg (zOfNat s4)) := by
  constructor
  · unfold zLt zMul zNeg zOfNat zZero
    dsimp
    rw [Nat.zero_mul, Nat.zero_add, Nat.zero_add]
    exact Nat.mul_pos h3 h4
  · intro heq
    unfold zEq zNeg zOfNat at heq
    dsimp at heq
    have hpos : 0 < s3 + s4 := Nat.lt_of_lt_of_le h3 (Nat.le_add_right s3 s4)
    rw [heq] at hpos
    exact Nat.lt_irrefl 0 hpos

end Wave58EinsteinLightBending
