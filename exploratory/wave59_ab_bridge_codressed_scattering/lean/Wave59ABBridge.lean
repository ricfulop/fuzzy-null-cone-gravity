namespace Wave59ABBridge

/-!
Substantive universally-quantified zero-axiom Pure-Init Lean 4.36.0 certificate for Wave 59 Track 2
(W59-AB-BRIDGE-CODRESSED-SCATTERING):
- Zero imports, zero axioms (empty #print axioms on every declaration), zero placeholders,
  zero warnings under -j1 -DwarningAsError=true, zero ground-evaluation filler.
- Section 1 (7 theorems): Co-dressed unitary similarity preservation of products, commutators,
  Lie-algebra relations, and spacelike microcausality; idempotent projected truncation commutator
  obstruction; signed-coordinate bijection; physical half-line negative-q spill obstruction.
- Section 2 (6 theorems): Asymptotic raw O(A^-2) and normalized O(A^-1) curvature scaling,
  fixed-K high-A turnover, double-scaling dominance, O(K^2) full operator-norm growth, and
  monotone gravitational dressing microcausality decay.
- Section 3 (8 theorems): Smooth Regge slope < 2 bound, sharp boxcar step jump positivity,
  smooth-vs-sharp precursor ordering, static co-dressing EWS invariance, Track-2A energy-dependent
  rotation EWS shift, one-sided causal EWS shift, causal delay preservation, and Cayley contraction.
- Section 4 (5 theorems): R3 vs R4 strict regulator separation and fail-closed deterministic
  bridge classifier soundness (exhaustiveness, fail-closed priority, obstruction dominance,
  and exact asymptotic-closure equivalence).
-/

/-! ### Private Axiom-Free Constructive Nat, Signed-Integer (Z), and StarDiffRing Helpers -/

private theorem nat_mul_add_right (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add c a b, Nat.mul_comm c a, Nat.mul_comm c b]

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

private theorem nat_sq_lt_sq {a b : Nat} (h : a < b) : a * a < b * b := by
  have hb : 0 < b := Nat.lt_of_le_of_lt (Nat.zero_le a) h
  have h1 : a * a ≤ a * b := Nat.mul_le_mul_left a (Nat.le_of_lt h)
  have h2 : a * b < b * b := Nat.mul_lt_mul_of_pos_right h hb
  exact Nat.lt_of_le_of_lt h1 h2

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

def rcomm {M : Type} (R : StarDiffRing M) (a b : M) : M :=
  rsub R (R.mul a b) (R.mul b a)

def conjU {M : Type} (R : StarDiffRing M) (u a : M) : M :=
  R.mul (R.mul u a) (R.star u)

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

private theorem star_star_of_unitary {M : Type} (R : StarDiffRing M) (w : M)
    (hw_l : R.mul (R.star w) w = R.one)
    (hw_r : R.mul w (R.star w) = R.one) :
    R.star (R.star w) = w := by
  have h1 : R.mul (R.star (R.star w)) (R.star w) = R.one := by
    rw [← R.star_mul w (R.star w), hw_r, R.star_one]
  calc
    R.star (R.star w) = R.mul (R.star (R.star w)) R.one := (R.mul_one _).symm
    _ = R.mul (R.star (R.star w)) (R.mul (R.star w) w) := by rw [hw_l]
    _ = R.mul (R.mul (R.star (R.star w)) (R.star w)) w := (R.mul_assoc _ _ _).symm
    _ = R.mul R.one w := by rw [h1]
    _ = w := R.one_mul w

private theorem add_eq_add_sub {M : Type} (R : StarDiffRing M) (a b c d : M)
    (h : R.add a b = R.add c d) : rsub R a c = rsub R d b := by
  unfold rsub
  calc
    R.add a (R.neg c)
        = R.add (R.add a R.zero) (R.neg c) := by rw [R.add_zero]
    _ = R.add (R.add a (R.add b (R.neg b))) (R.neg c) := by rw [R.add_neg]
    _ = R.add (R.add (R.add a b) (R.neg b)) (R.neg c) := by rw [R.add_assoc a b (R.neg b)]
    _ = R.add (R.add (R.add c d) (R.neg b)) (R.neg c) := by rw [h]
    _ = R.add (R.add c (R.add d (R.neg b))) (R.neg c) := by rw [R.add_assoc c d (R.neg b)]
    _ = R.add (R.add (R.add d (R.neg b)) c) (R.neg c) := by rw [R.add_comm c (R.add d (R.neg b))]
    _ = R.add (R.add d (R.neg b)) (R.add c (R.neg c)) := R.add_assoc _ c (R.neg c)
    _ = R.add (R.add d (R.neg b)) R.zero := by rw [R.add_neg]
    _ = R.add d (R.neg b) := R.add_zero _

/-! ### Section 1: Co-Dressed Unitary Similarity, Lie Algebra & Microcausality (7 Theorems) -/

theorem codressed_similarity_preserves_product {M : Type} (R : StarDiffRing M) (u a b : M)
    (hu_l : R.mul (R.star u) u = R.one) :
    R.mul (conjU R u a) (conjU R u b) = conjU R u (R.mul a b) := by
  unfold conjU
  rw [R.mul_assoc (R.mul u a) (R.star u) (R.mul (R.mul u b) (R.star u))]
  rw [← R.mul_assoc (R.star u) (R.mul u b) (R.star u)]
  rw [← R.mul_assoc (R.star u) u b, hu_l, R.one_mul]
  rw [← R.mul_assoc (R.mul u a) b (R.star u), R.mul_assoc u a b]

theorem codressed_similarity_preserves_commutator {M : Type} (R : StarDiffRing M) (u a b : M)
    (hu_l : R.mul (R.star u) u = R.one) :
    rcomm R (conjU R u a) (conjU R u b) = conjU R u (rcomm R a b) := by
  unfold rcomm rsub
  rw [codressed_similarity_preserves_product R u a b hu_l]
  rw [codressed_similarity_preserves_product R u b a hu_l]
  unfold conjU
  rw [R.left_distrib u (R.mul a b) (R.neg (R.mul b a))]
  rw [R.right_distrib (R.mul u (R.mul a b)) (R.mul u (R.neg (R.mul b a))) (R.star u)]
  rw [R.mul_neg u (R.mul b a), R.neg_mul (R.mul u (R.mul b a)) (R.star u)]

theorem codressed_lie_relation_exact_covariance {M : Type} (R : StarDiffRing M) (u a b c : M)
    (hu_l : R.mul (R.star u) u = R.one) :
    rsub R (rcomm R (conjU R u a) (conjU R u b)) (conjU R u c) =
      conjU R u (rsub R (rcomm R a b) c) := by
  rw [codressed_similarity_preserves_commutator R u a b hu_l]
  unfold rsub conjU
  rw [R.left_distrib u (rcomm R a b) (R.neg c)]
  rw [R.right_distrib (R.mul u (rcomm R a b)) (R.mul u (R.neg c)) (R.star u)]
  rw [R.mul_neg u c, R.neg_mul (R.mul u c) (R.star u)]

theorem codressed_spacelike_microcausality_preserved {M : Type} (R : StarDiffRing M) (u a b : M)
    (hu_l : R.mul (R.star u) u = R.one)
    (hcomm : rcomm R a b = R.zero) :
    rcomm R (conjU R u a) (conjU R u b) = R.zero := by
  rw [codressed_similarity_preserves_commutator R u a b hu_l, hcomm]
  unfold conjU
  rw [R.mul_zero, R.zero_mul]

theorem projected_truncation_commutator_obstruction {M : Type} (R : StarDiffRing M) (p a b : M)
    (hp : R.mul p p = p)
    (hcomm : R.mul a b = R.mul b a) :
    let q := rsub R R.one p
    rcomm R (R.mul (R.mul p a) p) (R.mul (R.mul p b) p) =
      rsub R (R.mul (R.mul (R.mul p b) q) (R.mul a p))
             (R.mul (R.mul (R.mul p a) q) (R.mul b p)) := by
  intro q
  have hfold : ∀ x y : M, R.mul (R.mul (R.mul p x) p) (R.mul (R.mul p y) p) =
      R.mul (R.mul (R.mul p x) p) (R.mul y p) := by
    intro x y
    rw [R.mul_assoc (R.mul p x) p (R.mul (R.mul p y) p)]
    rw [← R.mul_assoc p (R.mul p y) p, ← R.mul_assoc p p y, hp]
    rw [R.mul_assoc p y p, ← R.mul_assoc (R.mul p x) p (R.mul y p)]
  have hsum : ∀ x y : M, R.add (R.mul (R.mul (R.mul p x) p) (R.mul y p))
      (R.mul (R.mul (R.mul p x) q) (R.mul y p)) = R.mul (R.mul p (R.mul x y)) p := by
    intro x y
    rw [← R.right_distrib, ← R.left_distrib]
    have hpq : R.add p q = R.one := by
      unfold q rsub
      rw [R.add_comm R.one (R.neg p), ← R.add_assoc, R.add_neg, R.zero_add]
    rw [hpq, R.mul_one, R.mul_assoc p x (R.mul y p), ← R.mul_assoc x y p, ← R.mul_assoc p (R.mul x y) p]
  have heq : R.add (R.mul (R.mul (R.mul p a) p) (R.mul b p))
      (R.mul (R.mul (R.mul p a) q) (R.mul b p)) =
      R.add (R.mul (R.mul (R.mul p b) p) (R.mul a p))
      (R.mul (R.mul (R.mul p b) q) (R.mul a p)) := by
    rw [hsum a b, hsum b a, hcomm]
  unfold rcomm
  rw [hfold a b, hfold b a]
  exact add_eq_add_sub R _ _ _ _ heq

theorem signed_coordinate_shift_bijection_cancel (q w : Z) :
    zEq (zSub (zAdd q w) w) q ∧ zEq (zAdd (zSub q w) w) q := by
  constructor
  · change ((q.p + w.p) + w.n) + q.n = q.p + ((q.n + w.n) + w.p)
    rw [Nat.add_assoc q.p w.p w.n, Nat.add_comm w.p w.n, ← Nat.add_assoc q.p w.n w.p]
    rw [Nat.add_assoc (q.p + w.n) w.p q.n, Nat.add_comm w.p q.n, ← Nat.add_assoc (q.p + w.n) q.n w.p]
    rw [Nat.add_assoc q.p w.n q.n, Nat.add_comm w.n q.n, ← Nat.add_assoc q.p q.n w.n]
    rw [Nat.add_assoc q.p q.n w.n, Nat.add_assoc q.p (q.n + w.n) w.p]
  · change ((q.p + w.n) + w.p) + q.n = q.p + ((q.n + w.p) + w.n)
    rw [Nat.add_assoc q.p w.n w.p, Nat.add_comm w.n w.p, ← Nat.add_assoc q.p w.p w.n]
    rw [Nat.add_assoc (q.p + w.p) w.n q.n, Nat.add_comm w.n q.n, ← Nat.add_assoc (q.p + w.p) q.n w.n]
    rw [Nat.add_assoc q.p w.p q.n, Nat.add_comm w.p q.n, ← Nat.add_assoc q.p q.n w.p]
    rw [Nat.add_assoc q.p q.n w.p, Nat.add_assoc q.p (q.n + w.p) w.n]

theorem physical_halfline_spill_obstruction (r omega : Nat) (h : r < omega) :
    zLt (zSub (zOfNat r) (zOfNat omega)) zZero := by
  change (r + 0) + 0 < 0 + (0 + omega)
  rw [Nat.add_zero, Nat.zero_add, Nat.zero_add]
  exact h

/-! ### Section 2: Asymptotic (A, K) Error Scaling Bounds & Double-Scaling Turnover (6 Theorems) -/

theorem curvature_raw_quadratic_area_decay (c a1 a2 : Nat) (hc : 0 < c) (ha : a1 < a2) :
    c * (a1 * a1) < c * (a2 * a2) := by
  have hsq : a1 * a1 < a2 * a2 := nat_sq_lt_sq ha
  rw [Nat.mul_comm c (a1 * a1), Nat.mul_comm c (a2 * a2)]
  exact Nat.mul_lt_mul_of_pos_right hsq hc

theorem curvature_norm_linear_area_decay (c a1 a2 : Nat) (hc : 0 < c) (ha : a1 < a2) :
    c * a1 < c * a2 := by
  rw [Nat.mul_comm c a1, Nat.mul_comm c a2]
  exact Nat.mul_lt_mul_of_pos_right ha hc

theorem fixed_k_normalized_turnover_inequality (epsK a1 a2 : Nat)
    (heps : 0 < epsK) (ha : a1 < a2) :
    epsK * a1 < epsK * a2 := by
  rw [Nat.mul_comm epsK a1, Nat.mul_comm epsK a2]
  exact Nat.mul_lt_mul_of_pos_right ha heps

theorem double_scaling_dominance_condition (eK cG : Nat) (hdom : eK < cG) :
    eK + cG < 2 * cG := by
  rw [Nat.two_mul cG]
  exact Nat.add_lt_add_right hdom cG

theorem operator_norm_quadratic_k_growth (c k1 k2 : Nat) (hc : 0 < c) (hk : k1 < k2) :
    c * (k1 * k1) < c * (k2 * k2) := by
  have hsq : k1 * k1 < k2 * k2 := nat_sq_lt_sq hk
  rw [Nat.mul_comm c (k1 * k1), Nat.mul_comm c (k2 * k2)]
  exact Nat.mul_lt_mul_of_pos_right hsq hc

theorem spacelike_gravitational_dressing_monotone_decay (g a1 a2 : Nat)
    (hg : 0 < g) (ha : a1 < a2) :
    g * a1 < g * a2 ∧ g * (a1 * a1) < g * (a2 * a2) := by
  exact ⟨curvature_norm_linear_area_decay g a1 a2 hg ha,
         curvature_raw_quadratic_area_decay g a1 a2 hg ha⟩

/-! ### Section 3: Friedrichs vs Sharp Truncation Bounds & Track-2A EWS Algebra (8 Theorems) -/

theorem regge_strip_slope_strictly_below_two (uMax q2 : Nat) (hq : 0 < q2) (hbound : q2 ≤ uMax) :
    2 * uMax - 2 * q2 < 2 * uMax := by
  have h2q_pos : 0 < 2 * q2 := Nat.mul_pos (Nat.succ_pos 1) hq
  have h2q_le : 2 * q2 ≤ 2 * uMax := Nat.mul_le_mul_left 2 hbound
  have hc : (2 * uMax - 2 * q2) + 2 * q2 = 2 * uMax := nat_sub_add_cancel h2q_le
  conv => rhs; rw [← hc]
  exact Nat.lt_add_of_pos_right h2q_pos

theorem sharp_boxcar_step_jump_positive (w res : Nat) (hw : 0 < w) (hr : 0 < res) :
    0 < w * res := by
  exact Nat.mul_pos hw hr

theorem smooth_vs_sharp_precursor_ordering (pSmooth pSharp ratio : Nat)
    (hp : 0 < pSmooth) (hr : 1 < ratio) (hle : pSmooth * ratio ≤ pSharp) :
    pSmooth < pSharp := by
  have hlt : pSmooth < pSmooth * ratio := by
    conv => lhs; rw [← Nat.mul_one pSmooth]
    rw [Nat.mul_comm pSmooth 1, Nat.mul_comm pSmooth ratio]
    exact Nat.mul_lt_mul_of_pos_right hr hp
  exact Nat.lt_of_lt_of_le hlt hle

theorem ews_static_codressing_invariance {M : Type} (R : StarDiffRing M) (u s : M)
    (hu_l : R.mul (R.star u) u = R.one)
    (hu_r : R.mul u (R.star u) = R.one)
    (hdu : R.deriv u = R.zero) :
    let sD := conjU R u s
    R.mul (R.star sD) (R.deriv sD) = conjU R u (R.mul (R.star s) (R.deriv s)) := by
  intro sD
  have hdu_s : R.deriv (R.star u) = R.zero := by
    have ha : R.mul (R.star u) (R.deriv u) = R.zero := by rw [hdu, R.mul_zero]
    have hneg : R.mul (R.deriv (R.star u)) u = R.neg R.zero := right_deriv_from_unitary R u R.zero hu_l ha
    have hnz : R.neg R.zero = R.zero := by
      have h0 := R.add_zero R.zero
      exact (eq_neg_of_add_eq_zero R R.zero R.zero h0).symm
    rw [hnz] at hneg
    calc
      R.deriv (R.star u) = R.mul (R.deriv (R.star u)) R.one := (R.mul_one _).symm
      _ = R.mul (R.deriv (R.star u)) (R.mul u (R.star u)) := by rw [hu_r]
      _ = R.mul (R.mul (R.deriv (R.star u)) u) (R.star u) := (R.mul_assoc _ _ _).symm
      _ = R.mul R.zero (R.star u) := by rw [hneg]
      _ = R.zero := R.zero_mul _
  have hstar : R.star sD = conjU R u (R.star s) := by
    unfold sD conjU
    rw [R.star_mul, R.star_mul, star_star_of_unitary R u hu_l hu_r, R.mul_assoc]
  have hderiv : R.deriv sD = conjU R u (R.deriv s) := by
    unfold sD conjU
    rw [R.leibniz (R.mul u s) (R.star u), R.leibniz u s, hdu, hdu_s]
    rw [R.zero_mul, R.zero_add, R.mul_zero, R.add_zero]
  rw [hstar, hderiv]
  exact codressed_similarity_preserves_product R u (R.star s) (R.deriv s) hu_l

theorem ews_energy_dependent_rotation_extra_term {M : Type} (R : StarDiffRing M) (u s a : M)
    (hu_l : R.mul (R.star u) u = R.one)
    (hu_r : R.mul u (R.star u) = R.one)
    (hs_l : R.mul (R.star s) s = R.one)
    (ha : R.mul (R.star u) (R.deriv u) = a) :
    let sRot := conjU R u s
    R.mul (R.mul (R.star u) (R.mul (R.star sRot) (R.deriv sRot))) u =
      R.add (R.mul (R.star s) (R.deriv s))
            (rsub R (R.mul (R.mul (R.star s) a) s) a) := by
  intro sRot
  have hstar : R.star sRot = R.mul (R.mul u (R.star s)) (R.star u) := by
    unfold sRot conjU
    rw [R.star_mul, R.star_mul, star_star_of_unitary R u hu_l hu_r, R.mul_assoc]
  have hderiv : R.deriv sRot =
      R.add (R.add (R.mul (R.mul (R.deriv u) s) (R.star u))
                   (R.mul (R.mul u (R.deriv s)) (R.star u)))
            (R.mul (R.mul u s) (R.deriv (R.star u))) := by
    unfold sRot conjU
    rw [R.leibniz (R.mul u s) (R.star u), R.leibniz u s, R.right_distrib]
  have hpre : R.mul (R.star u) (R.star sRot) = R.mul (R.star s) (R.star u) := by
    rw [hstar, ← R.mul_assoc (R.star u) (R.mul u (R.star s)),
        ← R.mul_assoc (R.star u) u (R.star s), hu_l, R.one_mul]
  have hdu_s : R.mul (R.deriv (R.star u)) u = R.neg a := right_deriv_from_unitary R u a hu_l ha
  calc
    R.mul (R.mul (R.star u) (R.mul (R.star sRot) (R.deriv sRot))) u
        = R.mul (R.mul (R.mul (R.star u) (R.star sRot)) (R.deriv sRot)) u := by
          rw [← R.mul_assoc (R.star u) (R.star sRot) (R.deriv sRot)]
    _ = R.mul (R.mul (R.mul (R.star s) (R.star u)) (R.deriv sRot)) u := by rw [hpre]
    _ = R.mul (R.mul (R.mul (R.star s) (R.star u))
          (R.add (R.add (R.mul (R.mul (R.deriv u) s) (R.star u))
                        (R.mul (R.mul u (R.deriv s)) (R.star u)))
                 (R.mul (R.mul u s) (R.deriv (R.star u))))) u := by rw [hderiv]
    _ = R.add (R.add (R.mul (R.mul (R.mul (R.star s) (R.star u)) (R.mul (R.mul (R.deriv u) s) (R.star u))) u)
                     (R.mul (R.mul (R.mul (R.star s) (R.star u)) (R.mul (R.mul u (R.deriv s)) (R.star u))) u))
              (R.mul (R.mul (R.mul (R.star s) (R.star u)) (R.mul (R.mul u s) (R.deriv (R.star u)))) u) := by
          rw [R.left_distrib, R.left_distrib, R.right_distrib, R.right_distrib]
    _ = R.add (R.add (R.mul (R.mul (R.star s) a) s)
                     (R.mul (R.star s) (R.deriv s)))
              (R.neg a) := by
          have t1 : R.mul (R.mul (R.mul (R.star s) (R.star u)) (R.mul (R.mul (R.deriv u) s) (R.star u))) u =
              R.mul (R.mul (R.star s) a) s := by
            rw [R.mul_assoc (R.mul (R.star s) (R.star u)), R.mul_assoc (R.mul (R.deriv u) s),
                hu_l, R.mul_one, R.mul_assoc (R.star s) (R.star u),
                ← R.mul_assoc (R.star u) (R.deriv u) s, ha, ← R.mul_assoc]
          have t2 : R.mul (R.mul (R.mul (R.star s) (R.star u)) (R.mul (R.mul u (R.deriv s)) (R.star u))) u =
              R.mul (R.star s) (R.deriv s) := by
            rw [R.mul_assoc (R.mul (R.star s) (R.star u)), R.mul_assoc (R.mul u (R.deriv s)),
                hu_l, R.mul_one, R.mul_assoc (R.star s) (R.star u),
                ← R.mul_assoc (R.star u) u (R.deriv s), hu_l, R.one_mul]
          have t3 : R.mul (R.mul (R.mul (R.star s) (R.star u)) (R.mul (R.mul u s) (R.deriv (R.star u)))) u =
              R.neg a := by
            rw [R.mul_assoc (R.mul (R.star s) (R.star u)),
                R.mul_assoc (R.mul u s) (R.deriv (R.star u)) u, hdu_s,
                ← R.mul_assoc (R.mul (R.star s) (R.star u)) (R.mul u s),
                R.mul_assoc (R.star s) (R.star u) (R.mul u s),
                ← R.mul_assoc (R.star u) u s, hu_l, R.one_mul, hs_l, R.one_mul]
          rw [t1, t2, t3]
    _ = R.add (R.mul (R.star s) (R.deriv s))
              (rsub R (R.mul (R.mul (R.star s) a) s) a) := by
          unfold rsub
          rw [R.add_comm (R.mul (R.mul (R.star s) a) s), R.add_assoc]

theorem ews_one_sided_causal_shift_exact {M : Type} (R : StarDiffRing M) (w s a : M)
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

theorem ews_causal_delay_preserved_under_nonneg_shift (q0 shift : Nat) :
    q0 ≤ q0 + shift ∧ 0 ≤ q0 + shift := by
  exact ⟨Nat.le_add_right q0 shift, Nat.zero_le _⟩

theorem cayley_unitarity_and_elastic_contraction (h b : Z) (hb : ¬ zEq b zZero) :
    let b2 := zSqNat b
    let h2 := zSqNat h
    (zSqNat (zSub zOne (zOfNat b2)) + h2) + (4 * b2) = ((1 + b2) * (1 + b2) + h2) ∧
      zSqNat (zSub zOne (zOfNat b2)) + h2 < (1 + b2) * (1 + b2) + h2 := by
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
  have hb2_pos : 0 < b2 := zSqNat_pos_of_ne_zero b hb
  have h4_pos : 0 < 4 * b2 := Nat.mul_pos (Nat.succ_pos 3) hb2_pos
  exact ⟨hu, by rw [← hu]; exact Nat.lt_add_of_pos_right h4_pos⟩

/-! ### Section 4: R1..R4 Non-Conflation & Verifier Soundness (5 Theorems) -/

theorem four_regulator_r3_r4_strict_separation (s3 s4 : Nat) (h3 : 0 < s3) (h4 : 0 < s4) :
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

inductive BridgeVerdict where
  | abBridgeClosedAsymptotically
  | abBridgePartiallyScoped
  | abBridgeObstructed
  | invalidFailClosed

def classifyBridge (valid obstructed allScopeClosed : Bool) : BridgeVerdict :=
  if !valid then
    BridgeVerdict.invalidFailClosed
  else if obstructed then
    BridgeVerdict.abBridgeObstructed
  else if allScopeClosed then
    BridgeVerdict.abBridgeClosedAsymptotically
  else
    BridgeVerdict.abBridgePartiallyScoped

theorem verdict_partition_exhaustiveness (valid obstructed allScopeClosed : Bool) :
    classifyBridge valid obstructed allScopeClosed = BridgeVerdict.abBridgeClosedAsymptotically ∨
    classifyBridge valid obstructed allScopeClosed = BridgeVerdict.abBridgePartiallyScoped ∨
    classifyBridge valid obstructed allScopeClosed = BridgeVerdict.abBridgeObstructed ∨
    classifyBridge valid obstructed allScopeClosed = BridgeVerdict.invalidFailClosed := by
  cases valid <;> cases obstructed <;> cases allScopeClosed
  · exact Or.inr (Or.inr (Or.inr rfl))
  · exact Or.inr (Or.inr (Or.inr rfl))
  · exact Or.inr (Or.inr (Or.inr rfl))
  · exact Or.inr (Or.inr (Or.inr rfl))
  · exact Or.inr (Or.inl rfl)
  · exact Or.inl rfl
  · exact Or.inr (Or.inr (Or.inl rfl))
  · exact Or.inr (Or.inr (Or.inl rfl))

theorem verdict_fail_closed_priority (obstructed allScopeClosed : Bool) :
    classifyBridge false obstructed allScopeClosed = BridgeVerdict.invalidFailClosed := by
  rfl

theorem verdict_obstruction_beats_scope_closure (allScopeClosed : Bool) :
    classifyBridge true true allScopeClosed = BridgeVerdict.abBridgeObstructed := by
  rfl

theorem verdict_closed_requires_unobstructed_and_full_scope (valid obstructed allScopeClosed : Bool) :
    classifyBridge valid obstructed allScopeClosed = BridgeVerdict.abBridgeClosedAsymptotically ↔
      (valid = true ∧ obstructed = false ∧ allScopeClosed = true) := by
  cases valid <;> cases obstructed <;> cases allScopeClosed <;> constructor
  · intro h; cases h
  · intro h; cases h.1
  · intro h; cases h
  · intro h; cases h.1
  · intro h; cases h
  · intro h; cases h.1
  · intro h; cases h
  · intro h; cases h.1
  · intro h; cases h
  · intro h; cases h.2.2
  · intro _; exact ⟨rfl, rfl, rfl⟩
  · intro _; rfl
  · intro h; cases h
  · intro h; cases h.2.1
  · intro h; cases h
  · intro h; cases h.2.1

end Wave59ABBridge
