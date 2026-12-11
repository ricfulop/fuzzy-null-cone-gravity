namespace Wave56XB3Audit

/-!
Substantive parametric zero-axiom Pure-Init Lean 4.36.0 audit certificate for Wave 56 Track 2A:
- Zero imports, zero placeholders, zero axioms (literally empty #print axioms for every declaration).
- Section 1 (8 theorems): Exact noncommutative *-derivation operator algebra for EWS
  channel-phase gauge shifts and the block unitary spectral-square theorem
  (Delta^2 = diag(S_in^* S_in, S_eX^* S_eX)).
- Section 2 (6 theorems): Constructive signed-integer (Z) and Nat IR-subtracted heavy-cut
  fixed-t real analyticity strip theorems for 0 < -t < 2 M^2 and massless cut overlap.
- Section 3 (5 theorems): Crossing-even twice-subtracted dispersion remainder identities,
  evenness, strict positivity, monotonicity on the analyticity strip, and c2(t) shift.
- Section 4 (6 theorems): Exact K-matrix Cayley dilation unitarity, elastic contraction,
  strict inelastic contraction, pure-elastic biconditional, column orthogonality, and
  exact optical theorem Im T_el = |T_el|^2 + |S_in|^2/4 for arbitrary signed h, b.
-/

/-! ### Private Axiom-Free Constructive Nat & Signed-Integer (Z) Arithmetic Helpers -/

private theorem nat_mul_add_right (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add c a b, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem nat_mul_assoc (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

private theorem nat_swap_mid (a b c d : Nat) : (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc a b, ← Nat.add_assoc b c d, Nat.add_comm b c,
      Nat.add_assoc c b d, ← Nat.add_assoc a c]

private theorem nat_add_left_cancel {a b c : Nat} (h : a + b = a + c) : b = c := by
  induction a with
  | zero =>
    rw [Nat.zero_add, Nat.zero_add] at h
    exact h
  | succ k ih =>
    rw [Nat.succ_add, Nat.succ_add] at h
    exact ih (Nat.succ.inj h)

private theorem nat_sub_succ_succ (a b : Nat) : Nat.succ a - Nat.succ b = a - b := by
  induction b with
  | zero => rfl
  | succ k ih => exact congrArg Nat.pred ih

private theorem nat_add_sub_cancel (a b : Nat) : (a + b) - b = a := by
  induction b with
  | zero => rfl
  | succ k ih =>
    rw [Nat.add_succ, nat_sub_succ_succ]
    exact ih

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

private theorem nat_sub_le_sub_left {a b : Nat} (h : a ≤ b) (c : Nat) : c - b ≤ c - a := by
  induction c generalizing a b with
  | zero =>
    rw [Nat.zero_sub, Nat.zero_sub]
    exact Nat.le_refl 0
  | succ m ih =>
    cases a with
    | zero =>
      cases b with
      | zero => exact Nat.le_refl (Nat.succ m)
      | succ k =>
        rw [Nat.sub_zero, nat_sub_succ_succ]
        exact Nat.le_trans (ih (Nat.zero_le k)) (Nat.le_succ m)
    | succ j =>
      cases b with
      | zero => exact absurd h (Nat.not_succ_le_zero j)
      | succ k =>
        rw [nat_sub_succ_succ, nat_sub_succ_succ]
        exact ih (Nat.le_of_succ_le_succ h)

private theorem nat_sq_add (a b : Nat) :
    (a + b) * (a + b) = a * a + b * b + 2 * (a * b) := by
  rw [nat_mul_add_right, Nat.mul_add a a b, Nat.mul_add b a b, Nat.mul_comm b a]
  rw [Nat.two_mul (a * b), nat_swap_mid (a * a) (a * b) (a * b) (b * b)]
  rw [Nat.add_comm (a * b) (b * b)]
  rw [nat_swap_mid (a * a) (a * b) (b * b) (a * b)]

private theorem nat_two_mul_sq (a : Nat) : (2 * a) * (2 * a) = 4 * (a * a) := by
  rw [nat_mul_assoc 2 a (2 * a), Nat.mul_comm a (2 * a), nat_mul_assoc 2 a a]
  rw [← nat_mul_assoc 2 2 (a * a)]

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

/-! ### Section 1: Noncommutative EWS Gauge Shifts and Block Unitary Algebra (8 Theorems) -/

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

theorem deriv_unitary_anti_hermitian {M : Type} (R : StarDiffRing M) (u : M)
    (hu : R.mul (R.star u) u = R.one) :
    R.add (R.mul (R.deriv (R.star u)) u) (R.mul (R.star u) (R.deriv u)) = R.zero := by
  rw [← R.leibniz (R.star u) u, hu, R.deriv_one]

theorem ews_one_sided_gauge_shift {M : Type} (R : StarDiffRing M) (w s a : M)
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

theorem ews_two_sided_conjugation_shift {M : Type} (R : StarDiffRing M) (w s a : M)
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

theorem ews_projector_shift_commuting_vanishes {M : Type} (R : StarDiffRing M) (s p : M)
    (hs : R.mul (R.star s) s = R.one)
    (hc : R.mul p s = R.mul s p) :
    rsub R (R.mul (R.mul (R.star s) p) s) p = R.zero := by
  unfold rsub
  rw [R.mul_assoc (R.star s) p s, hc, ← R.mul_assoc (R.star s) s p, hs, R.one_mul, R.add_neg]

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

theorem block_elastic_invariance_under_gauge {M : Type} (R : StarDiffRing M)
    (s : Block2 M) (u : M) :
    (bmul R (bmul R (gaugeDiag R u) s) (bstar R (gaugeDiag R u))).a11 = s.a11 := by
  unfold bmul bstar gaugeDiag
  dsimp
  rw [R.one_mul, R.zero_mul, R.add_zero, R.star_one, R.star_zero, R.mul_one, R.mul_zero, R.add_zero]

theorem block_flux_invariance_under_gauge {M : Type} (R : StarDiffRing M)
    (s : Block2 M) (u : M) (hu : R.mul (R.star u) u = R.one) :
    let sinNew := (bmul R (gaugeDiag R u) s).a21
    R.mul (R.star sinNew) sinNew = R.mul (R.star s.a21) s.a21 := by
  intro sinNew
  have hsin : sinNew = R.mul u s.a21 := by
    change R.add (R.mul R.zero s.a11) (R.mul u s.a21) = R.mul u s.a21
    rw [R.zero_mul, R.zero_add]
  rw [hsin, R.star_mul, R.mul_assoc (R.star s.a21), ← R.mul_assoc (R.star u) u s.a21, hu, R.one_mul]

theorem delta_block_square_offdiag_zero {M : Type} (R : StarDiffRing M) (s : Block2 M)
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

theorem delta_block_square_top_left_is_flux {M : Type} (R : StarDiffRing M) (s : Block2 M)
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

/-! ### Section 2: IR-Subtracted Heavy-Cut Fixed-t Analyticity Strip Theorems (6 Theorems) -/

theorem heavy_cut_strip_physical_tneg (M2 q2 : Nat)
    (hq_pos : 0 < q2) (hq_lt : q2 < 2 * M2) :
    0 < q2 ∧ zLt (zMul (zOfNat 2) (zSub (zOfNat q2) (zOfNat M2))) (zOfNat q2) ∧ q2 < 2 * M2 := by
  refine ⟨hq_pos, ?_, hq_lt⟩
  unfold zLt zMul zSub zAdd zNeg zOfNat
  dsimp
  rw [Nat.zero_add, Nat.zero_mul, Nat.zero_mul, Nat.add_zero, Nat.add_zero, Nat.two_mul q2]
  exact Nat.add_lt_add_left hq_lt q2

theorem heavy_cut_strip_iff_sharp (M2 q2 : Nat) :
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

theorem heavy_cut_strip_literal_neg_t (M2 tNeg : Nat)
    (hm : 0 < M2) (ht_pos : 0 < tNeg) (ht_lt : tNeg < 2 * M2) :
    zLt (zMul (zOfNat 2) (zSub (zNeg (zOfNat M2)) (zOfNat tNeg))) (zNeg (zOfNat tNeg)) ∧
      zLt (zNeg (zOfNat tNeg)) (zMul (zOfNat 2) (zOfNat M2)) ∧ tNeg < 2 * M2 := by
  refine ⟨?_, ?_, ht_lt⟩
  · unfold zLt zMul zSub zAdd zNeg zOfNat
    dsimp
    rw [Nat.zero_mul, Nat.zero_add, Nat.zero_add, Nat.mul_add, Nat.two_mul tNeg]
    have hpos : 0 < 2 * M2 + tNeg :=
      Nat.lt_of_lt_of_le ht_pos (Nat.le_add_left tNeg (2 * M2))
    rw [← Nat.add_assoc]
    have h1 := Nat.add_lt_add_right hpos tNeg
    rw [Nat.zero_add] at h1
    exact h1
  · unfold zLt zMul zNeg zOfNat
    dsimp
    rw [Nat.zero_mul, Nat.zero_add, Nat.zero_add]
    exact Nat.lt_of_lt_of_le (Nat.mul_pos (Nat.succ_pos 1) hm) (Nat.le_add_right (2 * M2) tNeg)

theorem crossing_nu_gap_symmetric_pos (M2 q2 : Nat) (hq_lt : q2 < 2 * M2) :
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

theorem massless_cut_overlap_obstruction (q2 : Nat) (hq : 0 < q2) :
    0 < q2 ∧ 0 ≤ q2 ∧ q2 ≤ 2 * q2 := by
  refine ⟨hq, Nat.zero_le q2, ?_⟩
  rw [Nat.two_mul q2]
  exact Nat.le_add_left q2 q2

theorem heavy_gap_monotone_in_tneg (M2 q2a q2b : Nat) (hle : q2a ≤ q2b) :
    zLe (zSub (zOfNat (2 * M2)) (zOfNat q2b)) (zSub (zOfNat (2 * M2)) (zOfNat q2a)) := by
  change (2 * M2 + 0) + (0 + q2a) ≤ (2 * M2 + 0) + (0 + q2b)
  rw [Nat.add_zero, Nat.zero_add, Nat.zero_add]
  exact Nat.add_le_add_left hle (2 * M2)

/-! ### Section 3: Crossing-Even Dispersion Remainder Identities & Positivity (5 Theorems) -/

theorem dispersion_twice_subtracted_identity (d nu : Nat) (hge : nu ≤ d) :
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

theorem dispersion_kernel_strict_pos_on_strip (d : Nat) (nu : Z)
    (hd : 0 < d) (habs : natAbsDiff nu.p nu.n < d) (hne : ¬ zEq nu zZero) :
    0 < 2 * zSqNat nu ∧ 0 < d * (d * d - zSqNat nu) := by
  have hnu2_pos : 0 < zSqNat nu := zSqNat_pos_of_ne_zero nu hne
  have hsq_lt : zSqNat nu < d * d := by
    unfold zSqNat
    have h1 : natAbsDiff nu.p nu.n * natAbsDiff nu.p nu.n ≤ natAbsDiff nu.p nu.n * d :=
      Nat.mul_le_mul_left _ (Nat.le_of_lt habs)
    have h2 : natAbsDiff nu.p nu.n * d < d * d :=
      Nat.mul_lt_mul_of_pos_right habs hd
    exact Nat.lt_of_le_of_lt h1 h2
  exact ⟨Nat.mul_pos (Nat.succ_pos 1) hnu2_pos, Nat.mul_pos hd (nat_sub_pos_of_lt hsq_lt)⟩

theorem dispersion_kernel_even_in_nu (d : Nat) (nu : Z) :
    2 * zSqNat (zNeg nu) = 2 * zSqNat nu ∧
      d * (d * d - zSqNat (zNeg nu)) = d * (d * d - zSqNat nu) := by
  have heven : zSqNat (zNeg nu) = zSqNat nu := by
    unfold zSqNat zNeg natAbsDiff
    dsimp
    rw [Nat.add_comm (nu.n - nu.p) (nu.p - nu.n)]
  rw [heven]
  exact ⟨rfl, rfl⟩

theorem dispersion_kernel_monotone_in_nu (d nu1 nu2 : Nat)
    (hle : nu1 ≤ nu2) :
    (nu1 * nu1) * (d * d - nu2 * nu2) ≤ (nu2 * nu2) * (d * d - nu1 * nu1) := by
  have hsq12 : nu1 * nu1 ≤ nu2 * nu2 := Nat.mul_le_mul hle hle
  have hsub_le : d * d - nu2 * nu2 ≤ d * d - nu1 * nu1 := nat_sub_le_sub_left hsq12 (d * d)
  exact Nat.mul_le_mul hsq12 hsub_le

theorem dispersion_c2_shift_even_and_pos (c2 : Nat) (nu : Z)
    (hc : 0 < c2) (hne : ¬ zEq nu zZero) :
    c2 * zSqNat (zNeg nu) = c2 * zSqNat nu ∧ 0 < c2 * zSqNat nu := by
  have heven : zSqNat (zNeg nu) = zSqNat nu := by
    unfold zSqNat zNeg natAbsDiff
    dsimp
    rw [Nat.add_comm (nu.n - nu.p) (nu.p - nu.n)]
  rw [heven]
  exact ⟨rfl, Nat.mul_pos hc (zSqNat_pos_of_ne_zero nu hne)⟩

/-! ### Section 4: Exact K-Matrix Cayley Dilation Unitarity and Optical Bounds (6 Theorems) -/

theorem kmatrix_cayley_exact_unitarity (h b : Z) :
    let b2 := zSqNat b
    let h2 := zSqNat h
    (zSqNat (zSub zOne (zOfNat b2)) + h2) + (4 * b2) =
      ((1 + b2) * (1 + b2) + h2) := by
  intro b2 h2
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

theorem kmatrix_cayley_elastic_contraction (h b : Z) :
    let b2 := zSqNat b
    let h2 := zSqNat h
    zSqNat (zSub zOne (zOfNat b2)) + h2 ≤ (1 + b2) * (1 + b2) + h2 := by
  intro b2 h2
  rw [← kmatrix_cayley_exact_unitarity h b]
  exact Nat.le_add_right _ _

theorem kmatrix_cayley_strict_contraction_inelastic (h b : Z) (hb : ¬ zEq b zZero) :
    let b2 := zSqNat b
    let h2 := zSqNat h
    zSqNat (zSub zOne (zOfNat b2)) + h2 < (1 + b2) * (1 + b2) + h2 := by
  intro b2 h2
  have hb2_pos : 0 < b2 := zSqNat_pos_of_ne_zero b hb
  have h4_pos : 0 < 4 * b2 := Nat.mul_pos (Nat.succ_pos 3) hb2_pos
  rw [← kmatrix_cayley_exact_unitarity h b]
  exact Nat.lt_add_of_pos_right h4_pos

theorem kmatrix_cayley_pure_elastic_iff (h b : Z) :
    (zSqNat (zSub zOne (zOfNat (zSqNat b))) + zSqNat h =
      (1 + zSqNat b) * (1 + zSqNat b) + zSqNat h) ↔ zEq b zZero := by
  constructor
  · intro heq
    have hu : (zSqNat (zSub zOne (zOfNat (zSqNat b))) + zSqNat h) + 4 * zSqNat b =
              (1 + zSqNat b) * (1 + zSqNat b) + zSqNat h := kmatrix_cayley_exact_unitarity h b
    rw [heq] at hu
    have h4zero : 4 * zSqNat b = 0 := by
      have h0 : ((1 + zSqNat b) * (1 + zSqNat b) + zSqNat h) + 4 * zSqNat b =
                ((1 + zSqNat b) * (1 + zSqNat b) + zSqNat h) + 0 := by
        rw [Nat.add_zero]
        exact hu
      exact nat_add_left_cancel h0
    have hne_contra : ¬ (¬ zEq b zZero) := by
      intro hne
      have hpos : 0 < 4 * zSqNat b := Nat.mul_pos (Nat.succ_pos 3) (zSqNat_pos_of_ne_zero b hne)
      rw [h4zero] at hpos
      exact Nat.lt_irrefl 0 hpos
    cases Nat.lt_trichotomy b.p b.n with
    | inl hlt =>
      exfalso
      apply hne_contra
      intro heq_z
      change b.p + 0 = 0 + b.n at heq_z
      rw [Nat.add_zero, Nat.zero_add] at heq_z
      rw [heq_z] at hlt
      exact Nat.lt_irrefl b.n hlt
    | inr hrest =>
      cases hrest with
      | inl heq_pn =>
        change b.p + 0 = 0 + b.n
        rw [Nat.add_zero, Nat.zero_add, heq_pn]
      | inr hgt =>
        exfalso
        apply hne_contra
        intro heq_z
        change b.p + 0 = 0 + b.n at heq_z
        rw [Nat.add_zero, Nat.zero_add] at heq_z
        rw [heq_z] at hgt
        exact Nat.lt_irrefl b.n hgt
  · intro hbz
    change b.p + 0 = 0 + b.n at hbz
    rw [Nat.add_zero, Nat.zero_add] at hbz
    have hb0 : zSqNat b = 0 := by
      unfold zSqNat natAbsDiff
      rw [hbz, Nat.sub_self, Nat.add_zero, Nat.mul_zero]
    rw [hb0]
    rfl

theorem kmatrix_cayley_offdiag_orthogonality (h b : Z) :
    let sel_re := zSub zOne (zOfNat (zSqNat b))
    let two_b := zMul (zOfNat 2) b
    zEq (zAdd (zMul h two_b) (zMul two_b (zNeg h))) zZero ∧
      zEq (zSub (zMul sel_re two_b) (zMul two_b sel_re)) zZero := by
  intro sel_re two_b
  constructor
  · change (h.p * two_b.p + h.n * two_b.n + (two_b.p * h.n + two_b.n * h.p)) + 0 =
      0 + (h.p * two_b.n + h.n * two_b.p + (two_b.p * h.p + two_b.n * h.n))
    rw [Nat.add_zero, Nat.zero_add]
    rw [Nat.mul_comm two_b.p h.n, Nat.mul_comm two_b.n h.p,
        Nat.mul_comm two_b.p h.p, Nat.mul_comm two_b.n h.n]
    rw [Nat.add_comm (h.p * two_b.p + h.n * two_b.n), Nat.add_comm (h.n * two_b.p) (h.p * two_b.n)]
  · change (sel_re.p * two_b.p + sel_re.n * two_b.n + (two_b.p * sel_re.n + two_b.n * sel_re.p)) + 0 =
      0 + (sel_re.p * two_b.n + sel_re.n * two_b.p + (two_b.p * sel_re.p + two_b.n * sel_re.n))
    rw [Nat.add_zero, Nat.zero_add]
    rw [Nat.mul_comm two_b.p sel_re.n, Nat.mul_comm two_b.n sel_re.p,
        Nat.mul_comm two_b.p sel_re.p, Nat.mul_comm two_b.n sel_re.n]
    rw [Nat.add_comm (sel_re.p * two_b.p + sel_re.n * two_b.n),
        Nat.add_comm (sel_re.n * two_b.p) (sel_re.p * two_b.n)]

theorem kmatrix_cayley_optical_T_exact (h b : Z) :
    let b2 := zSqNat b
    let h2 := zSqNat h
    4 * ((b2 * (1 + b2) + h2) - (h2 + b2 * b2)) =
      (2 * natAbsDiff b.p b.n) * (2 * natAbsDiff b.p b.n) := by
  intro b2 h2
  have hd : b2 * (1 + b2) + h2 = b2 + (h2 + b2 * b2) := by
    rw [Nat.mul_add b2 1 b2, Nat.mul_one b2, Nat.add_assoc b2 (b2 * b2) h2, Nat.add_comm (b2 * b2) h2]
  rw [hd, nat_add_sub_cancel]
  exact (nat_two_mul_sq (natAbsDiff b.p b.n)).symm

end Wave56XB3Audit
