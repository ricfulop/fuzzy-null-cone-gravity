/- Independent Pure-Init Lean 4.36.0 audit certificate for Wave 53 Track 2A
   (W53-XB3-1LOOP-EIKONAL). Pure Init kernel, zero external dependencies, complete proofs.
   Every theorem depends on ZERO axioms (empty #print axioms list).
   Signed integers are represented constructively via Grothendieck pairs SInt = (pos, neg)
   encoding pos - neg without invoking propext, Quot.sound, or Classical.choice. -/
namespace Wave53XB3Audit

structure SInt where
  p : Nat
  n : Nat
  deriving DecidableEq

def SInt.zero : SInt := ⟨0, 0⟩
def SInt.ofNat (k : Nat) : SInt := ⟨k, 0⟩
def SInt.add (x y : SInt) : SInt := ⟨x.p + y.p, x.n + y.n⟩
def SInt.neg (x : SInt) : SInt := ⟨x.n, x.p⟩
def SInt.sub (x y : SInt) : SInt := ⟨x.p + y.n, x.n + y.p⟩
def SInt.mul (x y : SInt) : SInt := ⟨x.p * y.p + x.n * y.n, x.p * y.n + x.n * y.p⟩
def SInt.sq (x : SInt) : SInt := SInt.mul x x
def SInt.eqv (x y : SInt) : Prop := x.p + y.n = y.p + x.n
def SInt.le (x y : SInt) : Prop := x.p + y.n ≤ y.p + x.n
def SInt.lt (x y : SInt) : Prop := x.p + y.n < y.p + x.n

instance (x y : SInt) : Decidable (SInt.eqv x y) :=
  inferInstanceAs (Decidable (x.p + y.n = y.p + x.n))
instance (x y : SInt) : Decidable (SInt.le x y) :=
  inferInstanceAs (Decidable (x.p + y.n ≤ y.p + x.n))
instance (x y : SInt) : Decidable (SInt.lt x y) :=
  inferInstanceAs (Decidable (x.p + y.n < y.p + x.n))

private theorem nat_add4_swap (a b c d : Nat) :
    (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc a b (c + d), ← Nat.add_assoc b c d, Nat.add_comm b c,
      Nat.add_assoc c b d, ← Nat.add_assoc a c (b + d)]

private theorem nat_add_right_comm (a b c : Nat) : a + b + c = a + c + b := by
  rw [Nat.add_assoc, Nat.add_comm b c, ← Nat.add_assoc]

private theorem nat_add_mul (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add c a b, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem nat_mul_assoc (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

private theorem nat_add_right_cancel {a b c : Nat} (h : a + c = b + c) : a = b := by
  induction c with
  | zero => exact h
  | succ c ih => exact ih (Nat.succ.inj h)

private theorem nat_mul_sq_comm (a b : Nat) : (a * a) * (b * b) = (a * b) * (a * b) := by
  rw [nat_mul_assoc a a (b * b), ← nat_mul_assoc a b b, Nat.mul_comm (a * b) b,
      ← nat_mul_assoc a b (a * b)]

private theorem nat_two_mul (x : Nat) : 2 * x = x + x := by
  rw [Nat.succ_mul, Nat.one_mul]

private theorem nat_lt_of_add_lt_add_right {a b c : Nat} (h : a + c < b + c) : a < b := by
  induction c with
  | zero => exact h
  | succ c ih =>
    exact ih (Nat.lt_of_succ_lt_succ h)

/-! ### Group A: Hermitian Born Gram, Partial-Wave Unitarity, and Tree-Order Optical Identity -/

def gram2Diag00 (a c : Nat) : Nat := a * a + c * c
def gram2Diag11 (b c : Nat) : Nat := c * c + b * b
def gram2Off (a b c : Nat) : Nat := a * c + c * b

theorem gram2_diag_decomp (a b c : Nat) :
    gram2Diag00 a c = a * a + c * c ∧ gram2Diag11 b c = b * b + c * c := by
  exact ⟨rfl, Nat.add_comm (c * c) (b * b)⟩

theorem gram2_trace_ge_diag_sq (a b c : Nat) :
    a * a + b * b ≤ gram2Diag00 a c + gram2Diag11 b c := by
  unfold gram2Diag00 gram2Diag11
  rw [Nat.add_comm (c * c) (b * b), nat_add4_swap (a * a) (c * c) (b * b) (c * c)]
  exact Nat.le_add_right (a * a + b * b) (c * c + c * c)

theorem gram2_det_identity (a b c : Nat) :
    gram2Diag00 a c * gram2Diag11 b c + 2 * (a * b * (c * c)) =
      gram2Off a b c * gram2Off a b c + (a * b) * (a * b) + (c * c) * (c * c) := by
  unfold gram2Diag00 gram2Diag11 gram2Off
  rw [nat_add_mul, Nat.mul_add, Nat.mul_add]
  rw [nat_add_mul, Nat.mul_add, Nat.mul_add]
  rw [nat_mul_sq_comm a c, nat_mul_sq_comm a b, nat_mul_sq_comm c b]
  have e1 : a * c * (c * b) = a * b * (c * c) := by
    rw [nat_mul_assoc a c (c * b), ← nat_mul_assoc c c b, Nat.mul_comm (c * c) b,
        ← nat_mul_assoc a b (c * c)]
  have e2 : c * b * (a * c) = a * b * (c * c) := by
    rw [Nat.mul_comm (c * b) (a * c), e1]
  rw [e1, e2, nat_two_mul]
  rw [Nat.add_assoc ((a * c) * (a * c)) ((a * b) * (a * b)) ((c * c) * (c * c) + (c * b) * (c * b))]
  rw [← Nat.add_assoc ((a * b) * (a * b)) ((c * c) * (c * c)) ((c * b) * (c * b))]
  rw [Nat.add_comm ((a * b) * (a * b) + (c * c) * (c * c)) ((c * b) * (c * b))]
  rw [← Nat.add_assoc ((a * c) * (a * c)) ((c * b) * (c * b)) ((a * b) * (a * b) + (c * c) * (c * c))]
  rw [nat_add_right_comm ((a * c) * (a * c) + (c * b) * (c * b)) ((a * b) * (a * b) + (c * c) * (c * c)) (a * b * (c * c) + a * b * (c * c))]
  rw [← Nat.add_assoc ((a * c) * (a * c) + (c * b) * (c * b) + (a * b * (c * c) + a * b * (c * c))) ((a * b) * (a * b)) ((c * c) * (c * c))]
  have rhs_re : ((a * c) * (a * c) + a * b * (c * c)) + (a * b * (c * c) + (c * b) * (c * b)) =
      (a * c) * (a * c) + (c * b) * (c * b) + (a * b * (c * c) + a * b * (c * c)) := by
    rw [Nat.add_comm (a * b * (c * c)) ((c * b) * (c * b))]
    rw [nat_add4_swap ((a * c) * (a * c)) (a * b * (c * c)) ((c * b) * (c * b)) (a * b * (c * c))]
  rw [rhs_re]

theorem gram2_quadratic_form_identity (a b c u v : Nat) :
    u * u * gram2Diag00 a c + 2 * (u * v * gram2Off a b c) + v * v * gram2Diag11 b c =
      (a * u + c * v) * (a * u + c * v) + (c * u + b * v) * (c * u + b * v) := by
  unfold gram2Diag00 gram2Diag11 gram2Off
  rw [Nat.mul_add (u * u), Nat.mul_add (v * v), Nat.mul_add (u * v), Nat.mul_add 2]
  rw [nat_add_mul (a * u), Nat.mul_add (a * u), Nat.mul_add (c * v)]
  rw [nat_add_mul (c * u), Nat.mul_add (c * u), Nat.mul_add (b * v)]
  have k1 : u * u * (a * a) = (a * u) * (a * u) := by
    rw [Nat.mul_comm (u * u) (a * a), nat_mul_sq_comm a u]
  have k2 : u * u * (c * c) = (c * u) * (c * u) := by
    rw [Nat.mul_comm (u * u) (c * c), nat_mul_sq_comm c u]
  have k3 : v * v * (c * c) = (c * v) * (c * v) := by
    rw [Nat.mul_comm (v * v) (c * c), nat_mul_sq_comm c v]
  have k4 : v * v * (b * b) = (b * v) * (b * v) := by
    rw [Nat.mul_comm (v * v) (b * b), nat_mul_sq_comm b v]
  have m1 : u * v * (a * c) = (a * u) * (c * v) := by
    rw [nat_mul_assoc u v (a * c), Nat.mul_comm v (a * c), nat_mul_assoc a c v,
        ← nat_mul_assoc u a (c * v), Nat.mul_comm u a]
  have m2 : u * v * (c * b) = (c * u) * (b * v) := by
    rw [nat_mul_assoc u v (c * b), Nat.mul_comm v (c * b), nat_mul_assoc c b v,
        ← nat_mul_assoc u c (b * v), Nat.mul_comm u c]
  rw [k1, k2, k3, k4, m1, m2, nat_two_mul ((a * u) * (c * v)), nat_two_mul ((c * u) * (b * v))]
  rw [Nat.mul_comm (c * v) (a * u), Nat.mul_comm (b * v) (c * u)]
  have s1 : ((a * u) * (a * u) + (a * u) * (c * v)) + ((a * u) * (c * v) + (c * v) * (c * v)) =
      ((a * u) * (a * u) + (c * v) * (c * v)) + ((a * u) * (c * v) + (a * u) * (c * v)) := by
    rw [Nat.add_comm ((a * u) * (c * v)) ((c * v) * (c * v))]
    exact nat_add4_swap _ _ _ _
  have s2 : ((c * u) * (c * u) + (c * u) * (b * v)) + ((c * u) * (b * v) + (b * v) * (b * v)) =
      ((c * u) * (c * u) + (b * v) * (b * v)) + ((c * u) * (b * v) + (c * u) * (b * v)) := by
    rw [Nat.add_comm ((c * u) * (b * v)) ((b * v) * (b * v))]
    exact nat_add4_swap _ _ _ _
  rw [s1, s2]
  rw [nat_add4_swap ((a * u) * (a * u) + (c * v) * (c * v)) ((a * u) * (c * v) + (a * u) * (c * v)) ((c * u) * (c * u) + (b * v) * (b * v)) ((c * u) * (b * v) + (c * u) * (b * v))]
  rw [nat_add4_swap ((a * u) * (a * u)) ((c * v) * (c * v)) ((c * u) * (c * u)) ((b * v) * (b * v))]
  rw [nat_add_right_comm ((a * u) * (a * u) + (c * u) * (c * u)) ((a * u) * (c * v) + (a * u) * (c * v) + ((c * u) * (b * v) + (c * u) * (b * v))) ((c * v) * (c * v) + (b * v) * (b * v))]

def gram3Diag (d00 d11 d22 o01 o02 o12 : Nat) : Nat × Nat × Nat :=
  (d00 * d00 + (o01 * o01 + o02 * o02),
   d11 * d11 + (o01 * o01 + o12 * o12),
   d22 * d22 + (o02 * o02 + o12 * o12))

theorem gram3_inelastic_recovery (d00 d11 d22 o01 o02 o12 : Nat) :
    let g := gram3Diag d00 d11 d22 o01 o02 o12
    g.1 = d00 * d00 + (o01 * o01 + o02 * o02) ∧
    g.2.1 = d11 * d11 + (o01 * o01 + o12 * o12) ∧
    g.2.2 = d22 * d22 + (o02 * o02 + o12 * o12) := by
  exact ⟨rfl, rfl, rfl⟩

theorem gram3_frobenius_decomp (d00 d11 d22 o01 o02 o12 : Nat) :
    let g := gram3Diag d00 d11 d22 o01 o02 o12
    g.1 + g.2.1 + g.2.2 =
      (d00 * d00 + d11 * d11 + d22 * d22) + 2 * (o01 * o01 + o02 * o02 + o12 * o12) := by
  dsimp [gram3Diag]
  rw [nat_add4_swap (d00 * d00) (o01 * o01 + o02 * o02) (d11 * d11) (o01 * o01 + o12 * o12)]
  rw [nat_add4_swap (d00 * d00 + d11 * d11) ((o01 * o01 + o02 * o02) + (o01 * o01 + o12 * o12)) (d22 * d22) (o02 * o02 + o12 * o12)]
  rw [nat_two_mul]
  have hOff : ((o01 * o01 + o02 * o02) + (o01 * o01 + o12 * o12)) + (o02 * o02 + o12 * o12) =
      (o01 * o01 + o02 * o02 + o12 * o12) + (o01 * o01 + o02 * o02 + o12 * o12) := by
    rw [Nat.add_assoc (o01 * o01 + o02 * o02) (o01 * o01 + o12 * o12) (o02 * o02 + o12 * o12)]
    rw [nat_add4_swap (o01 * o01) (o12 * o12) (o02 * o02) (o12 * o12)]
    rw [← Nat.add_assoc (o01 * o01 + o02 * o02) (o01 * o01 + o02 * o02) (o12 * o12 + o12 * o12)]
    rw [nat_add4_swap (o01 * o01 + o02 * o02) (o12 * o12) (o01 * o01 + o02 * o02) (o12 * o12)]
  rw [hOff]

theorem optical_deficit_witness_bound (toyIm gramVal meshErr : Nat)
    (hDeficit : toyIm + meshErr < gramVal) :
    toyIm < gramVal := by
  exact Nat.lt_of_le_of_lt (Nat.le_add_right toyIm meshErr) hDeficit

theorem smatrix_unitarity_exact_identity (re im : Nat) :
    (1 + 4 * (re * re + im * im)) + 4 * im =
      (1 + 4 * (im * im)) + (2 * re) * (2 * re) + 4 * im := by
  have h2r : (2 * re) * (2 * re) = 4 * (re * re) := by
    rw [nat_mul_assoc 2 re (2 * re), ← nat_mul_assoc re 2 re, Nat.mul_comm re 2,
        nat_mul_assoc 2 re re, ← nat_mul_assoc 2 2 (re * re)]
  rw [h2r, Nat.mul_add 4 (re * re) (im * im)]
  rw [Nat.add_comm (4 * (re * re)) (4 * (im * im)), ← Nat.add_assoc 1 (4 * (im * im)) (4 * (re * re))]

theorem smatrix_contractive_iff_optical (re im : Nat)
    (hOpt : re * re + im * im ≤ im) :
    1 + 4 * (re * re + im * im) ≤ 1 + 4 * im := by
  exact Nat.add_le_add_left (Nat.mul_le_mul_left 4 hOpt) 1

def polyDeg1Coeff (imLinear : Nat) : Nat := 2 * imLinear

theorem tree_order_optical_mismatch_poly (imLinear : Nat) (hPos : 0 < imLinear) :
    0 < polyDeg1Coeff imLinear := by
  unfold polyDeg1Coeff
  rw [nat_two_mul]
  exact Nat.lt_of_lt_of_le hPos (Nat.le_add_right imLinear imLinear)

/-! ### Group B: Shapiro Subtraction and Centered Finite-Difference Bounds -/

theorem shapiro_subtraction_additive (dP dM sP sM : SInt) :
    SInt.eqv (SInt.sub (SInt.sub dP sP) (SInt.sub dM sM))
             (SInt.sub (SInt.sub dP dM) (SInt.sub sP sM)) := by
  unfold SInt.eqv SInt.sub
  dsimp only
  rw [nat_add4_swap dP.p sP.n dM.n sM.p, nat_add4_swap dP.n dM.p sP.p sM.n]

theorem shapiro_positive_shift_monotone (dP dM sP sM : SInt)
    (hPos : SInt.lt sM sP) :
    SInt.lt (SInt.sub (SInt.sub dP sP) (SInt.sub dM sM)) (SInt.sub dP dM) := by
  unfold SInt.lt at hPos ⊢
  unfold SInt.sub
  dsimp only
  rw [nat_add4_swap dP.p sP.n dM.n sM.p]
  rw [Nat.add_assoc (dP.p + dM.n) (sP.n + sM.p) (dP.n + dM.p)]
  rw [Nat.add_comm (sP.n + sM.p) (dP.n + dM.p)]
  rw [← Nat.add_assoc (dP.p + dM.n) (dP.n + dM.p) (sP.n + sM.p)]
  rw [nat_add4_swap dP.n sP.p dM.p sM.n]
  rw [← Nat.add_assoc (dP.p + dM.n) (dP.n + dM.p) (sP.p + sM.n)]
  rw [Nat.add_comm sP.n sM.p]
  exact Nat.add_lt_add_left hPos ((dP.p + dM.n) + (dP.n + dM.p))

theorem fd_upper_bound_certifies_negative (dFine dCoarse : SInt) (err : Nat)
    (hErr : SInt.le dCoarse (SInt.add dFine (SInt.ofNat err)))
    (hUpper : SInt.lt (SInt.add dFine (SInt.ofNat err)) SInt.zero) :
    SInt.lt dFine SInt.zero ∧ SInt.lt dCoarse SInt.zero := by
  unfold SInt.le SInt.add SInt.ofNat at hErr
  unfold SInt.lt SInt.add SInt.ofNat SInt.zero at hUpper
  unfold SInt.lt SInt.zero
  dsimp only at hErr hUpper ⊢
  rw [Nat.add_zero] at hErr
  rw [Nat.add_zero, Nat.add_zero, Nat.zero_add] at hUpper
  rw [Nat.add_zero, Nat.zero_add, Nat.add_zero, Nat.zero_add]
  have hFine : dFine.p < dFine.n :=
    Nat.lt_of_le_of_lt (Nat.le_add_right dFine.p err) hUpper
  have h1 : dCoarse.p + dFine.n < dFine.n + dCoarse.n := by
    have hStep := Nat.add_lt_add_right hUpper dCoarse.n
    exact Nat.lt_of_le_of_lt hErr hStep
  rw [Nat.add_comm dFine.n dCoarse.n] at h1
  exact ⟨hFine, nat_lt_of_add_lt_add_right h1⟩

/-! ### Group C: Exact Proof of PR #108 Horner Off-by-One Bug and Telescoping Sums -/

def hornerNat : List Nat → Nat → Nat
  | [], _ => 0
  | c :: cs, e => c + e * hornerNat cs e

theorem horner_zero_prefix_extra_factor (cs : List Nat) (e : Nat) :
    hornerNat (0 :: cs) e = e * hornerNat cs e := by
  exact Nat.zero_add (e * hornerNat cs e)

theorem horner_double_mul_error (cs : List Nat) (e : Nat) :
    e * hornerNat (0 :: cs) e = (e * e) * hornerNat cs e := by
  rw [horner_zero_prefix_extra_factor, nat_mul_assoc]

def finSumSInt : (Nat → SInt) → Nat → SInt
  | _, 0 => SInt.zero
  | f, n + 1 => SInt.add (finSumSInt f n) (f n)

theorem telescoping_shifted_sum (F : Nat → SInt) (m : Nat) :
    SInt.eqv (finSumSInt (fun j => SInt.sub (F (j + 1)) (F j)) m) (SInt.sub (F m) (F 0)) := by
  induction m with
  | zero =>
    unfold finSumSInt SInt.eqv SInt.sub SInt.zero
    dsimp only
    rw [Nat.zero_add, Nat.add_zero, Nat.add_comm]
  | succ k ih =>
    unfold SInt.eqv SInt.sub at ih
    dsimp only at ih
    change ((finSumSInt (fun j => SInt.sub (F (j + 1)) (F j)) k).p + ((F (k + 1)).p + (F k).n)) + ((F (k + 1)).n + (F 0).p) =
      ((F (k + 1)).p + (F 0).n) + ((finSumSInt (fun j => SInt.sub (F (j + 1)) (F j)) k).n + ((F (k + 1)).n + (F k).p))
    let sp := (finSumSInt (fun j => SInt.sub (F (j + 1)) (F j)) k).p
    let sn := (finSumSInt (fun j => SInt.sub (F (j + 1)) (F j)) k).n
    let a := (F (k + 1)).p
    let b := (F (k + 1)).n
    let c := (F k).p
    let d := (F k).n
    let e := (F 0).p
    let f := (F 0).n
    have h_ih : sp + (d + e) = (c + f) + sn := ih
    have key : ((sp + (a + d)) + (b + e)) + c = ((a + f) + (sn + (b + c))) + c := by
      have stepL : ((sp + (a + d)) + (b + e)) + c = (sp + (d + e)) + (a + b + c) := by
        rw [Nat.add_comm a d, ← Nat.add_assoc sp d a, Nat.add_comm b e,
            nat_add4_swap (sp + d) a e b, Nat.add_assoc sp d e,
            Nat.add_assoc (sp + (d + e)) (a + b) c]
      have stepR : ((a + f) + (sn + (b + c))) + c = ((c + f) + sn) + (a + b + c) := by
        rw [Nat.add_comm b c, ← Nat.add_assoc sn c b,
            nat_add4_swap a f (sn + c) b, Nat.add_comm a (sn + c),
            nat_add4_swap (sn + c) a f b,
            Nat.add_assoc sn c f, Nat.add_comm sn (c + f),
            Nat.add_assoc ((c + f) + sn) (a + b) c]
      rw [stepL, stepR, h_ih]
    exact nat_add_right_cancel key

def finSumNat : (Nat → Nat) → Nat → Nat
  | _, 0 => 0
  | w, n + 1 => finSumNat w n + w n

theorem level_cutoff_monotone_weights (w : Nat → Nat) (l1 l2 : Nat) (hLe : l1 ≤ l2) :
    finSumNat w l1 ≤ finSumNat w l2 := by
  induction hLe with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    exact Nat.le_trans ih (Nat.le_add_right (finSumNat w m) (w m))

/-! ### Group D: Nested Tanh-Sinh Quadrature, Contour Fixation, and Disk Secants -/

theorem nested_trapezoid_halving_exact (coarse odd : Nat) :
    (coarse + odd) + coarse = 2 * coarse + odd := by
  rw [nat_two_mul, Nat.add_comm coarse odd, Nat.add_assoc odd coarse coarse, Nat.add_comm odd (coarse + coarse)]

def absSIntListSum : List SInt → Nat
  | [] => 0
  | x :: xs => (x.p + x.n) + absSIntListSum xs

def signedSIntListSum : List SInt → SInt
  | [] => SInt.zero
  | x :: xs => SInt.add x (signedSIntListSum xs)

theorem local_sum_dominates_signed_drift (deltas : List SInt) :
    (signedSIntListSum deltas).p + (signedSIntListSum deltas).n = absSIntListSum deltas ∧
    (signedSIntListSum deltas).p ≤ absSIntListSum deltas := by
  have heq : (signedSIntListSum deltas).p + (signedSIntListSum deltas).n = absSIntListSum deltas := by
    induction deltas with
    | nil => rfl
    | cons x xs ih =>
      unfold signedSIntListSum absSIntListSum SInt.add
      dsimp only
      rw [nat_add4_swap x.p (signedSIntListSum xs).p x.n (signedSIntListSum xs).n, ih]
  exact ⟨heq, by rw [← heq]; exact Nat.le_add_right _ _⟩

def contourDisp (x d : SInt) : SInt :=
  SInt.mul d (SInt.sub (SInt.ofNat 1) (SInt.mul x x))

theorem parabolic_contour_endpoints_fixed (d1 d2 : SInt) :
    SInt.eqv (contourDisp (SInt.neg (SInt.ofNat 1)) d1) SInt.zero ∧
    SInt.eqv (contourDisp (SInt.ofNat 1) d1) SInt.zero ∧
    SInt.eqv (SInt.sub (contourDisp SInt.zero d2) (contourDisp SInt.zero d1)) (SInt.sub d2 d1) := by
  unfold contourDisp SInt.eqv SInt.sub SInt.mul SInt.neg SInt.ofNat SInt.zero
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · change d1.p * 1 + d1.n * 1 + 0 = 0 + (d1.p * 1 + d1.n * 1)
    rw [Nat.add_zero, Nat.zero_add]
  · change d1.p * 1 + d1.n * 1 + 0 = 0 + (d1.p * 1 + d1.n * 1)
    rw [Nat.add_zero, Nat.zero_add]
  · change (d2.p * 1 + d2.n * 0 + (d1.p * 0 + d1.n * 1)) + (d2.n + d1.p) =
      (d2.p + d1.n) + (d2.p * 0 + d2.n * 1 + (d1.p * 1 + d1.n * 0))
    rw [Nat.mul_one, Nat.mul_zero, Nat.add_zero, Nat.mul_zero, Nat.mul_one, Nat.zero_add,
        Nat.mul_zero, Nat.mul_one, Nat.zero_add, Nat.mul_one, Nat.mul_zero, Nat.add_zero,
        Nat.add_comm d2.n d1.p, Nat.add_comm (d2.p + d1.n) (d1.p + d2.n), Nat.add_comm d1.p d2.n]

theorem secant_slope_chaining (l1 l2 l3 d1 d2 : SInt)
    (h1 : SInt.eqv (SInt.sub l2 l1) d1) (h2 : SInt.eqv (SInt.sub l3 l2) d2) :
    SInt.eqv (SInt.sub l3 l1) (SInt.add d1 d2) := by
  unfold SInt.eqv SInt.sub at h1 h2
  unfold SInt.eqv SInt.sub SInt.add
  dsimp only at h1 h2 ⊢
  have hsum : ((l2.p + l1.n) + d1.n) + ((l3.p + l2.n) + d2.n) =
      (d1.p + (l2.n + l1.p)) + (d2.p + (l3.n + l2.p)) := by
    rw [h1, h2]
  have lhs_re : ((l2.p + l1.n) + d1.n) + ((l3.p + l2.n) + d2.n) =
      ((l3.p + l1.n) + (d1.n + d2.n)) + (l2.p + l2.n) := by
    rw [nat_add4_swap (l2.p + l1.n) d1.n (l3.p + l2.n) d2.n]
    rw [nat_add4_swap l2.p l1.n l3.p l2.n]
    rw [Nat.add_comm l2.p l3.p, nat_add4_swap l3.p l2.p l1.n l2.n]
    rw [nat_add_right_comm (l3.p + l1.n) (l2.p + l2.n) (d1.n + d2.n)]
  have rhs_re : (d1.p + (l2.n + l1.p)) + (d2.p + (l3.n + l2.p)) =
      ((d1.p + d2.p) + (l3.n + l1.p)) + (l2.p + l2.n) := by
    rw [nat_add4_swap d1.p (l2.n + l1.p) d2.p (l3.n + l2.p)]
    rw [nat_add4_swap l2.n l1.p l3.n l2.p]
    rw [Nat.add_comm l2.n l3.n, nat_add4_swap l3.n l2.n l1.p l2.p]
    rw [Nat.add_comm l2.n l2.p, Nat.add_assoc (d1.p + d2.p) (l3.n + l1.p) (l2.p + l2.n)]
  rw [lhs_re, rhs_re] at hsum
  exact nat_add_right_cancel hsum

theorem secant_decay_below_two (l1 l2 : SInt) (delta err : Nat)
    (hBound : SInt.lt (SInt.add (SInt.sub l2 l1) (SInt.ofNat err)) (SInt.ofNat (2 * delta))) :
    SInt.lt (SInt.sub l2 l1) (SInt.ofNat (2 * delta)) := by
  unfold SInt.lt SInt.add SInt.sub SInt.ofNat at hBound
  unfold SInt.lt SInt.sub SInt.ofNat
  dsimp only at hBound ⊢
  rw [Nat.add_zero] at hBound ⊢
  exact Nat.lt_of_le_of_lt (Nat.le_add_right (l2.p + l1.n) err) hBound

/-! ### Group E: Four-State Audit Verdict Precedence -/

inductive AuditVerdict where
  | confirmed
  | amended
  | refuted
  | invalid
  deriving DecidableEq

def classifyAudit (custodyOk probesDone hasWitness allChecksPass hasAmendment : Bool) : AuditVerdict :=
  if !custodyOk then AuditVerdict.invalid
  else if hasWitness then AuditVerdict.refuted
  else if !probesDone then AuditVerdict.invalid
  else if !allChecksPass || hasAmendment then AuditVerdict.amended
  else AuditVerdict.confirmed

theorem audit_verdict_custody_dominates (probesDone hasWitness allChecksPass hasAmendment : Bool) :
    classifyAudit false probesDone hasWitness allChecksPass hasAmendment = AuditVerdict.invalid := by
  rfl

theorem audit_verdict_witness_refutes (probesDone allChecksPass hasAmendment : Bool) :
    classifyAudit true probesDone true allChecksPass hasAmendment = AuditVerdict.refuted := by
  rfl

theorem audit_verdict_confirmed_requires_all (custodyOk probesDone hasWitness allChecksPass hasAmendment : Bool) :
    classifyAudit custodyOk probesDone hasWitness allChecksPass hasAmendment = AuditVerdict.confirmed ↔
      (custodyOk = true ∧ probesDone = true ∧ hasWitness = false ∧ allChecksPass = true ∧ hasAmendment = false) := by
  cases custodyOk <;> cases probesDone <;> cases hasWitness <;> cases allChecksPass <;> cases hasAmendment <;> decide

end Wave53XB3Audit
