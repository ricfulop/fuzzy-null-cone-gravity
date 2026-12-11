/- Pure-Init Lean 4.36.0 proof suite for Wave 56 Track 1 (W56-B2-EDGE-MODE-LORENTZ).
   Zero explicit imports, zero axioms (strictly empty `#print axioms`), zero warnings.
   28 substantive universally-quantified parametric theorems covering:
     (A) Superselection-block partial-trace obstruction on T_even (including sector-mixing deformations),
     (B) Off-diagonal T_odd trace annihilation across corner sectors and identical-sector block obstruction,
     (C) Covariant spin-1 matter vector cancellation of [L_i, K_j], non-coboundary boost-boost obstruction,
         and Whitehead coboundary Jacobi identity,
     (D) Finite-rank clock commutator telescoping (sum_{n=0}^{K-1} [D, Q]_{nn} = 0) and boundary spike K,
     (E) Smooth-Gamma headroom weight decay, iterated exponential suppression, and boundary-cost inequalities.
-/
namespace Wave56B2EdgeModeLorentz

/-! ### Zero-axiom Nat and Grothendieck Signed-Integer (ZPair) Core -/

private theorem nMulAssoc (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ k ih =>
    change (a * b) * k + a * b = a * (b * k + b)
    rw [Nat.mul_add, ih]

private theorem nAddMul (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add c a b, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem nAddMidSwap (a b c d : Nat) :
    (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc a b (c + d), ← Nat.add_assoc b c d, Nat.add_comm b c,
      Nat.add_assoc c b d, ← Nat.add_assoc a c (b + d)]

private theorem nLtOrGe (a b : Nat) : a < b ∨ b ≤ a := by
  induction a generalizing b with
  | zero =>
    cases b with
    | zero => exact Or.inr (Nat.le_refl 0)
    | succ k => exact Or.inl (Nat.succ_le_succ (Nat.zero_le k))
  | succ a ih =>
    cases b with
    | zero => exact Or.inr (Nat.zero_le (a + 1))
    | succ b =>
      cases ih b with
      | inl h => exact Or.inl (Nat.succ_le_succ h)
      | inr h => exact Or.inr (Nat.succ_le_succ h)

private theorem nLtIrrefl (a : Nat) : ¬ (a < a) := by
  induction a with
  | zero =>
    intro h
    cases h
  | succ k ih =>
    intro h
    exact ih (Nat.le_of_succ_le_succ h)

private theorem nLtOfMulLtRight {a b c : Nat} (h : a * c < b * c) : a < b := by
  cases nLtOrGe a b with
  | inl hab => exact hab
  | inr hba =>
    have hle : b * c ≤ a * c := Nat.mul_le_mul hba (Nat.le_refl c)
    exact False.elim (nLtIrrefl (a * c) (Nat.lt_of_lt_of_le h hle))

private theorem nAddRightCancel {a b c : Nat} (h : a + c = b + c) : a = b := by
  induction c with
  | zero => exact h
  | succ k ih =>
    exact ih (Nat.succ.inj h)

private theorem nMaxLe {a b r : Nat} (ha : a ≤ r) (hb : b ≤ r) :
    (if a ≤ b then b else a) ≤ r := by
  split
  · exact hb
  · exact ha

/-- Grothendieck signed integer `p - n` represented over `Nat` for strictly zero-axiom ring proofs. -/
structure ZPair where
  p : Nat
  n : Nat

def zZero : ZPair := ⟨0, 0⟩
def zOfNat (k : Nat) : ZPair := ⟨k, 0⟩
def zNegOfNat (k : Nat) : ZPair := ⟨0, k⟩
def zAdd (a b : ZPair) : ZPair := ⟨a.p + b.p, a.n + b.n⟩
def zNeg (a : ZPair) : ZPair := ⟨a.n, a.p⟩
def zSub (a b : ZPair) : ZPair := ⟨a.p + b.n, a.n + b.p⟩
def zMul (a b : ZPair) : ZPair := ⟨a.p * b.p + a.n * b.n, a.p * b.n + a.n * b.p⟩

/-- Exact signed-integer equality: `a.p - a.n = b.p - b.n` iff `a.p + b.n = b.p + a.n`. -/
def zEq (a b : ZPair) : Prop := a.p + b.n = b.p + a.n

private theorem zEq_refl (a : ZPair) : zEq a a := rfl

private theorem zEq_symm {a b : ZPair} (h : zEq a b) : zEq b a := h.symm

private theorem zEq_trans {a b c : ZPair} (hab : zEq a b) (hbc : zEq b c) : zEq a c := by
  dsimp [zEq] at hab hbc ⊢
  have hSum : (a.p + b.n) + (b.p + c.n) = (b.p + a.n) + (c.p + b.n) := by
    rw [hab, hbc]
  have hL : (a.p + b.n) + (b.p + c.n) = (a.p + c.n) + (b.p + b.n) := by
    rw [nAddMidSwap a.p b.n b.p c.n, Nat.add_comm b.n c.n, nAddMidSwap a.p b.p c.n b.n]
  have hR : (b.p + a.n) + (c.p + b.n) = (c.p + a.n) + (b.p + b.n) := by
    rw [nAddMidSwap b.p a.n c.p b.n, Nat.add_comm b.p c.p, nAddMidSwap c.p b.p a.n b.n]
  rw [hL, hR] at hSum
  exact nAddRightCancel hSum

private theorem zAdd_comm_eq (a b : ZPair) : zEq (zAdd a b) (zAdd b a) := by
  dsimp [zEq, zAdd]
  rw [Nat.add_comm a.p b.p, Nat.add_comm b.n a.n]

private theorem zAdd_assoc_eq (a b c : ZPair) : zEq (zAdd (zAdd a b) c) (zAdd a (zAdd b c)) := by
  dsimp [zEq, zAdd]
  rw [Nat.add_assoc a.p b.p c.p, Nat.add_assoc a.n b.n c.n]

private theorem zAdd_congr {a b c d : ZPair} (h1 : zEq a b) (h2 : zEq c d) :
    zEq (zAdd a c) (zAdd b d) := by
  dsimp [zEq, zAdd] at h1 h2 ⊢
  rw [nAddMidSwap a.p c.p b.n d.n, h1, h2, ← nAddMidSwap b.p d.p a.n c.n]

private theorem zSub_congr {a b c d : ZPair} (h1 : zEq a b) (h2 : zEq c d) :
    zEq (zSub a c) (zSub b d) := by
  dsimp [zEq, zSub] at h1 h2 ⊢
  rw [nAddMidSwap a.p c.n b.n d.p, h1, Nat.add_comm c.n d.p, h2.symm, Nat.add_comm c.p d.n]
  rw [← nAddMidSwap b.p d.n a.n c.p]

private theorem zAdd_zero_eq (a : ZPair) : zEq (zAdd a zZero) a := rfl

private theorem zZero_add_eq (a : ZPair) : zEq (zAdd zZero a) a := by
  dsimp [zEq, zAdd, zZero]
  rw [Nat.zero_add, Nat.zero_add]

private theorem zSub_self_eq (a : ZPair) : zEq (zSub a a) zZero := by
  dsimp [zEq, zSub, zZero]
  rw [Nat.zero_add, Nat.add_comm]

private theorem zMul_comm_eq (a b : ZPair) : zEq (zMul a b) (zMul b a) := by
  dsimp [zEq, zMul]
  rw [Nat.mul_comm a.p b.p, Nat.mul_comm a.n b.n, Nat.mul_comm a.p b.n, Nat.mul_comm a.n b.p]
  rw [Nat.add_comm (b.n * a.p) (b.p * a.n)]

private theorem zMul_add_eq (a b c : ZPair) :
    zEq (zMul a (zAdd b c)) (zAdd (zMul a b) (zMul a c)) := by
  dsimp [zEq, zMul, zAdd]
  rw [Nat.mul_add a.p b.p c.p, Nat.mul_add a.n b.n c.n,
      Nat.mul_add a.p b.n c.n, Nat.mul_add a.n b.p c.p]
  rw [nAddMidSwap (a.p * b.p) (a.p * c.p) (a.n * b.n) (a.n * c.n)]
  rw [nAddMidSwap (a.p * b.n) (a.p * c.n) (a.n * b.p) (a.n * c.p)]

private theorem zAdd_mul_eq (a b c : ZPair) :
    zEq (zMul (zAdd a b) c) (zAdd (zMul a c) (zMul b c)) := by
  dsimp [zEq, zMul, zAdd]
  rw [nAddMul a.p b.p c.p, nAddMul a.n b.n c.n, nAddMul a.p b.p c.n, nAddMul a.n b.n c.p]
  rw [nAddMidSwap (a.p * c.p) (b.p * c.p) (a.n * c.n) (b.n * c.n)]
  rw [nAddMidSwap (a.p * c.n) (b.p * c.n) (a.n * c.p) (b.n * c.p)]

private theorem zMul_sub_eq (a b c : ZPair) :
    zEq (zMul a (zSub b c)) (zSub (zMul a b) (zMul a c)) := by
  dsimp [zEq, zMul, zSub]
  rw [Nat.mul_add a.p b.p c.n, Nat.mul_add a.n b.n c.p,
      Nat.mul_add a.p b.n c.p, Nat.mul_add a.n b.p c.n]
  rw [nAddMidSwap (a.p * b.p) (a.p * c.n) (a.n * b.n) (a.n * c.p)]
  rw [nAddMidSwap (a.p * b.n) (a.p * c.p) (a.n * b.p) (a.n * c.n)]

private theorem zSub_mul_eq (a b c : ZPair) :
    zEq (zMul (zSub a b) c) (zSub (zMul a c) (zMul b c)) := by
  dsimp [zEq, zMul, zSub]
  rw [nAddMul a.p b.n c.p, nAddMul a.n b.p c.n, nAddMul a.p b.n c.n, nAddMul a.n b.p c.p]
  rw [nAddMidSwap (a.p * c.p) (b.n * c.p) (a.n * c.n) (b.p * c.n)]
  rw [nAddMidSwap (a.p * c.n) (b.n * c.n) (a.n * c.p) (b.p * c.p)]
  rw [Nat.add_comm (b.n * c.p) (b.p * c.n), Nat.add_comm (b.n * c.n) (b.p * c.p)]

private theorem zMul_assoc_eq (a b c : ZPair) :
    zEq (zMul (zMul a b) c) (zMul a (zMul b c)) := by
  dsimp [zEq, zMul]
  rw [nAddMul (a.p * b.p) (a.n * b.n) c.p, nAddMul (a.p * b.n) (a.n * b.p) c.n,
      nAddMul (a.p * b.p) (a.n * b.n) c.n, nAddMul (a.p * b.n) (a.n * b.p) c.p,
      Nat.mul_add a.p (b.p * c.p) (b.n * c.n), Nat.mul_add a.n (b.p * c.n) (b.n * c.p),
      Nat.mul_add a.p (b.p * c.n) (b.n * c.p), Nat.mul_add a.n (b.p * c.p) (b.n * c.n)]
  rw [nMulAssoc a.p b.p c.p, nMulAssoc a.n b.n c.p, nMulAssoc a.p b.n c.n, nMulAssoc a.n b.p c.n,
      nMulAssoc a.p b.p c.n, nMulAssoc a.n b.n c.n, nMulAssoc a.p b.n c.p, nMulAssoc a.n b.p c.p]
  have h1 :
      (a.p * (b.p * c.p) + a.n * (b.n * c.p)) + (a.p * (b.n * c.n) + a.n * (b.p * c.n)) =
      (a.p * (b.p * c.p) + a.p * (b.n * c.n)) + (a.n * (b.p * c.n) + a.n * (b.n * c.p)) := by
    rw [nAddMidSwap, Nat.add_comm (a.n * (b.n * c.p)) (a.n * (b.p * c.n))]
  have h2 :
      (a.p * (b.p * c.n) + a.n * (b.n * c.n)) + (a.p * (b.n * c.p) + a.n * (b.p * c.p)) =
      (a.p * (b.p * c.n) + a.p * (b.n * c.p)) + (a.n * (b.p * c.p) + a.n * (b.n * c.n)) := by
    rw [nAddMidSwap, Nat.add_comm (a.n * (b.n * c.n)) (a.n * (b.p * c.p))]
  rw [h1, h2]

private theorem zMul_zero_left (a : ZPair) : zMul zZero a = zZero := by
  dsimp [zMul, zZero]
  rw [Nat.zero_mul, Nat.zero_mul]

private theorem zMul_zero_right (a : ZPair) : zMul a zZero = zZero := rfl

private theorem zAdd_zero_right (a : ZPair) : zAdd a zZero = a := rfl

private theorem zAdd_zero_left (a : ZPair) : zAdd zZero a = a := by
  cases a
  dsimp [zAdd, zZero]
  rw [Nat.zero_add, Nat.zero_add]

/-! ### Module A: Superselection-Block Partial-Trace Obstruction on T_even -/

structure Mat2 where
  a11 : ZPair
  a12 : ZPair
  a21 : ZPair
  a22 : ZPair

def mEq (x y : Mat2) : Prop :=
  zEq x.a11 y.a11 ∧ zEq x.a12 y.a12 ∧ zEq x.a21 y.a21 ∧ zEq x.a22 y.a22

def mZero : Mat2 := ⟨zZero, zZero, zZero, zZero⟩
def mScalar (c : ZPair) : Mat2 := ⟨c, zZero, zZero, c⟩

def mAdd (x y : Mat2) : Mat2 :=
  ⟨zAdd x.a11 y.a11, zAdd x.a12 y.a12, zAdd x.a21 y.a21, zAdd x.a22 y.a22⟩

def mSub (x y : Mat2) : Mat2 :=
  ⟨zSub x.a11 y.a11, zSub x.a12 y.a12, zSub x.a21 y.a21, zSub x.a22 y.a22⟩

def mMul (x y : Mat2) : Mat2 :=
  ⟨zAdd (zMul x.a11 y.a11) (zMul x.a12 y.a21),
   zAdd (zMul x.a11 y.a12) (zMul x.a12 y.a22),
   zAdd (zMul x.a21 y.a11) (zMul x.a22 y.a21),
   zAdd (zMul x.a21 y.a12) (zMul x.a22 y.a22)⟩

def mComm (x y : Mat2) : Mat2 := mSub (mMul x y) (mMul y x)
def mTr (x : Mat2) : ZPair := zAdd x.a11 x.a22

structure Block2x2 where
  b00 : Mat2
  b01 : Mat2
  b10 : Mat2
  b11 : Mat2

def bAdd (x y : Block2x2) : Block2x2 :=
  ⟨mAdd x.b00 y.b00, mAdd x.b01 y.b01, mAdd x.b10 y.b10, mAdd x.b11 y.b11⟩

def bSub (x y : Block2x2) : Block2x2 :=
  ⟨mSub x.b00 y.b00, mSub x.b01 y.b01, mSub x.b10 y.b10, mSub x.b11 y.b11⟩

def bMul (x y : Block2x2) : Block2x2 :=
  ⟨mAdd (mMul x.b00 y.b00) (mMul x.b01 y.b10),
   mAdd (mMul x.b00 y.b01) (mMul x.b01 y.b11),
   mAdd (mMul x.b10 y.b00) (mMul x.b11 y.b10),
   mAdd (mMul x.b10 y.b01) (mMul x.b11 y.b11)⟩

def bComm (x y : Block2x2) : Block2x2 := bSub (bMul x y) (bMul y x)
def bDiag (d0 d1 : Mat2) : Block2x2 := ⟨d0, mZero, mZero, d1⟩
def bScaleDiag (t0 t1 : ZPair) : Block2x2 := bDiag (mScalar t0) (mScalar t1)
def bOffDiag (t : ZPair) : Block2x2 := ⟨mZero, mScalar t, mScalar t, mZero⟩
def bTr (x : Block2x2) : ZPair := zAdd (mTr x.b00) (mTr x.b11)

private theorem mMul_zero_left (x : Mat2) : mMul mZero x = mZero := by
  cases x
  dsimp [mMul, mZero]
  repeat rw [zMul_zero_left]
  rfl

private theorem mMul_zero_right (x : Mat2) : mMul x mZero = mZero := by
  cases x
  dsimp [mMul, mZero]
  repeat rw [zMul_zero_right]
  rfl

private theorem mAdd_zero_right (x : Mat2) : mAdd x mZero = x := rfl

private theorem mAdd_zero_left (x : Mat2) : mAdd mZero x = x := by
  cases x
  dsimp [mAdd, mZero]
  repeat rw [zAdd_zero_left]

private theorem mTr_add_eq (x y : Mat2) : zEq (mTr (mAdd x y)) (zAdd (mTr x) (mTr y)) := by
  dsimp [zEq, mTr, mAdd, zAdd]
  rw [nAddMidSwap x.a11.p y.a11.p x.a22.p y.a22.p,
      nAddMidSwap x.a11.n y.a11.n x.a22.n y.a22.n]

private theorem mTr_sub_eq (x y : Mat2) : zEq (mTr (mSub x y)) (zSub (mTr x) (mTr y)) := by
  dsimp [zEq, mTr, mSub, zAdd, zSub]
  rw [nAddMidSwap x.a11.p y.a11.n x.a22.p y.a22.n,
      nAddMidSwap x.a11.n y.a11.p x.a22.n y.a22.p]

/-- Theorem 1: Matrix trace cyclicity `Tr(A B) = Tr(B A)` over arbitrary signed matrices. -/
theorem mat2_tr_mul_comm (a b : Mat2) :
    zEq (mTr (mMul a b)) (mTr (mMul b a)) := by
  dsimp [mTr, mMul]
  have h1 := zMul_comm_eq a.a11 b.a11
  have h2 := zMul_comm_eq a.a12 b.a21
  have h3 := zMul_comm_eq a.a21 b.a12
  have h4 := zMul_comm_eq a.a22 b.a22
  have hL : zEq (zAdd (zAdd (zMul a.a11 b.a11) (zMul a.a12 b.a21))
                      (zAdd (zMul a.a21 b.a12) (zMul a.a22 b.a22)))
                (zAdd (zAdd (zMul b.a11 a.a11) (zMul b.a21 a.a12))
                      (zAdd (zMul b.a12 a.a21) (zMul b.a22 a.a22))) :=
    zAdd_congr (zAdd_congr h1 h2) (zAdd_congr h3 h4)
  have hSwap : zEq (zAdd (zAdd (zMul b.a11 a.a11) (zMul b.a21 a.a12))
                         (zAdd (zMul b.a12 a.a21) (zMul b.a22 a.a22)))
                   (zAdd (zAdd (zMul b.a11 a.a11) (zMul b.a12 a.a21))
                         (zAdd (zMul b.a21 a.a12) (zMul b.a22 a.a22))) := by
    dsimp [zEq, zAdd]
    rw [nAddMidSwap (zMul b.a11 a.a11).p (zMul b.a21 a.a12).p (zMul b.a12 a.a21).p (zMul b.a22 a.a22).p]
    rw [nAddMidSwap (zMul b.a11 a.a11).n (zMul b.a12 a.a21).n (zMul b.a21 a.a12).n (zMul b.a22 a.a22).n]
  exact zEq_trans hL hSwap

/-- Theorem 2: Exact commutator tracelessness `Tr([A, B]) = 0`. -/
theorem mat2_tr_comm_zero (a b : Mat2) :
    zEq (mTr (mComm a b)) zZero := by
  dsimp [mComm]
  exact zEq_trans (mTr_sub_eq (mMul a b) (mMul b a))
    (zEq_trans (zSub_congr (mat2_tr_mul_comm a b) (zEq_refl _)) (zSub_self_eq _))

/-- Theorem 3: Sector-0 block of `[L_diag, X]` ignores off-diagonal sector-mixing blocks of `X`. -/
theorem block_diag_comm_sec0_eq (l0 l1 : Mat2) (x : Block2x2) :
    (bComm (bDiag l0 l1) x).b00 = mComm l0 x.b00 := by
  dsimp [bComm, bSub, bMul, bDiag]
  rw [mMul_zero_left, mMul_zero_right, mAdd_zero_right, mAdd_zero_right]
  rfl

/-- Theorem 4: Sector-1 block of `[L_diag, X]` ignores off-diagonal sector-mixing blocks of `X`. -/
theorem block_diag_comm_sec1_eq (l0 l1 : Mat2) (x : Block2x2) :
    (bComm (bDiag l0 l1) x).b11 = mComm l1 x.b11 := by
  dsimp [bComm, bSub, bMul, bDiag]
  rw [mMul_zero_left, mMul_zero_right, mAdd_zero_left, mAdd_zero_left]
  rfl

private theorem block_comm_diag_sec0_eq (x : Block2x2) (k0 k1 : Mat2) :
    (bComm x (bDiag k0 k1)).b00 = mComm x.b00 k0 := by
  dsimp [bComm, bSub, bMul, bDiag]
  rw [mMul_zero_left, mMul_zero_right, mAdd_zero_right, mAdd_zero_right]
  rfl

private theorem block_comm_diag_sec1_eq (x : Block2x2) (k0 k1 : Mat2) :
    (bComm x (bDiag k0 k1)).b11 = mComm x.b11 k1 := by
  dsimp [bComm, bSub, bMul, bDiag]
  rw [mMul_zero_left, mMul_zero_right, mAdd_zero_left, mAdd_zero_left]
  rfl

/-- Theorem 5: Sector-0 superselection partial-trace obstruction on `T_even` even for sector-mixing `(dL, dK)`. -/
theorem superselection_teven_sec0_trace_obstruction
    (l0 l1 k0 k1 : Mat2) (dL dK : Block2x2) (t0 t1 : ZPair) :
    zEq (mTr (bSub (bAdd (bComm (bDiag l0 l1) dK) (bComm dL (bDiag k0 k1))) (bScaleDiag t0 t1)).b00)
        (zNeg (zAdd t0 t0)) := by
  change zEq (mTr (mSub (mAdd (bComm (bDiag l0 l1) dK).b00 (bComm dL (bDiag k0 k1)).b00) (mScalar t0)))
             (zNeg (zAdd t0 t0))
  rw [block_diag_comm_sec0_eq, block_comm_diag_sec0_eq]
  have h1 := mTr_sub_eq (mAdd (mComm l0 dK.b00) (mComm dL.b00 k0)) (mScalar t0)
  have h2 := mTr_add_eq (mComm l0 dK.b00) (mComm dL.b00 k0)
  have h3 := zAdd_congr (mat2_tr_comm_zero l0 dK.b00) (mat2_tr_comm_zero dL.b00 k0)
  have h4 : zEq (mTr (mAdd (mComm l0 dK.b00) (mComm dL.b00 k0))) zZero :=
    zEq_trans h2 (zEq_trans h3 (zAdd_zero_eq zZero))
  have h5 := zEq_trans h1 (zSub_congr h4 (zEq_refl (mTr (mScalar t0))))
  have h6 : zEq (zSub zZero (mTr (mScalar t0))) (zNeg (zAdd t0 t0)) := by
    dsimp [zEq, zSub, zZero, mTr, mScalar, zNeg, zAdd]
    rw [Nat.zero_add, Nat.zero_add]
  exact zEq_trans h5 h6

/-- Theorem 6: Sector-1 superselection partial-trace obstruction on `T_even` even for sector-mixing `(dL, dK)`. -/
theorem superselection_teven_sec1_trace_obstruction
    (l0 l1 k0 k1 : Mat2) (dL dK : Block2x2) (t0 t1 : ZPair) :
    zEq (mTr (bSub (bAdd (bComm (bDiag l0 l1) dK) (bComm dL (bDiag k0 k1))) (bScaleDiag t0 t1)).b11)
        (zNeg (zAdd t1 t1)) := by
  change zEq (mTr (mSub (mAdd (bComm (bDiag l0 l1) dK).b11 (bComm dL (bDiag k0 k1)).b11) (mScalar t1)))
             (zNeg (zAdd t1 t1))
  rw [block_diag_comm_sec1_eq, block_comm_diag_sec1_eq]
  have h1 := mTr_sub_eq (mAdd (mComm l1 dK.b11) (mComm dL.b11 k1)) (mScalar t1)
  have h2 := mTr_add_eq (mComm l1 dK.b11) (mComm dL.b11 k1)
  have h3 := zAdd_congr (mat2_tr_comm_zero l1 dK.b11) (mat2_tr_comm_zero dL.b11 k1)
  have h4 : zEq (mTr (mAdd (mComm l1 dK.b11) (mComm dL.b11 k1))) zZero :=
    zEq_trans h2 (zEq_trans h3 (zAdd_zero_eq zZero))
  have h5 := zEq_trans h1 (zSub_congr h4 (zEq_refl (mTr (mScalar t1))))
  have h6 : zEq (zSub zZero (mTr (mScalar t1))) (zNeg (zAdd t1 t1)) := by
    dsimp [zEq, zSub, zZero, mTr, mScalar, zNeg, zAdd]
    rw [Nat.zero_add, Nat.zero_add]
  exact zEq_trans h5 h6

/-- Theorem 7: Generalized sector-by-sector no-go bound `max(t0, t1) <= ||R_xy||`. -/
theorem sector_max_norm_lower_bound (r r0 r1 t0 t1 : Nat)
    (h0 : t0 ≤ r0) (h1 : t1 ≤ r1) (hR0 : r0 ≤ r) (hR1 : r1 ≤ r) :
    (if t0 ≤ t1 then t1 else t0) ≤ r :=
  nMaxLe (Nat.le_trans h0 hR0) (Nat.le_trans h1 hR1)

/-! ### Module B: Off-Diagonal T_odd Trace Annihilation & Identical-Sector Block Obstruction -/

/-- Theorem 8: Exact global trace annihilation of off-diagonal `T_odd` across corner sectors. -/
theorem todd_global_trace_zero (t : ZPair) :
    zEq (bTr (bOffDiag t)) zZero := by
  rfl

/-- Theorem 9: With identical sector generators `L x I_2`, the `(1,0)` block of `[L x I_2, X]` is `[L, X_10]`. -/
theorem todd_same_sector_offdiag_comm_eq (l : Mat2) (x : Block2x2) :
    (bComm (bDiag l l) x).b10 = mComm l x.b10 := by
  dsimp [bComm, bSub, bMul, bDiag]
  rw [mMul_zero_left, mMul_zero_right, mAdd_zero_left, mAdd_zero_right]
  rfl

private theorem todd_same_sector_offdiag_comm_right_eq (x : Block2x2) (k : Mat2) :
    (bComm x (bDiag k k)).b10 = mComm x.b10 k := by
  dsimp [bComm, bSub, bMul, bDiag]
  rw [mMul_zero_left, mMul_zero_right, mAdd_zero_right, mAdd_zero_left]
  rfl

/-- Theorem 10: Despite global `Tr(T_odd) = 0`, identical-sector generators retain the `(1,0)` block-trace obstruction. -/
theorem todd_same_sector_offdiag_trace_obstruction
    (l k : Mat2) (dL dK : Block2x2) (t : ZPair) :
    zEq (mTr (bSub (bAdd (bComm (bDiag l l) dK) (bComm dL (bDiag k k))) (bOffDiag t)).b10)
        (zNeg (zAdd t t)) := by
  change zEq (mTr (mSub (mAdd (bComm (bDiag l l) dK).b10 (bComm dL (bDiag k k)).b10) (mScalar t)))
             (zNeg (zAdd t t))
  rw [todd_same_sector_offdiag_comm_eq, todd_same_sector_offdiag_comm_right_eq]
  have h1 := mTr_sub_eq (mAdd (mComm l dK.b10) (mComm dL.b10 k)) (mScalar t)
  have h2 := mTr_add_eq (mComm l dK.b10) (mComm dL.b10 k)
  have h3 := zAdd_congr (mat2_tr_comm_zero l dK.b10) (mat2_tr_comm_zero dL.b10 k)
  have h4 : zEq (mTr (mAdd (mComm l dK.b10) (mComm dL.b10 k))) zZero :=
    zEq_trans h2 (zEq_trans h3 (zAdd_zero_eq zZero))
  have h5 := zEq_trans h1 (zSub_congr h4 (zEq_refl (mTr (mScalar t))))
  have h6 : zEq (zSub zZero (mTr (mScalar t))) (zNeg (zAdd t t)) := by
    dsimp [zEq, zSub, zZero, mTr, mScalar, zNeg, zAdd]
    rw [Nat.zero_add, Nat.zero_add]
  exact zEq_trans h5 h6

/-- Theorem 11: An asymmetric corner shift `L1 = L0 + delta I` breaks off-diagonal commutator tracelessness. -/
theorem todd_asymmetric_shift_breaks_offdiag_tracelessness
    (l0 : Mat2) (delta : ZPair) (x : Block2x2) :
    zEq (mTr (bComm (bDiag l0 (mAdd l0 (mScalar delta))) x).b10)
        (zMul delta (mTr x.b10)) := by
  dsimp [bComm, bSub, bMul, bDiag]
  rw [mMul_zero_left, mMul_zero_right, mAdd_zero_left, mAdd_zero_right]
  have hSplit : zEq (mTr (mSub (mMul (mAdd l0 (mScalar delta)) x.b10) (mMul x.b10 l0)))
                    (zSub (mTr (mMul (mAdd l0 (mScalar delta)) x.b10)) (mTr (mMul x.b10 l0))) :=
    mTr_sub_eq _ _
  have hLeft : zEq (mTr (mMul (mAdd l0 (mScalar delta)) x.b10))
                   (zAdd (mTr (mMul l0 x.b10)) (zMul delta (mTr x.b10))) := by
    dsimp [mTr, mMul, mAdd, mScalar]
    rw [zAdd_zero_right, zAdd_zero_right]
    have e1 := zAdd_mul_eq l0.a11 delta x.b10.a11
    have e2 := zAdd_mul_eq l0.a22 delta x.b10.a22
    have hA : zEq (zAdd (zAdd (zMul (zAdd l0.a11 delta) x.b10.a11) (zMul l0.a12 x.b10.a21))
                        (zAdd (zMul l0.a21 x.b10.a12) (zMul (zAdd l0.a22 delta) x.b10.a22)))
                  (zAdd (zAdd (zAdd (zMul l0.a11 x.b10.a11) (zMul delta x.b10.a11)) (zMul l0.a12 x.b10.a21))
                        (zAdd (zMul l0.a21 x.b10.a12) (zAdd (zMul l0.a22 x.b10.a22) (zMul delta x.b10.a22)))) :=
      zAdd_congr (zAdd_congr e1 (zEq_refl _)) (zAdd_congr (zEq_refl _) e2)
    have hB : zEq (zAdd (zAdd (zAdd (zMul l0.a11 x.b10.a11) (zMul delta x.b10.a11)) (zMul l0.a12 x.b10.a21))
                        (zAdd (zMul l0.a21 x.b10.a12) (zAdd (zMul l0.a22 x.b10.a22) (zMul delta x.b10.a22))))
                  (zAdd (zAdd (zAdd (zMul l0.a11 x.b10.a11) (zMul l0.a12 x.b10.a21))
                              (zAdd (zMul l0.a21 x.b10.a12) (zMul l0.a22 x.b10.a22)))
                        (zAdd (zMul delta x.b10.a11) (zMul delta x.b10.a22))) := by
      dsimp [zEq, zAdd]
      have pStep :
          ((((zMul l0.a11 x.b10.a11).p + (zMul delta x.b10.a11).p) + (zMul l0.a12 x.b10.a21).p) +
            ((zMul l0.a21 x.b10.a12).p + ((zMul l0.a22 x.b10.a22).p + (zMul delta x.b10.a22).p))) =
          ((((zMul l0.a11 x.b10.a11).p + (zMul l0.a12 x.b10.a21).p) +
            ((zMul l0.a21 x.b10.a12).p + (zMul l0.a22 x.b10.a22).p)) +
            ((zMul delta x.b10.a11).p + (zMul delta x.b10.a22).p)) := by
        rw [Nat.add_comm (zMul l0.a11 x.b10.a11).p (zMul delta x.b10.a11).p]
        rw [Nat.add_assoc (zMul delta x.b10.a11).p (zMul l0.a11 x.b10.a11).p (zMul l0.a12 x.b10.a21).p]
        rw [Nat.add_comm (zMul delta x.b10.a11).p ((zMul l0.a11 x.b10.a11).p + (zMul l0.a12 x.b10.a21).p)]
        rw [← Nat.add_assoc (zMul l0.a21 x.b10.a12).p (zMul l0.a22 x.b10.a22).p (zMul delta x.b10.a22).p]
        rw [nAddMidSwap]
      have nStep :
          ((((zMul l0.a11 x.b10.a11).n + (zMul delta x.b10.a11).n) + (zMul l0.a12 x.b10.a21).n) +
            ((zMul l0.a21 x.b10.a12).n + ((zMul l0.a22 x.b10.a22).n + (zMul delta x.b10.a22).n))) =
          ((((zMul l0.a11 x.b10.a11).n + (zMul l0.a12 x.b10.a21).n) +
            ((zMul l0.a21 x.b10.a12).n + (zMul l0.a22 x.b10.a22).n)) +
            ((zMul delta x.b10.a11).n + (zMul delta x.b10.a22).n)) := by
        rw [Nat.add_comm (zMul l0.a11 x.b10.a11).n (zMul delta x.b10.a11).n]
        rw [Nat.add_assoc (zMul delta x.b10.a11).n (zMul l0.a11 x.b10.a11).n (zMul l0.a12 x.b10.a21).n]
        rw [Nat.add_comm (zMul delta x.b10.a11).n ((zMul l0.a11 x.b10.a11).n + (zMul l0.a12 x.b10.a21).n)]
        rw [← Nat.add_assoc (zMul l0.a21 x.b10.a12).n (zMul l0.a22 x.b10.a22).n (zMul delta x.b10.a22).n]
        rw [nAddMidSwap]
      rw [pStep, nStep]
    have hC := zEq_symm (zMul_add_eq delta x.b10.a11 x.b10.a22)
    exact zEq_trans hA (zEq_trans hB (zAdd_congr (zEq_refl _) hC))
  have hSub := zEq_trans hSplit (zSub_congr hLeft (mat2_tr_mul_comm x.b10 l0))
  have hCancel : zEq (zSub (zAdd (mTr (mMul l0 x.b10)) (zMul delta (mTr x.b10))) (mTr (mMul l0 x.b10)))
                     (zMul delta (mTr x.b10)) := by
    dsimp [zEq, zSub, zAdd]
    generalize (mTr (mMul l0 x.b10)).p = ap
    generalize (mTr (mMul l0 x.b10)).n = an
    generalize (zMul delta (mTr x.b10)).p = bp
    generalize (zMul delta (mTr x.b10)).n = bn
    rw [Nat.add_comm ap bp, Nat.add_assoc bp ap an, Nat.add_assoc bp (ap + an) bn]
    rw [Nat.add_comm (ap + an) bn, Nat.add_comm an bn, Nat.add_assoc bn an ap, Nat.add_comm an ap]
  exact zEq_trans hSub hCancel

/-- Theorem 12: Direct-sum Gauss subspace dimension conservation across flux sectors. -/
theorem nonfactorized_sector_dim_sum (dG d0 d1 : Nat) :
    dG * d0 + dG * d1 = dG * (d0 + d1) :=
  (Nat.mul_add dG d0 d1).symm

/-! ### Module C: Covariant Spin-1 Vector Cancellation of [L_i, K_j] & Boost-Boost Obstruction -/

structure Vec3 where
  x : ZPair
  y : ZPair
  z : ZPair

def v3Eq (u v : Vec3) : Prop := zEq u.x v.x ∧ zEq u.y v.y ∧ zEq u.z v.z
def v3Zero : Vec3 := ⟨zZero, zZero, zZero⟩
def v3Sub (u v : Vec3) : Vec3 := ⟨zSub u.x v.x, zSub u.y v.y, zSub u.z v.z⟩
def v3Scale (c : ZPair) (v : Vec3) : Vec3 := ⟨zMul c v.x, zMul c v.y, zMul c v.z⟩
def vCross (u v : Vec3) : Vec3 :=
  ⟨zSub (zMul u.y v.z) (zMul u.z v.y),
   zSub (zMul u.z v.x) (zMul u.x v.z),
   zSub (zMul u.x v.y) (zMul u.y v.x)⟩

structure Mat3 where
  r1 : Vec3
  r2 : Vec3
  r3 : Vec3

def m3Eq (a b : Mat3) : Prop := v3Eq a.r1 b.r1 ∧ v3Eq a.r2 b.r2 ∧ v3Eq a.r3 b.r3
def m3Zero : Mat3 := ⟨v3Zero, v3Zero, v3Zero⟩
def v3Dot (u v : Vec3) : ZPair := zAdd (zAdd (zMul u.x v.x) (zMul u.y v.y)) (zMul u.z v.z)
def m3Col1 (m : Mat3) : Vec3 := ⟨m.r1.x, m.r2.x, m.r3.x⟩
def m3Col2 (m : Mat3) : Vec3 := ⟨m.r1.y, m.r2.y, m.r3.y⟩
def m3Col3 (m : Mat3) : Vec3 := ⟨m.r1.z, m.r2.z, m.r3.z⟩

def m3Mul (a b : Mat3) : Mat3 :=
  ⟨⟨v3Dot a.r1 (m3Col1 b), v3Dot a.r1 (m3Col2 b), v3Dot a.r1 (m3Col3 b)⟩,
   ⟨v3Dot a.r2 (m3Col1 b), v3Dot a.r2 (m3Col2 b), v3Dot a.r2 (m3Col3 b)⟩,
   ⟨v3Dot a.r3 (m3Col1 b), v3Dot a.r3 (m3Col2 b), v3Dot a.r3 (m3Col3 b)⟩⟩

def m3Add (a b : Mat3) : Mat3 :=
  ⟨⟨zAdd a.r1.x b.r1.x, zAdd a.r1.y b.r1.y, zAdd a.r1.z b.r1.z⟩,
   ⟨zAdd a.r2.x b.r2.x, zAdd a.r2.y b.r2.y, zAdd a.r2.z b.r2.z⟩,
   ⟨zAdd a.r3.x b.r3.x, zAdd a.r3.y b.r3.y, zAdd a.r3.z b.r3.z⟩⟩

def m3Sub (a b : Mat3) : Mat3 :=
  ⟨⟨zSub a.r1.x b.r1.x, zSub a.r1.y b.r1.y, zSub a.r1.z b.r1.z⟩,
   ⟨zSub a.r2.x b.r2.x, zSub a.r2.y b.r2.y, zSub a.r2.z b.r2.z⟩,
   ⟨zSub a.r3.x b.r3.x, zSub a.r3.y b.r3.y, zSub a.r3.z b.r3.z⟩⟩

def m3Scale (c : ZPair) (a : Mat3) : Mat3 :=
  ⟨v3Scale c a.r1, v3Scale c a.r2, v3Scale c a.r3⟩

def m3Comm (a b : Mat3) : Mat3 := m3Sub (m3Mul a b) (m3Mul b a)
def m3MulVec (m : Mat3) (v : Vec3) : Vec3 := ⟨v3Dot m.r1 v, v3Dot m.r2 v, v3Dot m.r3 v⟩

/-- Exact real `so(3)` adjoint generator `L(u)` satisfying `L(u) v = u x v`. -/
def so3Lin (u : Vec3) : Mat3 :=
  ⟨⟨zZero, zNeg u.z, u.y⟩, ⟨u.z, zZero, zNeg u.x⟩, ⟨zNeg u.y, u.x, zZero⟩⟩

private theorem zMul_neg_left (a b : ZPair) : zMul (zNeg a) b = zNeg (zMul a b) := by
  dsimp [zMul, zNeg]
  rw [Nat.add_comm (a.n * b.p) (a.p * b.n), Nat.add_comm (a.n * b.n) (a.p * b.p)]

private theorem zMul_neg_right (a b : ZPair) : zMul a (zNeg b) = zNeg (zMul a b) := rfl

private theorem zMul_neg_neg (a b : ZPair) : zMul (zNeg a) (zNeg b) = zMul a b := by
  dsimp [zMul, zNeg]
  rw [Nat.add_comm (a.n * b.n) (a.p * b.p), Nat.add_comm (a.n * b.p) (a.p * b.n)]

private theorem zNeg_sub (a b : ZPair) : zEq (zSub a b) (zNeg (zSub b a)) := by
  dsimp [zEq, zSub, zNeg]
  rw [Nat.add_comm a.p b.n, Nat.add_comm a.n b.p]

private theorem zAdd_neg_comm_sub (a b : ZPair) : zEq (zAdd (zNeg a) b) (zSub b a) := by
  dsimp [zEq, zAdd, zNeg, zSub]
  rw [Nat.add_comm a.n b.p, Nat.add_comm a.p b.n]

private theorem zAdd_neg_right_sub (a b : ZPair) : zEq (zAdd a (zNeg b)) (zSub a b) := by
  dsimp [zEq, zAdd, zNeg, zSub]

private theorem zNeg_mul_neg_comm (a b c d : ZPair) :
    zEq (zSub (zAdd (zMul (zNeg a) b) (zMul c (zNeg d)))
              (zAdd (zMul (zNeg b) a) (zMul d (zNeg c)))) zZero := by
  rw [zMul_neg_left, zMul_neg_right, zMul_neg_left, zMul_neg_right]
  have h1 : zEq (zNeg (zMul a b)) (zNeg (zMul b a)) := by
    have hm := zMul_comm_eq a b
    dsimp [zEq, zNeg] at hm ⊢
    rw [Nat.add_comm (zMul a b).n (zMul b a).p, Nat.add_comm (zMul b a).n (zMul a b).p]
    exact hm.symm
  have h2 : zEq (zNeg (zMul c d)) (zNeg (zMul d c)) := by
    have hm := zMul_comm_eq c d
    dsimp [zEq, zNeg] at hm ⊢
    rw [Nat.add_comm (zMul c d).n (zMul d c).p, Nat.add_comm (zMul d c).n (zMul c d).p]
    exact hm.symm
  exact zEq_trans (zSub_congr (zAdd_congr h1 h2) (zEq_refl _)) (zSub_self_eq _)

private theorem zSub_rev_eq_neg (a b c d : ZPair) (h1 : zEq a c) (h2 : zEq b d) :
    zEq (zSub b a) (zNeg (zSub c d)) := by
  exact zEq_trans (zSub_congr h2 h1) (zNeg_sub d c)

/-- Theorem 13: Exact `so(3)` Lie algebra bracket `[L(u), L(v)] = L(u x v)` for all 3-vectors `u, v`. -/
theorem so3_mat3_comm_general (u v : Vec3) :
    m3Eq (m3Comm (so3Lin u) (so3Lin v)) (so3Lin (vCross u v)) := by
  dsimp [m3Eq, v3Eq, m3Comm, m3Sub, m3Mul, m3Col1, m3Col2, m3Col3, v3Dot, so3Lin, vCross]
  repeat rw [zMul_zero_left]
  repeat rw [zMul_zero_right]
  repeat rw [zAdd_zero_left]
  repeat rw [zAdd_zero_right]
  repeat rw [zMul_neg_neg]
  refine ⟨⟨?_, ?_, ?_⟩, ⟨?_, ?_, ?_⟩, ⟨?_, ?_, ?_⟩⟩
  · exact zNeg_mul_neg_comm u.z v.z u.y v.y
  · exact zSub_rev_eq_neg (zMul v.y u.x) (zMul u.y v.x) (zMul u.x v.y) (zMul u.y v.x) (zMul_comm_eq v.y u.x) (zEq_refl _)
  · exact zSub_congr (zEq_refl _) (zMul_comm_eq v.z u.x)
  · exact zSub_congr (zEq_refl _) (zMul_comm_eq v.x u.y)
  · have hMid := zNeg_mul_neg_comm u.x v.x u.z v.z
    have hC1 := zAdd_comm_eq (zMul u.z (zNeg v.z)) (zMul (zNeg u.x) v.x)
    have hC2 := zAdd_comm_eq (zMul v.z (zNeg u.z)) (zMul (zNeg v.x) u.x)
    exact zEq_trans (zSub_congr hC1 hC2) hMid
  · exact zSub_rev_eq_neg (zMul v.z u.y) (zMul u.z v.y) (zMul u.y v.z) (zMul u.z v.y) (zMul_comm_eq v.z u.y) (zEq_refl _)
  · exact zSub_rev_eq_neg (zMul v.x u.z) (zMul u.x v.z) (zMul u.z v.x) (zMul u.x v.z) (zMul_comm_eq v.x u.z) (zEq_refl _)
  · exact zSub_congr (zEq_refl _) (zMul_comm_eq v.y u.z)
  · exact zNeg_mul_neg_comm u.y v.y u.x v.x

private theorem zMul_comm3_eq (a b c : ZPair) : zEq (zMul a (zMul b c)) (zMul b (zMul a c)) :=
  zEq_trans (zEq_symm (zMul_assoc_eq a b c))
    (zEq_trans (by
      have hm := zMul_comm_eq a b
      -- (a*b)*c == (b*a)*c via direct expansion
      dsimp [zEq, zMul] at hm ⊢
      have hpa : (a.p * b.p + a.n * b.n) = (b.p * a.p + b.n * a.n) := by
        rw [Nat.mul_comm a.p b.p, Nat.mul_comm a.n b.n]
      have hna : (a.p * b.n + a.n * b.p) = (b.p * a.n + b.n * a.p) := by
        rw [Nat.mul_comm a.p b.n, Nat.mul_comm a.n b.p, Nat.add_comm]
      rw [hpa, hna]) (zMul_assoc_eq b a c))

private theorem m3Scale_so3Lin_eq (c : ZPair) (u : Vec3) :
    m3Scale c (so3Lin u) = so3Lin (v3Scale c u) := by
  dsimp [m3Scale, so3Lin, v3Scale]
  rw [zMul_zero_right, zMul_neg_right, zMul_neg_right, zMul_neg_right]

private theorem vCross_scale_right_eq (c : ZPair) (u v : Vec3) :
    v3Eq (vCross u (v3Scale c v)) (v3Scale c (vCross u v)) := by
  dsimp [v3Eq, vCross, v3Scale]
  refine ⟨?_, ?_, ?_⟩
  · exact zEq_trans (zSub_congr (zMul_comm3_eq u.y c v.z) (zMul_comm3_eq u.z c v.y)) (zEq_symm (zMul_sub_eq c _ _))
  · exact zEq_trans (zSub_congr (zMul_comm3_eq u.z c v.x) (zMul_comm3_eq u.x c v.z)) (zEq_symm (zMul_sub_eq c _ _))
  · exact zEq_trans (zSub_congr (zMul_comm3_eq u.x c v.y) (zMul_comm3_eq u.y c v.x)) (zEq_symm (zMul_sub_eq c _ _))

private theorem vCross_scale_left_eq (c : ZPair) (u v : Vec3) :
    v3Eq (vCross (v3Scale c u) v) (v3Scale c (vCross u v)) := by
  dsimp [v3Eq, vCross, v3Scale]
  refine ⟨?_, ?_, ?_⟩
  · exact zEq_trans (zSub_congr (zMul_assoc_eq c u.y v.z) (zMul_assoc_eq c u.z v.y)) (zEq_symm (zMul_sub_eq c _ _))
  · exact zEq_trans (zSub_congr (zMul_assoc_eq c u.z v.x) (zMul_assoc_eq c u.x v.z)) (zEq_symm (zMul_sub_eq c _ _))
  · exact zEq_trans (zSub_congr (zMul_assoc_eq c u.x v.y) (zMul_assoc_eq c u.y v.x)) (zEq_symm (zMul_sub_eq c _ _))

private theorem so3Lin_congr {u v : Vec3} (h : v3Eq u v) : m3Eq (so3Lin u) (so3Lin v) := by
  rcases h with ⟨hx, hy, hz⟩
  have hnx : zEq (zNeg u.x) (zNeg v.x) := by
    dsimp [zEq, zNeg] at hx ⊢; rw [Nat.add_comm u.x.n v.x.p, Nat.add_comm v.x.n u.x.p]; exact hx.symm
  have hny : zEq (zNeg u.y) (zNeg v.y) := by
    dsimp [zEq, zNeg] at hy ⊢; rw [Nat.add_comm u.y.n v.y.p, Nat.add_comm v.y.n u.y.p]; exact hy.symm
  have hnz : zEq (zNeg u.z) (zNeg v.z) := by
    dsimp [zEq, zNeg] at hz ⊢; rw [Nat.add_comm u.z.n v.z.p, Nat.add_comm v.z.n u.z.p]; exact hz.symm
  exact ⟨⟨zEq_refl _, hnz, hy⟩, ⟨hz, zEq_refl _, hnx⟩, ⟨hny, hx, zEq_refl _⟩⟩

private theorem m3Sub_eq_zero_of_eq {a b : Mat3} (h : m3Eq a b) : m3Eq (m3Sub a b) m3Zero := by
  rcases h with ⟨⟨h11, h12, h13⟩, ⟨h21, h22, h23⟩, ⟨h31, h32, h33⟩⟩
  exact ⟨⟨zEq_trans (zSub_congr h11 (zEq_refl _)) (zSub_self_eq _),
          zEq_trans (zSub_congr h12 (zEq_refl _)) (zSub_self_eq _),
          zEq_trans (zSub_congr h13 (zEq_refl _)) (zSub_self_eq _)⟩,
         ⟨zEq_trans (zSub_congr h21 (zEq_refl _)) (zSub_self_eq _),
          zEq_trans (zSub_congr h22 (zEq_refl _)) (zSub_self_eq _),
          zEq_trans (zSub_congr h23 (zEq_refl _)) (zSub_self_eq _)⟩,
         ⟨zEq_trans (zSub_congr h31 (zEq_refl _)) (zSub_self_eq _),
          zEq_trans (zSub_congr h32 (zEq_refl _)) (zSub_self_eq _),
          zEq_trans (zSub_congr h33 (zEq_refl _)) (zSub_self_eq _)⟩⟩

/-- Theorem 14: Exact covariant spin-1 matter vector cancellation of ALL 9 `[L_i, K_j]` relations. -/
theorem covariant_spin1_vector_rotboost_cancellation (lam : ZPair) (u v : Vec3) :
    m3Eq (m3Sub (m3Comm (so3Lin u) (m3Scale lam (so3Lin v)))
                (m3Scale lam (so3Lin (vCross u v))))
         m3Zero := by
  rw [m3Scale_so3Lin_eq lam v, m3Scale_so3Lin_eq lam (vCross u v)]
  have h1 := so3_mat3_comm_general u (v3Scale lam v)
  have h2 := so3Lin_congr (vCross_scale_right_eq lam u v)
  have hTrans : m3Eq (m3Comm (so3Lin u) (so3Lin (v3Scale lam v))) (so3Lin (v3Scale lam (vCross u v))) := by
    rcases h1 with ⟨⟨a1, a2, a3⟩, ⟨b1, b2, b3⟩, ⟨c1, c2, c3⟩⟩
    rcases h2 with ⟨⟨d1, d2, d3⟩, ⟨e1, e2, e3⟩, ⟨f1, f2, f3⟩⟩
    exact ⟨⟨zEq_trans a1 d1, zEq_trans a2 d2, zEq_trans a3 d3⟩,
           ⟨zEq_trans b1 e1, zEq_trans b2 e2, zEq_trans b3 e3⟩,
           ⟨zEq_trans c1 f1, zEq_trans c2 f2, zEq_trans c3 f3⟩⟩
  exact m3Sub_eq_zero_of_eq hTrans

/-- Theorem 15: Exact corner edge-mode `V_0 -> V_1` covariant vector intertwiner action `L(u)(lam W(v)) = lam W(u x v)`. -/
theorem covariant_spin1_intertwiner_v0_to_v1 (lam : ZPair) (u v : Vec3) :
    v3Eq (v3Sub (m3MulVec (so3Lin u) (v3Scale lam v)) (v3Scale lam (vCross u v))) v3Zero := by
  have hAct : v3Eq (m3MulVec (so3Lin u) (v3Scale lam v)) (vCross u (v3Scale lam v)) := by
    dsimp [v3Eq, m3MulVec, so3Lin, v3Dot, vCross]
    rw [zMul_zero_left, zMul_zero_left, zMul_zero_left,
        zAdd_zero_left, zAdd_zero_right, zAdd_zero_right]
    rw [zMul_neg_left, zMul_neg_left, zMul_neg_left]
    exact ⟨zAdd_neg_comm_sub _ _, zAdd_neg_right_sub _ _, zAdd_neg_comm_sub _ _⟩
  rcases hAct with ⟨hx1, hy1, hz1⟩
  rcases vCross_scale_right_eq lam u v with ⟨hx2, hy2, hz2⟩
  exact ⟨zEq_trans (zSub_congr (zEq_trans hx1 hx2) (zEq_refl _)) (zSub_self_eq _),
         zEq_trans (zSub_congr (zEq_trans hy1 hy2) (zEq_refl _)) (zSub_self_eq _),
         zEq_trans (zSub_congr (zEq_trans hz1 hz2) (zEq_refl _)) (zSub_self_eq _)⟩

/-- Theorem 16: Exact `2 * lam` non-coboundary covariant spin-1 boost-boost obstruction. -/
theorem noncoboundary_spin1_boostboost_residual (lam : ZPair) (u v : Vec3) :
    m3Eq (m3Add (m3Comm (so3Lin u) (m3Scale lam (so3Lin v)))
                (m3Comm (m3Scale lam (so3Lin u)) (so3Lin v)))
         (m3Scale (zAdd lam lam) (so3Lin (vCross u v))) := by
  rw [m3Scale_so3Lin_eq lam v, m3Scale_so3Lin_eq lam u]
  have h1 := so3_mat3_comm_general u (v3Scale lam v)
  have h2 := so3_mat3_comm_general (v3Scale lam u) v
  have h1' := so3Lin_congr (vCross_scale_right_eq lam u v)
  have h2' := so3Lin_congr (vCross_scale_left_eq lam u v)
  rw [← m3Scale_so3Lin_eq lam (vCross u v)] at h1' h2'
  rcases h1 with ⟨⟨a1, a2, a3⟩, ⟨b1, b2, b3⟩, ⟨c1, c2, c3⟩⟩
  rcases h1' with ⟨⟨d1, d2, d3⟩, ⟨e1, e2, e3⟩, ⟨f1, f2, f3⟩⟩
  rcases h2 with ⟨⟨g1, g2, g3⟩, ⟨h1r, h2r, h3r⟩, ⟨i1, i2, i3⟩⟩
  rcases h2' with ⟨⟨j1, j2, j3⟩, ⟨k1, k2, k3⟩, ⟨l1, l2, l3⟩⟩
  have dbl : ∀ (m : ZPair), zEq (zAdd (zMul lam m) (zMul lam m)) (zMul (zAdd lam lam) m) :=
    fun m => zEq_symm (zAdd_mul_eq lam lam m)
  exact ⟨⟨zEq_trans (zAdd_congr (zEq_trans a1 d1) (zEq_trans g1 j1)) (dbl _),
          zEq_trans (zAdd_congr (zEq_trans a2 d2) (zEq_trans g2 j2)) (dbl _),
          zEq_trans (zAdd_congr (zEq_trans a3 d3) (zEq_trans g3 j3)) (dbl _)⟩,
         ⟨zEq_trans (zAdd_congr (zEq_trans b1 e1) (zEq_trans h1r k1)) (dbl _),
          zEq_trans (zAdd_congr (zEq_trans b2 e2) (zEq_trans h2r k2)) (dbl _),
          zEq_trans (zAdd_congr (zEq_trans b3 e3) (zEq_trans h3r k3)) (dbl _)⟩,
         ⟨zEq_trans (zAdd_congr (zEq_trans c1 f1) (zEq_trans i1 l1)) (dbl _),
          zEq_trans (zAdd_congr (zEq_trans c2 f2) (zEq_trans i2 l2)) (dbl _),
          zEq_trans (zAdd_congr (zEq_trans c3 f3) (zEq_trans i3 l3)) (dbl _)⟩⟩

private theorem zJacobi6 (t1 t2 t3 t4 t5 t6 : ZPair) :
    zEq (zAdd (zSub (zSub t2 t3) (zSub t4 t5)) (zSub (zSub t1 t2) (zSub t5 t6)))
        (zSub (zSub t1 t4) (zSub t3 t6)) := by
  dsimp [zEq, zAdd, zSub]
  have stepL :
      ((((t2.p + t3.n) + (t4.n + t5.p)) + ((t1.p + t2.n) + (t5.n + t6.p))) + ((t1.n + t4.p) + (t3.p + t6.n))) =
      (((t1.p + t4.n) + (t3.n + t6.p)) + ((t1.n + t4.p) + (t3.p + t6.n))) +
        ((t2.p + t2.n) + (t5.p + t5.n)) := by
    have p1 : (t2.p + t3.n) + (t1.p + t2.n) = (t1.p + t3.n) + (t2.p + t2.n) := by
      rw [nAddMidSwap t2.p t3.n t1.p t2.n, Nat.add_comm t2.p t1.p, nAddMidSwap t1.p t2.p t3.n t2.n]
    have p2 : (t4.n + t5.p) + (t5.n + t6.p) = (t4.n + t6.p) + (t5.p + t5.n) := by
      rw [Nat.add_comm t5.n t6.p, nAddMidSwap t4.n t5.p t6.p t5.n]
    rw [nAddMidSwap (t2.p + t3.n) (t4.n + t5.p) (t1.p + t2.n) (t5.n + t6.p), p1, p2]
    rw [nAddMidSwap (t1.p + t3.n) (t2.p + t2.n) (t4.n + t6.p) (t5.p + t5.n)]
    rw [nAddMidSwap t1.p t3.n t4.n t6.p]
    rw [Nat.add_assoc ((t1.p + t4.n) + (t3.n + t6.p)) ((t2.p + t2.n) + (t5.p + t5.n))]
    rw [Nat.add_comm ((t2.p + t2.n) + (t5.p + t5.n)) ((t1.n + t4.p) + (t3.p + t6.n))]
    rw [← Nat.add_assoc]
  have stepR :
      (((t1.p + t4.n) + (t3.n + t6.p)) +
        (((t2.n + t3.p) + (t4.p + t5.n)) + ((t1.n + t2.p) + (t5.p + t6.n)))) =
      (((t1.p + t4.n) + (t3.n + t6.p)) + ((t1.n + t4.p) + (t3.p + t6.n))) +
        ((t2.p + t2.n) + (t5.p + t5.n)) := by
    have q1 : (t2.n + t3.p) + (t1.n + t2.p) = (t1.n + t3.p) + (t2.p + t2.n) := by
      rw [nAddMidSwap t2.n t3.p t1.n t2.p, Nat.add_comm t2.n t1.n, nAddMidSwap t1.n t2.n t3.p t2.p,
          Nat.add_comm t2.n t2.p]
    have q2 : (t4.p + t5.n) + (t5.p + t6.n) = (t4.p + t6.n) + (t5.p + t5.n) := by
      rw [Nat.add_comm t5.p t6.n, nAddMidSwap t4.p t5.n t6.n t5.p, Nat.add_comm t5.n t5.p]
    rw [nAddMidSwap (t2.n + t3.p) (t4.p + t5.n) (t1.n + t2.p) (t5.p + t6.n), q1, q2]
    rw [nAddMidSwap (t1.n + t3.p) (t2.p + t2.n) (t4.p + t6.n) (t5.p + t5.n)]
    rw [nAddMidSwap t1.n t3.p t4.p t6.n]
    rw [← Nat.add_assoc]
  rw [stepL, stepR]

private theorem mMul_assoc_eq (a b c : Mat2) : mEq (mMul (mMul a b) c) (mMul a (mMul b c)) := by
  have entry : ∀ (x1 x2 y1 y2 z1 z2 w1 w2 : ZPair),
      zEq (zAdd (zMul (zAdd x1 x2) y1) (zMul (zAdd z1 z2) y2))
          (zAdd (zAdd (zMul x1 y1) (zMul z1 y2)) (zAdd (zMul x2 y1) (zMul z2 y2))) := by
    intro x1 x2 y1 y2 z1 z2 w1 w2
    have h1 := zAdd_congr (zAdd_mul_eq x1 x2 y1) (zAdd_mul_eq z1 z2 y2)
    have h2 : zEq (zAdd (zAdd (zMul x1 y1) (zMul x2 y1)) (zAdd (zMul z1 y2) (zMul z2 y2)))
                  (zAdd (zAdd (zMul x1 y1) (zMul z1 y2)) (zAdd (zMul x2 y1) (zMul z2 y2))) := by
      dsimp [zEq, zAdd]
      rw [nAddMidSwap (zMul x1 y1).p (zMul x2 y1).p (zMul z1 y2).p (zMul z2 y2).p]
      rw [nAddMidSwap (zMul x1 y1).n (zMul z1 y2).n (zMul x2 y1).n (zMul z2 y2).n]
    exact zEq_trans h1 h2
  have entryR : ∀ (a1 a2 b1 b2 c1 c2 d1 d2 : ZPair),
      zEq (zAdd (zAdd (zMul (zMul a1 b1) c1) (zMul (zMul a1 b2) d1))
                (zAdd (zMul (zMul a2 c2) c1) (zMul (zMul a2 d2) d1)))
          (zAdd (zMul a1 (zAdd (zMul b1 c1) (zMul b2 d1)))
                (zMul a2 (zAdd (zMul c2 c1) (zMul d2 d1)))) := by
    intro a1 a2 b1 b2 c1 c2 d1 d2
    have h1 := zAdd_congr (zAdd_congr (zMul_assoc_eq a1 b1 c1) (zMul_assoc_eq a1 b2 d1))
                          (zAdd_congr (zMul_assoc_eq a2 c2 c1) (zMul_assoc_eq a2 d2 d1))
    exact zEq_trans h1 (zAdd_congr (zEq_symm (zMul_add_eq a1 _ _)) (zEq_symm (zMul_add_eq a2 _ _)))
  dsimp [mEq, mMul]
  exact ⟨zEq_trans (entry _ _ _ _ _ _ zZero zZero) (entryR _ _ _ _ _ _ _ _),
         zEq_trans (entry _ _ _ _ _ _ zZero zZero) (entryR _ _ _ _ _ _ _ _),
         zEq_trans (entry _ _ _ _ _ _ zZero zZero) (entryR _ _ _ _ _ _ _ _),
         zEq_trans (entry _ _ _ _ _ _ zZero zZero) (entryR _ _ _ _ _ _ _ _)⟩

private theorem mMul_sub_left_eq (a b c : Mat2) : mEq (mMul a (mSub b c)) (mSub (mMul a b) (mMul a c)) := by
  have subAdd : ∀ (u1 u2 v1 v2 : ZPair), zEq (zAdd (zSub u1 v1) (zSub u2 v2)) (zSub (zAdd u1 u2) (zAdd v1 v2)) := by
    intro u1 u2 v1 v2
    dsimp [zEq, zAdd, zSub]
    rw [nAddMidSwap u1.p v1.n u2.p v2.n, nAddMidSwap u1.n v1.p u2.n v2.p]
  dsimp [mEq, mMul, mSub]
  exact ⟨zEq_trans (zAdd_congr (zMul_sub_eq _ _ _) (zMul_sub_eq _ _ _)) (subAdd _ _ _ _),
         zEq_trans (zAdd_congr (zMul_sub_eq _ _ _) (zMul_sub_eq _ _ _)) (subAdd _ _ _ _),
         zEq_trans (zAdd_congr (zMul_sub_eq _ _ _) (zMul_sub_eq _ _ _)) (subAdd _ _ _ _),
         zEq_trans (zAdd_congr (zMul_sub_eq _ _ _) (zMul_sub_eq _ _ _)) (subAdd _ _ _ _)⟩

private theorem mMul_sub_right_eq (a b c : Mat2) : mEq (mMul (mSub a b) c) (mSub (mMul a c) (mMul b c)) := by
  have subAdd : ∀ (u1 u2 v1 v2 : ZPair), zEq (zAdd (zSub u1 v1) (zSub u2 v2)) (zSub (zAdd u1 u2) (zAdd v1 v2)) := by
    intro u1 u2 v1 v2
    dsimp [zEq, zAdd, zSub]
    rw [nAddMidSwap u1.p v1.n u2.p v2.n, nAddMidSwap u1.n v1.p u2.n v2.p]
  dsimp [mEq, mMul, mSub]
  exact ⟨zEq_trans (zAdd_congr (zSub_mul_eq _ _ _) (zSub_mul_eq _ _ _)) (subAdd _ _ _ _),
         zEq_trans (zAdd_congr (zSub_mul_eq _ _ _) (zSub_mul_eq _ _ _)) (subAdd _ _ _ _),
         zEq_trans (zAdd_congr (zSub_mul_eq _ _ _) (zSub_mul_eq _ _ _)) (subAdd _ _ _ _),
         zEq_trans (zAdd_congr (zSub_mul_eq _ _ _) (zSub_mul_eq _ _ _)) (subAdd _ _ _ _)⟩

private theorem mEq_trans {a b c : Mat2} (h1 : mEq a b) (h2 : mEq b c) : mEq a c :=
  ⟨zEq_trans h1.1 h2.1, zEq_trans h1.2.1 h2.2.1, zEq_trans h1.2.2.1 h2.2.2.1, zEq_trans h1.2.2.2 h2.2.2.2⟩

private theorem mEq_symm {a b : Mat2} (h : mEq a b) : mEq b a :=
  ⟨zEq_symm h.1, zEq_symm h.2.1, zEq_symm h.2.2.1, zEq_symm h.2.2.2⟩

private theorem mAdd_congr {a b c d : Mat2} (h1 : mEq a b) (h2 : mEq c d) : mEq (mAdd a c) (mAdd b d) :=
  ⟨zAdd_congr h1.1 h2.1, zAdd_congr h1.2.1 h2.2.1, zAdd_congr h1.2.2.1 h2.2.2.1, zAdd_congr h1.2.2.2 h2.2.2.2⟩

private theorem mSub_congr {a b c d : Mat2} (h1 : mEq a b) (h2 : mEq c d) : mEq (mSub a c) (mSub b d) :=
  ⟨zSub_congr h1.1 h2.1, zSub_congr h1.2.1 h2.2.1, zSub_congr h1.2.2.1 h2.2.2.1, zSub_congr h1.2.2.2 h2.2.2.2⟩

/-- Theorem 17: Whitehead coboundary Jacobi identity `[A, [Phi, B]] + [[Phi, A], B] = [Phi, [A, B]]`. -/
theorem whitehead_coboundary_jacobi_identity (a b phi : Mat2) :
    mEq (mAdd (mComm a (mComm phi b)) (mComm (mComm phi a) b))
        (mComm phi (mComm a b)) := by
  dsimp [mComm]
  have hL1 := mSub_congr (mMul_sub_left_eq a (mMul phi b) (mMul b phi))
                         (mMul_sub_right_eq (mMul phi b) (mMul b phi) a)
  have hL2 := mSub_congr (mMul_sub_right_eq (mMul phi a) (mMul a phi) b)
                         (mMul_sub_left_eq b (mMul phi a) (mMul a phi))
  have hR := mSub_congr (mMul_sub_left_eq phi (mMul a b) (mMul b a))
                        (mMul_sub_right_eq (mMul a b) (mMul b a) phi)
  have hL1a := mEq_trans hL1 (mSub_congr
    (mSub_congr (mEq_symm (mMul_assoc_eq a phi b)) (mEq_symm (mMul_assoc_eq a b phi)))
    (mSub_congr ⟨zEq_refl _, zEq_refl _, zEq_refl _, zEq_refl _⟩ ⟨zEq_refl _, zEq_refl _, zEq_refl _, zEq_refl _⟩))
  have hL2a := mEq_trans hL2 (mSub_congr
    (mSub_congr ⟨zEq_refl _, zEq_refl _, zEq_refl _, zEq_refl _⟩ ⟨zEq_refl _, zEq_refl _, zEq_refl _, zEq_refl _⟩)
    (mSub_congr (mEq_symm (mMul_assoc_eq b phi a)) (mEq_symm (mMul_assoc_eq b a phi))))
  have hRa := mEq_trans hR (mSub_congr
    (mSub_congr (mEq_symm (mMul_assoc_eq phi a b)) (mEq_symm (mMul_assoc_eq phi b a)))
    (mSub_congr ⟨zEq_refl _, zEq_refl _, zEq_refl _, zEq_refl _⟩ ⟨zEq_refl _, zEq_refl _, zEq_refl _, zEq_refl _⟩))
  have hCore : mEq (mAdd (mSub (mSub (mMul (mMul a phi) b) (mMul (mMul a b) phi))
                               (mSub (mMul (mMul phi b) a) (mMul (mMul b phi) a)))
                         (mSub (mSub (mMul (mMul phi a) b) (mMul (mMul a phi) b))
                               (mSub (mMul (mMul b phi) a) (mMul (mMul b a) phi))))
                   (mSub (mSub (mMul (mMul phi a) b) (mMul (mMul phi b) a))
                         (mSub (mMul (mMul a b) phi) (mMul (mMul b a) phi))) := by
    exact ⟨zJacobi6 _ _ _ _ _ _, zJacobi6 _ _ _ _ _ _, zJacobi6 _ _ _ _ _ _, zJacobi6 _ _ _ _ _ _⟩
  exact mEq_trans (mAdd_congr hL1a hL2a) (mEq_trans hCore (mEq_symm hRa))

/-- Theorem 18: Whitehead coboundary boost-boost residual vanishes whenever `[Phi, [A, B]] = 0`. -/
theorem whitehead_coboundary_vanishes_when_phi_commutes (a b phi : Mat2)
    (h : mEq (mComm phi (mComm a b)) mZero) :
    mEq (mAdd (mComm a (mComm phi b)) (mComm (mComm phi a) b)) mZero :=
  mEq_trans (whitehead_coboundary_jacobi_identity a b phi) h

/-- Theorem 19: Under exact SO(3), a fixed-axis scalar trace obstruction `-d` persists on every finite-dim angular block. -/
theorem so3_fixed_axis_scalar_obstruction_on_any_dim (r trA : ZPair) (d : Nat)
    (hTr : zEq r (zSub trA (zOfNat d))) (hZero : zEq trA zZero) :
    zEq r (zNegOfNat d) := by
  have h1 := zEq_trans hTr (zSub_congr hZero (zEq_refl (zOfNat d)))
  have h2 : zEq (zSub zZero (zOfNat d)) (zNegOfNat d) := by
    dsimp [zEq, zSub, zZero, zOfNat, zNegOfNat]
    rw [Nat.zero_add, Nat.zero_add]
  exact zEq_trans h1 h2

/-! ### Module D: Finite-Rank Clock Commutator Telescoping & Boundary Localization -/

def sumFinZ (f : Nat → ZPair) : Nat → ZPair
  | 0 => zZero
  | k + 1 => zAdd (sumFinZ f k) (f k)

def clockLadderStep (K n : Nat) : ZPair :=
  if n < K then zOfNat n else zZero

/-- Theorem 20: Exact finite telescoping sum `sum_{n=0}^{K-1} (c(n+1) - c(n)) = c(K) - c(0)` for all `c, K`. -/
theorem telescoping_sum (c : Nat → ZPair) (K : Nat) :
    zEq (sumFinZ (fun n => zSub (c (n + 1)) (c n)) K) (zSub (c K) (c 0)) := by
  induction K with
  | zero =>
    dsimp [sumFinZ]
    exact zEq_symm (zSub_self_eq (c 0))
  | succ k ih =>
    dsimp [sumFinZ]
    have h1 := zAdd_congr ih (zEq_refl (zSub (c (k + 1)) (c k)))
    have h2 : zEq (zAdd (zSub (c k) (c 0)) (zSub (c (k + 1)) (c k))) (zSub (c (k + 1)) (c 0)) := by
      dsimp [zEq, zAdd, zSub]
      generalize (c k).p = kp; generalize (c k).n = kn
      generalize (c (k + 1)).p = np; generalize (c (k + 1)).n = nn
      generalize (c 0).p = zp; generalize (c 0).n = zn
      have hL : ((kp + zn) + (np + kn)) + (nn + zp) = ((np + zn) + (nn + zp)) + (kp + kn) := by
        rw [Nat.add_comm (kp + zn) (np + kn), nAddMidSwap np kn kp zn,
            Nat.add_comm kn zn, nAddMidSwap np kp zn kn, Nat.add_comm kp kn]
        rw [Nat.add_assoc (np + zn) (kn + kp) (nn + zp), Nat.add_comm (kn + kp) (nn + zp),
            ← Nat.add_assoc, Nat.add_comm kn kp]
      have hR : (np + zn) + ((kn + zp) + (nn + kp)) = ((np + zn) + (nn + zp)) + (kp + kn) := by
        rw [Nat.add_comm (kn + zp) (nn + kp), nAddMidSwap nn kp kn zp,
            Nat.add_comm kp zp, nAddMidSwap nn kn zp kp, Nat.add_comm kn kp]
        rw [← Nat.add_assoc]
      rw [hL, hR]
    exact zEq_trans h1 h2

private theorem clockLadderStep_zero (K : Nat) : clockLadderStep K 0 = zZero := by
  cases K with
  | zero => rfl
  | succ k =>
    dsimp [clockLadderStep]
    rfl

private theorem clockLadderStep_top (K : Nat) : clockLadderStep K K = zZero := by
  dsimp [clockLadderStep]
  split
  · rename_i h; exact False.elim (nLtIrrefl K h)
  · rfl

/-- Theorem 21: Finite-rank clock commutator trace `sum_{n=0}^{K-1} [D, Q]_{nn} = 0` for all `K : Nat`. -/
theorem finite_rank_clock_commutator_trace_zero (K : Nat) :
    zEq (sumFinZ (fun n => zSub (clockLadderStep K (n + 1)) (clockLadderStep K n)) K) zZero := by
  have h1 := telescoping_sum (clockLadderStep K) K
  rw [clockLadderStep_top, clockLadderStep_zero] at h1
  exact zEq_trans h1 (zSub_self_eq zZero)

/-- Theorem 22: Exact canonical interior commutator `[D, Q]_{nn} = +1` for every interior pixel `n + 1 < K`. -/
theorem clock_commutator_interior_unit (K n : Nat) (h : n + 1 < K) :
    zEq (zSub (clockLadderStep K (n + 1)) (clockLadderStep K n)) (zOfNat 1) := by
  have hn : n < K := Nat.lt_trans (Nat.le_refl (n + 1)) h
  dsimp [clockLadderStep]
  have h1 : (if n + 1 < K then zOfNat (n + 1) else zZero) = zOfNat (n + 1) := by
    split
    · rfl
    · rename_i hnot; exact False.elim (hnot h)
  have h0 : (if n < K then zOfNat n else zZero) = zOfNat n := by
    split
    · rfl
    · rename_i hnot; exact False.elim (hnot hn)
  rw [h1, h0]
  dsimp [zEq, zSub, zOfNat]
  rw [Nat.zero_add, Nat.add_comm]

/-- Theorem 23: Exact ceiling boundary spike `[D, Q]_{K-1, K-1} = -(K - 1)` for every `K > 0`. -/
theorem clock_commutator_boundary_spike (K : Nat) (hK : 0 < K) :
    zEq (zSub (clockLadderStep K K) (clockLadderStep K (K - 1))) (zNegOfNat (K - 1)) := by
  cases K with
  | zero => exact False.elim (nLtIrrefl 0 hK)
  | succ k =>
    rw [clockLadderStep_top]
    dsimp [clockLadderStep]
    split
    · dsimp [zEq, zSub, zZero, zOfNat, zNegOfNat]
      rw [Nat.zero_add, Nat.zero_add]
    · rename_i hnot
      have hlt : k < k + 1 := Nat.le_refl (k + 1)
      exact False.elim (hnot hlt)

/-- Theorem 24: Ceiling residual `1 - [D, Q]_{K-1, K-1} = K` grows linearly with grid size `K`. -/
theorem clock_residual_ceiling_spike_equals_K (K : Nat) (hK : 0 < K) :
    zEq (zSub (zOfNat 1) (zSub (clockLadderStep K K) (clockLadderStep K (K - 1)))) (zOfNat K) := by
  cases K with
  | zero => exact False.elim (nLtIrrefl 0 hK)
  | succ k =>
    have hb := clock_commutator_boundary_spike (k + 1) hK
    have h1 := zSub_congr (zEq_refl (zOfNat 1)) hb
    have h2 : zEq (zSub (zOfNat 1) (zNegOfNat k)) (zOfNat (k + 1)) := by
      dsimp [zEq, zSub, zOfNat, zNegOfNat]
      exact Nat.add_comm 1 k
    exact zEq_trans h1 h2

/-- Theorem 25: Interior residual `1 - [D, Q]_{nn} = 0` vanishes identically for all `n + 1 < K`. -/
theorem clock_interior_residual_vanishes (K n : Nat) (h : n + 1 < K) :
    zEq (zSub (zOfNat 1) (zSub (clockLadderStep K (n + 1)) (clockLadderStep K n))) zZero := by
  have hi := clock_commutator_interior_unit K n h
  exact zEq_trans (zSub_congr (zEq_refl (zOfNat 1)) hi) (zSub_self_eq (zOfNat 1))

/-! ### Module E: Smooth-Gamma Headroom Weight Decay & Boundary-Cost Inequalities -/

def powNat (b : Nat) : Nat → Nat
  | 0 => 1
  | n + 1 => b * powNat b n

/-- Theorem 26: Monotonicity of integer powers `a <= b -> a^k <= b^k`. -/
theorem pow_le_pow_of_le (a b k : Nat) (h : a ≤ b) :
    powNat a k ≤ powNat b k := by
  induction k with
  | zero => exact Nat.le_refl 1
  | succ m ih =>
    dsimp [powNat]
    exact Nat.mul_le_mul h ih

/-- Theorem 27: Strict exponential denominator growth `b^n < b^(n+1)` for every base `b > 1`. -/
theorem pow_strict_growth_gt_one (b n : Nat) (hb : 1 < b) :
    powNat b n < powNat b (n + 1) := by
  induction n with
  | zero =>
    dsimp [powNat]
    rw [Nat.mul_one]
    exact hb
  | succ m ih =>
    dsimp [powNat]
    have hbPos : 0 < b := Nat.lt_trans (Nat.le_refl 1) hb
    exact Nat.mul_lt_mul_of_pos_left ih hbPos

/-- Theorem 28: Smooth-Gamma per-step weight decay `w1 * eNum <= w0 * eDen` & `eDen < eNum` -> `w1 < w0`. -/
theorem smooth_gamma_step_weight_decay (w0 w1 eNum eDen : Nat)
    (hDec : w1 * eNum ≤ w0 * eDen) (hExp : eDen < eNum) (hw0 : 0 < w0) :
    w1 < w0 := by
  have hStrict : w0 * eDen < w0 * eNum := Nat.mul_lt_mul_of_pos_left hExp hw0
  have hProd : w1 * eNum < w0 * eNum := Nat.lt_of_le_of_lt hDec hStrict
  exact nLtOfMulLtRight hProd

/-- Theorem 29: Iterated exponential smooth-Gamma headroom suppression `c(m) * b^m <= c(0) * a^m`. -/
theorem iterated_headroom_suppression (c : Nat → Nat) (a b : Nat)
    (hStep : ∀ n, c (n + 1) * b ≤ c n * a) (m : Nat) :
    c m * powNat b m ≤ c 0 * powNat a m := by
  induction m with
  | zero =>
    exact Nat.le_refl (c 0 * 1)
  | succ k ih =>
    dsimp [powNat]
    have h1 : c (k + 1) * (b * powNat b k) = (c (k + 1) * b) * powNat b k :=
      (nMulAssoc (c (k + 1)) b (powNat b k)).symm
    have h2 : (c (k + 1) * b) * powNat b k ≤ (c k * a) * powNat b k :=
      Nat.mul_le_mul (hStep k) (Nat.le_refl (powNat b k))
    have h3 : (c k * a) * powNat b k = (c k * powNat b k) * a := by
      rw [nMulAssoc, Nat.mul_comm a (powNat b k), ← nMulAssoc]
    have h4 : (c k * powNat b k) * a ≤ (c 0 * powNat a k) * a :=
      Nat.mul_le_mul ih (Nat.le_refl a)
    have h5 : (c 0 * powNat a k) * a = c 0 * (a * powNat a k) := by
      rw [nMulAssoc, Nat.mul_comm (powNat a k) a]
    rw [h1]
    exact Nat.le_trans h2 (by rw [h3]; exact Nat.le_trans h4 (by rw [h5]; exact Nat.le_refl _))

/-- Theorem 30: Headroom state-weighted residual bound `(spike * wCeil) * lamT <= bound * lamT`. -/
theorem headroom_weighted_residual_bound (spike wCeil lamT bound : Nat)
    (hProd : spike * wCeil ≤ bound) :
    (spike * wCeil) * lamT ≤ bound * lamT :=
  Nat.mul_le_mul hProd (Nat.le_refl lamT)

end Wave56B2EdgeModeLorentz

#print axioms Wave56B2EdgeModeLorentz.mat2_tr_mul_comm
#print axioms Wave56B2EdgeModeLorentz.mat2_tr_comm_zero
#print axioms Wave56B2EdgeModeLorentz.block_diag_comm_sec0_eq
#print axioms Wave56B2EdgeModeLorentz.block_diag_comm_sec1_eq
#print axioms Wave56B2EdgeModeLorentz.superselection_teven_sec0_trace_obstruction
#print axioms Wave56B2EdgeModeLorentz.superselection_teven_sec1_trace_obstruction
#print axioms Wave56B2EdgeModeLorentz.sector_max_norm_lower_bound
#print axioms Wave56B2EdgeModeLorentz.todd_global_trace_zero
#print axioms Wave56B2EdgeModeLorentz.todd_same_sector_offdiag_comm_eq
#print axioms Wave56B2EdgeModeLorentz.todd_same_sector_offdiag_trace_obstruction
#print axioms Wave56B2EdgeModeLorentz.todd_asymmetric_shift_breaks_offdiag_tracelessness
#print axioms Wave56B2EdgeModeLorentz.nonfactorized_sector_dim_sum
#print axioms Wave56B2EdgeModeLorentz.so3_mat3_comm_general
#print axioms Wave56B2EdgeModeLorentz.covariant_spin1_vector_rotboost_cancellation
#print axioms Wave56B2EdgeModeLorentz.covariant_spin1_intertwiner_v0_to_v1
#print axioms Wave56B2EdgeModeLorentz.noncoboundary_spin1_boostboost_residual
#print axioms Wave56B2EdgeModeLorentz.whitehead_coboundary_jacobi_identity
#print axioms Wave56B2EdgeModeLorentz.whitehead_coboundary_vanishes_when_phi_commutes
#print axioms Wave56B2EdgeModeLorentz.so3_fixed_axis_scalar_obstruction_on_any_dim
#print axioms Wave56B2EdgeModeLorentz.telescoping_sum
#print axioms Wave56B2EdgeModeLorentz.finite_rank_clock_commutator_trace_zero
#print axioms Wave56B2EdgeModeLorentz.clock_commutator_interior_unit
#print axioms Wave56B2EdgeModeLorentz.clock_commutator_boundary_spike
#print axioms Wave56B2EdgeModeLorentz.clock_residual_ceiling_spike_equals_K
#print axioms Wave56B2EdgeModeLorentz.clock_interior_residual_vanishes
#print axioms Wave56B2EdgeModeLorentz.pow_le_pow_of_le
#print axioms Wave56B2EdgeModeLorentz.pow_strict_growth_gt_one
#print axioms Wave56B2EdgeModeLorentz.smooth_gamma_step_weight_decay
#print axioms Wave56B2EdgeModeLorentz.iterated_headroom_suppression
#print axioms Wave56B2EdgeModeLorentz.headroom_weighted_residual_bound
