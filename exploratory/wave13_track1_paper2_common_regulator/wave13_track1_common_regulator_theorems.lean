/-!
  Wave 13 Track 1 -- common Galerkin-Gaunt regulator study for Paper II.
  Machine-checked finite algebraic certificates in pure Lean 4 core (Init only).

  Compile (Lean 4.36.0, offline, no Mathlib / Std / Batteries):
    ELAN_OFFLINE=1 /Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean \
      exploratory/wave13_track1_paper2_common_regulator/wave13_track1_common_regulator_theorems.lean

  SCOPE (read this first)
  -----------------------
  This file certifies finite algebra only.

    A. Generic identities for a finite-coordinate band projector P and its
       complement Q = 1 - P acting on integer coefficient vectors (coordinates in
       an orthonormal basis, so the band projector is coordinate truncation):
       Parseval split, flux identity, cubic agreement, nonnegative defect,
       tail monotonicity in the band, idempotence and complementarity.
       Proved by induction for ALL masks and ALL vectors (no instances).
    B. Generic transfer-operator lemmas for an arbitrary endomap on any type:
       semigroup law of iterates, preservation of the P-slice by a step that
       commutes with P, and exact factorization of the iterates of a product of
       two commuting maps.
    C. Exact rational Legendre / Gaunt identities on [-1, 1], computed with
       integer-scaled polynomial arithmetic and checked by `decide`. They
       reproduce the exact numbers quoted by the Paper II common-regulator
       bridge: u^2 = P0/5 + (2/7) P2 + (18/35) P4, <u^4> = 3/35,
       69/1225 + 36/1225 = 3/35, missing fraction 12/35, <u^6> = 53/1001,
       Q(u^3) = (18/77) P6 at band L = 4, 53/1001 - 289/5929 = 324/77077,
       Gaunt <P2 P2 P4> = <P2 P2 P2> = 2/35 and <P2 P2 P3> = 0.
    D. Finite Krein / transfer blocks: concrete 2x2 and 3x3 integer matrices
       (Krein metric, J-unitary rational boost with a negative control,
       Gupta-Bleuler null vector, second-order BCH commutator, a J3-self-adjoint
       3x3 block with a negative control) and one generic 2x2 identity.
    E. Spin-2 channel budgets and the corner symplectic bound: Module 1's exact
       spin-0 missing fractions 1/70, 16/1225 and 269/4130, recomputed from the
       Legendre expansions of |2Y20|^2, |2Y22|^2 and |2Y20 + i 2Y30|^2; and the
       Module 3 identity behind pi^2 nu_l^2 > 32/3 for every l >= 2, proved for
       all integers l with the core `grind` ring solver. The two `grind`-based
       theorems also depend on Classical.choice; every other theorem depends on
       at most propext and Quot.sound.

  What this file does NOT prove: gravitational consistency of Paper II, any
  continuum or large-band limit, convergence of the regulator, unitarity or
  positivity of any interacting theory, or any physical claim beyond the finite
  algebra stated in each theorem. The scaled integral in section C is exact only
  for polynomials of degree <= 12, which covers every polynomial used here.
  Rational identities are stated as cross-multiplied integer equalities
  `QEq n1 d1 n2 d2 :<-> n1 * d2 = n2 * d1`; every denominator used is positive.
-/

namespace Wave13Track1

/-! ## Section A. Finite-coordinate band projector over Int

  Vectors are `List Int`; a band mask is `List Bool` (true = retained by P,
  false = discarded, i.e. sent to Q).

  CONVENTION: vector entries beyond the end of the mask are treated as `false`,
  i.e. they belong to Q. With this convention, and with zip semantics for `dot`,
  every theorem below holds unconditionally (no equal-length hypotheses). -/

/-- Euclidean pairing with zip semantics: the extra tail of the longer list is ignored. -/
def dot : List Int -> List Int -> Int
  | [], _ => 0
  | _ :: _, [] => 0
  | x :: xs, y :: ys => x * y + dot xs ys

/-- First mask entry; a missing entry reads `false` (discarded, in Q). -/
def mhead : List Bool -> Bool
  | [] => false
  | b :: _ => b

/-- Mask tail; the empty mask stays empty (all remaining entries in Q). -/
def mtail : List Bool -> List Bool
  | [] => []
  | _ :: m => m

/-- Mask lookup; indices beyond the mask length read `false` (discarded, in Q). -/
def mget : List Bool -> Nat -> Bool
  | [], _ => false
  | b :: _, 0 => b
  | _ :: m, i + 1 => mget m i

/-- Band projector P: keep the entry where the mask is true, else write 0. -/
def projP : List Bool -> List Int -> List Int
  | _, [] => []
  | m, x :: xs => (if mhead m = true then x else 0) :: projP (mtail m) xs

/-- Complementary projector Q = 1 - P: keep the entry where the mask is false, else 0. -/
def projQ : List Bool -> List Int -> List Int
  | _, [] => []
  | m, x :: xs => (if mhead m = true then 0 else x) :: projQ (mtail m) xs

/-- The zero vector of length n. -/
def zeros (n : Nat) : List Int := List.replicate n 0

/-- Pointwise sum with zip semantics. -/
def vadd : List Int -> List Int -> List Int
  | [], _ => []
  | _ :: _, [] => []
  | x :: xs, y :: ys => (x + y) :: vadd xs ys

/-- Band inclusion: every index retained by `m1` is retained by `m2`
    (so `m1` is the smaller band and `Q m2` is the smaller tail). -/
def MaskLe (m1 m2 : List Bool) : Prop :=
  forall i : Nat, mget m1 i = true -> mget m2 i = true

theorem zeros_succ (n : Nat) : zeros (n + 1) = 0 :: zeros n := rfl

theorem mget_zero (m : List Bool) : mget m 0 = mhead m := by
  cases m <;> rfl

theorem mget_succ (m : List Bool) (i : Nat) : mget m (i + 1) = mget (mtail m) i := by
  cases m <;> rfl

theorem maskLe_head {m1 m2 : List Bool} (h : MaskLe m1 m2) (h1 : mhead m1 = true) :
    mhead m2 = true := by
  rw [<- mget_zero] at h1 |-
  exact h 0 h1

theorem maskLe_tail {m1 m2 : List Bool} (h : MaskLe m1 m2) : MaskLe (mtail m1) (mtail m2) := by
  intro i hi
  rw [<- mget_succ] at hi |-
  exact h (i + 1) hi

theorem sq_nonneg_int (x : Int) : 0 <= x * x := by
  by_cases h : 0 <= x
  · exact Int.mul_nonneg h h
  · have h' : 0 <= -x := by omega
    have hm := Int.mul_nonneg h' h'
    rwa [Int.neg_mul_neg] at hm

theorem dot_zeros_left (n : Nat) (v : List Int) : dot (zeros n) v = 0 := by
  induction n generalizing v with
  | zero => rfl
  | succ k ih =>
    cases v with
    | nil => rfl
    | cons y ys =>
      rw [zeros_succ]
      show 0 * y + dot (zeros k) ys = 0
      rw [ih, Int.zero_mul]
      rfl

/-- (A1) Parseval split: <a, b> = <P a, P b> + <Q a, Q b>, for every mask and all vectors. -/
theorem parseval_split (m : List Bool) (a b : List Int) :
    dot a b = dot (projP m a) (projP m b) + dot (projQ m a) (projQ m b) := by
  induction a generalizing m b with
  | nil => rfl
  | cons x xs ih =>
    cases b with
    | nil => rfl
    | cons y ys =>
      have h := ih (mtail m) ys
      cases hm : mhead m <;> simp [dot, projP, projQ, hm] <;> omega

/-- (A2) Flux identity: <a, P b> = <a, b> - <Q a, Q b>. -/
theorem flux_identity (m : List Bool) (a b : List Int) :
    dot a (projP m b) = dot a b - dot (projQ m a) (projQ m b) := by
  induction a generalizing m b with
  | nil => rfl
  | cons x xs ih =>
    cases b with
    | nil => rfl
    | cons y ys =>
      have h := ih (mtail m) ys
      cases hm : mhead m <;> simp [dot, projP, projQ, hm] <;> omega

/-- (A3) Cubic agreement: if `h` has no Q-component (Q h = 0), then <h, P f> = <h, f>. -/
theorem cubic_agreement (m : List Bool) (h f : List Int)
    (hQ : projQ m h = zeros h.length) : dot h (projP m f) = dot h f := by
  rw [flux_identity, hQ, dot_zeros_left, Int.sub_zero]

/-- An in-band vector (P h = h) has vanishing Q-component. -/
theorem projQ_eq_zeros_of_projP_eq (m : List Bool) (h : List Int)
    (hP : projP m h = h) : projQ m h = zeros h.length := by
  induction h generalizing m with
  | nil => rfl
  | cons x xs ih =>
    cases hm : mhead m
    · simp only [projP, hm] at hP
      have hx : 0 = x := (List.cons.inj hP).1
      have ht : projP (mtail m) xs = xs := (List.cons.inj hP).2
      simp only [projQ, hm, List.length_cons, zeros_succ, ih (mtail m) ht]
      rw [<- hx]
      rfl
    · simp only [projP, hm] at hP
      have ht : projP (mtail m) xs = xs := (List.cons.inj hP).2
      simp only [projQ, hm, List.length_cons, zeros_succ, ih (mtail m) ht]
      rfl

/-- (A3') Cubic agreement, in-band form: if P h = h then <h, P f> = <h, f>. -/
theorem cubic_agreement_of_inband (m : List Bool) (h f : List Int)
    (hP : projP m h = h) : dot h (projP m f) = dot h f :=
  cubic_agreement m h f (projQ_eq_zeros_of_projP_eq m h hP)

/-- Positivity of the Euclidean pairing on the diagonal. -/
theorem dot_self_nonneg (v : List Int) : 0 <= dot v v := by
  induction v with
  | nil => exact Int.le_refl 0
  | cons x xs ih =>
    show 0 <= x * x + dot xs xs
    have hx := sq_nonneg_int x
    omega

/-- (A4) Nonnegative defect: <Q a, Q a> >= 0. -/
theorem defect_nonneg (m : List Bool) (a : List Int) :
    0 <= dot (projQ m a) (projQ m a) :=
  dot_self_nonneg (projQ m a)

/-- (A5) Tail monotonicity: enlarging the band (m1 inside m2) can only shrink the tail norm. -/
theorem tail_monotone (m1 m2 : List Bool) (hle : MaskLe m1 m2) (a : List Int) :
    dot (projQ m2 a) (projQ m2 a) <= dot (projQ m1 a) (projQ m1 a) := by
  induction a generalizing m1 m2 with
  | nil => exact Int.le_refl 0
  | cons x xs ih =>
    have ht := ih (mtail m1) (mtail m2) (maskLe_tail hle)
    have hx := sq_nonneg_int x
    cases h1 : mhead m1 <;> cases h2 : mhead m2
    · simp [projQ, dot, h1, h2]
      omega
    · simp [projQ, dot, h1, h2]
      omega
    · have hc := maskLe_head hle h1
      rw [h2] at hc
      contradiction
    · simp [projQ, dot, h1, h2]
      omega

/-- (A6a) P is idempotent. -/
theorem projP_idem (m : List Bool) (a : List Int) : projP m (projP m a) = projP m a := by
  induction a generalizing m with
  | nil => rfl
  | cons x xs ih =>
    cases hm : mhead m <;> simp [projP, hm, ih]

/-- (A6b) Q is idempotent. -/
theorem projQ_idem (m : List Bool) (a : List Int) : projQ m (projQ m a) = projQ m a := by
  induction a generalizing m with
  | nil => rfl
  | cons x xs ih =>
    cases hm : mhead m <;> simp [projQ, hm, ih]

/-- (A6c) P Q = 0. -/
theorem projP_projQ (m : List Bool) (a : List Int) : projP m (projQ m a) = zeros a.length := by
  induction a generalizing m with
  | nil => rfl
  | cons x xs ih =>
    cases hm : mhead m <;> simp [projP, projQ, hm, ih, zeros_succ]

/-- (A6d) Q P = 0. -/
theorem projQ_projP (m : List Bool) (a : List Int) : projQ m (projP m a) = zeros a.length := by
  induction a generalizing m with
  | nil => rfl
  | cons x xs ih =>
    cases hm : mhead m <;> simp [projP, projQ, hm, ih, zeros_succ]

/-- (A6e) Completeness: P a + Q a = a, pointwise. -/
theorem projP_add_projQ (m : List Bool) (a : List Int) : vadd (projP m a) (projQ m a) = a := by
  induction a generalizing m with
  | nil => rfl
  | cons x xs ih =>
    cases hm : mhead m <;> simp [projP, projQ, vadd, hm, ih]

/-- (A6f) P-range and Q-range are orthogonal: <P a, Q b> = 0. -/
theorem projP_orth_projQ (m : List Bool) (a b : List Int) :
    dot (projP m a) (projQ m b) = 0 := by
  induction a generalizing m b with
  | nil => rfl
  | cons x xs ih =>
    cases b with
    | nil => rfl
    | cons y ys =>
      cases hm : mhead m <;> simp [dot, projP, projQ, hm, ih]

/-! ## Section B. Generic transfer-operator lemmas -/

universe u

/-- n-fold iterate of an endomap (pure Init replacement for `f^[n]`). -/
def iter {α : Sort u} (f : α -> α) : Nat -> α -> α
  | 0, x => x
  | n + 1, x => f (iter f n x)

/-- (B1) Semigroup law: T^(m+n) = T^m T^n. -/
theorem iter_add {α : Sort u} (f : α -> α) (m n : Nat) (x : α) :
    iter f (m + n) x = iter f m (iter f n x) := by
  induction m with
  | zero => rw [Nat.zero_add]; rfl
  | succ k ih =>
    rw [Nat.add_right_comm]
    show f (iter f (k + n) x) = f (iter f k (iter f n x))
    rw [ih]

/-- A map commuting with P commutes with P after any number of steps. -/
theorem iter_comm_proj {α : Sort u} (P T : α -> α)
    (hComm : forall x, T (P x) = P (T x)) (n : Nat) (x : α) :
    P (iter T n x) = iter T n (P x) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    show P (T (iter T k x)) = T (iter T k (P x))
    rw [<- hComm, ih]

/-- (B2) Slice preservation: if P is idempotent and T commutes with P, every iterate of T
    maps the range of P into itself: P (T^n (P x)) = T^n (P x). -/
theorem slice_preservation {α : Sort u} (P T : α -> α)
    (hIdem : forall x, P (P x) = P x) (hComm : forall x, T (P x) = P (T x))
    (n : Nat) (x : α) : P (iter T n (P x)) = iter T n (P x) := by
  rw [iter_comm_proj P T hComm, hIdem]

/-- (B2') Slice preservation for a fixed point of P (P x = x). -/
theorem slice_preservation_of_fixed {α : Sort u} (P T : α -> α)
    (hComm : forall x, T (P x) = P (T x)) (x : α) (hx : P x = x) (n : Nat) :
    P (iter T n x) = iter T n x := by
  rw [iter_comm_proj P T hComm, hx]

/-- If A and B commute, B commutes with every iterate of A. -/
theorem iter_commute_left {α : Sort u} (A B : α -> α)
    (hAB : forall x, A (B x) = B (A x)) (n : Nat) (y : α) :
    iter A n (B y) = B (iter A n y) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    show A (iter A k (B y)) = B (A (iter A k y))
    rw [ih, hAB]

/-- (B3) Exact factorization: for commuting A and B, (A o B)^n = A^n o B^n. -/
theorem commuting_factorization {α : Sort u} (A B : α -> α)
    (hAB : forall x, A (B x) = B (A x)) (n : Nat) (x : α) :
    iter (Function.comp A B) n x = iter A n (iter B n x) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    show A (B (iter (Function.comp A B) k x)) = A (iter A k (B (iter B k x)))
    rw [ih, iter_commute_left A B hAB]

/-! ## Section C. Exact Legendre / Gaunt rational identities

  Polynomials in x = cos(theta) are `List Int` coefficient lists (index = power).
  `integD p` is D times the integral of p over [-1, 1], with D = 45045 = 9*5*7*11*13:
      integral_{-1}^{1} x^n dx = 2/(n+1) for even n, 0 for odd n,
  and 2*D/(n+1) is an integer for every even n <= 12 (`weight_table_exact`), so
      integral_{-1}^{1} p(x) dx = integD p / D   exactly, for deg p <= 12.
  The normalized sphere average is <f> = (1/2) integral f dx = integD f / (2 D).

  Integer-scaled Legendre polynomials (Lk = k_l * P_l):
      L0 = P0, L1 = P1, L2 = 2 P2, L3 = 2 P3, L4 = 8 P4, L6 = 16 P6. -/

def padd : List Int -> List Int -> List Int
  | [], q => q
  | p :: ps, [] => p :: ps
  | p :: ps, q :: qs => (p + q) :: padd ps qs

def psmul (c : Int) : List Int -> List Int
  | [] => []
  | p :: ps => (c * p) :: psmul c ps

def psub (p q : List Int) : List Int := padd p (psmul (-1) q)

def pmul : List Int -> List Int -> List Int
  | [], _ => []
  | p :: ps, q => padd (psmul p q) (0 :: pmul ps q)

def ppow (p : List Int) : Nat -> List Int
  | 0 => [1]
  | n + 1 => pmul p (ppow p n)

/-- D = 45045 = 9 * 5 * 7 * 11 * 13. -/
def Dden : Int := 45045

/-- Scaled monomial weight: D * integral_{-1}^{1} x^n dx (exact for n <= 12). -/
def wt (n : Nat) : Int := if n % 2 = 0 then Int.ofNat (90090 / (n + 1)) else 0

def integAux : Nat -> List Int -> Int
  | _, [] => 0
  | n, c :: cs => c * wt n + integAux (n + 1) cs

/-- D * integral_{-1}^{1} p(x) dx, exact for deg p <= 12. -/
def integD (p : List Int) : Int := integAux 0 p

/-- `QEq n1 d1 n2 d2` encodes the rational identity n1/d1 = n2/d2 (cross-multiplied). -/
abbrev QEq (n1 d1 n2 d2 : Int) : Prop := n1 * d2 = n2 * d1

def L0 : List Int := [1]
def L1 : List Int := [0, 1]
def L2 : List Int := [-1, 0, 3]
def L3 : List Int := [0, -3, 0, 5]
def L4 : List Int := [3, 0, -30, 0, 35]
def L6 : List Int := [-5, 0, 105, 0, -315, 0, 231]

/-- The weight table is exact: wt n * (n + 1) = 2 D for every even n <= 12, and wt n = 0
    for odd n <= 12. Hence integD / D is the exact integral up to degree 12. -/
theorem weight_table_exact :
    wt 0 * 1 = 2 * Dden /\ wt 2 * 3 = 2 * Dden /\ wt 4 * 5 = 2 * Dden /\
    wt 6 * 7 = 2 * Dden /\ wt 8 * 9 = 2 * Dden /\ wt 10 * 11 = 2 * Dden /\
    wt 12 * 13 = 2 * Dden /\
    wt 1 = 0 /\ wt 3 = 0 /\ wt 5 = 0 /\ wt 7 = 0 /\ wt 9 = 0 /\ wt 11 = 0 := by
  decide

/-- (C1a) Orthogonality: integral P_i P_j dx = 0 for all ten pairs 0 <= i < j <= 4. -/
theorem legendre_orthogonality :
    integD (pmul L0 L1) = 0 /\ integD (pmul L0 L2) = 0 /\ integD (pmul L0 L3) = 0 /\
    integD (pmul L0 L4) = 0 /\ integD (pmul L1 L2) = 0 /\ integD (pmul L1 L3) = 0 /\
    integD (pmul L1 L4) = 0 /\ integD (pmul L2 L3) = 0 /\ integD (pmul L2 L4) = 0 /\
    integD (pmul L3 L4) = 0 := by
  decide

/-- (C1b) Normalization: integral P_l^2 dx = 2/(2l+1) for l = 0..4.
    With L_l = k_l P_l: integral P_l^2 dx = integD (L_l^2) / (D k_l^2). -/
theorem legendre_normalization :
    QEq (integD (pmul L0 L0)) (Dden * 1) 2 1 /\
    QEq (integD (pmul L1 L1)) (Dden * 1) 2 3 /\
    QEq (integD (pmul L2 L2)) (Dden * 4) 2 5 /\
    QEq (integD (pmul L3 L3)) (Dden * 4) 2 7 /\
    QEq (integD (pmul L4 L4)) (Dden * 64) 2 9 := by
  decide

/-- (C2) Band expansion of u^2 with u = P2:
      u^2 = (1/5) P0 + (2/7) P2 + (18/35) P4.
    Cleared form (multiply by 140, u = L2/2, P2 = L2/2, P4 = L4/8):
      35 L2^2 = 28 L0 + 20 L2 + 9 L4   as an exact coefficient-list identity. -/
theorem u_sq_expansion :
    psmul 35 (pmul L2 L2) = padd (padd (psmul 28 L0) (psmul 20 L2)) (psmul 9 L4) := by
  decide

/-- (C2') The expansion coefficients are Gaunt projections c_l = (2l+1) <u^2 P_l>:
    c_0 = 1/5, c_2 = 5 * 2/35 = 2/7, c_4 = 9 * 2/35 = 18/35.
    Scaled: <u^2 P_l> = integD (L2^2 L_l) / (2 D * 4 * k_l). -/
theorem u_sq_coefficients_are_gaunt :
    QEq (1 * integD (pmul (pmul L2 L2) L0)) (2 * Dden * 4 * 1) 1 5 /\
    QEq (5 * integD (pmul (pmul L2 L2) L2)) (2 * Dden * 4 * 2) 2 7 /\
    QEq (9 * integD (pmul (pmul L2 L2) L4)) (2 * Dden * 4 * 8) 18 35 := by
  decide

/-- 35 P(u^2) = 7 P0 + 5 L2, i.e. P(u^2) = (1/5) P0 + (2/7) P2 (band L = 2 part). -/
def PU2 : List Int := padd (psmul 7 L0) (psmul 5 L2)

/-- 140 Q(u^2) = 9 L4, i.e. Q(u^2) = (18/35) P4 (part above band L = 2). -/
def QU2 : List Int := psmul 9 L4

/-- (C3) Quartic budget of the band split of u^2:
      <u^4> = 3/35,  <P(u^2)^2> = 69/1225,  <Q(u^2)^2> = 36/1225,  <P(u^2) Q(u^2)> = 0,
      140 u^2 = 4 * (35 P(u^2)) + 140 Q(u^2)  (exact polynomial identity),
      69/1225 + 36/1225 = 3/35,  missing fraction (36/1225)/(3/35) = 12/35. -/
theorem quartic_band_budget :
    QEq (integD (ppow L2 4)) (2 * Dden * 16) 3 35 /\
    psmul 35 (pmul L2 L2) = padd (psmul 4 PU2) QU2 /\
    QEq (integD (pmul PU2 PU2)) (2 * Dden * 1225) 69 1225 /\
    QEq (integD (pmul QU2 QU2)) (2 * Dden * 19600) 36 1225 /\
    integD (pmul PU2 QU2) = 0 /\
    QEq (69 + 36) 1225 3 35 /\
    QEq (36 * 35) (1225 * 3) 12 35 := by
  decide

/-- 616 P_{L=4}(u^3) = 77 L2^3 - 9 L6 (the in-band part of u^3 at band L = 4). -/
def R3 : List Int := psub (psmul 77 (ppow L2 3)) (psmul 9 L6)

/-- 616 Q(u^3) = 9 L6, i.e. Q(u^3) = (18/77) P6. -/
def QU3 : List Int := psmul 9 L6

/-- (C4) Sextic budget at band L = 4, with u = P2:
      <u^6> = 53/1001;
      u^3 - (18/77) P6 has no coefficient above degree 4 (616 times it is R3, whose
        degree-5 and degree-6 coefficients vanish), and 616 u^3 = R3 + 9 L6 exactly;
      the P6-component of u^3 is (13/2) integral u^3 P6 dx = 18/77;
      P6 is orthogonal to L0..L4 and to R3 (so R3 is the band-4 projection);
      <P(u^3)^2> = 289/5929, <Q(u^3)^2> = 324/77077,
      and 53/1001 - 289/5929 = 324/77077. -/
theorem sextic_band_budget :
    QEq (integD (ppow L2 6)) (2 * Dden * 64) 53 1001 /\
    R3.drop 5 = [0, 0] /\
    psmul 77 (ppow L2 3) = padd R3 QU3 /\
    QEq (13 * integD (pmul (ppow L2 3) L6)) (2 * Dden * 128) 18 77 /\
    integD (pmul L0 L6) = 0 /\ integD (pmul L1 L6) = 0 /\ integD (pmul L2 L6) = 0 /\
    integD (pmul L3 L6) = 0 /\ integD (pmul L4 L6) = 0 /\
    integD (pmul R3 L6) = 0 /\
    QEq (integD (pmul R3 R3)) (2 * Dden * 379456) 289 5929 /\
    QEq (integD (pmul QU3 QU3)) (2 * Dden * 379456) 324 77077 /\
    QEq (53 * 5929 - 289 * 1001) (1001 * 5929) 324 77077 := by
  decide

/-- (C5) Scalar Gaunt integrals <P_a P_b P_c> = (1/2) integral P_a P_b P_c dx:
      <P2 P2 P4> = 2/35, <P2 P2 P2> = 2/35, <P2 P2 P3> = 0 (parity selection rule),
      and <P2 P2 P6> = 0 (triangle selection rule, 2 + 2 < 6). -/
theorem gaunt_selection :
    QEq (integD (pmul (pmul L2 L2) L4)) (2 * Dden * 32) 2 35 /\
    QEq (integD (ppow L2 3)) (2 * Dden * 8) 2 35 /\
    integD (pmul (pmul L2 L2) L3) = 0 /\
    integD (pmul (pmul L2 L2) L6) = 0 := by
  decide

/-! ## Section D. Krein / transfer blocks -/

/-- 2x2 integer matrix [[a, b], [c, d]]. -/
structure M2 where
  a : Int
  b : Int
  c : Int
  d : Int
deriving DecidableEq

namespace M2

def mul (X Y : M2) : M2 :=
  { a := X.a * Y.a + X.b * Y.c, b := X.a * Y.b + X.b * Y.d,
    c := X.c * Y.a + X.d * Y.c, d := X.c * Y.b + X.d * Y.d }

def add (X Y : M2) : M2 := { a := X.a + Y.a, b := X.b + Y.b, c := X.c + Y.c, d := X.d + Y.d }

def sub (X Y : M2) : M2 := { a := X.a - Y.a, b := X.b - Y.b, c := X.c - Y.c, d := X.d - Y.d }

def smul (k : Int) (X : M2) : M2 := { a := k * X.a, b := k * X.b, c := k * X.c, d := k * X.d }

def tr (X : M2) : M2 := { a := X.a, b := X.c, c := X.b, d := X.d }

def one : M2 := { a := 1, b := 0, c := 0, d := 1 }

def zero : M2 := { a := 0, b := 0, c := 0, d := 0 }

/-- First and second component of X v for v = (v1, v2). -/
def app1 (X : M2) (v1 v2 : Int) : Int := X.a * v1 + X.b * v2
def app2 (X : M2) (v1 v2 : Int) : Int := X.c * v1 + X.d * v2

/-- Bilinear form v^T G w. -/
def form (G : M2) (v1 v2 w1 w2 : Int) : Int := v1 * app1 G w1 w2 + v2 * app2 G w1 w2

end M2

/-- Krein metric J = diag(1, -1). -/
def J2 : M2 := { a := 1, b := 0, c := 0, d := -1 }

/-- 4 times the rational boost [[5/4, 3/4], [3/4, 5/4]] (rapidity with cosh = 5/4). -/
def boost : M2 := { a := 5, b := 3, c := 3, d := 5 }

/-- Negative control: not J-unitary. -/
def boostBad : M2 := { a := 5, b := 3, c := 3, d := 4 }

/-- Nilpotent ladder generators A = [[0,1],[0,0]], B = [[0,0],[1,0]]. -/
def Anil : M2 := { a := 0, b := 1, c := 0, d := 0 }
def Bnil : M2 := { a := 0, b := 0, c := 1, d := 0 }

/-- (D1) The Krein metric is an involution: J J = I. -/
theorem krein_metric_involution : M2.mul J2 J2 = M2.one := by
  decide

/-- (D2) J-unitarity of the rational boost: M^T J M = 16 J (i.e. (M/4)^T J (M/4) = J),
    with negative control M' = [[5,3],[3,4]] for which M'^T J M' /= 16 J. -/
theorem boost_J_unitary :
    M2.mul (M2.tr boost) (M2.mul J2 boost) = M2.smul 16 J2 /\
    M2.mul (M2.tr boostBad) (M2.mul J2 boostBad) ≠ M2.smul 16 J2 := by
  decide

/-- (D3) Gupta-Bleuler null vector: v = (1,1) has Krein norm 0, (1,0) has +1, (0,1) has -1,
    and the J-unitary boost maps the null vector to the null vector M v = (8, 8). -/
theorem gupta_bleuler_null_vector :
    M2.form J2 1 1 1 1 = 0 /\ M2.form J2 1 0 1 0 = 1 /\ M2.form J2 0 1 0 1 = -1 /\
    M2.app1 boost 1 1 = 8 /\ M2.app2 boost 1 1 = 8 /\
    M2.form J2 (M2.app1 boost 1 1) (M2.app2 boost 1 1)
      (M2.app1 boost 1 1) (M2.app2 boost 1 1) = 0 := by
  decide

/-- (D4) Second-order BCH instance: A^2 = B^2 = 0, so exp A = I + A and exp B = I + B exactly,
    and (I+A)(I+B) - (I+B)(I+A) = A B - B A = J. -/
theorem bch_second_order_instance :
    M2.mul Anil Anil = M2.zero /\ M2.mul Bnil Bnil = M2.zero /\
    M2.sub (M2.mul (M2.add M2.one Anil) (M2.add M2.one Bnil))
      (M2.mul (M2.add M2.one Bnil) (M2.add M2.one Anil)) = J2 /\
    M2.sub (M2.mul Anil Bnil) (M2.mul Bnil Anil) = J2 := by
  decide

/-- (D4') Generic 2x2 identity over Int, for arbitrary entries:
    (I+A)(I+B) - (I+B)(I+A) = A B - B A. -/
theorem bch_commutator_generic (A B : M2) :
    M2.sub (M2.mul (M2.add M2.one A) (M2.add M2.one B))
      (M2.mul (M2.add M2.one B) (M2.add M2.one A)) =
    M2.sub (M2.mul A B) (M2.mul B A) := by
  cases A with
  | mk a1 b1 c1 d1 =>
    cases B with
    | mk a2 b2 c2 d2 =>
      simp only [M2.sub, M2.mul, M2.add, M2.one, M2.mk.injEq]
      refine ⟨?_, ?_, ?_, ?_⟩ <;>
        simp only [Int.add_mul, Int.mul_add, Int.one_mul, Int.mul_one, Int.zero_mul,
          Int.mul_zero] <;> omega

/-- 3x3 integer matrix [[a00,a01,a02],[a10,a11,a12],[a20,a21,a22]]. -/
structure M3 where
  a00 : Int
  a01 : Int
  a02 : Int
  a10 : Int
  a11 : Int
  a12 : Int
  a20 : Int
  a21 : Int
  a22 : Int
deriving DecidableEq

namespace M3

def mul (X Y : M3) : M3 :=
  { a00 := X.a00 * Y.a00 + X.a01 * Y.a10 + X.a02 * Y.a20,
    a01 := X.a00 * Y.a01 + X.a01 * Y.a11 + X.a02 * Y.a21,
    a02 := X.a00 * Y.a02 + X.a01 * Y.a12 + X.a02 * Y.a22,
    a10 := X.a10 * Y.a00 + X.a11 * Y.a10 + X.a12 * Y.a20,
    a11 := X.a10 * Y.a01 + X.a11 * Y.a11 + X.a12 * Y.a21,
    a12 := X.a10 * Y.a02 + X.a11 * Y.a12 + X.a12 * Y.a22,
    a20 := X.a20 * Y.a00 + X.a21 * Y.a10 + X.a22 * Y.a20,
    a21 := X.a20 * Y.a01 + X.a21 * Y.a11 + X.a22 * Y.a21,
    a22 := X.a20 * Y.a02 + X.a21 * Y.a12 + X.a22 * Y.a22 }

def tr (X : M3) : M3 :=
  { a00 := X.a00, a01 := X.a10, a02 := X.a20,
    a10 := X.a01, a11 := X.a11, a12 := X.a21,
    a20 := X.a02, a21 := X.a12, a22 := X.a22 }

def one : M3 :=
  { a00 := 1, a01 := 0, a02 := 0, a10 := 0, a11 := 1, a12 := 0, a20 := 0, a21 := 0, a22 := 1 }

end M3

/-- Krein metric J3 = diag(1, 1, -1). -/
def J3 : M3 :=
  { a00 := 1, a01 := 0, a02 := 0, a10 := 0, a11 := 1, a12 := 0, a20 := 0, a21 := 0, a22 := -1 }

/-- H = [[2,0,0],[0,3,1],[0,-1,3]]: couples the second (+1) and third (-1) Krein sectors
    antisymmetrically, which is exactly what J3-self-adjointness requires. -/
def H3 : M3 :=
  { a00 := 2, a01 := 0, a02 := 0, a10 := 0, a11 := 3, a12 := 1, a20 := 0, a21 := -1, a22 := 3 }

/-- Negative control H' = [[2,0,0],[0,3,1],[0,1,3]]: Euclidean-symmetric coupling between
    the +1 and -1 sectors, which is NOT J3-self-adjoint. -/
def H3bad : M3 :=
  { a00 := 2, a01 := 0, a02 := 0, a10 := 0, a11 := 3, a12 := 1, a20 := 0, a21 := 1, a22 := 3 }

/-- Discriminant tr^2 - 4 det of the coupled (+1, -1) 2x2 sub-block of a 3x3 matrix. -/
def blockDisc (X : M3) : Int :=
  (X.a11 + X.a22) * (X.a11 + X.a22) - 4 * (X.a11 * X.a22 - X.a12 * X.a21)

/-- (D5) 3x3 Krein block: J3 J3 = I; H is J3-self-adjoint (J3 H^T J3 = H, equivalently
    J3 H is symmetric); the negative control H' is not; the coupled sub-block of H has
    negative discriminant -4 (complex pair 3 +- i, allowed for a J-self-adjoint block but not
    for a symmetric one), while the symmetric control has discriminant +4 (real pair 2, 4). -/
theorem krein3_block :
    M3.mul J3 J3 = M3.one /\
    M3.mul J3 (M3.mul (M3.tr H3) J3) = H3 /\
    M3.tr (M3.mul J3 H3) = M3.mul J3 H3 /\
    M3.mul J3 (M3.mul (M3.tr H3bad) J3) ≠ H3bad /\
    blockDisc H3 = -4 /\ blockDisc H3bad = 4 := by
  decide

/-! ## Section E. Spin-2 channel budgets and the corner symplectic bound

  E1-E3 recompute Module 1's exact spin-0 channel fractions from first principles. For the
  axisymmetric examples the spin-0 product sigma * conj(sigma) depends on x = cos(theta) only:
      |2Y20|^2           is proportional to (1 - x^2)^2,
      |2Y22|^2           is proportional to (1 + x)^4,
      |2Y20 + i 2Y30|^2  is proportional to (1 - x^2)^2 (1 + 7 x^2).
  The m = 0 spin-weighted harmonics are real, so the chiral cross term cancels, and
  105/15 = 7 is the ratio of the squared normalizations of 2Y30 and 2Y20. Expanding f in
  Legendre polynomials and splitting at band L, the share of integral f^2 dx carried by
  Q f = (1 - P_L) f is the missing fraction of the repeated projection. The spin-4 channel
  sigma^2 needs l >= 4, so it is missing entirely at L = 2, 3; that selection rule is not
  restated here.

  E4 is the rational part of the Module 3 corner symplectic eigenvalue,
      pi^2 nu_l^2 = (2l-1)^2 (2l+1)^2 (2l+3)^2 / (6 (l-1) l^2 (l+1)^2 (l+2)).
  The difference 3 (2l-1)^2 (2l+1)^2 (2l+3)^2 - 192 (l-1) l^2 (l+1)^2 (l+2) is the positive
  quartic 144 l^4 + 288 l^3 + 180 l^2 + 36 l + 27. So pi^2 nu_l^2 > 32/3 for every l >= 2,
  and pi^2 nu_l^2 -> 32/3 as l grows, since both sides have degree 6 and leading
  coefficient 192. With the classical bound pi < 22/7 (not proved here) and
  (22/7)^2 = 484/49 < 32/3, this gives nu_l > 1: every pulled-back area-expansion corner
  mode is mixed. -/

/-- (1 - x^2)^2, the spin-0 channel of |2Y20|^2 up to a positive constant. -/
def F20 : List Int := [1, 0, -2, 0, 1]

/-- 105 P_2 F20 = 56 L0 - 40 L2, i.e. P_2 F20 = (8/15) P0 - (16/21) P2. -/
def PF20 : List Int := padd (psmul 56 L0) (psmul (-40) L2)

/-- 105 Q_2 F20 = 3 L4, i.e. Q_2 F20 = (8/35) P4. -/
def QF20 : List Int := psmul 3 L4

/-- (E1) |2Y20|^2 at band L = 2: 105 F20 = PF20 + QF20 exactly, integral F20^2 dx = 256/315,
    the band part is orthogonal to the tail, and the tail carries 1/70 of integral F20^2 dx
    (Module 1: relative_missing_spin0 = 1/70). -/
theorem spin2_Y20_channel_budget :
    psmul 105 F20 = padd PF20 QF20 /\
    QEq (integD (pmul F20 F20)) Dden 256 315 /\
    integD (pmul PF20 QF20) = 0 /\
    QEq (integD (pmul QF20 QF20)) (105 * 105 * integD (pmul F20 F20)) 1 70 := by
  decide

/-- (1 + x)^4, the spin-0 channel of |2Y22|^2 up to a positive constant. -/
def F22 : List Int := [1, 4, 6, 4, 1]

/-- 35 P_2 F22 = 112 L0 + 224 L1 + 80 L2, i.e. P_2 F22 = (16/5) P0 + (32/5) P1 + (32/7) P2. -/
def PF22 : List Int := padd (padd (psmul 112 L0) (psmul 224 L1)) (psmul 80 L2)

/-- 35 Q_2 F22 = 28 L3 + L4, i.e. Q_2 F22 = (8/5) P3 + (8/35) P4. -/
def QF22 : List Int := padd (psmul 28 L3) L4

/-- (E2) |2Y22|^2 at band L = 2: odd l appear because the spin-weighted product is not
    parity-even; integral F22^2 dx = 512/9 and the tail carries 16/1225 of it
    (Module 1: relative_missing_spin0 = 16/1225). -/
theorem spin2_Y22_channel_budget :
    psmul 35 F22 = padd PF22 QF22 /\
    QEq (integD (pmul F22 F22)) Dden 512 9 /\
    integD (pmul PF22 QF22) = 0 /\
    QEq (integD (pmul QF22 QF22)) (35 * 35 * integD (pmul F22 F22)) 16 1225 := by
  decide

/-- (1 - x^2)^2 (1 + 7 x^2), the spin-0 channel of |2Y20 + i 2Y30|^2 up to a positive
    constant. -/
def F23 : List Int := [1, 0, 5, 0, -13, 0, 7]

/-- 1155 P_3 F23 = 1232 L0 - 440 L2, i.e. P_3 F23 = (16/15) P0 - (16/21) P2. -/
def PF23 : List Int := padd (psmul 1232 L0) (psmul (-440) L2)

/-- 1155 Q_3 F23 = -114 L4 + 35 L6, i.e. Q_3 F23 = -(304/385) P4 + (16/33) P6. -/
def QF23 : List Int := padd (psmul (-114) L4) (psmul 35 L6)

/-- (E3) Chiral mixture 2Y20 + i 2Y30 at band L = 3: integral F23^2 dx = 120832/45045 and the
    tail carries 269/4130 of it (Module 1: relative_missing_spin0 = 269/4130). Degree 12 is
    the exactness limit of `integD`, and F23^2 has degree exactly 12. -/
theorem spin2_chiral_mixture_channel_budget :
    psmul 1155 F23 = padd PF23 QF23 /\
    QEq (integD (pmul F23 F23)) Dden 120832 45045 /\
    integD (pmul PF23 QF23) = 0 /\
    QEq (integD (pmul QF23 QF23)) (1155 * 1155 * integD (pmul F23 F23)) 269 4130 := by
  decide

/-- (E4a) Corner symplectic identity, for every integer l (core `grind` ring solver):
      3 [(2l-1)(2l+1)(2l+3)]^2 - 192 (l-1) l^2 (l+1)^2 (l+2)
        = 144 l^4 + 288 l^3 + 180 l^2 + 36 l + 27. -/
theorem corner_nu_identity (l : Int) :
    3 * (((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) * ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)))
      - 192 * ((l - 1) * (l * l) * ((l + 1) * (l + 1)) * (l + 2))
      = 144 * (l * l * l * l) + 288 * (l * l * l) + 180 * (l * l) + 36 * l + 27 := by
  grind

/-- (E4b) pi^2 nu_l^2 > 32/3 for every l >= 2, in the cross-multiplied form
    192 (l-1) l^2 (l+1)^2 (l+2) < 3 [(2l-1)(2l+1)(2l+3)]^2
    (the common factor 18 (l-1) l^2 (l+1)^2 (l+2) is positive for l >= 2). -/
theorem corner_nu_sq_gt_32_over_3 (l : Int) (hl : 2 <= l) :
    192 * ((l - 1) * (l * l) * ((l + 1) * (l + 1)) * (l + 2)) <
      3 * (((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) * ((2 * l - 1) * (2 * l + 1) * (2 * l + 3))) := by
  have h := corner_nu_identity l
  have h2 : 0 <= l * l := sq_nonneg_int l
  have h3 : 0 <= l * l * l := Int.mul_nonneg h2 (by omega)
  have h4 : 0 <= l * l * l * l := Int.mul_nonneg h3 (by omega)
  omega

/-- (E4c) (22/7)^2 = 484/49 < 32/3. With the classical bound pi < 22/7 (not proved here)
    this gives pi^2 < 32/3 < pi^2 nu_l^2, i.e. nu_l > 1 for every l >= 2. -/
theorem archimedes_square_below_32_over_3 : 3 * 484 < 32 * 49 := by
  decide

end Wave13Track1

#print axioms Wave13Track1.parseval_split
#print axioms Wave13Track1.flux_identity
#print axioms Wave13Track1.cubic_agreement
#print axioms Wave13Track1.cubic_agreement_of_inband
#print axioms Wave13Track1.defect_nonneg
#print axioms Wave13Track1.tail_monotone
#print axioms Wave13Track1.projP_idem
#print axioms Wave13Track1.projQ_idem
#print axioms Wave13Track1.projP_projQ
#print axioms Wave13Track1.projQ_projP
#print axioms Wave13Track1.projP_add_projQ
#print axioms Wave13Track1.projP_orth_projQ
#print axioms Wave13Track1.iter_add
#print axioms Wave13Track1.slice_preservation
#print axioms Wave13Track1.slice_preservation_of_fixed
#print axioms Wave13Track1.commuting_factorization
#print axioms Wave13Track1.weight_table_exact
#print axioms Wave13Track1.legendre_orthogonality
#print axioms Wave13Track1.legendre_normalization
#print axioms Wave13Track1.u_sq_expansion
#print axioms Wave13Track1.u_sq_coefficients_are_gaunt
#print axioms Wave13Track1.quartic_band_budget
#print axioms Wave13Track1.sextic_band_budget
#print axioms Wave13Track1.gaunt_selection
#print axioms Wave13Track1.krein_metric_involution
#print axioms Wave13Track1.boost_J_unitary
#print axioms Wave13Track1.gupta_bleuler_null_vector
#print axioms Wave13Track1.bch_second_order_instance
#print axioms Wave13Track1.bch_commutator_generic
#print axioms Wave13Track1.krein3_block
#print axioms Wave13Track1.spin2_Y20_channel_budget
#print axioms Wave13Track1.spin2_Y22_channel_budget
#print axioms Wave13Track1.spin2_chiral_mixture_channel_budget
#print axioms Wave13Track1.corner_nu_identity
#print axioms Wave13Track1.corner_nu_sq_gt_32_over_3
#print axioms Wave13Track1.archimedes_square_below_32_over_3
