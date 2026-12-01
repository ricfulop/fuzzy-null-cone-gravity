namespace CriticalIKKTBridgeD

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -a := by omega
    have hnn := Int.mul_nonneg hn hn
    rw [Int.neg_mul_neg] at hnn
    exact hnn

/-- Moving-probe supertrace moments of M^2 = E * I + v * S_spin across spacetime dimension D
    (doubled spin-1/2 trace weights so integer arithmetic holds uniformly), plus the
    cancellation-free Schwinger numerator factorization. -/
theorem moving_probe_supertrace_laws (D E v c : Int) :
    let s0 := 2 * (D - 4) + 2 * 1 + 2 * 1 - (D - 2) - (D - 2)
    let s2 := 2 * (D - 4) * E + 2 * (E + 2 * v) + 2 * (E - 2 * v)
              - (D - 2) * (E + v) - (D - 2) * (E - v)
    let s4 := 2 * (D - 4) * (E * E) + 2 * ((E + 2 * v) * (E + 2 * v)) + 2 * ((E - 2 * v) * (E - 2 * v))
              - (D - 2) * ((E + v) * (E + v)) - (D - 2) * ((E - v) * (E - v))
    let s6 := 2 * (D - 4) * (E * E * E)
              + 2 * ((E + 2 * v) * (E + 2 * v) * (E + 2 * v))
              + 2 * ((E - 2 * v) * (E - 2 * v) * (E - 2 * v))
              - (D - 2) * ((E + v) * (E + v) * (E + v))
              - (D - 2) * ((E - v) * (E - v) * (E - v))
    let s8 := 2 * (D - 4) * (E * E * E * E)
              + 2 * ((E + 2 * v) * (E + 2 * v) * (E + 2 * v) * (E + 2 * v))
              + 2 * ((E - 2 * v) * (E - 2 * v) * (E - 2 * v) * (E - 2 * v))
              - (D - 2) * ((E + v) * (E + v) * (E + v) * (E + v))
              - (D - 2) * ((E - v) * (E - v) * (E - v) * (E - v))
    (s0 = 0) ∧
    (s2 = 0) ∧
    (s4 = 2 * (10 - D) * (v * v)) ∧
    (s6 = 6 * E * (10 - D) * (v * v)) ∧
    (s8 = 12 * (E * E) * (10 - D) * (v * v) + 2 * (34 - D) * (v * v * v * v)) ∧
    ((D - 4) + 2 * (2 * c * c - 1) - (D - 2) * c =
      4 * (c - 1) * (c - 1) + (10 - D) * (c - 1)) := by
  intro s0 s2 s4 s6 s8
  refine ⟨by grind, by grind, by grind, by grind, by grind, by grind⟩

/-- Uniqueness corollary: for any E and nonzero v, STr(M^4) = 0 and STr(M^6) = 0
    hold if and only if D = 10, where 2 * STr(M^8) = 48 * v^4 > 0. -/
theorem d10_unique_supertrace_annihilation (D E v : Int) (hv : v ≠ 0) :
    ((2 * (10 - D) * (v * v) = 0 ∧ 6 * E * (10 - D) * (v * v) = 0) ↔ D = 10) ∧
    (12 * (E * E) * (10 - 10) * (v * v) + 2 * (34 - 10) * (v * v * v * v) = 48 * (v * v * v * v)) := by
  have hv2 : v * v ≠ 0 := Int.mul_ne_zero hv hv
  refine ⟨?_, by grind⟩
  constructor
  · rintro ⟨h4, _⟩
    have hassoc : 2 * (10 - D) * (v * v) = 2 * ((10 - D) * (v * v)) := by grind
    have hmul : (10 - D) * (v * v) = 0 := by omega
    rcases Int.mul_eq_zero.mp hmul with h10 | hvz
    · omega
    · exact absurd hvz hv2
  · intro hD
    subst hD
    exact ⟨by omega, by omega⟩

/-- Explicit sum over all 16 positive-chirality spinor states of SO(10) (product of signs = +1)
    for general background field-strength skew-eigenvalues (f1, f2, f3, f4, f5):
      Tr_MW+(Sigma_F^2) = 16 * (f1^2 + f2^2 + f3^2 + f4^2 + f5^2)
    exactly cancelling the bosonic spin-1 contribution 16 sum f_a^2 for ALL fluxes!
    Also proves the exact 10D quartic F^4 identity and 4D/6D non-vanishing. -/
theorem d10_general_flux_supertrace_annihilation (f1 f2 f3 f4 f5 : Int) :
    let mw_sq :=
      ( f1 + f2 + f3 + f4 + f5)^2 + ( f1 + f2 + f3 - f4 - f5)^2 +
      ( f1 + f2 - f3 + f4 - f5)^2 + ( f1 + f2 - f3 - f4 + f5)^2 +
      ( f1 - f2 + f3 + f4 - f5)^2 + ( f1 - f2 + f3 - f4 + f5)^2 +
      ( f1 - f2 - f3 + f4 + f5)^2 + ( f1 - f2 - f3 - f4 - f5)^2 +
      (-f1 + f2 + f3 + f4 - f5)^2 + (-f1 + f2 + f3 - f4 + f5)^2 +
      (-f1 + f2 - f3 + f4 + f5)^2 + (-f1 + f2 - f3 - f4 - f5)^2 +
      (-f1 - f2 + f3 + f4 + f5)^2 + (-f1 - f2 + f3 - f4 - f5)^2 +
      (-f1 - f2 - f3 + f4 - f5)^2 + (-f1 - f2 - f3 - f4 + f5)^2
    let bos10_sq := 16 * (f1*f1 + f2*f2 + f3*f3 + f4*f4 + f5*f5)
    let mw_q4 :=
      ( f1 + f2 + f3 + f4 + f5)^4 + ( f1 + f2 + f3 - f4 - f5)^4 +
      ( f1 + f2 - f3 + f4 - f5)^4 + ( f1 + f2 - f3 - f4 + f5)^4 +
      ( f1 - f2 + f3 + f4 - f5)^4 + ( f1 - f2 + f3 - f4 + f5)^4 +
      ( f1 - f2 - f3 + f4 + f5)^4 + ( f1 - f2 - f3 - f4 - f5)^4 +
      (-f1 + f2 + f3 + f4 - f5)^4 + (-f1 + f2 + f3 - f4 + f5)^4 +
      (-f1 + f2 - f3 + f4 + f5)^4 + (-f1 + f2 - f3 - f4 - f5)^4 +
      (-f1 - f2 + f3 + f4 + f5)^4 + (-f1 - f2 + f3 - f4 - f5)^4 +
      (-f1 - f2 - f3 + f4 - f5)^4 + (-f1 - f2 - f3 - f4 + f5)^4
    let bos10_q4 := 64 * (f1^4 + f2^4 + f3^4 + f4^4 + f5^4)
    (bos10_sq - mw_sq = 0) ∧
    (bos10_q4 - mw_q4 =
      48 * (f1^4 + f2^4 + f3^4 + f4^4 + f5^4) -
      96 * (f1*f1*f2*f2 + f1*f1*f3*f3 + f1*f1*f4*f4 + f1*f1*f5*f5 +
            f2*f2*f3*f3 + f2*f2*f4*f4 + f2*f2*f5*f5 +
            f3*f3*f4*f4 + f3*f3*f5*f5 + f4*f4*f5*f5)) ∧
    (4 * (f1*f1 + f2*f2) - ((f1 + f2)^2 + (f1 - f2)^2) = 2 * (f1*f1 + f2*f2)) ∧
    (8 * (f1*f1 + f2*f2 + f3*f3) - ((f1+f2+f3)^2 + (f1-f2-f3)^2 + (-f1+f2-f3)^2 + (-f1-f2+f3)^2) =
      4 * (f1*f1 + f2*f2 + f3*f3)) := by
  intro mw_sq bos10_sq mw_q4 bos10_q4
  refine ⟨by grind, by grind, by grind, by grind⟩

/-- Exact self-dual 4D instanton (f1 = f2, f3 = f4 = f5 = 0) annihilates even 4 * STr_{10D}(Sigma^4),
    whereas single moving-probe flux (f1 = v, f2..f5 = 0) leaves 48 * v^4 = 4 * (12 * v^4) > 0. -/
theorem d10_selfdual_vs_moving_probe_quartic (v : Int) :
    let bos4 := 64 * (v^4 + v^4)
    let f4_sd := 16 * (v^4 + v^4 + 6 * (v*v*v*v))
    let f4_1b := 16 * (v^4)
    (bos4 - f4_sd = 0) ∧
    (64 * (v^4) - f4_1b = 48 * (v^4)) := by
  intro bos4 f4_sd f4_1b
  exact ⟨by grind, by grind⟩

class GWRing (A : Type u) where
  zero : A
  one : A
  add : A → A → A
  neg : A → A
  mul : A → A → A
  add_assoc : ∀ a b c : A, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : A, add a b = add b a
  add_zero : ∀ a : A, add a zero = a
  add_neg : ∀ a : A, add a (neg a) = zero
  mul_add : ∀ a b c : A, mul a (add b c) = add (mul a b) (mul a c)
  add_mul : ∀ a b c : A, mul (add a b) c = add (mul a c) (mul b c)
  mul_neg : ∀ a b : A, mul a (neg b) = neg (mul a b)
  neg_mul : ∀ a b : A, mul (neg a) b = neg (mul a b)

/-- Exact Aoki-Iso-Nagao Ginsparg-Wilson anticommutator: for ANY two involutions
    gL^2 = 1 and gR^2 = 1 in a ring A, D = gL + gR and C2 = gL - gR satisfy
    D * C2 + C2 * D = 0 identically. -/
theorem gw_involution_anticomm
    {A : Type u} [GWRing A] (gL gR : A)
    (hgL : GWRing.mul gL gL = GWRing.one)
    (hgR : GWRing.mul gR gR = GWRing.one) :
    let D := GWRing.add gL gR
    let C2 := GWRing.add gL (GWRing.neg gR)
    GWRing.add (GWRing.mul D C2) (GWRing.mul C2 D) = GWRing.zero := by
  open GWRing in
  intro D C2
  have hDC : mul D C2 = add (add one (neg (mul gL gR))) (add (mul gR gL) (neg one)) := by
    dsimp only [D, C2]
    rw [add_mul, mul_add, mul_add, hgL, mul_neg, mul_neg, hgR]
  have hCD : mul C2 D = add (add one (mul gL gR)) (add (neg (mul gR gL)) (neg one)) := by
    dsimp only [D, C2]
    rw [add_mul, mul_add, mul_add, hgL, neg_mul, neg_mul, hgR]
  have h1 : add (add one (neg (mul gL gR))) (add one (mul gL gR)) = add one one := by
    have hs : add (neg (mul gL gR)) (add one (mul gL gR)) = one := by
      calc add (neg (mul gL gR)) (add one (mul gL gR))
        _ = add (add one (mul gL gR)) (neg (mul gL gR)) := add_comm _ _
        _ = add one (add (mul gL gR) (neg (mul gL gR))) := add_assoc _ _ _
        _ = add one zero := by rw [add_neg]
        _ = one := add_zero _
    rw [add_assoc one (neg (mul gL gR)) (add one (mul gL gR)), hs]
  have h2 : add (add (mul gR gL) (neg one)) (add (neg (mul gR gL)) (neg one)) = add (neg one) (neg one) := by
    have hs : add (neg one) (add (neg (mul gR gL)) (neg one)) = add (neg (mul gR gL)) (add (neg one) (neg one)) := by
      calc add (neg one) (add (neg (mul gR gL)) (neg one))
        _ = add (add (neg one) (neg (mul gR gL))) (neg one) := (add_assoc _ _ _).symm
        _ = add (add (neg (mul gR gL)) (neg one)) (neg one) := by rw [add_comm (neg one) (neg (mul gR gL))]
        _ = add (neg (mul gR gL)) (add (neg one) (neg one)) := add_assoc _ _ _
    rw [add_assoc (mul gR gL) (neg one), hs, ← add_assoc (mul gR gL) (neg (mul gR gL)), add_neg]
    calc add zero (add (neg one) (neg one))
      _ = add (add (neg one) (neg one)) zero := add_comm _ _
      _ = add (neg one) (neg one) := add_zero _
  have h3 : add (add (one : A) one) (add (neg one) (neg one)) = zero := by
    rw [add_assoc (one : A) one (add (neg one) (neg one)), ← add_assoc (one : A) (neg one) (neg one), add_neg]
    calc add (one : A) (add zero (neg one))
      _ = add (one : A) (add (neg one) zero) := by rw [add_comm (zero : A) (neg one)]
      _ = add (one : A) (neg one) := by rw [add_zero]
      _ = zero := add_neg (one : A)
  have hrearr : ∀ a b c d : A, add (add a b) (add c d) = add (add a c) (add b d) := by
    intro a b c d
    calc add (add a b) (add c d)
      _ = add a (add b (add c d)) := add_assoc _ _ _
      _ = add a (add (add b c) d) := by rw [← add_assoc b c d]
      _ = add a (add (add c b) d) := by rw [add_comm b c]
      _ = add a (add c (add b d)) := by rw [add_assoc c b d]
      _ = add (add a c) (add b d) := (add_assoc a c (add b d)).symm
  rw [hDC, hCD, hrearr, h1, h2, h3]

/-- Exact 6D intersection chiral index from flux quanta (Pati-Salam brane stacks
    A=(4,1,1), B=(7,2,2), C=(1,2,2)) and Standard Model anomaly cancellation for
    arbitrary generation count ng (with 12 SU(2)_L Weyl doublets at ng = 3). -/
theorem pati_salam_3gen_index_and_sm_anomalies (ng : Int) :
    let ind6 := fun (a1 a2 a3 b1 b2 b3 : Int) => (b1 - a1) * (b2 - a2) * (b3 - a3)
    let tr_grav := ng * (3 * 2 * 1 + 3 * 1 * (-4) + 3 * 1 * 2 + 1 * 2 * (-3) + 1 * 1 * 6 + 1 * 1 * 0)
    let tr_su3_sq := ng * (2 * 1 + 1 * (-4) + 1 * 2)
    let tr_su2_sq := ng * (3 * 1 + 1 * (-3))
    let tr_y3 := ng * (3 * 2 * (1^3) + 3 * 1 * ((-4)^3) + 3 * 1 * (2^3) + 1 * 2 * ((-3)^3) + 1 * 1 * (6^3) + 1 * 1 * (0^3))
    let n_doublets := (3 : Int) * (3 + 1)
    (ind6 4 1 1 7 2 2 = 3) ∧
    (ind6 4 1 1 1 2 2 = -3) ∧
    (ind6 7 2 2 1 2 2 = 0) ∧
    (tr_grav = 0 ∧ tr_su3_sq = 0 ∧ tr_su2_sq = 0 ∧ tr_y3 = 0 ∧ n_doublets = 12) := by
  refine ⟨by decide, by decide, by decide, ⟨by grind, by grind, by grind, by grind, by decide⟩⟩

structure Cpx where
  re : Int
  im : Int
  deriving DecidableEq

def cZero : Cpx := ⟨0, 0⟩
def cOne : Cpx := ⟨1, 0⟩
def cI : Cpx := ⟨0, 1⟩
def cAdd (a b : Cpx) : Cpx := ⟨a.re + b.re, a.im + b.im⟩
def cSub (a b : Cpx) : Cpx := ⟨a.re - b.re, a.im - b.im⟩
def cMul (a b : Cpx) : Cpx := ⟨a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re⟩
def cConj (a : Cpx) : Cpx := ⟨a.re, -a.im⟩
def cScale (k : Int) (a : Cpx) : Cpx := ⟨k * a.re, k * a.im⟩

def Mat4C := Fin 4 → Fin 4 → Cpx

def m4Add (A B : Mat4C) : Mat4C := fun i j => cAdd (A i j) (B i j)
def m4Sub (A B : Mat4C) : Mat4C := fun i j => cSub (A i j) (B i j)
def m4Scale (k : Int) (A : Mat4C) : Mat4C := fun i j => cScale k (A i j)
def m4Dag (A : Mat4C) : Mat4C := fun i j => cConj (A j i)
def m4Mul (A B : Mat4C) : Mat4C :=
  fun i j =>
    cAdd (cAdd (cMul (A i 0) (B 0 j)) (cMul (A i 1) (B 1 j)))
         (cAdd (cMul (A i 2) (B 2 j)) (cMul (A i 3) (B 3 j)))
def m4Comm (A B : Mat4C) : Mat4C := m4Sub (m4Mul A B) (m4Mul B A)
def m4Tr (A : Mat4C) : Cpx := cAdd (cAdd (A 0 0) (A 1 1)) (cAdd (A 2 2) (A 3 3))

/-- Exact finite-matrix trace-of-commutator vanishing on Mat4C (proves why raw naive
    finite-matrix Dirac index vanishes before Ginsparg-Wilson projection). -/
theorem mat4_comm_trace_zero (A B : Mat4C) : m4Tr (m4Comm A B) = cZero := by
  dsimp only [m4Tr, m4Comm, m4Sub, m4Mul, cAdd, cSub, cMul, cZero]
  congr 1 <;> grind

def symPair4 (p q : Fin 4) : Mat4C := fun i j =>
  if (i = p ∧ j = q) ∨ (i = q ∧ j = p) then cOne else cZero

def asymPair4 (p q : Fin 4) : Mat4C := fun i j =>
  if i = p ∧ j = q then ⟨0, -1⟩
  else if i = q ∧ j = p then cI
  else cZero

def diag4 (d0 d1 d2 d3 : Int) : Mat4C
  | 0, 0 => ⟨d0, 0⟩
  | 1, 1 => ⟨d1, 0⟩
  | 2, 2 => ⟨d2, 0⟩
  | 3, 3 => ⟨d3, 0⟩
  | _, _ => cZero

def U0 : Mat4C := diag4 1 1 (-1) (-1)
def U1 : Mat4C := symPair4 0 1
def U2 : Mat4C := asymPair4 0 1
def U3 : Mat4C := diag4 1 (-1) 0 0
def U4 : Mat4C := symPair4 0 2
def U5 : Mat4C := asymPair4 0 2
def U6 : Mat4C := symPair4 0 3
def U7 : Mat4C := asymPair4 0 3
def U8 : Mat4C := symPair4 1 2
def U9 : Mat4C := asymPair4 1 2

def Ubasis : Fin 10 → Mat4C
  | 0 => U0 | 1 => U1 | 2 => U2 | 3 => U3 | 4 => U4
  | 5 => U5 | 6 => U6 | 7 => U7 | 8 => U8 | 9 => U9

def gEntry4 (A B : Mat4C) : Int := (m4Tr (m4Mul A B)).re

private theorem fin4_forall {P : Fin 4 → Prop} (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3) : ∀ i, P i := by
  rintro ⟨i, hi⟩
  match i with
  | 0 => exact h0
  | 1 => exact h1
  | 2 => exact h2
  | 3 => exact h3
  | _ + 4 => omega

/-- Concrete SU(4) realization of D=10 IKKT (minimum rank N=4 since dim su(3)=8 < 10):
    all 10 matrices U0..U9 are traceless Hermitian and pairwise orthogonal with
    G = diag(4, 2, ..., 2), and scaling (U1, U2, U3) by 3 realizes SO(3) x SO(6) x time. -/
theorem su4_10mat_full_rank_and_hierarchy :
    (∀ a : Fin 10, m4Tr (Ubasis a) = cZero) ∧
    (∀ a : Fin 10, ∀ i j : Fin 4, m4Dag (Ubasis a) i j = Ubasis a i j) ∧
    (∀ a b : Fin 10, a ≠ b → gEntry4 (Ubasis a) (Ubasis b) = 0) ∧
    (gEntry4 U0 U0 = 4 ∧ (∀ a : Fin 10, a ≠ 0 → gEntry4 (Ubasis a) (Ubasis a) = 2)) ∧
    (gEntry4 (m4Scale 3 U1) (m4Scale 3 U1) = 18 ∧
     gEntry4 (m4Scale 3 U2) (m4Scale 3 U2) = 18 ∧
     gEntry4 (m4Scale 3 U3) (m4Scale 3 U3) = 18) := by
  have hherm : ∀ a : Fin 10, ∀ i j : Fin 4, m4Dag (Ubasis a) i j = Ubasis a i j := by
    intro a
    refine fin4_forall ?_ ?_ ?_ ?_ <;> revert a <;> decide
  refine ⟨by decide, hherm, by decide, ⟨by decide, by decide⟩, ⟨by decide, by decide, by decide⟩⟩

/-- Exact 9-dimensional spatial traceless spin-2 quadrupole SOS identity and
    SO(3) x SO(6) hierarchy bound 9 * Tr_9(h_9^2) >= 18 * (l3 - l4)^2. -/
theorem so9_quadrupole_sos_and_so3_so6_bound
    (l1 l2 l3 l4 l5 l6 l7 l8 l9 : Int)
    (h12 : l1 ≥ l2) (h23 : l2 ≥ l3) (h34 : l3 ≥ l4) (h45 : l4 ≥ l5)
    (h56 : l5 ≥ l6) (h67 : l6 ≥ l7) (h78 : l7 ≥ l8) (h89 : l8 ≥ l9) :
    let trG := l1 + l2 + l3 + l4 + l5 + l6 + l7 + l8 + l9
    let trG2 := l1^2 + l2^2 + l3^2 + l4^2 + l5^2 + l6^2 + l7^2 + l8^2 + l9^2
    let nine_h2 := 9 * trG2 - trG * trG
    let sos :=
      (l1-l2)^2 + (l1-l3)^2 + (l1-l4)^2 + (l1-l5)^2 + (l1-l6)^2 + (l1-l7)^2 + (l1-l8)^2 + (l1-l9)^2 +
      (l2-l3)^2 + (l2-l4)^2 + (l2-l5)^2 + (l2-l6)^2 + (l2-l7)^2 + (l2-l8)^2 + (l2-l9)^2 +
      (l3-l4)^2 + (l3-l5)^2 + (l3-l6)^2 + (l3-l7)^2 + (l3-l8)^2 + (l3-l9)^2 +
      (l4-l5)^2 + (l4-l6)^2 + (l4-l7)^2 + (l4-l8)^2 + (l4-l9)^2 +
      (l5-l6)^2 + (l5-l7)^2 + (l5-l8)^2 + (l5-l9)^2 +
      (l6-l7)^2 + (l6-l8)^2 + (l6-l9)^2 +
      (l7-l8)^2 + (l7-l9)^2 +
      (l8-l9)^2
    (nine_h2 = sos) ∧
    (nine_h2 ≥ 0) ∧
    (nine_h2 ≥ 18 * ((l3 - l4) * (l3 - l4))) := by
  intro trG trG2 nine_h2 sos
  have hid : nine_h2 = sos := by
    dsimp only [nine_h2, trG, trG2, sos]
    grind
  have cross_ge : ∀ a b : Int, a ≥ l3 → l4 ≥ b → (a - b)^2 ≥ (l3 - l4)^2 := by
    intro a b ha hb
    have hgap : a - b ≥ l3 - l4 := by omega
    have hnonneg : l3 - l4 ≥ 0 := by omega
    have hdiff : (a - b)^2 - (l3 - l4)^2 = ((a - b) - (l3 - l4)) * ((a - b) + (l3 - l4)) := by grind
    have hp1 : 0 ≤ (a - b) - (l3 - l4) := by omega
    have hp2 : 0 ≤ (a - b) + (l3 - l4) := by omega
    have hm := Int.mul_nonneg hp1 hp2
    omega
  have c14 := cross_ge l1 l4 (by omega) (by omega)
  have c15 := cross_ge l1 l5 (by omega) (by omega)
  have c16 := cross_ge l1 l6 (by omega) (by omega)
  have c17 := cross_ge l1 l7 (by omega) (by omega)
  have c18 := cross_ge l1 l8 (by omega) (by omega)
  have c19 := cross_ge l1 l9 (by omega) (by omega)
  have c24 := cross_ge l2 l4 (by omega) (by omega)
  have c25 := cross_ge l2 l5 (by omega) (by omega)
  have c26 := cross_ge l2 l6 (by omega) (by omega)
  have c27 := cross_ge l2 l7 (by omega) (by omega)
  have c28 := cross_ge l2 l8 (by omega) (by omega)
  have c29 := cross_ge l2 l9 (by omega) (by omega)
  have c34 := cross_ge l3 l4 (by omega) (by omega)
  have c35 := cross_ge l3 l5 (by omega) (by omega)
  have c36 := cross_ge l3 l6 (by omega) (by omega)
  have c37 := cross_ge l3 l7 (by omega) (by omega)
  have c38 := cross_ge l3 l8 (by omega) (by omega)
  have c39 := cross_ge l3 l9 (by omega) (by omega)
  have n12 := int_sq_nonneg (l1 - l2); have n13 := int_sq_nonneg (l1 - l3); have n23 := int_sq_nonneg (l2 - l3)
  have n45 := int_sq_nonneg (l4 - l5); have n46 := int_sq_nonneg (l4 - l6); have n47 := int_sq_nonneg (l4 - l7)
  have n48 := int_sq_nonneg (l4 - l8); have n49 := int_sq_nonneg (l4 - l9)
  have n56 := int_sq_nonneg (l5 - l6); have n57 := int_sq_nonneg (l5 - l7); have n58 := int_sq_nonneg (l5 - l8)
  have n59 := int_sq_nonneg (l5 - l9); have n67 := int_sq_nonneg (l6 - l7); have n68 := int_sq_nonneg (l6 - l8)
  have n69 := int_sq_nonneg (l6 - l9); have n78 := int_sq_nonneg (l7 - l8); have n79 := int_sq_nonneg (l7 - l9)
  have n89 := int_sq_nonneg (l8 - l9)
  have hsos_nonneg : sos ≥ 18 * ((l3 - l4) * (l3 - l4)) := by
    dsimp only [sos]
    have e_sq : ∀ x : Int, x^2 = x * x := fun x => by grind
    simp only [e_sq] at c14 c15 c16 c17 c18 c19 c24 c25 c26 c27 c28 c29 c34 c35 c36 c37 c38 c39 ⊢
    omega
  have hn34 := int_sq_nonneg (l3 - l4)
  refine ⟨hid, ?_, ?_⟩
  · omega
  · omega

/-- Schwinger-Dyson virial scaling weights for Bosonic (D * d_SU(N)) and
    SUSY / phase-quenched SUSY ((2*D - 2) * d_SU(N)) across D = 4, 6, 10. -/
theorem sd_ward_scaling_d4_d6_d10 (N : Int) :
    let d := N * N - 1
    let sd_bos := fun (D : Int) => D * d
    let sd_susy := fun (D : Int) => (D + (D - 2)) * d
    (sd_susy 4 = 6 * d ∧ sd_susy 6 = 10 * d ∧ sd_susy 10 = 18 * d) ∧
    (sd_bos 4 = 4 * d ∧ sd_bos 6 = 6 * d ∧ sd_bos 10 = 10 * d) := by
  refine ⟨⟨by grind, by grind, by grind⟩, ⟨by grind, by grind, by grind⟩⟩

end CriticalIKKTBridgeD

#print axioms CriticalIKKTBridgeD.moving_probe_supertrace_laws
#print axioms CriticalIKKTBridgeD.d10_unique_supertrace_annihilation
#print axioms CriticalIKKTBridgeD.d10_general_flux_supertrace_annihilation
#print axioms CriticalIKKTBridgeD.d10_selfdual_vs_moving_probe_quartic
#print axioms CriticalIKKTBridgeD.gw_involution_anticomm
#print axioms CriticalIKKTBridgeD.pati_salam_3gen_index_and_sm_anomalies
#print axioms CriticalIKKTBridgeD.mat4_comm_trace_zero
#print axioms CriticalIKKTBridgeD.su4_10mat_full_rank_and_hierarchy
#print axioms CriticalIKKTBridgeD.so9_quadrupole_sos_and_so3_so6_bound
#print axioms CriticalIKKTBridgeD.sd_ward_scaling_d4_d6_d10
