/-
Audit X21A: finite arithmetic of the compact Klein 2+2+1 stop/go.
Pure Init, Lean 4.36.0.

What this file covers, exactly:
  1. CR1 sign algebra.  Under s -> -s the coefficient characters are (i,-i,i,j,-j,j,k,-k).
     The trace relation a3 = c a6 a8 forces p(c) = -ijk; the relation a2 = -c (a6 a7 + a5 a8)
     agrees; the printed p(c) = ijk violates a3 = c a6 a8 for all eight (i,j,k).  The Table 10
     column (i,j,k) = (-,+,-) then makes theta3 and theta6 odd besides theta7.
  2. Lift characters.  For a diagonal lift with factor characters mu1 mu2 mu3 = lambda and
     spectral scaling rho = lambda p(w), the coefficient c has natural character p(w).  With
     lambda = +1 and rho = -1 exactly one ruling flips; O(2,0) has no odd section when only the
     second ruling flips; a first-ruling flip with lambda = -1 makes a1 and c divisible by u0 u1.
  3. Effectivity.  (p, q, r, r') = (8, 7, 4, 4) is the unique solution of the linear system.
  4. Index table.  F_Y restrictions recomputed from the bundle classes, the Table 4 indices with
     the repaired Eq. (6.1): three families, two Higgs pairs, zero Higgs triplets, sum M = 0.
  5. Lefschetz sign sums.  The trace of the involution on H^0 - H^1 of O(d) on P1 is
     (1 + (-1)^d)/2 for -40 < d < 40; the u^c index-2 space splits (1,1) for both
     linearizations; three uniform-parity Q and u^c families are impossible with the fixed-point
     data of lift types A (8 points, chi_Y split 4/4) and C/D (4 points, split 2/2), by
     enumeration of all sign vectors and by a general omega lemma.
  6. Mixed anomaly matrix -2[[9,6],[6,4]] with null vector (2,-3); UDD theta2 and Higgs-mass
     charge neutrality and parities.
Not covered: the algebraic geometry (Atiyah-Bott itself, cohomology, monodromy, Tate orders).
Those inputs are computed exactly in the Python probes.
-/

inductive Sgn where
  | pos
  | neg
  deriving DecidableEq, Repr

namespace Sgn

def mul : Sgn → Sgn → Sgn
  | pos, x => x
  | neg, pos => neg
  | neg, neg => pos

def opp : Sgn → Sgn
  | pos => neg
  | neg => pos

def toInt : Sgn → Int
  | pos => 1
  | neg => -1

def pow : Sgn → Nat → Sgn
  | _, 0 => pos
  | s, n + 1 => mul s (pow s n)

end Sgn

instance : Mul Sgn := ⟨Sgn.mul⟩

open Sgn

/-! ## 1. CR1 -/

/-- Characters of (a1, ..., a8) under s -> -s with p(a1) = i, p(a4) = j, p(a7) = k. -/
def coeffChars (i j k : Sgn) : List Sgn := [i, opp i, i, j, opp j, j, k, opp k]

/-- p(c) read off from a3 = c a6 a8. -/
def forcedC (i j k : Sgn) : Sgn := i * j * opp k

theorem cr1_forced (i j k : Sgn) : forcedC i j k = opp (i * j * k) := by
  cases i <;> cases j <;> cases k <;> rfl

theorem cr1_a3_holds (i j k : Sgn) : opp (i * j * k) * j * opp k = i := by
  cases i <;> cases j <;> cases k <;> rfl

theorem cr1_a2_terms_agree (j k : Sgn) : j * k = opp j * opp k := by
  cases j <;> cases k <;> rfl

theorem cr1_a2_holds (i j k : Sgn) : opp (i * j * k) * (j * k) = opp i := by
  cases i <;> cases j <;> cases k <;> rfl

theorem cr1_printed_fails (i j k : Sgn) : (i * j * k) * j * opp k ≠ i := by
  cases i <;> cases j <;> cases k <;> decide

/-- Singlet characters (Table 7 defining equations) as functions of (i, j, k, p(c)). -/
def theta3 (_i _j _k c : Sgn) : Sgn := c
def theta6 (_i j k c : Sgn) : Sgn := c * (j * k) * (j * k)
def theta6' (i j k : Sgn) : Sgn := i * j * opp k
def theta7 (i _j k : Sgn) : Sgn := i * opp k

theorem theta6_terms_agree (i j k : Sgn) : theta6 i j k (opp (i * j * k)) = theta6' i j k := by
  cases i <;> cases j <;> cases k <;> rfl

theorem table10_column :
    forcedC neg pos neg = neg ∧ neg * pos * neg = pos ∧
    theta3 neg pos neg (opp (neg * pos * neg)) = neg ∧
    theta6 neg pos neg (opp (neg * pos * neg)) = neg ∧
    theta7 neg pos neg = neg ∧
    theta3 neg pos neg (neg * pos * neg) = pos ∧
    theta6 neg pos neg (neg * pos * neg) = pos := by decide

/-! ## 2. Lift characters -/

/-- Natural character of c = a3 / (a6 a8) with a3 ~ mu1, a6 ~ mu2, a8 ~ mu3 rho. -/
def cChar (mu1 mu2 mu3 rho : Sgn) : Sgn := mu1 * mu2 * (mu3 * rho)

theorem c_is_pw (mu1 mu2 mu3 lam pw : Sgn) (h : mu1 * mu2 * mu3 = lam) :
    cChar mu1 mu2 mu3 (lam * pw) = pw := by
  revert h
  cases mu1 <;> cases mu2 <;> cases mu3 <;> cases lam <;> cases pw <;> decide

theorem one_ruling_flips (eu ev : Sgn) (h : pos * (eu * ev) = neg) : eu ≠ ev := by
  revert h
  cases eu <;> cases ev <;> decide

/-- Natural characters of the monomials u0^2, u0 u1, u1^2 of O(2,0). -/
def charsO20 (eu : Sgn) : List Sgn := [pos, eu, pos]

theorem second_flip_kills_c : neg ∉ charsO20 pos := by decide

theorem first_flip_allows_c : neg ∈ charsO20 neg := by decide

/-- Exponents i of u1 in O(a, .) whose character eu^i equals chi. -/
def uExponents (a : Nat) (eu chi : Sgn) : List Nat :=
  (List.range (a + 1)).filter (fun i => decide (pow eu i = chi))

theorem typeB_a1_and_c_divisible_by_u0u1 :
    uExponents 4 neg neg = [1, 3] ∧ uExponents 2 neg neg = [1] := by decide

/-! ## 3. Effectivity -/

/-- Only three effectivity conditions are needed: the second entry of [c] = 2 chi1 - eta,
the first entry of [a4] = chi2 - 2 c1 and the first entry of [a7] = eta - c1 - chi1 - chi2. -/
theorem effectivity_unique (p q r r' : Int)
    (hN1 : p - q = 1) (hN2 : r - r' = 0)
    (hc1 : 0 ≤ 2 * q - 14) (ha4 : 0 ≤ r - 4) (ha7 : 0 ≤ 12 - p - r) :
    p = 8 ∧ q = 7 ∧ r = 4 ∧ r' = 4 := by
  omega

abbrev Cls := Int × Int

def dot (x y : Cls) : Int := x.1 * y.2 + x.2 * y.1
def addC (x y : Cls) : Cls := (x.1 + y.1, x.2 + y.2)
def scC (k : Int) (x : Cls) : Cls := (k * x.1, k * x.2)

def eta : Cls := (14, 14)
def c1 : Cls := (2, 2)
def FY : Cls := (-1, 1)

/-- Bundle classes (3.11), (3.13): a1, a2, a3, a4, a5, a6, a7, a8, c. -/
def bundles (x1 x2 : Cls) : List Cls :=
  [ addC x1 (scC (-2) c1), addC x1 (scC (-1) c1), x1,
    addC x2 (scC (-2) c1), addC x2 (scC (-1) c1), x2,
    addC eta (addC (scC (-1) c1) (addC (scC (-1) x1) (scC (-1) x2))),
    addC eta (addC (scC (-1) x1) (scC (-1) x2)),
    addC (scC 2 x1) (scC (-1) eta) ]

def effective (x : Cls) : Bool := decide (0 ≤ x.1) && decide (0 ≤ x.2)

theorem target_row_effective : (bundles (8, 7) (4, 4)).all effective = true := by decide

/-- Curve classes in the order 10_1, 10_3, 10_5, 5_1, 5_13, 5_15, 5_35, 5_3. -/
def curves (x1 x2 : Cls) : List Cls :=
  match bundles x1 x2 with
  | [a1, _, _, a4, a5, a6, a7, _, _] =>
      [a1, a4, a7, addC a6 a7, scC 2 a1, a1, addC a6 (scC 2 a7), a5]
  | _ => []

theorem FY_restrictions :
    (curves (8, 7) (4, 4)).map (dot FY) = [1, 0, -1, -1, 2, 1, -2, 0] := by decide

theorem FY_kernel_facts : dot FY FY = -2 ∧ dot FY c1 = 0 ∧ dot FY eta = 0 ∧ dot FY (1, 1) = 0 := by
  decide

/-! ## 4. Index table -/

def sumL (l : List Int) : Int := l.foldl (· + ·) 0

def Mten : List Int := [2, 0, 1]
def Nten : List Int := [1, 0, -1]
def Mfive : List Int := [0, 0, -2, 0, -1]
def Nfive : List Int := [-1, 2, 1, -2, 0]

theorem index_table :
    sumL Mten = 3 ∧
    sumL (List.zipWith (· - ·) Mten Nten) = 3 ∧
    sumL (List.zipWith (· + ·) Mten Nten) = 3 ∧
    -(sumL Mfive) = 3 ∧
    -((List.zipWith (· + ·) Mfive Nfive)[0]! + (List.zipWith (· + ·) Mfive Nfive)[2]!
      + (List.zipWith (· + ·) Mfive Nfive)[4]!) = 3 ∧
    (List.zipWith (· + ·) Mfive Nfive)[1]! = 2 ∧
    -((List.zipWith (· + ·) Mfive Nfive)[3]!) = 2 ∧
    Mfive[1]! = 0 ∧ Mfive[3]! = 0 ∧
    sumL Mten + sumL Mfive = 0 := by decide

theorem index_10_5_uc : Mten[2]! - Nten[2]! = 2 := by decide

/-! ## 5. Lefschetz sign sums -/

def trH0 (d : Nat) : Int := sumL ((List.range (d + 1)).map (fun j => (pow neg j).toInt))

/-- H^1(O(-m)), m >= 2: Cech classes x0^-a x1^-b with b = 1, ..., m - 1. -/
def trH1neg (m : Nat) : Int := sumL (((List.range m).filter (fun b => decide (1 ≤ b))).map
  (fun b => (pow neg b).toInt))

theorem p1_trace_nonneg : ∀ d, d < 40 → 2 * trH0 d = 1 + (pow neg d).toInt := by decide

theorem p1_trace_neg : ∀ m, m < 40 → 2 ≤ m → 2 * (0 - trH1neg m) = 1 + (pow neg m).toInt := by
  decide

theorem p1_trace_bounded : ∀ d, d < 40 → trH0 d ≠ 2 ∧ trH0 d ≠ -2 := by decide

theorem uc_split (ε : Sgn) :
    ([ε * pos, ε * neg].filter (· == pos)).length = 1 ∧
    ([ε * pos, ε * neg].filter (· == neg)).length = 1 := by
  cases ε <;> decide

def signVecs : Nat → List (List Int)
  | 0 => [[]]
  | n + 1 => (signVecs n).map (fun v => 1 :: v) ++ (signVecs n).map (fun v => -1 :: v)

def absI (x : Int) : Int := if x < 0 then -x else x

def tr2Q (e : List Int) : Int := sumL e
def tr2U (e chi : List Int) : Int := sumL (List.zipWith (· * ·) e chi)

/-- chi_Y at the eight type-A fixed points: three on L0 and three on L1 (10_1), one each (10_5). -/
def chiA : List Int := [1, 1, 1, -1, -1, -1, 1, -1]
/-- chi_Y at the four flip-both fixed points on 10_1 and 10_5 (one of each sign per curve). -/
def chiCD : List Int := [1, -1, 1, -1]

theorem typeA_bound :
    (signVecs 8).all (fun e => decide (absI (tr2Q e) + absI (tr2U e chiA) ≤ 8)) = true := by decide +kernel

theorem typeA_bound_sharp :
    (signVecs 8).any (fun e => decide (absI (tr2Q e) + absI (tr2U e chiA) = 8)) = true := by decide +kernel

theorem typeA_no_three_families :
    (signVecs 8).all (fun e => !(decide (absI (tr2Q e) = 6) && decide (absI (tr2U e chiA) = 6)))
      = true := by decide +kernel

theorem typeCD_bound :
    (signVecs 4).all (fun e => decide (absI (tr2Q e) + absI (tr2U e chiCD) ≤ 4)) = true := by decide +kernel

/-- General form: S+ and S- are the fibre-sign sums over the fixed points with chi_Y = +1, -1.
2 Tr_Q = S+ + S-, 2 Tr_u = S+ - S-.  Three uniform-parity families need max(F+, F-) >= 6. -/
theorem sign_sum_needs_six (a b Fp Fm : Int)
    (ha : -Fp ≤ a ∧ a ≤ Fp) (hb : -Fm ≤ b ∧ b ≤ Fm)
    (hQ : a + b = 6 ∨ a + b = -6) (hu : a - b = 6 ∨ a - b = -6) :
    6 ≤ Fp ∨ 6 ≤ Fm := by
  omega

/-! ## 6. Anomaly and charges -/

def q10 : List Cls := [(1, 0), (0, 1), (-2, -2)]
def q5 : List Cls := [(-2, 0), (-1, -1), (1, 2), (2, 1), (0, -2)]

def entry (f : Cls → Int) : Int :=
  3 * sumL (List.zipWith (fun n q => n * f q) Nten q10) +
    sumL (List.zipWith (fun n q => n * f q) Nfive q5)

def A11 : Int := entry (fun q => q.1 * q.1)
def A12 : Int := entry (fun q => q.1 * q.2)
def A22 : Int := entry (fun q => q.2 * q.2)

theorem anomaly_matrix : A11 = -18 ∧ A12 = -12 ∧ A22 = -8 := by decide

theorem anomaly_null : 2 * A11 - 3 * A12 = 0 ∧ 2 * A12 - 3 * A22 = 0 ∧ A11 * A22 - A12 * A12 = 0 := by
  decide

def t1 : Cls := (1, 0)
def t3 : Cls := (0, 1)
def t5 : Cls := (-2, -2)

theorem traceless_charges : addC (scC 2 t1) (addC (scC 2 t3) t5) = (0, 0) := by decide

theorem udd_theta2_neutral :
    addC t5 (addC (addC t1 t5) (addC (scC 2 t3) (addC t1 (scC (-1) t5)))) = (0, 0) := by decide

theorem higgs_mass_neutral :
    addC (scC (-1) (addC t1 t3)) (addC (addC t3 t5) (addC t1 (scC (-1) t5))) = (0, 0) := by decide

theorem udd_theta2_parities : pos * neg * neg * pos = pos ∧ neg * neg * neg * pos = neg := by decide

#print axioms cr1_forced
#print axioms cr1_printed_fails
#print axioms c_is_pw
#print axioms effectivity_unique
#print axioms FY_restrictions
#print axioms index_table
#print axioms p1_trace_nonneg
#print axioms typeA_no_three_families
#print axioms sign_sum_needs_six
#print axioms anomaly_matrix
#print axioms udd_theta2_neutral
