/-
SourceAudit.lean: pure-Init Lean 4.36.0 transcription check of HMRV arXiv:2203.08164v2,
Section 3.2.1 Example 1, with M = 1.

The polynomial is built from the closed form (3.43) of the paper, not from the builder's
coefficient table:
  phi(p) = (1 - p)^3 * p * (c1 + p * (2100 - 51 c1)/8 + p^2 * 63 (c1 - 60)/8).

Numbers are affine in c1. An Aff (a, b) means a + b * c1, and a, b are rationals stored
as Q (num, den), with equality decided by cross-multiplication. Only Init is used:
no Mathlib, no native_decide, no sorry, no declared axioms.

Certified here:
  S1  the expansion of (3.43) has the coefficient list of (3.48) for n = 0..7;
  S2  normalization (3.42): int_0^1 phi = 1 and int_0^1 phi p^2 = 0;
  S3  residue (3.44): no p^-2 term, log coefficient c1, m^0 part 42 - 91 c1/30;
  S4  tail (3.49): -phi_2 = 75 (c1 - 28)/8.
Not covered: the Bessel limits (3.18)-(3.20), asymptotic validity, positivity.
-/

structure Q where
  num : Int
  den : Nat

namespace Q

def zero : Q := ⟨0, 1⟩

def add (x y : Q) : Q :=
  ⟨x.num * (y.den : Int) + y.num * (x.den : Int), x.den * y.den⟩

def mul (x y : Q) : Q :=
  ⟨x.num * y.num, x.den * y.den⟩

def eq (x y : Q) : Bool :=
  x.num * (y.den : Int) == y.num * (x.den : Int)

def toStr (x : Q) : String :=
  s!"{x.num}/{x.den}"

end Q

structure Aff where
  a : Q
  b : Q

namespace Aff

def zero : Aff := ⟨Q.zero, Q.zero⟩

def add (x y : Aff) : Aff := ⟨Q.add x.a y.a, Q.add x.b y.b⟩

def smul (q : Q) (x : Aff) : Aff := ⟨Q.mul q x.a, Q.mul q x.b⟩

def eq (x y : Aff) : Bool := Q.eq x.a y.a && Q.eq x.b y.b

def toStr (x : Aff) : String := s!"({x.a.toStr}, {x.b.toStr})"

end Aff

-- Convolution of a rational polynomial with an affine polynomial (index = degree)
def polyMul (r : List Q) (p : List Aff) : List Aff :=
  (List.range (r.length + p.length)).map (fun n =>
    (List.range (n + 1)).foldl
      (fun acc j => Aff.add acc (Aff.smul (r.getD j Q.zero) (p.getD (n - j) Aff.zero)))
      Aff.zero)

-- (1 - p)^3 from (3.43)
def cube : List Q := [⟨1, 1⟩, ⟨-3, 1⟩, ⟨3, 1⟩, ⟨-1, 1⟩]

-- A = (2100 - 51 c1)/8 and B = 63 (c1 - 60)/8 from (3.43)
def A43 : Aff := ⟨⟨2100, 8⟩, ⟨-51, 8⟩⟩

def B43 : Aff := ⟨⟨-3780, 8⟩, ⟨63, 8⟩⟩

-- p * (c1 + p A + p^2 B) = c1 p + A p^2 + B p^3, index = degree
def inner43 : List Aff := [Aff.zero, ⟨Q.zero, ⟨1, 1⟩⟩, A43, B43]

-- phi(p) of (3.43), index = degree
def phi43 : List Aff := polyMul cube inner43

-- int_0^1 phi(p) p^shift dp = sum_n phi_n / (n + shift + 1)
def int01 (f : List Aff) (shift : Nat) : Aff :=
  (List.range f.length).foldl
    (fun acc n => Aff.add acc (Aff.smul ⟨1, n + shift + 1⟩ (f.getD n Aff.zero)))
    Aff.zero

-- coefficient of log(1/m) in int_m^1 phi/p^2: the p^-1 term, i.e. phi_1
def logCoeff43 : Aff := phi43.getD 1 Aff.zero

-- m^0 part of int_m^1 phi/p^2: sum over n >= 2 of phi_n/(n - 1)
def constPart43 : Aff :=
  (List.range phi43.length).foldl
    (fun acc n =>
      if 2 ≤ n then Aff.add acc (Aff.smul ⟨1, n - 1⟩ (phi43.getD n Aff.zero)) else acc)
    Aff.zero

/-! ## S1: transcription of (3.43) against the coefficient list of (3.48) -/

theorem S1_n0 : Aff.eq (phi43.getD 0 Aff.zero) Aff.zero = true := by decide

theorem S1_n1 : Aff.eq (phi43.getD 1 Aff.zero) ⟨Q.zero, ⟨1, 1⟩⟩ = true := by decide

theorem S1_n2 : Aff.eq (phi43.getD 2 Aff.zero) ⟨⟨2100, 8⟩, ⟨-75, 8⟩⟩ = true := by decide

theorem S1_n3 : Aff.eq (phi43.getD 3 Aff.zero) ⟨⟨-1260, 1⟩, ⟨30, 1⟩⟩ = true := by decide

theorem S1_n4 : Aff.eq (phi43.getD 4 Aff.zero) ⟨⟨2205, 1⟩, ⟨-175, 4⟩⟩ = true := by decide

theorem S1_n5 : Aff.eq (phi43.getD 5 Aff.zero) ⟨⟨-1680, 1⟩, ⟨30, 1⟩⟩ = true := by decide

theorem S1_n6 : Aff.eq (phi43.getD 6 Aff.zero) ⟨⟨3780, 8⟩, ⟨-63, 8⟩⟩ = true := by decide

theorem S1_n7 : Aff.eq (phi43.getD 7 Aff.zero) Aff.zero = true := by decide

/-! ## S2: normalization (3.42), M = 1 -/

theorem S2_norm_int : Aff.eq (int01 phi43 0) ⟨⟨1, 1⟩, ⟨0, 1⟩⟩ = true := by decide

theorem S2_beta_int_p2 : Aff.eq (int01 phi43 2) ⟨⟨0, 1⟩, ⟨0, 1⟩⟩ = true := by decide

/-! ## S3: residue (3.44) -/

theorem S3_no_inverse_square : Aff.eq (phi43.getD 0 Aff.zero) Aff.zero = true := by decide

theorem S3_log : Aff.eq logCoeff43 ⟨⟨0, 1⟩, ⟨1, 1⟩⟩ = true := by decide

theorem S3_const : Aff.eq constPart43 ⟨⟨42, 1⟩, ⟨-91, 30⟩⟩ = true := by decide

/-! ## S4: tail (3.49), b^-3 coefficient = -phi_2 = 75 (c1 - 28)/8 -/

theorem S4_tail_b3 :
    Aff.eq (Aff.smul ⟨-1, 1⟩ (phi43.getD 2 Aff.zero)) ⟨⟨-525, 2⟩, ⟨75, 8⟩⟩ = true := by
  decide

/-! ## Machine-readable values for the Python cross-check -/

#eval do
  for n in List.range 8 do
    IO.println s!"PHI43 {n} {(phi43.getD n Aff.zero).toStr}"

#eval IO.println s!"INT43_0 {(int01 phi43 0).toStr}"

#eval IO.println s!"INT43_2 {(int01 phi43 2).toStr}"

#eval IO.println s!"LOG43 {logCoeff43.toStr}"

#eval IO.println s!"CONST43 {constPart43.toStr}"

#print axioms S1_n0
#print axioms S1_n1
#print axioms S1_n2
#print axioms S1_n3
#print axioms S1_n4
#print axioms S1_n5
#print axioms S1_n6
#print axioms S1_n7
#print axioms S2_norm_int
#print axioms S2_beta_int_p2
#print axioms S3_no_inverse_square
#print axioms S3_log
#print axioms S3_const
#print axioms S4_tail_b3
