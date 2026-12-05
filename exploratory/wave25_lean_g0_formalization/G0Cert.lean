/-
G0Cert.lean: pure-Init Lean 4.36.0 certificates for the G0 exact identities of the
HMRV (arXiv:2203.08164v2) Example 1 functional, phi(p) = (1-p)^3 (c1 p + (2100-51 c1)/8 p^2
+ 63 (c1-60)/8 p^3), with M = 1. Builder: branch wave25/A-hgamma-cipher, commit 0cc000f.

Scope. Only Init (Int, Nat, List). No Mathlib, no compiled-code decision procedure, no placeholder proofs.
Numbers are affine in c1: an Aff is a pair (a, b) meaning a + b * c1, and a, b are
exact rationals Q. A Q is (num, den) with den >= 1 and no normalisation; equality is
decided by cross-multiplication.

Certified here: the polynomial coefficient identities G0a, G0b, G0c (log coefficient,
absence of p^-2, m^0 constant) and the algebraic reduction of the p=0 Mellin coefficients
of G0d, with M_n the closed Gamma-ratio constants as inputs.
Not certified here: the analytic validity of the Mellin expansion, the O(m^k) remainders,
and everything in the builder's G1 or G2 lanes.
-/

structure Q where
  num : Int
  den : Nat

namespace Q

def zero : Q := ⟨0, 1⟩

def one : Q := ⟨1, 1⟩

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

-- (1 - p)^3 as coefficients in p, index = degree
def R3 : List Q := [⟨1, 1⟩, ⟨-3, 1⟩, ⟨3, 1⟩, ⟨-1, 1⟩]

-- B(p) = c1 p + (2100 - 51 c1)/8 p^2 + 63 (c1 - 60)/8 p^3, coefficients affine in c1
def Bp : List Aff :=
  [ Aff.zero,
    ⟨Q.zero, ⟨1, 1⟩⟩,
    ⟨⟨2100, 8⟩, ⟨-51, 8⟩⟩,
    ⟨⟨-3780, 8⟩, ⟨63, 8⟩⟩ ]

-- Cauchy product of a rational polynomial with an affine polynomial
def polyMul (r : List Q) (p : List Aff) : List Aff :=
  (List.range (r.length + p.length)).map (fun n =>
    (List.range (n + 1)).foldl
      (fun acc j => Aff.add acc (Aff.smul (r.getD j Q.zero) (p.getD (n - j) Aff.zero)))
      Aff.zero)

-- phi(p) = (1-p)^3 B(p), index = degree
def phi : List Aff := polyMul R3 Bp

-- int_0^1 phi(p) p^shift dp = sum_n phi_n / (n + shift + 1)
def int01 (f : List Aff) (shift : Nat) : Aff :=
  (List.range f.length).foldl
    (fun acc n => Aff.add acc (Aff.smul ⟨1, n + shift + 1⟩ (f.getD n Aff.zero)))
    Aff.zero

-- coefficient of log(1/m) in int_m^1 phi(p)/p^2 dp: the p^-1 term, i.e. phi_1
def logCoeff : Aff := phi.getD 1 Aff.zero

-- m^0 part of int_m^1 phi(p)/p^2 dp: sum_{n >= 2} phi_n / (n - 1)
def constPart : Aff :=
  (List.range phi.length).foldl
    (fun acc n =>
      if 2 ≤ n then Aff.add acc (Aff.smul ⟨1, n - 1⟩ (phi.getD n Aff.zero)) else acc)
    Aff.zero

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

-- Mellin constants M_n: (-1)^(n/2) 2^n (n!)^2 / (16^(n/2) ((n/2)!)^2) for even n,
-- zero for odd n >= 1. The Gamma identities behind this formula are not formalised here.
def mellin (n : Nat) : Q :=
  if n % 2 = 1 then Q.zero
  else
    let k := n / 2
    let sgn : Int := if k % 2 = 0 then 1 else -1
    ⟨sgn * ((2 ^ n * fact n * fact n : Nat) : Int), 16 ^ k * (fact k * fact k)⟩

-- coefficient of b^-(n+1) in the p=0 Mellin expansion of int_0^1 phi(p) J0(b p) dp
def mellinCoeff (n : Nat) : Aff := Aff.smul (mellin n) (phi.getD n Aff.zero)

/-! ## Certificates -/

-- G0a: int_0^1 phi dp = 1 identically in c1
theorem G0a_int_phi : Aff.eq (int01 phi 0) ⟨⟨1, 1⟩, ⟨0, 1⟩⟩ = true := by decide

-- G0b: int_0^1 phi p^2 dp = 0 identically in c1
theorem G0b_int_phi_p2 : Aff.eq (int01 phi 2) ⟨⟨0, 1⟩, ⟨0, 1⟩⟩ = true := by decide

-- G0c: no p^-2 term, log coefficient c1, m^0 constant 42 - 91 c1/30
theorem G0c_no_inverse_square : Aff.eq (phi.getD 0 Aff.zero) Aff.zero = true := by decide

theorem G0c_log : Aff.eq logCoeff ⟨⟨0, 1⟩, ⟨1, 1⟩⟩ = true := by decide

theorem G0c_const : Aff.eq constPart ⟨⟨42, 1⟩, ⟨-91, 30⟩⟩ = true := by decide

-- G0d (algebraic reduction): Mellin constants and b^-n coefficients
theorem mellin_M0 : Q.eq (mellin 0) ⟨1, 1⟩ = true := by decide

theorem mellin_M2 : Q.eq (mellin 2) ⟨-1, 1⟩ = true := by decide

theorem mellin_M4 : Q.eq (mellin 4) ⟨9, 1⟩ = true := by decide

theorem mellin_M6 : Q.eq (mellin 6) ⟨-225, 1⟩ = true := by decide

theorem mellin_odd_vanish :
    Q.eq (mellin 1) Q.zero && Q.eq (mellin 3) Q.zero && Q.eq (mellin 5) Q.zero = true := by
  decide

theorem G0d_b1 : Aff.eq (mellinCoeff 0) Aff.zero = true := by decide

theorem G0d_b3 : Aff.eq (mellinCoeff 2) ⟨⟨-525, 2⟩, ⟨75, 8⟩⟩ = true := by decide

theorem G0d_b5 : Aff.eq (mellinCoeff 4) ⟨⟨19845, 1⟩, ⟨-1575, 4⟩⟩ = true := by decide

theorem G0d_b7 : Aff.eq (mellinCoeff 6) ⟨⟨-850500, 8⟩, ⟨14175, 8⟩⟩ = true := by decide

/-! ## Machine-readable values for the cross-check against the Python derivation -/

#eval do
  for n in List.range 8 do
    IO.println s!"PHI {n} {(phi.getD n Aff.zero).toStr}"

#eval do
  for n in List.range 7 do
    IO.println s!"MELLIN {n} {(mellin n).toStr}"

#eval do
  for n in List.range 7 do
    IO.println s!"MELLINCOEFF {n} {(mellinCoeff n).toStr}"

#eval IO.println s!"INT01_0 {(int01 phi 0).toStr}"

#eval IO.println s!"INT01_2 {(int01 phi 2).toStr}"

#eval IO.println s!"LOGCOEFF {logCoeff.toStr}"

#eval IO.println s!"CONSTPART {constPart.toStr}"

#print axioms G0a_int_phi
#print axioms G0b_int_phi_p2
#print axioms G0c_no_inverse_square
#print axioms G0c_log
#print axioms G0c_const
#print axioms mellin_M0
#print axioms mellin_M2
#print axioms mellin_M4
#print axioms mellin_M6
#print axioms mellin_odd_vanish
#print axioms G0d_b1
#print axioms G0d_b3
#print axioms G0d_b5
#print axioms G0d_b7
