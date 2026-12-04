/-!
# Wave 21 audit X21B: finite arithmetic (pure `Init`, Lean 4.36.0)

What this file covers (and nothing more):

1. `Survivors`: the four charge survivors of the exact operator screen, with U(1)' charges in
   sixths of the operator unit (all field charges become integers).  For every survivor the
   up, down and lepton Yukawas and mu are neutral; LQD, LLE, UDD and LHu are charged; the passing
   remnant orders among `0..25` (0 = unbroken U(1)') are 0 and every N >= 2 (I x A, III x A) or
   every N >= 3 (III x B); QQQL and uude
   are neutral for the two I x A / III x A survivors and charged for the two III x B ones.
2. `C04`: the canonical I x A point with Y = omega_1 (charges in the raw sixths lattice).  For
   every remnant order N in 0..30 and every choice of H_u, H_d and three d^c from the C04 pools,
   if the up Yukawa, mu and all three down Yukawas are allowed then some UDD is allowed.  All
   charges have absolute value at most 18, so every N > 30 behaves like N = 0
   (`ok_large` reduces it).
3. `P3row`: the pairings of the bifundamental matter surface S_Q with the 28 divisor products
   on the P^3 row (W = 3H, alpha = 2H, beta = 0) have gcd 9, while S_Q . S_Q = -18 is not
   divisible by 81, so S_Q / 9 is not an integral class: chi(Q) in 9Z holds on the product
   lattice M only, not on H^4(Y, Z).
The geometric inputs (charges, pools, pairings) are computed in Python and compared with this
file by the test suite; Lean certifies only the arithmetic on those inputs.
-/

namespace X21B

/-- `ok c N`: an operator of charge `c` is allowed by the rule of order `N`
(`N = 0`: unbroken U(1)', charge must vanish). -/
def ok (c : Int) (N : Nat) : Bool :=
  if N = 0 then c == 0 else c % (N : Int) == 0

theorem ok_large (c : Int) (N : Nat) (hN : c.natAbs < N) : ok c N = ok c 0 := by
  have hN0 : N ≠ 0 := by omega
  by_cases hc : c = 0
  · subst hc
    simp [ok]
  · have h1 : ¬ c % (N : Int) = 0 := by
      intro h
      exact hc (Int.eq_zero_of_dvd_of_natAbs_lt_natAbs (Int.dvd_of_emod_eq_zero h) (by simpa using hN))
    have e1 : (c % (N : Int) == 0) = false := beq_false_of_ne h1
    have e2 : (c == 0) = false := beq_false_of_ne hc
    simp only [ok, hN0, e1, e2, ↓reduceIte]

namespace Survivors

structure Ch where
  Q : Int
  u : Int
  d : Int
  L : Int
  e : Int
  Hu : Int
  Hd : Int

def up (c : Ch) : Int := c.Q + c.u + c.Hu
def down (c : Ch) : Int := c.Q + c.d + c.Hd
def lep (c : Ch) : Int := c.L + c.e + c.Hd
def mu (c : Ch) : Int := c.Hu + c.Hd
def lqd (c : Ch) : Int := c.L + c.Q + c.d
def lle (c : Ch) : Int := 2 * c.L + c.e
def udd (c : Ch) : Int := c.u + 2 * c.d
def lhu (c : Ch) : Int := c.L + c.Hu
def qqql (c : Ch) : Int := 3 * c.Q + c.L
def uude (c : Ch) : Int := 2 * c.u + c.d + c.e

/-- I x A, Y = -omega_2/2. -/
def IA : Ch := ⟨-1, -2, 4, 3, 0, 3, -3⟩
/-- III x A, Y = -omega_2/2. -/
def IIIA : Ch := ⟨2, -2, -2, -6, 6, 0, 0⟩
/-- III x B, Y = -omega_1/2 + omega_2/2. -/
def IIIBa : Ch := ⟨-2, -4, 8, 0, 6, 6, -6⟩
/-- III x B, Y = -omega_2/2. -/
def IIIBb : Ch := ⟨4, -4, -4, -6, 6, 0, 0⟩

def all : List Ch := [IA, IIIA, IIIBa, IIIBb]

/-- Operator charges in operator units are the sixths divided by 6. -/
def opUnit (x : Int) : Int := x / 6

def passes (c : Ch) (N : Nat) : Bool :=
  ok (opUnit (up c)) N && ok (opUnit (down c)) N && ok (opUnit (lep c)) N && ok (opUnit (mu c)) N &&
  !ok (opUnit (lqd c)) N && !ok (opUnit (lle c)) N && !ok (opUnit (udd c)) N && !ok (opUnit (lhu c)) N

def passing (c : Ch) : List Nat := (List.range 26).filter (passes c)

theorem invariants_neutral :
    all.all (fun c => up c == 0 && down c == 0 && lep c == 0 && mu c == 0) = true := by decide

theorem forbidden_multiples_of_six :
    all.all (fun c => lqd c % 6 == 0 && lle c % 6 == 0 && udd c % 6 == 0 && lhu c % 6 == 0
      && qqql c % 6 == 0 && uude c % 6 == 0) = true := by decide

theorem dim4_charged :
    all.all (fun c => lqd c != 0 && lle c != 0 && udd c != 0 && lhu c != 0) = true := by decide

/-- I x A and III x A pass for the unbroken U(1)' and for every Z_N with 2 <= N <= 25 (and, by
`ok_large`, every larger N); III x B passes for N = 0 and every N >= 3 but not for Z_2. -/
theorem passing_IA : passing IA = 0 :: List.range' 2 24 := by decide
theorem passing_IIIA : passing IIIA = 0 :: List.range' 2 24 := by decide
theorem passing_IIIBa : passing IIIBa = 0 :: List.range' 3 23 := by decide
theorem passing_IIIBb : passing IIIBb = 0 :: List.range' 3 23 := by decide

/-- Dimension five: B - L-type survivors leave QQQL and uude neutral; the III x B survivors
charge both (operator units +-1). -/
theorem dim5_A_neutral : qqql IA = 0 ∧ uude IA = 0 ∧ qqql IIIA = 0 ∧ uude IIIA = 0 := by decide
theorem dim5_B_charged :
    opUnit (qqql IIIBa) = -1 ∧ opUnit (uude IIIBa) = 1 ∧
    opUnit (qqql IIIBb) = 1 ∧ opUnit (uude IIIBb) = -1 := by decide

/-- Under the Z_3 remnant of the III x B survivors, QQQL and uude are forbidden as well. -/
theorem dim5_B_forbidden_Z3 :
    [IIIBa, IIIBb].all (fun c => !ok (opUnit (qqql c)) 3 && !ok (opUnit (uude c)) 3) = true := by
  decide

end Survivors

namespace C04

/-- Raw sixths-lattice charges at canonical C04 (I x A, Y = omega_1). -/
def qQ : Int := 2
def qu : Int := 4
def dPool : List Int := [4, -2, -2]      -- T3*, T5r1*, T5r2*
def huPool : List Int := [-6, 0, 0]      -- D2, D3r1, D3r2
def hdPool : List Int := [6, 0, 0]       -- D2*, D3r1*, D3r2*

def implication (N : Nat) (hu hd d1 d2 d3 : Int) : Bool :=
  let pre := ok (qQ + qu + hu) N && ok (hu + hd) N && ok (qQ + d1 + hd) N &&
    ok (qQ + d2 + hd) N && ok (qQ + d3 + hd) N
  !pre || ok (qu + d1 + d2) N || ok (qu + d1 + d3) N || ok (qu + d2 + d3) N

theorem c04_no_escape :
    (List.range 31).all (fun N => huPool.all (fun hu => hdPool.all (fun hd =>
      dPool.all (fun d1 => dPool.all (fun d2 => dPool.all (fun d3 =>
        implication N hu hd d1 d2 d3)))))) = true := by decide

/-- Every charge entering `implication` has absolute value at most 18. -/
theorem c04_charges_bounded :
    huPool.all (fun hu => hdPool.all (fun hd => dPool.all (fun d1 => dPool.all (fun d2 =>
      (qQ + qu + hu).natAbs ≤ 18 && (hu + hd).natAbs ≤ 18 && (qQ + d1 + hd).natAbs ≤ 18 &&
      (qu + d1 + d2).natAbs ≤ 18)))) = true := by decide

end C04

namespace P3row

/-- S_Q . (D_i D_j) for the 28 products of (H, U, S0, S1, F1, F2, E1), in that order. -/
def pairings : List Int :=
  [0, 0, 9, 9, 9, 0, 9, -18, 18, 18, 18, 0, 0, -36, 0, 0, 0, 0, -18, -18, 0, 36, -18, 0, 36, 9, -9, 27]

def selfInt : Int := -18
def c2SQ : Int := 144

theorem gcd_is_nine : pairings.foldl (fun g x => Int.gcd g x) 0 = 9 := by decide
theorem length_28 : pairings.length = 28 := by decide
/-- (S_Q / 9)^2 = -18/81 is not an integer, so S_Q / 9 is not an integral class. -/
theorem quotient_not_integral : selfInt % 81 ≠ 0 := by decide
/-- Wu parity holds for S_Q itself: S_Q . S_Q = c2 . S_Q mod 2. -/
theorem wu_parity : (selfInt - c2SQ) % 2 = 0 := by decide

end P3row

end X21B
