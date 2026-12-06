/-
Wave 24 Track 24A: the exact arithmetic the report relies on (pure Init, Lean 4.36.0).

Covered, exactly:
  1. Flux tadpoles.  K1 = DKMMR (7,51): -M.K = 50, N_flux = 25, Q_D3 = (51+7)/2 + 1 = 30, N_D3 = 5.
     K1x = DKMMR (5,113): -M.K = 112, N_flux = 56, Q_D3 = 60, N_D3 = 4.
     K2 = MMNS aule (h11 = 93, h21 = 5): Q_flux = -M.K = 102, Q_O = 2 + 93 + 5 = 100, N_D3 = -1.
  2. 22B on the tetraquadric quotient: chi = -128/4 = -32 = 2 (4 - 20); five-brane cover pairings
     24 - c2(V).J_i for the seven C2-PASS models, all >= 0; tree-level slopes on the symmetric ray
     (mu = 12 sum k_i t^2, proved for all integer charges), zero for 5 models and +-24 for m4, m5.
  3. BHOP: cover pairings from the triple intersections (3, 3, 9) of c2(TX), c2(V) and the hidden
     L + L^-1 with c1(L) = (1, 2, 3); five-brane class (144, 90, 0) on the cover, (16, 10, 0) on the quotient.
  4. DGKT: m^2 L^2 = Delta (Delta - 3) for Delta in {11, 10, 5, 6, 3, 2}; all >= -9/4 (BF); the h21 rows
     give 0 and -2.  Rigid b3 = 2: the antisymmetric pairing of two parallel classes vanishes (all Int).
  5. Landau-Ginzburg: c^2 + d^2 >= 1 and c^2 - c d + d^2 >= 1 for every integer (c, d) != (0, 0).
  6. The M02 window over M_P (1e10 and 1e12 GeV over 2.435e18 GeV) as exact rationals, and K2's
     m_3/2 / M_P = 3.239e-8 inside it.
  7. The frozen verdict rule (D05) on the scored grade vectors, and the erratum-51 grade flip:
     K2 with G3 = FAIL is NO-GO; the same vector with G3 = CONDITIONAL is HOLD.

Not covered: anything with pi, logarithms or exponentials (g_s, volumes, Hessians, m_3/2 in the
heterotic grid), Hodge numbers (computed in Python), and the physical inputs themselves (which
divisors carry instantons, Mori cone generators, the literature spectra).
-/

namespace W24A

def dot : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

/-- mobile D3 count with Q_D3 = (h11 + h21)/2 + 1 and N_flux = -M.K/2 (DKMMR conventions) -/
def nD3 (h11 h21 : Int) (M K : List Int) : Int := (h11 + h21) / 2 + 1 - (-(dot M K)) / 2

def M751 : List Int := [4, 4, 0, -3, 2, 0, -2]
def K751 : List Int := [-4, -4, -3, 2, -3, 3, 3]
def M5113 : List Int := [0, 2, 4, 11, -8]
def K5113 : List Int := [8, -15, 11, -2, 13]

theorem k1_flux : -(dot M751 K751) = 50 ∧ (51 + 7 : Int) % 2 = 0 := by decide
theorem k1_nD3 : nD3 51 7 M751 K751 = 5 := by decide
theorem k1x_flux : -(dot M5113 K5113) = 112 ∧ (113 + 5 : Int) % 2 = 0 := by decide
theorem k1x_nD3 : nD3 113 5 M5113 K5113 = 4 := by decide

def Maule : List Int := [20, 4, 8, -18, -20]
def Kaule : List Int := [-5, -1, 0, 1, -1]

/-- MMNS conventions: Q_flux = -M.K, Q_O = 2 + h11 + h21, N_D3 = (Q_O - Q_flux)/2 -/
theorem k2_nD3 : -(dot Maule Kaule) = 102 ∧ (2 + 93 + 5 : Int) = 100 ∧
    ((2 + 93 + 5) - (-(dot Maule Kaule))) % 2 = 0 ∧
    ((2 + 93 + 5) - (-(dot Maule Kaule))) / 2 = -1 := by decide

/-! 22B -/

theorem tetraquadric_chi : (-128 : Int) / 4 = -32 ∧ (-128 : Int) % 4 = 0 ∧ 2 * (4 - 20) = (-32 : Int) := by decide

def c2T22 : List Int := [24, 24, 24, 24]
def fivebrane (c2V : List Int) : List Int := List.zipWith (· - ·) c2T22 c2V

def c2V22 : List (String × List Int) :=
  [("bcl_v0", [24, 8, 20, 12]), ("m1", [20, 0, 20, 8]), ("m2", [24, 12, 20, 8]), ("m4", [6, -6, 14, 14]),
   ("m5", [8, -4, 12, 16]), ("m7", [14, 10, 10, 10]), ("m8", [18, 6, 18, 18])]

theorem b22_margins :
    c2V22.map (fun p => (fivebrane p.2).foldl min 1000) = [0, 4, 0, 10, 8, 10, 6] := by decide

theorem b22_effective : c2V22.all (fun p => (fivebrane p.2).all (fun x => decide (0 ≤ x))) = true := by decide

/-- slope on the symmetric ray in units of t^2: the four distinct-index triples with kappa = 2,
each summed over its 6 orderings -/
def slopeSym (a b c d : Int) : Int := 4 * (a + b + c) + 4 * (a + b + d) + 4 * (a + c + d) + 4 * (b + c + d)

theorem slopeSym_eq (a b c d : Int) : slopeSym a b c d = 12 * (a + b + c + d) := by
  unfold slopeSym; omega

def slopeL : List Int → Int
  | [a, b, c, d] => slopeSym a b c d
  | _ => 0

def lb22 : List (String × List (List Int)) :=
  [("bcl_v0", [[-1, 0, 0, 1], [-1, -3, 2, 2], [0, 1, -1, 0], [1, 1, 0, -2], [1, 1, -1, -1]]),
   ("m1", [[1, -3, 0, 2], [0, 1, 0, -1], [0, 1, 0, -1], [0, 0, -1, 1], [-1, 1, 1, -1]]),
   ("m2", [[1, -1, -1, 1], [1, -2, 0, 1], [0, 0, -1, 1], [-1, 2, 2, -3], [-1, 1, 0, 0]]),
   ("m4", [[1, 0, -2, -1], [1, -2, 1, 2], [0, 0, 1, -1], [-1, 1, 0, 0], [-1, 1, 0, 0]]),
   ("m5", [[1, 0, -2, -1], [1, -2, 2, 1], [0, 0, 1, -1], [-1, 1, 0, 0], [-1, 1, -1, 1]]),
   ("m7", [[1, 0, -2, 1], [1, -2, 1, 0], [0, 1, 1, -2], [-1, 1, 0, 0], [-1, 0, 0, 1]]),
   ("m8", [[1, 0, -1, 0], [1, -3, 2, 0], [0, 1, 0, -1], [0, 1, 0, -1], [-2, 1, -1, 2]])]

theorem b22_slopes :
    lb22.map (fun p => p.2.map slopeL) =
      [[0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [-24, 24, 0, 0, 0], [-24, 24, 0, 0, 0],
       [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]] := by decide

/-! BHOP on the Schoen cover: basis (tau1, tau2, phi), kappa(0,0,1) = 3, kappa(0,1,1) = 3, kappa(0,1,2) = 9 -/

def cnt (x i j k : Nat) : Nat := (if i = x then 1 else 0) + (if j = x then 1 else 0) + (if k = x then 1 else 0)

def kap (i j k : Nat) : Int :=
  if cnt 0 i j k = 2 ∧ cnt 1 i j k = 1 then 3
  else if cnt 0 i j k = 1 ∧ cnt 1 i j k = 2 then 3
  else if cnt 0 i j k = 1 ∧ cnt 1 i j k = 1 ∧ cnt 2 i j k = 1 then 9
  else 0

def tri (x y z : List Int) : Int :=
  ((List.range 3).map fun i => ((List.range 3).map fun j => ((List.range 3).map fun k =>
    x.getD i 0 * y.getD j 0 * z.getD k 0 * kap i j k).sum).sum).sum

def e1 : List Int := [1, 0, 0]
def e2 : List Int := [0, 1, 0]
def ph : List Int := [0, 0, 1]
def Lh : List Int := [1, 2, 3]

def c2TB (d : List Int) : Int := 12 * tri e1 e1 d + 12 * tri e2 e2 d
def c2VB (d : List Int) : Int := tri e1 e1 d + 4 * tri e2 e2 d + 4 * tri e1 e2 d
def c2HB (d : List Int) : Int := -(tri Lh Lh d)

theorem bhop_pairings :
    [e1, e2, ph].map c2TB = [36, 36, 0] ∧ [e1, e2, ph].map c2VB = [24, 15, 36] ∧
    [e1, e2, ph].map c2HB = [-132, -69, -36] := by decide

theorem bhop_fivebrane :
    [e1, e2, ph].map (fun d => c2TB d - c2VB d - c2HB d) = [144, 90, 0] ∧
    [144, 90, 0].map (fun x : Int => x % 9) = [0, 0, 0] ∧
    [144, 90, 0].map (fun x : Int => x / 9) = [16, 10, 0] := by decide

/-! DGKT spectrum and the rigid chiral index -/

def m2L2 (d : Int) : Int := d * (d - 3)

theorem dgkt_spectrum : [11, 10, 5, 6, 3, 2].map m2L2 = [88, 70, 10, 18, 0, -2] := by decide
theorem dgkt_bf : ([11, 10, 5, 6, 3, 2].map m2L2).all (fun x => decide (-9 ≤ 4 * x)) = true := by decide
theorem dgkt_rigid_positive : ([11, 10, 5, 6].map m2L2).all (fun x => decide (0 < x)) = true := by decide

theorem rigid_chiral_index (ka kb v1 v2 : Int) : (ka * v1) * (kb * v2) - (ka * v2) * (kb * v1) = 0 := by
  grind

/-! Landau-Ginzburg: |c omega + d|^2 >= 1 -/

theorem sq_ge_one (c : Int) (h : c ≠ 0) : 1 ≤ c * c := by
  rcases Int.lt_or_gt_of_ne h with hc | hc
  · have h1 : 1 ≤ -c := by omega
    have h2 : 1 * 1 ≤ (-c) * (-c) := Int.mul_le_mul h1 h1 (by decide) (by omega)
    have h3 : (-c) * (-c) = c * c := by grind
    omega
  · have h1 : 1 ≤ c := by omega
    have h2 : 1 * 1 ≤ c * c := Int.mul_le_mul h1 h1 (by decide) (by omega)
    omega

theorem sq_nonneg' (c : Int) : 0 ≤ c * c := by
  by_cases h : c = 0
  · subst h; decide
  · have := sq_ge_one c h; omega

theorem lg_gaussian (c d : Int) (h : c ≠ 0 ∨ d ≠ 0) : 1 ≤ c * c + d * d := by
  rcases h with h | h
  · have := sq_ge_one c h; have := sq_nonneg' d; omega
  · have := sq_ge_one d h; have := sq_nonneg' c; omega

theorem lg_eisenstein (c d : Int) (h : c ≠ 0 ∨ d ≠ 0) : 1 ≤ c * c - c * d + d * d := by
  have key : 4 * (c * c - c * d + d * d) = (2 * c - d) * (2 * c - d) + 3 * (d * d) := by grind
  have a := sq_nonneg' (2 * c - d)
  by_cases hd : d = 0
  · subst hd
    rcases h with h | h
    · have := sq_ge_one c h; grind
    · exact absurd rfl h
  · have b := sq_ge_one d hd
    omega

/-! M02 window and K2 -/

theorem window_lo : (10 ^ 10 : Rat) / (2435 * 10 ^ 15) = 1 / 243500000 := by decide +kernel
theorem window_hi : (10 ^ 12 : Rat) / (2435 * 10 ^ 15) = 1 / 2435000 := by decide +kernel
theorem k2_in_window : (1 : Rat) / 243500000 < 3239 / 100000000000 ∧ (3239 : Rat) / 100000000000 < 1 / 2435000 := by
  decide +kernel

/-! The frozen verdict rule (decision D05) and the erratum-51 grade flip -/

inductive Grade | P | C | F | O
  deriving DecidableEq, Repr

inductive Verdict | go | hold | nogo
  deriving DecidableEq, Repr

open Grade in
def verdict (g : List Grade) : Verdict :=
  let core := g.take 5
  let down := g.drop 5
  if core.any (· == F) then .nogo
  else if core.all (fun x => x == P || x == C) && !(down.any (· == F)) then .go
  else .hold

instance : BEq Grade := instBEqOfDecidableEq

open Grade in
def scored : List (String × List Grade × Verdict) :=
  [("K1", [P, C, C, F, O, O, F, O], .nogo), ("K1x", [P, C, C, C, O, O, F, O], .hold),
   ("K2", [P, C, F, C, O, O, C, O], .nogo), ("K3", [O, O, O, O, O, O, C, O], .hold),
   ("H1", [P, C, P, O, C, O, F, O], .hold), ("H2", [P, C, C, O, C, F, F, O], .hold),
   ("H3", [O, O, O, O, O, O, O, O], .hold), ("A1", [P, C, P, P, F, O, C, O], .nogo),
   ("A2", [P, C, C, F, C, O, O, O], .nogo), ("A3", [F, O, P, O, O, O, F, O], .nogo),
   ("A4", [O, O, P, O, O, O, O, O], .hold), ("L0", [P, F, O, O, O, O, O, O], .nogo)]

theorem verdicts_match : scored.all (fun r => verdict r.2.1 == r.2.2) = true := by decide

open Grade in
theorem k2_grade_flip :
    verdict [P, C, F, C, O, O, C, O] = .nogo ∧ verdict [P, C, C, C, O, O, C, O] = .hold := by decide

open Grade in
theorem go_reachable : verdict [P, C, C, C, C, O, O, O] = .go := by decide

end W24A

#print axioms W24A.k1_nD3
#print axioms W24A.k2_nD3
#print axioms W24A.b22_slopes
#print axioms W24A.slopeSym_eq
#print axioms W24A.bhop_fivebrane
#print axioms W24A.rigid_chiral_index
#print axioms W24A.lg_gaussian
#print axioms W24A.lg_eisenstein
#print axioms W24A.k2_in_window
#print axioms W24A.verdicts_match
#print axioms W24A.k2_grade_flip
