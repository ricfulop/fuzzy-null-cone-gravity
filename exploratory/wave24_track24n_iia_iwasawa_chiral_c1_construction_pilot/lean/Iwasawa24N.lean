/-
Track 24N: exact integer and rational arithmetic of the Iwasawa (twist k) D6 configuration P1.
Pure Lean 4 core (Init only). Indices 0..5 stand for E1..E6; conventions as in design_gate.json.

Covered: structure constants and Jacobi (k = 1, 2) with the Jacobi-violating negative control; the
cohomological intersection index (Pluecker pairing of the leg minors) against the torus-product formula
for every P1 stack pair; Freed-Witten vectors (P1 stacks zero, N1 plane nonzero); species-resolved
tadpole sums (f1 = 12 accepted, f1 = 13 rejected); the O6 fixed-point integrality count (8 for k = 2,
6 for k = 1); the chi-vector rank and W-compatibility; flux integrality and the inverse-flux-map ratios;
the AdS N = 1 multiplet arithmetic and the BF margin of the massive vector multiplet.
-/

namespace Iwasawa24N

/-! ## Structure constants and Jacobi -/

/-- c^P_MN of the Iwasawa algebra: [E2,E3] = [E4,E5] = k E1, [E3,E4] = [E2,E5] = k E6. -/
def iw (k : Int) : Nat → Nat → Nat → Int
  | 0, 1, 2 => k
  | 0, 2, 1 => -k
  | 0, 3, 4 => k
  | 0, 4, 3 => -k
  | 5, 2, 3 => k
  | 5, 3, 2 => -k
  | 5, 1, 4 => k
  | 5, 4, 1 => -k
  | _, _, _ => 0

/-- Negative control N2a: [E2,E3] = E1 and [E1,E4] = E5 (violates Jacobi). -/
def bad : Nat → Nat → Nat → Int
  | 0, 1, 2 => 1
  | 0, 2, 1 => -1
  | 4, 0, 3 => 1
  | 4, 3, 0 => -1
  | _, _, _ => 0

def sum6 (f : Nat → Int) : Int := f 0 + f 1 + f 2 + f 3 + f 4 + f 5

/-- Q-component of [[E_a,E_b],E_d] + [[E_b,E_d],E_a] + [[E_d,E_a],E_b]. -/
def jac (c : Nat → Nat → Nat → Int) (a b d q : Nat) : Int :=
  sum6 (fun p => c p a b * c q p d + c p b d * c q p a + c p d a * c q p b)

def jacobiB (c : Nat → Nat → Nat → Int) : Bool :=
  (List.range 6).all fun a => (List.range 6).all fun b => (List.range 6).all fun d =>
    (List.range 6).all fun q => jac c a b d q == 0

theorem jacobi_k2 : jacobiB (iw 2) = true := by decide
theorem jacobi_k1 : jacobiB (iw 1) = true := by decide
theorem jacobi_bad_rejected : jacobiB bad = false := by decide

/-! ## Factorisable cycles, minors and the intersection index -/

/-- Legs of w = ((n1,m1),(n2,m2),(n3,m3)) on the torus pairs (E1,E6), (E2,E4), (E3,E5). -/
def legs (n1 m1 n2 m2 n3 m3 : Int) : List (List Int) :=
  [[n1, 0, 0, 0, 0, m1], [0, n2, 0, m2, 0, 0], [0, 0, n3, 0, m3, 0]]

def g (v : List Int) (i : Nat) : Int := v.getD i 0

/-- Period of e_{ijl} over the cycle with legs [a, b, c] (3 x 3 minor, rows i j l). -/
def minor (L : List (List Int)) (i j l : Nat) : Int :=
  let a := L.getD 0 []
  let b := L.getD 1 []
  let c := L.getD 2 []
  g a i * (g b j * g c l - g b l * g c j)
    - g b i * (g a j * g c l - g a l * g c j)
    + g c i * (g a j * g b l - g a l * g b j)

/-- (I, complement, sign of the shuffle I ++ Ic) for the 20 triples I. -/
def triples : List (Nat × Nat × Nat × Nat × Nat × Nat × Int) :=
  [(0, 1, 2, 3, 4, 5, 1), (0, 1, 3, 2, 4, 5, -1), (0, 1, 4, 2, 3, 5, 1), (0, 1, 5, 2, 3, 4, -1),
   (0, 2, 3, 1, 4, 5, 1), (0, 2, 4, 1, 3, 5, -1), (0, 2, 5, 1, 3, 4, 1), (0, 3, 4, 1, 2, 5, 1),
   (0, 3, 5, 1, 2, 4, -1), (0, 4, 5, 1, 2, 3, 1), (1, 2, 3, 0, 4, 5, -1), (1, 2, 4, 0, 3, 5, 1),
   (1, 2, 5, 0, 3, 4, -1), (1, 3, 4, 0, 2, 5, -1), (1, 3, 5, 0, 2, 4, 1), (1, 4, 5, 0, 2, 3, -1),
   (2, 3, 4, 0, 1, 5, 1), (2, 3, 5, 0, 1, 4, -1), (2, 4, 5, 0, 1, 3, 1), (3, 4, 5, 0, 1, 2, -1)]

/-- int pd_A ^ pd_B in the dvol6 = e123456 orientation: the Pluecker (Laplace) pairing. -/
def inter (A B : List (List Int)) : Int :=
  triples.foldl (fun acc t =>
    match t with
    | (i, j, l, i', j', l', s) => acc + s * minor A i j l * minor B i' j' l') 0

/-- Inversion parity of a permutation list. -/
def invCount : List Nat → Nat
  | [] => 0
  | x :: xs => (xs.filter (fun y => y < x)).length + invCount xs

def permSign (p : List Nat) : Int := if invCount p % 2 == 0 then 1 else -1

/-- Orientation of e16 ^ e24 ^ e35 relative to e123456. -/
def orient : Int := permSign [0, 5, 1, 3, 2, 4]

theorem orient_value : orient = -1 := by decide

/-- Torus-product formula prod (n_a m_b - m_a n_b). -/
def torusIdx (a b : Int × Int × Int × Int × Int × Int) : Int :=
  match a, b with
  | (n1, m1, n2, m2, n3, m3), (p1, q1, p2, q2, p3, q3) =>
      (n1 * q1 - m1 * p1) * (n2 * q2 - m2 * p2) * (n3 * q3 - m3 * p3)

def legsOf (w : Int × Int × Int × Int × Int × Int) : List (List Int) :=
  match w with
  | (n1, m1, n2, m2, n3, m3) => legs n1 m1 n2 m2 n3 m3

def sigmaImg (w : Int × Int × Int × Int × Int × Int) : Int × Int × Int × Int × Int × Int :=
  match w with
  | (n1, m1, n2, m2, n3, m3) => (n1, -m1, n2, -m2, n3, -m3)

/-- The frozen P1 stacks a, b, c, d, e (all N = 2). -/
def stA : Int × Int × Int × Int × Int × Int := (1, 0, 1, 0, 1, 0)
def stB : Int × Int × Int × Int × Int × Int := (0, 1, 1, 1, -1, 1)
def stC : Int × Int × Int × Int × Int × Int := (1, -1, 1, 1, 1, 0)
def stD : Int × Int × Int × Int × Int × Int := (1, 1, 1, 1, 0, 1)
def stE : Int × Int × Int × Int × Int × Int := (1, 0, 0, 1, 0, 1)
def stacks : List (Int × Int × Int × Int × Int × Int) := [stA, stB, stC, stD, stE]

/-- Sign taking the frame (a1, a2, a3, b1, b2, b3) to the interleaved frame (a1, b1, a2, b2, a3, b3). -/
def reorder : Int := permSign [0, 3, 1, 4, 2, 5]

theorem reorder_value : reorder = -1 := by decide

/-- Cohomological index in the torus-formula convention: reorder x orient x the dvol6 pairing. -/
def Iab (a b : Int × Int × Int × Int × Int × Int) : Int := reorder * orient * inter (legsOf a) (legsOf b)

theorem I_ab_P1 : Iab stA stB = 1 := by decide
theorem I_ab_prime_P1 : Iab stA (sigmaImg stB) = -1 := by decide
theorem I_ab_torus : torusIdx stA stB = 1 ∧ torusIdx stA (sigmaImg stB) = -1 := by decide

/-- Cohomological index equals the torus formula for every ordered pair of P1 stacks and images. -/
theorem index_agrees_all :
    (stacks.all fun x => (stacks ++ stacks.map sigmaImg).all fun y => Iab x y == torusIdx x y) = true := by
  decide

/-! ## Freed-Witten vectors -/

/-- int d omega_1 = k (e236 + e456 - e134 - e125) over the legs; d omega_2 = d omega_3 = 0, H = 0. -/
def fw (k : Int) (L : List (List Int)) : List Int :=
  [0, k * (minor L 1 2 5 + minor L 3 4 5 - minor L 0 2 3 - minor L 0 1 4), 0, 0]

theorem fw_P1_zero :
    (stacks.all fun x => fw 2 (legsOf x) == [0, 0, 0, 0] && fw 2 (legsOf (sigmaImg x)) == [0, 0, 0, 0]) = true := by
  decide

/-- N1: the non-subalgebra plane (E6, E2, E3) has a nonzero FW vector. -/
def planeN1 : List (List Int) := [[0, 0, 0, 0, 0, 1], [0, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0]]

theorem fw_N1 : fw 2 planeN1 = [0, 2, 0, 0] := by decide

/-! ## Species-resolved tadpole -/

/-- O6 species charges q_K = periods of e123, e145, e256, e346. -/
def qv (w : Int × Int × Int × Int × Int × Int) : List Int :=
  let L := legsOf w
  [minor L 0 1 2, minor L 0 3 4, minor L 1 4 5, minor L 2 3 5]

def addV (u v : List Int) : List Int := List.zipWith (· + ·) u v

def Qsum (N : Int) (ws : List (Int × Int × Int × Int × Int × Int)) : List Int :=
  ws.foldl (fun acc w => addV acc ((qv w).map (N * ·))) [0, 0, 0, 0]

theorem Q_P1 : Qsum 2 stacks = [4, 4, 4, 4] := by decide

/-- 2 Q_K - 4 n_O6 = -k f1 for every species. -/
def tadpoleOK (k f1 nO6 : Int) (Q : List Int) : Bool := Q.all fun q => 2 * q - 4 * nO6 == -k * f1

theorem tadpole_P1_f1_12 : tadpoleOK 2 12 8 (Qsum 2 stacks) = true := by decide
theorem tadpole_P1_f1_13_rejected : tadpoleOK 2 13 8 (Qsum 2 stacks) = false := by decide
theorem net_O6_like : (Qsum 2 stacks).all (fun q => 2 * q < 4 * 8) = true := by decide

/-- Fixed points of sigma over a generic point: (a4, a5) in {0,-1}^2 needs k a4 a5 / 2 integral (y1 row),
    and each admissible choice carries two y6 solutions. -/
def o6pts (k : Int) : Nat :=
  2 * (([(0, 0), (0, -1), (-1, 0), (-1, -1)] : List (Int × Int)).filter (fun x => (k * x.1 * x.2) % 2 == 0)).length

theorem o6_k2 : o6pts 2 = 8 := by decide
theorem o6_k1 : o6pts 1 = 6 := by decide

/-! ## Stueckelberg chi vectors -/

/-- chi = eps * odd periods over (e456, e236, e134, e125), eps = (+,+,-,-). -/
def chi (w : Int × Int × Int × Int × Int × Int) : List Int :=
  let L := legsOf w
  [minor L 3 4 5, minor L 1 2 5, -(minor L 0 2 3), -(minor L 0 1 4)]

theorem chi_values :
    chi stA = [0, 0, 0, 0] ∧ chi stB = [1, -1, 0, 0] ∧ chi stC = [0, -1, 1, 0] ∧ chi stD = [1, 0, 0, -1] ∧
      chi stE = [0, 0, 0, 0] := by decide

theorem chi_W_compatible : (stacks.all fun w => (chi w).foldl (· + ·) 0 == 0) = true := by decide

def det3 (r1 r2 r3 : List Int) : Int :=
  g r1 0 * (g r2 1 * g r3 2 - g r2 2 * g r3 1) - g r1 1 * (g r2 0 * g r3 2 - g r2 2 * g r3 0)
    + g r1 2 * (g r2 0 * g r3 1 - g r2 1 * g r3 0)

/-- A nonzero 3 x 3 minor of the chi matrix: eater rank 3 (the maximum, since sum chi = 0). -/
theorem eater_rank_three : det3 (chi stB) (chi stC) (chi stD) = -1 := by decide

/-! ## Flux integrality and the inverse flux map -/

def f1 : Int := 12
def f2 : Int := -20
def f3 : Int := 20
def e0 : Int := 400

/-- L_T^4 = -3 f1 e0 / (5 f2 f3), L_3^2 / L_2^2 = -f3/f2, L_T^2 / L_3^2 = (3/5) f1/f3. -/
theorem inverse_map_ratios :
    ((-3 * f1 * e0 : Int) : Rat) / ((5 * f2 * f3 : Int) : Rat) = 36 / 5 ∧
      (-(f3 : Rat)) / (f2 : Rat) = 1 ∧ (3 / 5 : Rat) * (f1 : Rat) / (f3 : Rat) = 9 / 25 := by
  decide +kernel

/-- spin-2 m^2 L_H^2 / pi^2 = 16 L^2 / (k^2 L_T^2) = (20/3) f3 / f1 = 100/9. -/
theorem spin2_over_pi2 : (16 : Rat) / 4 * (25 / 9) = 100 / 9 ∧ (20 / 3 : Rat) * (f3 : Rat) / (f1 : Rat) = 100 / 9 := by
  decide +kernel

/-- With the rational bound pi^2 >= 9.8696 (a hypothesis), the spin-2 value exceeds 100. -/
theorem spin2_above_100 (p2 : Rat) (h : 98696 / 10000 ≤ p2) : 100 ≤ 100 / 9 * p2 := by grind

/-! ## AdS N = 1 multiplets and BF margins -/

/-- Chiral multiplet with fermion mass mu: scalar m^2 L^2 = mu^2 + mu - 2 and mu^2 - mu - 2. -/
def pairOf (mu : Int) : Int × Int := (mu * mu + mu - 2, mu * mu - mu - 2)

theorem iwasawa_multiplets : pairOf 1 = (0, -2) ∧ pairOf 4 = (18, 10) ∧ pairOf 9 = (88, 70) := by decide

/-- Massive vector multiplet: m_s^2 = m_V^2 - 2 >= -2 > -9/4 for any m_V^2 >= 0. -/
theorem vector_multiplet_bf (mV2 : Rat) (h : 0 ≤ mV2) : -9 / 4 < mV2 - 2 := by grind

end Iwasawa24N

#print axioms Iwasawa24N.jacobi_k2
#print axioms Iwasawa24N.jacobi_k1
#print axioms Iwasawa24N.jacobi_bad_rejected
#print axioms Iwasawa24N.orient_value
#print axioms Iwasawa24N.reorder_value
#print axioms Iwasawa24N.I_ab_P1
#print axioms Iwasawa24N.I_ab_prime_P1
#print axioms Iwasawa24N.I_ab_torus
#print axioms Iwasawa24N.index_agrees_all
#print axioms Iwasawa24N.fw_P1_zero
#print axioms Iwasawa24N.fw_N1
#print axioms Iwasawa24N.Q_P1
#print axioms Iwasawa24N.tadpole_P1_f1_12
#print axioms Iwasawa24N.tadpole_P1_f1_13_rejected
#print axioms Iwasawa24N.net_O6_like
#print axioms Iwasawa24N.o6_k2
#print axioms Iwasawa24N.o6_k1
#print axioms Iwasawa24N.chi_values
#print axioms Iwasawa24N.chi_W_compatible
#print axioms Iwasawa24N.eater_rank_three
#print axioms Iwasawa24N.inverse_map_ratios
#print axioms Iwasawa24N.spin2_over_pi2
#print axioms Iwasawa24N.spin2_above_100
#print axioms Iwasawa24N.iwasawa_multiplets
#print axioms Iwasawa24N.vector_multiplet_bf
