/-
Wave 24 Audit X24D: exact arithmetic behind the audit (Lean 4.36.0, pure Init).

What this file covers, and nothing more:
  1. Z3 x Z3 characters of the four broken Spin(10) classes XY (1,0), X'Y' (1,2), U3 (1,1),
     W_R (0,1): their kernels are the four distinct order-3 subgroups; Z3 x Z3 has exactly six
     subgroups; a region with cross-section holonomy H lightens all four classes (H = 1),
     exactly one (|H| = 3) or none (H = G) -- the pattern lemma (A04).  The colour-triplet
     character (2,2) has the U3 kernel, so only H = 1 and H = ker(U3) leave triplets light (A08).
     With the hep-th/0602073 Eq. (20) characters of H^1(wedge^2 V) there is no invariant T or
     Tbar zero mode and exactly one Higgs pair (F16).
  2. Charge screen (F16): 6Y, 3(B-L) and the Wilson character vanish on the five triplet
     vertices and on the two dimension-five operators QQQL, u u d e.
  3. Flavour counts (F16): the [2,1] flavour structure of QQQ has 8 components, so QQQL has 24;
     u u d e has 3 * 3 * 3 = 27.
  4. Spin(10) index sums (8, 6, 5), class columns v = -3 rel(T), the common column (-6, 3), the
     projections on y = (-1, 2/5), and the 19 superpartner split columns with sum |y.w| = 4.
  5. Rational certificates used in the report: 1152/125, 46, 1098/25, 29/50, 52/25, 1752/125,
     7621/250, 8821/250, 8821/1800, 8821/900 (the single-pattern demands of A04), and X24C's
     22B Farkas number 107431/18000 (restated arithmetic only).
  6. Vector power-law sign lemma (A05): per unit tower weight the projection is
     0, 0, -18/5, -18/5, -72/5, -36/5 over the six subgroups (never positive).
  7. Volume and stability (F14, A02): the cover triple intersections give
     V = x1 x2 (x1 + x2 + 6 y) / 6, ray slopes 2/3, 2/3, 1/3, 1, 2/3, 2/3, 1 (max 1),
     mu(O(-2 tau1 + 2 tau2)) = 6 (x1 - x2)(x1 + x2 + 6 y) for all integers, negative in the
     chamber x1 < x2, and the E1 ray leaves the chamber.
  8. Adjoint growth cap (A07): from the INPUTS pi < 355/113 and e > 2718/1000 it follows that
     16 pi < e^4, i.e. (1/6) ln(16 pi) < 2/3; and the demand ratios 8821/1800 > 7 * (2/3),
     8821/1800 > (7/3) * 2.072.
It does not prove anything about logarithms beyond item 8, running couplings, the min-max LP
value 3.171, the envelope bound 45.487, torsion asymptotics, proton-decay caps, or any physics:
the characters, index sums, intersection numbers and window are inputs.
-/

namespace AuditX24D

/-! ## 1. Characters on Z3 x Z3 (additive exponents mod 3) -/

abbrev Ch := Nat × Nat

def G9 : List Ch := [(0,0), (0,1), (0,2), (1,0), (1,1), (1,2), (2,0), (2,1), (2,2)]
def chi (c h : Ch) : Nat := (c.1 * h.1 + c.2 * h.2) % 3
def inv (c : Ch) : Ch := ((2 * c.1) % 3, (2 * c.2) % 3)

def cXY : Ch := (1, 0)
def cXpYp : Ch := (1, 2)
def cU3 : Ch := (1, 1)
def cWR : Ch := (0, 1)
def classChars : List Ch := [cXY, cXpYp, cU3, cWR]

def ker (c : Ch) : List Ch := G9.filter (fun h => chi c h == 0)

theorem kernels_value :
    classChars.map ker = [[(0,0), (0,1), (0,2)], [(0,0), (1,1), (2,2)],
                          [(0,0), (1,2), (2,1)], [(0,0), (1,0), (2,0)]] := by decide

theorem kernels_distinct : (classChars.map ker).Nodup := by decide

/-- the inverse character (the conjugate roots of each class) has the same kernel -/
theorem inverse_same_kernel : classChars.map (fun c => ker (inv c)) = classChars.map ker := by
  decide

/-- every non-identity element is killed by exactly one class character -/
theorem one_class_per_element :
    G9.all (fun h => h == (0,0) || (classChars.filter (fun c => chi c h == 0)).length == 1)
      = true := by decide

/-! Subgroups as 9-bit masks, element (a, b) at bit 3a + b. -/

def mem (m i : Nat) : Bool := m.testBit i
def elt (i : Nat) : Ch := (i / 3, i % 3)
def addIdx (i j : Nat) : Nat := ((i / 3 + j / 3) % 3) * 3 + (i % 3 + j % 3) % 3
def isSubgroup (m : Nat) : Bool :=
  mem m 0 && (List.range 9).all (fun i => !(mem m i) ||
    (List.range 9).all (fun j => !(mem m j) || mem m (addIdx i j)))
def subgroupMasks : List Nat := (List.range 512).filter isSubgroup

theorem six_subgroups : subgroupMasks = [1, 7, 73, 161, 273, 511] := by decide +kernel

def lightIn (c : Ch) (m : Nat) : Bool := (List.range 9).all (fun i => !(mem m i) || chi c (elt i) == 0)

/-- pattern lemma: light classes (order XY, X'Y', U3, W_R) for H = 1, ker XY, ker W_R,
ker U3, ker X'Y', G -/
theorem pattern_lemma :
    subgroupMasks.map (fun m => classChars.map (fun c => lightIn c m)) =
      [[true, true, true, true], [true, false, false, false], [false, false, false, true],
       [false, false, true, false], [false, true, false, false], [false, false, false, false]] := by
  decide +kernel

theorem light_set_sizes :
    subgroupMasks.map (fun m => (classChars.filter (fun c => lightIn c m)).length)
      = [4, 1, 1, 1, 1, 0] := by decide +kernel

/-! Colour triplets and the 10-sector zero modes. -/

def chiT : Ch := (2, 2)
def chiTbar : Ch := (1, 1)
def chiHu : Ch := (0, 2)
def chiHd : Ch := (0, 1)
def h1Wedge2 : List Ch := [(0,1), (0,2), (1,2), (2,1)]

theorem triplet_kernel_is_U3 : ker chiT = ker cU3 := by decide

theorem triplets_light_pattern :
    subgroupMasks.map (fun m => lightIn chiT m) = [true, false, false, true, false, false] := by
  decide +kernel

theorem no_harmonic_triplets :
    [chiT, chiTbar].all (fun c => !(h1Wedge2.contains (inv c)) && !(h1Wedge2.contains c))
      = true := by decide

theorem one_higgs_pair : h1Wedge2.count (inv chiHu) = 1 ∧ h1Wedge2.count (inv chiHd) = 1 := by
  decide

/-! ## 2. Charge screen: (6Y, 3(B-L), Wilson character) -/

abbrev Sp := Int × Int × Ch

def spQ : Sp := (1, 1, (2,2))
def spU : Sp := (-4, -1, (1,2))
def spD : Sp := (2, -1, (1,0))
def spL : Sp := (-3, -3, (0,0))
def spE : Sp := (6, 3, (0,2))
def spN : Sp := (0, 3, (0,1))
def spT : Sp := (-2, -2, chiT)
def spTbar : Sp := (2, 2, chiTbar)

def tot (l : List Sp) : Sp :=
  ((l.map (·.1)).foldl (· + ·) 0, (l.map (·.2.1)).foldl (· + ·) 0,
   ((l.map (·.2.2.1)).foldl (· + ·) 0 % 3, (l.map (·.2.2.2)).foldl (· + ·) 0 % 3))

def couplings : List (List Sp) :=
  [[spQ, spQ, spT], [spU, spE, spT], [spD, spN, spT], [spQ, spL, spTbar], [spU, spD, spTbar],
   [spQ, spQ, spQ, spL], [spU, spU, spD, spE]]

theorem charge_screen : couplings.map tot = List.replicate 7 (0, 0, (0, 0)) := by decide

/-! ## 3. Flavour counts -/

def triples3 : List (Nat × Nat × Nat) :=
  [(0,0,0), (0,0,1), (0,0,2), (0,1,1), (0,1,2), (0,2,2), (1,1,1), (1,1,2), (1,2,2), (2,2,2)]

def distinct (t : Nat × Nat × Nat) : Nat :=
  [t.1, t.2.1, t.2.2].eraseDups.length

/-- multiplicity of the mixed-symmetry [2,1] structure in Sym-type multisets: distinct - 1 -/
theorem qqq_mixed_symmetry : (triples3.map (fun t => distinct t - 1)).foldl (· + ·) 0 = 8 := by
  decide

theorem hook_content_21 : (3 * 4 * 2) / (3 * 1 * 1) = 8 := by decide

theorem flavour_counts : 8 * 3 = 24 ∧ 3 * 3 * 3 = 27 := by decide

/-! ## 4. Index sums, class columns, projections (exact rationals) -/

def tXY : List Rat := [5, 3, 2]
def tXpYp : List Rat := [1/5, 3, 2]
def tU3 : List Rat := [8/5, 0, 1]
def tWR : List Rat := [6/5, 0, 0]

def vecAdd (a b : List Rat) : List Rat := List.zipWith (· + ·) a b
def colOf (t : List Rat) : Rat × Rat := (-3 * (t[0]! - t[1]!), -3 * (t[2]! - t[1]!))
def dotQ (y v : Rat × Rat) : Rat := y.1 * v.1 + y.2 * v.2

def ySep : Rat × Rat := (-1, 2/5)
def classCols : List (Rat × Rat) := [colOf tXY, colOf tXpYp, colOf tU3, colOf tWR]
def tripletCol : Rat × Rat := (1/5, 1/2)

theorem broken_index_sum :
    vecAdd (vecAdd (vecAdd tXY tXpYp) tU3) tWR = [8, 6, 5] := by decide +kernel

theorem class_columns : classCols = [(-6, 3), (42/5, 3), (-24/5, -3), (-18/5, 0)] := by
  decide +kernel

theorem common_column :
    (classCols.map (·.1)).foldl (· + ·) 0 = -6 ∧ (classCols.map (·.2)).foldl (· + ·) 0 = 3 := by
  decide +kernel

theorem projections :
    classCols.map (dotQ ySep) = [36/5, -36/5, 18/5, 18/5] ∧ dotQ ySep tripletCol = 0 := by
  decide +kernel

/-- the same projections in units of 1/5, as used by the sign lemma -/
def proj5 : List Int := [36, -36, 18, 18]

/-! Split columns (b1 - b2, b3 - b2) in units of 1/30, three generations of matter. -/

def wQ : Int × Int := (-14, -5)
def wU : Int × Int := (8, 5)
def wD : Int × Int := (2, 5)
def wL : Int × Int := (-2, -5)
def wE : Int × Int := (6, 0)
def wGluino : Int × Int := (0, 60)
def wWino : Int × Int := (-40, -40)
def wHiggsino : Int × Int := (-8, -20)
def wHeavyH : Int × Int := (-2, -5)

def splits : List (Int × Int) :=
  (List.replicate 3 [wQ, wU, wD, wL, wE]).flatten ++ [wGluino, wWino, wHiggsino, wHeavyH]

/-- y = (-1, 2/5) times 5, against columns times 30: y5 . w30 = 150 (y . w) -/
def y5 : Int × Int := (-5, 2)

theorem nineteen_splits : splits.length = 19 := by decide

theorem split_abs_sum :
    (splits.map (fun w => (y5.1 * w.1 + y5.2 * w.2).natAbs)).foldl (· + ·) 0 = 600 := by decide

/-! ## 5. Rational certificates -/

def splitSupport : Rat := 288/125 * (600 / 150)
def envLower : Rat := 89/2

theorem split_support : splitSupport = 1152/125 := by decide +kernel

theorem grid_corners :
    [((-57 : Rat), (10 : Rat)), (-57, 16), (-42, 10), (-42, 16)].map (dotQ ySep)
      = [61, 317/5, 46, 242/5] := by decide +kernel

theorem uniform_upper : splitSupport + 241/100 * (36/5 + 18/5 + 18/5) = 1098/25 := by
  decide +kernel

theorem uniform_margins : envLower - 1098/25 = 29/50 ∧ (46 : Rat) - 1098/25 = 52/25 := by
  decide +kernel

theorem growth_upper : splitSupport + 2/3 * (36/5) = 1752/125 := by decide +kernel

theorem adjoint_deficit : envLower - 1752/125 = 7621/250 := by decide +kernel

theorem single_pattern_demands :
    envLower - splitSupport = 8821/250 ∧ (8821/250 : Rat) / (36/5) = 8821/1800 ∧
      (8821/250 : Rat) / (18/5) = 8821/900 := by decide +kernel

theorem x24c_farkas_number : ((260942 - 46080) * 18000 : Int) = 107431 * 36000 := by decide

/-! ## 6. Vector power-law sign lemma (units of 1/5) -/

def gappedProjection (m : Nat) : Int :=
  -(((classChars.zip proj5).filter (fun p => !(lightIn p.1 m))).map (·.2)).foldl (· + ·) 0

theorem sign_lemma : subgroupMasks.map gappedProjection = [0, 0, -18, -18, -72, -36] := by
  decide +kernel

theorem sign_lemma_never_positive : (subgroupMasks.map gappedProjection).all (· ≤ 0) = true := by
  decide +kernel

/-! ## 7. Volume, ray slopes and the V wall (basis tau1, tau2, phi = 0, 1, 2) -/

/-- cover triple intersections: phi^2 = 0, tau_i phi = 3 tau_i^2, tau_i^3 = 0,
tau1^2 tau2 = tau1 tau2^2 = 3 -/
def triple (i j k : Nat) : Int :=
  let l := [i, j, k]
  let a := l.count 0
  let b := l.count 1
  let p := l.count 2
  if p ≥ 2 then 0
  else if p = 1 then (if a = 1 ∧ b = 1 then 9 else 0)
  else if (a = 2 ∧ b = 1) ∨ (a = 1 ∧ b = 2) then 3 else 0

theorem triple_relations :
    triple 2 2 0 = 0 ∧ triple 2 2 1 = 0 ∧ triple 2 2 2 = 0 ∧ triple 0 0 0 = 0 ∧ triple 1 1 1 = 0 ∧
    triple 0 0 1 = 3 ∧ triple 0 1 1 = 3 ∧ triple 0 1 2 = 3 * triple 0 0 1 ∧
    triple 0 0 2 = 3 * triple 0 0 0 ∧ triple 1 1 2 = 3 * triple 1 1 1 := by decide

def idx3 : List Nat := [0, 1, 2]

/-- coefficient of x1^e0 x2^e1 y^e2 in J^3 (ordered triples) -/
def coeff (e : List Nat) : Int :=
  List.foldl (· + ·) 0 (idx3.flatMap (fun i => idx3.flatMap (fun j => idx3.map (fun k =>
    if [[i, j, k].count 0, [i, j, k].count 1, [i, j, k].count 2] = e then triple i j k else 0))))

def monomials : List (List Nat) :=
  [[3,0,0], [0,3,0], [0,0,3], [2,1,0], [1,2,0], [2,0,1], [0,2,1], [1,0,2], [0,1,2], [1,1,1]]

/-- J^3 = 9 x1^2 x2 + 9 x1 x2^2 + 54 x1 x2 y; the quotient volume is J^3 / (6 * 9) -/
theorem volume_coefficients : monomials.map coeff = [0, 0, 0, 9, 9, 0, 0, 0, 0, 54] := by
  decide

/-- the quotient volume: (9, 9, 54) / 54 = (1/6, 1/6, 1) -/
theorem volume_quotient : ([9, 9, 54] : List Rat).map (· / 54) = [1/6, 1/6, 1] := by decide +kernel

def support : List (List Nat) := [[2,1,0], [1,2,0], [1,1,1]]
def maxdeg (s : List Nat) : Nat :=
  (support.map (fun e => (List.zipWith (· * ·) s e).foldl (· + ·) 0)).foldl max 0

/-- 3 x slope for rays E1, E2, P1, E1+E2, E1+P1, E2+P1, all: slopes 2/3,2/3,1/3,1,2/3,2/3,1 -/
theorem ray_slopes_times3 :
    [[1,0,0], [0,1,0], [0,0,1], [1,1,0], [1,0,1], [0,1,1], [1,1,1]].map maxdeg
      = [2, 2, 1, 3, 2, 2, 3] := by decide

/-- quadratic form of mu(O(c)) = c . J^2 for c = (-2, 2, 0) -/
def wallM : List (List Int) :=
  idx3.map (fun j => idx3.map (fun k => -2 * triple 0 j k + 2 * triple 1 j k))

theorem wall_matrix : wallM = [[6, 0, 18], [0, -6, -18], [18, -18, 0]] := by decide

theorem wall_identity (x1 x2 y : Int) :
    6 * x1 * x1 - 6 * x2 * x2 + 2 * 18 * x1 * y + 2 * (-18) * x2 * y
      = 6 * (x1 - x2) * (x1 + x2 + 6 * y) := by grind

def mu (x1 x2 y : Int) : Int := 6 * (x1 - x2) * (x1 + x2 + 6 * y)

theorem chamber_negative (x1 x2 y : Int) (h : x1 < x2) (hs : 0 < x1 + x2 + 6 * y) :
    mu x1 x2 y < 0 := by
  have h1 : x1 - x2 < 0 := by omega
  have h2 := Int.mul_neg_of_neg_of_pos h1 hs
  unfold mu
  grind

/-- the BHOP point 3(2 tau1 + 3 tau2 + phi) is in the chamber; the E1 ray (x1 scaled by 2)
leaves it -/
theorem bhop_point_and_E1_ray : mu 6 9 3 < 0 ∧ 0 < mu 12 9 3 := by decide

/-! ## 8. Adjoint growth cap and demand ratios -/

theorem growth_cap (pi e : Rat) (hp : pi < 355/113) (he : 2718/1000 < e) :
    16 * pi < e * e * e * e := by
  have ha : (0 : Rat) < e - 2718/1000 := by grind
  have hb : (0 : Rat) < e + 2718/1000 := by grind
  have h1 := Rat.mul_pos ha hb
  have he0 : (0 : Rat) < e := by grind
  have hee := Rat.mul_pos he0 he0
  have hc : (0 : Rat) < e * e - 2718/1000 * (2718/1000) := by grind
  have hd : (0 : Rat) < e * e + 2718/1000 * (2718/1000) := by grind
  have h2 := Rat.mul_pos hc hd
  have num : (16 : Rat) * (355/113) < (2718/1000) ^ 4 := by decide +kernel
  grind

theorem demand_over_adjoint_cap : (8821/1800 : Rat) > 7 * (2/3) := by decide +kernel

theorem demand_over_flat_supply : (8821/1800 : Rat) > 7/3 * (2072/1000) := by decide +kernel

end AuditX24D
