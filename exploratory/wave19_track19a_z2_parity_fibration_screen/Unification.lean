/-
Wave 19 Track 19A: arithmetic certificates for the Z2 matter-parity screen.
Pure Lean 4 core (no Mathlib); exact rationals and integers.

Scope (exactly what is checked here, given the classes and charges computed in Python):
* class (i) tree no-go: v(d3) >= 0 and v(d8) >= 0 force alpha1^-1/alpha2^-1 >= 11/5, sharp at
  the LP vertex (vK, v7, v9) = (3/2, 5/2, 1) where all nine v(d_m) >= 0 (Y31 placement);
* the X18A slice S7 = S9 = Kbar bound 29/5;
* class (ii) and (iii) pair bounds vK >= 2 and vK >= 3/2;
* no SM hypercharge normalisation for classes (ii)/(iii) given the computed charge sets,
  and its existence (lambda = -1) for class (i);
* QSM-like normalisation (ratio 1, sin^2 = 3/8 at vK = 1);
* d8 == 0: at vK = 1 the remaining constraints force (v7, v9) = (2, 0), ratio 1, [d8] = -Kbar;
* d3 == 0: vK >= 5/4, ratio >= 8/5;
* the class (i) threshold gap 6/5 is 24 times the 5 percent hypercharge-flux splitting;
* P3 with SU(5) x Z2 tau_{4,1}: every effective (s, l) has 4 s (4 - l) > 0 non-flat points.
Not covered: the intersection-theory inputs (coefficient classes, height pairings, charges,
Gram ranks, Khovanskii-Teissier step), which are computed and tested in Python.
-/

/-- Normalised ratio alpha1^-1 / alpha2^-1 with b = 2 Kbar - c2 W2 - c3 W3, lambda^2 = l2. -/
def ratio (l2 c2 c3 vK : Rat) : Rat := (6/5) * l2 * (2 * vK - c2 - c3)

theorem class_i_bound (vK v7 v9 : Rat)
    (d3 : 0 ≤ vK + v7 - v9 - 3) (d8 : 0 ≤ vK - v7 + v9) :
    11/5 ≤ ratio 1 (1/2) (2/3) vK := by
  unfold ratio; grind

/-- All nine Y31 coefficient volumes at the vertex (3/2, 5/2, 1) with v(W2) = v(W3) = 1. -/
def y31Vols (vK v7 v9 : Rat) : List Rat :=
  [3*vK - v7 - v9 - 1, 2*vK - v9 - 2, vK + v7 - v9 - 3, 2*vK - v7, vK, v7 - 1,
   vK - v7 + v9, v9, -vK + v7 + v9 - 1]

theorem class_i_sharp :
    (y31Vols (3/2) (5/2) 1).all (fun x => decide (0 ≤ x)) = true ∧
    ratio 1 (1/2) (2/3) (3/2) = 11/5 := by
  decide +kernel

theorem y31_slice_bound (vK : Rat) (d3 : 0 ≤ vK + vK - vK - 3) :
    29/5 ≤ ratio 1 (1/2) (2/3) vK := by
  unfold ratio; grind

theorem pair_bound (a b vK w : Rat) (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : a + b = 2 * vK - w) :
    w / 2 ≤ vK := by grind

/-- Class (ii), Q2 = {0,(1,-1)}, Q3 = {0,(0,1),(1,0)}: d3 + d8 at v(W) = 1. -/
theorem class_ii_pair (vK v7 v9 : Rat)
    (d3 : 0 ≤ vK + v7 - v9 - 1) (d8 : 0 ≤ vK - v7 + v9 - 3) : 2 ≤ vK := by grind

/-- Class (iii), Q2 = {0,(1,-1)}, Q3 = {0,(0,1),(1,1)}: d3 + d8 at v(W) = 1. -/
theorem class_iii_pair (vK v7 v9 : Rat)
    (d3 : 0 ≤ vK + v7 - v9 - 1) (d8 : 0 ≤ vK - v7 + v9 - 2) : 3/2 ≤ vK := by grind

/-- Classes (ii)/(iii): 3-rep charges {1/3, -2/3}, doublet charges {0, 1, -1}.  No Y = l sigma
    gives a 3-rep with Y = 2/3 (u^c-bar), one with Y = -1/3 (d^c-bar) and a |Y| = 1/2 doublet. -/
theorem no_sm_lambda (l : Rat)
    (hu : l * (1/3) = 2/3 ∨ l * (-2/3) = 2/3)
    (hd : l * (1/3) = -1/3 ∨ l * (-2/3) = -1/3)
    (hL : l * 1 = 1/2 ∨ l * 1 = -1/2 ∨ l * (-1) = 1/2 ∨ l * (-1) = -1/2 ∨
          l * 0 = 1/2 ∨ l * 0 = -1/2) : False := by
  grind

/-- Class (i): 3-rep charges {-2/3, 1/3}, doublets {1/2, -1/2}; lambda = -1 works. -/
theorem class_i_lambda :
    (-1 : Rat) * (-2/3) = 2/3 ∧ (-1 : Rat) * (1/3) = -1/3 ∧ (-1 : Rat) * (1/2) = -1/2 := by
  decide +kernel

theorem qsm_normalisation :
    ratio 1 (1/2) (2/3) 1 = 1 ∧ (1 : Rat) / (1 + 5/3 * 1) = 3/8 := by
  decide +kernel

/-- d8 == 0 at vK = 1: d2, d5, d9, d10 already pin (v7, v9) = (2, 0) (d1 is then tight). -/
theorem f5_unique (v7 v9 : Rat)
    (d2 : 0 ≤ 2 - v9 - 1 - 1) (d5 : 0 ≤ 2 - v7)
    (d9 : 0 ≤ v9) (d10 : 0 ≤ -1 + v7 + v9 - 1) : v7 = 2 ∧ v9 = 0 := by
  grind

/-- At the canonical point all eight remaining volumes are >= 0, the ratio is 1 and the
    Kbar-coefficient of [d8] = Kbar - S7 + S9 with S7 = 2 Kbar, S9 = 0 is -1. -/
theorem f5_point :
    ([3*1 - 2 - 0 - 1, 2*1 - 0 - 2, 1 + 2 - 0 - 3, 2*1 - 2, 1, 2 - 1, 0, -1 + 2 + 0 - 1] : List Rat).all
      (fun x => decide (0 ≤ x)) = true ∧
    ratio 1 (1/2) (2/3) 1 = 1 ∧ (1 : Int) - 2 + 0 = -1 := by
  decide +kernel

/-- d3 == 0: of the eight remaining Y31 volumes, d2, d8 and d10 already give vK >= 5/4
    (Farkas certificate 2 d2 + d8 + d10 = 4 vK - 5 >= 0), hence ratio >= 8/5. -/
theorem d3_off_bound (vK v7 v9 : Rat)
    (d2 : 0 ≤ 2*vK - v9 - 2) (d8 : 0 ≤ vK - v7 + v9)
    (d10 : 0 ≤ -vK + v7 + v9 - 1) : 8/5 ≤ ratio 1 (1/2) (2/3) vK := by
  unfold ratio; grind

theorem d3_off_sharp :
    ([3*(5/4) - 7/4 - 1/2 - 1, 2*(5/4) - 1/2 - 2, 2*(5/4) - 7/4, 5/4, 7/4 - 1,
      5/4 - 7/4 + 1/2, 1/2, -(5/4) + 7/4 + 1/2 - 1] : List Rat).all (fun x => decide (0 ≤ x)) = true ∧
    ratio 1 (1/2) (2/3) (5/4) = 8/5 := by
  decide +kernel

theorem threshold_gap : (11/5 : Rat) - 1 = 6/5 ∧ (6/5 : Rat) = 24 * (5/100) := by
  decide +kernel

/-- P3, S = s H, L = l H, Kbar = 4 H: effectivity of [c4] = 2 Kbar - 2 L - 2 S alone (needed for
    c4 != 0, i.e. an unenhanced Z2) forces S . [b1] . [b2] = 4 s (4 - l) > 0 non-flat points. -/
theorem p3_nonflat (s l : Int) (hs : 1 ≤ s) (c4 : 0 ≤ 8 - 2*l - 2*s) :
    0 < s * 4 * (4 - l) := by
  have h1 : 0 < s * 4 := by omega
  have h2 : 0 < 4 - l := by omega
  exact Int.mul_pos h1 h2

#print axioms class_i_bound
#print axioms class_i_sharp
#print axioms y31_slice_bound
#print axioms pair_bound
#print axioms class_ii_pair
#print axioms class_iii_pair
#print axioms no_sm_lambda
#print axioms class_i_lambda
#print axioms qsm_normalisation
#print axioms f5_unique
#print axioms f5_point
#print axioms d3_off_bound
#print axioms d3_off_sharp
#print axioms threshold_gap
#print axioms p3_nonflat
