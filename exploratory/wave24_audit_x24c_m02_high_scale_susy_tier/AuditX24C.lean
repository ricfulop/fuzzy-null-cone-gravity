/-
Wave 24 Audit X24C: exact arithmetic behind the audit (Lean 4.36.0, pure Init, decide only).

What this file covers, and nothing more:
  1. One-loop beta coefficients x 30: MSSM minus SM equals the sum of the superpartner and
     second-Higgs-doublet contributions, species by species.
  2. Spin(10) adjoint Dynkin-index sums x 5 per SM factor: the 45 is universal (8, 8, 8); the
     32 broken generators (XY, X'Y', U3, W_R) carry (8, 6, 5); their relative vectors
     v = (b1 - b2, b3 - b2) with b = -3T.
  3. BHOP charges x = 3(B - L) and 6Y on one Spin(10) 16: Tr x = Tr x^3 = 0, Tr (6Y) x = 48,
     x congruent to colour triality mod 3 (the Z3 remnant is the colour centre).
  4. The two 22B Farkas certificates for the gauge-matching system
         sum_c v_c ell_c - sum_s w_s x_s = t      (ell_c >= 0, |x_s| <= 288/125),
     with t inside the frozen box (t1 in [-13197/250, -5977/125], t2 in [10931/1000, 583/40]):
       (i)  no superpartner splits: y = (1, 2) has y.v >= 0 on every class, y.t < 0;
       (ii) any splits in the window: y' = (-1, 2/5) kills the Higgs-triplet direction and gives
            ell_XY >= 107431/18000 > 3.87 (the supply bound 2 x 1.92856 is a float input and is
            NOT proved here; neither is anything about logarithms).
  5. The m7 BBCL type-1 cohomology pattern on (P1)^4 for the three bundle classes of the
     renormalizable RPV couplings (Bott: no entry -1, exactly one entry <= -2), and the
     Koszul twist by N* = O(-2,-2,-2,-2) has an entry -1 (all cohomology vanishes).
It does not prove any physics: species content, the window, t, and the supply bound are inputs.
-/

namespace AuditX24C

/-! ## 1. Beta coefficients (units of 1/30), entries (b1, b2, b3), GUT-normalized U(1). -/

def bMSSM : List Int := [198, 30, -90]     -- (33/5, 1, -3) x 30
def bSM   : List Int := [123, -95, -210]   -- (41/10, -19/6, -7) x 30

def vadd (a b : List Int) : List Int := List.zipWith (· + ·) a b
def vsub (a b : List Int) : List Int := List.zipWith (· - ·) a b
def vscale (k : Int) (a : List Int) : List Int := a.map (k * ·)
def vsum (vs : List (List Int)) : List Int := vs.foldl vadd [0, 0, 0]

-- complex scalars (1/3) T, Weyl fermions (2/3) T, x 30
def sQ  : List Int := [1, 15, 10]
def sU  : List Int := [8, 0, 5]
def sD  : List Int := [2, 0, 5]
def sL  : List Int := [3, 5, 0]
def sE  : List Int := [6, 0, 0]
def gluino   : List Int := [0, 0, 60]
def wino     : List Int := [0, 40, 0]
def higgsinos : List Int := [12, 20, 0]
def heavyH   : List Int := [3, 5, 0]

def family : List Int := vsum [sQ, sU, sD, sL, sE]

theorem family_universal : family = [20, 20, 20] := by decide

theorem beta_difference_is_species_sum :
    vsub bMSSM bSM = vsum [vscale 3 family, gluino, wino, higgsinos, heavyH] := by decide

theorem beta_difference_value : vsub bMSSM bSM = [75, 125, 120] := by decide

/-- relative vector x 30: (b1 - b2, b3 - b2) -/
def rel (a : List Int) : Int × Int := (a[0]! - a[1]!, a[2]! - a[1]!)

theorem species_relative :
    [rel sQ, rel sU, rel sD, rel sL, rel sE, rel gluino, rel wino, rel higgsinos, rel heavyH]
      = [(-14, -5), (8, 5), (2, 5), (-2, -5), (6, 0), (0, 60), (-40, -40), (-8, -20), (-2, -5)] := by
  decide

/-! ## 2. Spin(10) adjoint index sums (units of 1/5), (T1, T2, T3). -/

def tXY  : List Int := [25, 15, 10]   -- (3,2)_{-5/6} + c.c.
def tXpYp : List Int := [1, 15, 10]   -- (3,2)_{1/6} + c.c.
def tU3  : List Int := [8, 0, 5]      -- (3,1)_{2/3} + c.c.
def tWR  : List Int := [6, 0, 0]      -- (1,1)_{1} + c.c.
def tGl  : List Int := [0, 0, 15]     -- (8,1)_0
def tW   : List Int := [0, 10, 0]     -- (1,3)_0

theorem adjoint_universal : vsum [tXY, tXpYp, tU3, tWR, tGl, tW] = [40, 40, 40] := by decide

theorem broken_part : vsum [tXY, tXpYp, tU3, tWR] = [40, 30, 25] := by decide

theorem broken_T1_fifths : [tXY[0]!, tXpYp[0]!, tU3[0]!, tWR[0]!] = [25, 1, 8, 6] := by decide

/-- v = (b1 - b2, b3 - b2) with b = -3T, in units of 1/5 -/
def vClass (t : List Int) : Int × Int := (-3 * (t[0]! - t[1]!), -3 * (t[2]! - t[1]!))

theorem class_vectors :
    [vClass tXY, vClass tXpYp, vClass tU3, vClass tWR] = [(-30, 15), (42, 15), (-24, -15), (-18, 0)] := by
  decide

/-! ## 3. BHOP charges on one 16 (Q, u, d, L, e, N) with multiplicities. -/

def dims : List Int := [6, 3, 3, 2, 1, 1]
def xBL  : List Int := [1, -1, -1, -3, 3, 3]      -- x = 3(B - L)
def y6   : List Int := [1, -4, 2, -3, 6, 0]       -- 6Y
def triality : List Int := [1, 2, 2, 0, 0, 0]

def tr (w : List Int) : Int := (List.zipWith (· * ·) dims w).foldl (· + ·) 0

theorem trace_x : tr xBL = 0 := by decide
theorem trace_x_cubed : tr (xBL.map (fun q => q * q * q)) = 0 := by decide
theorem trace_y6_x : tr (List.zipWith (· * ·) y6 xBL) = 48 := by decide
theorem trace_y6 : tr y6 = 0 := by decide
theorem triality_congruence :
    (List.zipWith (fun a b => (a - b) % 3) xBL triality) = [0, 0, 0, 0, 0, 0] := by decide

/-! ## 4. Farkas certificates for the 22B gauge-matching system (units of 1/1000 for t). -/

-- relative vectors x 10 for the Higgs triplet pair, and x 1 for XY
def vTrip10 : Int × Int := (2, 5)
def vXY : Int × Int := (-6, 3)
def dot (a b : Int × Int) : Int := a.1 * b.1 + a.2 * b.2

-- box corners x 1000
def t1lo : Int := -52788
def t1hi : Int := -47816
def t2lo : Int := 10931
def t2hi : Int := 14575

theorem box_rationals : t1lo * 250 = -13197 * 1000 ∧ t1hi * 125 = -5977 * 1000 ∧
    t2hi * 40 = 583 * 1000 := by decide

-- (i) no splits: y = (1, 2)
def yNo : Int × Int := (1, 2)
theorem nosplit_rays : dot yNo vTrip10 = 12 ∧ dot yNo vXY = 0 := by decide
/-- y . t is increasing in t1 and t2, so its maximum over the box is at (t1hi, t2hi). -/
theorem nosplit_max_negative : yNo.1 * t1hi + yNo.2 * t2hi = -18666 ∧ yNo.1 > 0 ∧ yNo.2 > 0 := by decide

/-- The no-split system over Rat: XY and two Higgs-triplet classes (v = (1/5, 1/2) each),
    no species terms, t in the box.  It has no solution with nonnegative lengths. -/
theorem nosplit_infeasible (lXY lTu lTd t1 t2 : Rat)
    (_hXY : 0 ≤ lXY) (hTu : 0 ≤ lTu) (hTd : 0 ≤ lTd)
    (h1 : t1 ≤ -5977/125) (h2 : t2 ≤ 583/40)
    (e1 : -6 * lXY + (1/5) * lTu + (1/5) * lTd = t1)
    (e2 : 3 * lXY + (1/2) * lTu + (1/2) * lTd = t2) : False := by
  grind

-- (ii) splits allowed: y5 = 5 y' = (-5, 2)
def y5 : Int × Int := (-5, 2)
def wRel30 : List (Int × Int) :=
  [(-14, -5), (8, 5), (2, 5), (-2, -5), (6, 0), (0, 60), (-40, -40), (-8, -20), (-2, -5)]
def mult : List Int := [3, 3, 3, 3, 3, 1, 1, 1, 1]   -- three families of sfermions

theorem y5_species : wRel30.map (dot y5) = [60, -30, 0, 0, -30, 120, 120, 0, 0] := by decide
theorem y5_triplet_and_XY : dot y5 vTrip10 = 0 ∧ dot y5 vXY = 36 := by decide

def absSum : Int :=
  (List.zipWith (fun (m : Int) (w : Int × Int) => m * ((dot y5 w).natAbs : Int)) mult wRel30).foldl (· + ·) 0

theorem abs_sum_600 : absSum = 600 := by decide

/-- y5 . t minimized over the box at (t1hi, t2lo), x 1000 -/
theorem y5_t_min : y5.1 * t1hi + y5.2 * t2lo = 260942 := by decide

/-- split term: absSum x xmax / 30, x 1000, with xmax = 288/125 = 2.304 >= ln 10 -/
theorem split_term : absSum * 2304 = 46080 * 30 := by decide

/-- ell_XY >= (260942 - 46080) / 36000 = 107431/18000 -/
theorem farkas_bound : (260942 - 46080) * 18000 = 107431 * 36000 := by decide

theorem farkas_beats_supply : 260942 - 46080 > 387 * 360 := by decide
theorem farkas_beats_D6_cap : 260942 - 46080 > 445 * 360 := by decide

/-- The split system over Rat.  Family-summed sfermion log-ratios sQ..sE (|.| <= 3 xmax) and
    gl, wi, hi, hH (|.| <= xmax), xmax = 288/125; any nonnegative triplet lengths; t1, t2 in
    the box.  Then ell_XY >= 107431/18000 = 5.968... -/
theorem split_lower_bound (lXY lTu lTd t1 t2 sQ sU sD sL sE gl wi hi hH : Rat)
    (h1 : t1 ≤ -5977/125) (h2 : 10931/1000 ≤ t2)
    (bQ : -864/125 ≤ sQ ∧ sQ ≤ 864/125) (bU : -864/125 ≤ sU ∧ sU ≤ 864/125)
    (_bD : -864/125 ≤ sD ∧ sD ≤ 864/125) (_bL : -864/125 ≤ sL ∧ sL ≤ 864/125)
    (bE : -864/125 ≤ sE ∧ sE ≤ 864/125)
    (bg : -288/125 ≤ gl ∧ gl ≤ 288/125) (bw : -288/125 ≤ wi ∧ wi ≤ 288/125)
    (_bh : -288/125 ≤ hi ∧ hi ≤ 288/125) (_bH : -288/125 ≤ hH ∧ hH ≤ 288/125)
    (e1 : -6 * lXY + (1/5) * lTu + (1/5) * lTd
          - ((-7/15) * sQ + (4/15) * sU + (1/15) * sD + (-1/15) * sL + (1/5) * sE
             + 0 * gl + (-4/3) * wi + (-4/15) * hi + (-1/15) * hH) = t1)
    (e2 : 3 * lXY + (1/2) * lTu + (1/2) * lTd
          - ((-1/6) * sQ + (1/6) * sU + (1/6) * sD + (-1/6) * sL + 0 * sE
             + 2 * gl + (-4/3) * wi + (-2/3) * hi + (-1/6) * hH) = t2) :
    107431/18000 ≤ lXY := by
  grind

/-! ## 5. m7 BBCL type-1 pattern on (P1)^4 (Bott: H^q(O(k)) = 0 unless no k_i = -1;
      then q = #{k_i <= -2}). -/

def bottOk (k : List Int) : Bool := k.all (· != -1)
def bottQ (k : List Int) : Nat := (k.filter (· ≤ -2)).length

def m7Classes : List (List Int) := [[0, 1, 1, -2], [0, 1, -2, 1], [0, -2, 1, 1]]
def twistN (k : List Int) : List Int := k.map (· - 2)

theorem m7_H1_nonzero_pattern : m7Classes.all (fun k => bottOk k && bottQ k == 1) = true := by decide
theorem m7_koszul_twist_vanishes : m7Classes.all (fun k => !bottOk (twistN k)) = true := by decide

end AuditX24C
