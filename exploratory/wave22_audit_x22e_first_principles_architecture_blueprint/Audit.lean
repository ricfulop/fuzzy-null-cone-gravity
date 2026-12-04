/-
Audit X22E: exact arithmetic checked in pure Init (Lean 4.36.0).
Scope: integer identities only. Nothing here proves physics, convergence or a vacuum.
  * rubric scores of 22E's top six and of the audit re-grades (frozen weights 4,4,3,5,2,4)
  * synthetic extrema 75 and -62
  * Modal cost totals (cents and micro-dollars)
  * dP5 SO(8) D3 capacity 48 + 16 n2 - 16 n2^2 - 8 on n2 in {-1,0,1,2}; D5^3 = 20, c2.D5 = 68, chi(O7) = 88
  * tetra-quadric bundle sums: c1 = 0 and c2(TX) - c2(V) = (0,16,4,12)
  * BHOP single-exchange unity mass bracket 64.44 < m < 64.46 TeV
  * flipped SU(5) anomaly sums and k_Y = 5/3
  * split gluino detector stability: tau >= 200 ns for M_S >= 1e8 GeV and m_gluino <= 2.2 TeV
-/

def score (c1 c2 c3 c4 c5 l4 : Int) (compact : Bool) (cpu modal handle strikes : Int) : Int :=
  4*c1 + 4*c2 + 3*c3 + 5*c4 + 2*c5 + 4*l4 + (if compact then 3 else 0) + cpu + modal
    + 2*handle - 4*strikes

-- grades: obstructed -3, open 0, plausible 1, demonstrated 2, native 3
theorem top6_22e :
    [score 0 1 0 1 0 0 true 2 1 1 0,      -- CICY-GS
     score 1 1 0 0 0 0 true 2 2 1 0,      -- asymmetric-Het
     score 1 1 0 0 0 0 true 2 1 1 0,      -- IIB-dP5-global
     score 1 1 0 0 0 0 true 1 1 0 0,      -- IIB-dP0-global
     score 0 1 1 0 0 0 true 1 1 0 0,      -- PS-Het-smooth
     score 1 1 0 0 0 0 true 1 0 0 0]      -- SS-super-no-scale
      = [17, 17, 16, 13, 12, 12] := by decide

theorem synthetic_extrema :
    score 3 3 3 3 3 3 true 2 2 1 0 = 75 ∧ score (-3) (-3) (-3) (-3) (-3) 0 false 0 0 0 2 = -62 := by
  decide

theorem audit_regrades :
    score 0 1 0 1 0 0 true 2 1 0 0 = 15 ∧          -- CICY-GS without the new-handle bonus
    score 0 1 0 (-3) 0 0 true 2 1 0 1 = -9 ∧       -- CICY-GS if 22B M1/M3 are confirmed
    score (-3) 1 0 0 0 0 true 2 2 1 0 = 1 ∧        -- asymmetric-Het, C1 obstructed
    score 0 1 0 0 0 0 true 2 2 1 0 = 13 ∧          -- asymmetric-Het, C1 open
    score 0 1 0 1 0 0 true 2 2 1 0 = 18 := by      -- Het-orbifold-Z4R, conservative grades
  decide

-- Modal: 16 x 7.85 + 16 x 5.06 + 8 x 38.15 dollars, in cents.
theorem modal_total_cents : 16*785 + 16*506 + 8*3815 = 51176 := by decide

-- HET job before contingency in micro-dollars: 64 core-h x 47160 + 256 GiB-h x 7992.
-- Times 1.55 and 16 jobs: 125.5919616 dollars (22E rounds per job, then multiplies: 125.60).
theorem het_cost_exact : 64*47160 + 256*7992 = 5064192 ∧ 5064192*155*16 = 12559196160 := by decide

theorem dp5_capacity :
    ([-1, 0, 1, 2] : List Int).map (fun n2 => 48 + 16*n2 - 16*n2*n2 - 8) = [8, 40, 40, 8] := by decide

theorem dp5_intersections :
    (8*4 - 4 - 4 - 4 : Int) = 20 ∧ (2*10*4 - 3*1*4 : Int) = 68 ∧ (20 + 68 : Int) = 88 := by decide

-- 1404.2767 Eq. (4.20) line bundles; c2(TX) = (24,24,24,24) and c2(V) = (24,8,20,12) (Eq. 4.11).
theorem tetra_c1_c2 :
    ([(-1:Int), -1, 0, 1, 1].foldl (· + ·) 0, [(0:Int), -3, 1, 1, 1].foldl (· + ·) 0,
     [(0:Int), 2, -1, 0, -1].foldl (· + ·) 0, [(1:Int), 2, 0, -2, -1].foldl (· + ·) 0) = (0, 0, 0, 0) ∧
    ([24, 24, 24, 24].zipWith (· - ·) [24, 8, 20, 12] : List Int) = [0, 16, 4, 12] := by decide

-- m^2 x 9.1e-25 = 9 TeV^2 x 4.2e-22 at unity ratio; bracket m between 64.44 and 64.46 TeV.
theorem bhop_unity_bracket : 6444^2 * 91 < 3780000000 ∧ 3780000000 < 6446^2 * 91 := by decide

-- Flipped SU(5) x U(1)_X family: 10_1 + 5bar_-3 + 1_5.
theorem flipped_anomalies :
    (3*1 + 1*(-3) : Int) = 0 ∧ (10*1 + 5*(-3) + 1*5 : Int) = 0 ∧
    (10*1 + 5*(-27) + 125 : Int) = 0 ∧ (120 + 5) * 3 = 5 * 75 := by decide

-- tau[ns] = 4e9 (M_S/1e9)^4 (1000/m_g)^5; at M_S = 1e8 and m_g = 2200 GeV: 4e5 * 1000^5 / 2200^5 > 200.
theorem gluino_detector_stable : 200 * 2200^5 < 400000 * 1000^5 := by decide

#print axioms top6_22e
#print axioms synthetic_extrema
#print axioms audit_regrades
#print axioms modal_total_cents
#print axioms het_cost_exact
#print axioms dp5_capacity
#print axioms dp5_intersections
#print axioms tetra_c1_c2
#print axioms bhop_unity_bracket
#print axioms flipped_anomalies
#print axioms gluino_detector_stable
