import Init

/-- The predeclared signed azimuthal channels have positive m and m <= ell. -/
theorem mode_order :
    0 < (2 : Nat) ∧ 2 ≤ (2 : Nat) ∧
    0 < (1 : Nat) ∧ 1 ≤ (2 : Nat) ∧
    0 < (3 : Nat) ∧ 3 ≤ (3 : Nat) := by decide

/-- In units of 1/20, each successive window is half as wide. -/
theorem half_widths : (4 : Nat) = 2*2 ∧ (2 : Nat) = 2*1 := by decide

/-- c_g is 1/2, 1, or 2. In units of 1/4, the squares are 1, 4, 16. -/
theorem scan_squares : (1 : Nat)^2 = 1 ∧ (2 : Nat)^2 = 4 ∧ (4 : Nat)^2 = 16 := by decide

/-- The B=6 calibration probe is retained, its bare pair edge excluded. -/
theorem benchmark_budget : (6 : Nat) ≤ 12 ∧ (12 : Nat) < 13 ∧ (13 : Nat) ≤ 52 := by decide

/-- Minimum independent windows for threshold 27/10000 when the best rank is 1/(n+1). -/
theorem rank_floor : (27 : Nat)*370 < 10000 ∧ 10000 ≤ (27 : Nat)*371 := by decide

/-- Guard 1e-8 is larger than zero tolerance 1e-10 on their common scale. -/
theorem guard_order : (1 : Nat) < 100 := by decide

/-- The rounded GW250114 source-mass and spin bounds enclose the medians. -/
theorem posterior_order :
    (61804 : Nat) < 62867 ∧ (62867 : Nat) < 63916 ∧
    (666398 : Nat) < 678739 ∧ (678739 : Nat) < 689664 := by decide

#print axioms posterior_order
#print axioms mode_order
#print axioms half_widths
#print axioms scan_squares
#print axioms benchmark_budget
#print axioms rank_floor
#print axioms guard_order
