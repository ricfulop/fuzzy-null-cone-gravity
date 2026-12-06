import Init

-- Natural-number cross multiplications, with CPU time in tenths of a second
-- for the ledger. These identities assume the numerical inputs shown here.

theorem sphere_su3_coeff : 9 * (3 * (3^2 - 1)) * 32 = 9 * (64 * 12) := by decide
theorem transverse_su3_coeff : 64 * (3 * 56 + 5 * 20) * 35 = 536 * 20 * 56 := by decide
theorem transverse_su4_coeff :
    64 * (3 * 56 * 110 + 5 * 20 * 110 + 7 * 20 * 56) * 385 = 7464 * 20 * 56 * 110 := by decide
def fermionDimension (n : Nat) := 16 * (n^2 - 1)
theorem fermion_dims : fermionDimension 3 = 128 ∧ fermionDimension 4 = 240 ∧ fermionDimension 5 = 384 := by decide

theorem safety_target : 4 * 4 * 125 = 4 * 100 * 5 := by decide
-- Rounded binding inputs: 2*50165.264*1.178637/3600 core-hours.
def projectedNum := 2 * 50165264 * 1178637
def projectedDen := 1000 * 1000000 * 3600
theorem projection_rounding : 32845 * projectedDen ≤ 1000 * projectedNum ∧
    1000 * projectedNum < 32855 * projectedDen := by decide
theorem frozen_stop : 2436 * projectedDen < 100 * projectedNum := by decide

def stage1a := 578 + 559 + 17000 + 17001 + 1999 + 2805 + 2860 + 329 + 21
def stage1b := 27 + 1647 + 2238 + 2795 + 4128 + 17011 + 17012 + 15979
  + 17024 + 17016 + 15981 + 3349 + 2804 + 2779 + 1644 + 1196 + 1092 + 1 + 1
theorem ledger_within_cap : stage1a < 54000 ∧ stage1b < 144000 ∧
    stage1a + stage1b + 4 < 1080000 := by decide
theorem available_rounding :
    24355 * 36 < 1044000 - stage1a - stage1b - 4 ∧
    1044000 - stage1a - stage1b - 4 < 24365 * 36 := by decide

#print axioms sphere_su3_coeff
#print axioms transverse_su3_coeff
#print axioms transverse_su4_coeff
#print axioms fermion_dims
#print axioms safety_target
#print axioms projection_rounding
#print axioms frozen_stop
#print axioms ledger_within_cap
#print axioms available_rounding
