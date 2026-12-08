import Init

theorem condensate_period (twiceY p q : Int)
    (h₁ : twiceY = 143*p) (h₂ : twiceY = 195*q) :
    twiceY = 2145 * (11*q - 8*p) := by omega

theorem instanton_common_phase (x twiceY k j : Int)
    (hx : x = 10*k + 5*j) (hy : twiceY = 2145*j) :
    18*x - 10*twiceY = 20*(9*k - 1068*j) := by omega

theorem stationary_energy (a b w t : Int) (h : 18*b = 9*a+21*w+15*t) :
    6*(a-b+w+t) = 3*a-w+t := by omega

theorem stationary_hessian (a b w t : Int) (h : 18*b = 9*a+21*w+15*t) :
    81*a-324*b+441*w+225*t = 63*w-81*a-45*t := by omega

theorem positive_stationary_energy (a b w t : Int)
    (h : 18*b = 9*a+21*w+15*t) :
    0 < a-b+w+t ↔ w < 3*a+t := by omega

theorem strict_volume_window (a b w : Int) (h : 18*b = 9*a+21*w) :
    (0 < a-b+w ∧ 0 < 81*a-324*b+441*w) ↔ (9*a < 7*w ∧ w < 3*a) := by omega

theorem no_stationarity_without_casimir (a b w : Int)
    (ha : 0 < a) (hb : b ≤ 0) (hw : 0 < w) :
    -9*a+18*b-21*w < 0 := by omega

theorem corrected_exponent : (9 : Int)+6 = 15 := by decide
theorem joyce_resolved_betti : (12*1 : Nat) = 12 ∧ (7+12*3 : Nat) = 43 := by decide
theorem mixed_resolved_betti (j : Int) : (8+j)+(47-j)=55 := by omega
theorem unlifted_phase_count (b3 : Int) (h : 39 ≤ b3) : 37 ≤ b3-2 := by omega
theorem weyl_dimension : (3 : Nat)*(10+5+1) = 48 := by decide
theorem wilson_determinant : (1 : Int)*1*1*(-1)*(-1) = 1 := by decide
theorem wilson_centralizer : (3 : Nat)*3+2*2-1 = 12 := by decide
theorem dark_branch_cap : (43 : Nat)*4851*2500 = 7*693*(112351-4851) := by decide
theorem kk_plane_slope_twice : (9 : Nat)*11 = 99 := by decide
theorem species_plane_slope_twice : (7 : Nat)*11 = 77 := by decide
theorem pure_curvature_radius_power : (6 : Nat)*11/2 = 33 := by decide
theorem exact_cap_ricci : (2 : Int)*(10*(-3)+9) = -42 := by decide
theorem flux_radius_power : (7-1 : Nat)*11/2 = 33 := by decide
theorem cap_volume_slope_twice : (5 : Nat)*(11-2) = 45 := by decide
theorem cap_floor_to_species_slope : ((77-45) : Nat)/2 = 16 := by decide
theorem unit_volume_ew_cap_below_test_radius : (3414 : Nat) < 5000 := by decide
