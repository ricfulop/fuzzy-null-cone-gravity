import Init

theorem saturated_component (m h : Int) (hm : m ≠ 0) (hb : m * h = 0) :
    h = 0 :=
  (Int.mul_eq_zero.mp hb).resolve_left hm

theorem saturated_bulk (m h0 h1 h2 h3 : Int) (hm : m ≠ 0)
    (b0 : m * h0 = 0) (b1 : m * h1 = 0)
    (b2 : m * h2 = 0) (b3 : m * h3 = 0) :
    h0 = 0 ∧ h1 = 0 ∧ h2 = 0 ∧ h3 = 0 :=
  ⟨saturated_component m h0 hm b0, saturated_component m h1 hm b1,
   saturated_component m h2 hm b2, saturated_component m h3 hm b3⟩

theorem required_ns_flux_veto (m h : Int) (hm : m ≠ 0) (hh : h ≠ 0)
    (hb : m * h = 0) : False :=
  hh (saturated_component m h hm hb)

theorem axion_bound (n r f : Nat) (hn : n = 52) (hr : r ≤ 15) (hf : f ≤ 1) :
    36 ≤ n - r - f := by omega

theorem axion_bound_second (r f : Nat) (hr : r ≤ 13) (hf : f ≤ 1) :
    38 ≤ 52 - r - f := by omega

theorem mansha_bulk : ((16 : Int) - 48 + 8 + 2 * 4 = -16)
    ∧ (8 + 2 + 2 + 2 + 2 : Int) = 16
    ∧ (4 + 4 + 4 + 4 : Int) = 16
    ∧ (2 + 6 + 4 + 4 : Int) = 16 := by decide

theorem forste_bulk : ((-32 : Int) - 32 + 4 * 12 = -16)
    ∧ (6 + 2 - 8 - 8 + 12 + 12 : Int) = 16
    ∧ (8 + 24 - 8 - 8 : Int) = 16
    ∧ (4 + 2 + 2 + 4 + 4 : Int) = 16 := by decide

theorem printed_shape_mansha :
    ((8 : Int) * 4 * 3 - 6 * 8 - 12 * 4 - 8 * 3 = -24)
    ∧ ((-2 : Int) * 4 + 2 * 3 = -2) := by decide

theorem calibrated_shape_mansha :
    ((8 : Int) * 4 * 4 - 6 * 8 - 12 * 4 - 8 * 4 = 0)
    ∧ ((-2 : Int) * 4 + 2 * 4 = 0) := by decide

theorem forste_conflicting_calibration (ab ac bc : Int)
    (hab : ab < 16) (hac : 0 < ac) (hbc : 0 < bc) :
    -16 - 4 * ac - 4 * bc + ab < 0 := by omega

theorem p3_instanton_index (d : Nat) (hd : 0 < d) :
    2 * d * d ≠ 0 := by
  exact Nat.ne_of_gt (Nat.mul_pos (Nat.mul_pos (by decide) hd) hd)

theorem d3_residual_control :
    (864 - 12 * 6 : Int) = 24 * 33
    ∧ (1056 - 12 * 2 : Int) = 24 * 43
    ∧ (942 - 6 * 5 : Int) = 24 * 38
    ∧ (1086 - 6 * 5 : Int) = 24 * 44
    ∧ (966 - 6 * 5 : Int) = 24 * 39 := by decide

#print axioms saturated_component
#print axioms saturated_bulk
#print axioms required_ns_flux_veto
#print axioms axion_bound
#print axioms axion_bound_second
#print axioms mansha_bulk
#print axioms forste_bulk
#print axioms printed_shape_mansha
#print axioms calibrated_shape_mansha
#print axioms forste_conflicting_calibration
#print axioms p3_instanton_index
#print axioms d3_residual_control
