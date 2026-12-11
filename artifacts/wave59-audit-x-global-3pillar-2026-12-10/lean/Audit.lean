namespace Audit

theorem window_nested (floor inner outer m : Nat) (hf : floor ≤ m) (hi : m ≤ inner) (ho : inner ≤ outer) :
    floor ≤ m ∧ m ≤ outer := ⟨hf, Nat.le_trans hi ho⟩

theorem window_gap (a b m : Nat) (h : b < a) (hm : a ≤ m) :
    ¬ m ≤ b := fun upper => Nat.not_lt_of_ge (Nat.le_trans hm upper) h

theorem wall_intersection (p : Bool) :
    (p && false) = false := by cases p <;> rfl

theorem wall_relaxation (p : Bool) :
    (p && true) = p := by cases p <;> rfl

theorem desert_cut (mu mr smg : Nat) (h : smg ≤ mu) (d : mu ≤ mr) :
    smg ≤ mr := Nat.le_trans h d

theorem rectangular_volume (a b : Nat) (ha : 0 < a) (hb : 0 < b) :
    0 < a*b := Nat.mul_pos ha hb

theorem threshold_gauge (a b : Nat) (h : a < b) :
    a + 1 < b + 1 := Nat.succ_lt_succ h

theorem portal_increment (h j : Nat) (hj : 0 < j) :
    h < h+j := Nat.lt_add_of_pos_right hj

theorem odd_scalar_pair (odd : Bool) :
    !!odd = odd := by cases odd <;> rfl

theorem even_scalar_insertion (d : Nat) :
    d + (2+0) = d+2 := rfl

theorem conjugate_charge (p n : Nat) :
    p+n = n+p := Nat.add_comm p n

theorem charge_trace_closed (a b : Int) (ha : a = 0) (hb : b = 0) :
    a+b = 0 := by rw [ha, hb] <;> rfl

theorem str_count_rearranged (v s w : Nat) :
    (2*v+s)+2*w = s+(2*v+2*w) := by rw [Nat.add_comm (2*v) s, Nat.add_assoc]

theorem mass_moment_pair (boson fermion : Nat) (h : boson = fermion) :
    boson*boson = fermion*fermion := by rw [h]

theorem unequal_mass_pair (boson fermion : Nat) (h : boson < fermion) :
    boson ≠ fermion := Nat.ne_of_lt h

theorem two_moment_counterexample (scale : Nat) :
    (scale*1+scale*4 = scale*2+scale*3) ∧ (scale*17 = scale*13+scale*4) :=
  ⟨(Nat.mul_add scale 1 4).symm.trans (Nat.mul_add scale 2 3), Nat.mul_add scale 13 4⟩

theorem rescaling_rate (k : Nat) :
    k*0 = 0 := Nat.mul_zero k

theorem detect_rate_order (x y e : Nat) (h : x ≤ y) :
    e*x ≤ e*y := Nat.mul_le_mul_left e h

theorem tighter_error_larger_order (lo hi signal : Nat) (h : lo < hi) (hs : 0 < signal) :
    lo*signal < hi*signal := Nat.mul_lt_mul_of_pos_right h hs

theorem both_experiments_required (x y : Bool) (h : (x && y) = true) :
    x = true ∧ y = true := by cases x <;> cases y <;> cases h <;> exact ⟨rfl, rfl⟩

theorem forecast_without_data (commissioned : Bool) :
    (false && commissioned) = false := rfl

theorem shape_sign_monotone (x y : Nat) (h : x ≤ y) :
    5+6*x ≤ 5+6*y := Nat.add_le_add_left (Nat.mul_le_mul_left 6 h) 5

theorem sample_count_transitive (m n N : Nat) (h : m ≤ n) (hn : n ≤ N) :
    m ≤ N := Nat.le_trans h hn

theorem exact_window_difference (width low high : Nat) (h : high = low+width) :
    width+low = high := (Nat.add_comm width low).trans h.symm

end Audit
