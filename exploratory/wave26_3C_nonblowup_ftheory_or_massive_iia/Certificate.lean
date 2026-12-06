namespace Wave26Track3C

theorem positive_mul_cancel {a b c : Int} (ha : 0 < a) (h : a*b = a*c) : b = c :=
  Int.eq_of_mul_eq_mul_left (by omega) h

theorem positive_square_injective {a b : Int} (ha : 0 < a) (hb : 0 < b)
    (h : a*a = b*b) : a = b := by
  rcases Int.lt_trichotomy a b with hl | he | hg
  · have h₁ := Int.mul_lt_mul_of_pos_right hl ha
    have h₂ := Int.mul_lt_mul_of_pos_left hl hb
    exact False.elim (by omega)
  · exact he
  · have h₁ := Int.mul_lt_mul_of_pos_right hg hb
    have h₂ := Int.mul_lt_mul_of_pos_left hg ha
    exact False.elim (by omega)

theorem strict_shape_lock {a b c d e f : Int}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (h₁ : c*d = a*b) (h₂ : b*c = a*d) (h₃ : e*a = f*c) :
    c = a ∧ d = b ∧ f = e := by
  have hh : (b*d)*(c*c) = (b*d)*(a*a) := calc
    (b*d)*(c*c) = (c*d)*(b*c) := by ac_rfl
    _ = (a*b)*(a*d) := by rw [h₁, h₂]
    _ = (b*d)*(a*a) := by ac_rfl
  have hca := positive_square_injective hc ha
    (positive_mul_cancel (Int.mul_pos hb hd) hh)
  have hdb : d = b := positive_mul_cancel ha (by simpa [hca] using h₁)
  have hfe : f = e := positive_mul_cancel ha
    (by simpa [hca, Int.mul_comm] using h₃.symm)
  exact ⟨hca, hdb, hfe⟩

theorem massive_source_coefficient (t m : Int) :
    -32*t - 30*m + 2*t = 3*(-10*(t+m)) := by omega

theorem massive_source_strict (t m : Int) (hm : 0 < m) :
    -10*(t+m*m) < -10*t := by
  have hp := Int.mul_pos hm hm
  omega

theorem massless_bbb_ceiling (x : Int) (h : 0 ≤ 6 - 6*x) : x ≤ 1 := by omega

theorem no_bbb_above_ceiling (x : Int) (h : 4 ≤ x) : 6-6*x ≤ -18 := by omega

theorem rank_one_nonflat {s k b v : Int}
    (hs : 0 < s) (hk : 0 < k) (hb : 0 < b) (hv : 0 < v) :
    0 < s*k*b*v := Int.mul_pos (Int.mul_pos (Int.mul_pos hs hk) hb) hv

theorem bundle_flat_section (n a : Int) : (3-n)*(n*a-n*a) = 0 := by
  rw [Int.sub_self, Int.mul_zero]

theorem gamma0_fibration_below_effective_bound (a d : Int)
    (ha : 1 ≤ a) (hd : 2 ≤ d) :
    4*(4-d) < (2*a+3)*d := by
  have h : 0 ≤ (2*a-2)*d := Int.mul_nonneg (by omega) (by omega)
  rw [Int.sub_mul, Int.mul_assoc] at h
  rw [Int.add_mul, Int.mul_assoc]
  omega

theorem shifted_charge_integral (chi square pairing wit eightQ : Int)
    (h : pairing-square = 2*wit)
    (u : eightQ = 4*(pairing-square)-240*chi) :
    eightQ = 8*(wit-30*chi) := by omega

theorem benchmark_bbb : 6 - 6*(4 : Int) = -18 := by decide
theorem benchmark_rank_one : (4 : Nat)*1 = 4 ∧ 3*2 = 6 ∧ 2*3 = 6 := by decide
theorem benchmark_cohomology_domains : 6*84 = (504 : Nat) ∧ 6*4 = 24 := by decide
theorem benchmark_arithmetic_genus : -(1 : Int)*(-2) = 2 := by decide
theorem benchmark_prime_tower : [1760-312*2-13, 1760-312*3-13, 1760-312*4-13] =
    ([1123,811,499] : List Nat) := by decide
theorem benchmark_dgkt_variation : (16 : Nat)^2 = 256 := by decide
theorem benchmark_classical_scaling :
    (3 : Int)+3*2 = 9 ∧ 0+3*3 = 9 ∧ 1+3*2 = 7 := by decide

end Wave26Track3C
