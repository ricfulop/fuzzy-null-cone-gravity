import Init

theorem five_adic (m : Int) (h : 5 ∣ 12 * m * m) : 5 ∣ m := by
  have hm : (12 * m * m) % 5 = 0 := Int.emod_eq_zero_of_dvd h
  rw [Int.mul_emod (12 * m) m, Int.mul_emod 12 m] at hm
  have bounds : 0 ≤ m % 5 ∧ m % 5 < 5 :=
    ⟨Int.emod_nonneg m (by decide), Int.emod_lt_of_pos m (by decide)⟩
  have cases : m % 5 = 0 ∨ m % 5 = 1 ∨ m % 5 = 2 ∨ m % 5 = 3 ∨ m % 5 = 4 := by omega
  rcases cases with r | r | r | r | r
  · exact Int.dvd_of_emod_eq_zero r
  · rw [r] at hm
    contradiction
  · rw [r] at hm
    contradiction
  · rw [r] at hm
    contradiction
  · rw [r] at hm
    contradiction

theorem integral_D3_identity (twiceUX m d3 : Int)
    (h : 10 * d3 = 225 - 5 * twiceUX - 12 * m * m) : 5 ∣ m := by
  apply five_adic
  refine ⟨45 - twiceUX - 2 * d3, ?_⟩
  omega

theorem kmw_m5_tadpole : (225 : Int) - 75 - 12 * 5 * 5 = -150 := by decide

#print axioms five_adic
#print axioms integral_D3_identity
#print axioms kmw_m5_tadpole
