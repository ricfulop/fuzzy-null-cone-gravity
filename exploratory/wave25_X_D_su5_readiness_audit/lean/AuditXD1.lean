/-
  Pure-Init Lean 4.36.0 formalization for Wave 25 X-D1:
  Exact IKKT dimension/Ward arithmetic, dense-vs-N cubic scaling separation,
  block-budget structural infeasibility, qualification boundaries, variance cap,
  and the exact SNR boundary flip under the 24I worst-case variance envelope.

  Strictly pure Init (zero Mathlib, zero native_decide, zero sorry, zero warnings).
-/

namespace Wave25XD1

def fermionDim (n : Nat) : Nat := 16 * (n * n - 1)
def wardTarget (n : Nat) : Nat := 18 * (n * n - 1)

theorem dim_n2 : fermionDim 2 = 48 := rfl
theorem dim_n3 : fermionDim 3 = 128 := rfl
theorem dim_n4 : fermionDim 4 = 240 := rfl
theorem dim_n5 : fermionDim 5 = 384 := rfl
theorem dim_n6 : fermionDim 6 = 560 := rfl

theorem ward_n2 : wardTarget 2 = 54 := rfl
theorem ward_n3 : wardTarget 3 = 144 := rfl
theorem ward_n4 : wardTarget 4 = 270 := rfl
theorem ward_n5 : wardTarget 5 = 432 := rfl
theorem ward_n6 : wardTarget 6 = 630 := rfl

/-- Exact rational comparison (5/4)^3 < (384/240)^3 = (8/5)^3, i.e. 125/64 < 512/125. -/
theorem n_cubic_underestimates_d_cubic : 125 * 125 < 64 * 512 := by decide

/-- Exact block-qualification predicate in scaled integer arithmetic:
    B = max(50, ceil(20 * tau_num / 100)), here checked at integer-hundredths tau_h = 100 * tau:
    n_post >= 8 * max 50 ((20 * tau_h + 99) / 100). -/
def blockQualifies (nPost tauH : Nat) : Prop :=
  8 * Nat.max 50 ((20 * tauH + 99) / 100) ≤ nPost

/-- Structural infeasibility of the dense 14-30 pilot setting (n_post = 363 < 400). -/
theorem dense_14_30_infeasible_all_tau (tauH : Nat) : ¬ blockQualifies 363 tauH := by
  unfold blockQualifies
  have h50 : 50 ≤ Nat.max 50 ((20 * tauH + 99) / 100) := Nat.le_max_left _ _
  omega

/-- Any qualifying n_post must satisfy both n_post >= 400 and 160 * tau <= n_post
    (expressed in hundredths: 16 * tauH <= 10 * nPost + 8 * 0 ... exact: 8 * (20 * tauH) <= 100 * nPost). -/
theorem qualifies_implies_tau_bound (nPost tauH : Nat) (hq : blockQualifies nPost tauH) :
    400 ≤ nPost ∧ 160 * tauH ≤ 100 * nPost := by
  unfold blockQualifies at hq
  have h50 : 50 ≤ Nat.max 50 ((20 * tauH + 99) / 100) := Nat.le_max_left _ _
  have hr : (20 * tauH + 99) / 100 ≤ Nat.max 50 ((20 * tauH + 99) / 100) := Nat.le_max_right _ _
  have h400 : 400 ≤ nPost := by omega
  have hdiv : (20 * tauH + 99) / 100 * 8 ≤ nPost := by omega
  -- Note (20*tauH + 99) / 100 * 100 >= 20*tauH since (a + 99) / 100 * 100 >= a
  have hq_nat : 20 * tauH ≤ 100 * ((20 * tauH + 99) / 100) := by
    have hmod := Nat.div_add_mod (20 * tauH + 99) 100
    have hrem : (20 * tauH + 99) % 100 < 100 := Nat.mod_lt _ (by decide)
    omega
  constructor
  · exact h400
  · omega

/-- List-based sample second-moment bound for bounded phase observables |x_i| <= K:
    sum of squares over any finite sample list xs is at most length * K^2. -/
def listSumSq : List Int → Int
  | [] => 0
  | x :: xs => x * x + listSumSq xs

theorem listSumSq_le_len_mul_sq (K : Int) :
    ∀ (xs : List Int), (∀ x ∈ xs, x * x ≤ K * K) →
      listSumSq xs ≤ (xs.length : Int) * (K * K)
  | [], _ => by simp [listSumSq]
  | x :: xs, hx => by
      have hx0 : x * x ≤ K * K := hx x List.mem_cons_self
      have hxs : ∀ y ∈ xs, y * y ≤ K * K := fun y hy => hx y (List.mem_cons_of_mem x hy)
      have ih := listSumSq_le_len_mul_sq K xs hxs
      have hlen : ((x :: xs).length : Int) = (xs.length : Int) + 1 := by
        simp [List.length_cons]
      have hmul : ((xs.length : Int) + 1) * (K * K) = (xs.length : Int) * (K * K) + K * K := by
        rw [Int.add_mul, Int.one_mul]
      simp only [listSumSq]
      rw [hlen, hmul]
      omega

/-- Exact SNR >= 5 flips to SNR < 5 at the dense-cubic 20-min pilot (n_post = 1326,
    tau_SU4 = 5.808201, phi5 = 0.392013) when replacing assumed sd = 0.75101
    with 24I's own unit-modulus worst-case variance 1 - phi5^2.
    Using scaled integers (phi5 = 392013 / 10^6, sd = 75101 / 10^5, tau = 5808201 / 10^6):
    SNR^2 >= 25  <==>  n_post * phi5^2 >= 50 * tau * sd^2,
    over common denominator 10^16: 50 * 5808201 * 75101^2 <= 1326 * 392013^2 * 10000. -/
theorem dense_20min_assumed_sd_clears_snr5 :
    50 * 5808201 * (75101 * 75101) ≤ 1326 * (392013 * 392013) * 10000 := by decide

theorem dense_20min_sdmax_fails_snr5 :
    1326 * (392013 * 392013) * 1000000 <
      50 * 5808201 * (1000000 * 1000000 - 392013 * 392013) := by decide

/-- Under the recommended 40-min single setting (n_post = 3253), SNR >= 5 HOLDS
    even under the worst-case unit-modulus variance 1 - phi5^2. -/
theorem dense_40min_sdmax_clears_snr5 :
    50 * 5808201 * (1000000 * 1000000 - 392013 * 392013) ≤
      3253 * (392013 * 392013) * 1000000 := by decide

#print axioms dim_n5
#print axioms n_cubic_underestimates_d_cubic
#print axioms dense_14_30_infeasible_all_tau
#print axioms qualifies_implies_tau_bound
#print axioms listSumSq_le_len_mul_sq
#print axioms dense_20min_assumed_sd_clears_snr5
#print axioms dense_20min_sdmax_fails_snr5
#print axioms dense_40min_sdmax_clears_snr5

end Wave25XD1
