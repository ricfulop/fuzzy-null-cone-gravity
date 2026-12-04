/-
  Wave 18 Track 18E: finite certificates for the Sigma_P -> Kerr wall bridge.
  Pure Init, Lean 4.36.0. No sorry, no native_decide.

  Covered:
  * cost gaps of Paper II's occupation-cost operator for every integer k >= 1, j >= 2
    (spin-2: omega >= 3; scalar: omega >= 7/2; hence pair cost >= 13/2), stated over Int
    after multiplying by 2k > 0;
  * a compact-kernel support lemma: the box-coarse-grained dissipative density of any finite
    list of poles above the budget B vanishes at every nu with nu + h <= B;
  * the Lorentzian tail bound eps w (E - nu)^2 <= eps w ((nu - E)^2 + eps^2) (cross-multiplied);
  * the Cayley map facts used for the template: Re Z = 0 gives |1 - Z|^2 = |1 + Z|^2
    (lossless wall), passivity |1 - Z|^2 <= |1 + Z|^2 iff Re Z >= 0, the classical port
    Z = 1 gives R = 0, a unimodular wall with barrier gain b > 1 has |L|^2 > 1, and the
    Ohmic gain window ((b-1)/(b+1), (b+1)/(b-1)) excludes gamma = 0 for every b > 1.

  Not covered: the Feshbach identity for infinite-dimensional H, limits, Wigner symbols,
  the Kerr exterior, the superradiance theorem b > 1 (taken as a hypothesis), numerics.
-/

namespace Track18E

/-! ## 1. Cost gaps -/

/-- Spin-2 cost omega_{k,j} = k + (j-1)(j+2)/(2k) >= 3, multiplied by 2k > 0. -/
theorem cost_gap_graviton (k j : Int) (hk : 1 ≤ k) (hj : 2 ≤ j) :
    6 * k ≤ 2 * k * k + (j - 1) * (j + 2) := by
  have h1 : 0 ≤ (k - 1) * (k - 2) := by
    rcases Int.lt_or_le k 2 with h | h
    · have : k = 1 := by omega
      subst this; decide
    · exact Int.mul_nonneg (by omega) (by omega)
  have h2 : 4 ≤ (j - 1) * (j + 2) := by
    have a : 1 ≤ j - 1 := by omega
    have b : 4 ≤ j + 2 := by omega
    have := Int.mul_le_mul a b (by decide) (by omega)
    omega
  have e : 2 * k * k + (j - 1) * (j + 2) - 6 * k = 2 * ((k - 1) * (k - 2)) + ((j - 1) * (j + 2) - 4) := by
    grind
  omega

/-- Scalar cost omega^(0)_{k,j} = k + j(j+1)/(2k) >= 7/2, multiplied by 2k > 0. -/
theorem cost_gap_scalar (k j : Int) (hk : 1 ≤ k) (hj : 2 ≤ j) :
    7 * k ≤ 2 * k * k + j * (j + 1) := by
  have h1 : 0 ≤ (2 * k - 3) * (k - 2) := by
    rcases Int.lt_or_le k 2 with h | h
    · have : k = 1 := by omega
      subst this; decide
    · exact Int.mul_nonneg (by omega) (by omega)
  have h2 : 6 ≤ j * (j + 1) := by
    have := Int.mul_le_mul hj (show (3 : Int) ≤ j + 1 by omega) (by decide) (by omega)
    omega
  have e : 2 * k * k + j * (j + 1) - 7 * k = (2 * k - 3) * (k - 2) + (j * (j + 1) - 6) := by
    grind
  omega

/-- The lowest two-particle cost: 7/2 + 3 = 13/2 (over Rat). -/
theorem pair_threshold (a b : Rat) (ha : 7 / 2 ≤ a) (hb : 3 ≤ b) : 13 / 2 ≤ a + b := by
  grind

/-! ## 2. Compact-kernel support lemma -/

/-- Box-coarse-grained density (up to the positive factor pi/(2h)): sum of weights of the
    poles E with nu - h <= E <= nu + h. -/
def boxSum (h nu : Rat) : List (Rat × Rat) → Rat
  | [] => 0
  | (w, E) :: rest => (if nu - h ≤ E ∧ E ≤ nu + h then w else 0) + boxSum h nu rest

theorem boxSum_zero_below_support (B h nu : Rat) (hnu : nu + h ≤ B) :
    ∀ l : List (Rat × Rat), (∀ p ∈ l, B < p.2) → boxSum h nu l = 0 := by
  intro l
  induction l with
  | nil => intro _; rfl
  | cons p rest ih =>
    intro hall
    obtain ⟨w, E⟩ := p
    have hE : B < E := hall (w, E) (List.mem_cons_self ..)
    have hrest : ∀ q ∈ rest, B < q.2 := fun q hq => hall q (List.mem_cons_of_mem _ hq)
    have hnot : ¬ (nu - h ≤ E ∧ E ≤ nu + h) := by
      intro hc
      have : E ≤ nu + h := hc.2
      grind
    simp only [boxSum]
    rw [ite_eq_right_iff.mpr (fun hc => absurd hc hnot), ih hrest]
    grind

/-! ## 3. Lorentzian tail bound -/

theorem lorentz_tail (eps w nu E : Rat) (he : 0 ≤ eps) (hw : 0 ≤ w) :
    eps * w * ((E - nu) * (E - nu)) ≤ eps * w * ((nu - E) * (nu - E) + eps * eps) := by
  have h0 : 0 ≤ eps * w := Rat.mul_nonneg he hw
  have h1 : 0 ≤ eps * w * (eps * eps) := Rat.mul_nonneg h0 (Rat.mul_nonneg he he)
  have e : eps * w * ((nu - E) * (nu - E) + eps * eps)
      = eps * w * ((E - nu) * (E - nu)) + eps * w * (eps * eps) := by grind
  grind

/-! ## 4. Cayley map facts (complex numbers as pairs of rationals) -/

/-- |x + i y|^2 -/
def nsq (x y : Rat) : Rat := x * x + y * y

/-- Passivity: |1 - Z|^2 <= |1 + Z|^2  iff  Re Z >= 0, with Z = x + i y. -/
theorem passive_iff (x y : Rat) : nsq (1 - x) (-y) ≤ nsq (1 + x) y ↔ 0 ≤ x := by
  unfold nsq
  constructor <;> intro h <;> grind

/-- A purely reactive impedance Z = i X (Re Z = 0) is lossless: |1 - Z|^2 = |1 + Z|^2. -/
theorem lossless_wall (X : Rat) : nsq (1 - 0) (-X) = nsq (1 + 0) X := by
  unfold nsq; grind

/-- The classical ingoing port Z = 1 gives a zero numerator 1 - Z, hence R = 0 and L = 0. -/
theorem classical_null : nsq (1 - 1) (-(0 : Rat)) = 0 := by
  unfold nsq; decide +kernel

/-- Unimodular wall (|R_w|^2 = 1) and barrier gain b > 1 give |L|^2 = b^2 |R_w|^2 > 1. -/
theorem gain_screen_fails (b rw2 : Rat) (hb : 1 < b) (hr : rw2 = 1) : 1 < b * b * rw2 := by
  subst hr
  have h : 1 * 1 < b * b := by
    have := Rat.mul_lt_mul_of_pos_left hb (show (0 : Rat) < b by grind)
    grind
  grind

/-- For b > 1 the lower Ohmic window edge gmin = (b-1)/(b+1) (cross-multiplied) is positive,
    so gamma = 0 lies outside the open stability window (gmin, 1/gmin). -/
theorem ohmic_window_excludes_zero (b gmin : Rat) (hb : 1 < b) (hg : gmin * (b + 1) = b - 1) :
    0 < gmin := by
  have hpos : 0 < b + 1 := by grind
  apply Classical.byContradiction
  intro hneg
  have h : gmin ≤ 0 := by grind
  have : gmin * (b + 1) ≤ 0 * (b + 1) :=
    Rat.mul_le_mul_of_nonneg_right h (by grind)
  grind

end Track18E

#print axioms Track18E.cost_gap_graviton
#print axioms Track18E.cost_gap_scalar
#print axioms Track18E.pair_threshold
#print axioms Track18E.boxSum_zero_below_support
#print axioms Track18E.lorentz_tail
#print axioms Track18E.passive_iff
#print axioms Track18E.lossless_wall
#print axioms Track18E.classical_null
#print axioms Track18E.gain_screen_fails
#print axioms Track18E.ohmic_window_excludes_zero
