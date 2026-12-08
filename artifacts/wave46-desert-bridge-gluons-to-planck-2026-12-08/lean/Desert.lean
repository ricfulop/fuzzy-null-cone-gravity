set_option warningAsError true

def colorNumerator (n : Nat) : Int := -21 + 2 * (n : Int)

theorem strictColorCap (n : Nat) : colorNumerator n < 0 ↔ n ≤ 10 := by
  unfold colorNumerator
  omega

theorem colorNeighbors : colorNumerator 10 = -1 ∧ colorNumerator 11 = 1 := by
  decide

theorem oneLoopSMCoefficients :
    (2 : Rat) / 3 * 6 + (1 : Rat) / 3 * (3 / 10) = 41 / 10 ∧
    -(11 : Rat) * 2 / 3 + (2 : Rat) / 3 * 6 + 1 / 6 = -19 / 6 ∧
    -(11 : Rat) * 3 / 3 + (2 : Rat) / 3 * 6 = -7 := by
  decide +kernel

theorem oneLoopNoPole (inverseAtUpper linearDrop inverseAtLower : Rat)
    (h : inverseAtUpper = inverseAtLower - linearDrop)
    (headroom : linearDrop < inverseAtLower) :
    0 < inverseAtUpper := by
  grind

theorem positiveThreshold (portal self : Rat) (hp : 0 < portal) (hs : 0 < self) :
    0 < portal * portal / self := by
  have hp2 := Rat.mul_pos hp hp
  have hi := Rat.inv_pos.mpr hs
  rw [Rat.div_def]
  exact Rat.mul_pos hp2 hi

theorem weightAccounting :
    (4 + 3 * 48 + 12 * 12 : Nat) = 292 ∧
    (1 + 3 * (2 * 3) : Nat) = 19 ∧
    (184 + 3 * 48 + 12 * 21 : Nat) = 580 := by
  decide

theorem speciesWithExtraMatter (massSquared base added budget : Nat)
    (h : massSquared * (base + added) < budget) :
    massSquared * base < budget := by
  rw [Nat.mul_add] at h
  omega

theorem speciesSquaredCeiling (c1 c2 m1 m2 K : Rat)
    (h1 : c1 * m1 = K) (h2 : c2 * m2 = K) (hc : c1 ≤ c2)
    (hm : 0 < m2) (hp : 0 < c1) : m2 ≤ m1 := by
  have h := Rat.mul_le_mul_of_nonneg_right hc (Rat.le_of_lt hm)
  rw [h2, ← h1] at h
  exact Rat.le_of_mul_le_mul_left h hp

theorem protonFourthPower (m a : Rat) (ha : 0 < a)
    (h : (12 : Rat) / 5 < m * m * m * m / a) :
    (12 : Rat) / 5 * a < m * m * m * m := by
  exact (Rat.lt_div_iff ha).mp h

theorem protonReferenceMassBracket :
    ((124 : Rat) / 100)^4 < 12 / 5 ∧ 12 / 5 < ((125 : Rat) / 100)^4 := by
  decide +kernel

theorem majoranaTriality : ¬ ((3 : Int) ∣ (2 : Int)) ∧ ¬ ((3 : Int) ∣ (-2 : Int)) := by
  omega

theorem protonTriality : ¬ ((3 : Int) ∣ (1 : Int)) ∧ ¬ ((3 : Int) ∣ (-1 : Int)) := by
  omega
