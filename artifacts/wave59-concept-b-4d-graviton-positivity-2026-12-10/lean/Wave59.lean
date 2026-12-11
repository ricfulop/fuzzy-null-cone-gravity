/- Natural and Boolean arithmetic for exact certificate fragments. -/
namespace Wave59

theorem dualScale (w a b : Nat) (h : a ≤ b) : w * a ≤ w * b := by
  exact Nat.mul_le_mul_left w h

theorem dualAdd (a b c d : Nat) (h₁ : a ≤ b) (h₂ : c ≤ d) : a + c ≤ b + d := by
  exact Nat.add_le_add h₁ h₂

theorem dualTwoColumns (v w a b c d : Nat) (h₁ : a ≤ b) (h₂ : c ≤ d) :
    v * a + w * c ≤ v * b + w * d := by
  exact dualAdd _ _ _ _ (dualScale _ _ _ h₁) (dualScale _ _ _ h₂)

theorem dualStrictOffset (a b k : Nat) (h : a < b) : a + k < b + k := by
  exact Nat.add_lt_add_right h k

theorem dualPrimalObjective (obj slack : Nat) : obj ≤ obj + slack := by
  exact Nat.le_add_right obj slack

theorem dualAggregateSlack (a b : Nat) (ha : 0 < a) : 0 < a + b := by
  exact Nat.add_pos_left ha b

theorem smearPositive (p q : Nat) (hp : 0 < p) (hq : 0 < q) :
    0 < p * q := by
  exact Nat.mul_pos hp hq

theorem smearEndpointZero (q k : Nat) : (q * k) * 0 = 0 := by
  rfl

theorem smearCubicPositive (p : Nat) (h : 0 < p) : 0 < p * p * p := by
  exact Nat.mul_pos (Nat.mul_pos h h) h

theorem smearWeightedSum (p q r : Nat) (h : 0 < p * q) : r < r + p * q := by
  exact Nat.lt_add_of_pos_right h

theorem smearPowerOrdering (p q : Nat) (hp : p ≤ q) : p * p ≤ q * q := by
  exact Nat.mul_le_mul hp hp

theorem smearPoleCancel (x y : Nat) : x * (y + 1) = x * y + x := by
  rfl

theorem spinCasimirMonotone (j k : Nat) (h : j ≤ k) :
    j * (j + 1) ≤ k * (k + 1) := by
  exact Nat.mul_le_mul h (Nat.add_le_add_right h 1)

theorem spinResolutionMonotone (j k : Nat) (h : j < k) : 2*j < 2*k := by
  exact Nat.mul_lt_mul_of_pos_left h (Nat.succ_pos 1)

theorem impactThresholdScaled (m j n : Nat) (h : 2*j ≤ m) : n*(2*j) ≤ n*m := by
  exact Nat.mul_le_mul_left n h

theorem spinSameHelicityNull (j : Nat) (h : 6 ≤ j) :
    6*j ≤ j*j := by
  exact Nat.mul_le_mul_right j h

theorem spinShiftLower (j : Nat) : j ≤ j + 4 := by
  exact Nat.le_add_right j 4

theorem spinGapMoment (m g w : Nat) (h : g ≤ m) : g*(m*w) ≤ m*(m*w) := by
  exact Nat.mul_le_mul_right (m*w) h

theorem intervalNonempty (l x u : Nat) (hl : l ≤ x) (hu : x ≤ u) : l ≤ u := by
  exact Nat.le_trans hl hu

theorem intervalUnique (l x u : Nat) (hl : l ≤ x) (hu : x ≤ u) (h : u = l) : x = l := by
  exact Nat.le_antisymm (h ▸ hu) hl

theorem intervalTranslate (l x u k : Nat) (hl : l ≤ x) (hu : x ≤ u) :
    l + k ≤ x + k ∧ x + k ≤ u + k := by
  exact ⟨Nat.add_le_add_right hl k, Nat.add_le_add_right hu k⟩

theorem intervalIntersect (l x u a b : Nat) (hl : l ≤ x) (hu : x ≤ u)
    (ha : a ≤ l) (hb : u ≤ b) : a ≤ x ∧ x ≤ b := by
  exact ⟨Nat.le_trans ha hl, Nat.le_trans hu hb⟩

theorem intervalAbsForward (p q : Nat) :
    p - q ≤ p + q ∧ q - p ≤ p + q := by
  exact ⟨Nat.le_trans (Nat.sub_le p q) (Nat.le_add_right p q),
         Nat.le_trans (Nat.sub_le q p) (Nat.le_add_left q p)⟩

def certified (m s c : Bool) : Bool := m && (s && c)

theorem verifyMass (m s c : Bool) (h : certified m s c = true) : m = true := by
  cases m with
  | false => cases h
  | true => rfl

theorem verifySpin (m s c : Bool) (h : certified m s c = true) : s = true := by
  cases m <;> cases s
  · cases h
  · rfl
  · cases h
  · rfl

theorem verifyCrossing (m s c : Bool) (h : certified m s c = true) : c = true := by
  cases m <;> cases s <;> cases c <;> first | rfl | cases h

theorem verifyFailClosed (m s : Bool) : certified m s false = false := by
  cases m <;> cases s <;> rfl

end Wave59
