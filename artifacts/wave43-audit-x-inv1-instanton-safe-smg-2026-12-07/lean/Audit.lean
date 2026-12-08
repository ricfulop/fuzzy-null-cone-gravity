import Init

namespace IndependentAudit

-- b is signed 3B, ℓ is signed L. q and f count quark and lepton operators.
theorem chargeBudget (q f b ℓ : Int)
    (hq : -q ≤ b ∧ b ≤ q) (hf : -f ≤ ℓ ∧ ℓ ≤ f)
    (hb : b % 3 = 0) (hl : ℓ % 3 = 0)
    (hp : (q + f) % 2 = 0) (hc : (q + f - b - ℓ) % 2 = 0)
    (hn : ℓ ≠ 0) : 6 ≤ q + f := by omega

theorem lowDegree (q f b ℓ : Int)
    (hq : -q ≤ b ∧ b ≤ q) (hf : -f ≤ ℓ ∧ ℓ ≤ f)
    (hb : b % 3 = 0) (hl : ℓ % 3 = 0)
    (hp : (q + f) % 2 = 0) (hc : (q + f - b - ℓ) % 2 = 0)
    (hd : q + f ≤ 5) : ℓ = 0 := by omega

theorem exactBMinusL (q f b ℓ : Int)
    (hq : -q ≤ b ∧ b ≤ q) (hf : -f ≤ ℓ ∧ ℓ ≤ f)
    (hl : ℓ % 3 = 0) (hb : b = 3 * ℓ) (hn : ℓ ≠ 0) : 12 ≤ q + f := by omega

theorem sexticCharges : (2 * (-4) + 2 + 6 : Int) = 0 ∧
    (-2 - 1 : Int) = -3 ∧ (-1 - 2 : Int) = -3 ∧ (-3 : Int) ≠ 3 * (-3) := by decide

theorem dodecicCharges : (9 - 3 * 3 : Int) = 0 ∧
    (9 : Int) = 3 * 3 ∧ (3 : Int) % 3 = 0 := by decide

theorem forbiddenProton (ℓ b : Int) (h : b = 3 * ℓ)
    (t : ℓ % 3 = 0) : b ≠ 3 ∧ b ≠ -3 := by
  constructor <;> omega

theorem sharpNormArithmetic : (4 * 24 * (2 * 24 + 6 * 48)^2 : Nat) =
    1344^2 * 6 ∧ (1344^2 * 6 : Nat) ≤ 3300^2 := by decide

theorem gaussDimensions : (2^2 * (16 * 15 / 2) : Nat) = 480 ∧
    (2^3 * (24 * 23 / 2) : Nat) = 2208 ∧
    (2^4 * (32 * 31 / 2) : Nat) = 7936 ∧
    (2^5 * (40 * 39 / 2) : Nat) = 24960 := by decide

theorem loopFloor : (2 * (70 - 18) : Nat) * 25 = 26 * 100 := by decide

theorem normalizedGapArithmetic (k : Int) (h0 h1 s : Int)
    (h0Bound : h0 ≤ s) (h1Bound : s + 100 - k ≤ h1) :
    100 - k ≤ h1 - h0 := by omega

theorem signedGapAmendment (x : Int) (pos : 0 < x) :
    (3300 + 3293 * x) < (3300 + 3300 * x) := by omega

end IndependentAudit
