import Init

open Std Lean.Grind

namespace Sign21F

variable {F : Type} [Field F] [LE F] [LT F] [LawfulOrderLT F]
  [IsLinearOrder F] [OrderedRing F]

theorem effectiveSignIff {hubble density slope onePlusW : F}
    (hH : 0 < hubble) (hDensity : 0 < density)
    (balance : (3 * hubble * density) * onePlusW = -slope) :
    0 ≤ onePlusW ↔ slope ≤ 0 := by
  have hThree : (0 : F) < 3 := by grind
  have hScale : 0 < 3 * hubble * density :=
    OrderedRing.mul_pos (OrderedRing.mul_pos hThree hH) hDensity
  constructor
  · intro hW
    have hProduct := OrderedRing.mul_nonneg (Preorder.le_of_lt hScale) hW
    rw [balance] at hProduct
    exact OrderedAdd.neg_nonneg_iff.mp hProduct
  · intro hSlope
    apply LinearOrder.le_of_not_lt
    intro hW
    have hProduct := OrderedRing.mul_neg_of_pos_of_neg hScale hW
    rw [balance] at hProduct
    have hOpposite := OrderedAdd.neg_nonneg_iff.mpr hSlope
    exact (lt_iff_le_and_not_ge.mp hProduct).2 hOpposite

theorem entropyBridgeSign {hubble density slope onePlusW coeff entropySlope : F}
    (hH : 0 < hubble) (hDensity : 0 < density)
    (balance : (3 * hubble * density) * onePlusW = -slope)
    (hCoeff : 0 < coeff) (hEntropy : 0 ≤ entropySlope)
    (bridge : slope = -(coeff * entropySlope)) : 0 ≤ onePlusW := by
  apply (effectiveSignIff hH hDensity balance).2
  rw [bridge]
  exact OrderedAdd.neg_le_iff.mpr
    (by simpa [AddCommGroup.neg_zero] using OrderedRing.mul_nonneg (Preorder.le_of_lt hCoeff) hEntropy)

theorem exchangeSignIff {hubble density exchange physicalOnePlusW effectiveOnePlusW : F}
    (hH : 0 < hubble) (hDensity : 0 < density)
    (shift : (3 * hubble * density) * effectiveOnePlusW =
      (3 * hubble * density) * physicalOnePlusW - exchange) :
    0 ≤ effectiveOnePlusW ↔ exchange ≤ (3 * hubble * density) * physicalOnePlusW := by
  have balance : (3 * hubble * density) * effectiveOnePlusW =
      -(exchange - (3 * hubble * density) * physicalOnePlusW) := by grind
  rw [effectiveSignIff hH hDensity balance]
  grind

-- x = a⁻³, in density units with total density 4*x+4 and total pressure -4.
-- Both dark densities are positive, and total and dark enthalpies have the stated signs.
theorem sameGeometryWitness {x : F} (hx : 0 < x) (hxUpper : x < 4) :
    3*x + (4+x) = 5*x + (4-x) ∧ 0 < 4+x ∧ 0 < 4-x ∧
    0 < (4*x+4)-4 ∧ 0 < (4+x)-4 ∧ (4-x)-4 < 0 := by
  grind

end Sign21F

#print axioms Sign21F.effectiveSignIff
#print axioms Sign21F.entropyBridgeSign
#print axioms Sign21F.exchangeSignIff
#print axioms Sign21F.sameGeometryWitness
