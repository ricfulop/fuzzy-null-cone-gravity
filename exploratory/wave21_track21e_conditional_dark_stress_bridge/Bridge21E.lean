import Init

/-!
Track 21E, Task 1: the conditional dark-stress bridge as ordered-field algebra.
Pure `Init`, Lean 4.36.0. CONDITIONAL: the axioms B1-B3 are added, not derived;
nothing here earns derived Gate 5 credit.

All quantities are values at one instant t of an expanding FRW background, in an
arbitrary ordered field `F` (the reals are one model). "At every z" is the
pointwise statement quantified over an arbitrary index type of instants.

Premises, exactly (names as in the theorems):
* `hH : 0 < H`. Background premise (expanding FRW, the late-time domain of the
  data). It is not one of B1-B3, and it is needed (`dropExpansion`).
* B1: `hRho : 0 < rhoD` and `hEos : pD = wD * rhoD` (the definition of w_D).
  For the measurement theorem also additivity of the source,
  `hTot : rhoTot = rhoS + rhoD`, and of its time derivative, `hTotDot`.
* B2 (separately conserved variant):
  `hCons : rhoDot + 3 * H * (rhoD + pD) = 0` for the dark stress and
  `hSCons : rhoSDot + 3 * H * (rhoS + pS) = 0` for the standard components.
* B3: `hC : 0 < C`, `hS : 0 ≤ SDot`, `hLaw : rhoDot = -(C * SDot)`.
* Measurement (the analysis that produces "the measured w"):
  `hTmpl : rhoTmpl = rhoS`, the subtracted template equals the true standard
  density at t. This is the analytic consequence of B2 plus a correctly anchored
  template (uniqueness for rho' = -3H(1+w_S) rho); it is a premise here and is
  not certified. `hTmplCons`: the template is a separately conserved fluid with
  the standard pressure. `hFit`, `hFitDot`: the fitted dark density is total minus
  template. `hW : 3 * H * rhoFit * (1 + wFit) = -rhoFitDot` defines the measured w.
* CPL (measurement model M): w(a) = w0 + wa (1 - a) on 0 < a ≤ 1.

Every premise of `bridgeNonPhantom` is necessary: each `drop*` theorem gives a
rational point satisfying all other premises with 1 + w_D < 0.
`exchangeBreaksMeasurement` shows the template identity carried by B2 is
load-bearing: with an exchange law the template can miss the true matter and the
measured w is phantom while w_D = -1.
-/

open Std Lean.Grind

namespace Bridge21E

section OrderedField

variable {F : Type} [Field F] [LE F] [LT F] [LawfulOrderLT F] [IsLinearOrder F] [OrderedRing F]

private theorem posFactor {H rhoD : F} (hH : 0 < H) (hRho : 0 < rhoD) : 0 < 3 * H * rhoD := by
  have hThree : (0 : F) < 3 := by grind
  exact OrderedRing.mul_pos (OrderedRing.mul_pos hThree hH) hRho

/-- B1-B3 (with H > 0) give the null energy condition and 1 + w_D ≥ 0 at one instant. -/
theorem bridgeNonPhantom {H rhoD pD wD rhoDot C SDot : F}
    (hH : 0 < H)
    (hRho : 0 < rhoD)
    (hEos : pD = wD * rhoD)
    (hCons : rhoDot + 3 * H * (rhoD + pD) = 0)
    (hC : 0 < C)
    (hS : 0 ≤ SDot)
    (hLaw : rhoDot = -(C * SDot)) :
    0 ≤ rhoD + pD ∧ 0 ≤ 1 + wD := by
  have hThree : (0 : F) < 3 := by grind
  have h3H : 0 < 3 * H := OrderedRing.mul_pos hThree hH
  have hCS : 0 ≤ C * SDot := OrderedRing.mul_nonneg (Preorder.le_of_lt hC) hS
  have hEnth : 0 ≤ rhoD + pD := by
    apply LinearOrder.le_of_not_lt
    intro hNeg
    have hProd := OrderedRing.mul_neg_of_pos_of_neg h3H hNeg
    have hEq : 3 * H * (rhoD + pD) = C * SDot := by grind
    rw [hEq] at hProd
    exact (lt_iff_le_and_not_ge.mp hProd).2 hCS
  refine ⟨hEnth, ?_⟩
  apply LinearOrder.le_of_not_lt
  intro hNeg
  have hProd := OrderedRing.mul_neg_of_pos_of_neg hRho hNeg
  have hEq : rhoD * (1 + wD) = rhoD + pD := by grind
  rw [hEq] at hProd
  exact (lt_iff_le_and_not_ge.mp hProd).2 hEnth

/-- The same at every instant (every redshift of the domain). -/
theorem bridgeNonPhantomEverywhere {T : Type} (H rhoD pD wD rhoDot C SDot : T → F)
    (hH : ∀ t, 0 < H t)
    (hRho : ∀ t, 0 < rhoD t)
    (hEos : ∀ t, pD t = wD t * rhoD t)
    (hCons : ∀ t, rhoDot t + 3 * H t * (rhoD t + pD t) = 0)
    (hC : ∀ t, 0 < C t)
    (hS : ∀ t, 0 ≤ SDot t)
    (hLaw : ∀ t, rhoDot t = -(C t * SDot t)) :
    ∀ t, 0 ≤ 1 + wD t := fun t =>
  (bridgeNonPhantom (hH t) (hRho t) (hEos t) (hCons t) (hC t) (hS t) (hLaw t)).2

/-- Under the separately conserved B2 with a matched template, the measured w equals w_D. -/
theorem measuredEqualsDark
    {H rhoD pD wD rhoDot rhoS pS rhoSDot rhoTot rhoTotDot rhoTmpl rhoTmplDot rhoFit rhoFitDot wFit : F}
    (hH : 0 < H)
    (hRho : 0 < rhoD)
    (hEos : pD = wD * rhoD)
    (hTot : rhoTot = rhoS + rhoD)
    (hTotDot : rhoTotDot = rhoSDot + rhoDot)
    (hCons : rhoDot + 3 * H * (rhoD + pD) = 0)
    (hSCons : rhoSDot + 3 * H * (rhoS + pS) = 0)
    (hTmpl : rhoTmpl = rhoS)
    (hTmplCons : rhoTmplDot + 3 * H * (rhoTmpl + pS) = 0)
    (hFit : rhoFit = rhoTot - rhoTmpl)
    (hFitDot : rhoFitDot = rhoTotDot - rhoTmplDot)
    (hW : 3 * H * rhoFit * (1 + wFit) = -rhoFitDot) :
    wFit = wD := by
  have hX := posFactor hH hRho
  have key : (3 * H * rhoD) * (wFit - wD) = 0 := by
    subst hTmpl
    grind
  rcases LinearOrder.trichotomy (wFit - wD) 0 with hLt | hEq0 | hGt
  · have := OrderedRing.mul_neg_of_pos_of_neg hX hLt
    rw [key] at this
    exact absurd this (Preorder.lt_irrefl 0)
  · grind
  · have := OrderedRing.mul_pos hX hGt
    rw [key] at this
    exact absurd this (Preorder.lt_irrefl 0)

/-- B1-B3 plus the matched-template measurement: the measured w is non-phantom. -/
theorem measuredNonPhantom
    {H rhoD pD wD rhoDot C SDot rhoS pS rhoSDot rhoTot rhoTotDot rhoTmpl rhoTmplDot rhoFit rhoFitDot wFit : F}
    (hH : 0 < H) (hRho : 0 < rhoD) (hEos : pD = wD * rhoD)
    (hTot : rhoTot = rhoS + rhoD) (hTotDot : rhoTotDot = rhoSDot + rhoDot)
    (hCons : rhoDot + 3 * H * (rhoD + pD) = 0) (hSCons : rhoSDot + 3 * H * (rhoS + pS) = 0)
    (hC : 0 < C) (hS : 0 ≤ SDot) (hLaw : rhoDot = -(C * SDot))
    (hTmpl : rhoTmpl = rhoS) (hTmplCons : rhoTmplDot + 3 * H * (rhoTmpl + pS) = 0)
    (hFit : rhoFit = rhoTot - rhoTmpl) (hFitDot : rhoFitDot = rhoTotDot - rhoTmplDot)
    (hW : 3 * H * rhoFit * (1 + wFit) = -rhoFitDot) :
    0 ≤ 1 + wFit := by
  rw [measuredEqualsDark hH hRho hEos hTot hTotDot hCons hSCons hTmpl hTmplCons hFit hFitDot hW]
  exact (bridgeNonPhantom hH hRho hEos hCons hC hS hLaw).2

/-- CPL endpoint lemma (measurement model M) on 0 < a ≤ 1, the domain frozen in the prereg. -/
theorem cplNonPhantomIff (w0 wa : F) :
    (∀ a : F, 0 < a → a ≤ 1 → -1 ≤ w0 + wa * (1 - a)) ↔ (-1 ≤ w0 ∧ -1 ≤ w0 + wa) := by
  constructor
  · intro h
    have h1 : -1 ≤ w0 := by
      have := h 1 (by grind) (by grind)
      grind
    refine ⟨h1, ?_⟩
    apply LinearOrder.le_of_not_lt
    intro hNeg
    -- d = -1 - (w0 + wa) > 0, A = w0 + 1 ≥ 0, a = d / (A + 2 d) lies in (0, 1) and gives w(a) < -1.
    have hd : 0 < -1 - (w0 + wa) := by grind
    have hs : 0 < (w0 + 1) + 2 * (-1 - (w0 + wa)) := by grind
    have hInv : 0 < ((w0 + 1) + 2 * (-1 - (w0 + wa)))⁻¹ := Field.IsOrdered.inv_pos_iff.mpr hs
    have ha : 0 < (-1 - (w0 + wa)) * ((w0 + 1) + 2 * (-1 - (w0 + wa)))⁻¹ := OrderedRing.mul_pos hd hInv
    generalize hA : (-1 - (w0 + wa)) * ((w0 + 1) + 2 * (-1 - (w0 + wa)))⁻¹ = a at ha
    have hCancel : a * ((w0 + 1) + 2 * (-1 - (w0 + wa))) = -1 - (w0 + wa) := by
      rw [← hA, Semiring.mul_assoc, Field.inv_mul_cancel (Preorder.ne_of_gt hs), Semiring.mul_one]
    have hProd : 0 < a * (-1 - (w0 + wa)) := OrderedRing.mul_pos ha hd
    have haLe : a ≤ 1 := by
      apply LinearOrder.le_of_not_lt
      intro hBig
      have hPos : 0 < (a - 1) * ((w0 + 1) + 2 * (-1 - (w0 + wa))) :=
        OrderedRing.mul_pos (by grind) hs
      grind
    have := h a ha haLe
    grind
  · rintro ⟨h1, h2⟩ a ha haLe
    have hA : 0 ≤ a * (w0 + 1) := OrderedRing.mul_nonneg (Preorder.le_of_lt ha) (by grind)
    have hB : 0 ≤ (1 - a) * (w0 + wa + 1) := OrderedRing.mul_nonneg (by grind) (by grind)
    grind

/-- The same endpoint lemma on the closed interval 0 ≤ a ≤ 1 (including the a → 0 limit). -/
theorem cplNonPhantomIffClosed (w0 wa : F) :
    (∀ a : F, 0 ≤ a → a ≤ 1 → -1 ≤ w0 + wa * (1 - a)) ↔ (-1 ≤ w0 ∧ -1 ≤ w0 + wa) := by
  constructor
  · intro h
    have h1 := h 1 (by grind) (by grind)
    have h0 := h 0 (by grind) (by grind)
    grind
  · rintro ⟨h1, h2⟩ a ha haLe
    have hA : 0 ≤ a * (w0 + 1) := OrderedRing.mul_nonneg ha (by grind)
    have hB : 0 ≤ (1 - a) * (w0 + wa + 1) := OrderedRing.mul_nonneg (by grind) (by grind)
    grind

/-- B-Lambda (constant positive density, w = -1) satisfies B1-B3, with entropy production zero. -/
theorem lambdaImpliesBridge (H rhoL : F) (hRho : 0 < rhoL) :
    0 < rhoL ∧ -rhoL = (-1) * rhoL ∧ (0 : F) + 3 * H * (rhoL + -rhoL) = 0 ∧
    ∃ C SDot : F, 0 < C ∧ 0 ≤ SDot ∧ (0 : F) = -(C * SDot) := by
  refine ⟨hRho, by grind, by grind, 1, 0, by grind, by grind, by grind⟩

/-- At the Lambda point the bound is saturated: 1 + w = 0, so the strict version is false. -/
theorem lambdaSaturates : ∃ (rhoL : F), 0 < rhoL ∧ 1 + (-1 : F) = 0 :=
  ⟨1, by grind, by grind⟩

end OrderedField

/-! Necessity of every premise of `bridgeNonPhantom` (rational witnesses). -/

theorem dropExpansion : ∃ H rhoD pD wD rhoDot C SDot : Rat,
    H < 0 ∧ 0 < rhoD ∧ pD = wD * rhoD ∧ rhoDot + 3 * H * (rhoD + pD) = 0 ∧
    0 < C ∧ 0 ≤ SDot ∧ rhoDot = -(C * SDot) ∧ 1 + wD < 0 :=
  ⟨-1, 1, -2, -2, -3, 1, 3, by decide +kernel⟩

theorem dropDensity : ∃ H rhoD pD wD rhoDot C SDot : Rat,
    0 < H ∧ rhoD < 0 ∧ pD = wD * rhoD ∧ rhoDot + 3 * H * (rhoD + pD) = 0 ∧
    0 < C ∧ 0 ≤ SDot ∧ rhoDot = -(C * SDot) ∧ 1 + wD < 0 :=
  ⟨1, -1, 2, -2, -3, 1, 3, by decide +kernel⟩

theorem dropConservation : ∃ H rhoD pD wD rhoDot C SDot : Rat,
    0 < H ∧ 0 < rhoD ∧ pD = wD * rhoD ∧ rhoDot + 3 * H * (rhoD + pD) ≠ 0 ∧
    0 < C ∧ 0 ≤ SDot ∧ rhoDot = -(C * SDot) ∧ 1 + wD < 0 :=
  ⟨1, 1, -2, -2, 0, 1, 0, by decide +kernel⟩

theorem dropPositiveC : ∃ H rhoD pD wD rhoDot C SDot : Rat,
    0 < H ∧ 0 < rhoD ∧ pD = wD * rhoD ∧ rhoDot + 3 * H * (rhoD + pD) = 0 ∧
    C < 0 ∧ 0 ≤ SDot ∧ rhoDot = -(C * SDot) ∧ 1 + wD < 0 :=
  ⟨1, 1, -2, -2, 3, -1, 3, by decide +kernel⟩

theorem dropSecondLaw : ∃ H rhoD pD wD rhoDot C SDot : Rat,
    0 < H ∧ 0 < rhoD ∧ pD = wD * rhoD ∧ rhoDot + 3 * H * (rhoD + pD) = 0 ∧
    0 < C ∧ SDot < 0 ∧ rhoDot = -(C * SDot) ∧ 1 + wD < 0 :=
  ⟨1, 1, -2, -2, 3, 1, -3, by decide +kernel⟩

theorem dropConstitutiveLaw : ∃ H rhoD pD wD rhoDot C SDot : Rat,
    0 < H ∧ 0 < rhoD ∧ pD = wD * rhoD ∧ rhoDot + 3 * H * (rhoD + pD) = 0 ∧
    0 < C ∧ 0 ≤ SDot ∧ rhoDot ≠ -(C * SDot) ∧ 1 + wD < 0 :=
  ⟨1, 1, -2, -2, 3, 1, 0, by decide +kernel⟩

/-- Exchange instead of separate conservation: B1, B3 and total conservation hold, w_D = -1,
the template is a separately conserved fluid but misses the true standard density
(rhoS = 1/2 < rhoTmpl = 1), and the measured 1 + w is -1 (phantom). -/
theorem exchangeBreaksMeasurement : ∃ H rhoD pD wD rhoDot Q rhoS pS rhoSDot rhoTmpl rhoTmplDot
      rhoFit rhoFitDot wFit : Rat,
    0 < H ∧ 0 < rhoD ∧ pD = wD * rhoD ∧ 1 + wD = 0 ∧
    rhoDot + 3 * H * (rhoD + pD) = Q ∧ rhoSDot + 3 * H * (rhoS + pS) = -Q ∧ Q ≠ 0 ∧
    rhoTmpl ≠ rhoS ∧ rhoTmplDot + 3 * H * (rhoTmpl + pS) = 0 ∧
    rhoFit = (rhoS + rhoD) - rhoTmpl ∧ rhoFitDot = (rhoSDot + rhoDot) - rhoTmplDot ∧
    0 < rhoFit ∧ 3 * H * rhoFit * (1 + wFit) = -rhoFitDot ∧ 1 + wFit < 0 :=
  ⟨1, 1, -1, -1, -1, -1, 1/2, 0, -1/2, 1, -3, 1/2, 3/2, -2, by decide +kernel⟩

end Bridge21E

#print axioms Bridge21E.bridgeNonPhantom
#print axioms Bridge21E.bridgeNonPhantomEverywhere
#print axioms Bridge21E.measuredEqualsDark
#print axioms Bridge21E.measuredNonPhantom
#print axioms Bridge21E.cplNonPhantomIff
#print axioms Bridge21E.cplNonPhantomIffClosed
#print axioms Bridge21E.lambdaImpliesBridge
#print axioms Bridge21E.lambdaSaturates
#print axioms Bridge21E.dropExpansion
#print axioms Bridge21E.dropDensity
#print axioms Bridge21E.dropConservation
#print axioms Bridge21E.dropPositiveC
#print axioms Bridge21E.dropSecondLaw
#print axioms Bridge21E.dropConstitutiveLaw
#print axioms Bridge21E.exchangeBreaksMeasurement
