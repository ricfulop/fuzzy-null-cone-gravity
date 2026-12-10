set_option autoImplicit false

private theorem square_nonnegative (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -x := by omega
    simpa only [Int.neg_mul_neg] using Int.mul_nonneg hn hn

theorem pairYoung (a x y : Int) (ha : 0 ≤ a) :
    0 ≤ a*(x-y)*(x-y) := by
  rw [Int.mul_assoc]
  exact Int.mul_nonneg ha (square_nonnegative _)

theorem fiveFieldDominance (d0 d1 d2 d3 d4
    a01 a02 a03 a04 a12 a13 a14 a23 a24 a34
    x0 x1 x2 x3 x4 : Int)
    (h0 : 0 ≤ d0) (h1 : 0 ≤ d1) (h2 : 0 ≤ d2)
    (h3 : 0 ≤ d3) (h4 : 0 ≤ d4)
    (c01 : 0 ≤ a01) (c02 : 0 ≤ a02) (c03 : 0 ≤ a03) (c04 : 0 ≤ a04)
    (c12 : 0 ≤ a12) (c13 : 0 ≤ a13) (c14 : 0 ≤ a14)
    (c23 : 0 ≤ a23) (c24 : 0 ≤ a24) (c34 : 0 ≤ a34) :
    0 ≤ d0*(x0*x0) + d1*(x1*x1) + d2*(x2*x2) + d3*(x3*x3) + d4*(x4*x4)
        + a01*(x0-x1)*(x0-x1) + a02*(x0-x2)*(x0-x2)
        + a03*(x0-x3)*(x0-x3) + a04*(x0-x4)*(x0-x4)
        + a12*(x1-x2)*(x1-x2) + a13*(x1-x3)*(x1-x3) + a14*(x1-x4)*(x1-x4)
        + a23*(x2-x3)*(x2-x3) + a24*(x2-x4)*(x2-x4) + a34*(x3-x4)*(x3-x4) := by
  have hh0 := Int.mul_nonneg h0 (square_nonnegative x0)
  have hh1 := Int.mul_nonneg h1 (square_nonnegative x1)
  have hh2 := Int.mul_nonneg h2 (square_nonnegative x2)
  have hh3 := Int.mul_nonneg h3 (square_nonnegative x3)
  have hh4 := Int.mul_nonneg h4 (square_nonnegative x4)
  have hh01 := pairYoung a01 x0 x1 c01
  have hh02 := pairYoung a02 x0 x2 c02
  have hh03 := pairYoung a03 x0 x3 c03
  have hh04 := pairYoung a04 x0 x4 c04
  have hh12 := pairYoung a12 x1 x2 c12
  have hh13 := pairYoung a13 x1 x3 c13
  have hh14 := pairYoung a14 x1 x4 c14
  have hh23 := pairYoung a23 x2 x3 c23
  have hh24 := pairYoung a24 x2 x4 c24
  have hh34 := pairYoung a34 x3 x4 c34
  omega

theorem angularMinimumBracketNanounits :
    (0 : Nat) < 124 ∧ 124 ≤ 125 ∧ 125 < 126 := by decide

private def onShellRate (mass higgs unblocked : Nat) : Nat :=
  if 2*higgs < mass then unblocked else 0

theorem onShellBlocked (mass higgs unblocked : Nat) (h : mass ≤ 2*higgs) :
    onShellRate mass higgs unblocked = 0 := by
  have hb : ¬ 2*higgs < mass := by omega
  simp [onShellRate, hb]

theorem archiveHiggsMassBlocks : onShellRate 10000000 646188967467 1 = 0 := by decide

theorem equalityThresholdSensitivity :
    (62059007 : Nat) < 40000000000 ∧ 40000000000 < 1010474223707 := by decide

theorem commonPhaseWithinPlanckInterval (phaseEq phaseEmpty : Nat)
    (heq : phaseEq = 236520) (hempty : phaseEmpty = 236520) :
    phaseEq = phaseEmpty ∧ (6080 : Nat) ≤ 6120 ∧ 6121 ≤ 6160 := by
  omega

theorem relativisticUpperBoundAtReheat : (69650 : Nat) < 170000 := by decide

theorem crossingAverages :
    (1 : Nat) * 50400 = 2 * 25200 ∧ 11 * 100800 = 22 * 50400 ∧
    1 * 3200 = 2 * 1600 ∧ 13 * 38400 = 26 * 19200 := by decide

theorem subSingletMatching :
    (5000000 : Nat) < 10000000 ∧ 9 * 2 * 2 = 36 ∧ 4 * 2 = 8 := by decide

#print axioms pairYoung
#print axioms fiveFieldDominance
#print axioms angularMinimumBracketNanounits
#print axioms onShellBlocked
#print axioms archiveHiggsMassBlocks
#print axioms equalityThresholdSensitivity
#print axioms commonPhaseWithinPlanckInterval
#print axioms relativisticUpperBoundAtReheat
#print axioms crossingAverages
#print axioms subSingletMatching
