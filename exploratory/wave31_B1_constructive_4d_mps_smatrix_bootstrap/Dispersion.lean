/- Rational identities and order certificates after clearing positive denominators. -/

theorem d1Blend (x y : Int) : 4 + 3*x - 3*y = (1 + 3*x) + 3*(1-y) := by
  omega

theorem d3Blend (x y : Int) : 4 - 3*x - y = (1-y) + 3*(1-x) := by
  omega

theorem d3BlendPositive (x y : Int) (hx : x ≤ 1) (hy : y < 1) :
    0 < (1-y) + 3*(1-x) := by
  omega

theorem betaMoment : (3 : Nat) * (1980-221) = 3*1759 := by
  decide

theorem betaReduction : (3 : Nat) * 660 = 1980 := by
  decide

theorem fixedAngleWitness : (2 : Int) * (-1) < 0 := by
  decide

theorem midpointDenominator (v : Int) (h : 0 ≤ v) (h' : v ≤ 1) : 7 ≤ 8-v := by
  omega

theorem positiveProjectionCap (x : Int) (h : x ≤ 1) : 0 ≤ 1-x := by
  omega

theorem bornDiskNecessary (r2 y2 : Int) (nonneg : 0 ≤ y2) (cap : 4*r2 + y2 ≤ 1) :
    4*r2 ≤ 1 := by
  omega
