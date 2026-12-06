import Init

-- Rational Cassini inequality after multiplying by the positive denominator.
-- For n equal radii, |gamma-1| = n/(n+1) in the massless universal model.
theorem radionCassiniEmpty (n : Nat) (hn : 1 ≤ n)
    (cassini : 20000 * n ≤ n + 1) : False := by
  omega

theorem circleCassiniEmpty (cassini : 20000 * 1 ≤ 1 + 1) : False :=
  radionCassiniEmpty 1 (by decide) cassini

theorem torusCassiniEmpty (cassini : 20000 * 2 ≤ 2 + 1) : False :=
  radionCassiniEmpty 2 (by decide) cassini

-- From mKK[meV] = 2.25/lambda and lambda >= 0.00095,
-- the ceiling 3000 meV follows by cleared integer arithmetic.
theorem massCeiling (massNum massDen : Nat) (positive : 0 < massDen)
    (productBound : 95 * massNum ≤ 225000 * massDen) :
    massNum < 3000 * massDen := by
  omega

-- From the relaxed MP < 2.5e18 GeV and mKK < 3e-9 GeV.
theorem speciesCubeBound :
    2500000000000000000^2 * 3 <
      (3000000000 : Nat)^3 * 1000000000 := by decide

theorem speciesFourthBound :
    2500000000000000000^2 * 3^2 <
      (3000000000 : Nat)^4 * 1000000000^2 := by decide

-- Lifetime upper bound in years is 3e-27 M_X^4 in the stated rate model,
-- with M_X <= 3e9 GeV. Use the integer ratio against 2.4e34 years.
theorem dimensionSixLifetimeBound :
    3 * (3000000000 : Nat)^4 <
      24000000000000000000000000000000000 * 10^27 := by decide

-- For V = A/b + C/b^6, stationarity gives a+6c=0 with a=A/b,c=C/b^6.
-- Positive V and nonnegative curvature would require a+c>0 and a+36c>=0.
theorem twoTermPositiveMinimumEmpty (a c : Int)
    (stationary : a + 6 * c = 0) (positive : a + c > 0)
    (stable : a + 36 * c ≥ 0) : False := by
  omega

#print axioms radionCassiniEmpty
#print axioms circleCassiniEmpty
#print axioms torusCassiniEmpty
#print axioms massCeiling
#print axioms speciesCubeBound
#print axioms speciesFourthBound
#print axioms dimensionSixLifetimeBound
#print axioms twoTermPositiveMinimumEmpty

-- The conservative 59 nm long-lived n=2 heat limit is below the
-- 83 nm floor throughout lambda >= 0.00095, in the equal-radius scaling.
theorem torusLongLivedHeatEmpty (radiusNum radiusDen : Nat) (positive : 0 < radiusDen)
    (floor : 83 * radiusDen ≤ radiusNum)
    (heat : radiusNum ≤ 59 * radiusDen) : False := by omega

#print axioms torusLongLivedHeatEmpty
