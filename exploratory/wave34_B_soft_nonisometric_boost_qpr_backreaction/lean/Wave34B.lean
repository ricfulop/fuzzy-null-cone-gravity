import Init

-- Integer-scaled coefficients. The matrix identities and real geometry enter
-- as premises in this bounded arithmetic certificate.
theorem softFloor (s u v e : Int) (hu : 9*u ≤ e) (hv : 16*v ≤ e) :
    1800*s ≤ (1800*s - 504*u - 1296*v) + 137*e := by
  omega

theorem stabilityFloor (s u v e d b : Int)
    (hu : 9*u ≤ e) (hv : 16*v ≤ e)
    (hd : 1800*s - 504*u - 1296*v ≤ d + b) :
    1800*s ≤ d + b + 137*e := by
  omega

theorem hardWitnessFloor (s d : Int) (h : d = 1800*s) :
    1800*s ≤ d := by
  omega

theorem flatEndpoint : (1800 : Int) - 504 - 1296 = 0 := by decide

theorem noJointSmallErrors (d e b : Int) (hd : d ≤ 252) (he : e ≤ 1)
    (hb : b ≤ 252) : d + b + 137*e < 1800 := by
  omega

-- s is unit acceptance; norm bound 3/2 enters as the premise on a+b.
theorem bellDeficit (s a b m : Int) (h : 2*(a+b) ≤ 3*s)
    (ha : s-a ≤ m) (hb : s-b ≤ m) : s ≤ 4*m := by
  omega

theorem areaPotentialCocycle (p q r : Int) : (p-q)+(q-r) = p-r := by
  omega

theorem sameStressObstruction (area h1 h2 : Int)
    (h : h1 ≠ h2) (hfirst : area+h1 = 0) :
    area+h2 ≠ 0 := by
  omega

theorem fixedAreaResidual (p q a : Int) (h : p ≠ q) (ha : a=0) :
    a + (q-p) ≠ 0 := by
  omega

#print axioms softFloor
#print axioms stabilityFloor
#print axioms hardWitnessFloor
#print axioms flatEndpoint
#print axioms noJointSmallErrors
#print axioms bellDeficit
#print axioms areaPotentialCocycle
#print axioms sameStressObstruction
#print axioms fixedAreaResidual
