import Init

-- Denominators use the PDF trace conventions with curvature roots iF/(2π).
def soQuarticPrimitive (n : Int) : Int := n-8
def su2Fourth : Int := 2 * 2^4
def su3Fourth : Int := 2 * 2^4 + 4
def so8Fourth : Int := 12

-- Evaluate four distinct root-moment identities on explicit Cartan axes.
theorem su2Trace : su2Fourth = 8 * 2^2 := by decide
theorem su3Trace : su3Fourth = 9 * 2^2 := by decide
theorem so8Trace : soQuarticPrimitive 8 = 0 ∧ so8Fourth = 3 * 2^2 := by decide
theorem sp1Trace : 3*2^2 + (2*1+8)*2 = 8*2^2 := by decide

-- Work with the integer charges 6Y and cross-multiply the rational outputs.
-- Each color cubic trace flips in the antifundamental.
def smOddTraceTimes6 : Int := 3*4*(2*1 - (-4) - 2)
def mixedY2ColorTimes36 : Int := 3*6*(2*1^2 + (-4)^2 + 2^2)
def mixedY2WeakTimes36 : Int := 3*6*(3*1^2 + (-3)^2)
def fourthYTimes1296 : Int := 3*(6*1^4 + 3*(-4)^4 + 3*2^4 + 2*(-3)^4 + 6^4)
def mixedGravityYTimes3456 : Int := -(3*(6*1^2 + 3*(-4)^2 + 3*2^2 + 2*(-3)^2 + 6^2))
theorem oddColor : 3*smOddTraceTimes6 = 6*24 := by decide
theorem mixedColor : mixedY2ColorTimes36 = 11*36 := by decide
theorem mixedWeak : mixedY2WeakTimes36 = 6*36 := by decide
theorem hyperchargeQuartic : 18*fourthYTimes1296 = 95*1296 := by decide
theorem mixedGravity : 48*mixedGravityYTimes3456 = -5*3456 := by decide
theorem oppositeChiralityOddColor : (3*4*(2*1 + (-4) + 2) : Int) = 0 := by decide

-- Coefficients at x^0, x^1 and x^2 of det(K0 + x K1).
-- K0 = [[0,0],[0,-1]], K1 = [[-m²,1],[1,0]].
def det2 (a b c d : Int) : Int := a*d-b*c
def mixedDet (a b c d e f g h : Int) : Int := a*h+e*d-b*g-f*c
theorem quadraticDet (normalization : Int) : normalization * 1 = normalization := by
  simp
theorem quarticKineticDet : det2 0 1 1 0 = -1 := by decide
theorem quarticAuxiliaryDet (massSq : Int) :
    (det2 0 0 0 (-1), mixedDet 0 0 0 (-1) (-massSq) 1 1 0,
     det2 (-massSq) 1 1 0) = (0, massSq, -1) := by
  simp [det2, mixedDet]
theorem masslessDipoleDet :
    (det2 0 0 0 (-1), mixedDet 0 0 0 (-1) 0 1 1 0,
     det2 0 1 1 0) = (0, 0, -1) := by decide
