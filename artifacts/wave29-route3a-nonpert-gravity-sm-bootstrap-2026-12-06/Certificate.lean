import Init

set_option warningAsError true

-- Denominator-cleared disk identity for S = 1 + 2 i f.
theorem disk (r y : Int) :
    1 - ((1 - 2*y)*(1 - 2*y) + (2*r)*(2*r)) =
      4*(y - y*y - r*r) := by
  grind

-- Rank-one factorization of the quadratic form of the real Schur block.
theorem realSchur (a b z : Int) :
    a*a + 2*z*a*b + b*b =
      (a + z*b)*(a + z*b) + (1-z*z)*b*b := by
  grind

-- Complex scalar Schur complement after clearing the diagonal normalization.
theorem complexSchur (u v x y r i d : Int) :
    u*u + v*v + 2*u*(r*x-i*y) + 2*v*(i*x+r*y) + d*(x*x+y*y) =
      (u + r*x-i*y)*(u + r*x-i*y) + (v + i*x+r*y)*(v + i*x+r*y) +
        (d-r*r-i*i)*(x*x+y*y) := by
  grind

-- Symmetric dispersion denominator identity for s and its crossed value -s.
theorem crossingDenominator (m s : Int) :
    (m-s)*(m+s) = m*m-s*s := by
  grind

-- Optical variance from two equally weighted energy packets, multiplied by 4.
theorem compressionVariance (u v : Int) :
    2*(u*u+v*v) - (u+v)*(u+v) = (u-v)*(u-v) := by
  grind

-- The rational analytic test f = λ(-w²+iw)/D, D=(1+w)(1+w²).
theorem analyticDiscriminant (l w : Int) :
    l*w*((1+w)*(1+w*w)) - l*l*(w*w*w*w+w*w) =
      l*w*(1+w*w)*(1+w-l*w) := by
  grind

-- Numerator after combining the three rational terms of the spectral integral.
theorem momentNumerator (w : Int) :
    (1+w*w) + (w-1)*(1+w) = 2*w*w := by
  grind

#print axioms disk
#print axioms realSchur
#print axioms complexSchur
#print axioms crossingDenominator
#print axioms compressionVariance
#print axioms analyticDiscriminant
#print axioms momentNumerator
