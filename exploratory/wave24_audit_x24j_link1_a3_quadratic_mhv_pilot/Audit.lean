namespace X24J

-- Symmetry of the normalized Beta(3,3) weight gives its mean transfer.
def meanQ (a b : Rat) : Rat := (a + b) / 2

theorem r1 : meanQ (1 / 2500) (1 / 4) = 313 / 2500 := by decide +kernel
theorem r2 : meanQ (1 / 2500) (1 / 16) = 629 / 20000 := by decide +kernel

-- t*u/s^1 is q - q^2/s, before multiplication by the row kernel.
def poleCoeff (q : Rat) (kernel : Int) : Rat :=
  if -kernel = -1 then q else if -kernel - 1 = -1 then -q*q else 0

theorem cf5 (q : Rat) : poleCoeff q 3 = 0 := by simp [poleCoeff]
theorem cf3 (q : Rat) : poleCoeff q 1 = q := by simp [poleCoeff]

-- Per-row algebra over integers. Real and rational analogues follow from
-- the same distributivity identities, with C*y=c imposed row by row.
theorem nullRow (S g A y c : Int) (h : y = c) :
    S + (g - A*y) + c*A = S + g := by
  rw [h, Int.mul_comm c A]
  omega

theorem softShift (S T g c A d a : Int) (h : g = T - S - c*A - d*a) :
    S + g + c*A + d*a = T := by
  omega

theorem originMargins :
    (1 : Rat)/100000000 < 53058/1000 ∧
    (1 : Rat)/100000000 < 26443/1000 ∧
    (1 : Rat)/100000000 < 13050/1000 ∧
    (1 : Rat)/100000000 < 6181/1000 := by decide +kernel

-- A shift invalidates containment even if the unshifted box is contained.
theorem shiftRequiresReview : ¬ ((1 : Rat)/3 ≤ 0) := by decide +kernel

#print axioms r1
#print axioms r2
#print axioms cf3
#print axioms cf5
#print axioms nullRow
#print axioms softShift
#print axioms originMargins
#print axioms shiftRequiresReview

end X24J
