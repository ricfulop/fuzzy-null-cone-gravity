namespace Wave44

theorem tripleTelescopes (a b c x y z : Int) :
    (a-x)*b*c + x*(b-y)*c + x*y*(c-z) = a*b*c - x*y*z := by
  simp only [Int.sub_mul, Int.mul_sub, Int.add_assoc]
  omega

theorem crossingCocycle (a b c : Nat) :
    a*b + (a+b)*c = a*(b+c) + b*c := by
  simp [Nat.mul_add, Nat.add_mul, Nat.add_assoc]

def tri : Nat → Nat
  | 0 => 0
  | n+1 => tri n + n

theorem reversalParity (n : Nat) : tri n % 2 = n/2 % 2 := by
  induction n with
  | zero => decide
  | succ n ih =>
    simp only [tri]
    have hstep : (n + 1)/2 = n/2 + n%2 := by omega
    rw [hstep]
    omega

theorem chargedBoundary (f g : Nat) (hf : 2 ≤ f) :
    (f/2 + 2*g - 1 + tri f) % 2 = 1 := by
  have h := reversalParity f
  omega

theorem cubicCoefficient (m : Int) :
    4*m*m*m - m = m * (4*m*m - 1) := by
  simp [Int.mul_sub, Int.mul_assoc, Int.mul_left_comm]

theorem multiplicityJump (p : Nat) (hp : 8 ≤ p) :
    p/2 + 1 - 4 + 1 = (p/2 - 4 + 1) + 1 := by omega

theorem negativeWindow (p : Nat) (hp : 5 ≤ p) :
    p < 2*(p/2+1) ∧ 2*(p/2+1) < 2*p := by omega

theorem positiveDerivative (a b : Int) (h₁ : 0 < a) (h₂ : 0 < b) :
    0 < a+b := by omega

theorem upperHalfPlane (y w : Int) (hy : 0 < y) (hw : 0 < w) :
    0 < y*w := Int.mul_pos hy hw

theorem negativeResidue (r z : Int) (hz : 0 < z) (hr : r*z = -1) :
    r < 0 := by
  by_cases h : r < 0
  · exact h
  · have nonnegative := Int.mul_nonneg (show 0 ≤ r by omega) (Int.le_of_lt hz)
    omega

theorem residueSumSign (S W : Int) (h : S*W = 1 - W) (hw : 1 < W) :
    S < 0 := by
  by_cases hn : S < 0
  · exact hn
  · have nonnegative := Int.mul_nonneg (show 0 ≤ S by omega) (show 0 ≤ W by omega)
    omega

theorem thermalTrace (φ : Int → Int) (trXY trYX Y L : Int)
    (shift : trXY - trYX = φ (Y*Y)) :
    trXY - trYX + φ (L*L) = φ (Y*Y) + φ (L*L) := by
  rw [shift]

end Wave44
