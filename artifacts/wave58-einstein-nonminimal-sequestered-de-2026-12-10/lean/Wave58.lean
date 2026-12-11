namespace Wave58

private theorem addMul (a b c : Nat) : (a+b)*c = a*c+b*c :=
  calc
    (a+b)*c = c*(a+b) := Nat.mul_comm (a+b) c
    _ = c*a+c*b := Nat.mul_add c a b
    _ = a*c+b*c := by rw [Nat.mul_comm c a, Nat.mul_comm c b]

private theorem addSub (a b : Nat) : a+b-b = a := by
  induction b with
  | zero => rfl
  | succ n ih =>
    change (a+n+1)-(n+1) = a
    rw [Nat.succ_sub_succ]
    exact ih

private theorem subPositive : ∀ a b : Nat, a < b → 0 < b-a := by
  intro a
  induction a with
  | zero =>
    intro b h
    exact h
  | succ a ih =>
    intro b h
    cases b with
    | zero => exact False.elim (Nat.not_lt_zero _ h)
    | succ b =>
      rw [Nat.succ_sub_succ]
      exact ih b (Nat.lt_of_succ_lt_succ h)

private theorem mulAssoc (a b c : Nat) : (a*b)*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ n ih =>
    change (a*b)*n + a*b = a*(b*n+b)
    rw [ih, Nat.mul_add]

theorem friedmannDen (F fp y u : Nat) :
    (6*F + 6*fp*y + u)*y = 6*F*y + 6*fp*y*y + u*y := by
  rw [addMul, addMul]
-- witness: 2 3 4 5

theorem rayDen (F f x : Nat) :
    2*F*x + 3*f*f*x = (2*F + 3*f*f)*x := by
  rw [addMul]
-- witness: 2 3 4

theorem nonminimalDifference (xi p h : Nat) :
    xi*(p+h)*(p+h) = (xi*p*p + xi*p*h)+(xi*p*h + xi*h*h) := by
  rw [Nat.mul_add xi p h, addMul, Nat.mul_add (xi*p) p h, Nat.mul_add (xi*h) p h]
  rw [mulAssoc xi h p, Nat.mul_comm h p, ← mulAssoc xi p h]
-- witness: 2 3 4

theorem ghostNumerator (F q : Nat) (hF : 0 < F) :
    0 < F + 3*q := by
  exact Nat.lt_of_lt_of_le hF (Nat.le_add_right F (3*q))
-- witness: 2 3 (Nat.succ_pos 1)

theorem ghostMargin (F q : Nat) :
    F ≤ F + 3*q := by
  exact Nat.le_add_right F (3*q)
-- witness: 2 3

theorem friedmannClosure (v m r density : Nat) (h : density = m+r+v) :
    (m+r+v)+density = density+density := by
  exact congrArg (· + density) h.symm
-- witness: 2 3 4 9 rfl

theorem effectiveDensity (F h2 r m de : Nat) (h : F*h2 = (m+r)+de) :
    F*h2-de = m+r := by
  rw [h, addSub]
-- witness: 2 5 3 4 3 rfl

theorem phantomCrossMultiply (rho deriv : Nat) (k : 0 < deriv) :
    3*rho < 3*rho+deriv := by
  exact Nat.lt_add_of_pos_right k
-- witness: 2 3 (Nat.succ_pos 2)

theorem ppnNumerator (F q : Nat) :
    (F+q)+q = F+2*q := by
  rw [Nat.mul_comm 2 q, Nat.mul_succ, Nat.mul_one, Nat.add_assoc]
-- witness: 2 3

theorem ppnBoundDen (F q : Nat) (hF : 0 < F) :
    q < F+q+q := by
  exact Nat.lt_of_lt_of_le (Nat.lt_add_of_pos_left hF) (Nat.le_add_right (F+q) q)
-- witness: 2 3 (Nat.succ_pos 1)

theorem geffNumerator (F q : Nat) :
    (2*F+3*q)+q = 2*F+4*q := by
  rw [Nat.mul_comm 3 q, Nat.mul_comm 4 q]
  exact Nat.add_assoc (2*F) (q*3) q
-- witness: 2 3

theorem geffFiniteProduct (F g fN gN : Nat) :
    (F+fN)*(g+gN) = (F*g+fN*g)+(F*gN+fN*gN) := by
  rw [Nat.mul_add, addMul, addMul]
-- witness: 2 3 4 5

theorem bbnUpper (now early slack : Nat) (h : 10*early+slack = 11*now) :
    10*early ≤ 11*now := by
  rw [← h]
  exact Nat.le_add_right (10*early) slack
-- witness: 100 109 10 rfl

theorem bbnLower (now early slack : Nat) (h : 9*now+slack = 10*early) :
    9*now ≤ 10*early := by
  rw [← h]
  exact Nat.le_add_right (9*now) slack
-- witness: 100 91 10 rfl

theorem gwReciprocal (p q : Nat) :
    (p*q)*(q*p) = (p*q)*(p*q) := by
  rw [Nat.mul_comm q p]
-- witness: 2 3

theorem coupledRatioProduct (r d h c : Nat) :
    (d*h)*(r*c) = (d*r)*(h*c) := by
  calc
    (d*h)*(r*c) = d*(h*(r*c)) := mulAssoc d h (r*c)
    _ = d*((h*r)*c) := congrArg (d*·) (mulAssoc h r c).symm
    _ = d*((r*h)*c) := congrArg (fun n => d*(n*c)) (Nat.mul_comm h r)
    _ = d*(r*(h*c)) := congrArg (d*·) (mulAssoc r h c)
    _ = (d*r)*(h*c) := (mulAssoc d r (h*c)).symm
-- witness: 2 3 4 5

theorem scalarTraceProjection (m r : Nat) :
    (3*m+4*r)-4*r = 3*m := by
  exact addSub (3*m) (4*r)
-- witness: 2 3

theorem groupTraceBoson (v g w : Nat) :
    v*(v+g+w) = v*v + v*g + v*w := by
  rw [Nat.mul_add, Nat.mul_add]
-- witness: 2 3 4

theorem groupTraceFermion (s a b v w : Nat) :
    s*(a+b+v*w) = s*a+s*b+(s*v)*w := by
  rw [Nat.mul_add, Nat.mul_add]
  exact congrArg (s*a+s*b+·) (mulAssoc s v w).symm
-- witness: 2 3 4 5 6

theorem adjointTrace (tr tr2 adj : Nat) (h : 2*adj+tr2 = tr*tr) :
    tr*tr-tr2 = 2*adj := by
  rw [← h, addSub]
-- witness: 5 3 11 rfl

theorem orbifoldOdd (b f k : Nat) (h : b = f+k) :
    (2*b+1)-(2*f) = 2*k+1 := by
  rw [h, Nat.mul_add, Nat.add_assoc, Nat.add_comm (2*f), addSub]
-- witness: 5 3 2 rfl

theorem targetAbsent (nb nf : Nat) (hb : nb = 669) (hf : nf = 320) :
    nf+0 < nb+129 := by
  rw [hb,hf]
  exact Nat.lt_of_lt_of_le (Nat.lt_succ_self 320) (Nat.le_add_right 321 477)
-- witness: 669 320 rfl rfl

theorem dihedralClassAverage (e r s : Nat) :
    (e+2*r+3*s)-3*s = e+2*r := by
  exact addSub (e+2*r) (3*s)
-- witness: 6 3 4

theorem shiftGapThree (r2 : Nat) (h : 27 < r2) :
    0 < r2-27 := by
  exact subPositive 27 r2 h
-- witness: 64 (Nat.lt_of_lt_of_le (Nat.lt_succ_self 27) (Nat.le_add_right 28 36))

end Wave58
