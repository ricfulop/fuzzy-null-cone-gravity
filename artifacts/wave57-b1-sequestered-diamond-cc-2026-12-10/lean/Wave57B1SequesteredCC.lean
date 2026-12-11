namespace Wave57B1

-- A signed numerator is presented as a difference of two natural numbers.
def SameDifference (x y u v : Nat) : Prop := x + v = u + y

def moment (p q lo hi : Nat) : Nat := p*lo+q*hi

def gram (a b c d x y : Nat) : Nat :=
  let u := (a*x)-(b*y)
  let v := (b*y)-(a*x)
  let s := (c*x)-(d*y)
  let t := (d*y)-(c*x)
  u*u+v*v+(s*s+t*t)

private theorem shuffle (a b c d : Nat) : (a+b)+(c+d) = (a+c)+(b+d) :=
  calc
    (a+b)+(c+d) = a+(b+(c+d)) := Nat.add_assoc a b _
    _ = a+((b+c)+d) := congrArg (a+·) (Nat.add_assoc b c d).symm
    _ = a+((c+b)+d) := congrArg (fun n => a+(n+d)) (Nat.add_comm b c)
    _ = a+(c+(b+d)) := congrArg (a+·) (Nat.add_assoc c b d)
    _ = (a+c)+(b+d) := (Nat.add_assoc a c _).symm

private theorem right_distrib (a b c : Nat) : a*(b+c) = a*b+a*c := by
  induction c with
  | zero => rfl
  | succ i ih =>
    change a*(b+i)+a = a*b+(a*i+a)
    rw [ih, Nat.add_assoc]

private theorem left_distrib (a b c : Nat) : (a+b)*c = a*c+b*c := by
  induction c with
  | zero => rfl
  | succ i ih =>
    change (a+b)*i+(a+b) = (a*i+a)+(b*i+b)
    rw [ih, shuffle]

private theorem mul_associates (a b c : Nat) : (a*b)*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ i ih =>
    change (a*b)*i+a*b = a*(b*i+b)
    rw [ih, right_distrib]

private theorem multiply_zero_left (n : Nat) : 0*n = 0 := by
  induction n with
  | zero => rfl
  | succ i ih => exact ih

theorem global_shift : ∀ v m r c : Nat, SameDifference (v*(r+c)) (m+v*c) (v*r) m := by
  intro v m r c
  unfold SameDifference
  rw [right_distrib]
  exact (Nat.add_assoc _ _ _).trans (congrArg (v*r+·) (Nat.add_comm _ _))

theorem signed_shift : ∀ a b c d p q : Nat, SameDifference a b c d → SameDifference (a+p) (b+q) (c+p) (d+q) := by
  intro a b c d p q h
  unfold SameDifference at *
  rw [shuffle, shuffle c p, h, Nat.add_comm p q]

theorem flux_term_common : ∀ a b c d flux : Nat, SameDifference a b c d → SameDifference (a+flux) b (c+flux) d := by
  intro a b c d flux h
  have f := signed_shift a b c d flux 0 h
  exact f

theorem shift_composes : ∀ v m r c d : Nat, SameDifference (v*((r+c)+d)) ((m+v*c)+v*d) (v*r) m := by
  intro v m r c d
  rw [Nat.add_assoc r, Nat.add_assoc m, ← right_distrib v c d]
  exact global_shift v m r (c+d)

theorem weighted_shift : ∀ p q lo hi c : Nat, moment p q (lo+c) (hi+c) = moment p q lo hi+(p+q)*c := by
  intro p q lo hi c
  unfold moment
  rw [right_distrib, right_distrib q, left_distrib, shuffle]

theorem constant_background : ∀ p q r : Nat, moment p q r r = (p+q)*r := by
  intro p q r
  exact (left_distrib p q r).symm

theorem weighted_lower_bound : ∀ p q lo hi : Nat, lo ≤ hi → (p+q)*lo ≤ moment p q lo hi := by
  intro p q lo hi h
  rw [left_distrib]
  exact Nat.add_le_add (Nat.le_refl _) (Nat.mul_le_mul_left q h)

theorem weighted_upper_bound : ∀ p q lo hi : Nat, lo ≤ hi → moment p q lo hi ≤ (p+q)*hi := by
  intro p q lo hi h
  rw [left_distrib]
  exact Nat.add_le_add (Nat.mul_le_mul_left p h) (Nat.le_refl _)

theorem phase_early : ∀ p q old j : Nat, moment p q old (old+j) = (p+q)*old+q*j := by
  intro p q old j
  unfold moment
  rw [right_distrib, left_distrib, Nat.add_assoc]

theorem phase_late : ∀ p q old j : Nat, (p+q)*(old+j) = moment p q old (old+j)+p*j := by
  intro p q old j
  rw [right_distrib, phase_early, left_distrib p q j, Nat.add_assoc, Nat.add_comm (p*j)]

theorem phase_jump_preserved : ∀ p q j : Nat, p*j+q*j = (p+q)*j := by
  intro p q j
  exact (left_distrib p q j).symm

theorem phase_late_monotone : ∀ p q j : Nat, p ≤ q → p*j ≤ q*j := by
  intro p q j h
  exact Nat.mul_le_mul_right j h

theorem phase_late_absent : ∀ q old j : Nat, moment 0 q old (old+j) = q*(old+j) := by
  intro q old j
  unfold moment
  rw [multiply_zero_left, Nat.zero_add]

theorem phase_volume_bound : ∀ p q j : Nat, p*j ≤ (p+q)*j := by
  intro p q j
  rw [left_distrib]
  exact Nat.le_add_right _ _

theorem multiple_eight_convolution : ∀ a b c d : Nat, (8*a)*c+(8*b)*d = 8*(a*c+b*d) := by
  intro a b c d
  rw [mul_associates, mul_associates 8 b, right_distrib]

theorem multiple_eight_signed : ∀ a b q : Nat, a=b+q → SameDifference (8*a) (8*b) (8*q) 0 := by
  intro a b q h
  unfold SameDifference
  rw [h, right_distrib, Nat.add_comm (8*b)]
  rfl

theorem congruence_eight_quotient : ∀ a q r : Nat, SameDifference a (8*q) r 0 → a = r+8*q := by
  intro a q r h
  exact h

theorem triality_projected_product : ∀ a b : Nat, (3*a)*b = 3*(a*b) := by
  intro a b
  exact mul_associates 3 a b

theorem triality_projected_sum : ∀ a b : Nat, 3*a+3*b = 3*(a+b) := by
  intro a b
  exact (right_distrib 3 a b).symm

theorem triality_fixed_remainder : ∀ n f : Nat, SameDifference (3*n+f) (3*n) f 0 := by
  intro n f
  unfold SameDifference
  exact Nat.add_comm (3*n) f

theorem combined_period : ∀ n : Nat, 8*(3*n) = 3*(8*n) := by
  intro n
  exact (mul_associates 8 3 n).symm.trans (mul_associates 3 8 n)

private theorem one_left (n : Nat) : 1*n = n := by
  induction n with
  | zero => rfl
  | succ i ih =>
    change 1*i+1 = i+1
    rw [ih]

private theorem mul_symmetric (a b : Nat) : a*b = b*a := by
  induction b with
  | zero => exact (multiply_zero_left a).symm
  | succ i ih =>
    change a*i+a = (i+1)*a
    rw [left_distrib, ih, one_left]

private theorem square_cross (a b : Nat) :
    a*a+(a+b)*(a+b) = 2*(a*(a+b))+b*b := by
  have expand : (a+b)*(a+b) = (a*a+a*b)+(b*a+b*b) := by
    rw [left_distrib, right_distrib, right_distrib b]
  calc
    a*a+(a+b)*(a+b) = a*a+((a*a+a*b)+(a*b+b*b)) := by
      rw [expand, mul_symmetric b a]
    _ = ((a*a+a*b)+(a*a+a*b))+b*b := by
      rw [← Nat.add_assoc (a*a+a*b)]
      rw [Nat.add_comm (a*a+a*b) (a*b), ← Nat.add_assoc]
      rw [← Nat.add_assoc (a*a) (a*b)]
    _ = 2*(a*(a+b))+b*b := by
      rw [right_distrib a, show 2 = 1+1 by rfl, left_distrib, one_left]

theorem covariance_psd : ∀ u v s t : Nat,
    2*(u*(u+v)+s*(s+t)) ≤ (u*u+(u+v)*(u+v))+(s*s+(s+t)*(s+t)) := by
  intro u v s t
  rw [right_distrib, square_cross, square_cross]
  exact Nat.add_le_add (Nat.le_add_right _ _) (Nat.le_add_right _ _)

theorem covariance_first_factor_bound : ∀ a b c d x y : Nat, (a*x-b*y)*(a*x-b*y) ≤ gram a b c d x y := by
  intro a b c d x y
  unfold gram
  exact Nat.le_trans (Nat.le_add_right _ _) (Nat.le_add_right _ _)

theorem covariance_row_swap : ∀ a b c d x y : Nat, gram a b c d x y = gram c d a b x y := by
  intro a b c d x y
  unfold gram
  exact Nat.add_comm _ _

theorem covariance_row_sign : ∀ a b c d x y : Nat, gram a b c d x y = gram b a d c y x := by
  intro a b c d x y
  unfold gram
  dsimp
  rw [Nat.add_comm ((a*x-b*y)*(a*x-b*y)), Nat.add_comm ((c*x-d*y)*(c*x-d*y))]

theorem covariance_null : ∀ a b c d x y : Nat, a*x=b*y → c*x=d*y → gram a b c d x y=0 := by
  intro a b c d x y h₁ h₂
  unfold gram
  rw [h₁,h₂,Nat.sub_self,Nat.sub_self]

end Wave57B1
