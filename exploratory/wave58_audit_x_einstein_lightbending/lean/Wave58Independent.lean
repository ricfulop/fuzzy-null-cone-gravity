namespace Wave58Independent

def cross (legs : Nat × Nat) : Nat × Nat := (legs.2, legs.1)
def evenPoly (c x : Nat) : Nat := c * (x * x)
def positiveShift (x a b : Nat) : Nat := x + a * b
def accepted (n cap : Nat) : Prop := n ≤ cap
def gram (x y : Nat) : Nat := x * x + y * y

theorem crossing_twice (s u : Nat) : cross (cross (s,u)) = (s,u) := by
  rfl

theorem crossing_conservation (s u q : Nat) (h : s+u = q) :
    (cross (s,u)).1 + (cross (s,u)).2 = q := by
  change u+s = q
  exact (Nat.add_comm u s).trans h

theorem crossing_fixed (s u : Nat) (h : cross (s,u) = (s,u)) : u = s := by
  exact congrArg Prod.fst h

theorem crossing_order (s u : Nat) (h : s < u) :
    (cross (s,u)).2 < (cross (s,u)).1 := by
  exact h

theorem crossing_offset (s u a : Nat) :
    cross (s+a,u) = ((cross (s,u)).1, (cross (s,u)).2+a) := by
  rfl

theorem crossing_positive_left (s u : Nat) (h : 0 < u) : 0 < (cross (s,u)).1 := by
  exact h

theorem two_cuts_disjoint (q gap : Nat) (h : 0 < gap) : q < q+gap := by
  exact Nat.lt_add_of_pos_right h

theorem threshold_touch (q g : Nat) (h : g = 0) : q + g = q := by
  rw [h, Nat.add_zero]

theorem threshold_overlap (hi gap : Nat) (h : 0 < gap) : hi < gap+hi := by
  exact Nat.add_comm hi gap ▸ Nat.lt_add_of_pos_right h

theorem strip_symmetry (lo a b : Nat) :
    (lo+a)+b = (lo+b)+a := by
  rw [Nat.add_assoc, Nat.add_comm a b, ← Nat.add_assoc]

theorem midpoint_width (g : Nat) (h : 0 < g) : 0 < g+g := by
  exact Nat.lt_of_lt_of_le h (Nat.le_add_right g g)

theorem polynomial_parity (c x : Nat) : evenPoly c x = (x*x)*c := by
  exact Nat.mul_comm _ _

theorem doubled_positive_weight (a b : Nat) (ha : 0 < a) (hb : 0 < b) :
    0 < a*b := by
  exact Nat.mul_pos ha hb

theorem convex_weight_step (a b p : Nat) (h : a ≤ b) : a*p ≤ b*p := by
  exact Nat.mul_le_mul_right p h

theorem projected_positive_shift (x a b : Nat) : x ≤ positiveShift x a b := by
  exact Nat.le_add_right x (a*b)

theorem support_zero_shift (x a : Nat) : positiveShift x a 0 = x := by
  change x + a*0 = x
  rw [Nat.mul_zero, Nat.add_zero]

theorem strict_flux_shift (x a b : Nat) (ha : 0 < a) (hb : 0 < b) :
    x < positiveShift x a b := by
  exact Nat.lt_add_of_pos_right (Nat.mul_pos ha hb)

theorem gram_component_bound (x y : Nat) : x*x ≤ gram x y := by
  exact Nat.le_add_right _ _

theorem gram_kernel_bound (x y : Nat) (h : gram x y = 0) : x*x ≤ 0 := by
  have b : x*x ≤ gram x y := Nat.le_add_right _ _
  exact h ▸ b

theorem gram_exchange (x y : Nat) : gram x y = gram y x := by
  exact Nat.add_comm _ _

theorem cap_monotonic (n cap next : Nat) (h : accepted n cap) (g : cap ≤ next) :
    accepted n next := by
  exact Nat.le_trans h g

theorem cap_rejects_successor (n cap : Nat) (h : cap ≤ n) : ¬ accepted (n+1) cap := by
  exact fun a => Nat.not_succ_le_self n (Nat.le_trans a h)

theorem penalty_monotonic (n cap penalty : Nat) (h : accepted (n+penalty) cap) :
    accepted n cap := by
  exact Nat.le_trans (Nat.le_add_right _ _) h

theorem simultaneous_caps (n a b : Nat) (h : accepted n a ∧ accepted n b) (g : a ≤ b) :
    accepted n a ∧ accepted n b ∧ accepted a b := by
  exact ⟨h.1, h.2, g⟩

end Wave58Independent
