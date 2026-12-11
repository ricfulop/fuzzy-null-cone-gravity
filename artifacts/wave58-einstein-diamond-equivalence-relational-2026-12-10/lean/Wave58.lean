namespace Wave58

-- Signed quantities are represented by pairs of magnitudes. Equality means
-- cross-additive balance, with neither an integer quotient nor a real analysis import.
def balance (p n q m : Nat) : Prop := p+m = q+n
def fixedArea (area volume : Nat) : Nat × Nat := (2*area, volume)
def traceFree (component trace metric : Nat) : Nat × Nat := (4*component, trace*metric)
def clockCharge (source destination : Nat) : Nat × Nat := (source,destination)
def cap (k omega q : Nat) : Prop := omega+q < k
def radiusFix (correction : Nat) : Nat := 4*correction

private theorem reorder (a b c : Nat) : a+b+c = a+c+b := by
  rw [Nat.add_assoc, Nat.add_comm b c, ← Nat.add_assoc]

private theorem distrib (a b c : Nat) : (a+b)*c = a*c+b*c := by
  rw [Nat.mul_comm (a+b) c, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem mulAssoc (a b c : Nat) : (a*b)*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih =>
    change (a*b)*c + a*b = a*(b*c+b)
    rw [Nat.mul_add, ih]

theorem volume_compensation (a rho : Nat) :
    balance (2*(a+2*rho)) (radiusFix rho) (2*a) 0 := by
  change 2*(a+2*rho)+0 = 2*a+4*rho
  rw [Nat.add_zero, Nat.mul_add, ← mulAssoc]

theorem fixed_volume_map (a v : Nat) :
    balance (fixedArea a v).1 (fixedArea a v).2 0 0 ↔ 2*a = v := by
  change 2*a+0 = 0+v ↔ 2*a = v
  rw [Nat.add_zero, Nat.zero_add]

theorem fixed_volume_add (a b v w : Nat) :
    fixedArea (a+b) (v+w) = ((fixedArea a v).1+(fixedArea b w).1, v+w) := by
  unfold fixedArea
  rw [Nat.mul_add]

theorem fixed_volume_curvature_coefficients (r uu : Nat) :
    balance (2*r) (2*(5*r)+12*uu) 0 (8*r+12*uu) := by
  change 2*r+(8*r+12*uu) = 0+(2*(5*r)+12*uu)
  rw [Nat.zero_add, ← Nat.add_assoc, ← mulAssoc, ← distrib]

theorem tracefree_constant_shift (x t c g : Nat) :
    balance (traceFree (x+c*g) (t+4*c) g).1
      (traceFree (x+c*g) (t+4*c) g).2 (traceFree x t g).1 (traceFree x t g).2 := by
  change 4*(x+c*g)+t*g = 4*x+(t+4*c)*g
  rw [Nat.mul_add, distrib, ← mulAssoc, Nat.add_assoc, Nat.add_comm ((4*c)*g)]

theorem scalar_reference_cancellation (x ref shift : Nat) :
    balance (x+shift) (ref+shift) x ref := reorder x shift ref |>.trans (Nat.add_assoc x ref shift)

theorem cosmological_shift_balance (r gt lambda s : Nat) (h : 4*lambda = r+gt) :
    4*(lambda+s) = r+(gt+4*s) := by
  rw [Nat.mul_add, h, Nat.add_assoc]

theorem bianchi_trace_cancel (dr dt budget : Nat) (h : dr = dt) :
    balance (dr+budget) dt budget 0 := by
  change (dr+budget)+0 = budget+dt
  rw [Nat.add_zero, h, Nat.add_comm]

theorem log_area_two_steps (k step : Nat) :
    (k+2)*step = k*step+2*step := distrib k 2 step

theorem log_interval_additive (k width step : Nat) :
    (k+width+width)*step = k*step+(width+width)*step := by
  rw [Nat.add_assoc, distrib]

theorem geometric_shift_conserves_energy (omega q step : Nat) :
    (omega+step)+q = omega+(q+step) :=
  (reorder omega step q).trans (Nat.add_assoc omega q step)

theorem clock_shift_balance (a b c : Nat) :
    balance (b+c+(clockCharge a b).1) (clockCharge a b).2 (a+c) 0 := by
  change b+c+a+0 = (a+c)+b
  rw [Nat.add_zero, Nat.add_comm b c, reorder c b a, Nat.add_comm c a]

theorem clock_shift_composition (a b c : Nat) :
    balance ((clockCharge a b).1+(clockCharge b c).1)
      ((clockCharge a b).2+(clockCharge b c).2) (clockCharge a c).1 (clockCharge a c).2 := by
  change (a+b)+c = a+(b+c)
  exact Nat.add_assoc a b c

theorem clock_shift_adjoint (a b : Nat) :
    ((clockCharge a b).2,(clockCharge a b).1) = clockCharge b a := rfl

theorem clock_shift_unique (a b c added : Nat) (h : b+added = a+c) :
    balance added c a b := by
  change added+b = a+c
  rw [Nat.add_comm, h]

theorem physical_clock_composition (a b c tick1 tick2 tick3 : Nat)
    (first : a+tick1 = b+tick2) (second : b+tick2 = c+tick3) :
    a+tick1 = c+tick3 := first.trans second

theorem constrained_fiber_spectator (a b c d m : Nat) (h : a+b = c+d) :
    a+b+m = c+d+m := congrArg (fun charge => charge+m) h

theorem cap_geometry_invariant (k omega q step : Nat) (h : cap k omega (q+step)) :
    cap k (omega+step) q := by
  unfold cap at *
  rw [geometric_shift_conserves_energy]
  exact h

theorem cap_excludes_observer_transition (k omega q step : Nat) (h : k ≤ omega+(q+step)) :
    ¬ cap k omega (q+step) := Nat.not_lt_of_ge h

theorem cap_preserves_earlier_sample (k omega q higher : Nat) (h : q ≤ higher)
    (allowed : cap k omega higher) : cap k omega q :=
  Nat.lt_of_le_of_lt (Nat.add_le_add_left h omega) allowed

theorem tilted_radial_roundtrip (q omega wrapped : Nat) (h : wrapped+omega = q+omega) :
    wrapped = q := by
  induction omega with
  | zero => exact h
  | succ omega ih => exact ih (Nat.succ.inj h)

theorem codressed_observer_step (q omega step wrapped : Nat) (h : wrapped+omega = q+omega+step) :
    wrapped = q+step :=
  tilted_radial_roundtrip (q+step) omega wrapped (h.trans (reorder q omega step))

theorem forbidden_unsigned_coordinate (r omega q : Nat) (h : r < omega) :
    r ≠ q+omega := by
  intro equal
  rw [equal, Nat.add_comm q omega] at h
  exact Nat.not_lt_of_ge (Nat.le_add_right omega q) h

theorem window_sandwich_symmetry (w1 w2 a : Nat) :
    w1*a*w2 = w2*a*w1 := by
  calc
    w1*a*w2 = (a*w1)*w2 := congrArg (fun n => n*w2) (Nat.mul_comm w1 a)
    _ = (a*w2)*w1 := by rw [mulAssoc, Nat.mul_comm w1 w2, ← mulAssoc]
    _ = w2*a*w1 := congrArg (fun n => n*w1) (Nat.mul_comm a w2)

theorem trace_scalar_residual (dim scale ab ba : Nat) (cyclic : ab = ba) :
    balance 0 (dim*scale) ab (ba+dim*scale) := by
  change 0+(ba+dim*scale) = ab+dim*scale
  rw [Nat.zero_add, cyclic]

theorem trace_scalar_nonzero (dim scale ab ba : Nat)
    (cyclic : ab = ba) (positive : 0 < dim*scale) : ab ≠ ba+dim*scale := by
  intro zero
  have gt := Nat.add_lt_add_left positive ba
  rw [Nat.add_zero, ← zero, cyclic] at gt
  exact Nat.lt_irrefl ba gt

theorem entangled_two_branch_bound (a b aMax bMax : Nat)
    (ha : a ≤ aMax) (hb : b ≤ bMax) : a+b ≤ aMax+bMax := Nat.add_le_add ha hb

theorem faithful_composition {X Y : Type} (embed : X → Y) (lower : Y → X)
    (inverse : ∀ x, lower (embed x) = x) (f g : X → X) (x : X) :
    embed (f (lower (embed (g (lower (embed x)))))) = embed (f (g x)) := by
  rw [inverse, inverse]

theorem faithful_injective {X Y : Type} (embed : X → Y) (lower : Y → X)
    (inverse : ∀ x, lower (embed x) = x) (x y : X) (h : embed x = embed y) : x = y := by
  have lowerEq := congrArg lower h
  rw [inverse, inverse] at lowerEq
  exact lowerEq

theorem factor_commutation {X Y : Type} (f : X → X) (g : Y → Y) (x : X) (y : Y) :
    Prod.map f id (Prod.map id g (x,y)) = Prod.map id g (Prod.map f id (x,y)) := rfl

end Wave58

#print axioms Wave58.volume_compensation
#print axioms Wave58.fixed_volume_map
#print axioms Wave58.fixed_volume_add
#print axioms Wave58.fixed_volume_curvature_coefficients
#print axioms Wave58.tracefree_constant_shift
#print axioms Wave58.scalar_reference_cancellation
#print axioms Wave58.cosmological_shift_balance
#print axioms Wave58.bianchi_trace_cancel
#print axioms Wave58.log_area_two_steps
#print axioms Wave58.log_interval_additive
#print axioms Wave58.geometric_shift_conserves_energy
#print axioms Wave58.clock_shift_balance
#print axioms Wave58.clock_shift_composition
#print axioms Wave58.clock_shift_adjoint
#print axioms Wave58.clock_shift_unique
#print axioms Wave58.physical_clock_composition
#print axioms Wave58.constrained_fiber_spectator
#print axioms Wave58.cap_geometry_invariant
#print axioms Wave58.cap_excludes_observer_transition
#print axioms Wave58.cap_preserves_earlier_sample
#print axioms Wave58.tilted_radial_roundtrip
#print axioms Wave58.codressed_observer_step
#print axioms Wave58.forbidden_unsigned_coordinate
#print axioms Wave58.window_sandwich_symmetry
#print axioms Wave58.trace_scalar_residual
#print axioms Wave58.trace_scalar_nonzero
#print axioms Wave58.entangled_two_branch_bound
#print axioms Wave58.faithful_composition
#print axioms Wave58.faithful_injective
#print axioms Wave58.factor_commutation
