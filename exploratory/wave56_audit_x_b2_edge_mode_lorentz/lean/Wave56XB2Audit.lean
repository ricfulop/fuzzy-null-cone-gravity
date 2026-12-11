namespace Wave56XB2Audit

-- Signed scalar identities use balances of natural magnitudes.
def signedEq (p n q m : Nat) : Prop := p + m = q + n
def budget (cap omega q : Nat) : Prop := omega + q ≤ cap
def upAllowed (q step : Nat) : Prop := step ≤ q
def downAllowed (q step grid : Nat) : Prop := q + step < grid

private theorem mulAssoc (a b c : Nat) : (a*b)*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih =>
    change (a*b)*c + a*b = a*(b*c + b)
    rw [Nat.mul_add, ih]

private theorem cancelRight {a b c : Nat} (h : a+c = b+c) : a = b := by
  induction c with
  | zero => exact h
  | succ c ih => exact ih (Nat.succ.inj h)

private theorem addMul (a b c : Nat) : (a+b)*c = a*c+b*c := by
  rw [Nat.mul_comm (a+b) c, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem shiftAdd (a b c : Nat) : a+b+c = a+c+b := by
  rw [Nat.add_assoc a b, Nat.add_comm b c, ← Nat.add_assoc]

theorem transverse_tensor_count (even left right gauge : Nat) :
    gauge*even + gauge*(left+right) = gauge*(even+left+right) := by
  rw [Nat.mul_add gauge (even+left), Nat.mul_add gauge even,
    Nat.mul_add gauge left, Nat.add_assoc]

theorem width_two_count (gauge : Nat) :
    gauge*(8*8) + gauge*(28+28) = gauge*120 :=
  (Nat.mul_add gauge 64 56).symm

theorem width_two_with_four_gauges (gauge : Nat) (h : gauge = 4) :
    (gauge*(8*8), gauge*(28+28), gauge*120) = (256, 224, 480) := by
  subst gauge
  rfl

theorem split_imbalance (gauge : Nat) :
    gauge*(8*8) = gauge*(28+28) + gauge*8 :=
  Nat.mul_add gauge 56 8

theorem edge_double_coefficient (num den : Nat) (base : 3*num = 2*den) :
    3*(4*num) = 8*den := by
  calc
    3*(4*num) = (4*3)*num := (mulAssoc 3 4 num).symm
    _ = 4*(3*num) := mulAssoc 4 3 num
    _ = 4*(2*den) := congrArg (fun v => 4*v) base
    _ = 8*den := (mulAssoc 4 2 den).symm

theorem edge_square_scaling (c : Nat) :
    (2*c)*(2*c) = 4*(c*c) := by
  rw [mulAssoc 2 c (2*c), ← mulAssoc c 2 c, Nat.mul_comm c 2,
    mulAssoc 2 c c, ← mulAssoc 2 2 (c*c)]

theorem edge_square_ratio (num den scaleSq : Nat)
    (h : 3*num = 2*den) (hs : scaleSq = 4*num) :
    3*scaleSq = 8*den := by
  rw [hs]
  exact edge_double_coefficient num den h

theorem quadrature_if_zero_overlap (a b crossPos crossNeg : Nat)
    (h : crossPos = crossNeg) :
    signedEq (a+b+crossPos) crossNeg (a+b) 0 := by
  change a+b+crossPos = a+b+crossNeg
  exact congrArg (fun v => a+b+v) h

theorem quadrature_forces_zero_overlap (a b crossPos crossNeg : Nat)
    (h : signedEq (a+b+crossPos) crossNeg (a+b) 0) :
    crossPos = crossNeg := by
  change a+b+crossPos = a+b+crossNeg at h
  rw [Nat.add_comm (a+b) crossPos, Nat.add_comm (a+b) crossNeg] at h
  exact cancelRight h

theorem quadrature_upper (a b dot bound : Nat) (h : dot ≤ bound) :
    a+b+2*dot ≤ a+b+2*bound :=
  Nat.add_le_add_left (Nat.mul_le_mul_left 2 h) (a+b)

theorem quadrature_lower (a b debit bound measured : Nat) (h : debit ≤ bound)
    (balance : measured+2*debit = a+b) :
    a+b ≤ measured+2*bound := by
  rw [← balance]
  exact Nat.add_le_add_left (Nat.mul_le_mul_left 2 h) measured

theorem quadrature_triangle_upper (a b dot : Nat) (h : dot ≤ a*b) :
    a*a+b*b+2*dot ≤ (a+b)*(a+b) := by
  have expand : (a+b)*(a+b) = a*a+b*b+2*(a*b) := by
    rw [Nat.mul_add, addMul, addMul, Nat.mul_comm b a, addMul 1 1 (a*b)]
    change (a*a+a*b)+(a*b+b*b) = (a*a+b*b)+(1*(a*b)+1*(a*b))
    rw [Nat.one_mul, Nat.add_assoc (a*a), ← Nat.add_assoc (a*b),
      Nat.add_comm (a*b+a*b) (b*b), ← Nat.add_assoc]
  rw [expand]
  exact quadrature_upper (a*a) (b*b) dot (a*b) h

theorem per_relation_max_bound (a b aMax bMax : Nat)
    (ha : a ≤ aMax) (hb : b ≤ bMax) :
    a+b ≤ aMax+bMax :=
  Nat.add_le_add ha hb

theorem fixed_fiber_up_iff (q step : Nat) :
    upAllowed q step ↔ ∃ qNext : Nat, q = qNext + step := by
  constructor
  · intro h
    induction h with
    | refl => exact ⟨0, (Nat.zero_add step).symm⟩
    | step h ih =>
      obtain ⟨qNext, eq⟩ := ih
      exact ⟨qNext+1, by rw [Nat.add_comm (qNext+1) step, Nat.add_comm qNext step] at *; exact congrArg Nat.succ eq⟩
  · intro ⟨qNext, heq⟩
    rw [heq, Nat.add_comm]
    exact Nat.le_add_right step qNext

theorem floor_blocks_upward (q step : Nat) (h : q < step) :
    ¬ upAllowed q step :=
  Nat.not_le_of_gt h

theorem ceiling_blocks_input (cap omega q : Nat) (h : cap < omega+q) :
    ¬ budget cap omega q :=
  Nat.not_le_of_gt h

theorem ceiling_monotone_in_clock (cap omega q higher : Nat)
    (h : q ≤ higher) (allowed : budget cap omega higher) :
    budget cap omega q :=
  Nat.le_trans (Nat.add_le_add_left h omega) allowed

theorem ceiling_headroom_iff (cap omega q : Nat) :
    budget cap omega q ↔ ∃ slack : Nat, cap = slack+(omega+q) :=
  fixed_fiber_up_iff cap (omega+q)

theorem clock_grid_blocks_downward (q step grid : Nat) (h : grid ≤ q+step) :
    ¬ downAllowed q step grid :=
  Nat.not_lt_of_ge h

theorem split_projection_paths (kept floorLeak ceilingLeak : Nat) :
    kept+floorLeak+ceilingLeak = kept+(floorLeak+ceilingLeak) :=
  Nat.add_assoc kept floorLeak ceilingLeak

theorem projected_commutator_leakage (xy yx xyLeak yxLeak fullPos fullNeg : Nat)
    (h : signedEq fullPos fullNeg (xy+xyLeak) (yx+yxLeak)) :
    signedEq xy yx (fullPos+yxLeak) (fullNeg+xyLeak) := by
  unfold signedEq at *
  calc
    xy+(fullNeg+xyLeak) = (xy+xyLeak)+fullNeg := by
      rw [Nat.add_comm fullNeg xyLeak, ← Nat.add_assoc]
    _ = fullPos+(yx+yxLeak) := h.symm
    _ = (fullPos+yxLeak)+yx := by rw [Nat.add_comm yx yxLeak, Nat.add_assoc]

theorem two_boundary_commutator_leakage
    (xy yx xyFloor xyCeil yxFloor yxCeil : Nat) :
    signedEq (xy+xyFloor+xyCeil) (yx+yxFloor+yxCeil)
      (xy+xyCeil+xyFloor) (yx+yxCeil+yxFloor) := by
  unfold signedEq
  rw [shiftAdd xy xyCeil xyFloor, shiftAdd yx yxCeil yxFloor]

theorem fixed_axis_trace (dim tau traceAB traceBA : Nat)
    (cyclic : traceAB = traceBA) :
    signedEq traceAB (traceBA+dim*tau) 0 (dim*tau) := by
  change traceAB+dim*tau = 0+(traceBA+dim*tau)
  rw [Nat.zero_add, cyclic]

theorem complementary_trace_balance (interior edge tau : Nat) :
    (interior+edge)*tau = interior*tau+edge*tau :=
  addMul interior edge tau

theorem projected_zero_residual_forces_edge_balance
    (traceAll traceEdge kept traceInterior : Nat)
    (blocks : traceAll = traceInterior+traceEdge) (h : traceInterior = kept) :
    traceAll = kept+traceEdge := by
  rw [blocks, h]

theorem fixed_axis_nonzero (dim tau traceAB traceBA : Nat)
    (cyclic : traceAB = traceBA) (nonzero : 0 < dim*tau) :
    traceAB ≠ traceBA+dim*tau := by
  intro vanish
  have h : traceBA < traceBA+dim*tau := Nat.add_lt_add_left nonzero traceBA
  rw [← vanish, cyclic] at h
  exact Nat.lt_irrefl _ h

end Wave56XB2Audit

#print axioms Wave56XB2Audit.transverse_tensor_count
#print axioms Wave56XB2Audit.width_two_count
#print axioms Wave56XB2Audit.width_two_with_four_gauges
#print axioms Wave56XB2Audit.split_imbalance
#print axioms Wave56XB2Audit.edge_double_coefficient
#print axioms Wave56XB2Audit.edge_square_scaling
#print axioms Wave56XB2Audit.edge_square_ratio
#print axioms Wave56XB2Audit.quadrature_if_zero_overlap
#print axioms Wave56XB2Audit.quadrature_forces_zero_overlap
#print axioms Wave56XB2Audit.quadrature_upper
#print axioms Wave56XB2Audit.quadrature_lower
#print axioms Wave56XB2Audit.quadrature_triangle_upper
#print axioms Wave56XB2Audit.per_relation_max_bound
#print axioms Wave56XB2Audit.fixed_fiber_up_iff
#print axioms Wave56XB2Audit.floor_blocks_upward
#print axioms Wave56XB2Audit.ceiling_blocks_input
#print axioms Wave56XB2Audit.ceiling_monotone_in_clock
#print axioms Wave56XB2Audit.ceiling_headroom_iff
#print axioms Wave56XB2Audit.clock_grid_blocks_downward
#print axioms Wave56XB2Audit.split_projection_paths
#print axioms Wave56XB2Audit.projected_commutator_leakage
#print axioms Wave56XB2Audit.two_boundary_commutator_leakage
#print axioms Wave56XB2Audit.fixed_axis_trace
#print axioms Wave56XB2Audit.complementary_trace_balance
#print axioms Wave56XB2Audit.projected_zero_residual_forces_edge_balance
#print axioms Wave56XB2Audit.fixed_axis_nonzero
