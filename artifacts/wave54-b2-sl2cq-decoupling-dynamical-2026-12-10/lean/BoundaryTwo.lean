/- Natural magnitudes and a signed-path representation of compression.
   An ordered pair (p,n) denotes positive paths minus negative paths. Equality
   of signed sums is checked by adding opposite paths, without group axioms. -/
namespace BoundaryTwo

structure Blocks where
  ii : Nat
  ie : Nat
  ei : Nat
  ee : Nat

def iiPos (x y : Blocks) : Nat := x.ii*y.ii + x.ie*y.ei
def iiNeg (x y : Blocks) : Nat := y.ii*x.ii + y.ie*x.ei
def iePos (x y : Blocks) : Nat := x.ii*y.ie + x.ie*y.ee
def eiPos (x y : Blocks) : Nat := x.ei*y.ii + x.ee*y.ei
def eePos (x y : Blocks) : Nat := x.ei*y.ie + x.ee*y.ee

theorem compression_defect (x y : Blocks) :
    iiPos x y + (y.ie*x.ei + y.ii*x.ii) =
      iiNeg x y + (x.ie*y.ei + x.ii*y.ii) := by
  rw [Nat.add_comm (y.ie*x.ei), Nat.add_comm (x.ie*y.ei)]
  exact Nat.add_comm _ _

theorem edge_corner_defect (x y : Blocks) :
    eePos x y + (y.ee*x.ee + y.ei*x.ie) =
      eePos y x + (x.ee*y.ee + x.ei*y.ie) := by
  rw [Nat.add_comm (y.ee*x.ee), Nat.add_comm (x.ee*y.ee)]
  exact Nat.add_comm _ _

theorem edge_output_path (x y : Blocks) :
    eiPos x y + (y.ee*x.ei + y.ei*x.ii) =
      eiPos y x + (x.ee*y.ei + x.ei*y.ii) := by
  rw [Nat.add_comm (y.ee*x.ei), Nat.add_comm (x.ee*y.ei)]
  exact Nat.add_comm _ _

theorem edge_input_path (x y : Blocks) :
    iePos x y + (y.ie*x.ee + y.ii*x.ie) =
      iePos y x + (x.ie*y.ee + x.ii*y.ie) := by
  rw [Nat.add_comm (y.ie*x.ee), Nat.add_comm (x.ie*y.ee)]
  exact Nat.add_comm _ _

theorem incoming_edge_absent (a b d : Nat) :
    iiPos ⟨a,0,0,0⟩ ⟨b,0,d,0⟩ = a*b := by
  change a*b+0*d = a*b
  rw [Nat.zero_mul, Nat.add_zero]

theorem outgoing_edge_absent (a b c : Nat) :
    eiPos ⟨a,0,0,c⟩ ⟨b,0,0,0⟩ = 0 := by
  change 0*b+c*0 = 0
  rw [Nat.zero_mul, Nat.mul_zero]

theorem diagonal_edge_support (a b c d : Nat) :
    iePos ⟨a,0,0,b⟩ ⟨c,0,0,d⟩ = 0 := by
  change a*0+0*d = 0
  rw [Nat.mul_zero, Nat.zero_mul]

def keep : Bool → Nat → Nat
  | false, _ => 0
  | true, x => x

theorem two_link_taper (a b : Nat) (s t : Bool) :
    keep s a * keep t b = keep (s && t) (a*b) := by
  cases s <;> cases t
  exact Nat.zero_mul _
  exact Nat.zero_mul _
  exact Nat.mul_zero _
  rfl

theorem two_link_cut_left (a b t : Nat) :
    (a*0)*(b*t) = 0 := by
  rw [Nat.mul_zero, Nat.zero_mul]

theorem two_link_cut_right (a b s : Nat) :
    (a*s)*(b*0) = 0 := by
  rw [Nat.mul_zero, Nat.mul_zero]

theorem path_upper_bound (a b A B : Nat) (ha : a ≤ A) (hb : b ≤ B) :
    a*b ≤ A*B := Nat.mul_le_mul ha hb

theorem two_path_upper_bound (a b c d A B C D : Nat)
    (ha : a ≤ A) (hb : b ≤ B) (hc : c ≤ C) (hd : d ≤ D) :
    a*b+c*d ≤ A*B+C*D :=
  Nat.add_le_add (Nat.mul_le_mul ha hb) (Nat.mul_le_mul hc hd)

theorem two_link_contraction (a b : Nat) (s t : Bool) :
    keep s a * keep t b ≤ a*b := by
  rw [two_link_taper]
  cases s <;> cases t
  exact Nat.zero_le _
  exact Nat.zero_le _
  exact Nat.zero_le _
  exact Nat.le_refl _

def sq (a : Nat) : Nat := a*a
def normSq (a b : Nat) : Nat := sq a+sq b

theorem exchange_swap_isometry (a b : Nat) :
    normSq b a = normSq a b := by
  exact Nat.add_comm _ _

theorem exchange_projected_gram (a b : Nat) :
    sq a + sq b = normSq a b := by rfl

theorem exchange_projected_contraction (a b : Nat) :
    sq a ≤ normSq a b := Nat.le_add_right _ _

theorem exchange_shear_defect (s : Nat) :
    normSq s 1 = 1 + sq s := by
  exact Nat.add_comm _ _

theorem exchange_unit_shear_nonunitary :
    1 < normSq 1 1 := by decide

theorem triple_flip_isometry (a b c : Nat) :
    normSq c b + sq a = normSq a b + sq c := by
  change sq c + sq b + sq a = sq a + sq b + sq c
  rw [Nat.add_comm (sq c) (sq b), Nat.add_comm (sq a) (sq b)]
  exact (Nat.add_assoc _ _ _).trans (congrArg _ (Nat.add_comm _ _)) |>.trans
    (Nat.add_assoc _ _ _).symm

def linY : Int := 6*1 + 3*(-4) + 3*2 + 2*(-3) + 6
def cubY : Int := 6*1 + 3*(-64) + 3*8 + 2*(-27) + 216
def colorCub : Int := 2-1-1
def colorSqY : Int := 2-4+2
def weakSqY : Int := 3-3

theorem mixed_gravitational_trace : linY = 0 := by decide
theorem cubic_hypercharge_trace : cubY = 0 := by decide
theorem cubic_color_trace : colorCub = 0 := by decide
theorem mixed_color_trace : colorSqY = 0 := by decide
theorem mixed_weak_trace : weakSqY = 0 := by decide
theorem weak_doublet_parity : (3+1) % 2 = 0 := by decide

theorem trace_repeated_families : 3*linY = 0 ∧ 3*cubY = 0 := by decide
theorem trace_missing_singlet : linY-6 = -6 := by decide

end BoundaryTwo

#print axioms BoundaryTwo.compression_defect
#print axioms BoundaryTwo.edge_corner_defect
#print axioms BoundaryTwo.edge_output_path
#print axioms BoundaryTwo.edge_input_path
#print axioms BoundaryTwo.incoming_edge_absent
#print axioms BoundaryTwo.outgoing_edge_absent
#print axioms BoundaryTwo.diagonal_edge_support
#print axioms BoundaryTwo.two_link_taper
#print axioms BoundaryTwo.two_link_cut_left
#print axioms BoundaryTwo.two_link_cut_right
#print axioms BoundaryTwo.path_upper_bound
#print axioms BoundaryTwo.two_path_upper_bound
#print axioms BoundaryTwo.two_link_contraction
#print axioms BoundaryTwo.exchange_swap_isometry
#print axioms BoundaryTwo.exchange_projected_gram
#print axioms BoundaryTwo.exchange_projected_contraction
#print axioms BoundaryTwo.exchange_shear_defect
#print axioms BoundaryTwo.exchange_unit_shear_nonunitary
#print axioms BoundaryTwo.triple_flip_isometry
#print axioms BoundaryTwo.mixed_gravitational_trace
#print axioms BoundaryTwo.cubic_hypercharge_trace
#print axioms BoundaryTwo.cubic_color_trace
#print axioms BoundaryTwo.mixed_color_trace
#print axioms BoundaryTwo.mixed_weak_trace
#print axioms BoundaryTwo.weak_doublet_parity
#print axioms BoundaryTwo.trace_repeated_families
#print axioms BoundaryTwo.trace_missing_singlet
