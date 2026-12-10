/- Pure Init. Exact arithmetic on independently derived finite witnesses. -/
namespace Wave53XB5RegulatorAudit

def ratEq (a b c d : Int) : Prop := b > 0 ∧ d > 0 ∧ a*d = c*b
instance (a b c d : Int) : Decidable (ratEq a b c d) :=
  inferInstanceAs (Decidable (b > 0 ∧ d > 0 ∧ a*d = c*b))

-- Coefficients in the P0,P1,P2 basis. The projected product is scaled by 105.
-- The three structure constants come from projecting x², xP2 and P2².
def star105 (a b : Int × Int × Int) : Int × Int × Int :=
  (105*a.1*b.1 + 35*a.2.1*b.2.1 + 21*a.2.2*b.2.2,
   105*(a.1*b.2.1+a.2.1*b.1) + 42*(a.2.1*b.2.2+a.2.2*b.2.1),
   105*(a.1*b.2.2+a.2.2*b.1) + 30*a.2.2*b.2.2 + 70*a.2.1*b.2.1)

def p1 : Int × Int × Int := (0,1,0)
def p2 : Int × Int × Int := (0,0,1)
def left : Int × Int × Int := star105 (star105 p2 p2) p1
def right : Int × Int × Int := star105 p2 (star105 p2 p1)

theorem p1_square : star105 p1 p1 = (35,0,70) := by decide
theorem p1_times_p2 : star105 p1 p2 = (0,42,0) := by decide
theorem p2_square : star105 p2 p2 = (21,0,30) := by decide
theorem associator_left : left = (0,3465,0) := by decide
theorem associator_right : right = (0,1764,0) := by decide
theorem associator_fraction : ratEq (left.2.1-right.2.1) (105*105) 27 175 := by decide

theorem quartic_deficit : ratEq (3*1225-69*35) (35*1225) 36 1225 := by decide
theorem quartic_relative : ratEq (36*35) (1225*3) 12 35 := by decide
theorem sextic_deficit : ratEq (53*5929-289*1001) (1001*5929) 324 77077 := by decide
theorem octic_relative : ratEq (5184*2431) (8690825*95) 5184 339625 := by decide
theorem sextic_nonunique : 5741*25 < 300125 := by decide
theorem octic_nonunique : 511769*148225 < (3089 : Int)*73530625 := by decide
theorem spin2_crossing_at_l2 : ratEq (70-1) 70 69 70 := by decide
theorem spin2_crossing_at_l3 : ratEq (210-67) 210 143 210 := by decide
theorem einstein_series_difference : ratEq (9*1225-531*35) (35*1225) (-216) 1225 := by decide
theorem strict_half_epsilon_bracket : 13811361*1483712230 < (640097981 : Int)*32013982 := by decide
theorem lower_rung_excluded : 2^20 < 1163623 := by decide
theorem upper_rung_admitted : 1177178 < 2^21 := by decide
theorem measured_scale_order : 4002747383 > 1000000000 := by decide
theorem opposite_flow_arithmetic : (1 : Int)*(-2) < 0 := by decide

#print axioms p1_square
#print axioms p1_times_p2
#print axioms p2_square
#print axioms associator_left
#print axioms associator_right
#print axioms associator_fraction
#print axioms quartic_deficit
#print axioms quartic_relative
#print axioms sextic_deficit
#print axioms octic_relative
#print axioms sextic_nonunique
#print axioms octic_nonunique
#print axioms spin2_crossing_at_l2
#print axioms spin2_crossing_at_l3
#print axioms einstein_series_difference
#print axioms strict_half_epsilon_bracket
#print axioms lower_rung_excluded
#print axioms upper_rung_admitted
#print axioms measured_scale_order
#print axioms opposite_flow_arithmetic

end Wave53XB5RegulatorAudit
