import Init

set_option warningAsError true

namespace Track15E

theorem trace_cyclic_two (a b c d e f g h : Int) :
    a*e + b*g + c*f + d*h = e*a + f*c + g*b + h*d := by
  grind

theorem real_trace_gram_two (a b c d : Int) :
    0 ≤ a*a + b*b + c*c + d*d := by
  have sq (x : Int) : 0 ≤ x*x := by
    by_cases h : 0 ≤ x
    · exact Int.mul_nonneg h h
    · have hn : 0 ≤ -x := by omega
      have hn2 := Int.mul_nonneg hn hn
      have heq : (-x)*(-x) = x*x := by grind
      rwa [heq] at hn2
  have ha := sq a
  have hb := sq b
  have hc := sq c
  have hd := sq d
  omega

theorem su2_quartic_support (a b c : Int) :
    2*(a+b+c)^2 - 6*(a*b+a*c+b*c) =
      (a-b)^2 + (a-c)^2 + (b-c)^2 := by
  grind

def pfFour (a b c d e f : Int) : Int := a*f-b*e+c*d

theorem pf_four_square (a b c d e f : Int) :
    pfFour a b c d e f ^ 2 =
      a*a*f*f + b*b*e*e + c*c*d*d -
      2*a*b*e*f + 2*a*c*d*f - 2*b*c*d*e := by
  unfold pfFour
  grind

theorem pf_four_euler (a b c d e f : Int) :
    a*f + b*(-e) + c*d + d*c + e*(-b) + f*a = 2*pfFour a b c d e f := by
  unfold pfFour
  grind

theorem real_moment_obstruction (momentImag : Int) (href : momentImag ≠ 0)
    (hreal : momentImag = 0) : False := href hreal

theorem radial_upper (ms q : Int) (hq : 0 ≤ q) (ward : ms + 2*q = 27) :
    ms ≤ 27 := by omega

theorem radial_certificate_at_unit_mass (s q s2 qs : Int)
    (support : 3*q ≤ 2*s2) (hq : 0 ≤ qs)
    (ward0 : s + 2*q = 27) (ward1 : s2 + 2*qs = 28*s) :
    81 ≤ 115*s := by
  omega

theorem relaxation_nonphantom (gamma excess : Int)
    (g : 0 ≤ gamma) (e : 0 ≤ excess) : 0 ≤ gamma*excess :=
  Int.mul_nonneg g e

theorem thaw_positive_slope_factor (a t : Int) (ha : 0 < a) (ht : 0 ≤ t) :
    0 < 3*a+4*t := by omega

theorem freezing_derivative_split (g p e h : Int) :
    g*e*(1-p)-g*e*h = g*e*(1-p-h) := by grind

theorem nonincreasing_hubble (m r d wplus : Int)
    (nec : -3*m-4*r ≤ 3*d*wplus) :
    -(3*m+4*r+3*d*wplus) ≤ 0 := by omega

theorem matter_only_floor (m dw : Int) :
    -(m+dw) ≤ 0 ↔ -m ≤ dw := by omega

theorem projector_complement (p x y : Int) (hp : p=0 ∨ p=1) :
    (p*x)*(p*y)+((1-p)*x)*((1-p)*y)=x*y := by
  cases hp with
  | inl h => simp [h]
  | inr h => simp [h]

theorem pauli_lubanski_lift (ch sh m jCasimir : Int)
    (boostNorm : ch^2-sh^2=1) :
    (m^2*jCasimir)*(sh^2-ch^2) = -(m^2*jCasimir) := by
  have hd : sh^2 - ch^2 = -1 := by omega
  rw [hd]
  grind

#print axioms trace_cyclic_two
#print axioms real_trace_gram_two
#print axioms su2_quartic_support
#print axioms pf_four_square
#print axioms pf_four_euler
#print axioms real_moment_obstruction
#print axioms radial_upper
#print axioms radial_certificate_at_unit_mass
#print axioms relaxation_nonphantom
#print axioms thaw_positive_slope_factor
#print axioms freezing_derivative_split
#print axioms nonincreasing_hubble
#print axioms matter_only_floor
#print axioms projector_complement
#print axioms pauli_lubanski_lift

end Track15E
