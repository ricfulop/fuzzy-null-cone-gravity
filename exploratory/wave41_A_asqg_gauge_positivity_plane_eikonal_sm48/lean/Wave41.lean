import Init

namespace Wave41

def disc (a b : Rat) : Rat :=
  4*a^2 - 8*a*(b^2 - 3*b + 3) + (b^2 - 3)^2

def traceHalf (a b : Rat) : Rat := 2*a - b^2 + 3

def polePoly (a b r : Rat) : Rat :=
  (b-3)^2 * r^2 - 2*traceHalf a b*r + 4*a

theorem photon_two_halfplanes (c1 c2 : Int) :
    (4*c1+3*c2 > 4*c1+c2 ∧ 4*c1+3*c2 > -(4*c1+c2)) ↔
    (c2 > 0 ∧ 2*c1+c2 > 0) := by
  omega

theorem scalar_discriminant_factored (a b : Rat) :
    disc a b = 4*(a-(b^2-3*b+3))^2 - 3*(b-1)^2*(b-3)^2 := by
  unfold disc
  grind

theorem scalar_discriminant_product (a b : Rat) :
    (traceHalf a b)^2 - disc a b = 4*a*(b-3)^2 := by
  unfold traceHalf disc
  grind

theorem tt_pole_characteristic (a b : Rat) :
    polePoly a b 1 = 3*(b-1)^2 := by
  unfold polePoly traceHalf
  grind

theorem harmonic_beta_scalar_factor (a r : Rat) :
    polePoly a 1 r = 4*(r-1)*(r-a) := by
  unfold polePoly traceHalf
  grind

theorem landau_match_at_beta_one (b : Rat) :
    2*(3-b^2) - (b-3)^2 = -3*(b-1)^2 := by
  grind

theorem single_tt_match_requires_beta_one (a b : Rat) (h : polePoly a b 1 = 0) :
    b = 1 := by
  have hz : 3*(b-1)^2 = 0 := (tt_pole_characteristic a b).symm.trans h
  grind

theorem double_tt_match_requires_harmonic (a b : Rat) (h : polePoly a b 1 = 0)
    (htrace : traceHalf a b = (b-3)^2) : a = 1 ∧ b = 1 := by
  have hb := single_tt_match_requires_beta_one a b h
  subst b
  unfold traceHalf at htrace
  grind

def knorrTTShifted (x : Rat) : Rat :=
  90*x^4 - 315*x^3 + 255*x^2 + 55*x + 249

def knorrScalarPolynomial (x : Rat) : Rat :=
  225*x^4 - 717*x^3 + 879*x^2 - 455*x + 110

theorem shifted_tt_square_decomposition (x : Rat) :
    8*knorrTTShifted x =
      720*(x^2-(7/4)*x-1)^2 + 1275*x^2 - 2080*x + 1272 := by
  unfold knorrTTShifted
  grind

theorem scalar_square_decomposition (x : Rat) :
    100*knorrScalarPolynomial x =
      (150*x^2-239*x+75)^2 + 8279*x^2 - 9650*x + 5375 := by
  unfold knorrScalarPolynomial
  grind

theorem both_residual_discriminants_negative :
    (2080 : Int)^2 < 4*1275*1272 ∧ (9650 : Int)^2 < 4*8279*5375 := by
  decide

private theorem square_nonnegative (v : Rat) : 0 ≤ v^2 := by
  rcases Rat.nonneg_total v with hv | hv
  · exact Rat.pow_nonneg hv
  · have hh : 0 ≤ (-v)^2 := Rat.pow_nonneg hv
    have heq : (-v)^2 = v^2 := by grind
    exact heq ▸ hh

theorem shifted_tt_strictly_positive (x : Rat) : 0 < knorrTTShifted x := by
  have h := shifted_tt_square_decomposition x
  have hsq := square_nonnegative (x^2-(7/4)*x-1)
  have hres := square_nonnegative (1275*x-1040)
  have hid : 1275*(1275*x^2-2080*x+1272) = (1275*x-1040)^2+540200 := by grind
  grind

theorem scalar_polynomial_strictly_positive (x : Rat) : 0 < knorrScalarPolynomial x := by
  have h := scalar_square_decomposition x
  have hsq := square_nonnegative (150*x^2-239*x+75)
  have hres := square_nonnegative (16558*x-9650)
  have hid : 33116*(8279*x^2-9650*x+5375) = (16558*x-9650)^2+84876000 := by grind
  grind

theorem wrapping_vertex (x : Rat) :
    -12*x^2 + 192*x + 215 = 983 - 12*(x-8)^2 := by
  grind

theorem wrapping_pair :
    -12*(1 : Rat)^2 + 192*1 + 215 = 395 ∧
    -12*(1/2 : Rat)^2 + 192*(1/2) + 215 = 308 := by
  grind

theorem minimal_yukawa_sign (n d : Int) (hd : d > 0) (hkl : n ≤ 2*d) :
    1008*d - 468*n ≥ 72*d ∧ 1008*d - 468*n > 0 ∧ 6*d - n ≥ 4*d := by
  omega

theorem minimal_yukawa_root_and_gap :
    (1008 : Int)*13 - 468*28 = 0 ∧ (28 : Int) - 2*13 = 2 := by
  decide

theorem crossed_exchange_kernel (s t : Rat) :
    s^2 - 4*s*(-s-t) + (-s-t)^2 - t^2 = 6*s*(s+t) := by
  grind

theorem no_smearing_exponent_in_four (a : Rat) :
    ¬ (0 < a ∧ a ≤ (4 : Rat)-4) := by
  grind

theorem matter_and_photon_benchmarks :
    (4 : Rat)/120 + 48/40 + 12/10 = 73/30 ∧
    -(4 : Rat)/60 + 24*(3/40) + 12*(3/10) = 16/3 ∧
    8*(-69/100 : Rat) + 4*(262/100) = 124/25 := by
  grind

theorem pinned_a1c_coefficient :
    (-26 : Int)*125 < -3243 ∧ (-3243 : Int) < -25*125 := by
  decide

end Wave41
