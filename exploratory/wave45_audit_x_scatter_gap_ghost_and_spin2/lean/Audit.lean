open Lean.Grind

namespace ScatterAudit

theorem laurent_clear {R : Type} [CommRing R] (s p g : R)
    (h : (1 - s*p)*g = p) :
    (1 - s*p)*(1 + s*g) = 1 := by
  grind

theorem laurent_second {R : Type} [CommRing R] (p q : R) :
    (q + p*p) - p*p = q := by
  grind

theorem moment_match {R : Type} [CommRing R] (a b c x y z u v w : R)
    (h0 : x = u) (h1 : y = v) (h2 : z = w) :
    a*x + b*y + c*z = a*u + b*v + c*w := by
  rw [h0, h1, h2]

theorem shifted_factor {R : Type} [CommRing R] (a z : R) :
    (a*a-z*z)-(a*a-1) = 1-z*z := by
  grind

theorem division_remainder {R : Type} [CommRing R] (a z q r p : R)
    (h : p = (a*a-z*z)*q + r) :
    (a*a-z*z)*p - (a*a-1)*p =
    (a*a-z*z)*(p-(a*a-1)*q) - (a*a-1)*r := by
  grind

theorem first_level_negative (a q : Rat) (ha : 1 < a) (hq : 0 < q) :
    -(a*a-1)*q < 0 := by
  have hm := Rat.mul_lt_mul_of_pos_left ha (show 0 < a by grind)
  have hd : 0 < a*a-1 := by grind
  have hp := Rat.mul_lt_mul_of_pos_left hd hq
  grind

theorem no_two_empty_spins (x d e : Rat) (hne : d ≠ e)
    (hd : x = d) (he : x = e) : False := by
  exact hne (hd.symm.trans he)

theorem sum_square_identity {R : Type} [CommRing R] (x d e : R) :
    2*((x-d)^2+(x-e)^2) = (2*x-d-e)^2+(d-e)^2 := by
  grind

theorem two_spin_exact : ((25 : Rat)/3)^2/4 = 625/36 := by
  grind

theorem photon_taylor_from_weight : (75 : Rat)/8 * 3 * (4/15)^2 = 2 := by
  grind

theorem hybrid_flip_taylor : (1 : Rat)/5 * 2 = 2/5 := by
  grind

theorem mixed_cancellation {R : Type} [Field R] (f d inv : R)
    (h : d*inv = 1) : f - (f*d)*inv = 0 := by
  grind

theorem second_sheet_density_pole : (1 : Rat)/25 = (1/5)^2 := by
  grind

theorem elastic_no_absorption (r : Rat) (hr : 0 < r) :
    2*0-r*r < 0 := by
  have h := Rat.mul_lt_mul_of_pos_left hr hr
  grind

end ScatterAudit

namespace ScatterAudit

theorem level_two_missing_factor :
    ((1 : Rat)/2)*(3/8)*(1/2) = 2*(3/64) := by
  grind

theorem level_two_unsubtracted_pole : (3 : Rat)/32-3/64 = 3/64 := by
  grind

end ScatterAudit
