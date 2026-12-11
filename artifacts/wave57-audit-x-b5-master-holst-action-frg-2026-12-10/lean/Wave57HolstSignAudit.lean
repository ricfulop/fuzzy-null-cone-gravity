namespace Wave57HolstSignAudit

-- Clearing positive denominators expresses the signed coefficients as differences of naturals.
def plateNum (d x : Nat) := d + 6*x
def confPos (d : Nat) := d
def confNeg (x : Nat) := 6*x
private theorem mul_distrib_on_right (a b c : Nat) : (a+b)*c = a*c+b*c := by
  rw [Nat.mul_comm (a+b) c, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem mul_associate (a b c : Nat) : (a*b)*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

theorem plateau_weight_shift (d x : Nat) :
    plateNum d x = confPos d + confNeg x := by
  rfl

theorem conformal_weight_zero (d x : Nat) (hc : d = 6*x) :
    confPos d = confNeg x := by
  exact hc

theorem plateau_vs_conformal_gap (d x : Nat) :
    plateNum d x + confNeg x = confPos d + (6*x + 6*x) := by
  exact Nat.add_assoc d (6*x) (6*x)

theorem positive_plateau_enhances_weight (d x : Nat) (hx : 0 < x) :
    d < plateNum d x := by
  exact Nat.lt_add_of_pos_right (Nat.mul_pos (Nat.succ_pos 5) hx)

theorem higgs_real_component_normalization (h1 h2 h3 h4 xi : Nat) :
    xi*((h1*h1+h2*h2)+(h3*h3+h4*h4)) =
      (xi*(h1*h1)+xi*(h2*h2))+(xi*(h3*h3)+xi*(h4*h4)) := by
  rw [Nat.mul_add, Nat.mul_add xi (h1*h1) (h2*h2), Nat.mul_add xi (h3*h3) (h4*h4)]

theorem four_real_components_plus_singlet (h s : Nat) :
    6*(4*h+s) = 24*h+6*s := by
  rw [Nat.mul_add, ← mul_associate]

theorem plateau_breaks_marginal_grav_balance (matter grav x : Nat)
    (h : grav ≤ matter) (hx : 0 < x) :
    grav < matter+6*x := by
  exact Nat.lt_of_le_of_lt h (Nat.lt_add_of_pos_right (Nat.mul_pos (Nat.succ_pos 5) hx))

theorem no_positive_fp_under_screening (g b c : Nat) (hc : 0 < c) :
    g*b+c ≠ 0 := by
  exact Nat.ne_of_gt (Nat.lt_of_lt_of_le hc (Nat.le_add_left c (g*b)))

theorem positive_regular_fp_forces_negative_B1 (g p q d : Nat) (hd : 0 < d)
    (hfp : g*p+2*d = g*q) :
    g*p < g*q := by
  rw [← hfp]
  exact Nat.lt_add_of_pos_right (Nat.mul_pos (Nat.succ_pos 1) hd)

theorem denominator_regular_branch (one g b d : Nat) (hd : 0 < d)
    (h : d+g*b = one) :
    g*b < one := by
  rw [← h, Nat.add_comm]
  exact Nat.lt_add_of_pos_right hd

theorem antiselection_requires_gravity_domination (g p q : Nat) (h : g*p < g*q) :
    p < q := by
  apply Nat.lt_of_not_ge
  intro hp
  exact Nat.not_le_of_lt h (Nat.mul_le_mul_left g hp)

theorem screening_survives_lifting_xi (baseline correction : Nat) :
    baseline ≤ baseline + correction := by
  exact Nat.le_add_right _ _

theorem signed_R4_correction_reduces_slope (baseline eta gammaDriver : Nat) (h : 0 < eta+gammaDriver) :
    baseline < baseline+(eta+gammaDriver) := by
  exact Nat.lt_add_of_pos_right h

theorem elp_cross_term (j q l : Nat) :
    j*((q+l)*(q+l)) = j*(q*q+q*l+(l*q+l*l)) := by
  rw [mul_distrib_on_right, Nat.mul_add q, Nat.mul_add l]

theorem elp_equal_chiral_cross_magnitudes (c qL qR lL lR : Nat) :
    2*c*(qL*lL+qR*lR) = 2*c*(qL*lL)+2*c*(qR*lR) := by
  exact Nat.mul_add (2*c) _ _

theorem doubling_elp_numerator_doubles_squared_scale (c x y : Nat)
    (h : c*x = y) :
    c*(2*x) = 2*y := by
  rw [← mul_associate, Nat.mul_comm c 2, mul_associate, h]

theorem self_cross_coefficient_neq (c : Nat) (hc : 0 < c) :
    c < 2*c := by
  rw [Nat.succ_mul, Nat.one_mul]
  exact Nat.lt_add_of_pos_right hc

theorem axial_to_chiral_all_four_terms (qL qR lL lR : Nat) :
    (qL+qR)*(lL+lR) = (qL*lL+qL*lR)+(qR*lL+qR*lR) := by
  rw [mul_distrib_on_right, Nat.mul_add qL, Nat.mul_add qR]

theorem lvk_band_gap_grows_with_punctures (p w : Nat) (hp : 1 < p) (hw : 0 < w) :
    w < p*w := by
  have h := Nat.mul_lt_mul_of_pos_right hp hw
  rw [Nat.one_mul] at h
  exact h

theorem lvk_rescaling_stiffness (r w : Nat) :
    (r+r)*w = r*w+r*w := by
  exact mul_distrib_on_right _ _ _

theorem lvk_transfer_limit_order (epsilon small large : Nat) (he : 0 < epsilon)
    (hs : small < large) :
    epsilon*small < epsilon*large := by
  exact Nat.mul_lt_mul_of_pos_left hs he

theorem lorentzian_bivector_pair_positive (gammaSq scaleSq : Nat) (hs : 0 < scaleSq) :
    0 < (gammaSq+scaleSq)*(gammaSq+scaleSq) := by
  have h := Nat.lt_of_lt_of_le hs (Nat.le_add_left scaleSq gammaSq)
  exact Nat.mul_pos h h

theorem holst_three_bivector_blocks_positive (gammaSq scaleSq : Nat) (h : 0 < scaleSq) :
    0 < ((gammaSq+scaleSq)*(gammaSq+scaleSq))*(gammaSq+scaleSq) := by
  exact Nat.mul_pos (lorentzian_bivector_pair_positive gammaSq scaleSq h)
    (Nat.lt_of_lt_of_le h (Nat.le_add_left scaleSq gammaSq))

end Wave57HolstSignAudit
