/-
Wave 16 Track 16E: exact algebra behind the edge-mode wall response (pure Init, Lean 4.36.0).

Covered (and only this):
  * passivity: |1 - Z|^2 <= |1 + Z|^2  <->  Re Z >= 0, over Int and Rat (Z = x + i y);
  * the matching identity (i w + Lambda)(w + i Lambda) = (w - i Lambda)(i w - Lambda), i.e.
    (i w + Lambda)/(i w - Lambda) = (1 - Z)/(1 + Z) with w Z = i Lambda, in Gaussian-integer components;
  * Ohmic reflectivity (q - p)/(q + p) at gamma = p/q is passive for p, q >= 0;
  * Drude sample gamma = W = 1, wt = 1/2: Z (1 - i/2) = 1 with Z = (4 + 2i)/5, and |R|^2 = 1/17;
  * KMS: Gg (1 - q) = 2 J and Gl (1 - q) = 2 J q force Gl = q Gg for every J (q != 1), so the
    detailed-balance ratio is independent of the spectral weight J; positive samples q = 1/3, q = 3;
  * the truncated echo series identity (1 - R X)(T X + T R X^2 + T R^2 X^3) = T X - T R^3 X^4;
  * the modulus product identity |u v|^2 = |u|^2 |v|^2 (stability bound |L| = |R_bh| |R_w|);
  * a rational stability sample (1 + 3/1000) (9/11)^2 < 1;
  * two-parameter non-uniqueness: gamma = 1/2 and gamma = 1/3 are both passive, share the KMS ratio,
    and give different reflectivities 1/3 and 1/2.
  * reflectivity floor: with Z = g + i h and g >= 0, |R_w|^2 = ((1-g)^2 + h^2)/((1+g)^2 + h^2) is at least
    ((1-g)/(1+g))^2, whatever the dispersive part h (cross-multiplied form);
  * a wall with no dissipation at some frequency (g = 0, e.g. inside the gap of the projector-motivated
    family D) is lossless there, |R_w| = 1, so any |R_bh|^2 = B > 1 at that frequency gives |L|^2 > 1;
  * stability needs dissipation: if |R_bh|^2 = B >= 1 and |L|^2 < 1 then B (1-g)^2 < (1+g)^2, i.e.
    g > gamma_min(w) = (|R_bh| - 1)/(|R_bh| + 1) pointwise on the superradiant band.
Not covered: integrals, Hilbert transforms, analyticity, Paley-Wiener, the Teukolsky exterior,
numerical stability scans, or any statement about full gravitational consistency.
-/

namespace Track16E

/-- complex multiplication on Int pairs -/
def cmul (u v : Int × Int) : Int × Int := (u.1 * v.1 - u.2 * v.2, u.1 * v.2 + u.2 * v.1)

/-- squared modulus on Int pairs -/
def nrm (u : Int × Int) : Int := u.1 * u.1 + u.2 * u.2

theorem passive_int (x y : Int) (hx : 0 ≤ x) :
    (1 - x) * (1 - x) + y * y ≤ (1 + x) * (1 + x) + y * y := by
  have h : (1 + x) * (1 + x) + y * y - ((1 - x) * (1 - x) + y * y) = 4 * x := by grind
  omega

theorem active_int (x y : Int) (hx : x < 0) :
    (1 + x) * (1 + x) + y * y < (1 - x) * (1 - x) + y * y := by
  have h : (1 - x) * (1 - x) + y * y - ((1 + x) * (1 + x) + y * y) = -4 * x := by grind
  omega

theorem passive_iff_rat (x y : Rat) :
    (1 - x) * (1 - x) + y * y ≤ (1 + x) * (1 + x) + y * y ↔ 0 ≤ x := by
  constructor
  · intro h; grind
  · intro h; grind

theorem matching_identity (p q w : Int) :
    cmul (p, w + q) (w - q, p) = cmul (w + q, -p) (-p, w - q) := by
  simp only [cmul, Prod.mk.injEq]
  constructor <;> grind

theorem ohmic_passive (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (q - p) * (q - p) ≤ (q + p) * (q + p) := by
  have h : (q + p) * (q + p) - (q - p) * (q - p) = 4 * (p * q) := by grind
  have hpq : 0 ≤ p * q := Int.mul_nonneg hp hq
  omega

theorem ohmic_samples :
    ((2 : Int) - 1) * 3 = 1 * (2 + 1) ∧ ((3 : Int) - 1) * 2 = 1 * (3 + 1) ∧ ((1 : Int) - 1) = 0 := by decide

/-- Drude gamma = W = 1 at wt = 1/2: Z = (4 + 2i)/5 satisfies Z (1 - i/2) = 1, i.e. (4 + 2i)(2 - i) = 10. -/
theorem drude_Z_sample : cmul (4, 2) (2, -1) = (10, 0) := by decide

/-- R = (1 - Z)/(1 + Z) = (1 - 2i)/(9 + 2i): 17 |1 - 2i|^2 = |9 + 2i|^2 = 85, so |R|^2 = 1/17. -/
theorem drude_R_sample : 17 * nrm (1, -2) = nrm (9, 2) ∧ nrm (9, 2) = 85 := by decide

theorem kms_ratio (q J Gg Gl : Rat) (hD : 1 - q ≠ 0) (hg : Gg * (1 - q) = 2 * J)
    (hl : Gl * (1 - q) = 2 * J * q) : Gl = q * Gg := by
  have h0 : (Gl - q * Gg) * (1 - q) = 0 := by grind
  rcases Rat.mul_eq_zero.mp h0 with h | h
  · grind
  · exact absurd h hD

/-- normal regime q = e^{-beta wt} = 1/3 (wt > 0), J = 1: Gg = 3, Gl = 1. -/
theorem kms_sample_normal : (3 : Rat) * (1 - 1/3) = 2 * 1 ∧ (1 : Rat) * (1 - 1/3) = 2 * 1 * (1/3) := by
  constructor <;> grind

/-- superradiant regime q = 3 (wt < 0), J = 1: both Wightman weights stay positive, Gg = 1, Gl = 3. -/
theorem kms_sample_superradiant :
    (-1 : Rat) * (1 - 3) = 2 * 1 ∧ (-3 : Rat) * (1 - 3) = 2 * 1 * 3 ∧ (0 : Rat) < 1 ∧ (0 : Rat) < 3 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

theorem echo_series (T R X : Int) :
    (1 - R * X) * (T * X + T * R * X ^ 2 + T * R ^ 2 * X ^ 3) = T * X - T * R ^ 3 * X ^ 4 := by
  grind

theorem modulus_product (a b c d : Int) :
    nrm (cmul (a, b) (c, d)) = nrm (a, b) * nrm (c, d) := by
  simp only [nrm, cmul]
  grind

/-- |R_bh|^2 <= 1 + 3/1000 (0.3% amplification) and |R_w| = 9/11 (Ohmic gamma = 1/10):
    1003 * 81 < 1000 * 121. -/
theorem stability_sample : (1003 : Int) * 81 < 1000 * 121 := by decide

theorem nonunique_ohmic :
    ∃ p1 q1 p2 q2 : Int, 0 ≤ p1 ∧ 0 < q1 ∧ 0 ≤ p2 ∧ 0 < q2 ∧
      (q1 - p1) * (q1 - p1) ≤ (q1 + p1) * (q1 + p1) ∧
      (q2 - p2) * (q2 - p2) ≤ (q2 + p2) * (q2 + p2) ∧
      (q1 - p1) * (q2 + p2) ≠ (q2 - p2) * (q1 + p1) := by
  exact ⟨1, 2, 1, 3, by decide, by decide, by decide, by decide, by decide, by decide, by decide⟩

theorem kms_blind_to_weight (q J1 J2 G1 L1 G2 L2 : Rat) (hD : 1 - q ≠ 0)
    (h1 : G1 * (1 - q) = 2 * J1) (h2 : L1 * (1 - q) = 2 * J1 * q)
    (h3 : G2 * (1 - q) = 2 * J2) (h4 : L2 * (1 - q) = 2 * J2 * q) :
    L1 = q * G1 ∧ L2 = q * G2 :=
  ⟨kms_ratio q J1 G1 L1 hD h1 h2, kms_ratio q J2 G2 L2 hD h3 h4⟩

theorem sq_nonneg_rat (h : Rat) : 0 ≤ h * h := by
  rcases (Rat.le_total : (0 : Rat) ≤ h ∨ h ≤ 0) with hh | hh
  · exact Rat.mul_nonneg hh hh
  · have : 0 ≤ -h := by grind
    have h2 := Rat.mul_nonneg this this
    grind

/-- |R_w|^2 >= ((1 - g)/(1 + g))^2 for Z = g + i h, g >= 0 (cross-multiplied). -/
theorem reflectivity_floor (g h : Rat) (hg : 0 ≤ g) :
    (1 - g) * (1 - g) * ((1 + g) * (1 + g) + h * h) ≤ (1 + g) * (1 + g) * ((1 - g) * (1 - g) + h * h) := by
  have hh := sq_nonneg_rat h
  have hp : 0 ≤ g * (h * h) := Rat.mul_nonneg hg hh
  grind

/-- g = 0: numerator and denominator of |R_w|^2 coincide, so the wall is lossless. -/
theorem gapped_wall_lossless (h : Rat) :
    (1 - 0) * (1 - 0) + h * h = (1 + 0) * (1 + 0) + h * h := by grind

/-- g = 0 and |R_bh|^2 = B > 1: |L|^2 = B |R_w|^2 > 1 (cross-multiplied). -/
theorem gapped_wall_unstable (h B : Rat) (hB : 1 < B) :
    (1 + 0) * (1 + 0) + h * h < B * ((1 - 0) * (1 - 0) + h * h) := by
  have hh := sq_nonneg_rat h
  have hp : 0 ≤ (B - 1) * (h * h) := Rat.mul_nonneg (by grind) hh
  grind

/-- B >= 1 and B |R_w|^2 < 1 force B (1 - g)^2 < (1 + g)^2: dissipation above gamma_min is necessary. -/
theorem stability_needs_dissipation (g h B : Rat) (hB : 1 ≤ B)
    (hstab : B * ((1 - g) * (1 - g) + h * h) < (1 + g) * (1 + g) + h * h) :
    B * ((1 - g) * (1 - g)) < (1 + g) * (1 + g) := by
  have hp : 0 ≤ (B - 1) * (h * h) := Rat.mul_nonneg (by grind) (sq_nonneg_rat h)
  grind

end Track16E

#print axioms Track16E.passive_int
#print axioms Track16E.active_int
#print axioms Track16E.passive_iff_rat
#print axioms Track16E.matching_identity
#print axioms Track16E.ohmic_passive
#print axioms Track16E.ohmic_samples
#print axioms Track16E.drude_Z_sample
#print axioms Track16E.drude_R_sample
#print axioms Track16E.kms_ratio
#print axioms Track16E.kms_sample_normal
#print axioms Track16E.kms_sample_superradiant
#print axioms Track16E.echo_series
#print axioms Track16E.modulus_product
#print axioms Track16E.stability_sample
#print axioms Track16E.nonunique_ohmic
#print axioms Track16E.kms_blind_to_weight
#print axioms Track16E.sq_nonneg_rat
#print axioms Track16E.reflectivity_floor
#print axioms Track16E.gapped_wall_lossless
#print axioms Track16E.gapped_wall_unstable
#print axioms Track16E.stability_needs_dissipation
