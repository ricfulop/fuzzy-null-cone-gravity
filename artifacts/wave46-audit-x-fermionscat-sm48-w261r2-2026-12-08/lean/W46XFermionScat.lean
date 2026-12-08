/-
W46-XFERMIONSCAT audit certificate (Lean 4.36.0, pure Init, no imports).

Exact rational and algebraic kernels of the W46-XFERMIONSCAT audit of W45-FERMIONSCAT (audited commit
6578ac8c). The audit's floating-point and mpmath computations are not formalised here. These theorems check
only the exact arithmetic that its classifications use:
  1. the W26-1R2 rn_wgc_5x5 wall: slope exactly 780, the wall equation and its unit shift;
  2. the F2 reducer flip: W45's clause "matched 5x5 margin > strict 5x5 margin" holds exactly when the matched
     c_hh is positive, so it fails for the faithful c_hh (zero); slot and coefficient dimensions differ;
  3. the J = 2 annihilation matrix: the W45 committed signs give determinant 144 (units 1/120^3) and a positive
     three-cycle, which no negative rank-one matrix has; the audit signs give a rank-one matrix;
  4. species traces c_W(SM48) = 73/30, c_W(N_f = 48) = 6/5 and the squared ceiling ratio 36/73;
  5. baryon and lepton numbers: QQQL and u^c u^c d^c e^c carry B = L = +1 and -1, while every annihilation and
     elastic structure of the W45 amplitude carries Delta B = Delta L = 0;
  6. Virasoro-Shapiro level residues at theta = 1/7 for n = 1..4 and their ratio n^3 theta (1 - theta);
  7. the arithmetic of three audit classifications (a resolved dense-alpha violation, the alpha_max = 100.5
     ceiling shift and the Taylor-moment accuracy gap) and the sign of the s = mu^2 regulator residue.
-/

namespace W46XFermionScat

/-! ## 0. Helpers -/

theorem sq_nonneg' (x : Rat) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Rat.mul_nonneg hx hx
  · have hn : 0 ≤ -x := by grind
    have hm : 0 ≤ (-x) * (-x) := Rat.mul_nonneg hn hn
    grind

theorem pos_mul_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have h := Rat.mul_lt_mul_of_pos_left hb ha
  grind

/-! ## 1. W26-1R2 rn_wgc_5x5 wall (certified coefficients +1/25 for c_4psi, -1/19500 for |c_hpsi|) -/

/-- The binding slope d|c_hpsi|_max / d c_4psi of the rn_wgc_5x5 margin is exactly 780. -/
theorem wall_slope_exact : ((1 : Rat) / 25) / ((1 : Rat) / 19500) = 780 := by decide +kernel

/-- rn_wgc_5x5 margin as a function of c_4psi and |c_hpsi| at fixed remaining terms `base`. -/
def margin5 (base c4 h : Rat) : Rat := base + (1 / 25) * c4 - (1 / 19500) * h

/-- The wall: the margin vanishes exactly on |c_hpsi| = 19500 base + 780 c_4psi. -/
theorem wall_zero_iff (base c4 h : Rat) : margin5 base c4 h = 0 ↔ h = 19500 * base + 780 * c4 := by
  unfold margin5
  constructor <;> intro hm <;> grind

/-- One unit of c_4psi moves the wall by exactly 780 units of |c_hpsi|. -/
theorem wall_unit_shift (base c4 : Rat) :
    (19500 * base + 780 * (c4 + 1)) - (19500 * base + 780 * c4) = 780 := by grind

/-! ## 2. The F2 flip of the W45 reducer -/

/-- c_hh enters rn_wgc_5x5 with the certified coefficient +3/25. -/
def withChh (m c : Rat) : Rat := m + (3 / 25) * c

/-- W45 requires the matched-mode 5x5 margin to exceed the strict-mode margin (p3_live_w261r2_scoring.py:652-654).
    That holds exactly when the matched c_hh is strictly positive. -/
theorem strict_improvement_iff (m c : Rat) : m < withChh m c ↔ 0 < c := by
  unfold withChh
  constructor <;> intro h <;> grind

/-- Repaired matched mode feeds the s^2 coefficient of the subtracted hh amplitude, which is 0, so the clause
    fails for every base margin. -/
theorem strict_improvement_fails_when_repaired (m : Rat) : ¬ (m < withChh m 0) := by
  unfold withChh
  grind

/-- With the repaired (zero) c_hh the matched margin equals the strict margin. -/
theorem matched_equals_strict_when_repaired (m : Rat) : withChh m 0 = m := by
  unfold withChh
  grind

/-- Powers of (M, M_P) of the c_hh slot, measured from the gate echo: M^-2 M_P^-2. -/
def slotChh : Int × Int := (-2, -2)

/-- Powers of (M, M_P) of the R^4 coefficient g_0 that W45 feeds in matched mode: M^-6 M_P^-2. -/
def coeffR4 : Int × Int := (-6, -2)

theorem matched_input_dimension_mismatch : slotChh ≠ coeffR4 := by decide

/-- Under M -> lambda M the matched input moves against its slot by lambda^4. -/
theorem matched_input_scaling_exponent : slotChh.1 - coeffR4.1 = 4 := by decide

/-! ## 3. The J = 2 annihilation matrix (units 1/120, basis: real scalar, Weyl fermion, vector) -/

/-- Determinant of the symmetric matrix [[a, d, e], [d, b, f], [e, f, c]]. -/
def det3 (a b c d e f : Rat) : Rat :=
  a * (b * c - f * f) - d * (d * c - f * e) + e * (d * f - b * e)

/-- W45 committed matrix (sm48_chiral_content.json): diagonal -1, -3, -12, t_sf = r, t_sv = -2 r, t_vf = -6.
    As a polynomial identity in r its determinant is 48 r^2. No rational r has r^2 = 3, so the value at
    r = sqrt 3 is checked exactly in Q(sqrt 3) below (`w45_hw_det_sqrt3`). -/
theorem w45_hw_det_poly (r : Rat) : det3 (-1) (-3) (-12) r (-2 * r) (-6) = 48 * (r * r) := by
  unfold det3
  grind

/-- The audit matrix differs only in the sign of t_vf (+6); it is singular for every r. -/
theorem audit_hw_det (r : Rat) : det3 (-1) (-3) (-12) r (-2 * r) 6 = 0 := by
  unfold det3
  grind

/-- Every 2 x 2 minor of the audit matrix is a multiple of 3 - r^2, so all of them vanish at r^2 = 3. -/
theorem audit_hw_minors_poly (r : Rat) :
    (-1) * (-3) - r * r = 3 - r * r ∧ (-1) * (-12) - (-2 * r) * (-2 * r) = 4 * (3 - r * r)
    ∧ (-3) * (-12) - 6 * 6 = 0 ∧ (-1) * 6 - r * (-2 * r) = -2 * (3 - r * r)
    ∧ r * 6 - (-3) * (-2 * r) = 0 ∧ r * (-12) - 6 * (-2 * r) = 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> grind

/-- In a negative rank-one matrix -v v^T the three-cycle of off-diagonal entries multiplies to -(v1 v2 v3)^2. -/
theorem neg_rank_one_cycle_nonpos (x y z : Rat) : (-(x * y)) * (-(y * z)) * (-(z * x)) ≤ 0 := by
  have h : (-(x * y)) * (-(y * z)) * (-(z * x)) = -((x * y * z) * (x * y * z)) := by grind
  have s := sq_nonneg' (x * y * z)
  grind

theorem sq_pos_of_ne_zero' (x : Rat) (hx : x ≠ 0) : 0 < x * x := by
  by_cases hp : 0 < x
  · exact pos_mul_pos hp hp
  · have hn : 0 < -x := by grind
    have hm : 0 < (-x) * (-x) := pos_mul_pos hn hn
    grind

/-- The W45 committed off-diagonals (r, -2 r, -6) cannot come from a negative rank-one matrix -v v^T: their
    three-cycle product r * (-6) * (-2 r) = 12 r^2 is positive. Lean checks this for every nonzero rational r;
    the proof uses only ordered-field steps, which hold equally at r = sqrt 3. -/
theorem w45_hw_not_neg_rank_one (r : Rat) (hr0 : r ≠ 0) :
    ¬ ∃ x y z : Rat, -(x * y) = r ∧ -(y * z) = -6 ∧ -(z * x) = -2 * r := by
  intro ⟨x, y, z, h1, h2, h3⟩
  have hc := neg_rank_one_cycle_nonpos x y z
  rw [h1, h2, h3] at hc
  have hp := sq_pos_of_ne_zero' r hr0
  grind

/-- Exact arithmetic in Q(sqrt 3): the pair (p, q) stands for p + q sqrt 3. -/
structure Q3 where
  p : Rat
  q : Rat
  deriving DecidableEq

def Q3.ofRat (x : Rat) : Q3 := ⟨x, 0⟩
def Q3.add (x y : Q3) : Q3 := ⟨x.p + y.p, x.q + y.q⟩
def Q3.neg (x : Q3) : Q3 := ⟨-x.p, -x.q⟩
def Q3.sub (x y : Q3) : Q3 := Q3.add x (Q3.neg y)
def Q3.mul (x y : Q3) : Q3 := ⟨x.p * y.p + 3 * (x.q * y.q), x.p * y.q + x.q * y.p⟩

/-- sqrt 3 and its square. -/
def s3 : Q3 := ⟨0, 1⟩

theorem s3_sq : Q3.mul s3 s3 = Q3.ofRat 3 := by decide +kernel

/-- `det3` over Q(sqrt 3). -/
def det3Q (a b c d e f : Q3) : Q3 :=
  Q3.add (Q3.sub (Q3.mul a (Q3.sub (Q3.mul b c) (Q3.mul f f))) (Q3.mul d (Q3.sub (Q3.mul d c) (Q3.mul f e))))
    (Q3.mul e (Q3.sub (Q3.mul d f) (Q3.mul b e)))

/-- At r = sqrt 3 the W45 committed matrix has determinant exactly 144 (units 1/120^3), so it has rank three
    and no rank-one factorisation. -/
theorem w45_hw_det_sqrt3 :
    det3Q (Q3.ofRat (-1)) (Q3.ofRat (-3)) (Q3.ofRat (-12)) s3 ⟨0, -2⟩ (Q3.ofRat (-6)) = Q3.ofRat 144 := by
  decide +kernel

/-- At r = sqrt 3 the audit matrix is singular. -/
theorem audit_hw_det_sqrt3 :
    det3Q (Q3.ofRat (-1)) (Q3.ofRat (-3)) (Q3.ofRat (-12)) s3 ⟨0, -2⟩ (Q3.ofRat 6) = Q3.ofRat 0 := by
  decide +kernel

/-- The audit rank-one vector v = (1, -sqrt 3, 2 sqrt 3) for (real scalar, Weyl fermion, vector). -/
def vS : Q3 := Q3.ofRat 1
def vF : Q3 := ⟨0, -1⟩
def vV : Q3 := ⟨0, 2⟩

/-- At r = sqrt 3 the audit matrix is exactly -v v^T: every entry is checked. -/
theorem audit_hw_rank_one_sqrt3 :
    Q3.neg (Q3.mul vS vS) = Q3.ofRat (-1) ∧ Q3.neg (Q3.mul vF vF) = Q3.ofRat (-3)
    ∧ Q3.neg (Q3.mul vV vV) = Q3.ofRat (-12) ∧ Q3.neg (Q3.mul vS vF) = s3
    ∧ Q3.neg (Q3.mul vS vV) = ⟨0, -2⟩ ∧ Q3.neg (Q3.mul vF vV) = Q3.ofRat 6 := by
  decide +kernel

/-! ## 4. Species traces and the ceiling ratio -/

/-- c_W = 4 (1/120) + 48 (3/120) + 12 (12/120) for four real scalars, 48 Weyl fermions and 12 vectors. -/
theorem cW_SM48 : 4 * ((1 : Rat) / 120) + 48 * ((3 : Rat) / 120) + 12 * ((12 : Rat) / 120) = 73 / 30 := by
  decide +kernel

theorem cW_Nf48 : 48 * ((3 : Rat) / 120) = 6 / 5 := by decide +kernel

/-- Ceilings scale as 1 / sqrt(c_W): the squared SM48 / N_f = 48 ratio is 36/73. -/
theorem ceiling_ratio_sq : ((6 : Rat) / 5) / ((73 : Rat) / 30) = 36 / 73 := by decide +kernel

/-! ## 5. Baryon and lepton number bookkeeping (B of Q is 1/3, L of the lepton doublet is 1) -/

theorem qqql_B : 3 * ((1 : Rat) / 3) = 1 := by decide +kernel

theorem qqql_L : (0 : Rat) + 0 + 0 + 1 = 1 := by decide +kernel

theorem uude_B : 2 * (-(1 : Rat) / 3) + (-(1 : Rat) / 3) + 0 = -1 := by decide +kernel

theorem uude_L : (0 : Rat) + 0 + 0 + (-1) = -1 := by decide +kernel

/-- An annihilation structure a abar -> b bbar changes no additive charge. -/
theorem annihilation_charge_neutral (qa qb : Rat) : (qa + -qa) - (qb + -qb) = 0 := by grind

/-- An elastic structure a b -> a b changes no additive charge. -/
theorem elastic_charge_neutral (qa qb : Rat) : (qa + qb) - (qa + qb) = 0 := by grind

/-- A structure with Delta B = 0 cannot match an operator with Delta B = +1 or -1. -/
theorem no_dim6_overlap (dB : Rat) (h0 : dB = 0) : dB ≠ 1 ∧ dB ≠ -1 := by
  subst h0
  constructor <;> decide +kernel

/-! ## 6. Virasoro-Shapiro level residues -/

/-- prodSq n k θ = prod_{j=1..k} (j - n θ)^2. -/
def prodSq (n : Nat) (θ : Rat) : Nat → Rat
  | 0 => 1
  | k + 1 => prodSq n θ k * ((((k + 1 : Nat) : Int) : Rat) - (((n : Nat) : Int) : Rat) * θ)
      * ((((k + 1 : Nat) : Int) : Rat) - (((n : Nat) : Int) : Rat) * θ)

def factQ : Nat → Rat
  | 0 => 1
  | k + 1 => (((k + 1 : Nat) : Int) : Rat) * factQ k

/-- lim (n - x) V = n^2 θ (1 - θ) prod_{k=1}^{n-1} (k - n θ)^2 / ((n - 1)! n!). -/
def resV (n : Nat) (θ : Rat) : Rat :=
  (((n : Nat) : Int) : Rat) * (((n : Nat) : Int) : Rat) * θ * (1 - θ) * prodSq n θ (n - 1)
    / (factQ (n - 1) * factQ n)

/-- The residue of V / (x y z): prod_{k=1}^{n-1} (k - n θ)^2 / (n!)^2. -/
def resVxyz (n : Nat) (θ : Rat) : Rat := prodSq n θ (n - 1) / (factQ n * factQ n)

theorem resV_n1 : resV 1 (1 / 7) = 6 / 49 := by decide +kernel
theorem resV_n2 : resV 2 (1 / 7) = 300 / 2401 := by decide +kernel
theorem resV_n3 : resV 3 (1 / 7) = 8712 / 117649 := by decide +kernel
theorem resV_n4 : resV 4 (1 / 7) = 173400 / 5764801 := by decide +kernel
theorem resVxyz_n2 : resVxyz 2 (1 / 7) = 25 / 196 := by decide +kernel
theorem resVxyz_n3 : resVxyz 3 (1 / 7) = 484 / 21609 := by decide +kernel
theorem resVxyz_n4 : resVxyz 4 (1 / 7) = 7225 / 1882384 := by decide +kernel

/-- The two residues differ by x y z at the pole, n^3 θ (1 - θ). -/
theorem res_ratio_n3 : resV 3 (1 / 7) = 27 * (1 / 7) * (6 / 7) * resVxyz 3 (1 / 7) := by decide +kernel

/-! ## 7. Classification arithmetic -/

/-- mech_c, gg parity block, 2J = 4, alpha = 1.003998: q = -7.639408038202e-13 with err = 3.484318347414e-22 is a
    resolved negative under the frozen rule q < -(slack + 10 err) with the W45 slack 1e-17. -/
theorem dense_violation_resolved :
    (-7639408038202 : Rat) / 10000000000000000000000000
      < -((1 : Rat) / 100000000000000000 + 10 * ((3484318347414 : Rat) / 10000000000000000000000000000000000)) := by
  decide +kernel

/-- With alpha_max = 100.5 the SM48 ceiling (4.732563972775e16 GeV) lies more than 1 percent below the committed
    4.0099e17 GeV (it is 88 percent below). -/
theorem horizon_shift_exceeds_one_percent :
    (1 : Rat) / 100 < ((40099 : Rat) * 10000000000000 - 4732563972775 * 10000) / ((40099 : Rat) * 10000000000000) := by
  decide +kernel

/-- mech_c Taylor moments: observed relative deviation 1.864301989686e-15 against a claimed bound
    1.28877821988369e-43 exceeds ten times the claim. -/
theorem accuracy_gap_exceeds_ten_times :
    10 * ((128877821988369 : Rat) / 1000000000000000000000000000000000000000000000000000000000)
      < (1864301989686 : Rat) / 1000000000000000000000000000 := by
  decide +kernel

/-- The s = mu^2 regulator pole of hh_pp, J = 0, has residue N (2/3) ln 2 mu^4: positive for any positive N and
    mu^4 once ln 2 > 69/100, which is the ghost sign in the convention S = 1 + 2 i T. -/
theorem ir_regulator_residue_ghost_sign (N L m4 : Rat) (hN : 0 < N) (hL : 69 / 100 < L) (hm : 0 < m4) :
    0 < N * (2 / 3) * L * m4 := by
  have hL0 : 0 < L := by grind
  have h1 : 0 < N * (2 / 3) := pos_mul_pos hN (by decide +kernel)
  have h2 : 0 < N * (2 / 3) * L := pos_mul_pos h1 hL0
  exact pos_mul_pos h2 hm

end W46XFermionScat
