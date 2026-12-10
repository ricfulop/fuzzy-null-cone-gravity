/-!
# W51-HORIZON-5PT-R3: Lean certificates for the finite skeletons of the lane checks

Pure `Init` Lean 4.36.0 (no imports). `lean_check.py` compiles this file, and then this file
followed by the generated `Wave51R3Data.lean` as one unit.

Scope. Every theorem here is a statement about finite arithmetic: exact rational identities,
inequalities in an arbitrary ordered field, polynomial identities, and a Boolean model of the
frozen fail-closed reducer. The ordered-field statements apply to the rationals (instantiated
below) and to any ordered field. Quantities that are not rational (sqrt 3, sqrt (5/2), pi) enter
only through explicit hypotheses such as `r * r = 3` or a rational interval for pi.
These certificates do not establish nonperturbative quantum-gravity consistency, do not
re-derive the floating-point measurements, and do not prove that the numerical pipeline
computes the quantities it names.
-/
set_option warningAsError true
open Std Lean.Grind

namespace W51R3

/-! ## Ring identities used by the positivity certificates -/

/-- Quadratic form of the symmetric 2x2 matrix `[[a, b], [b, d]]`. -/
def quad2 {F : Type} [Field F] (a b d x y : F) : F := a * x * x + 2 * b * x * y + d * y * y

/-- Quadratic form of the symmetric 3x3 matrix `[[a, b, c], [b, d, e], [c, e, f]]`. -/
def quad3 {F : Type} [Field F] (a b c d e f x y z : F) : F :=
  a * x * x + d * y * y + f * z * z + 2 * b * x * y + 2 * c * x * z + 2 * e * y * z

/-- Determinant of `[[a, b, c], [b, d, e], [c, e, f]]`. -/
def det3 {F : Type} [Field F] (a b c d e f : F) : F :=
  a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d)

theorem ldl2 {F : Type} [Field F] (a b d x y : F) :
    a * quad2 a b d x y = (a * x + b * y) * (a * x + b * y) + (a * d - b * b) * (y * y) := by
  unfold quad2; grind

/-- LDL^T completion of squares for a 3x3 symmetric matrix. -/
theorem ldl3 {F : Type} [Field F] (a b c d e f x y z : F) :
    a * (a * d - b * b) * quad3 a b c d e f x y z =
      (a * d - b * b) * ((a * x + b * y + c * z) * (a * x + b * y + c * z))
      + ((a * d - b * b) * y + (a * e - b * c) * z) * ((a * d - b * b) * y + (a * e - b * c) * z)
      + a * det3 a b c d e f * (z * z) := by
  unfold quad3 det3; grind

/-- Shifting the diagonal by `ε` adds `ε |v|^2` to the form and lifts every leading minor. -/
theorem shift3 {F : Type} [Field F] (a b c d e f x y z ε : F) :
    quad3 (a + ε) b c (d + ε) e (f + ε) x y z = quad3 a b c d e f x y z + ε * (x * x + y * y + z * z) ∧
    (a + ε) * (d + ε) - b * b = (a * d - b * b) + ε * (a + d) + ε * ε ∧
    det3 (a + ε) b c (d + ε) e (f + ε) = det3 a b c d e f
      + ε * ((a * d - b * b) + (a * f - c * c) + (d * f - e * e)) + ε * ε * (a + d + f) + ε * ε * ε := by
  unfold quad3 det3; refine ⟨?_, ?_, ?_⟩ <;> grind

/-- Congruence by `diag(s1, s2)` multiplies a 2x2 determinant by `s1^2 s2^2`. -/
theorem detScale {F : Type} [CommRing F] (s1 s2 a b c d : F) :
    (s1 * s1 * a) * (s2 * s2 * d) - (s1 * s2 * b) * (s1 * s2 * c) =
      (s1 * s1) * (s2 * s2) * (a * d - b * c) := by
  grind

/-! ## Ordered-field toolkit and the principal-minor (Sylvester) criterion -/

section Ordered
variable {F : Type} [Field F] [LE F] [LT F] [LawfulOrderLT F] [IsLinearOrder F] [OrderedRing F]

theorem sqNonneg (u : F) : 0 ≤ u * u := by
  rcases (Std.le_total : (0 : F) ≤ u ∨ u ≤ 0) with h | h
  · exact OrderedRing.mul_nonneg h h
  · have := OrderedRing.mul_nonneg (by grind : (0 : F) ≤ -u) (by grind : (0 : F) ≤ -u)
    grind

theorem invPos (T : F) (hT : 0 < T) : 0 < T⁻¹ := by
  apply Classical.byContradiction
  intro hn
  have h1 : T⁻¹ ≤ 0 := by grind
  have h2 := OrderedRing.mul_le_mul_of_nonneg_left h1 (Std.le_of_lt hT)
  have h3 : T * T⁻¹ = 1 := Field.mul_inv_cancel (by grind)
  grind

theorem eqZeroOfSq (u : F) (h : u * u ≤ 0) : u = 0 := by
  apply Classical.byContradiction
  intro hu
  have h1 : u * u⁻¹ = 1 := Field.mul_inv_cancel hu
  have h2 := sqNonneg u
  have h3 : u * u = 0 := by grind
  have : u = u * u * u⁻¹ := by grind
  grind

/-- 2x2 Sylvester criterion: nonnegative principal minors give a nonnegative form. -/
theorem psd2_of_minors (a b d : F) (ha : 0 ≤ a) (hd : 0 ≤ d) (hm : 0 ≤ a * d - b * b) (x y : F) :
    0 ≤ quad2 a b d x y := by
  rcases Classical.em (0 < a) with hpos | hpos
  · have hid := ldl2 a b d x y
    have t1 := sqNonneg (a * x + b * y)
    have t2 := OrderedRing.mul_nonneg hm (sqNonneg y)
    apply Classical.byContradiction; intro hn
    have hq : quad2 a b d x y < 0 := by grind
    have := OrderedRing.mul_neg_of_pos_of_neg hpos hq
    grind
  · have ha0 : a = 0 := by grind
    subst ha0
    have hb : b = 0 := eqZeroOfSq b (by grind)
    subst hb
    have := OrderedRing.mul_nonneg hd (sqNonneg y)
    unfold quad2; grind

theorem psd3_pos (a b c d e f x y z : F) (ha : 0 < a) (hm : 0 < a * d - b * b)
    (hdet : 0 ≤ det3 a b c d e f) : 0 ≤ quad3 a b c d e f x y z := by
  have hid := ldl3 a b c d e f x y z
  have t1 := OrderedRing.mul_nonneg (Std.le_of_lt hm) (sqNonneg (a * x + b * y + c * z))
  have t2 := sqNonneg ((a * d - b * b) * y + (a * e - b * c) * z)
  have t3 := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg (Std.le_of_lt ha) hdet) (sqNonneg z)
  have hp : 0 < a * (a * d - b * b) := OrderedRing.mul_pos ha hm
  apply Classical.byContradiction; intro hn
  have hq : quad3 a b c d e f x y z < 0 := by grind
  have := OrderedRing.mul_neg_of_pos_of_neg hp hq
  grind

/-- 3x3 Sylvester criterion with all seven principal minors (singular cases included):
a negative value of the form would survive a small diagonal shift that makes every leading
minor positive, contradicting `psd3_pos`. -/
theorem psd3_of_minors (a b c d e f : F) (h1 : 0 ≤ a) (h2 : 0 ≤ d) (h3 : 0 ≤ f)
    (h4 : 0 ≤ a * d - b * b) (h5 : 0 ≤ a * f - c * c) (h6 : 0 ≤ d * f - e * e)
    (h7 : 0 ≤ det3 a b c d e f) (x y z : F) : 0 ≤ quad3 a b c d e f x y z := by
  apply Classical.byContradiction; intro hn
  have hq : quad3 a b c d e f x y z < 0 := by grind
  have sx := sqNonneg x
  have sy := sqNonneg y
  have sz := sqNonneg z
  have hn0 : 0 < x * x + y * y + z * z := by
    apply Classical.byContradiction; intro hle
    have hx : x = 0 := eqZeroOfSq x (by grind)
    have hy : y = 0 := eqZeroOfSq y (by grind)
    have hz : z = 0 := eqZeroOfSq z (by grind)
    subst hx; subst hy; subst hz
    unfold quad3 at hq; grind
  have h2n : 0 < 2 * (x * x + y * y + z * z) := by grind
  have hinv := invPos _ h2n
  have hcancel : 2 * (x * x + y * y + z * z) * (2 * (x * x + y * y + z * z))⁻¹ = 1 :=
    Field.mul_inv_cancel (by grind)
  generalize hN : x * x + y * y + z * z = N at *
  generalize hQ : quad3 a b c d e f x y z = q at *
  generalize hI : (2 * N)⁻¹ = I at *
  have hε : 0 < -q * I := OrderedRing.mul_pos (by grind) hinv
  generalize hE : -q * I = ε at *
  have hεN : 2 * (ε * N) = -q := by rw [← hE]; grind
  obtain ⟨sq, sm, sd⟩ := shift3 a b c d e f x y z ε
  rw [hQ, hN] at sq
  have p1 := OrderedRing.mul_nonneg (Std.le_of_lt hε) (by grind : (0 : F) ≤ a + d)
  have p2 := OrderedRing.mul_pos hε hε
  have p3 := OrderedRing.mul_nonneg (Std.le_of_lt hε)
    (by grind : (0 : F) ≤ (a * d - b * b) + (a * f - c * c) + (d * f - e * e))
  have p4 := OrderedRing.mul_nonneg (Std.le_of_lt p2) (by grind : (0 : F) ≤ a + d + f)
  have p5 := OrderedRing.mul_pos p2 hε
  have key := psd3_pos (a + ε) b c (d + ε) e (f + ε) x y z (by grind) (by grind) (by grind)
  grind

/-! ## H1-R3: area-scaled cavity level versus the fixed level k = 4 -/

/-- The fixed-level control is bounded away from zero: for `r = sqrt 3`,
`1/4 < 2 - r < 27/100`. -/
theorem sqrt3Window (r : F) (h0 : 0 ≤ r) (h3 : r * r = 3) :
    1 < 4 * (2 - r) ∧ 100 * (2 - r) < 27 := by
  constructor
  · apply Classical.byContradiction
    intro hn
    have h1 : 7 ≤ 4 * r := by grind
    have h2 : (7 : F) * 7 ≤ (4 * r) * (4 * r) := by
      have := OrderedRing.mul_le_mul_of_nonneg_left h1 (by grind : (0 : F) ≤ 4 * r)
      have := OrderedRing.mul_le_mul_of_nonneg_right h1 (by grind : (0 : F) ≤ 7)
      grind
    grind
  · apply Classical.byContradiction
    intro hn
    have h1 : 100 * r ≤ 173 := by grind
    have h2 : (100 * r) * (100 * r) ≤ (173 : F) * 173 := by
      have := OrderedRing.mul_le_mul_of_nonneg_left h1 (by grind : (0 : F) ≤ 100 * r)
      have := OrderedRing.mul_le_mul_of_nonneg_right h1 (by grind : (0 : F) ≤ 173)
      grind
    grind

/-- At k = 4 the cavity level is p = k + 2 = 6 and the quantum dimension is
`[2]_q = 2 cos(pi/6)`. With `c = cos(pi/6)` (so `4 c^2 = 3`), the k = 4 commutator defect
`2 - [2]_q` lies in `(1/4, 27/100)`. -/
theorem k4ControlWindow (c : F) (hc : 0 ≤ c) (h : 4 * (c * c) = 3) :
    1 < 4 * (2 - 2 * c) ∧ 100 * (2 - 2 * c) < 27 :=
  sqrt3Window (2 * c) (by grind) (by grind)

/-- The fixed-level closed form `2 cosh(pi/p) - sqrt 3` stays above `1/4` at every area,
because `cosh >= 1` (entered as the hypothesis `1 <= ch`). -/
theorem k4ControlAllAreas (ch r : F) (hch : 1 ≤ ch) (h0 : 0 ≤ r) (h3 : r * r = 3) :
    1 < 4 * (2 * ch - r) := by
  have := (sqrt3Window r h0 h3).1
  grind

/-! ## H2-R3: Regge bound in an ordered field -/

/-- The trajectory `2 + (t1 + t2) / T` stays strictly below 2 for spacelike transfers. -/
theorem reggeBelowTwo (t1 t2 T : F) (h1 : t1 < 0) (h2 : t2 < 0) (hT : 0 < T) :
    2 + (t1 + t2) / T < 2 := by
  have hi := invPos T hT
  have : (t1 + t2) * T⁻¹ < 0 := OrderedRing.mul_neg_of_neg_of_pos (by grind) hi
  grind

/-- Monotone approach: moving either transfer toward 0 raises the trajectory. -/
theorem reggeMonotone (t1 t2 u1 u2 T : F) (h1 : t1 < u1) (h2 : t2 ≤ u2) (hT : 0 < T) :
    2 + (t1 + t2) / T < 2 + (u1 + u2) / T := by
  have hi := invPos T hT
  have : ((u1 + u2) - (t1 + t2)) * T⁻¹ > 0 := OrderedRing.mul_pos (by grind) hi
  grind

/-- The bound 2 is the supremum: for every `ε > 0` some spacelike transfer comes within `ε`. -/
theorem reggeSupremum (T ε : F) (hT : 0 < T) (hε : 0 < ε) :
    ∃ t : F, t < 0 ∧ 2 - ε < 2 + (t + t) / T := by
  refine ⟨-(ε * T) * 4⁻¹, ?_, ?_⟩
  · have h4 := invPos (4 : F) (by grind)
    have := OrderedRing.mul_pos hε hT
    have := OrderedRing.mul_pos this h4
    grind
  · have hTc : T * T⁻¹ = 1 := Field.mul_inv_cancel (by grind)
    have h4c : (4 : F) * 4⁻¹ = 1 := Field.mul_inv_cancel (by grind)
    have hval : (-(ε * T) * 4⁻¹ + -(ε * T) * 4⁻¹) / T = -ε * (2 * 4⁻¹) := by
      rw [Field.div_eq_mul_inv]; grind
    rw [hval]
    have h4 := invPos (4 : F) (by grind)
    have : 0 < ε * (2 * 4⁻¹) := OrderedRing.mul_pos hε (by grind)
    have : ε * (2 * 4⁻¹) < ε := by
      have : ε * (2 * 4⁻¹) = ε - ε * (2 * 4⁻¹) := by grind
      grind
    grind

/-! ## H2-R3: exact minors of the n = 1, J = 3 photon-fermion block -/

/-- Legacy (linear-pole) block: diagonal `1/4, 1/40`, off-diagonal `b` with
`b^2 = (5/2)(1/12)^2`. Its determinant is exactly `-1/90`. -/
theorem legacyMinorField (b : F) (hb : b * b = 5 / 2 * ((1 / 12) * (1 / 12))) :
    (1 / 4 : F) * (1 / 40) - b * b = -1 / 90 := by
  grind

/-- The legacy block is not positive semidefinite: the vector `(b, -1/4)` gives
`a * det = (1/4)(-1/90) = -1/360`. -/
theorem legacyNotPSD (b : F) (hb : b * b = 5 / 2 * ((1 / 12) * (1 / 12))) :
    quad2 (1 / 4) b (1 / 40) b (-(1 / 4)) = -1 / 360 ∧ quad2 (1 / 4 : F) b (1 / 40) b (-(1 / 4)) < 0 := by
  have hv : quad2 (1 / 4) b (1 / 40) b (-(1 / 4)) = -1 / 360 := by unfold quad2; grind
  refine ⟨hv, ?_⟩
  rw [hv]
  have := invPos (360 : F) (by grind)
  grind

/-- KLT block at `n = 1, J = 3`: exact matrix `[[1/4, 1/12], [1/12, 1/20]]` congruent by
`diag(1, s)` with `s^2 = 5/2`. Its determinant is exactly `1/72`. -/
theorem kltHandDet (s : F) (hs : s * s = 5 / 2) :
    (1 / 4 : F) * (s * s * (1 / 20)) - (s * (1 / 12)) * (s * (1 / 12)) = 1 / 72 := by
  grind

/-- The same KLT block is positive semidefinite (2x2 Sylvester criterion). -/
theorem kltHandPSD (s : F) (hs : s * s = 5 / 2) (x y : F) :
    0 ≤ quad2 (1 / 4) (s * (1 / 12)) (s * s * (1 / 20)) x y := by
  have hdet := kltHandDet s hs
  have h72 := invPos (72 : F) (by grind)
  have h20 := invPos (20 : F) (by grind)
  have h4 := invPos (4 : F) (by grind)
  apply psd2_of_minors
  · grind
  · rw [hs]; have := OrderedRing.mul_pos (by grind : (0 : F) < 5 / 2) h20; grind
  · grind

/-! ## H3-R3: species-scale anchors in an ordered field -/

/-- `Lambda_sp(411) < root * sqrt(1000.5)` with `root` the A13 ceiling (GeV), given any
`r >= 0` with `r^2 = 2001/2`. -/
theorem a13CeilingEnergy (r : F) (h0 : 0 ≤ r) (h : 2 * (r * r) = 2001) :
    (39890272957338536 : F) < 10492224237219270 * r := by
  apply Classical.byContradiction
  intro hn
  have h1 : 10492224237219270 * r ≤ (39890272957338536 : F) := by grind
  have h2 : (10492224237219270 * r) * (10492224237219270 * r) ≤
      (39890272957338536 : F) * 39890272957338536 := by
    have := OrderedRing.mul_le_mul_of_nonneg_left h1 (by grind : (0 : F) ≤ 10492224237219270 * r)
    have := OrderedRing.mul_le_mul_of_nonneg_right h1 (by grind : (0 : F) ≤ 39890272957338536)
    grind
  grind

/-- Dividing by the reduced Planck mass keeps the A13 order:
`Lambda_sp / M_P < root * sqrt(1000.5) / M_P`. -/
theorem a13CeilingOverMP (r : F) (h0 : 0 ≤ r) (h : 2 * (r * r) = 2001) :
    (39890272957338536 : F) / 2435360000000000000 < 10492224237219270 * r / 2435360000000000000 := by
  have := a13CeilingEnergy r h0 h
  have hi := invPos (2435360000000000000 : F) (by grind)
  have := OrderedRing.mul_lt_mul_of_pos_right this hi
  rw [Field.div_eq_mul_inv, Field.div_eq_mul_inv]
  exact this

/-- Canonical minimum area `A_min(411) = 32 pi^2 (M_P / Lambda_sp)^2` lies in
`(1177177, 1177178)` for any `pi` in `(3141592653/10^9, 3141592654/10^9)`. The ratio
`M_P / Lambda_sp` enters as any `ρ` with `ρ * Lambda_sp = M_P`. -/
theorem aminWindow (pi ρ : F) (hlo : 3141592653 / 1000000000 < pi) (hhi : pi < 3141592654 / 1000000000)
    (hρ : ρ * 39890272957338536 = 2435360000000000000) :
    1177177 < 32 * (pi * pi) * (ρ * ρ) ∧ 32 * (pi * pi) * (ρ * ρ) < 1177178 := by
  have hρpos : 0 < ρ := by
    apply Classical.byContradiction; intro hn
    have := OrderedRing.mul_le_mul_of_nonneg_right (by grind : ρ ≤ 0) (by grind : (0 : F) ≤ 39890272957338536)
    grind
  have hpos : 0 < pi := by grind
  have hlo2 : (3141592653 / 1000000000 : F) * (3141592653 / 1000000000) < pi * pi := by
    have := OrderedRing.mul_lt_mul_of_pos_left hlo hpos
    have := OrderedRing.mul_lt_mul_of_pos_right hlo (by grind : (0 : F) < 3141592653 / 1000000000)
    grind
  have hhi2 : pi * pi < (3141592654 / 1000000000 : F) * (3141592654 / 1000000000) := by
    have := OrderedRing.mul_lt_mul_of_pos_left hhi hpos
    have := OrderedRing.mul_lt_mul_of_pos_right hhi (by grind : (0 : F) < 3141592654 / 1000000000)
    grind
  have hρρ : (ρ * ρ) * (39890272957338536 * 39890272957338536) =
      (2435360000000000000 : F) * 2435360000000000000 := by grind
  have hρρpos : 0 < ρ * ρ := OrderedRing.mul_pos hρpos hρpos
  constructor
  · have := OrderedRing.mul_lt_mul_of_pos_right hlo2 hρρpos
    grind
  · have := OrderedRing.mul_lt_mul_of_pos_right hhi2 hρρpos
    grind

/-! ## H2-R3: ratio-window soundness -/

/-- A bracket certificate `winLo * hi2 <= lo1` and `hi1 <= winHi * lo2` transfers to every
pair of values inside the brackets. -/
theorem windowSound (lo1 hi1 lo2 hi2 d1 d2 : F)
    (hw1 : 3732132 / 1000000 * hi2 ≤ lo1) (hw2 : hi1 ≤ 4287093 / 1000000 * lo2)
    (b1 : lo1 ≤ d1 ∧ d1 ≤ hi1) (b2 : lo2 ≤ d2 ∧ d2 ≤ hi2) :
    3732132 / 1000000 * d2 ≤ d1 ∧ d1 ≤ 4287093 / 1000000 * d2 := by
  constructor <;> grind
end Ordered

/-! ## H1-R3: level arithmetic over Nat and Int -/

/-- `p(A) = A/4 + 2` and `k(A) = p(A) - 2 = A/4`, which recovers the area when `4 | A`. -/
theorem cavityLevel (A : Nat) (h : 4 ∣ A) : (A / 4 + 2) - 2 = A / 4 ∧ 4 * ((A / 4 + 2) - 2) = A := by
  omega

/-- Cavity levels `p = A/4 + 2` on the frozen area grid `A = 2^10 .. 2^24`. -/
theorem areaGridLevels :
    (List.range 15).map (fun i => 2 ^ (i + 10) / 4 + 2) =
      [258, 514, 1026, 2050, 4098, 8194, 16386, 32770, 65538, 131074, 262146, 524290,
       1048578, 2097154, 4194306] := by
  decide

/-- On the area grid the area-scaled level `k = A/4` is at least 256, so it never meets k = 4. -/
theorem areaLevelFloor (e : Nat) (he : 10 ≤ e) : 256 ≤ 2 ^ e / 4 := by
  have : 2 ^ 10 ≤ 2 ^ e := Nat.pow_le_pow_right (by decide) he
  have h : (2 : Nat) ^ 10 = 1024 := by decide
  omega

/-- Integer form of the sqrt 3 brackets: `(7/4)^2 > 3 > (173/100)^2`. -/
theorem sqrt3IntBrackets : 3 * 16 < 49 ∧ 173 * 173 < 3 * 10000 := by
  decide

/-- The leading `1/p^2` law on consecutive grid levels `p -> 2p - 2` gives a defect ratio in
`[3969052/10^6, 4)` for every `p >= 258` (sharp at `p = 258`). -/
theorem leadingRatioBracket (p : Int) (hp : 258 ≤ p) :
    3969052 * (p * p) ≤ 1000000 * ((2 * p - 2) * (2 * p - 2)) ∧
      1000000 * ((2 * p - 2) * (2 * p - 2)) < 4000000 * (p * p) := by
  have hq : 0 ≤ (p - 258) * (p - 258) := Int.mul_nonneg (by omega) (by omega)
  constructor <;> grind

/-- The rational window `[3732132/10^6, 4287093/10^6]` lies inside `[2^1.9, 2^2.1]`, i.e. a
ratio in it has log2-slope in `[-2.1, -1.9]`. Both endpoints are the sharpest 7-digit choices. -/
theorem windowInsideSlopeBand :
    2 ^ 19 * 1000000 ^ 10 ≤ 3732132 ^ 10 ∧ 4287093 ^ 10 ≤ 2 ^ 21 * 1000000 ^ 10 := by
  decide

theorem leadingRatioInWindow (p : Int) (hp : 258 ≤ p) :
    3732132 * (p * p) ≤ 1000000 * ((2 * p - 2) * (2 * p - 2)) ∧
      1000000 * ((2 * p - 2) * (2 * p - 2)) ≤ 4287093 * (p * p) := by
  have := leadingRatioBracket p hp
  have hpp : 0 ≤ p * p := Int.mul_nonneg (by omega) (by omega)
  omega

/-! ## H2-R3: residue polynomial crossing `t <-> -n - t` -/

/-- Rising product `rf k t = (1 + t)(2 + t) ... (k + t)`. -/
def rf : Nat → Int → Int
  | 0, _ => 1
  | k + 1, t => rf k t * ((k : Int) + 1 + t)

def sgn : Nat → Int
  | 0 => 1
  | k + 1 => -sgn k

theorem sgn_sq (k : Nat) : sgn k * sgn k = 1 := by
  induction k with
  | zero => rfl
  | succ k ih => simp only [sgn]; grind

theorem rf_shift (k : Nat) (t : Int) : rf k (t + 1) * (1 + t) = rf (k + 1) t := by
  induction k generalizing t with
  | zero => simp only [rf]; grind
  | succ k ih =>
    have h := ih t
    simp only [rf] at h ⊢
    grind

theorem rf_reflect (k : Nat) (t : Int) : rf k (-(k : Int) - 1 - t) = sgn k * rf k t := by
  induction k generalizing t with
  | zero => simp [rf, sgn]
  | succ k ih =>
    have h1 := ih (t + 1)
    have h2 := rf_shift k t
    have e : -((k + 1 : Nat) : Int) - 1 - t = -(k : Int) - 1 - (t + 1) := by grind
    rw [e]
    simp only [rf, sgn] at h1 h2 ⊢
    grind

/-- Residue polynomial `R_n(t) = prod_{a=1}^{n-1} (a + t)^2`. -/
def R (n : Nat) (t : Int) : Int := rf (n - 1) t * rf (n - 1) t

/-- Crossing symmetry of the residue at `s = n`: `R_n(t) = R_n(-n - t)` for every n and t. -/
theorem residueCrossing (n : Nat) (t : Int) : R n t = R n (-(n : Int) - t) := by
  cases n with
  | zero => simp [R, rf]
  | succ m =>
    have h := rf_reflect m t
    have hs := sgn_sq m
    have e : -((m + 1 : Nat) : Int) - t = -(m : Int) - 1 - t := by grind
    simp only [R, Nat.add_sub_cancel]
    rw [e, h]
    grind

theorem residuePolys (t : Int) :
    R 1 t = 1 ∧ R 2 t = (1 + t) * (1 + t) ∧ R 3 t = ((1 + t) * (2 + t)) * ((1 + t) * (2 + t)) ∧
    R 4 t = ((1 + t) * (2 + t) * (3 + t)) * ((1 + t) * (2 + t) * (3 + t)) ∧
    R 5 t = ((1 + t) * (2 + t) * (3 + t) * (4 + t)) * ((1 + t) * (2 + t) * (3 + t) * (4 + t)) := by
  simp only [R, Nat.reduceSub, rf]; grind

theorem crossingN5Explicit (t : Int) :
    ((1 + t) * (2 + t) * (3 + t) * (4 + t)) ^ 2 =
      ((1 + (-5 - t)) * (2 + (-5 - t)) * (3 + (-5 - t)) * (4 + (-5 - t))) ^ 2 := by
  grind

/-! ## H2-R3: Mandelstam closure and KLT kernel symmetry -/

structure V4 where
  e : Int
  x : Int
  y : Int
  z : Int

def V4.add (p q : V4) : V4 := ⟨p.e + q.e, p.x + q.x, p.y + q.y, p.z + q.z⟩

/-- Minkowski product, signature (+, -, -, -). -/
def mink (p q : V4) : Int := p.e * q.e - p.x * q.x - p.y * q.y - p.z * q.z

/-- With momentum conservation, `s + t + u` equals the sum of the four squared masses. -/
theorem mandelstamSum (p1 p2 p3 p4 : V4)
    (he : p1.e + p2.e + p3.e + p4.e = 0) (hx : p1.x + p2.x + p3.x + p4.x = 0)
    (hy : p1.y + p2.y + p3.y + p4.y = 0) (hz : p1.z + p2.z + p3.z + p4.z = 0) :
    mink (p1.add p2) (p1.add p2) + mink (p1.add p3) (p1.add p3) + mink (p1.add p4) (p1.add p4) =
      mink p1 p1 + mink p2 p2 + mink p3 p3 + mink p4 p4 := by
  simp only [mink, V4.add]
  grind

/-- Massless closure `s + t + u = 0`. -/
theorem masslessClosure (p1 p2 p3 p4 : V4)
    (he : p1.e + p2.e + p3.e + p4.e = 0) (hx : p1.x + p2.x + p3.x + p4.x = 0)
    (hy : p1.y + p2.y + p3.y + p4.y = 0) (hz : p1.z + p2.z + p3.z + p4.z = 0)
    (m1 : mink p1 p1 = 0) (m2 : mink p2 p2 = 0) (m3 : mink p3 p3 = 0) (m4 : mink p4 p4 = 0) :
    mink (p1.add p2) (p1.add p2) + mink (p1.add p3) (p1.add p3) + mink (p1.add p4) (p1.add p4) = 0 := by
  have := mandelstamSum p1 p2 p3 p4 he hx hy hz
  omega

/-- The 4-point KLT kernel `S[2|2] = s_12` is unchanged by the relabelling `(12) <-> (34)`. -/
theorem kernelPairSymm (p1 p2 p3 p4 : V4)
    (he : p1.e + p2.e + p3.e + p4.e = 0) (hx : p1.x + p2.x + p3.x + p4.x = 0)
    (hy : p1.y + p2.y + p3.y + p4.y = 0) (hz : p1.z + p2.z + p3.z + p4.z = 0) :
    mink (p1.add p2) (p1.add p2) = mink (p3.add p4) (p3.add p4) := by
  simp only [mink, V4.add]
  grind

/-- Angular parametrisation `t = -s(1-x)/2`, `u = -s(1+x)/2` closes `s + t + u = 0`
(scaled by 2 over Int). -/
theorem mandelstamAngles (s x : Int) : 2 * s + (-(s * (1 - x))) + (-(s * (1 + x))) = 0 := by
  grind

/-- BCJ relation `u A(1243) = t A(1234)` for `A(1234) = N/(s t)`, `A(1243) = N/(s u)`, and
channel relabelling of the double copy `-s A(1234) A(1243)` (kernel `s` versus kernel `t`). -/
theorem kltBcj {F : Type} [Field F] (s t u N : F) (hs : s ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) :
    u * (N / (s * u)) = t * (N / (s * t)) ∧
    -s * (N / (s * t)) * (N / (s * u)) = -t * (N / (t * s)) * (N / (t * u)) := by
  constructor <;> grind

/-! ## H2-R3: tree-level Ward identity (scalar-QED Compton) in independent dot-product variables

Process `phi(p1) gamma(k1, eps1) -> phi(p2) gamma(k2, eps2)` with `p2 = p1 + k1 - k2` built in
(momentum conservation). Vectors are formal combinations of `p1, k1, k2, eps1, eps2`, and every
dot product is one of 15 independent Gram variables, so the statements hold for any symmetric
bilinear form over any commutative ring: every dimension and signature, all kinematics.
Hypotheses are the scalar mass shells `p1^2 = p2^2 = m^2`; photon on-shellness `k_i^2 = 0` and
transversality `eps_i . k_i = 0` are not needed. These are field-theory Ward identities only.
A string or KLT dressing that multiplies this gauge-invariant structure by a polarization-
independent factor inherits the gauge-shift invariance (`comptonDressedGauge`); nothing here
proves that the lane's five-point amplitudes have that form. -/

/-- Formal vector `p p1 + k1 k1 + k2 k2 + e1 eps1 + e2 eps2`, as its coefficients. -/
structure C5 (F : Type) where
  p : F
  k1 : F
  k2 : F
  e1 : F
  e2 : F

/-- The 15 independent dot products of `p1, k1, k2, eps1, eps2`. -/
structure Gram (F : Type) where
  pp : F
  pk1 : F
  pk2 : F
  pe1 : F
  pe2 : F
  k1k1 : F
  k1k2 : F
  k1e1 : F
  k1e2 : F
  k2k2 : F
  k2e1 : F
  k2e2 : F
  e1e1 : F
  e1e2 : F
  e2e2 : F

section Ward
variable {F : Type} [CommRing F]

def C5.add (u v : C5 F) : C5 F := ⟨u.p + v.p, u.k1 + v.k1, u.k2 + v.k2, u.e1 + v.e1, u.e2 + v.e2⟩
def C5.smul (c : F) (u : C5 F) : C5 F := ⟨c * u.p, c * u.k1, c * u.k2, c * u.e1, c * u.e2⟩
def C5.sub (u v : C5 F) : C5 F := u.add (C5.smul (-1) v)

def P1 : C5 F := ⟨1, 0, 0, 0, 0⟩
def K1 : C5 F := ⟨0, 1, 0, 0, 0⟩
def K2 : C5 F := ⟨0, 0, 1, 0, 0⟩
def E1 : C5 F := ⟨0, 0, 0, 1, 0⟩
def E2 : C5 F := ⟨0, 0, 0, 0, 1⟩
/-- Momentum conservation: `p2 = p1 + k1 - k2`. -/
def P2 : C5 F := (P1.add K1).sub K2

/-- Symmetric bilinear form determined by the Gram variables. -/
def dot (G : Gram F) (u v : C5 F) : F :=
  u.p * v.p * G.pp + u.k1 * v.k1 * G.k1k1 + u.k2 * v.k2 * G.k2k2 + u.e1 * v.e1 * G.e1e1 + u.e2 * v.e2 * G.e2e2
  + (u.p * v.k1 + u.k1 * v.p) * G.pk1 + (u.p * v.k2 + u.k2 * v.p) * G.pk2
  + (u.p * v.e1 + u.e1 * v.p) * G.pe1 + (u.p * v.e2 + u.e2 * v.p) * G.pe2
  + (u.k1 * v.k2 + u.k2 * v.k1) * G.k1k2 + (u.k1 * v.e1 + u.e1 * v.k1) * G.k1e1
  + (u.k1 * v.e2 + u.e2 * v.k1) * G.k1e2 + (u.k2 * v.e1 + u.e1 * v.k2) * G.k2e1
  + (u.k2 * v.e2 + u.e2 * v.k2) * G.k2e2 + (u.e1 * v.e2 + u.e2 * v.e1) * G.e1e2

/-- s-channel denominator `(p1 + k1)^2 - m^2`. -/
def propS (G : Gram F) (m2 : F) : F := dot G (P1.add K1) (P1.add K1) - m2
/-- u-channel denominator `(p1 - k2)^2 - m^2`. -/
def propU (G : Gram F) (m2 : F) : F := dot G (P1.sub K2) (P1.sub K2) - m2

/-- Scalar-QED Compton amplitude times `propS * propU` (s-channel, u-channel and seagull terms). -/
def comptonNum (G : Gram F) (m2 : F) (e1 e2 : C5 F) : F :=
  dot G ((C5.smul 2 P1).add K1) e1 * dot G ((C5.smul 2 P2).add K2) e2 * propU G m2
  + dot G ((C5.smul 2 P1).sub K2) e2 * dot G ((C5.smul 2 P2).sub K1) e1 * propS G m2
  - 2 * dot G e1 e2 * propS G m2 * propU G m2

/-- Ward identity on photon 1: `eps1 -> k1` annihilates the cleared amplitude, for all kinematics. -/
theorem comptonWard1 (G : Gram F) (m2 : F) (e2 : C5 F) (h1 : dot G P1 P1 = m2) (h2 : dot G P2 P2 = m2) :
    comptonNum G m2 K1 e2 = 0 := by
  simp only [comptonNum, propS, propU, dot, C5.add, C5.sub, C5.smul, P1, P2, K1, K2] at h1 h2 ⊢
  grind

/-- Ward identity on photon 2: `eps2 -> k2`. -/
theorem comptonWard2 (G : Gram F) (m2 : F) (e1 : C5 F) (h1 : dot G P1 P1 = m2) (h2 : dot G P2 P2 = m2) :
    comptonNum G m2 e1 K2 = 0 := by
  simp only [comptonNum, propS, propU, dot, C5.add, C5.sub, C5.smul, P1, P2, K1, K2] at h1 h2 ⊢
  grind

/-- Gauge-shift invariance `eps1 -> eps1 + a k1`, `eps2 -> eps2 + b k2` of the cleared amplitude. -/
theorem comptonGaugeShift (G : Gram F) (m2 a b : F) (h1 : dot G P1 P1 = m2) (h2 : dot G P2 P2 = m2) :
    comptonNum G m2 (E1.add (C5.smul a K1)) (E2.add (C5.smul b K2)) = comptonNum G m2 E1 E2 := by
  simp only [comptonNum, propS, propU, dot, C5.add, C5.sub, C5.smul, P1, P2, K1, K2, E1, E2] at h1 h2 ⊢
  grind
end Ward

/-- The amplitude itself, `comptonNum / (propS * propU)`, in a field. -/
def comptonAmp {F : Type} [Field F] (G : Gram F) (m2 : F) (e1 e2 : C5 F) : F :=
  comptonNum G m2 e1 e2 / (propS G m2 * propU G m2)

/-- Gauge-shift invariance of the amplitude (the propagators do not involve the polarizations). -/
theorem comptonAmpGauge {F : Type} [Field F] (G : Gram F) (m2 a b : F) (h1 : dot G P1 P1 = m2)
    (h2 : dot G P2 P2 = m2) :
    comptonAmp G m2 (E1.add (C5.smul a K1)) (E2.add (C5.smul b K2)) = comptonAmp G m2 E1 E2 := by
  unfold comptonAmp
  rw [comptonGaugeShift G m2 a b h1 h2]

/-- A polarization-independent dressing factor `f` keeps the gauge-shift invariance. -/
theorem comptonDressedGauge {F : Type} [Field F] (G : Gram F) (m2 a b f : F) (h1 : dot G P1 P1 = m2)
    (h2 : dot G P2 P2 = m2) :
    f * comptonAmp G m2 (E1.add (C5.smul a K1)) (E2.add (C5.smul b K2)) = f * comptonAmp G m2 E1 E2 := by
  rw [comptonAmpGauge G m2 a b h1 h2]

/-! ## H3-R3: species-scale integer anchors -/

/-- A13 hierarchy in GeV: ceiling(1000.5) < Lambda_sp(411) < M_P/2, with `M_P = 2.43536e18`. -/
theorem a13Hierarchy :
    (10492224237219270 : Nat) < 39890272957338536 ∧ 39890272957338536 < 1217680000000000000 ∧
      2 * 1217680000000000000 = 2435360000000000000 := by
  decide

/-- Squared form of `Lambda_sp(411) < root * sqrt(1000.5)`. -/
theorem a13CeilingSquared : 39890272957338536 ^ 2 * 2 < 10492224237219270 ^ 2 * 2001 := by
  decide

/-- Integer form of the `A_min(411)` window with the rational pi brackets. -/
theorem aminIntBrackets :
    1177177 * 39890272957338536 ^ 2 * 1000000000 ^ 2 < 32 * 3141592653 ^ 2 * 2435360000000000000 ^ 2 ∧
      32 * 3141592654 ^ 2 * 2435360000000000000 ^ 2 < 1177178 * 39890272957338536 ^ 2 * 1000000000 ^ 2 := by
  decide

/-! ## Exact residue blocks (1x1, 2x2, 3x3) over Rat -/

/-- An exact residue block in row-major order. -/
inductive Blk where
  | one (a : Rat)
  | two (a b c d : Rat)
  | three (a b c d e f g h i : Rat)

/-- `v^T M v` (the full form, without assuming symmetry). -/
def Blk.eval : Blk → Rat → Rat → Rat → Rat
  | .one a, x, _, _ => a * x * x
  | .two a b c d, x, y, _ => a * x * x + (b + c) * x * y + d * y * y
  | .three a b c d e f g h i, x, y, z =>
      a * x * x + e * y * y + i * z * z + (b + d) * x * y + (c + g) * x * z + (f + h) * y * z

def Blk.PSD (m : Blk) : Prop := ∀ x y z : Rat, 0 ≤ m.eval x y z

def Blk.det : Blk → Rat
  | .one a => a
  | .two a b c d => a * d - b * c
  | .three a b c d e f g h i => a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

/-- Certificate: symmetric, and every principal minor is nonnegative. -/
def Blk.psdCert : Blk → Bool
  | .one a => decide (0 ≤ a)
  | .two a b c d => decide (b = c) && decide (0 ≤ a) && decide (0 ≤ d) && decide (0 ≤ a * d - b * c)
  | .three a b c d e f g h i =>
      decide (b = d) && decide (c = g) && decide (f = h) &&
      decide (0 ≤ a) && decide (0 ≤ e) && decide (0 ≤ i) &&
      decide (0 ≤ a * e - b * d) && decide (0 ≤ a * i - c * g) && decide (0 ≤ e * i - f * h) &&
      decide (0 ≤ a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g))

/-- Soundness of the certificate: it implies positive semidefiniteness of the exact block. -/
theorem Blk.psdCert_sound (m : Blk) (h : m.psdCert = true) : m.PSD := by
  intro x y z
  cases m with
  | one a =>
    simp only [Blk.psdCert, decide_eq_true_eq] at h
    simp only [Blk.eval]
    have := OrderedRing.mul_nonneg h (sqNonneg x)
    grind
  | two a b c d =>
    simp only [Blk.psdCert, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨hbc, ha⟩, hd⟩, hm⟩ := h
    subst hbc
    have := psd2_of_minors a b d ha hd hm x y
    simp only [Blk.eval]; unfold quad2 at this; grind
  | three a b c d e f g h i =>
    simp only [Blk.psdCert, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨hbd, hcg⟩, hfh⟩, ha⟩, he⟩, hi⟩, h4⟩, h5⟩, h6⟩, h7⟩ := h
    subst hbd; subst hcg; subst hfh
    have := psd3_of_minors a b c e f i ha he hi h4 h5 h6 (by unfold det3; grind) x y z
    simp only [Blk.eval]; unfold quad3 at this; grind

/-- A single rational vector with a negative form value refutes positive semidefiniteness. -/
theorem Blk.not_psd_of_witness (m : Blk) (x y z : Rat) (h : m.eval x y z < 0) : ¬ m.PSD := by
  intro hp
  have := hp x y z
  grind

/-! ## H1/H2 Boolean checkers shared by the data file and the gate model -/

/-- Consecutive pairs of a list. -/
def consecutive {α : Type} (l : List α) : List (α × α) := l.zip l.tail

/-- Ratio-window check on two brackets `(lo, hi)` of consecutive defects. -/
def windowOk (pr : (Rat × Rat) × (Rat × Rat)) : Bool :=
  decide (0 < pr.2.1) && decide (pr.2.1 ≤ pr.2.2) && decide (pr.1.1 ≤ pr.1.2) &&
  decide (3732132 / 1000000 * pr.2.2 ≤ pr.1.1) && decide (pr.1.2 ≤ 4287093 / 1000000 * pr.2.1)

theorem windowOk_sound (pr : (Rat × Rat) × (Rat × Rat)) (h : windowOk pr = true) (d1 d2 : Rat)
    (b1 : pr.1.1 ≤ d1 ∧ d1 ≤ pr.1.2) (b2 : pr.2.1 ≤ d2 ∧ d2 ≤ pr.2.2) :
    3732132 / 1000000 * d2 ≤ d1 ∧ d1 ≤ 4287093 / 1000000 * d2 := by
  simp only [windowOk, Bool.and_eq_true, decide_eq_true_eq] at h
  exact windowSound pr.1.1 pr.1.2 pr.2.1 pr.2.2 d1 d2 h.1.2 h.2 b1 b2

/-- Final-rung check: `10^9 * hi_last < control` and `10^9 * hi_last < floor`. -/
def finalOk (rows : List (Rat × Rat)) (control floor : Rat) : Bool :=
  match rows.getLast? with
  | some r => decide (1000000000 * r.2 < control) && decide (1000000000 * r.2 < floor)
  | none => false

/-- Convergence of a defect column: 15 rungs, every consecutive ratio in the window, and the
final rung below `10^-9` times both the measured control and its analytic floor. -/
def convergent (rows : List (Rat × Rat)) (control floor : Rat) : Bool :=
  decide (rows.length = 15) && (consecutive rows).all windowOk && finalOk rows control floor

/-! ## H3-R3: Boolean model of the frozen fail-closed reducer -/

inductive Label where
  | verified
  | partialPass
  | obstructed
  | invalid
  deriving DecidableEq

/-- The mandatory evidence the reducer reads, in the order it reads it. -/
structure Evidence where
  checksumOk : Bool
  skipped : Nat
  anchors : List (Option Rat)
  contour : List Rat
  blocks : List Blk
  slopes : List Rat
  comm : List (Rat × Rat)
  inter : List (Rat × Rat)
  commControl : Rat
  interControl : Rat
  others : List Bool

def contourTol : Rat := 1 / 1000000000

/-- Malformed or missing evidence: transport checksum, skipped checks, scale anchors (nine
pinned values) and the contour residuals (at least 10, each in `[0, 10^-9]`). -/
def wellFormed (e : Evidence) : Bool :=
  e.checksumOk && decide (e.skipped = 0) && decide (e.anchors.length = 9) && e.anchors.all Option.isSome &&
  decide (10 ≤ e.contour.length) && e.contour.all (fun r => decide (0 ≤ r) && decide (r ≤ contourTol))

/-- The core obstructions: coupled residue positivity, no Regge overshoot, and convergence of
the commutator and adapted-intertwiner defects against the k = 4 controls (floors 1/4, 1/10). -/
def coreOk (e : Evidence) : Bool :=
  e.blocks.all Blk.psdCert && e.slopes.all (fun s => decide (s < 2)) &&
  convergent e.comm e.commControl (1 / 4) && convergent e.inter e.interControl (1 / 10)

def reduce (e : Evidence) : Label :=
  cond (wellFormed e) (cond (coreOk e) (cond (e.others.all id) .verified .partialPass) .obstructed) .invalid

theorem all_false_of_mem {α : Type} (l : List α) (p : α → Bool) (x : α) (hx : x ∈ l) (hp : p x = false) :
    l.all p = false := by
  cases h : l.all p with
  | false => rfl
  | true =>
    rw [List.all_eq_true] at h
    have := h x hx
    rw [hp] at this
    exact absurd this (by decide)

theorem reduce_bad_checksum (e : Evidence) (h : e.checksumOk = false) : reduce e = .invalid := by
  simp [reduce, wellFormed, h]

theorem reduce_skipped (e : Evidence) (h : 0 < e.skipped) : reduce e = .invalid := by
  have : decide (e.skipped = 0) = false := by simp; omega
  simp [reduce, wellFormed, this]

theorem reduce_missing_anchor (e : Evidence) (h : none ∈ e.anchors) : reduce e = .invalid := by
  have := all_false_of_mem e.anchors Option.isSome none h rfl
  simp [reduce, wellFormed, this]

theorem reduce_contour_mismatch (e : Evidence) (r : Rat) (hr : r ∈ e.contour) (h : contourTol < r) :
    reduce e = .invalid := by
  have hp : (decide (0 ≤ r) && decide (r ≤ contourTol)) = false := by
    have : ¬ r ≤ contourTol := by grind
    simp [this]
  have := all_false_of_mem e.contour (fun r => decide (0 ≤ r) && decide (r ≤ contourTol)) r hr hp
  simp [reduce, wellFormed, this]

theorem reduce_negative_contour (e : Evidence) (r : Rat) (hr : r ∈ e.contour) (h : r < 0) :
    reduce e = .invalid := by
  have hp : (decide (0 ≤ r) && decide (r ≤ contourTol)) = false := by
    have : ¬ 0 ≤ r := by grind
    simp [this]
  have := all_false_of_mem e.contour (fun r => decide (0 ≤ r) && decide (r ≤ contourTol)) r hr hp
  simp [reduce, wellFormed, this]

theorem reduce_short_contour (e : Evidence) (h : e.contour.length < 10) : reduce e = .invalid := by
  have : decide (10 ≤ e.contour.length) = false := by simp; omega
  simp [reduce, wellFormed, this]

/-- Any core failure forbids VERIFIED, and on well-formed evidence it gives OBSTRUCTED. -/
theorem reduce_core_failure (e : Evidence) (h : coreOk e = false) :
    reduce e ≠ .verified ∧ (wellFormed e = true → reduce e = .obstructed) := by
  constructor
  · cases hw : wellFormed e <;> simp [reduce, hw, h]
  · intro hw; simp [reduce, hw, h]

theorem reduce_negative_block (e : Evidence) (b : Blk) (hb : b ∈ e.blocks) (h : b.psdCert = false) :
    reduce e ≠ .verified ∧ (wellFormed e = true → reduce e = .obstructed) := by
  have := all_false_of_mem e.blocks Blk.psdCert b hb h
  exact reduce_core_failure e (by simp [coreOk, this])

theorem reduce_overshoot (e : Evidence) (s : Rat) (hs : s ∈ e.slopes) (h : 2 ≤ s) :
    reduce e ≠ .verified ∧ (wellFormed e = true → reduce e = .obstructed) := by
  have hp : decide (s < 2) = false := by
    have : ¬ s < 2 := by grind
    simp [this]
  have := all_false_of_mem e.slopes (fun s => decide (s < 2)) s hs hp
  exact reduce_core_failure e (by simp [coreOk, this])

theorem reduce_nonconvergent (e : Evidence) (pr : (Rat × Rat) × (Rat × Rat))
    (hp : pr ∈ consecutive e.comm) (h : windowOk pr = false) :
    reduce e ≠ .verified ∧ (wellFormed e = true → reduce e = .obstructed) := by
  have := all_false_of_mem (consecutive e.comm) windowOk pr hp h
  exact reduce_core_failure e (by simp [coreOk, convergent, this])

theorem reduce_final_over_control (e : Evidence) (h : finalOk e.inter e.interControl (1 / 10) = false) :
    reduce e ≠ .verified ∧ (wellFormed e = true → reduce e = .obstructed) :=
  reduce_core_failure e (by simp [coreOk, convergent, h])

/-- With complete evidence and no core failure, a failed secondary flag gives PARTIAL. -/
theorem reduce_partial (e : Evidence) (hw : wellFormed e = true) (hc : coreOk e = true)
    (h : false ∈ e.others) : reduce e = .partialPass := by
  have := all_false_of_mem e.others id false h rfl
  simp [reduce, hw, hc, this]

theorem reduce_verified_iff (e : Evidence) :
    reduce e = .verified ↔ wellFormed e = true ∧ coreOk e = true ∧ e.others.all id = true := by
  cases hw : wellFormed e <;> cases hc : coreOk e <;> cases ho : e.others.all id <;> simp [reduce, hw, hc, ho]

/-- Geometric defect rows `x * 4^-i` (ratio exactly 4) for the all-good example. -/
def geomRows (x : Rat) : List (Rat × Rat) :=
  (List.range 15).map (fun i => (x / 4 ^ i, x / 4 ^ i))

def goodEvidence : Evidence :=
  { checksumOk := true, skipped := 0, anchors := List.replicate 9 (some 1),
    contour := List.replicate 10 (1 / 1000000000000), blocks := [.one 1, .two 1 0 0 1],
    slopes := [199 / 100, 1996 / 1000], comm := geomRows (1 / 100000), inter := geomRows (1 / 100000),
    commControl := 26 / 100, interControl := 105 / 1000, others := [true, true] }

theorem reduce_all_good : reduce goodEvidence = .verified := by
  decide +kernel

theorem reduce_all_good_tampered :
    reduce { goodEvidence with checksumOk := false } = .invalid ∧
    reduce { goodEvidence with skipped := 1 } = .invalid ∧
    reduce { goodEvidence with blocks := [.two (1 / 4) (1 / 2) (1 / 2) (1 / 20)] } = .obstructed ∧
    reduce { goodEvidence with slopes := [2] } = .obstructed ∧
    reduce { goodEvidence with contour := List.replicate 10 (1 / 100000) } = .invalid ∧
    reduce { goodEvidence with anchors := none :: List.replicate 8 (some 1) } = .invalid ∧
    reduce { goodEvidence with comm := geomRows (1 / 10) } = .obstructed ∧
    reduce { goodEvidence with others := [true, false] } = .partialPass := by
  decide +kernel

end W51R3
