import Init

set_option warningAsError true

/-!
Audit X17E: exact rational facts behind the local Kerr corotation count.

Scope. Every theorem below is exact arithmetic over `Rat`, `Int` or `Nat`.
The angular eigenvalue intervals at a = 0.748 and a = 0.7495 enter only as
hypotheses on `lam`; they come from the mpmath interval Temple enclosure in
angular.py, which is not formalized here. Pi enters only through rational bounds.
Re D = lam (lam + 2) - 3 m^2 a^2 with m = 2, so Re D = lam (lam + 2) - 12 a^2.
-/

/-- Re D_2 at corotation as a function of the radial eigenvalue and the spin. -/
def reD (lam a : Rat) : Rat := lam * (lam + 2) - 12 * a ^ 2

/-- 17E's spherical moments for the s = -2, l = m = 2 state: <cos> = 2/3 and
<cos^2> = <cos>^2 + |<3|cos|2>|^2 = 11/21. -/
theorem cos_moments :
    (-(2 : Rat) * (-2)) / (2 * 3) = 2 / 3 ∧
    (2 / 3 : Rat) ^ 2 + (5 * 5) / (9 * 5 * 7) = 11 / 21 := by decide +kernel

/-- c = 1 - sqrt(1 - a^2) lies in (0.276, 0.277) at a = 0.69 and in (0.386, 0.388) at a = 0.79. -/
theorem c_brackets :
    (723 / 1000 : Rat) ^ 2 < 1 - (69 / 100) ^ 2 ∧ 1 - (69 / 100 : Rat) ^ 2 < (724 / 1000) ^ 2 ∧
    (612 / 1000 : Rat) ^ 2 < 1 - (79 / 100) ^ 2 ∧ 1 - (79 / 100 : Rat) ^ 2 < (614 / 1000) ^ 2 := by
  decide +kernel

/-- 17E's lower bound at a = 0.69: Rayleigh value minus 0.30 exceeds 1.85 on the c bracket,
and the Schur condition 0.30 (6 - v) > v^2 holds with v = 4c + c^2 at the top of the bracket. -/
theorem schur_bound_069 (c : Rat) (h1 : 276 / 1000 ≤ c) (h2 : c ≤ 277 / 1000) :
    185 / 100 < 4 - 20 * c / 3 + 10 * c ^ 2 / 21 - 3 / 10 ∧
    4 * c + c ^ 2 ≤ 4 * (277 / 1000) + (277 / 1000) ^ 2 := by
  have hc : 0 ≤ c * c := Rat.mul_nonneg (by grind) (by grind)
  have hs : 0 ≤ (277 / 1000 - c) * (277 / 1000 + c) := Rat.mul_nonneg (by grind) (by grind)
  constructor <;> grind

theorem schur_numeric_069 :
    let v : Rat := 4 * (277 / 1000) + (277 / 1000) ^ 2
    v ^ 2 < 3 / 10 * (6 - v) := by decide +kernel

/-- 17E's bracket at a = 0.79: the Rayleigh upper bound is below 1.51 and 4 - 8c above 0.89. -/
theorem rayleigh_bound_079 (c : Rat) (h1 : 386 / 1000 ≤ c) (h2 : c ≤ 388 / 1000) :
    4 - 20 * c / 3 + 10 * c ^ 2 / 21 < 151 / 100 ∧ 89 / 100 < 4 - 8 * c := by
  have hs : 0 ≤ (388 / 1000 - c) * (388 / 1000 + c) := Rat.mul_nonneg (by grind) (by grind)
  constructor <;> grind

/-- Monotone form of 17E's endpoint check: Re D > 0 for every lam >= 1.85 at a = 0.69. -/
theorem reD_pos_069 (lam : Rat) (h : 185 / 100 ≤ lam) : 0 < reD lam (69 / 100) := by
  have h0 : 0 < reD (185 / 100) (69 / 100) := by decide +kernel
  have hp : 0 ≤ (lam - 185 / 100) * (lam + 185 / 100 + 2) := Rat.mul_nonneg (by grind) (by grind)
  unfold reD at *
  grind

/-- Re D < 0 for every 0 <= lam <= 1.51 at a = 0.79. -/
theorem reD_neg_079 (lam : Rat) (h0 : 0 ≤ lam) (h : lam ≤ 151 / 100) : reD lam (79 / 100) < 0 := by
  have hb : reD (151 / 100) (79 / 100) < 0 := by decide +kernel
  have hp : 0 ≤ (151 / 100 - lam) * (151 / 100 + lam + 2) := Rat.mul_nonneg (by grind) (by grind)
  unfold reD at *
  grind

/-- Critical-spin bracket from the Temple enclosures: Re D(0.748) > 0 given lam >= 1.785723,
and Re D(0.7495) < 0 given 0 <= lam <= 1.774697. Hence a_c lies in (0.748, 0.7495). -/
theorem reD_pos_0748 (lam : Rat) (h : 1785723 / 1000000 ≤ lam) : 0 < reD lam (748 / 1000) := by
  have h0 : 0 < reD (1785723 / 1000000) (748 / 1000) := by decide +kernel
  have hp : 0 ≤ (lam - 1785723 / 1000000) * (lam + 1785723 / 1000000 + 2) :=
    Rat.mul_nonneg (by grind) (by grind)
  unfold reD at *
  grind

theorem reD_neg_07495 (lam : Rat) (h0 : 0 ≤ lam) (h : lam ≤ 1774697 / 1000000) :
    reD lam (7495 / 10000) < 0 := by
  have hb : reD (1774697 / 1000000) (7495 / 10000) < 0 := by decide +kernel
  have hp : 0 ≤ (1774697 / 1000000 - lam) * (1774697 / 1000000 + lam + 2) :=
    Rat.mul_nonneg (by grind) (by grind)
  unfold reD at *
  grind

/-- Local small-gap count from the corotation phase phi (units with half-turn p):
one growing root iff 0 < phi < p. The port flip B -> -B shifts phi by a half turn. -/
def localCount (phi p : Int) : Nat := if 0 < phi ∧ phi < p then 1 else 0

def portFlip (phi p : Int) : Int := if 0 < phi then phi - p else phi + p

theorem port_flip_swaps_count (phi p : Int) (h1 : -p < phi) (h2 : phi < p)
    (h3 : phi ≠ 0) : localCount phi p + localCount (portFlip phi p) p = 1 := by
  unfold localCount portFlip
  by_cases hpos : 0 < phi
  · have e1 : 0 < phi ∧ phi < p := ⟨hpos, h2⟩
    have e2 : ¬ (0 < phi - p ∧ phi - p < p) := fun ⟨a, _⟩ => by omega
    rw [ite_eq_left hpos, ite_eq_left e1, ite_eq_right e2]
  · have e1 : ¬ (0 < phi ∧ phi < p) := fun ⟨a, _⟩ => hpos a
    have e2 : 0 < phi + p ∧ phi + p < p := ⟨by omega, by omega⟩
    rw [ite_eq_right hpos, ite_eq_right e1, ite_eq_left e2]

/-- The rational cavity pair B_+- = +-(k - 1 + i)/(k + 1 + i): B_+(0) = i because
(-1 + i) = i (1 + i), and on the real axis |B|^2 = ((k-1)^2 + 1)/((k+1)^2 + 1),
which is below one exactly for k > 0. -/
theorem rational_barrier (k : Rat) (hk : 0 < k) :
    ((-1 : Int), (1 : Int)) = (0 * 1 - 1 * 1, 0 * 1 + 1 * 1) ∧
    (k - 1) ^ 2 + 1 < (k + 1) ^ 2 + 1 := by
  constructor
  · decide
  · grind

/-- Recurrence arithmetic with pi bounded by rationals: 4 pi/Delta = 32768 pi lies in
(102943, 102944) M and the sign-reversed revival 2 pi/Delta in (51471, 51472) M. -/
theorem recurrence_bounds (pi : Rat) (h1 : 314159 / 100000 < pi) (h2 : pi < 314160 / 100000) :
    102943 < 4 * pi * 8192 ∧ 4 * pi * 8192 < 102944 ∧
    51471 < 2 * pi * 8192 ∧ 2 * pi * 8192 < 51472 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- Bookkeeping: 17E's use classes sum to the 112 bank rows; this audit replicates
2 events x 4 offsets x 14 thresholds = 112 windings of 17E's 128. -/
theorem count_bookkeeping :
    64 + 16 + 8 + 24 = 112 ∧ 2 * 4 * 14 = 112 ∧ 2 * 4 * 16 = 128 := by decide

#print axioms cos_moments
#print axioms c_brackets
#print axioms schur_bound_069
#print axioms schur_numeric_069
#print axioms rayleigh_bound_079
#print axioms reD_pos_069
#print axioms reD_neg_079
#print axioms reD_pos_0748
#print axioms reD_neg_07495
#print axioms port_flip_swaps_count
#print axioms rational_barrier
#print axioms recurrence_bounds
#print axioms count_bookkeeping
