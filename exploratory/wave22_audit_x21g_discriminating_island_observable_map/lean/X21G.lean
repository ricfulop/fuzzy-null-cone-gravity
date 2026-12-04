/-
  Wave 22 Audit X21G: exact arithmetic behind the audit verdicts (pure Init, Lean 4.36.0).

  A. Tree Einstein pole. With t = -q, u = q - s the stripped tree is f = 1/(s t u)
     = -1/[q s (q - s)] (D18 sign). For the row kernel 1/s^n the partial fractions of
     1/(s^(n+1) (q - s)) follow from q^(n+1) = (q - s) * gsum + s^(n+1): the 1/s
     coefficient is 1/q^(n+1) and the 1/(q - s) coefficient is 1/q^(n+1), so the residues
     of f/s^n at s = 0 and at the u-channel pole s = q are -1/q^(n+2) and +1/q^(n+2).
     They cancel only together: the s-channel residue alone is nonzero.
  B. The +10^6 T6 stress rejection (21G continuum certificate) as an exact Farkas margin,
     and the explicit T6 witness below the density cap.
  C. Integer and rational checks: H8, the Born eigenvalue, the S3-Beta22 L2 norm, the
     Parseval floor coefficients and the floors themselves (pi enters only through the
     stated rational upper bound piHi).
-/

namespace X21G

/-! ## A. Tree pole: partial fractions and residue cancellation -/

/-- `gsum q s n = q^n + q^(n-1) s + ... + s^n`. -/
def gsum (q s : Int) : Nat → Int
  | 0 => 1
  | n + 1 => q * gsum q s n + s ^ (n + 1)

/-- Cleared-denominator partial fractions of `1/(s^(n+1) (q - s))`, all `n`. -/
theorem geom (q s : Int) (n : Nat) : q ^ (n + 1) = (q - s) * gsum q s n + s ^ (n + 1) := by
  induction n with
  | zero => simp only [gsum]; grind
  | succ n ih =>
    simp only [gsum]
    rw [Int.pow_succ q (n + 1), ih, Int.pow_succ s (n + 1)]
    grind

/-- D18 sign: `s t u = -(q s (q - s))` with `t = -q`, `u = q - s`. -/
theorem d18_sign (q s : Int) : s * (-q) * (q - s) = -(q * s * (q - s)) := by grind

/-- cf3 row (kernel 1/s): `q^2 = (q - s)(q + s) + s^2`. -/
theorem cf3_partial (q s : Int) : q ^ 2 = (q - s) * (q + s) + s ^ 2 := by grind

/-- cf5 row (kernel 1/s^3): `q^4 = (q - s)(q^3 + q^2 s + q s^2 + s^3) + s^4`. -/
theorem cf5_partial (q s : Int) :
    q ^ 4 = (q - s) * (q ^ 3 + q ^ 2 * s + q * s ^ 2 + s ^ 3) + s ^ 4 := by grind

theorem pow_ne (q : Rat) (hq : q ≠ 0) : ∀ n : Nat, q ^ n ≠ 0 := by
  intro n
  induction n with
  | zero => rw [Rat.pow_zero]; decide
  | succ n ih =>
    rw [Rat.pow_succ]
    intro h
    rcases Rat.mul_eq_zero.mp h with h1 | h1
    · exact ih h1
    · exact hq h1

/-- Residues of `f/s^n`: `-1/q^(n+2)` at `s = 0` and `+1/q^(n+2)` at `s = q` sum to zero,
    and the s-channel residue alone does not vanish. -/
theorem residue_sum (q : Rat) (n : Nat) (hq : q ≠ 0) :
    (-(1 / q) * (1 / q ^ (n + 1))) + (-(1 / q) * (-(1 / q ^ (n + 1)))) = 0 ∧
      -(1 / q) * (1 / q ^ (n + 1)) ≠ 0 := by
  have hp := pow_ne q hq (n + 1)
  constructor
  · grind
  · generalize hP : q ^ (n + 1) = P at hp ⊢
    intro h
    have e : (-(1 / q) * (1 / P)) * (q * P) = -1 := by grind
    grind

/-! ## B. Farkas stress margin and T6 witness (21G continuum certificate) -/

def sourceLo : Rat := 59374694773 / 1000000000000
def sourceHi : Rat := 14843673847 / 250000000000
def colLo : List Rat :=
  [7952654833893 / 8000000000000, 112258437447 / 3500000000000,
   -20266873 / 80000000000, -6981565277249 / 3500000000000000]
def colHi : List Rat :=
  [397632741703 / 400000000000, 1796135004493 / 56000000000000,
   -2026687121 / 8000000000000, -3490782590937 / 1750000000000000]
def t6 : List Rat := [309 / 8192, 17 / 16384, 3 / 4096, 1 / 16384]
def supportUpper : Rat := 40512868429 / 2500000
def piHi : Rat := 3141592653589794 / 1000000000000000

def dot : List Rat → List Rat → Rat
  | a :: as, b :: bs => a * b + dot as bs
  | _, _ => 0

/-- Lower end of the target at 10^6 T6 (all multipliers positive, so lower columns apply). -/
def stressLo : Rat := sourceLo + dot colLo (t6.map (· * 1000000))

/-- The single Farkas inequality: the target lower end exceeds the certified support. -/
theorem stress_margin :
    stressLo - supportUpper = 76426578523892705557 / 3584000000000000 ∧
      stressLo > supportUpper := by
  constructor <;> decide +kernel

/-- T6 witness: density 33 b_hi on x in [1, 33/32] (J = 0, equal family) sits below the
    cap 2/(pi lambda x^3) at x = 33/32 with lambda = 1/800, for any pi below piHi. -/
theorem t6_witness :
    sourceHi + dot colHi t6 = 11113744709716302377 / 114688000000000000000 ∧
      0 < sourceLo + dot colLo t6 ∧
      33 * (sourceHi + dot colHi t6) ≤ 1600 / (piHi * ((33 / 32) * (33 / 32) * (33 / 32))) := by
  refine ⟨?_, ?_, ?_⟩ <;> decide +kernel

/-! ## C. Integer and rational checks -/

def harmonic : Nat → Rat
  | 0 => 0
  | n + 1 => harmonic n + 1 / ((n + 1 : Nat) : Rat)

theorem h8 : harmonic 8 = 761 / 280 := by decide +kernel

/-- 16C/X16C opposite-helicity Born eigenvalue at n = 0: -H8 + 1/8. -/
theorem born_opp0 : -harmonic 8 + 1 / 8 = -363 / 140 := by decide +kernel

/-- S3-Beta22 width and L2 norm: b - a = 1/4 - 4/10^4 and (10/7)/(b - a) = 3125/546. -/
theorem beta_l2 : (10 / 7 : Rat) / (1 / 4 - 4 / 10000) = 3125 / 546 := by decide +kernel

/-- Parseval floor coefficients at b = 1/4: 1/6 + (3/4)^5/3 and 1/10 + (3/4)^7/5. -/
theorem floor_coefficients :
    (1 / 6 : Rat) + (3 / 4) ^ 5 / 3 = 755 / 3072 ∧
      (1 / 10 : Rat) + (3 / 4) ^ 7 / 5 = 10379 / 81920 := by
  constructor <;> decide +kernel

/-- Floors in moment units at lambda = 1/800 (pi < piHi): S3-Beta22 cf3 > 358 and,
    using int w^2 / int |w| >= 1/(b - a) >= 4, any IR-safe cf3 weight on [a, 1/4] > 250. -/
theorem floors :
    (755 / 3072 : Rat) * (3125 / 546) * 800 / piHi > 358 ∧
      (755 / 3072 : Rat) * 4 * 800 / piHi > 250 := by
  constructor <;> decide +kernel

/-- For every lambda <= 1 the certified floor N >= F/lambda exceeds the largest g0 violation:
    lambda/8 < F with F = (755/3072) * 4 / piHi. -/
theorem floor_beats_violation (lam : Rat) (h1 : lam ≤ 1) :
    lam * (1 / 8) < (755 / 3072) * 4 / piHi := by
  have h : (1 / 8 : Rat) < (755 / 3072) * 4 / piHi := by decide +kernel
  grind

end X21G

#print axioms X21G.geom
#print axioms X21G.pow_ne
#print axioms X21G.d18_sign
#print axioms X21G.cf3_partial
#print axioms X21G.cf5_partial
#print axioms X21G.residue_sum
#print axioms X21G.stress_margin
#print axioms X21G.t6_witness
#print axioms X21G.h8
#print axioms X21G.born_opp0
#print axioms X21G.beta_l2
#print axioms X21G.floor_coefficients
#print axioms X21G.floors
#print axioms X21G.floor_beats_violation
