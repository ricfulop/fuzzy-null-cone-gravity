/-
Track 23H exact arithmetic (Lean 4.36.0, pure Init, Rat only).

Covers exactly:
* the classical fuzzy-sphere value of the symmetrized per-matrix trace (3 Omega/8)^2 N (N^2 - 1)/12 for the
  irreducible saddle: 45 at N = 4, Omega = 8 (the SU(4) Omega = 8 gate target), 3969/320 at N = 4,
  Omega = 21/5 (the rational (4)-sector part of the Omega = 4.2 target), 18 and 3969/800 at N = 3;
* the radial potential V(r) = C (r^4/2 - Omega r^3/3 + 3 Omega^2 r^2/64): its value -9 C Omega^4/8192 at
  r = 3 Omega/8 and 5 C Omega^4/24576 at r = Omega/8 (identities in Omega), hence the N = 4 barrier 25/2 at
  Omega = 8 (C = N (N^2 - 1)/4 = 15);
* the one-loop transverse mode sums sum_j (2j+1)/((9/64) j (j+1) + 1/32): 536/35 (j = 1, 2; N = 3) and
  7464/385 (j = 1, 2, 3; N = 4);
* the Ward targets 9D/2 and 18D for D = N^2 - 1 = 15;
* the |z| threshold arithmetic: (56/25)^2 = 3136/625 (|z| <= 2.24), (66/25)^2 = 4356/625 (|z| <= 2.64),
  the equivalence |a| <= c s <-> a^2 <= c^2 s^2 for s, c >= 0, the Bonferroni sums 2 (1/40) = 1/20 and
  6 (1/120) = 1/20, and the projected precision target (1/25)/(5/4) = 4/125.

It does not cover the Monte Carlo, the localization numbers, the normal quantiles (2.24 and 2.64 are frozen
rational thresholds) or any physical statement.
-/

def classicalTrace (N : Nat) (Om : Rat) : Rat :=
  (3 * Om / 8) * (3 * Om / 8) * ((N : Rat) * ((N : Rat) * (N : Rat) - 1) / 12)

theorem classical_su4_omega8 : classicalTrace 4 8 = 45 := by decide +kernel

theorem classical_su4_omega42 : classicalTrace 4 (21 / 5) = 3969 / 320 := by decide +kernel

theorem classical_su3_omega8 : classicalTrace 3 8 = 18 := by decide +kernel

theorem classical_su3_omega42 : classicalTrace 3 (21 / 5) = 3969 / 800 := by decide +kernel

def radialV (C Om r : Rat) : Rat :=
  C * (r * r * r * r / 2 - Om * r * r * r / 3 + 3 * Om * Om * r * r / 64)

theorem radial_minimum (C Om : Rat) :
    radialV C Om (3 * Om / 8) = -(9 * C * (Om * Om * Om * Om)) / 8192 := by
  unfold radialV
  grind

theorem radial_barrier (C Om : Rat) :
    radialV C Om (Om / 8) = 5 * C * (Om * Om * Om * Om) / 24576 := by
  unfold radialV
  grind

theorem casimir_su4 : ((4 : Rat) * (4 * 4 - 1)) / 4 = 15 := by decide +kernel

theorem barrier_su4_omega8 : radialV 15 8 1 = 25 / 2 := by decide +kernel

def modeTerm (j : Nat) : Rat :=
  (2 * (j : Rat) + 1) / ((9 / 64) * (j : Rat) * ((j : Rat) + 1) + 1 / 32)

theorem oneloop_su3 : modeTerm 1 + modeTerm 2 = 536 / 35 := by decide +kernel

theorem oneloop_su4 : modeTerm 1 + modeTerm 2 + modeTerm 3 = 7464 / 385 := by decide +kernel

theorem adjoint_su4_split : (3 : Nat) + 5 + 7 = 4 * 4 - 1 := by decide

theorem ward_su4 : (9 : Rat) * 15 / 2 = 135 / 2 ∧ (18 : Rat) * 15 = 270 := by decide +kernel

theorem z224_sq : (56 / 25 : Rat) * (56 / 25) = 3136 / 625 := by decide +kernel

theorem z264_sq : (66 / 25 : Rat) * (66 / 25) = 4356 / 625 := by decide +kernel

theorem bonferroni_gate : 2 * (1 / 40 : Rat) = 1 / 20 := by decide +kernel

theorem bonferroni_agree : 6 * (1 / 120 : Rat) = 1 / 20 := by decide +kernel

theorem precision_target : (1 / 25 : Rat) / (5 / 4) = 4 / 125 := by decide +kernel

/-- For s, c >= 0 and any a: -c s <= a <= c s iff a^2 <= c^2 s^2 (the |z| <= c test without a square root). -/
theorem ztest_square (a c s : Rat) (hc : 0 ≤ c) (hs : 0 ≤ s) :
    (-(c * s) ≤ a ∧ a ≤ c * s) ↔ a * a ≤ (c * c) * (s * s) := by
  have hcs : 0 ≤ c * s := Rat.mul_nonneg hc hs
  have key : (c * c) * (s * s) = (c * s) * (c * s) := by grind
  rw [key]
  constructor
  · intro ⟨h1, h2⟩
    have p1 : 0 ≤ c * s - a := by grind
    have p2 : 0 ≤ c * s + a := by grind
    have := Rat.mul_nonneg p1 p2
    grind
  · intro h
    constructor
    · apply Classical.byContradiction
      intro hn
      have q1 : 0 < -(c * s) - a := by grind
      have q3 : 0 < c * s - a := by grind
      have := Rat.mul_pos q1 q3
      grind
    · apply Classical.byContradiction
      intro hn
      have q1 : 0 < a - c * s := by grind
      have q3 : 0 < a + c * s := by grind
      have := Rat.mul_pos q1 q3
      grind

#print axioms classical_su4_omega8
#print axioms radial_minimum
#print axioms radial_barrier
#print axioms barrier_su4_omega8
#print axioms oneloop_su4
#print axioms ztest_square
