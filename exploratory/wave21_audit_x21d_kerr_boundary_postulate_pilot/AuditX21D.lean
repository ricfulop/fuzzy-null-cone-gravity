/-
Audit X21D, pure Init (Lean 4.36). Exact facts behind the audit verdicts.

Covered: (1) the 21D outcome rule cannot emit a PASS class, and the frozen
gate logic leaves P-FN UNDETERMINED without a quantitative well-posedness gate
even after its flux map is closed; (2) window floors at the frozen and the
less conservative thresholds; (3) rational gain-gate inequalities for the
converted P-FN reflectivity, including the universal 138% amplification
bound taken as a hypothesis; (4) algebraic identities and inequalities used by
the screen certificates (Cayley difference, Schur notch factor, Blaschke
factor, Friedrich-Nagy dissipativity, the |Z_b| <= 2A constant with pi as a
rational hypothesis). Not covered: anything about Kerr gains, spheroidal or
Teukolsky-Starobinsky numerics, transcendental functions, or the Einstein
initial-boundary value problem.
-/

namespace AuditX21D

inductive Outcome where
  | parameterFixedPass | familyPass | fail | undetermined
  deriving DecidableEq, Repr

inductive Cand where
  | pM | pD | pB | pAQ | pII | pFN
  deriving DecidableEq, Repr

/-- The classification rule exactly as coded in 21D's summarize_candidates. -/
def status21D (c : Cand) (survives : Bool) : Outcome :=
  if c = Cand.pM ∨ survives = false then Outcome.fail else Outcome.undetermined

theorem passUnreachableInCode (c : Cand) (s : Bool) :
    status21D c s ≠ Outcome.parameterFixedPass ∧ status21D c s ≠ Outcome.familyPass := by
  cases c <;> cases s <;> decide

structure Gates where
  gain : Bool
  constraints : Bool
  fluxMap : Bool
  wellPosed : Bool
  deriving DecidableEq, Repr

/-- The frozen outcome definitions of prereg_21d.json (ef0db23). -/
def frozenOutcome (zeroEcho decisiveFail paramFixed : Bool) (g : Gates) : Outcome :=
  if zeroEcho = true ∨ decisiveFail = true then Outcome.fail
  else if g.gain = true ∧ g.constraints = true ∧ g.fluxMap = true ∧ g.wellPosed = true then
    (if paramFixed = true then Outcome.parameterFixedPass else Outcome.familyPass)
  else Outcome.undetermined

theorem noPassWithoutWellPosedness (z f p : Bool) (g : Gates) (h : g.wellPosed = false) :
    frozenOutcome z f p g ≠ Outcome.parameterFixedPass ∧
    frozenOutcome z f p g ≠ Outcome.familyPass := by
  cases z <;> cases f <;> cases p <;> cases g with
  | mk a b c d => subst h; cases a <;> cases b <;> cases c <;> decide

/-- P-FN after the audit's flux conversion: gain, constraint and flux-map gates
met, quantitative well-posedness open. -/
theorem pfnConvertedStillUndetermined :
    frozenOutcome false false false ⟨true, true, true, false⟩ = Outcome.undetermined := by
  decide

/-- N background windows with zero exceedances reach p = 1/(N+1) <= 27/D,
and N is the least such count. -/
def isFloor (D N : Nat) : Prop := D ≤ (N + 1) * 27 ∧ N * 27 < D

instance (D N : Nat) : Decidable (isFloor D N) := by
  unfold isFloor; exact inferInstance

theorem frozenLocalDenominator : 10000 * 8 * 6 * 3 = 1440000 := by decide
theorem floorFrozenLocal : isFloor 1440000 53333 := by decide
theorem floorOnePostulate : isFloor (10000 * 8 * 3) 8888 := by decide
theorem floorJointStatistic : isFloor (10000 * 8) 2962 := by decide
theorem floorSingleWindow : isFloor 10000 370 := by decide

/-- A 4096 s file holds 12800 windows of 0.32 s and 2432 of 32/19 s; both are
below the frozen floor. -/
theorem eventFileShort :
    12800 * 32 = 409600 ∧ 2432 * 32 ≤ 4096 * 19 ∧ 2433 * 32 > 4096 * 19 ∧
    12800 < 53333 ∧ 2432 < 53333 := by decide

/-- Converted P-FN: energy reflectivity 1/2 against the guarded peak gain. -/
theorem pfnClearsGuardedPeak (G : Rat) (h : G ≤ 1005318844575952 / 1000000000000000) :
    G * (1 / 2) < 1 := by grind

/-- Universal version: any amplitude gain with G^2 <= 2.38 (138% maximum
power amplification of gravitational waves by Kerr, a literature input). -/
theorem pfnClearsAnyKerr (G : Rat) (h0 : 0 ≤ G) (h : G * G ≤ 238 / 100) :
    G * (1 / 2) < 1 := by
  apply Classical.byContradiction
  intro hn
  have h2 : 2 ≤ G := by grind
  have hA : G * 2 ≤ G * G := Rat.mul_le_mul_of_nonneg_left h2 h0
  grind

/-- Friedrich-Nagy (7.15): |alpha| + |beta| <= 1 implies |alpha|^2 + |beta|^2 <= 1. -/
theorem fnDissipative (a b : Rat) (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a + b ≤ 1) :
    a * a + b * b ≤ 1 := by
  have hab : 0 ≤ a * b := Rat.mul_nonneg ha hb
  have hs : (a + b) * (a + b) ≤ (a + b) * 1 := Rat.mul_le_mul_of_nonneg_left h (by grind)
  grind

theorem pfnPointDissipative : (0 : Rat) + 1 / 2 ≤ 1 := by decide +kernel

/-- Horizon flux prefactors differ by 16 and Z_refl = (beta/4) conj(Y_hole). -/
theorem fluxConstant : (64 / 4 : Rat) * ((1 / 4) * (1 / 4)) = 1 := by decide +kernel

/-- Cayley map difference: R(Z1) - R(Z2) = 2 (Z2 - Z1) / ((1+Z1)(1+Z2)). -/
theorem cayleyDifference (z1 z2 : Rat) :
    (1 - z1) * (1 + z2) - (1 - z2) * (1 + z1) = 2 * (z2 - z1) := by grind

/-- Blaschke factor (nu - i)/(nu + i) is contractive for Im nu >= 0. -/
theorem blaschke (x y : Rat) (hy : 0 ≤ y) :
    x * x + (y - 1) * (y - 1) ≤ x * x + (y + 1) * (y + 1) := by grind

/-- One P-AQ notch factor (s + i n h)/(s + w h + i n h) is Schur for Re s >= 0. -/
theorem notchSchur (sr si nh wh : Rat) (hs : 0 ≤ sr) (hw : 0 ≤ wh) :
    sr * sr + (si + nh) * (si + nh) ≤ (sr + wh) * (sr + wh) + (si + nh) * (si + nh) := by
  have h1 : 0 ≤ sr * wh := Rat.mul_nonneg hs hw
  have h2 : 0 ≤ wh * wh := Rat.mul_nonneg hw hw
  grind

/-- |Z_b| <= c A with c^2 = 1 + (2 f / pi)^2 <= 4 when f <= 1.7628 and pi >= 3.14159. -/
theorem bathConstant (f p : Rat) (hf0 : 0 ≤ f) (hf : f ≤ 17628 / 10000)
    (hp : 314159 / 100000 ≤ p) : 4 * (f * f) ≤ 3 * (p * p) := by
  have hc : (0 : Rat) ≤ 17628 / 10000 := by decide +kernel
  have h1 : f * f ≤ f * (17628 / 10000) := Rat.mul_le_mul_of_nonneg_left hf hf0
  have h2 : f * (17628 / 10000) ≤ (17628 / 10000) * (17628 / 10000) := by grind
  have hp0 : (0 : Rat) ≤ p := by grind
  have h3 : p * (314159 / 100000) ≤ p * p := Rat.mul_le_mul_of_nonneg_left hp hp0
  have h4 : (314159 / 100000) * (314159 / 100000) ≤ p * (314159 / 100000) := by grind
  grind

end AuditX21D

#print axioms AuditX21D.passUnreachableInCode
#print axioms AuditX21D.noPassWithoutWellPosedness
#print axioms AuditX21D.pfnConvertedStillUndetermined
#print axioms AuditX21D.floorFrozenLocal
#print axioms AuditX21D.pfnClearsAnyKerr
#print axioms AuditX21D.fnDissipative
#print axioms AuditX21D.bathConstant
