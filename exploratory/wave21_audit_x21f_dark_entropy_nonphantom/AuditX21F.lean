import Init

/-!
Audit X21F certificates. Pure `Init`, Lean 4.36.0.

Scope: ordered-field and integer algebra only. Derivatives, the Einstein
equations and the FRW continuity equations are not formalized here; the
derivative identities are checked symbolically in `reproduce.py`.

* `monotoneTraceSign`: the Wave 14 Gate 3 monotone trace `S = k / rho`
  (chain rule written multiplicatively as `k * rhoSlope = -(rho * rho * sSlope)`)
  plus the separate-conservation balance `(3 H rho) u = -rhoSlope` gives
  `0 <= u`. This is the 21F O2 bridge with `C = rho^2 / k`.
* `totalNecThreshold` and `totalNecAllowsPhantom`: the total-fluid (apparent
  horizon) inequality at `a = 1` in a flat dust plus dark split.
* `frozenRuleMasksConditional`: a copy of 21F's frozen adjudication
  (`614a3af`, `Prereg21F.lean`) never returns `conditional` once a scoped
  certificate is present.
* `cayleyNormIdentity` and `cayleyNotMonotone`: an integer-scaled unitary
  rotation with a positive projector observable whose expectation rises and
  then falls.
* `globalSameGeometry`: positivity and opposite enthalpy signs of the audit's
  global same-geometry split on `0 < a <= 1`, written with `v = a^4` after
  multiplying every density by `3 a^3`.
-/

open Std Lean.Grind

namespace AuditX21F

section OrderedField

variable {F : Type} [Field F] [LE F] [LT F] [LawfulOrderLT F]
  [IsLinearOrder F] [OrderedRing F]

theorem monotoneTraceSign {hubble rho rhoSlope sSlope k u : F}
    (hH : 0 < hubble) (hRho : 0 < rho) (hK : 0 < k)
    (hEntropy : 0 ≤ sSlope)
    (chain : k * rhoSlope = -(rho * rho * sSlope))
    (balance : (3 * hubble * rho) * u = -rhoSlope) : 0 ≤ u := by
  have hThree : (0 : F) < 3 := by grind
  have hScale : 0 < k * (3 * hubble * rho) :=
    OrderedRing.mul_pos hK (OrderedRing.mul_pos (OrderedRing.mul_pos hThree hH) hRho)
  have hSq : 0 ≤ rho * rho * sSlope :=
    OrderedRing.mul_nonneg
      (OrderedRing.mul_nonneg (Preorder.le_of_lt hRho) (Preorder.le_of_lt hRho)) hEntropy
  have key : (k * (3 * hubble * rho)) * u = rho * rho * sSlope := by
    have h1 : (k * (3 * hubble * rho)) * u = k * ((3 * hubble * rho) * u) := by grind
    rw [h1, balance]
    grind
  apply LinearOrder.le_of_not_lt
  intro hNeg
  have hProd := OrderedRing.mul_neg_of_pos_of_neg hScale hNeg
  rw [key] at hProd
  exact (lt_iff_le_and_not_ge.mp hProd).2 hSq

theorem totalNecThreshold {omegaM onePlusW : F}
    (hLow : 3 / 10 ≤ omegaM) (hHigh : omegaM ≤ 1)
    (hW : -(3 / 7) ≤ onePlusW) :
    0 ≤ omegaM + (1 - omegaM) * onePlusW := by
  have hD : 0 ≤ 1 - omegaM := by grind
  have hShift : 0 ≤ onePlusW + 3 / 7 := by grind
  have hProd := OrderedRing.mul_nonneg hD hShift
  grind

theorem totalNecAllowsPhantom :
    (0 : F) < (3 / 10 : F) + (1 - 3 / 10) * (-(2 / 5) : F) ∧ (-(2 / 5) : F) < 0 := by
  grind

end OrderedField

/-- Verbatim copy of the frozen adjudication logic in 21F's `Prereg21F.lean`
at `614a3afecb3e3740071c3f8f320e69e0b1695736`; `test_x21f.py` checks the text. -/
inductive Verdict where
  | derived | conditional | notDerivable | unresolved
  deriving DecidableEq

def adjudicate (nativeChain scopedCertificate namedAdditionalChain : Bool) : Verdict :=
  match nativeChain, scopedCertificate, namedAdditionalChain with
  | true, false, _ => .derived
  | false, true, _ => .notDerivable
  | false, false, true => .conditional
  | _, _, _ => .unresolved

def eligible (verdict : Verdict) : Bool :=
  match verdict with
  | .derived | .conditional => true
  | _ => false

theorem frozenRuleMasksConditional :
    adjudicate false true true = .notDerivable ∧
    adjudicate false false true = .conditional ∧
    eligible (adjudicate false true true) = false ∧
    eligible (adjudicate false false true) = true := by decide

/-- One step of the integer-scaled Cayley rotation `5 U` with `U = [[3,-4],[4,3]]/5`. -/
def cayleyStep (p : Int × Int) : Int × Int :=
  (3 * p.1 - 4 * p.2, 4 * p.1 + 3 * p.2)

theorem cayleyNormIdentity (x y : Int) :
    (cayleyStep (x, y)).1 * (cayleyStep (x, y)).1 +
      (cayleyStep (x, y)).2 * (cayleyStep (x, y)).2 = 25 * (x * x + y * y) := by
  simp only [cayleyStep]
  grind

/-- With `q = diag(0,1)` and `psi_n = (5 U)^n e_1 / 5^n`, `<q>_n = y_n^2 / 25^n`.
The expectation rises from `n = 0` to `n = 1` and falls from `n = 2` to `n = 3`. -/
theorem cayleyNotMonotone :
    cayleyStep (1, 0) = (3, 4) ∧
    cayleyStep (cayleyStep (1, 0)) = (-7, 24) ∧
    cayleyStep (cayleyStep (cayleyStep (1, 0))) = (-117, 44) ∧
    (0 : Int) * 25 < 4 * 4 * 1 ∧
    (44 : Int) * 44 < 24 * 24 * 25 := by decide

section OrderedField2

variable {F : Type} [Field F] [LE F] [LT F] [LawfulOrderLT F]
  [IsLinearOrder F] [OrderedRing F]

/-- Global same-geometry split. With `v = a^4` and every density multiplied by
`3 a^3`: dust `(6, 12)`, dark `(12 v + 6, 12 v)`, dark enthalpy `(6 - 4 v, -4 v)`,
total enthalpy `12 - 4 v`. -/
theorem globalSameGeometry {v : F} (hv : 0 < v) (hv1 : v ≤ 1) :
    6 + (12 * v + 6) = 12 + 12 * v ∧
    0 < 12 * v + 6 ∧ 0 < 12 * v ∧
    0 < 6 - 4 * v ∧ -(4 * v) < 0 ∧ 0 < 12 - 4 * v := by
  grind

end OrderedField2

end AuditX21F

#print axioms AuditX21F.monotoneTraceSign
#print axioms AuditX21F.totalNecThreshold
#print axioms AuditX21F.totalNecAllowsPhantom
#print axioms AuditX21F.frozenRuleMasksConditional
#print axioms AuditX21F.cayleyNormIdentity
#print axioms AuditX21F.cayleyNotMonotone
#print axioms AuditX21F.globalSameGeometry
