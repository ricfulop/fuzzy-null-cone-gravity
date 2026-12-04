import Init

/-!
Track 21E pre-registration logic. Pure `Init`, Lean 4.36.0.

Scope: the fixed decision logic of `prereg_21e.json` only, in natural-number
arithmetic. A probability p is a fraction `num / den` with `0 < den`.

* `programTests`, `K`: the program-wide count of frozen data-facing tests (8).
* `multiplier`: K x 3 SN samples x 5 decision combinations = 120.
* `meets num den`: the program-adjusted familywise p, `120 * num / den`,
  is at most 27/10000. Since 27/10000 < 1 the cap at 1 never matters here.
* `adjudicate`: DORMANT before DR3, HOLD on a failed qualification or a
  straddling Monte Carlo interval, closed testing for the nested hypotheses
  (B1-B3 with M is rejected only together with Lambda exhaustion).
* Every verdict is CONDITIONAL and carries no derived Gate 5 credit.

It does not formalize the statistic, the likelihoods or the Monte Carlo.
-/

namespace Prereg21E

def programTests : List String :=
  ["17F-echo", "17F-wz", "17F-bao-z0.934", "19F-dr3-bao", "X19F-addendum",
   "19F-GW250114-echo", "21F-conditional-protocol", "21E"]

def K : Nat := 8
def nSN : Nat := 3
def nComb : Nat := 5
def multiplier : Nat := K * nSN * nComb

theorem countMatchesList : programTests.length = K := by decide

theorem multiplierValue : multiplier = 120 := by decide

/-- `120 * (num / den) ≤ 27 / 10000`, cross-multiplied. -/
def meets (num den : Nat) : Prop :=
  0 < den ∧ 10000 * (multiplier * num) ≤ 27 * den

instance (num den : Nat) : Decidable (meets num den) := by
  unfold meets; exact inferInstance

/-- The per-cell level alpha' = 2.25e-5 = 225/10^7 meets exactly; 226/10^7 does not. -/
theorem thresholdEdge :
    meets 225 10000000 ∧ ¬ meets 226 10000000 ∧ ¬ meets 0 0 := by decide

/-- The 21F level without program correction (K = 1) would have been 1.8e-4. -/
theorem uncorrectedLevelRejected : ¬ meets 18 100000 := by decide

/-- Monotonicity: a larger p (same denominator) cannot meet when a smaller one fails. -/
theorem meetsMonotone {a b d : Nat} (hab : a ≤ b) (hb : meets b d) : meets a d := by
  unfold meets at *
  refine ⟨hb.1, ?_⟩
  have h1 : multiplier * a ≤ multiplier * b := Nat.mul_le_mul_left _ hab
  have h2 : 10000 * (multiplier * a) ≤ 10000 * (multiplier * b) := Nat.mul_le_mul_left _ h1
  exact Nat.le_trans h2 hb.2

inductive Verdict where
  | killBridge | killLambdaOnly | notRejected | hold | dormant
  deriving DecidableEq, Repr

/-- Inputs: DR3 public; all qualifications pass; for the non-phantom test (N)
and the Lambda test (L), whether the point p and its upper 95% Monte Carlo
bound meet the program-adjusted threshold. -/
def adjudicate (dr3Public qualified nPoint nUpper lPoint lUpper : Bool) : Verdict :=
  if !dr3Public then .dormant
  else if !qualified then .hold
  else if nPoint != nUpper || lPoint != lUpper then .hold
  else if nUpper && lUpper then .killBridge
  else if lUpper then .killLambdaOnly
  else .notRejected

def isConditional (_ : Verdict) : Bool := true
def derivedGate5Credit (_ : Verdict) : Bool := false

theorem dormantBeforeRelease (q a b c d : Bool) :
    adjudicate false q a b c d = .dormant := by
  cases q <;> cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem holdOnFailedQualification (a b c d : Bool) :
    adjudicate true false a b c d = .hold := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

/-- Closed testing: the bridge is killed only when Lambda exhaustion is killed too. -/
theorem killImpliesLambdaKill (p q a b c d : Bool)
    (h : adjudicate p q a b c d = .killBridge) : c = true ∧ d = true ∧ a = true ∧ b = true := by
  cases p <;> cases q <;> cases a <;> cases b <;> cases c <;> cases d <;>
    simp [adjudicate] at h ⊢

/-- A significant N statistic alone (Lambda not rejected) never kills the bridge. -/
theorem gatedWithoutLambda :
    adjudicate true true true true false false = .notRejected := by rfl

theorem noDerivedCredit (v : Verdict) : derivedGate5Credit v = false ∧ isConditional v = true :=
  ⟨rfl, rfl⟩

end Prereg21E

#print axioms Prereg21E.countMatchesList
#print axioms Prereg21E.multiplierValue
#print axioms Prereg21E.thresholdEdge
#print axioms Prereg21E.uncorrectedLevelRejected
#print axioms Prereg21E.meetsMonotone
#print axioms Prereg21E.dormantBeforeRelease
#print axioms Prereg21E.holdOnFailedQualification
#print axioms Prereg21E.killImpliesLambdaKill
#print axioms Prereg21E.gatedWithoutLambda
#print axioms Prereg21E.noDerivedCredit
