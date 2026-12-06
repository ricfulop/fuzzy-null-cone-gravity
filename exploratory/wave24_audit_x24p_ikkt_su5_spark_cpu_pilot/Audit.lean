/-
X24P audit: pure-Init Lean 4.36.0 restatement of the frozen grade reducers (verdict.py at the
Task 0 commit 81c9ef55) and the exact integer facts the audit relies on.

Covers exactly:
  * the five reducers (dynamics, radial, procedural, overall, strategy) as total functions on
    finite grade types, with one witness per label (erratum 33 reachability);
  * universal statements: any core dynamics FAIL gives REAL-HMC-INTEGRATION-DEFECT, and a
    REAL-HMC-INTEGRATION-DEFECT always sends the strategy to (d) HOLD;
  * the overall label for the measured audit grades, for every possible Probe D phase grade,
    and for the measured one (OPEN: Probe D blocked), with the measured strategy (d);
  * integer arithmetic: Ward target 4<S_B> = 18 d = 432 at d = 24, Pfaffian degree 8 d = 192,
    radial Gamma shape 18 d / 4 = 108, the 24P ledger total against its cap, the b_scaling
    count rule (12 of 24 ratios inside [1.5, 10] is below 75 percent), and the audit budget.
It does not cover any floating-point computation, sampling, or physics claim.
-/

inductive G3 where
  | pass | fail | open_
  deriving DecidableEq, Repr

inductive Robust where
  | robust | fragile
  deriving DecidableEq, Repr

inductive Proc where
  | clean | neutral | changing
  deriving DecidableEq, Repr

inductive Phase where
  | pass | tension | fail | open_
  deriving DecidableEq, Repr

inductive Regrade where
  | same | diffGrades | diffVerdict
  deriving DecidableEq, Repr

inductive Dyn where
  | benign | real | unresolved
  deriving DecidableEq, Repr

inductive Rad where
  | tail | equil | estimator | combined | unresolved
  deriving DecidableEq, Repr

inductive Overall where
  | confirmed | confirmedScope | amended | refuted
  deriving DecidableEq, Repr

inductive Strategy where
  | a | b | c | d
  deriving DecidableEq, Repr

def dynamics (rev sc sg rp : G3) : Dyn :=
  if rev = .fail ∨ sc = .fail ∨ sg = .fail then .real
  else if rev = .pass ∧ sc = .pass ∧ sg = .pass ∧ (rp = .pass ∨ rp = .open_) then .benign
  else .unresolved

/-- c_identity and c_equil take PASS/FAIL only; `true` means PASS. -/
def radial (ident : Bool) (rob : Robust) (assoc : G3) (equil : Bool) : Rad :=
  if ident = false ∨ rob = .fragile then .estimator
  else if assoc = .pass then (if equil then .tail else .combined)
  else if assoc = .fail ∧ equil = false then .equil
  else .unresolved

def procedural (freeze : Bool) (d10 d11 : Proc) : Proc :=
  if freeze = false ∨ d10 = .changing ∨ d11 = .changing then .changing
  else if d10 = .neutral ∨ d11 = .neutral then .neutral
  else .clean

def overall (aFixed : Bool) (aChain : G3) (dPhase : Phase) (ledger : Bool) (rg : Regrade)
    (dyn : Dyn) (rad : Rad) (proc : Proc) (ident : Bool) : Overall :=
  if aFixed = false ∨ aChain = .fail ∨ dPhase = .fail ∨ rg = .diffVerdict then .refuted
  else if ident = false ∨ ledger = false ∨ proc = .changing ∨ rg = .diffGrades ∨ dPhase = .tension
      ∨ (dyn = .real ∧ dPhase ≠ .pass) then .amended
  else if dyn = .real ∧ dPhase = .pass ∧ rad = .equil ∧ proc = .clean then .confirmed
  else .confirmedScope

def strategy (su6Low llrFeasible aFixed : Bool) (aChain : G3) (dPhase : Phase) (dyn : Dyn)
    (proc : Proc) : Strategy :=
  if aFixed = false ∨ aChain = .fail ∨ dPhase = .fail ∨ dyn = .real ∨ proc = .changing then .d
  else if su6Low then .a
  else if llrFeasible then .b
  else .c

/-! Reachability (erratum 33): one concrete witness per label. -/
theorem reach_benign : dynamics .pass .pass .pass .pass = .benign := by decide
theorem reach_real : dynamics .fail .pass .pass .pass = .real := by decide
theorem reach_unres : dynamics .pass .open_ .pass .pass = .unresolved := by decide
theorem reach_tail : radial true .robust .pass true = .tail := by decide
theorem reach_equil : radial true .robust .fail false = .equil := by decide
theorem reach_estim : radial true .fragile .pass true = .estimator := by decide
theorem reach_comb : radial true .robust .pass false = .combined := by decide
theorem reach_runres : radial true .robust .open_ true = .unresolved := by decide
theorem reach_clean : procedural true .clean .clean = .clean := by decide
theorem reach_neutral : procedural true .neutral .clean = .neutral := by decide
theorem reach_changing : procedural true .clean .changing = .changing := by decide
theorem reach_confirmed :
    overall true .pass .pass true .same .real .equil .clean true = .confirmed := by decide
theorem reach_scope :
    overall true .pass .pass true .same .benign .tail .clean true = .confirmedScope := by decide
theorem reach_amended :
    overall true .pass .pass false .same .benign .tail .clean true = .amended := by decide
theorem reach_refuted :
    overall true .fail .pass true .same .benign .tail .clean true = .refuted := by decide
theorem reach_a : strategy true true true .pass .pass .benign .clean = .a := by decide
theorem reach_b : strategy false true true .pass .pass .benign .clean = .b := by decide
theorem reach_c : strategy false false true .pass .pass .benign .clean = .c := by decide
theorem reach_d : strategy false true true .pass .fail .benign .clean = .d := by decide

/-! Universal statements. -/
theorem scaling_fail_is_real (rev sg rp : G3) : dynamics rev .fail sg rp = .real := by
  cases rev <;> cases sg <;> cases rp <;> decide

theorem real_forces_hold (s l f : Bool) (c : G3) (p : Phase) (q : Proc) :
    strategy s l f c p .real q = .d := by
  cases s <;> cases l <;> cases f <;> cases c <;> cases p <;> cases q <;> decide

/-! The measured audit grades (results/analysis.json). -/
theorem measured_dynamics : dynamics .pass .fail .pass .open_ = .real := by decide
theorem measured_radial : radial true .robust .pass true = .tail := by decide
theorem measured_procedural : procedural true .neutral .clean = .neutral := by decide

/-- With every measured grade fixed, the overall label as a function of the Probe D phase grade. -/
theorem measured_overall_any (p : Phase) :
    overall true .pass p true .same .real .tail .neutral true =
      (match p with
       | .pass => .confirmedScope
       | .fail => .refuted
       | _ => .amended) := by
  cases p <;> decide

/-- Probe D was blocked by the submitting-stall breaker, so its phase grade is OPEN. -/
theorem measured_overall :
    overall true .pass .open_ true .same .real .tail .neutral true = .amended := by decide

theorem measured_strategy :
    strategy false true true .pass .open_ .real .neutral = .d := by decide

/-! Integer facts. -/
theorem ward_target : 18 * 24 = 432 := by decide
theorem pfaffian_degree : 8 * 24 = 192 := by decide
theorem gamma_shape : 18 * 24 / 4 = 108 ∧ 18 * 24 % 4 = 0 := by decide
/-- 24P ledger in milli-core-seconds: 5,625,930 against the 2.0 core-h cap (7,200,000). -/
theorem ledger_24p_under_cap : 5625930 < 7200000 := by decide
/-- b_scaling: 12 of 24 qualifying ratios inside [1.5, 10] is below the 75 percent bar. -/
theorem scaling_fraction_fails : ¬ (3 * 24 ≤ 4 * 12) := by decide
/-- Audit budget in core-seconds: Stage 1-2 Spark process CPU (815.2 s, rounded up to 816),
Stage 3 (0 s, blocked before execution) and the full Stage 4 cap (1080 s) stay under 9000. -/
theorem audit_budget : 816 + 0 + 1080 ≤ 9000 ∧ 816 ≤ 1260 + 1260 := by decide
