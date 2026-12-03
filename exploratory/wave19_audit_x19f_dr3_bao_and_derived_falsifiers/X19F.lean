/-
Audit X19F: exact bookkeeping behind the power verdict (pure Init, Lean 4.36.0, rationals only).

Covered (certified, exact):
  1. Nested-increment identity: with b * r = 1 (b = conditional regression weight, r = V3/V2),
     (1 - b)^2 = (r - 1) * b * (1 - b). Hence for fixed point hypotheses in one bin the conditional
     separation obeys D^2 = (r - 1) * Delta^2 / sigma2^2: it grows only with the new volume beyond DR2.
  2. Slot arithmetic: 2 routes x 4 references = 8 slots; the per-tail level of 2 one-sided slots is
     8 times that of 8 two-sided slots at the same familywise alpha.
  3. Route A, LCDM: the DR2-conditional guard (lower edge 20.980771) lies below the Planck-only anchor's
     lower edge (21.998395 - 3.584693 * 0.229197 - 0.02), so the guard sets the hull's lower edge.
  4. The Union3 conditional mean 21.663136 sits between 3.4 and 3.5 forecast SDs (0.198141) above that
     edge; with the standard normal tail values supplied as hypotheses this brackets the route-A power.
  5. Outcome labels are exhaustive for the two one-sided slots, and the min-over-band rule is conservative:
     raising the threshold can only remove rejections.
Not covered: the Gaussian model, CAMB/Planck propagation, Monte Carlo power numbers, erfc evaluation,
DR3 eligibility, and every physics statement.
-/
namespace X19F

/-- 1. Nested-increment identity. -/
theorem nested_increment (b r : Rat) (h : b * r = 1) :
    (1 - b) * (1 - b) = (r - 1) * (b * (1 - b)) := by
  grind

/-- 1'. Separation identity: (D sigma2)^2 * b(1-b) form of D^2 = (r-1) Delta^2 / sigma2^2. -/
theorem separation_scaling (b r Δ : Rat) (h : b * r = 1) :
    ((1 - b) * Δ) * ((1 - b) * Δ) = ((r - 1) * (Δ * Δ)) * (b * (1 - b)) := by
  grind

/-- 19F central route-B numbers: r = 5/3, b = 3/5 satisfy the hypothesis; the increment is 2/3 DR2. -/
theorem central_route_b : (3 / 5 : Rat) * (5 / 3) = 1 ∧ (5 / 3 : Rat) - 1 = 2 / 3 := by
  constructor <;> decide +kernel

/-- 2. Slot arithmetic. -/
theorem eight_slots : 2 * 4 = (8 : Nat) := by decide

theorem per_tail_ratio (α : Rat) : (α / 2) = 8 * (α / 16) := by
  grind

/-- 3. Guard below anchor in route A (LCDM). -/
theorem guard_sets_lower_edge :
    (20980771 / 1000000 : Rat) < 21998395 / 1000000 - (3584693 / 1000000) * (229197 / 1000000) - 2 / 100 := by
  decide +kernel

/-- 4. Distance of the Union3 conditional mean to the route-A LCDM lower edge, in forecast SDs. -/
theorem union3_gap_bracket :
    (34 / 10 : Rat) * (198141 / 1000000) < 21663136 / 1000000 - 20980771 / 1000000 ∧
    (21663136 / 1000000 : Rat) - 20980771 / 1000000 < (35 / 10) * (198141 / 1000000) := by
  constructor <;> decide +kernel

/-- 4'. Power bracket from supplied normal tails Phi(-3.5) <= 2.33e-4 and Phi(-3.4) <= 3.38e-4:
    the route-A power is below 3.38e-4, far below the one-sided 3-sigma size bound 1.35e-3. -/
theorem power_bracket (p tail34 : Rat) (hp : p ≤ tail34) (ht : tail34 ≤ 338 / 1000000) :
    p < 135 / 100000 := by
  have : (338 / 1000000 : Rat) < 135 / 100000 := by decide +kernel
  grind

/-- 5. Outcome labels for the two one-sided slots. -/
inductive Outcome
  | neither | lcdmRejected | union3Rejected | both | hold
  deriving DecidableEq

def label (eligible rejL rejU : Bool) : Outcome :=
  if eligible then
    match rejL, rejU with
    | true, true => .both
    | true, false => .lcdmRejected
    | false, true => .union3Rejected
    | false, false => .neither
  else .hold

theorem labels_exhaustive (o : Outcome) : ∃ e l u, label e l u = o := by
  cases o
  · exact ⟨true, false, false, rfl⟩
  · exact ⟨true, true, false, rfl⟩
  · exact ⟨true, false, true, rfl⟩
  · exact ⟨true, true, true, rfl⟩
  · exact ⟨false, false, false, rfl⟩

/-- Min-over-band rejection: reject iff every band statistic exceeds the threshold. -/
def rejects (z : Rat) : List Rat → Bool
  | [] => true
  | t :: ts => decide (z < t) && rejects z ts

theorem rejects_monotone (z z' : Rat) (hz : z ≤ z') :
    ∀ l : List Rat, rejects z' l = true → rejects z l = true
  | [] => fun _ => rfl
  | t :: ts => by
    intro h
    simp only [rejects, Bool.and_eq_true, decide_eq_true_eq] at h ⊢
    have h1 : z < t := by grind
    exact ⟨h1, rejects_monotone z z' hz ts h.2⟩

theorem rejects_sound (z : Rat) : ∀ l : List Rat, rejects z l = true → ∀ t ∈ l, z < t
  | [] => fun _ t ht => by cases ht
  | s :: ts => by
    intro h t ht
    simp only [rejects, Bool.and_eq_true, decide_eq_true_eq] at h
    cases ht with
    | head => exact h.1
    | tail _ hmem => exact rejects_sound z ts h.2 t hmem

end X19F

#print axioms X19F.nested_increment
#print axioms X19F.separation_scaling
#print axioms X19F.central_route_b
#print axioms X19F.eight_slots
#print axioms X19F.per_tail_ratio
#print axioms X19F.guard_sets_lower_edge
#print axioms X19F.union3_gap_bracket
#print axioms X19F.power_bracket
#print axioms X19F.labels_exhaustive
#print axioms X19F.rejects_monotone
#print axioms X19F.rejects_sound
