/-!
Track 24J Lean check (Lean 4.36.0, pure Init, no Mathlib).

What this file covers, exactly:
1. Beta(3,3) mean. The 24E moment formula at k = 1 (common24j.beta_moment) equals (a + b)/2.
   It also proves the exact a3^2 row coefficients R1 = 313/2500 and R2 = 629/20000.
2. Residue bookkeeping. With t = -q and u = q - s, t u = -q^2 + q s. The Laurent coefficient of s^-1 in
   (t u / s) / s^k is q for k = 1 (cf3) and 0 for k = 3 (cf5).
3. Rank lemma. Take any rational 4x4 C and vectors c, S, y with C y = c (in Python, y is enclosed by a
   Krawczyk step). Then the four row targets at (g - A y, A) equal those at (g, 0) for every A. Hence,
   for any target predicate P that holds at (g, 0), no finite B bounds A = a3^2 over P-points. This is
   G4 OPEN-structural at one (lambda, l).
4. Bosonic control arithmetic. Given the rational hypothesis zeta(3) >= 12020569/10^7, the slack in
   (6.13) is f00 - a3^2 = 3 + 2 zeta(3) - 1 >= 44041138/10^7.
5. C5 v2.1 soundness lemmas.
   X02: a conversion box that contains the submitted box plus the declared shift contains every
   converted point.
   X03: a box separated from both enclosures of an edge sits on one side of the true edge, while a box
   endpoint inside an edge enclosure cannot be placed (hence INVALID).
6. A model of verdict.pilot_verdict on finite grade data, with the measured outcome
   PILOT-FAIL [G2-structural, G4-structural], the sensitivity outcome PILOT-FAIL [G4-structural],
   the stop rule, and the grade flips to A3-BOUND-CERTIFIED and A3-BOUND-PARTIAL.

Not covered: the arb enclosures of G0, the Krawczyk tiling and regularity of [C] (G3), the sympy
transcription of BKZ (6.11)-(6.13), the zeta(3) enclosure, and the C5 classifier code itself.
The verdict model mirrors verdict.py by hand. It is not extracted from it.
-/

namespace Pilot24J

/-! ## 1. Beta(3,3) mean and the a3^2 row coefficients -/

/-- common24j.beta_moment at k = 1: a * 60/(3*4*5) + (b - a) * 60/(4*5*6). -/
def betaMean (a b : Rat) : Rat := a * (60 / 60) + (b - a) * (60 / 120)

theorem betaMean_eq (a b : Rat) : betaMean a b = (a + b) / 2 := by
  unfold betaMean
  grind

theorem coeff_R1 : betaMean (1 / 2500) (1 / 4) = 313 / 2500 := by decide +kernel

theorem coeff_R2 : betaMean (1 / 2500) (1 / 16) = 629 / 20000 := by decide +kernel

/-! ## 2. Residue bookkeeping for a3^2 t u / s with t = -q, u = q - s -/

theorem tu_expand (q s : Rat) : (-q) * (q - s) = -(q * q) + q * s := by grind

/-- Laurent coefficient of s^n in (-(q^2) + q s) / s / s^k = -(q^2) s^-(k+1) + q s^-k. -/
def laurent (q : Rat) (k : Nat) (n : Int) : Rat :=
  (if n = -((k : Int) + 1) then -(q * q) else 0) + (if n = -(k : Int) then q else 0)

theorem residue_cf3 (q : Rat) : laurent q 1 (-1) = q := by
  unfold laurent
  grind

theorem residue_cf5 (q : Rat) : laurent q 3 (-1) = 0 := by
  unfold laurent
  grind

/-! ## 3. Rank lemma: four rows, five unknowns -/

def dot4 (r v : Fin 4 → Rat) : Rat := r 0 * v 0 + r 1 * v 1 + r 2 * v 2 + r 3 * v 3

/-- Row targets at one (lambda, l): t_f = S_f + sum_k C_fk g_k + c_f A. -/
def target (C : Fin 4 → Fin 4 → Rat) (c S g : Fin 4 → Rat) (A : Rat) : Fin 4 → Rat :=
  fun f => S f + dot4 (C f) g + c f * A

theorem ray_same_targets (C : Fin 4 → Fin 4 → Rat) (c S g y : Fin 4 → Rat)
    (hy : ∀ f, dot4 (C f) y = c f) (A : Rat) :
    target C c S (fun k => g k - A * y k) A = target C c S g 0 := by
  funext f
  have h := hy f
  have hA : A * dot4 (C f) y = A * c f := by rw [h]
  unfold target dot4 at *
  grind

theorem no_finite_bound (C : Fin 4 → Fin 4 → Rat) (c S g y : Fin 4 → Rat)
    (hy : ∀ f, dot4 (C f) y = c f) (P : (Fin 4 → Rat) → Prop) (hP : P (target C c S g 0)) :
    ¬ ∃ B : Rat, ∀ (g' : Fin 4 → Rat) (A : Rat), 0 ≤ A → P (target C c S g' A) → A ≤ B := by
  intro ⟨B, hB⟩
  rcases (Rat.le_total : (0 : Rat) ≤ B ∨ B ≤ 0) with h | h
  · have hin : P (target C c S (fun k => g k - (B + 1) * y k) (B + 1)) := by
      rw [ray_same_targets C c S g y hy]
      exact hP
    have hle := hB (fun k => g k - (B + 1) * y k) (B + 1) (by grind) hin
    grind
  · have hin : P (target C c S (fun k => g k - 1 * y k) 1) := by
      rw [ray_same_targets C c S g y hy]
      exact hP
    have hle := hB (fun k => g k - 1 * y k) 1 (by grind) hin
    grind

/-! ## 4. Bosonic control (BKZ (6.7) inside (6.13)), zeta(3) entering only through a rational bound -/

theorem bosonic_slack (z3 : Rat) (hz : 12020569 / 10000000 ≤ z3) :
    44041138 / 10000000 ≤ (3 + 2 * z3) - 1 := by grind

/-! ## 5. C5 v2.1 soundness lemmas (X02 containment, X03 edge separation) -/

theorem x02_conversion_sound (cvlo cvhi blo bhi slo shi g σ : Rat)
    (h1 : cvlo ≤ blo + slo) (h2 : bhi + shi ≤ cvhi)
    (hg1 : blo ≤ g) (hg2 : g ≤ bhi) (hs1 : slo ≤ σ) (hs2 : σ ≤ shi) :
    cvlo ≤ g + σ ∧ g + σ ≤ cvhi := by
  constructor <;> grind

/-- A box low end above the upper end of the lower-edge enclosure lies above the true edge. -/
theorem x03_separated (elo ehi edge lo : Rat) (_he1 : elo ≤ edge) (he2 : edge ≤ ehi) (hsep : ehi ≤ lo) :
    edge ≤ lo := by grind

/-- A box end strictly inside an edge enclosure cannot be placed: both sides are consistent. -/
theorem x03_inseparable (elo ehi lo : Rat) (h1 : elo ≤ lo) (h2 : lo < ehi) :
    (∃ e, elo ≤ e ∧ e ≤ ehi ∧ e ≤ lo) ∧ (∃ e, elo ≤ e ∧ e ≤ ehi ∧ lo < e) :=
  ⟨⟨elo, by grind, by grind, h1⟩, ⟨ehi, by grind, by grind, h2⟩⟩

/-! ## 6. Model of verdict.pilot_verdict -/

inductive Gate | g0 | g1 | g2 | g3 | g4
  deriving DecidableEq, Repr

inductive Kind | none | data | structural
  deriving DecidableEq, Repr

inductive Grade | pass | fail (k : Kind) | openG (k : Kind) | incomplete
  deriving DecidableEq, Repr

inductive Verdict | certified | partialBound (n : Nat) | pilotFail (fs : List (Gate × Kind)) | incomplete
  deriving DecidableEq, Repr

def kindOf : Grade → Kind
  | .fail k => k
  | .openG k => k
  | _ => .none

def isPass : Grade → Bool
  | .pass => true
  | _ => false

def isFail : Grade → Bool
  | .fail _ => true
  | _ => false

def isInc : Grade → Bool
  | .incomplete => true
  | _ => false

def pilot (g0 g1 g2 g3 : Grade) (g4 : List Grade) : Verdict :=
  let stop := (if isFail g0 then [(Gate.g0, kindOf g0)] else []) ++
    (if isFail g1 then [(Gate.g1, kindOf g1)] else [])
  if !stop.isEmpty then .pilotFail stop
  else if ([g0, g1, g2, g3] ++ g4).any isInc then .incomplete
  else
    let early := [g0, g1, g2, g3].all isPass
    let passing := (g4.filter isPass).length
    if early && passing == g4.length then .certified
    else if early && passing > 0 then .partialBound passing
    else
      let fs := ([(Gate.g0, g0), (Gate.g1, g1), (Gate.g2, g2), (Gate.g3, g3)].filter
        (fun p => !isPass p.2)).map (fun p => (p.1, kindOf p.2))
      let bad := g4.filter (fun x => !isPass x)
      let ks := (if bad.any (fun x => kindOf x == .data) then [Kind.data] else []) ++
        (if bad.any (fun x => kindOf x == .structural) then [Kind.structural] else [])
      .pilotFail (fs ++ ks.map (fun k => (Gate.g4, k)))

def openS : Grade := .openG .structural

/-- Measured: G0 PASS, G1 PASS, G2 FAIL-structural, G3 PASS, G4 OPEN-structural on P1-P4. -/
theorem measured_verdict :
    pilot .pass .pass (.fail .structural) .pass [openS, openS, openS, openS] =
      .pilotFail [(.g2, .structural), (.g4, .structural)] := by decide

/-- Sensitivity (G2' channel grade PASS). -/
theorem sensitivity_verdict :
    pilot .pass .pass .pass .pass [openS, openS, openS, openS] = .pilotFail [(.g4, .structural)] := by decide

theorem flip_certified :
    pilot .pass .pass .pass .pass [.pass, .pass, .pass, .pass] = .certified := by decide

theorem flip_partial :
    pilot .pass .pass .pass .pass [.pass, openS, openS, .pass] = .partialBound 2 := by decide

theorem stop_rule :
    pilot (.fail .data) .pass .pass .pass [.pass, .pass, .pass, .pass] = .pilotFail [(.g0, .data)] := by decide

end Pilot24J

#print axioms Pilot24J.betaMean_eq
#print axioms Pilot24J.coeff_R1
#print axioms Pilot24J.coeff_R2
#print axioms Pilot24J.tu_expand
#print axioms Pilot24J.residue_cf3
#print axioms Pilot24J.residue_cf5
#print axioms Pilot24J.ray_same_targets
#print axioms Pilot24J.no_finite_bound
#print axioms Pilot24J.bosonic_slack
#print axioms Pilot24J.x02_conversion_sound
#print axioms Pilot24J.x03_separated
#print axioms Pilot24J.x03_inseparable
#print axioms Pilot24J.measured_verdict
#print axioms Pilot24J.sensitivity_verdict
#print axioms Pilot24J.flip_certified
#print axioms Pilot24J.flip_partial
#print axioms Pilot24J.stop_rule
