/-
Wave 20 Track 20A: combinatorial core of the G05 folding certificate.
Pure Init, Lean 4.36.0.  What this file covers (and nothing more):

 1. Every adjacency-preserving involution of the 5-cycle (the affine A4
    diagram) that sends node 0 to node 3 is j -> 3 - j, i.e. the list
    [3,2,1,0,4]; it fixes exactly one node and has three orbits, so the
    folded Cartan has rank 3 - 1 = 2 < 4.  Node 0 is the component met by
    the zero section zeta, node 3 the component met by tau (k_tau = 3 is a
    computed input, not proved here).
 2. For every c in Z/5 the reflection j -> c - j is never the identity and
    has exactly one fixed point; the rotation j -> j + c is an involution
    only for c = 0.
 3. The induced map on Dynkin labels sends the ten weights of the 10 of
    su(5) onto their negatives (the 10bar) and the five weights of the 5
    onto the 5bar; hence it is not a Weyl group element.
 4. A chirality equal to its own negative vanishes (zero-chirality lemma,
    integer form); and n tau = (1 - n) tau has no integer solution, so no
    section in Z tau survives the quotient.
 5. Arithmetic headline numbers: bulk counts (10, 14) and (12, 12), the
    Euler number 432 from the U(1)-restricted SU(5) formula at S = c1,
    N_D3 = 432/48 + 32/16 = 11, h11 counts 15 and 9, and the tau window
    point t^2 + a t = 25 at (a, t) = (21/2, 2).

The geometric inputs (k_tau = 3, the section exchange, the push-forward
formula, the Enriques cohomology) are computed in Python or cited; the Lean
checks only the finite combinatorics and arithmetic built on them.
-/

def all5 : List (Fin 5) := [0, 1, 2, 3, 4]

def adj (i j : Fin 5) : Bool :=
  (j.val == (i.val + 1) % 5) || (i.val == (j.val + 1) % 5)

def mk (a b c d e : Fin 5) : Fin 5 → Fin 5
  | ⟨0, _⟩ => a
  | ⟨1, _⟩ => b
  | ⟨2, _⟩ => c
  | ⟨3, _⟩ => d
  | ⟨_ + 4, _⟩ => e

def preservesAdj (f : Fin 5 → Fin 5) : Bool :=
  all5.all fun i => all5.all fun j => adj (f i) (f j) == adj i j

def isInvol (f : Fin 5 → Fin 5) : Bool :=
  all5.all fun i => f (f i) == i

def fixedCount (f : Fin 5 → Fin 5) : Nat :=
  (all5.filter fun i => f i == i).length

/-- number of orbits of an involution: fixed points plus half the rest -/
def orbitCount (f : Fin 5 → Fin 5) : Nat :=
  fixedCount f + (5 - fixedCount f) / 2

def uniqueReflectionCheck : Bool :=
  all5.all fun a => all5.all fun b => all5.all fun c => all5.all fun d => all5.all fun e =>
    let f := mk a b c d e
    !(preservesAdj f && isInvol f && a == 3) ||
      (b == 2 && c == 1 && d == 0 && e == 4)

theorem unique_reflection_check : uniqueReflectionCheck = true := by decide

theorem unique_reflection_bool (a b c d e : Fin 5) :
    (!(preservesAdj (mk a b c d e) && isInvol (mk a b c d e) && a == 3) ||
      (b == 2 && c == 1 && d == 0 && e == 4)) = true := by
  revert a b c d e
  decide

theorem unique_reflection (a b c d e : Fin 5)
    (hadj : preservesAdj (mk a b c d e) = true)
    (hinv : isInvol (mk a b c d e) = true) (h0 : a = 3) :
    b = 2 ∧ c = 1 ∧ d = 0 ∧ e = 4 := by
  have h := unique_reflection_bool a b c d e
  subst h0
  simp [hadj, hinv] at h
  exact ⟨h.1.1.1, h.1.1.2, h.1.2, h.2⟩

def beta4 : Fin 5 → Fin 5 := mk 3 2 1 0 4

theorem beta4_is_diagram_involution :
    preservesAdj beta4 = true ∧ isInvol beta4 = true := by decide

theorem beta4_fixed_and_orbits :
    fixedCount beta4 = 1 ∧ orbitCount beta4 = 3 := by decide

theorem folded_rank_lt_su5_rank : orbitCount beta4 - 1 = 2 ∧ orbitCount beta4 - 1 < 4 := by
  decide

theorem reflection_never_identity (c : Fin 5) :
    (all5.any fun j => (c - j) != j) = true := by
  revert c
  decide

theorem reflection_one_fixed_point (c : Fin 5) :
    (all5.filter fun j => c - j == j).length = 1 := by
  revert c
  decide

theorem rotation_involution_iff_zero (c : Fin 5) :
    (all5.all fun j => (j + c) + c == j) = (c == 0) := by
  revert c
  decide

/-! Weights in Dynkin labels (Int^4) and the induced map. -/

abbrev W4 := Int × Int × Int × Int

def cartan (i : Nat) : W4 :=
  match i with
  | 0 => (2, -1, 0, 0)
  | 1 => (-1, 2, -1, 0)
  | 2 => (0, -1, 2, -1)
  | _ => (0, 0, -1, 2)

def w5 : List W4 :=
  [(1, 0, 0, 0), (-1, 1, 0, 0), (0, -1, 1, 0), (0, 0, -1, 1), (0, 0, 0, -1)]

def w10 : List W4 :=
  [(0, 1, 0, 0), (1, -1, 1, 0), (-1, 0, 1, 0), (1, 0, -1, 1), (-1, 1, -1, 1),
   (1, 0, 0, -1), (0, -1, 0, 1), (-1, 1, 0, -1), (0, -1, 1, -1), (0, 0, -1, 0)]

/-- lambda_i(beta_* C) = lambda_{perm i}(C), perm = [3,2,1,0,4], lambda_0 = -sum -/
def delta (v : W4) : W4 :=
  let (l1, l2, l3, l4) := v
  (l2, l1, -(l1 + l2 + l3 + l4), l4)

def neg (v : W4) : W4 :=
  let (l1, l2, l3, l4) := v
  (-l1, -l2, -l3, -l4)

def sameSet (xs ys : List W4) : Bool :=
  xs.length == ys.length && xs.all (fun v => ys.contains v) && ys.all (fun v => xs.contains v)

theorem delta_ten_to_tenbar : sameSet (w10.map delta) (w10.map neg) = true := by decide

theorem delta_five_to_fivebar : sameSet (w5.map delta) (w5.map neg) = true := by decide

theorem delta_not_weyl : sameSet (w10.map delta) w10 = false := by decide

theorem delta_involutive : (w10 ++ w5).all (fun v => delta (delta v) == v) = true := by decide

/-! Zero-chirality lemma (integer form). -/

theorem zero_chirality (chi : Int) (h : chi = -chi) : chi = 0 := by omega

theorem no_three_families (chi : Int) (h : chi = -chi) : chi ≠ 3 := by omega

/-- beta4 sends the section n tau to (1 - n) tau (t_tau after tau -> -tau), so no
    section in Z tau is invariant: the quotient has only a bisection. -/
theorem no_invariant_section (n : Int) : n ≠ 1 - n := by omega

/-! Arithmetic headline numbers. -/

theorem bulk_outer : 10 * 1 + 14 * 0 = 10 ∧ 10 * (0 + 0) + 14 * (0 + 1) = 14 := by decide

theorem bulk_inner : 12 * 1 + 12 * 0 = 12 ∧ 12 * (0 + 0) + 12 * (0 + 1) = 12 := by decide

/-- U(1)-restricted SU(5): 144 c1^3 + 12 c1 c2 - 264 S c1^2 + 162 S^2 c1 - 30 S^3
    at S = c1, c1^3 = 12, c1 c2 = 24 -/
theorem euler_cover : (144 * 12 + 12 * 24 - 264 * 12 + 162 * 12 - 30 * 12 : Int) = 432 := by
  decide

theorem nd3_orbifold : 432 = 48 * 9 ∧ 32 = 16 * 2 ∧ 9 + 2 = 11 := by decide

theorem h11_counts : 9 + 1 + 4 + 1 = 15 ∧ 6 + 1 + 2 = 9 := by decide

theorem tau_formula (a t : Rat) :
    (2 * t * t * 2 + 2 * a * t * 2) / 2 / 2 = t * t + a * t := by grind

theorem tau_window_point : (2 : Rat) * 2 + (21 / 2) * 2 = 25 := by decide +kernel

#print axioms unique_reflection
#print axioms reflection_one_fixed_point
#print axioms delta_ten_to_tenbar
#print axioms zero_chirality
#print axioms no_invariant_section
#print axioms tau_formula
#print axioms tau_window_point
