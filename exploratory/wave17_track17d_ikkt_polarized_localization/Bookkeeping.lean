import Init

namespace PolarizedIKKT

def words (alphabet : List Nat) : Nat → List (List Nat)
  | 0 => [[]]
  | k + 1 => alphabet.flatMap fun a => (words alphabet k).map (a :: ·)

def ascending : List Nat → Bool
  | [] => true
  | [_] => true
  | a :: b :: t => a ≤ b && ascending (b :: t)

def partitions (n : Nat) : List (List Nat) :=
  (List.range (n + 1)).flatMap fun k =>
    (words ((List.range n).map (· + 1)) k).filter fun s =>
      s.sum == n && ascending s

def factorial : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * factorial n

def symmetry (s : List Nat) : Nat :=
  (s.eraseDups.map fun a => factorial (s.count a)).prod

def qmul (a b : Nat × Nat) : Nat × Nat := (a.1 * b.1, a.2 * b.2)
def qadd (a b : Nat × Nat) : Nat × Nat :=
  (a.1 * b.2 + b.1 * a.2, a.2 * b.2)
abbrev qeq (a b : Nat × Nat) : Prop := a.1 * b.2 = b.1 * a.2

def irrep (n : Nat) : Nat × Nat :=
  (List.range (n - 1)).foldl (fun c k =>
    qmul c ((3 * (k + 1) + 2)^3, (3 * (k + 1) + 1)^3)) (1, n)

def divisorWeight (n : Nat) : Nat × Nat :=
  (((List.range n).map (· + 1)).filter fun k => n % k == 0).foldl
    (fun s k => qadd s (1, k * k)) (0, 1)

theorem sectors3 : partitions 3 = [[3], [1, 2], [1, 1, 1]] := by decide
theorem sectors4 : partitions 4 = [[4], [1, 3], [2, 2], [1, 1, 2], [1, 1, 1, 1]] := by decide
theorem counts : ((partitions 3).length, (partitions 4).length) = (3, 5) := by decide
theorem symmetry3 : (partitions 3).map symmetry = [1, 1, 6] := by decide
theorem symmetry4 : (partitions 4).map symmetry = [1, 1, 2, 2, 24] := by decide
theorem irreducibles :
    qeq (irrep 2) (125, 128) ∧ qeq (irrep 3) (1000, 1029) ∧
    qeq (irrep 4) (1331, 1372) := by decide

-- The sector ratios are inputs to these identities. No contour operator is formalized.
theorem sum2 : qeq (qadd (35, 128) (irrep 2)) (divisorWeight 2) := by decide
theorem sum3 :
    qeq ([(20003, 154350), (499, 51450), irrep 3].foldl qadd (0, 1))
      (divisorWeight 3) := by decide
theorem sum4 :
    qeq ([(21559315153, 280985600000), (638072111, 140492800000), (403, 351232),
      (23375021, 89915392), irrep 4].foldl qadd (0, 1)) (divisorWeight 4) := by decide
theorem exactTargets :
    qeq (divisorWeight 2) (5, 4) ∧ qeq (divisorWeight 3) (10, 9) ∧
    qeq (divisorWeight 4) (21, 16) := by decide

#print axioms sectors3
#print axioms sectors4
#print axioms counts
#print axioms symmetry3
#print axioms symmetry4
#print axioms irreducibles
#print axioms sum2
#print axioms sum3
#print axioms sum4
#print axioms exactTargets

end PolarizedIKKT
