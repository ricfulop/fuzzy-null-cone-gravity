/-
X23E audit: exact integer checks (pure Init, Lean 4.36.0).

Covers:
  * odd lattice of a Model I dP5 in D4 coordinates: exactly 24 norm-2 vectors in the box [-2,2]^4
    (|y_i| >= 2 already gives norm >= 4, see `normBound`), split 8:8:8 by the mod-2 pairing with a
    D4 basis (the three nontrivial classes of Lambda/2 Lambda^dual), none in the trivial class;
  * every root lifted to Pic(S) is sigma-odd, of anticanonical degree 0, with chi(f) = chi(f+K) = 0;
  * unit-stretch threshold: with zeta(3) <= 1.20206 and pi >= 3.14159, |chi| <= 1100 gives
    xi = |chi| zeta(3)/(16 pi^3) < 8/3; with zeta(3) >= 1.20205 and pi <= 3.1416, |chi| >= 1101 gives
    xi > 8/3 (cross-multiplied integer inequalities; the decimal brackets are inputs, not proved here);
  * arXiv:2107.09064 Sec. 6.1: N = kappa(M) from the printed Eq. (6.5), N (116 p) = 116 K, K.p = 0,
    -M.K = 112 (main) and -M.K = 85 (second vacuum; the paper prints -M.K/2 = 83/2).
Not covered: any cohomology beyond Riemann-Roch arithmetic, the potential, or numerics.
-/

def box : List Int := [-2, -1, 0, 1, 2]

def d4Box : List (List Int) :=
  box.flatMap fun a => box.flatMap fun b => box.flatMap fun c => box.map fun d => [a, b, c, d]

def sumL (y : List Int) : Int := y.foldl (· + ·) 0
def norm4 (y : List Int) : Int := sumL (y.map fun t => t * t)
def dotL (x y : List Int) : Int := sumL (List.zipWith (· * ·) x y)

def roots : List (List Int) :=
  d4Box.filter fun y => sumL y % 2 == 0 && norm4 y == 2

def d4Basis : List (List Int) := [[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]]

def classKey (y : List Int) : List Int := d4Basis.map fun b => dotL y b % 2

def classSize (k : List Int) : Nat := (roots.filter fun y => classKey y == k).length

theorem normBound (n : Nat) (h : 2 ≤ n) : 4 ≤ n * n := Nat.mul_le_mul h h

theorem rootCount : roots.length = 24 := by decide

theorem rootClasses :
    classSize [0, 1, 0, 0] = 8 ∧ classSize [1, 1, 1, 1] = 8 ∧ classSize [1, 0, 1, 1] = 8 ∧
    classSize [0, 0, 0, 0] = 0 := by decide

-- Pic(S): (h, e1..e5), h^2 = 1, e_i^2 = -1.
def pic (x y : List Int) : Int :=
  match x, y with
  | a :: xs, b :: ys => a * b - dotL xs ys
  | _, _ => 0

def KS : List Int := [-3, 1, 1, 1, 1, 1]
def HS : List Int := [3, -1, -1, -1, -1, -1]
def AI : List Int := [1, -1, 0, 0, 0, 0]
def BI : List Int := [2, 0, -1, -1, -1, -1]

def lift (y : List Int) : List Int := (-(sumL y / 2)) :: (sumL y / 2) :: y
def addL (x y : List Int) : List Int := List.zipWith (· + ·) x y
def sigma (x : List Int) : List Int :=
  List.zipWith (· - ·) (addL (AI.map (pic x BI * ·)) (BI.map (pic x AI * ·))) x
def chiTwice (l : List Int) : Int := 2 + pic l (List.zipWith (· - ·) l KS)

theorem rootsOnS :
    roots.all (fun y =>
      sigma (lift y) == (lift y).map (- ·) && pic (lift y) HS == 0 &&
      chiTwice (lift y) == 0 && chiTwice (addL (lift y) KS) == 0) = true := by decide

theorem stretchBelow : 1100 * 120206 * 3 * 10 ^ 15 < 128 * 314159 ^ 3 * 10 ^ 5 := by decide
theorem stretchAbove : 128 * 31416 ^ 3 * 10 ^ 5 < 1101 * 120205 * 3 * 10 ^ 12 := by decide

-- arXiv:2107.09064 Eq. (6.5), display entries kappa_{a'ab} with a' <= a <= b (0-based here).
def kapTable : List (Nat × Nat × Nat × Int) :=
  [(0,0,0,89), (0,0,2,16), (0,0,3,12), (0,0,4,7), (0,2,3,3), (0,3,4,3), (0,4,4,-3),
   (1,1,1,8), (1,1,2,-2), (1,1,3,-2), (1,1,4,-2), (1,2,3,1), (1,3,4,1), (4,4,4,-1)]

def sort3 (a b c : Nat) : Nat × Nat × Nat :=
  let x := min a (min b c)
  let z := max a (max b c)
  (x, a + b + c - x - z, z)

def kap (a b c : Nat) : Int :=
  match kapTable.find? (fun e => (e.1, e.2.1, e.2.2.1) == sort3 a b c) with
  | some e => e.2.2.2
  | none => 0

def idx : List Nat := [0, 1, 2, 3, 4]
def nMat (m : List Int) : List (List Int) :=
  idx.map fun a => idx.map fun b => sumL (idx.map fun c => kap a b c * m.getD c 0)
def matVec (n : List (List Int)) (v : List Int) : List Int := n.map fun row => dotL row v

def mMain : List Int := [0, 2, 4, 11, -8]
def kMain : List Int := [8, -15, 11, -2, 13]
def p116 : List Int := [14, 30, 101, 302, -13]          -- 116 * (7/58, 15/58, 101/116, 151/58, -13/116)
def mAlt : List Int := [0, 2, 4, 13, -8]
def kAlt : List Int := [0, -14, 9, -1, 10]
def p280 : List Int := [36, -2, 141, 567, -73]          -- 280 * (9/70, -1/140, 141/280, 81/40, -73/280)

theorem controlMain :
    matVec (nMat mMain) p116 = kMain.map (116 * ·) ∧ dotL kMain p116 = 0 ∧
    -(dotL mMain kMain) = 112 := by decide

theorem controlAlt :
    matVec (nMat mAlt) p280 = kAlt.map (280 * ·) ∧ dotL kAlt p280 = 0 ∧
    -(dotL mAlt kAlt) = 85 := by decide

#print axioms normBound
#print axioms rootCount
#print axioms rootClasses
#print axioms rootsOnS
#print axioms stretchBelow
#print axioms stretchAbove
#print axioms controlMain
#print axioms controlAlt
