import Init

def metric (i : Nat) : Int := if i == 0 || i == 5 then -1 else 1

def orientation (u v p q : Nat) : Int :=
  if u == p && v == q then 1 else if u == q && v == p then -1 else 0

def term (a b u v p q : Nat) : Int :=
  if a == b then metric a * orientation u v p q else 0

def coeff (a b c d p q : Nat) : Int :=
  term a c b d p q - term a d b c p q - term b c a d p q + term b d a c p q

def basis : List (Nat × Nat) :=
  (List.range 6).flatMap fun q => (List.range q).map fun p => (p,q)

def nested (axis mu p q : Nat) : Int :=
  ((List.range 4).map (fun nu =>
    (basis.map fun (u,v) =>
      - metric nu * coeff nu axis mu axis u v * coeff nu axis u v p q).sum)).sum

def spacetimeCoefficients (axis : Nat) : List (List Int) :=
  (List.range 4).map fun mu => basis.map fun (p,q) => nested axis mu p q

def diagonal (axis : Nat) (k : Int) : List (List Int) :=
  (List.range 4).map fun mu => basis.map fun (p,q) =>
    if p == mu && q == axis then k else 0

theorem momentumEmbedding : spacetimeCoefficients 4 = diagonal 4 3 := by decide
theorem positionEmbedding : spacetimeCoefficients 5 = diagonal 5 (-3) := by decide

def eps (i j k : Nat) : Int :=
  if i == j || i == k || j == k then 0
  else if (i,j,k) == (0,1,2) || (i,j,k) == (1,2,0) || (i,j,k) == (2,0,1) then 1
  else -1

def indices : List Nat := [0,1,2]

def compactDouble (i p : Nat) : Int :=
  (indices.flatMap fun j => indices.map fun k => - eps j i k * eps j k p).sum

def cubicContraction (i p : Nat) : Int :=
  (indices.flatMap fun j => indices.map fun k => eps i j k * eps j k p).sum

theorem compactDoubleExact :
    (indices.map fun i => indices.map fun p => compactDouble i p) =
    [[2,0,0],[0,2,0],[0,0,2]] := by decide
theorem cubicExact :
    (indices.map fun i => indices.map fun p => cubicContraction i p) =
    [[2,0,0],[0,2,0],[0,0,2]] := by decide

-- Soft action: compact equation in units of Omega^2 X with denominator 2.
theorem softCompactCancellation : compactDouble 0 0 * 3 - 6 = 0 := by decide
-- Polarized continuation: parallel equation in units of Omega^2 X, denominator 96.
theorem polarParallelCancellation : nested 5 0 0 5 + 3 = 0 := by decide
-- Polarized compact equation: denominator 64, radius k/8 in units of Omega.
def polarCompact (k : Int) : Int :=
  compactDouble 0 0 * k * k + 6 - 4 * cubicContraction 0 0 * k

theorem polarCompactLarge : polarCompact 3 = 0 := by decide
theorem polarCompactSmall : polarCompact 1 = 0 := by decide

inductive Verdict where
  | save | retire | hold
  deriving DecidableEq

def grade (affirmative noGo proxy : Bool) : Verdict :=
  if proxy then .hold
  else match affirmative, noGo with
  | true, false => .save
  | false, true => .retire
  | _, _ => .hold

theorem gradeSave : grade true false false = .save := by decide
theorem gradeRetire : grade false true false = .retire := by decide
theorem gradeHold : grade false false false = .hold := by decide
theorem gradeConflict : grade true true false = .hold := by decide
theorem gradeRejectsProxy : grade false true true = .hold := by decide
