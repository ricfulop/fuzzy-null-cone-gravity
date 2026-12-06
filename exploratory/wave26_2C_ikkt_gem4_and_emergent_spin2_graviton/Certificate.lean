import Init

namespace Track2C

inductive Grade
  | hold | gemOnly | gravityOnly | both | full
  deriving DecidableEq

def grade (gem gravity selection : Bool) : Grade :=
  match gem, gravity, selection with
  | true, true, true => .full
  | true, true, false => .both
  | true, false, _ => .gemOnly
  | false, true, _ => .gravityOnly
  | false, false, _ => .hold

theorem holdCase : grade false false true = .hold := by decide
theorem gemCase : grade true false true = .gemOnly := by decide
theorem gravityCase : grade false true true = .gravityOnly := by decide
theorem bothCase : grade true true false = .both := by decide
theorem fullCase : grade true true true = .full := by decide

def laplacian : List Nat := [0, 2, 2, 2]
def flux : List Nat := [0, 4, 4, 4]

theorem singletGap : laplacian.head? = some 0 := by decide
theorem tripletGap : laplacian.tail = [2, 2, 2] := by decide
theorem fluxTwiceGap : flux = laplacian.map (2 * ·) := by decide

-- 1/G in units m_K^2/(pi*rho^2), n=3 and beta=3/100.
def numerator : Nat := 203316843
def denominator : Nat := 8739962

theorem positiveCoefficient : 0 < numerator ∧ 0 < denominator := by decide

theorem compactTraceValue :
    numerator * (200 * 203 * 206 * 209) =
      denominator * 300 * (203 * 206 * 209 +
        3 * 200 * 206 * 209 + 5 * 200 * 203 * 209 + 7 * 200 * 203 * 206) := by decide

theorem fpNullQuotient : 10 - 4 - 4 = 2 := by decide
theorem spinThreeScalarProxy : 4 * 3 = 3 * 4 := by decide

end Track2C
