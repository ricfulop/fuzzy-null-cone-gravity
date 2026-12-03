import Init

set_option warningAsError true

/-!
Audit X19B arithmetic (pure Init).

Scope: integer arithmetic in the truncated ring Z[u,w]/(u^2, w^2) of the surface
S = P1 x P1 (u, w the two rulings, int uw = 1), the scaled flux restriction, the
non-integrality conclusions and the row-43 candidate norms.  The geometric inputs
(restrictions E1|S = -u, F1|S = -u-w, Y|S = w, X|S = 0, P|S = w, Q2|S = Q3|S = 0,
the flux representative, S^2 = 10, pi_L(S)^2 = 2/9, q = -1 on row 43) come from
the audit's exact computations, not from Lean.
-/

/-- An element c0 + cu*u + cw*w + cuw*u*w of Z[u,w]/(u^2, w^2). -/
structure Tr where
  c0 : Int
  cu : Int
  cw : Int
  cuw : Int
deriving DecidableEq, Repr

def Tr.mul (a b : Tr) : Tr :=
  { c0 := a.c0 * b.c0,
    cu := a.c0 * b.cu + a.cu * b.c0,
    cw := a.c0 * b.cw + a.cw * b.c0,
    cuw := a.c0 * b.cuw + a.cuw * b.c0 + a.cu * b.cw + a.cw * b.cu }

/-- c(TS) = (1+u)^2 (1+w)^2 = (1+2u)(1+2w). -/
def cTS : Tr := Tr.mul ⟨1, 2, 0, 0⟩ ⟨1, 0, 2, 0⟩
/-- c(N_{S/X}) = (1 + E1|S)(1 + F1|S) = (1 - u)(1 - u - w). -/
def cNSX : Tr := Tr.mul ⟨1, -1, 0, 0⟩ ⟨1, -1, -1, 0⟩
/-- 1 / c(N_{Y/X}|S) = 1 / (1 + w) = 1 - w (Q2, Q3 restrict to zero, P|S = w). -/
def invNYX : Tr := ⟨1, 0, -1, 0⟩

/-- c(TY)|S = 1 - uw: c1 = 0 and c2 . S = -1. -/
theorem c_TY_on_S : Tr.mul (Tr.mul cTS cNSX) invNYX = ⟨1, 0, 0, -1⟩ := by decide

/-- c(N_{S/Y}) = 1 - 2u - 2w + 3uw: S . S = 3 in Y. -/
theorem c_NSY : Tr.mul cNSX invNYX = ⟨1, -2, -2, 3⟩ := by decide

/-- Wu: S.S - c2.S = 3 - (-1) is even. -/
theorem wu_parity : (3 - (-1) : Int) % 2 = 0 := by decide

/-- 4 G restricted to S, with 4G = 8 E1F1 + 6 E1Y + F1Y + XY + (terms with H):
    E1F1|S = uw, E1Y|S = -uw, F1Y|S = -uw, XY|S = 0, H|S = 0. -/
theorem fourG_on_S : (8 * 1 + 6 * (-1) + 1 * (-1) + 1 * 0 : Int) = 1 := by decide

/-- 4 x . S = 4 G . S + 2 c2 . S = 1 - 2 = -1. -/
theorem fourX_on_S : (1 + 2 * (-1) : Int) = -1 := by decide

/-- No integer k has 4 k = -1, so x . S = -1/4 is not an integer. -/
theorem witness_not_integral (k : Int) : 4 * k ≠ -1 := by omega

/-- Its class in Z/4 is 3. -/
theorem witness_residue : (-1 : Int) % 4 = 3 := by decide

/-- Six-family control: 4 x6 . S = 2 (4 G . S) + 2 c2 . S = 2 - 2 = 0, integral. -/
theorem six_family_on_S : (2 * 1 + 2 * (-1) : Int) = 0 := by decide

/-- Second witness V(e0, f1): 4 G . S' = -1 and c2 . S' = 1, so 4 x . S' = 1. -/
theorem second_witness (k : Int) : (-1 + 2 * 1 : Int) = 1 ∧ 4 * k ≠ 1 := by
  constructor
  · decide
  · omega

/-- Row 38 point surface: 8 G . S = 3 and c2 . S = -1, so 8 x . S = -1. -/
theorem row38_witness (k : Int) : (3 + 4 * (-1) : Int) = -1 ∧ 8 * k ≠ -1 := by
  constructor
  · decide
  · omega

/-- Row 43 candidate: 9 U^2 = 9*10 - 2 - 6 = 82, (G + 3U)^2 = 2 + 82 = 84,
    N_D3' = chi/24 - 84/2 = 44 - 42 = 2. -/
theorem row43_norms : (9 * 10 - 2 - 6 : Int) = 82 ∧ (2 + 82 : Int) = 84 ∧ (44 - 84 / 2 : Int) = 2 := by
  decide

/-- Row 43: 4 x' . Z = 4 G . Z + 2 c2 . Z - 12 pi_L(S) . Z + 2 (E1 H) . Z = 1 - 2 - 0 + 0. -/
theorem row43_on_Z (k : Int) : (1 + 2 * (-1) - 12 * 0 + 2 * 0 : Int) = -1 ∧ 4 * k ≠ -1 := by
  constructor
  · decide
  · omega

/-- Smith form (1^5, 3^3, 48, 144) has discriminant 186624. -/
theorem row33_discriminant : (3 * 3 * 3 * 48 * 144 : Nat) = 186624 := by decide

#print axioms c_TY_on_S
#print axioms c_NSY
#print axioms wu_parity
#print axioms fourG_on_S
#print axioms fourX_on_S
#print axioms witness_not_integral
#print axioms witness_residue
#print axioms six_family_on_S
#print axioms second_witness
#print axioms row38_witness
#print axioms row43_norms
#print axioms row43_on_Z
#print axioms row33_discriminant
