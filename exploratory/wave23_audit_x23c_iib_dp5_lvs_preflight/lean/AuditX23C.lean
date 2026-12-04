import Init

/-!
Audit X23C: exact arithmetic certificates (pure Init, Lean 4.36.0).

What this file covers (and nothing more):
1. Topology of Model I from the diagonal intersection form kappa = (4,4,4,4) on
   (D_b, D_2, D_3, D_4) and c2 = 10 D_b^2 + D_2^2 + D_3^2 + D_4^2 (both computed in Python):
   D5^3 = 20, c2.D5 = 68, chi(D5) = 88, dP5 invariants, L^3 = 160, c2.L = 136, h^0(L) = 38,
   h21 = 52 from the Koszul/Euler formula with sum h^0(O_X(D_i)) = 28, h11 = 4,
   and the Lefschetz split (h21+, h21-) = (7, 45).
2. Covering D3 tadpoles: SO(8) branch -(48 + 16 n2 - 16 n2^2 - 16 n3^2 - 16 n4^2) for nb in {0,1}
   and all integers n2, n3, n4, Sp(1) branch -(144 + 32 mb^2 - 16 m2^2) for all integers, the visible sum of Eq. (2.13)
   with the App. C.2 multiplicities (rank 0, K.c1 = 0, ch2 = 8) and the net budget 40.
3. Ext dimensions from the two-term hypercohomology rule, given the dP5 cohomology table
   (whose Koszul h^0 values are also checked): bare E3 (0,8,8,0); Sp(1) rank-2 E3 (0,20,20,0).
4. The odd lattice of a dP5 double cover of P1 x P1: inside the box [-1,1]^6 there are exactly
   24 classes x with x.x = -2, x.K = 0, x.A = 0, all with chi(O(x)) = 0; D4 Gram determinant 4.
   The box bound itself (x.K = 0 and Cauchy-Schwarz give |a| <= 1, |c_i| <= 1) is argued in the
   report, not proved here.
Not covered: the toric intersection computation, line-bundle cohomology, the mod-p rank for
h^0(T_S(1)) = 10, any floating-point statement.
-/

namespace AuditX23C

/-- dot product of integer lists -/
def dotL : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dotL as bs
  | _, _ => 0

/-! ## 1. Topology -/
def kappa : List Int := [4, 4, 4, 4]
def c2coef : List Int := [10, 1, 1, 1]

/-- D^3 for D = sum v_i J_i with the diagonal form -/
def cube (v : List Int) : Int := dotL kappa (v.map (fun x => x * x * x))
/-- c2 . D = sum a_i kappa_i v_i -/
def c2dot (v : List Int) : Int := dotL (List.zipWith (· * ·) kappa c2coef) v

def D5 : List Int := [2, -1, -1, -1]
def D3 : List Int := [0, 0, 1, 0]
def Lc : List Int := [4, -2, -2, -2]   -- L = 4 D_1 + 2 D_2 + 2 D_3 + 2 D_4 = 4 D_b - 2 D_2 - 2 D_3 - 2 D_4
def h0Di : List Nat := [1, 1, 1, 1, 9, 9, 2, 2, 2]
def euler : Int := -96

theorem topologyChecks :
    cube D5 = 20 ∧ c2dot D5 = 68 ∧ cube D5 + c2dot D5 = 88 ∧
    cube D3 = 4 ∧ c2dot D3 = 4 ∧ cube D3 + c2dot D3 = 8 ∧ 2 * cube D3 + c2dot D3 = 12 ∧
    cube Lc = 160 ∧ c2dot Lc = 136 ∧ 2 * cube Lc + c2dot Lc = 12 * 38 ∧
    h0Di.foldl (· + ·) 0 = 28 ∧ (2 * 38 + 4 - 28 : Int) = 52 ∧ (52 : Int) + euler / 2 = 4 := by
  decide +kernel

/-- Lefschetz with sigma* = +1 on H^{1,1} (h11 = 4), sigma* Omega = -Omega, chi(Fix) = 88 -/
theorem lefschetzSplit :
    (7 : Int) + 45 = 52 ∧ 2 + 2 * 4 - (2 * ((7 : Int) - 45) - 2) = 88 := by
  decide +kernel

/-! ## 2. Tadpoles (covering units, scaled by 24) -/
/-- triple intersection with the diagonal form -/
def trip (u v w : List Int) : Int :=
  dotL kappa (List.zipWith (· * ·) u (List.zipWith (· * ·) v w))
def chiDiv (v : List Int) : Int := cube v + c2dot v

/-- 24 Q_D3 for the SO(8) stack, Eqs. (4.15)-(4.29), as reduced from the Python complex-level
    computation: O7 -chi(D5)/6, eight D7 on D5 -8 chi(D5)/24, flux -(1/2) 8 int_{D5} calF^2 with
    calF = (nb - 1/2) D_b + (n2 - 1/2) D_2 + n3 D_3 + n4 D_4; f = 2 calF is integral. -/
def so8Q24 (nb n2 n3 n4 : Int) : Int :=
  -4 * chiDiv D5 - 8 * chiDiv D5 - 24 * trip D5 [2 * nb - 1, 2 * n2 - 1, 2 * n3, 2 * n4]
    [2 * nb - 1, 2 * n2 - 1, 2 * n3, 2 * n4]

theorem so8Tadpole (nb n2 n3 n4 : Int) (hb : nb = 0 ∨ nb = 1) :
    so8Q24 nb n2 n3 n4 = -24 * (48 + 16 * n2 - 16 * n2 * n2 - 16 * n3 * n3 - 16 * n4 * n4) := by
  have h5 : chiDiv D5 = 88 := by decide +kernel
  unfold so8Q24; rw [h5]
  simp only [trip, dotL, kappa, D5, List.zipWith]
  rcases hb with h | h <;> subst h <;> grind

/-- 24 Q_D3 for Sp(1), Eqs. (4.38)-(4.39), B = 0: O7 -chi(D5)/6, Whitney brane -2 chi(4 D5)/24,
    flux -int_{4 D5} F^2 with F = mb D_b + m2 D_2. -/
def sp1Q24 (mb m2 : Int) : Int :=
  -4 * chiDiv D5 - 2 * chiDiv (D5.map (4 * ·)) - 24 * trip (D5.map (4 * ·)) [mb, m2, 0, 0] [mb, m2, 0, 0]

theorem sp1Tadpole (mb m2 : Int) : sp1Q24 mb m2 = -24 * (144 + 32 * mb * mb - 16 * m2 * m2) := by
  have h5 : chiDiv D5 = 88 := by decide +kernel
  have h4 : chiDiv (D5.map (4 * ·)) = 1552 := by decide +kernel
  unfold sp1Q24; rw [h5, h4]
  simp only [trip, dotL, kappa, D5, List.map, List.zipWith]
  grind

/-- Eq. (2.13): (rank, c1 on (H, E1..E5), 2 ch2) -/
def frac : List (Int × List Int × Int) :=
  [(1, [1, -1, 0, 0, 0, 0], 0), (1, [1, 0, -1, 0, 0, 0], 0),
   (-1, [-2, 1, 1, 0, 1, 0], -1), (-1, [-2, 1, 1, 0, 0, 1], -1),
   (-1, [-1, 0, 0, 1, 0, 0], 0), (-1, [0, 0, 0, 0, -1, -1], 2),
   (1, [1, 0, 0, 0, 0, 0], 1), (1, [2, -1, -1, -1, 0, 0], 1)]
def mult : List Int := [12, 8, 13, 7, 12, 8, 7, 13]

def addL : List Int → List Int → List Int := List.zipWith (· + ·)
def visRank : Int := dotL mult (frac.map (·.1))
def visCh2x2 : Int := dotL mult (frac.map (·.2.2))
def visC1 : List Int :=
  (List.zipWith (fun n f => f.2.1.map (n * ·)) mult frac).foldl addL [0, 0, 0, 0, 0, 0]
/-- K = -3H + sum E_i, intersection form diag(1, -1, ..., -1) -/
def kDot (c : List Int) : Int := dotL [-3, -1, -1, -1, -1, -1] c

theorem visibleAndBudget :
    visRank = 0 ∧ visC1 = [1, -5, -1, -1, 5, -1] ∧ kDot visC1 = 0 ∧ visCh2x2 = 16 ∧
    so8Q24 1 0 0 0 + 24 * (visCh2x2 / 2) = -24 * 40 := by
  decide +kernel

/-! ## 3. Ext dimensions from the hypercohomology rule -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- h^0(O_S(k)) for S = (2,2) in P^4, k >= 0: C(k+4,4) - 2 C(k+2,4) + C(k,4) -/
def h0S (k : Nat) : Int := (binom (k + 4) 4 : Int) - 2 * binom (k + 2) 4 + binom k 4

/-- two-term complex A -> B (A in degree -1): no map can be nonzero if h^q(A) h^q(B) = 0 -/
def forced (hA hB : List Nat) : Bool := (List.zipWith (· * ·) hA hB).all (· == 0)
/-- Ext^k = H^{k-1}(hyper) = h^{k-1}(B) + h^k(A), k = 0..3 (h lists have length 3) -/
def extDims (hA hB : List Nat) : List Nat :=
  [0 + hA.getD 0 0, hB.getD 0 0 + hA.getD 1 0, hB.getD 1 0 + hA.getD 2 0, hB.getD 2 0]

def scaleL (n : Nat) (h : List Nat) : List Nat := h.map (n * ·)
def hOm1 : List Nat := [0, 0, 1]   -- O_S(-1) = K_S
def hO0 : List Nat := [1, 0, 0]
def hT1 : List Nat := [10, 0, 0]   -- T_S(1): h^0 = 10 (mod-p rank in Python), chi = 10 below
def hOm2 : List Nat := [0, 0, 10]  -- Omega_S(-2): Serre dual of T_S(1)

theorem extChecks :
    h0S 0 = 1 ∧ h0S 1 = 5 ∧ h0S 2 = 13 ∧ h0S 3 = 25 ∧
    forced (scaleL 8 hOm1) (scaleL 8 hO0) = true ∧
    extDims (scaleL 8 hOm1) (scaleL 8 hO0) = [0, 8, 8, 0] ∧
    forced (scaleL 2 hOm2) (scaleL 2 hT1) = true ∧
    extDims (scaleL 2 hOm2) (scaleL 2 hT1) = [0, 20, 20, 0] ∧
    -- HRR for T_S(1): 2 + c1.(c1 - K)/2 - c2 with c1 = 3H, c2 = 16, H^2 = 4
    (2 + (3 * 4 * 4) / 2 - 16 : Int) = 10 ∧
    -- genus of C' in |4H| on S: 1 + (C'^2 + K.C')/2
    (1 + (16 * 4 - 4 * 4) / 2 : Int) = 25 := by
  decide +kernel

/-! ## 4. Odd lattice D4(-1) and its 24 roots -/
/-- (a, c1..c5) represents a h + sum c_i e_i; form diag(1,-1,...,-1) -/
def form (x y : List Int) : Int := dotL [1, -1, -1, -1, -1, -1] (List.zipWith (· * ·) x y)
def Kc : List Int := [-3, 1, 1, 1, 1, 1]
def Ac : List Int := [1, -1, 0, 0, 0, 0]
def Bc : List Int := [2, 0, -1, -1, -1, -1]

def box : List (List Int) :=
  (List.range 729).map (fun n =>
    ([(n / 243) % 3, (n / 81) % 3, (n / 27) % 3, (n / 9) % 3, (n / 3) % 3, n % 3] : List Nat).map
      (fun d : Nat => (d : Int) - 1))

def isOddRoot (x : List Int) : Bool :=
  form x x == -2 && form x Kc == 0 && form x Ac == 0

def roots : List (List Int) := box.filter isOddRoot

/-- chi(O(x)) = 1 + x.(x - K)/2 -/
def chiLine (x : List Int) : Int := 1 + (form x x - form x Kc) / 2

def d4basis : List (List Int) :=
  [[0, 0, 1, -1, 0, 0], [0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 1, -1], [1, -1, -1, -1, 0, 0]]

def gram : List (List Int) := d4basis.map (fun x => d4basis.map (fun y => form x y))

/-- determinant by cofactor expansion along the first row -/
def minor (m : List (List Int)) (j : Nat) : List (List Int) :=
  (m.drop 1).map (fun r => (r.take j) ++ (r.drop (j + 1)))

def det : Nat → List (List Int) → Int
  | 0, _ => 1
  | n + 1, m =>
    ((m.headD []).zipIdx.map (fun (a, j) =>
      (if j % 2 == 0 then a else -a) * det n (minor m j))).foldl (· + ·) 0

theorem oddLatticeChecks :
    roots.length = 24 ∧ roots.all (fun x => form x Bc == 0) = true ∧
    roots.all (fun x => chiLine x == 0) = true ∧
    roots.all (fun x => form x [3, -1, -1, -1, -1, -1] == 0) = true ∧
    form Ac Ac = 0 ∧ form Bc Bc = 0 ∧ form Ac Bc = 2 ∧ addL Ac Bc = Kc.map (- ·) ∧
    d4basis.all (fun x => isOddRoot x) = true ∧ det 4 gram = 4 := by
  decide +kernel

end AuditX23C

#print axioms AuditX23C.topologyChecks
#print axioms AuditX23C.lefschetzSplit
#print axioms AuditX23C.so8Tadpole
#print axioms AuditX23C.sp1Tadpole
#print axioms AuditX23C.visibleAndBudget
#print axioms AuditX23C.extChecks
#print axioms AuditX23C.oddLatticeChecks
