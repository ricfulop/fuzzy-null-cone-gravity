/-
Track 24L: exact arithmetic of the CFI section 6.2 metric-flux model (hep-th/0506066v3).
Pure Init, Lean 4.36.0. Covers:
  * RR tadpole brane sums of the literal stacks and the four tadpole residuals for every h;
  * the 12 CFI Jacobi constraints and the full Jacobi identity of the structure constants;
  * flux quantization (Q-even for every even h, Q-8 fails);
  * the kernel and rank of the matrix A (the massless axion z0 = (1,-4,-4,-4));
  * the H period over S3_1 = (2,1)^3 (h0 + 12 h = 0) and the Stueckelberg vectors of a, h1, h2 (A c' != 0);
  * closure (Chevalley-Eilenberg boundary) of stack a (fails) and of (2,1)^3 (holds);
  * Laplacian block eigenvalues, the Milnor curvature 640, mu1^2/R6 = 3/10 and the KK supremum 4;
  * the multiplet masses Delta(Delta-3) of the DGKT control and the BF margin of m^2 L^2 = -2.
It does not cover the irrational vacuum (lam root of the cubic) or the 60-digit spectrum.
-/

namespace Track24L

/-- Structure constants omega^P_MN as (P, M, N, value), zero-based, CFI eq. abmatrix with a = 16, b = 4. -/
def entries (a b11 b12 b13 b21 b22 b23 b31 b32 b33 : Int) : List (Nat × Nat × Nat × Int) :=
  [(0, 4, 5, a), (1, 5, 3, a), (2, 3, 4, a),
   (0, 1, 2, -b11), (3, 4, 2, b12), (3, 1, 5, b13),
   (4, 2, 3, b21), (1, 2, 0, -b22), (4, 5, 0, b23),
   (5, 3, 1, b31), (5, 0, 4, b32), (2, 0, 1, -b33)]

def cfiEntries : List (Nat × Nat × Nat × Int) := entries 16 (-4) 4 4 4 (-4) 4 4 4 (-4)

def omega (es : List (Nat × Nat × Nat × Int)) (P M N : Nat) : Int :=
  es.foldl (fun acc e =>
    match e with
    | (p, m, n, v) =>
      if p == P && m == M && n == N then acc + v
      else if p == P && m == N && n == M then acc - v
      else acc) 0

def idx : List Nat := List.range 6

/-- Jacobiator sum_P w^P_NR w^S_MP + cyclic(M, N, R). -/
def jacobiator (es : List (Nat × Nat × Nat × Int)) (M N R S : Nat) : Int :=
  idx.foldl (fun acc P =>
    acc + omega es P N R * omega es S M P + omega es P R M * omega es S N P
        + omega es P M N * omega es S R P) 0

def jacobiOK (es : List (Nat × Nat × Nat × Int)) : Bool :=
  idx.all fun M => idx.all fun N => idx.all fun R => idx.all fun S => jacobiator es M N R S == 0

theorem jacobi_full : jacobiOK cfiEntries = true := by decide

/-- The twelve CFI constraints b_ij a_j + b_jj a_i = 0 and b_ik b_kj + b_kk b_ij = 0. -/
def bmat : List (List Int) := [[-4, 4, 4], [4, -4, 4], [4, 4, -4]]

def bAt (i j : Nat) : Int := (bmat.getD i []).getD j 0

def cfiConstraints : List Int :=
  ((List.range 3).flatMap fun i => (List.range 3).filterMap fun j =>
      if i == j then none else some (bAt i j * 16 + bAt j j * 16)) ++
  ((List.range 3).flatMap fun i => (List.range 3).flatMap fun j => (List.range 3).filterMap fun k =>
      if i != j && j != k && i != k then some (bAt i k * bAt k j + bAt k k * bAt i j) else none)

theorem jacobi_cfi_twelve : cfiConstraints.length = 12 ∧ cfiConstraints.all (· == 0) = true := by decide

/-- Unimodularity omega^P_PN = 0. -/
theorem unimodular : idx.all (fun N => idx.foldl (fun acc P => acc + omega cfiEntries P P N) 0 == 0) = true := by
  decide

/-- Literal stacks (N, n1, m1, n2, m2, n3, m3), CFI Table modelito. -/
def stacks : List (Int × Int × Int × Int × Int × Int × Int) :=
  [(4, 1, 0, 3, 1, 3, -1), (1, 0, 1, 1, 0, 0, -1), (1, 0, 1, 0, -1, 1, 0),
   (3, 2, 1, 1, 0, 2, -1), (3, 2, 1, 2, -1, 1, 0), (4, 1, 0, 1, 0, 1, 0)]

def braneSums (st : List (Int × Int × Int × Int × Int × Int × Int)) : List Int :=
  let f := fun (g : Int × Int × Int × Int × Int × Int × Int → Int) => st.foldl (fun acc s => acc + g s) 0
  [f (fun ⟨N, n1, _, n2, _, n3, _⟩ => N * n1 * n2 * n3),
   f (fun ⟨N, n1, _, _, m2, _, m3⟩ => N * n1 * m2 * m3),
   f (fun ⟨N, _, m1, n2, _, _, m3⟩ => N * m1 * n2 * m3),
   f (fun ⟨N, _, m1, _, m2, n3, _⟩ => N * m1 * m2 * n3)]

theorem brane_sums : braneSums stacks = [64, -4, -4, -4] := by decide

/-- The four tadpole residuals (doubled to stay in Int), CFI eq. tadodhhh, for every h:
    2 br0 + (h0 m + sum_i a_i q_i) - 32 and 2 br_i + (h_i m - sum_j q_j b_ji). -/
theorem tadpole0 (h : Int) : 2 * 64 + ((-12 * h) * 4 + 3 * (16 * (h - 2))) - 32 = 0 := by omega

theorem tadpole_i (h : Int) : 2 * (-4) + (h * 4 - ((h - 2) * (-4) + (h - 2) * 4 + (h - 2) * 4)) = 0 := by omega

/-- Flux quantization: every flux coefficient is even when h is even (Q-even); m = 4 breaks Q-8. -/
theorem q_even (k : Int) :
    (4 : Int) % 2 = 0 ∧ (16 : Int) % 2 = 0 ∧ (4 : Int) % 2 = 0 ∧ (-4 : Int) % 2 = 0 ∧
    (-12 * (2 * k)) % 2 = 0 ∧ (2 * k) % 2 = 0 ∧ (2 * k - 2) % 2 = 0 := by omega

theorem q8_fails : (4 : Int) % 8 ≠ 0 := by decide

/-- A = rows (-h0, h1, h2, h3), (a_i, b_i1, b_i2, b_i3); A z0 = 0 for z0 = (1, -4, -4, -4) and every h. -/
def Arow (h : Int) : Nat → List Int
  | 0 => [12 * h, h, h, h]
  | 1 => [16, -4, 4, 4]
  | 2 => [16, 4, -4, 4]
  | _ => [16, 4, 4, -4]

def dot (u v : List Int) : Int := (List.zipWith (· * ·) u v).foldl (· + ·) 0

theorem kernel_z0 (h : Int) :
    12 * h * 1 + h * (-4) + h * (-4) + h * (-4) = 0 ∧
    dot (Arow h 1) [1, -4, -4, -4] = 0 ∧ dot (Arow h 2) [1, -4, -4, -4] = 0 ∧
    dot (Arow h 3) [1, -4, -4, -4] = 0 := by
  refine ⟨by omega, rfl, rfl, rfl⟩

/-- Row 0 is (h/4) times the sum of rows 1-3, and the b block has determinant 256: rank A = 3. -/
theorem row0_dependent (h : Int) : 4 * (12 * h) = h * (16 + 16 + 16) ∧ 4 * h = h * (-4 + 4 + 4) := by
  constructor <;> omega

theorem b_block_det : (-4) * ((-4) * (-4) - 4 * 4) - 4 * (4 * (-4) - 4 * 4) + 4 * (4 * 4 - (-4) * 4) = 256 := by
  decide

/-- Stueckelberg shift vectors c' = (c0, -c1, -c2, -c3) of a, h1, h2 are not in ker A (at h = 8). -/
theorem stueckelberg_inconsistent :
    [dot (Arow 8 0) [0, 0, -3, 3], dot (Arow 8 1) [0, 0, -3, 3], dot (Arow 8 2) [0, 0, -3, 3],
      dot (Arow 8 3) [0, 0, -3, 3]] = [0, 0, 24, -24] ∧
    [dot (Arow 8 1) [0, -2, 0, 2], dot (Arow 8 2) [0, -2, 0, 2], dot (Arow 8 3) [0, -2, 0, 2]] = [16, 0, -16] ∧
    [dot (Arow 8 1) [0, -2, 2, 0], dot (Arow 8 2) [0, -2, 2, 0], dot (Arow 8 3) [0, -2, 2, 0]] = [16, -16, 0] := by
  decide

/-- The H period over S3_1 = (2,1)^3 is h0 + 12 h, which vanishes for h0 = -12 h (H exact). -/
theorem h_period (h : Int) : (-12 * h) * (1 * 1 * 1) + h * (1 * 2 * 2) + h * (2 * 1 * 2) + h * (2 * 2 * 1) = 0 := by
  omega

/-- Closure: the Chevalley-Eilenberg boundary of V1 ^ V2 ^ V3 for a factorizable plane. -/
def vecOf (n m : Int) (i : Nat) : List Int :=
  (List.range 6).map fun M => if M == i then n else if M == i + 3 then m else 0

def bracket (es : List (Nat × Nat × Nat × Int)) (X Y : List Int) : List Int :=
  idx.map fun P => idx.foldl (fun acc M => idx.foldl (fun acc2 N =>
    acc2 + omega es P M N * X.getD M 0 * Y.getD N 0) acc) 0

def wedgeAt (X Y : List Int) (M N : Nat) : Int := X.getD M 0 * Y.getD N 0 - X.getD N 0 * Y.getD M 0

def ceBoundary (es : List (Nat × Nat × Nat × Int)) (V1 V2 V3 : List Int) : List Int :=
  let B12 := bracket es V1 V2
  let B13 := bracket es V1 V3
  let B23 := bracket es V2 V3
  idx.flatMap fun M => idx.map fun N =>
    -(wedgeAt B12 V3 M N) + wedgeAt B13 V2 M N - wedgeAt B23 V1 M N

def closed (es : List (Nat × Nat × Nat × Int)) (n1 m1 n2 m2 n3 m3 : Int) : Bool :=
  (ceBoundary es (vecOf n1 m1 0) (vecOf n2 m2 1) (vecOf n3 m3 2)).all (· == 0)

theorem stack_a_not_closed : closed cfiEntries 1 0 3 1 3 (-1) = false := by decide
theorem stack_h1_not_closed : closed cfiEntries 2 1 1 0 2 (-1) = false := by decide
theorem s3_one_closed : closed cfiEntries 2 1 2 1 2 1 = true := by decide
theorem stack_b_closed : closed cfiEntries 0 1 1 0 0 (-1) = true := by decide

/-- Peter-Weyl: in units 128/(t tau) the eigenvalues are C1 + C2 + J(J+1); times 4 with spins doubled. -/
def cas4 (j2 : Nat) : Nat := j2 * (j2 + 2)

theorem lowest_modes : cas4 1 + cas4 0 + cas4 1 = 6 ∧ cas4 1 + cas4 1 + cas4 0 = 6 ∧
    cas4 2 + cas4 0 + cas4 2 = 16 ∧ cas4 1 + cas4 1 + cas4 2 = 14 := by decide

/-- Milnor: R6 t tau = 1536 - (288 tau^2 + 1536/tau^2)/4 = 640 at tau^2 = 12 (times 12 to clear 1/tau^2). -/
theorem milnor_640 : 4 * 12 * 1536 - (288 * 12 * 12 + 1536) = 4 * 12 * 640 := by decide

/-- mu1^2 = (3/2)(128) = 192 and mu1^2/R6 = 192/640 = 3/10. -/
theorem mu1_over_R6 : 3 * 128 = 2 * 192 ∧ 192 * 10 = 640 * 3 := by decide

/-- KK: m^2 L^2 = 6 (3/10)(100/3) lam/(16 lam + lam0 - 1) = 60 lam/(16 lam + lam0 - 1);
    boundary value 60/15 = 4 (lam -> 1 - lam0) and lam0 = 1 value 60/16 = 15/4; both below 100. -/
theorem kk_constants : 6 * 3 * 100 = 60 * 10 * 3 ∧ 60 = 4 * 15 ∧ 60 * 4 = 15 * 16 ∧ (4 : Int) < 100 := by decide

/-- For lam0 < 1: f(lam) = 60 lam/(16 lam - d) <= 4 iff 60 lam <= 64 lam - 4 d iff d <= lam, on 16 lam > d. -/
theorem kk_bound (lam d : Int) (hl : d < lam) : 60 * lam < 4 * (16 * lam - d) := by omega

/-- Multiplet masses Delta(Delta - 3): DGKT (11,10), (6,5), N3 (3,2). -/
def mass (d : Int) : Int := d * (d - 3)

theorem dgkt_masses : [11, 10, 6, 5, 3, 2].map mass = [88, 70, 18, 10, 0, -2] := by decide

/-- m^2 L^2 = mu^2 +- mu - 2 at mu = 1 gives the massless axion and its -2 partner. -/
theorem axion_multiplet : (1 * 1 + 1 - 2 : Int) = 0 ∧ (1 * 1 - 1 - 2 : Int) = -2 := by decide

/-- BF: 4 m^2 L^2 + 9 > 0 for the lowest mode m^2 L^2 = -2, and 4 Delta(Delta-3) + 9 = (2 Delta - 3)^2. -/
theorem bf_margin : 4 * (-2 : Int) + 9 = 1 ∧ (1 : Int) > 0 := by decide

theorem bf_square (d : Int) : 4 * mass d + 9 = (2 * d - 3) * (2 * d - 3) := by
  unfold mass; grind

end Track24L

#print axioms Track24L.jacobi_full
#print axioms Track24L.jacobi_cfi_twelve
#print axioms Track24L.unimodular
#print axioms Track24L.brane_sums
#print axioms Track24L.tadpole0
#print axioms Track24L.tadpole_i
#print axioms Track24L.q_even
#print axioms Track24L.q8_fails
#print axioms Track24L.kernel_z0
#print axioms Track24L.row0_dependent
#print axioms Track24L.b_block_det
#print axioms Track24L.stueckelberg_inconsistent
#print axioms Track24L.h_period
#print axioms Track24L.stack_a_not_closed
#print axioms Track24L.stack_h1_not_closed
#print axioms Track24L.s3_one_closed
#print axioms Track24L.stack_b_closed
#print axioms Track24L.lowest_modes
#print axioms Track24L.milnor_640
#print axioms Track24L.mu1_over_R6
#print axioms Track24L.kk_constants
#print axioms Track24L.kk_bound
#print axioms Track24L.dgkt_masses
#print axioms Track24L.axion_multiplet
#print axioms Track24L.bf_margin
#print axioms Track24L.bf_square
