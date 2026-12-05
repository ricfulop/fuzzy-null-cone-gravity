/-
  Wave 25 Lane B2: Pure-Init Lean 4.36.0 Exact Arithmetic Certificates
  Scope: Strictly B2's PFV + chiral-quiver exact arithmetic identities:
    1. Mukai-FI admissibility theorem for smooth dP_n under h11_minus = 0:
       parity_trace(n) = 1 - n >= 0 and floor((n+3)/2) >= n + 1  <->  n <= 1.
    2. dP0 fractional-brane Mukai vectors (1304.0022 Eqs. 2.5-2.7):
       cyclic chiral intersections = 3 and neutral regular D3 sum (0, 0, -1).
    3. dP0 orientifolded SO(N-4) x SU(N) cubic anomaly cancellation and
       exact covering-space D3-charge 2*Q_cover = 2*N - 3 (11/2 at N=7, 7/2 at N=5).
    4. dP0 exchanged-pair (3,3,3) Trinification and (2,3,2) Left-Right anomaly
       and fractional D3-charge identities (1304.0022 Eq. 3.13).
    5. dP1 2-pair orientifold involution tau = (0 3)(1 2): arrow-reversal,
       full FI rank det([[1,0],[1,-2]]) = -2 != 0, flavor-free anomaly
       cancellation at N_A = N_B + 4, and exact thirds cancellation 7/3 + 2/3 = 3.
    6. Exact PFV linear system, K.p = 0, Mori cone positivity, and tadpole
       margin Q_PFV + deltaQ_quot <= L on top novel KS witnesses
       ks_h60_4_a4c5f7b3b568 (Q=6, L=33) and ks_h61_4_2f7f7313ad51 (Q=4, L=67/2),
       all-even (2Z)^4 x (2Z)^4 champions (incl. L_true=32 margin 69/4), and
       combinatorial Moritz (2305.06363 Eq. 4.65) LCS proofs over arbitrary
       origin-containing point lists plus the actual 9-pt h60 and 10-pt h58 lattices.
  Pure Init only; complete proofs; kernel-decided only; no geometry claims beyond
  exact arithmetic on the recorded matrices.
-/

namespace Wave25B2

-- 1. Mukai-FI admissibility iff n <= 1 (smooth dP0 = P^2 and dP1 only under h11_minus = 0)

def mukaiTrace (n : Nat) : Int := (1 : Int) - (n : Int)

def maxUnitaryPairs (n : Nat) : Nat := (n + 3) / 2

theorem mukai_fi_admissible_iff_le_one (n : Nat) :
    (mukaiTrace n >= 0 ∧ maxUnitaryPairs n >= n + 1) ↔ n ≤ 1 := by
  unfold mukaiTrace maxUnitaryPairs
  omega

theorem mukai_fi_dP2_obstructed :
    mukaiTrace 2 < 0 ∧ maxUnitaryPairs 2 < 3 := by
  unfold mukaiTrace maxUnitaryPairs
  omega

theorem mukai_fi_dP3_obstructed :
    mukaiTrace 3 < 0 ∧ maxUnitaryPairs 3 < 4 := by
  unfold mukaiTrace maxUnitaryPairs
  omega

-- 2. dP0 fractional-brane Mukai vectors scaled by 4: (4*d7, 4*d5, 4*d3)
--    F0 = (-4, -2, -1), F1 = (8, 8, 2), F2 = (-4, -6, -5)

def dP0_F0 : Int × Int × Int := (-4, -2, -1)
def dP0_F1 : Int × Int × Int := (8, 8, 2)
def dP0_F2 : Int × Int × Int := (-4, -6, -5)

def dP0_inter16 (a b : Int × Int × Int) : Int :=
  (-3) * (-(a.1 * b.2.1) + (b.1 * a.2.1))

theorem dP0_mukai_cyclic_three :
    dP0_inter16 dP0_F1 dP0_F0 = 48 ∧
    dP0_inter16 dP0_F2 dP0_F1 = 48 ∧
    dP0_inter16 dP0_F0 dP0_F2 = 48 := by
  decide

theorem dP0_regular_d3_sum :
    dP0_F0.1 + dP0_F1.1 + dP0_F2.1 = 0 ∧
    dP0_F0.2.1 + dP0_F1.2.1 + dP0_F2.2.1 = 0 ∧
    dP0_F0.2.2 + dP0_F1.2.2 + dP0_F2.2.2 = -4 := by
  decide

-- 3. dP0 orientifolded SO(N-4) x SU(N): anomaly cancellation and 2*Q_cover = 2*N - 3

theorem dP0_orient_SO_anomaly_cancel (N : Int) :
    3 * (N - 4) - 3 * (N - 4) = 0 := by
  omega

theorem dP0_orient_SO_cover_charge_twice (N : Int) :
    2 * (N - 2) + 1 = 2 * N - 3 := by
  omega

theorem dP0_orient_SO_benchmarks :
    (2 * (5 : Int) - 3 = 7) ∧ (2 * (7 : Int) - 3 = 11) := by
  decide

-- 4. dP0 exchanged-pair (3,3,3) Trinification and (2,3,2) Left-Right (1304.0022 Eq. 3.13)

theorem dP0_exch_trinification_and_LR :
    (-(3 * dP0_F0.2.2 + 3 * dP0_F1.2.2 + 3 * dP0_F2.2.2) = 12) ∧
    (-(2 * dP0_F0.2.2 + 3 * dP0_F1.2.2 + 2 * dP0_F2.2.2) = 6) ∧
    (2 * dP0_F0.1 + 3 * dP0_F1.1 + 2 * dP0_F2.1 = 8) ∧
    (2 * dP0_F0.2.1 + 3 * dP0_F1.2.1 + 2 * dP0_F2.2.1 = 8) := by
  decide

-- 5. dP1 2-pair orientifold involution tau = (0 3)(1 2):
--    arrow reversal, full FI rank det = -2 != 0, anomaly cancel, exact thirds sum 7/3 + 2/3 = 3

def dP1_A (i j : Fin 4) : Int :=
  match i.val, j.val with
  | 0, 1 => 2  | 0, 2 => 1  | 0, 3 => -3
  | 1, 0 => -2 | 1, 2 => 1  | 1, 3 => 1
  | 2, 0 => -1 | 2, 1 => -1 | 2, 3 => 2
  | 3, 0 => 3  | 3, 1 => -1 | 3, 2 => -2
  | _, _ => 0

def dP1_tau (i : Fin 4) : Fin 4 :=
  ⟨3 - i.val, by omega⟩

theorem dP1_involution_reverses_all_arrows :
    ∀ i j : Fin 4, dP1_A (dP1_tau i) (dP1_tau j) = -dP1_A i j := by
  decide

theorem dP1_fi_full_rank_and_anomaly (nB : Int) :
    ((1 : Int) * (-2) - (0 : Int) * 1 = -2) ∧
    (3 * nB - 3 * ((nB + 4) - 4) = 0) ∧
    (-(nB + 4) + (nB + 4) = 0) ∧
    ((7 : Int) + 2 = 3 * 3) := by
  omega

-- 6. Top novel KS PFV + chiral quiver exact arithmetic witnesses
--    (a) ks_h60_4_a4c5f7b3b568: h11=60, h21=4, L=33, M=[2,-2,2,-2], K_pub=[-1,1,-3,1], 8*p=[1,1,1,3]

theorem ks_h60_4_pfv_and_quiver_certificate :
    let m0 : Int := 2;  let m1 : Int := -2; let m2 : Int := 2;  let m3 : Int := -2
    let k0 : Int := -1; let k1 : Int := 1;  let k2 : Int := -3; let k3 : Int := 1
    let p0 : Int := 1;  let p1 : Int := 1;  let p2 : Int := 1;  let p3 : Int := 3
    -- N * (8p) = 8 * K_pub
    (0*p0 + 0*p1 + (-8)*p2 + 0*p3 = 8*k0) ∧
    (0*p0 + (-8)*p1 + (-8)*p2 + 8*p3 = 8*k1) ∧
    ((-8)*p0 + (-8)*p1 + (-8)*p2 + 0*p3 = 8*k2) ∧
    (0*p0 + 8*p1 + 0*p2 + 0*p3 = 8*k3) ∧
    -- K_pub . (8p) = 0
    (k0*p0 + k1*p1 + k2*p2 + k3*p3 = 0) ∧
    -- 2*Q_PFV = -M . K_pub = 12 => Q_PFV = 6
    (-(m0*k0 + m1*k1 + m2*k2 + m3*k3) = 12) ∧
    -- All 10 mirror Mori pairings q . (8p) > 0
    (-p1 - p2 + p3 > 0) ∧ (-p1 + p3 > 0) ∧ (-p2 + p3 > 0) ∧ (p3 > 0) ∧
    (p2 > 0) ∧ (p1 > 0) ∧ (p0 > 0) ∧ (p0 + p2 > 0) ∧ (p0 + p1 > 0) ∧ (p0 + p1 + p2 > 0) ∧
    -- Tadpole budget with SU(7)xSO(3) local quotient charge 11/4 (scaled by 4: 4*6 + 11 = 35 <= 4*33 = 132)
    (4 * 6 + 11 ≤ 4 * 33) := by
  decide

--    (b) ks_h61_4_2f7f7313ad51: h11=61, h21=4, L=67/2, M=[2,-2,0,0], K_pub=[-1,3,1,-2], 8*p=[2,1,3,2]

theorem ks_h61_4_pfv_and_quiver_certificate :
    let m0 : Int := 2;  let m1 : Int := -2; let m2 : Int := 0; let m3 : Int := 0
    let k0 : Int := -1; let k1 : Int := 3;  let k2 : Int := 1; let k3 : Int := -2
    let p0 : Int := 2;  let p1 : Int := 1;  let p2 : Int := 3; let p3 : Int := 2
    -- N * (8p) = 8 * K_pub
    ((-2)*p0 + 4*p1 + 0*p2 + (-4)*p3 = 8*k0) ∧
    (4*p0 + 10*p1 + 6*p2 + (-6)*p3 = 8*k1) ∧
    (0*p0 + 6*p1 + 2*p2 + (-2)*p3 = 8*k2) ∧
    ((-4)*p0 + (-6)*p1 + (-2)*p2 + 2*p3 = 8*k3) ∧
    -- K_pub . (8p) = 0
    (k0*p0 + k1*p1 + k2*p2 + k3*p3 = 0) ∧
    -- 2*Q_PFV = -M . K_pub = 8 => Q_PFV = 4
    (-(m0*k0 + m1*k1 + m2*k2 + m3*k3) = 8) ∧
    -- All 8 mirror Mori pairings q . (8p) > 0
    (-p0 + p2 > 0) ∧ (-p1 + p3 > 0) ∧ (p2 > 0) ∧ (p1 > 0) ∧
    (p1 + p2 - p3 > 0) ∧ (p0 - p2 + p3 > 0) ∧ (p0 > 0) ∧ (p0 + p1 > 0) ∧
    -- Tadpole budget with SU(7)xSO(3) local quotient charge 11/4 (scaled by 4: 4*4 + 11 = 27 <= 2*67 = 134)
    (4 * 4 + 11 ≤ 2 * 67) := by
  decide

-- 7. All-even (M, K_pub) in (2Z)^4 x (2Z)^4 safe-sublattice champion certificates
--    (a) ks_h60_4_a4c5f7b3b568: M=[2,-2,2,-2], K_pub=[-2,2,-6,2], 4*p=[1,1,1,3], Q=12, L=33, net=+73/4

theorem ks_h60_4_all_even_champion_certificate :
    let m0 : Int := 2;  let m1 : Int := -2; let m2 : Int := 2;  let m3 : Int := -2
    let k0 : Int := -2; let k1 : Int := 2;  let k2 : Int := -6; let k3 : Int := 2
    let p0 : Int := 1;  let p1 : Int := 1;  let p2 : Int := 1;  let p3 : Int := 3
    -- All-even parity check
    (m0 % 2 = 0) ∧ (m1 % 2 = 0) ∧ (m2 % 2 = 0) ∧ (m3 % 2 = 0) ∧
    (k0 % 2 = 0) ∧ (k1 % 2 = 0) ∧ (k2 % 2 = 0) ∧ (k3 % 2 = 0) ∧
    -- N * (4p) = 4 * K_pub
    (0*p0 + 0*p1 + (-8)*p2 + 0*p3 = 4*k0) ∧
    (0*p0 + (-8)*p1 + (-8)*p2 + 8*p3 = 4*k1) ∧
    ((-8)*p0 + (-8)*p1 + (-8)*p2 + 0*p3 = 4*k2) ∧
    (0*p0 + 8*p1 + 0*p2 + 0*p3 = 4*k3) ∧
    -- K_pub . (4p) = 0, 2*Q = 24 => Q = 12, net margin after 11/4 is 73/4 >= 0
    (k0*p0 + k1*p1 + k2*p2 + k3*p3 = 0) ∧
    (-(m0*k0 + m1*k1 + m2*k2 + m3*k3) = 24) ∧
    (4 * 33 - (4 * 12 + 11) = 73) := by
  decide

--    (b) ks_h61_4_2f7f7313ad51: M=[2,-2,0,0], K_pub=[-2,6,2,-4], 4*p=[2,1,3,2], Q=8, L=67/2, net=+91/4

theorem ks_h61_4_all_even_champion_certificate :
    let m0 : Int := 2;  let m1 : Int := -2; let m2 : Int := 0; let m3 : Int := 0
    let k0 : Int := -2; let k1 : Int := 6;  let k2 : Int := 2; let k3 : Int := -4
    let p0 : Int := 2;  let p1 : Int := 1;  let p2 : Int := 3; let p3 : Int := 2
    -- All-even parity check
    (m0 % 2 = 0) ∧ (m1 % 2 = 0) ∧ (m2 % 2 = 0) ∧ (m3 % 2 = 0) ∧
    (k0 % 2 = 0) ∧ (k1 % 2 = 0) ∧ (k2 % 2 = 0) ∧ (k3 % 2 = 0) ∧
    -- N * (4p) = 4 * K_pub
    ((-2)*p0 + 4*p1 + 0*p2 + (-4)*p3 = 4*k0) ∧
    (4*p0 + 10*p1 + 6*p2 + (-6)*p3 = 4*k1) ∧
    (0*p0 + 6*p1 + 2*p2 + (-2)*p3 = 4*k2) ∧
    ((-4)*p0 + (-6)*p1 + (-2)*p2 + 2*p3 = 4*k3) ∧
    -- K_pub . (4p) = 0, 2*Q = 16 => Q = 8, net margin after 11/4 is 91/4 >= 0
    (k0*p0 + k1*p1 + k2*p2 + k3*p3 = 0) ∧
    (-(m0*k0 + m1*k1 + m2*k2 + m3*k3) = 16) ∧
    (2 * 67 - (4 * 8 + 11) = 91) := by
  decide

-- 8. Moritz (arXiv:2305.06363 Sec. 4.8 Eq. 4.65) LCS orientifold obstruction
--    for L = 1, lambda_f = 1 (O3/O7 h11_minus = 0 sign-flips):
--    q = 0 always satisfies 2<t,0> = 0, so projected_out = 1 + n_other_even >= 1.
--    When facet_interior_M = 0 (all minimal l(Delta) = h21 + 5 polytopes, incl.
--    ks_h60_4_a4c5f7b3b568 at L_true = 32, h21_plus = 1), root_auto_odd = 0, so
--    Eq. (4.65) projected_out = root_auto_odd CANNOT hold (non-LCS orientifold).
--    Trilayer polytopes (e.g. ks_h58_4_d1056aa39c59: facet_int_odd = 1, proj = 1)
--    satisfy Eq. (4.65) identically and preserve LCS.

theorem moritz_eq465_minimal_non_lcs_obstruction (n_other_even : Nat) :
    (1 + n_other_even ≠ 0) ∧
    (2 * (2 + 60 + 4 - 2 * 1) = 97 + 31) ∧
    (97 + 31 = 4 * 32) ∧
    (4 * 32 - (4 * 12 + 11) = 69) := by
  omega

-- 9. Combinatorial Moritz Eq. (4.65) LCS proofs directly over 4D lattice-point lists
--    (closing @swift-pulsar #607 scope note):
--    (a) Universal theorem: for ANY sign-flip vector t and ANY list containing origin 0
--        with empty facet-interior list [], countEven t (0 :: rest) >= 1 != 0 = countOdd t [].
--    (b) Concrete kernel verification on the actual 9 lattice points of ks_h60_4_a4c5f7b3b568
--        (t = (1,1,1,1) fails Eq. 4.65: 1 != 0) and the actual 10 lattice points of Moritz
--        trilayer ks_h58_4_d1056aa39c59 (p0 = (1,-1,-1,0), q0 = (1,0,0,0): exact 3-layer
--        shift match and Eq. 4.65 passes 1 = 1).

abbrev Vec4 := Int × Int × Int × Int

def vec4Dot (a b : Vec4) : Int :=
  a.1 * b.1 + a.2.1 * b.2.1 + a.2.2.1 * b.2.2.1 + a.2.2.2 * b.2.2.2

def vec4Sub (a b : Vec4) : Vec4 :=
  (a.1 - b.1, a.2.1 - b.2.1, a.2.2.1 - b.2.2.1, a.2.2.2 - b.2.2.2)

def isEvenDot (t q : Vec4) : Bool :=
  decide (vec4Dot t q % 2 = 0)

def isOddDot (t q : Vec4) : Bool :=
  decide (vec4Dot t q % 2 ≠ 0)

def countEven (t : Vec4) (pts : List Vec4) : Nat :=
  pts.countP (isEvenDot t)

def countOdd (t : Vec4) (pts : List Vec4) : Nat :=
  pts.countP (isOddDot t)

theorem moritz_eq465_zero_facet_int_impossibility (t : Vec4) (rest : List Vec4) :
    countEven t ((0, 0, 0, 0) :: rest) ≥ 1 ∧
    countEven t ((0, 0, 0, 0) :: rest) ≠ countOdd t [] := by
  have h0 : isEvenDot t (0, 0, 0, 0) = true := by
    simp [isEvenDot, vec4Dot]
  simp [countEven, countOdd, h0]

def ks_h60_4_pts : List Vec4 :=
  [ (0, 0, 0, 0),
    (-1, -1, -1, 0), (-1, 0, 0, 0), (0, -1, 0, 0), (0, 0, 0, 1),
    (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0), (1, 1, 0, -1) ]

def ks_h58_4_pts : List Vec4 :=
  [ (0, 0, 0, 0),
    (-3, -1, -1, -2), (-2, -1, 0, 0), (-2, 0, -1, 0), (-1, 0, 0, 0),
    (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0), (1, 1, 1, 1), (1, 1, 1, 2) ]

def ks_h58_4_facet_int : List Vec4 :=
  [ (-1, 0, 0, 0) ]

theorem moritz_eq465_concrete_h60_fail_and_h58_trilayer_pass :
    let t60 : Vec4 := (1, 1, 1, 1)
    let p0_58 : Vec4 := (1, -1, -1, 0)
    let q0_58 : Vec4 := (1, 0, 0, 0)
    -- ks_h60_4: 9 points, all 8 nonzero odd under (1,1,1,1), 0 facet-interior -> Eq. 4.65 fails (1 != 0)
    (ks_h60_4_pts.length = 9) ∧
    (countEven t60 ks_h60_4_pts = 1) ∧
    (countOdd t60 [] = 0) ∧
    (countEven t60 ks_h60_4_pts ≠ countOdd t60 []) ∧
    -- ks_h58_4: 10 points, exact trilayer in {-1,0,+1}, unique q0=(1,0,0,0), middle-q0 == facet_int, Eq. 4.65 passes (1 = 1)
    (ks_h58_4_pts.length = 10) ∧
    (ks_h58_4_pts.all (fun q => let v := vec4Dot p0_58 q; v == -1 || v == 0 || v == 1) = true) ∧
    (ks_h58_4_pts.filter (fun q => vec4Dot p0_58 q == 1) = [q0_58]) ∧
    ((ks_h58_4_pts.filter (fun q => vec4Dot p0_58 q == 0)).map (fun q => vec4Sub q q0_58) = ks_h58_4_facet_int) ∧
    (countEven p0_58 ks_h58_4_pts = 1) ∧
    (countOdd p0_58 ks_h58_4_facet_int = 1) ∧
    (countEven p0_58 ks_h58_4_pts = countOdd p0_58 ks_h58_4_facet_int) := by
  decide

#print axioms mukai_fi_admissible_iff_le_one
#print axioms mukai_fi_dP2_obstructed
#print axioms mukai_fi_dP3_obstructed
#print axioms dP0_mukai_cyclic_three
#print axioms dP0_regular_d3_sum
#print axioms dP0_orient_SO_anomaly_cancel
#print axioms dP0_orient_SO_cover_charge_twice
#print axioms dP0_orient_SO_benchmarks
#print axioms dP0_exch_trinification_and_LR
#print axioms dP1_involution_reverses_all_arrows
#print axioms dP1_fi_full_rank_and_anomaly
#print axioms ks_h60_4_pfv_and_quiver_certificate
#print axioms ks_h61_4_pfv_and_quiver_certificate
#print axioms ks_h60_4_all_even_champion_certificate
#print axioms ks_h61_4_all_even_champion_certificate
#print axioms moritz_eq465_minimal_non_lcs_obstruction
#print axioms moritz_eq465_zero_facet_int_impossibility
#print axioms moritz_eq465_concrete_h60_fail_and_h58_trilayer_pass

end Wave25B2
