import Init

/-
Wave 22 Audit X22C: exact integer checks behind the audit of Track 22C.

What this file covers (and nothing more):
1. The operator-charge identity q(QQQL) + q(mu) = q(10 10 H_u) + q(10 5bar H_d) for arbitrary
   integer charges, its divisibility form for every modulus N, and the corollary that a
   symmetry allowing both Yukawas and mu also allows QQQL (uniform SU(5) lifts of matter).
2. The rational deviation of that identity for hypercharge-twisted matter lifts, scaled by 6.
3. The Acharya-Kane-Kuflik-Lu charge table (arXiv:1102.0556 eqs. 3.3-3.4, 5.9) at N = 4 and
   N = 6 with sigma = 1, and the residual Z2 classes.
4. The crystallographic restriction: among cyclic orders 2..12, a G2 element that fixes a
   3-plane and preserves a lattice in R^7 can only have order 2, 3, 4 or 6. Hence no A4 stratum
   in any flat quotient of T^7.
5. Weighted-chart counts for the degree-20 K3 in CP(1,4,5,10) (Barbuta, Table 4.1, row 27):
   transverse types, neck crossings, and which coordinate points are isotropy jumps.
6. Joyce's control arithmetic: 12 tori and (b2, b3) = (12, 43).

It does not formalize G2 geometry, the gluing theorems, the effective field theory or any
statement about the literature.
-/

-- 1. Charge identity (s = 10, t = 5bar matter, a = H_u doublet, d = H_d doublet, r = R-charge).
theorem charge_identity (s t a d r : Int) :
    (3 * s + t - r) = (2 * s + a - r) + (s + t + d - r) - (a + d - r) := by
  omega

theorem d5_plus_mu_dvd (N s t a d : Int)
    (hu : N ∣ 2 * s + a) (hd : N ∣ s + t + d) : N ∣ (3 * s + t) + (a + d) := by
  have h : (3 * s + t) + (a + d) = (2 * s + a) + (s + t + d) := by omega
  rw [h]
  exact Int.dvd_add hu hd

theorem mu_allowed_forces_d5_allowed (N s t a d : Int)
    (hu : N ∣ 2 * s + a) (hd : N ∣ s + t + d) (hmu : N ∣ a + d) : N ∣ 3 * s + t := by
  have hsum := d5_plus_mu_dvd N s t a d hu hd
  have h : 3 * s + t = ((3 * s + t) + (a + d)) - (a + d) := by omega
  rw [h]
  exact Int.dvd_sub hsum hmu

-- 2. Hypercharge-twisted lifts: 6 * Y = (Q, u, e, d, L) = (1, -4, 6, 2, -3).
--    The identity picks up 6 * deviation = 5 * (theta10 - theta5).
theorem twisted_deviation (th10 th5 : Int) :
    (th10 * 1 - th10 * (-4)) + (th5 * (-3) - th5 * 2) = 5 * (th10 - th5) := by
  omega

-- 3. AKKL charge table: 10 -> sigma, 5bar -> tau, H_u and T_u -> alpha, T_d -> gamma, H_d -> delta.
def akklOps (N sigma : Int) : List Int :=
  let alpha := -2 * sigma
  let gamma := 2 * sigma
  let delta := -3 * sigma + N / 2
  let tau := 2 * sigma + N / 2
  -- up Yukawa, down Yukawa, triplet mass, mu, QQQL, L H_u, 10 5bar 5bar
  [2 * sigma + alpha, sigma + tau + delta, alpha + gamma, alpha + delta,
    3 * sigma + tau, alpha + tau, sigma + 2 * tau].map (fun q => q % N)

theorem akkl_z4 : akklOps 4 1 = [0, 0, 0, 1, 3, 2, 1] := by decide

theorem akkl_z6 : akklOps 6 1 = [0, 0, 0, 4, 2, 3, 5] := by decide

theorem akkl_z6_residual_z2 : (akklOps 6 1).map (fun q => q % 2) = [0, 0, 0, 0, 0, 1, 1] := by
  decide

-- 4. Crystallographic restriction. A G2 element of order n fixing a 3-plane acts on the
--    complementary 4-plane as an SU(2) element: exponent multiset {k, -k, k, -k} mod n.
--    Integrality of the characteristic polynomial needs every primitive residue to occur
--    with one common multiplicity.
def primRes (n : Nat) : List Nat := (List.range n).filter (fun j => j != 0 && Nat.gcd j n == 1)

def su2Exps (n k : Nat) : List Nat := [k % n, (n - k % n) % n, k % n, (n - k % n) % n]

def galoisStable (n k : Nat) : Bool :=
  let e := su2Exps n k
  let c := e.count (k % n)
  (e.all (fun j => (primRes n).contains j)) && ((primRes n).all (fun j => e.count j == c))

def latticeOrder (n : Nat) : Bool := (primRes n).any (fun k => galoisStable n k)

theorem allowed_cyclic_orders :
    (List.range 13).filter (fun n => 2 ≤ n && latticeOrder n) = [2, 3, 4, 6] := by decide

-- 5. Degree-20 K3 in CP(1,4,5,10). Monomials of weighted degree d in two coordinates.
def monoCount (a b d : Nat) : Nat :=
  ((List.range (d / a + 1)).filter (fun i => (d - a * i) % b == 0)).length

def transverseSum (w1 w2 g : Nat) : Nat := (w1 + w2) % g

theorem barbuta_row27 :
    -- curve C = {x1 = x4 = 0}: isotropy gcd(5,10) = 5, transverse weights (1,4): A4
    Nat.gcd 5 10 = 5 ∧ transverseSum 1 4 5 = 0 ∧ monoCount 5 10 20 - 1 = 2 ∧
    -- curve E = {x1 = x5 = 0}: isotropy gcd(4,10) = 2, transverse weights (1,5): A1
    Nat.gcd 4 10 = 2 ∧ transverseSum 1 5 2 = 0 ∧ monoCount 4 10 20 - 1 = 1 ∧
    -- coordinate points avoid the generic K3 (pure powers exist)
    20 % 4 = 0 ∧ 20 % 5 = 0 ∧ 20 % 10 = 0 ∧
    -- P5 has a zero transverse weight (no jump); P4 and P10 have none (jump circles)
    10 % 5 = 0 ∧ [1 % 4, 5 % 4, 10 % 4] = [1, 1, 2] ∧ [1 % 10, 4 % 10, 5 % 10] = [1, 4, 5] := by
  decide

-- 6. Joyce's control: three involutions, 16 tori each, orbits of size 4.
theorem joyce_control : 3 * 16 / 4 = (12 : Nat) ∧ 0 + 12 * 1 = (12 : Nat) ∧ 7 + 12 * 3 = (43 : Nat) := by
  decide

#print axioms charge_identity
#print axioms d5_plus_mu_dvd
#print axioms mu_allowed_forces_d5_allowed
#print axioms twisted_deviation
#print axioms akkl_z4
#print axioms akkl_z6
#print axioms akkl_z6_residual_z2
#print axioms allowed_cyclic_orders
#print axioms barbuta_row27
#print axioms joyce_control
