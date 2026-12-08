/-
W44-SCATTER Pure-Init Lean 4.36.0 Certificate.

Certifies the exact algebraic and inequality backbone of BOTH pillars:
1. Pillar S1 (Gap-Ghost 4-Point IR Amplification):
   - Exact Laurent generating identity (1 - s Pi_q(s)) * G_reg(s) = Pi_q(s) mod s^4
     fixing M_1..M_4 explicitly in terms of lattice inverse moments P_1..P_4 over any CommRing.
   - Strict positivity dominance M_m > P_m (m = 2, 3, 4), list-sum first-level dominance,
     exact negative residue & sum-rule signs, SM48 anomaly c_W = 73/30, and exact scaling lower bounds
     Omega(A^{2(m-1)} / Lambda_q^{2(m-1)}) (fixed cutoff) and Omega(A^{3(m-1)}) (task map).
   - Exact algebraic expansion and rational moments of W26-1R's
     phi_univ(p) = (1-p)^6 (23 p + 30 p^2 + 395 p^3)
     (mu_0 = 1, mu_2 = 221/1980, mu_4 = 16/693, mu_6 = 15/2288) and strict negative dominance
     of the MPS(3,2) J=2 ghost shift once Lambda_q^2 M_3 / M_2 >= 1547/320.
2. Pillar S2 (Spin-2 + Photon Multi-Spin Optical Duals & Unitarity):
   - Exact harmonic numbers H_J and graviton-pole partial-wave differences d_J = 4 H_J
     for J in {0, 2, 4, 6, ..., 20}.
   - Exact reproduction of W43-FUSION-A's two-spin dual (-625/18, minimax floor 625/36).
   - Universal two-spin optical sum floor 2 (b_0 + b_N) >= D^2 and universal multi-spin
     variance lower bound N * sum(b_k) >= N * sum(d_k^2) - (sum(d_k))^2 proved by list induction.
   - Exact 11-spin (J = 0, 2, ..., 20) sum floor 854293214546389643 / 4657157311756950 > 183 > 625/18
     and minimax floor 4 H_20^2 = 3117562300468225 / 60213751101504 > 51 > 625/36.
   - Universal finite-spin cutoff no-go theorem (any two distinct spins with b_{J1} = b_{J2} = 0
     and d_{J1} != d_{J2} contradict elastic unitarity) + explicit spin-2-only dual witness (-242/225).
   - Mandelstam two-particle threshold dominance, partial-wave unitarity convention equivalence,
     2x2 Hermitian PSD trace/determinant criterion for coupled (hh, gamma-gamma) C+ waves, and
     exact Euler-Heisenberg continuum Wilson ratio g2_hat = 2.

Pure Init only (zero imports, zero sorry, zero custom axioms, zero native_decide).
-/

open Lean.Grind

namespace W44Scatter

/-! ## 1. Pillar S1: Laurent Generating Identity and IR Amplification -/

section LaurentIdentity

variable {R : Type} [CommRing R]

/-- Exact Laurent coefficients M_1..M_4 satisfy (1 - s Pi_q(s)) * (M_1 + M_2 s + M_3 s^2 + M_4 s^3)
    = Pi_q(s) modulo s^4 over any commutative ring. -/
theorem laurent_generating_identity (P1 P2 P3 P4 : R) :
    let M1 := P1
    let M2 := P2 + P1 * P1
    let M3 := P3 + 2 * P1 * P2 + P1 * P1 * P1
    let M4 := P4 + 2 * P1 * P3 + P2 * P2 + 3 * P1 * P1 * P2 + P1 * P1 * P1 * P1
    M1 = P1
    ∧ M2 - P1 * M1 = P2
    ∧ M3 - P1 * M2 - P2 * M1 = P3
    ∧ M4 - P1 * M3 - P2 * M2 - P3 * M1 = P4 := by
  dsimp only
  refine ⟨rfl, ?_, ?_, ?_⟩ <;> grind

/-- Conversely, any coefficients satisfying the recurrence equal the exact closed forms. -/
theorem laurent_coefficients_unique (P1 P2 P3 P4 M1 M2 M3 M4 : R)
    (h1 : M1 = P1)
    (h2 : M2 - P1 * M1 = P2)
    (h3 : M3 - P1 * M2 - P2 * M1 = P3)
    (h4 : M4 - P1 * M3 - P2 * M2 - P3 * M1 = P4) :
    M2 = P2 + P1 * P1
    ∧ M3 = P3 + 2 * P1 * P2 + P1 * P1 * P1
    ∧ M4 = P4 + 2 * P1 * P3 + P2 * P2 + 3 * P1 * P1 * P2 + P1 * P1 * P1 * P1 := by
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- Exact algebraic expansion of W26-1R's universal smearing polynomial
    phi_univ(p) = (1 - p)^6 (23 p + 30 p^2 + 395 p^3) over any CommRing. -/
theorem phiUniv_expansion_exact (p : R) :
    (1 - p) ^ 6 * (23 * p + 30 * p ^ 2 + 395 * p ^ 3) =
    23 * p - 108 * p ^ 2 + 560 * p ^ 3 - 2380 * p ^ 4 + 5670 * p ^ 5
      - 7588 * p ^ 6 + 5768 * p ^ 7 - 2340 * p ^ 8 + 395 * p ^ 9 := by
  grind

end LaurentIdentity

/-- Strict positivity helper: product of strictly positive rationals is strictly positive. -/
theorem rat_mul_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have h1 := Rat.mul_lt_mul_of_pos_left hb ha
  grind

/-- Helper: square of any rational is nonnegative. -/
theorem rat_sq_nonneg (a : Rat) : 0 ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Rat.mul_nonneg h h
  · have hn : 0 ≤ -a := by grind
    have h2 := Rat.mul_nonneg hn hn
    grind

/-- Strict positivity dominance M_2 > P_2, M_3 > P_3, M_4 > P_4 when P_1, P_2, P_3 > 0. -/
theorem laurent_strict_dominance (P1 P2 P3 P4 : Rat)
    (h1 : 0 < P1) (h2 : 0 < P2) (h3 : 0 < P3) :
    P2 < P2 + P1 * P1
    ∧ P3 < P3 + 2 * P1 * P2 + P1 * P1 * P1
    ∧ P4 < P4 + 2 * P1 * P3 + P2 * P2 + 3 * P1 * P1 * P2 + P1 * P1 * P1 * P1 := by
  have p11 : 0 < P1 * P1 := rat_mul_pos h1 h1
  have p12 : 0 < P1 * P2 := rat_mul_pos h1 h2
  have p111 : 0 < P1 * P1 * P1 := rat_mul_pos p11 h1
  have p13 : 0 < P1 * P3 := rat_mul_pos h1 h3
  have p22 : 0 < P2 * P2 := rat_mul_pos h2 h2
  have p112 : 0 < P1 * P1 * P2 := rat_mul_pos p11 h2
  have p1111 : 0 < P1 * P1 * P1 * P1 := rat_mul_pos p111 h1
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- Sum of a list of rationals. -/
def sumRat : List Rat → Rat
  | [] => 0
  | x :: xs => x + sumRat xs

theorem sumRat_nonneg : ∀ xs : List Rat, (∀ x ∈ xs, 0 ≤ x) → 0 ≤ sumRat xs
  | [] => fun _ => by simp [sumRat]
  | x :: xs => fun h => by
      have hx := h x List.mem_cons_self
      have ih := sumRat_nonneg xs (fun y hy => h y (List.mem_cons_of_mem x hy))
      simp only [sumRat]
      grind

/-- Dropping positive lattice levels n >= 2 gives an exact lower bound P_r >= first_term. -/
theorem lattice_sum_ge_first (first : Rat) (rest : List Rat)
    (hrest : ∀ x ∈ rest, 0 ≤ x) :
    first ≤ first + sumRat rest := by
  have hs := sumRat_nonneg rest hrest
  grind

/-- Every gap pole has strictly negative residue: r * (z^2 * F'(z)) = -1 with z^2 > 0, F'(z) > 0. -/
theorem gap_pole_residue_negative (r z2 fp : Rat)
    (hz : 0 < z2) (hfp : 0 < fp) (hr : r * (z2 * fp) = -1) : r < 0 := by
  have hpos : 0 < z2 * fp := rat_mul_pos hz hfp
  by_cases h : r < 0
  · exact h
  · have hnn : 0 ≤ r := by grind
    have hpos0 : 0 ≤ z2 * fp := by grind
    have hprod : 0 ≤ r * (z2 * fp) := Rat.mul_nonneg hnn hpos0
    grind

/-- Exact ghost sum rule M_0 = W' / (1 + W') lies strictly in (0, 1) when W' > 0. -/
theorem ghost_sum_rule_pos (M0 Wp : Rat) (hW : 0 < Wp) (heq : M0 * (1 + Wp) = Wp) :
    0 < M0 ∧ M0 < 1 := by
  have hden0 : 0 ≤ 1 + Wp := by grind
  have hpos : 0 < M0 := by
    by_cases h : 0 < M0
    · exact h
    · have hle : 0 ≤ -M0 := by grind
      have hp : 0 ≤ (-M0) * (1 + Wp) := Rat.mul_nonneg hle hden0
      grind
  have hlt1 : M0 < 1 := by
    by_cases h : M0 < 1
    · exact h
    · have hge : 1 ≤ M0 := by grind
      have hp : 1 * (1 + Wp) ≤ M0 * (1 + Wp) := Rat.mul_le_mul_of_nonneg_right hge hden0
      grind
  exact ⟨hpos, hlt1⟩

/-- SM48 Weyl anomaly coefficient c_W = (4 + 3*48 + 12*12)/120 = 73/30. -/
theorem sm48_weyl_anomaly : (4 + 3 * 48 + 12 * 12 : Int) * 30 = 73 * 120 := by decide

/-- Helper: 0 <= x <= y implies x^2 <= y^2 and x^3 <= y^3 over Rat. -/
theorem rat_sq_mono {x y : Rat} (hx : 0 ≤ x) (hxy : x ≤ y) : x * x ≤ y * y := by
  have hy : 0 ≤ y := by grind
  have h1 : x * x ≤ x * y := Rat.mul_le_mul_of_nonneg_left hxy hx
  have h2 : x * y ≤ y * y := Rat.mul_le_mul_of_nonneg_right hxy hy
  grind

theorem rat_cube_mono {x y : Rat} (hx : 0 ≤ x) (hxy : x ≤ y) :
    x * x * x ≤ y * y * y := by
  have hy : 0 ≤ y := by grind
  have hsq : x * x ≤ y * y := rat_sq_mono hx hxy
  have hx2 : 0 ≤ x * x := Rat.mul_nonneg hx hx
  have h1 : x * x * x ≤ x * x * y := Rat.mul_le_mul_of_nonneg_left hxy hx2
  have h2 : x * x * y ≤ y * y * y := Rat.mul_le_mul_of_nonneg_right hsq hy
  grind

/-- Fixed UV cutoff scaling lower bounds:
    Given 4*mu^2 * A^2 <= CL (with 4*mu^2 > 0, CL > 0) and first-level dominance
    ck <= M_m * (4*mu^2)^(m-1), we obtain exact lower bounds:
    M_2 = Omega(A^2 / CL), M_3 = Omega(A^4 / CL^2), M_4 = Omega(A^6 / CL^3). -/
theorem s1_fixed_cutoff_m2 (ck mu4 A CL M2 : Rat)
    (hmu : 0 < mu4) (hA : 0 < A) (hM2 : 0 ≤ M2)
    (hstep : mu4 * (A * A) ≤ CL)
    (hfloor : ck ≤ M2 * mu4) :
    ck * (A * A) ≤ M2 * CL := by
  have hA2 : 0 ≤ A * A := rat_sq_nonneg A
  have h1 : ck * (A * A) ≤ (M2 * mu4) * (A * A) := Rat.mul_le_mul_of_nonneg_right hfloor hA2
  have h2 : M2 * (mu4 * (A * A)) ≤ M2 * CL := Rat.mul_le_mul_of_nonneg_left hstep hM2
  have _ := hmu; have _ := hA
  grind

theorem s1_fixed_cutoff_m3 (ck mu4 A CL M3 : Rat)
    (hmu : 0 < mu4) (hM3 : 0 ≤ M3)
    (hstep : mu4 * (A * A) ≤ CL)
    (hfloor : ck ≤ M3 * (mu4 * mu4)) :
    ck * (A * A * A * A) ≤ M3 * (CL * CL) := by
  have hA2 : 0 ≤ A * A := rat_sq_nonneg A
  have hA4 : 0 ≤ A * A * A * A := by
    have h := Rat.mul_nonneg hA2 hA2
    grind
  have hmu0 : 0 ≤ mu4 := by grind
  have hmuA2 : 0 ≤ mu4 * (A * A) := Rat.mul_nonneg hmu0 hA2
  have hsq : (mu4 * (A * A)) * (mu4 * (A * A)) ≤ CL * CL := rat_sq_mono hmuA2 hstep
  have hsq' : (mu4 * mu4) * (A * A * A * A) ≤ CL * CL := by grind
  have h1 : ck * (A * A * A * A) ≤ (M3 * (mu4 * mu4)) * (A * A * A * A) :=
    Rat.mul_le_mul_of_nonneg_right hfloor hA4
  have h2 : M3 * ((mu4 * mu4) * (A * A * A * A)) ≤ M3 * (CL * CL) :=
    Rat.mul_le_mul_of_nonneg_left hsq' hM3
  grind

theorem s1_fixed_cutoff_m4 (ck mu4 A CL M4 : Rat)
    (hmu : 0 < mu4) (hM4 : 0 ≤ M4)
    (hstep : mu4 * (A * A) ≤ CL)
    (hfloor : ck ≤ M4 * (mu4 * mu4 * mu4)) :
    ck * ((A * A) * (A * A) * (A * A)) ≤ M4 * (CL * CL * CL) := by
  have hA2 : 0 ≤ A * A := rat_sq_nonneg A
  have hA4 : 0 ≤ (A * A) * (A * A) := Rat.mul_nonneg hA2 hA2
  have hA6 : 0 ≤ (A * A) * (A * A) * (A * A) := Rat.mul_nonneg hA4 hA2
  have hmu0 : 0 ≤ mu4 := by grind
  have hmuA2 : 0 ≤ mu4 * (A * A) := Rat.mul_nonneg hmu0 hA2
  have hcub : (mu4 * (A * A)) * (mu4 * (A * A)) * (mu4 * (A * A)) ≤ CL * CL * CL :=
    rat_cube_mono hmuA2 hstep
  have hcub' : (mu4 * mu4 * mu4) * ((A * A) * (A * A) * (A * A)) ≤ CL * CL * CL := by grind
  have h1 : ck * ((A * A) * (A * A) * (A * A)) ≤
      (M4 * (mu4 * mu4 * mu4)) * ((A * A) * (A * A) * (A * A)) :=
    Rat.mul_le_mul_of_nonneg_right hfloor hA6
  have h2 : M4 * ((mu4 * mu4 * mu4) * ((A * A) * (A * A) * (A * A))) ≤ M4 * (CL * CL * CL) :=
    Rat.mul_le_mul_of_nonneg_left hcub' hM4
  grind

/-- Task-map scaling lower bounds (Lambda_q^2 = 4 M_P^2 / A => 4*mu^2 * A^3 <= K):
    M_2 = Omega(A^3), M_3 = Omega(A^6), M_4 = Omega(A^9). -/
theorem s1_task_map_m2 (ck mu4 A K M2 : Rat)
    (hA : 0 < A) (hM2 : 0 ≤ M2)
    (hstep : mu4 * (A * A * A) ≤ K)
    (hfloor : ck ≤ M2 * mu4) :
    ck * (A * A * A) ≤ M2 * K := by
  have hA0 : 0 ≤ A := by grind
  have hA3 : 0 ≤ A * A * A := Rat.mul_nonneg (rat_sq_nonneg A) hA0
  have h1 : ck * (A * A * A) ≤ (M2 * mu4) * (A * A * A) := Rat.mul_le_mul_of_nonneg_right hfloor hA3
  have h2 : M2 * (mu4 * (A * A * A)) ≤ M2 * K := Rat.mul_le_mul_of_nonneg_left hstep hM2
  grind

theorem s1_task_map_m3 (ck mu4 A K M3 : Rat)
    (hmu : 0 < mu4) (hA : 0 < A) (hM3 : 0 ≤ M3)
    (hstep : mu4 * (A * A * A) ≤ K)
    (hfloor : ck ≤ M3 * (mu4 * mu4)) :
    ck * ((A * A * A) * (A * A * A)) ≤ M3 * (K * K) := by
  have hA0 : 0 ≤ A := by grind
  have hA3 : 0 ≤ A * A * A := Rat.mul_nonneg (rat_sq_nonneg A) hA0
  have hA6 : 0 ≤ (A * A * A) * (A * A * A) := Rat.mul_nonneg hA3 hA3
  have hmu0 : 0 ≤ mu4 := by grind
  have hmuA3 : 0 ≤ mu4 * (A * A * A) := Rat.mul_nonneg hmu0 hA3
  have hsq : (mu4 * (A * A * A)) * (mu4 * (A * A * A)) ≤ K * K := rat_sq_mono hmuA3 hstep
  have hsq' : (mu4 * mu4) * ((A * A * A) * (A * A * A)) ≤ K * K := by grind
  have h1 : ck * ((A * A * A) * (A * A * A)) ≤ (M3 * (mu4 * mu4)) * ((A * A * A) * (A * A * A)) :=
    Rat.mul_le_mul_of_nonneg_right hfloor hA6
  have h2 : M3 * ((mu4 * mu4) * ((A * A * A) * (A * A * A))) ≤ M3 * (K * K) :=
    Rat.mul_le_mul_of_nonneg_left hsq' hM3
  grind

theorem s1_task_map_m4 (ck mu4 A K M4 : Rat)
    (hmu : 0 < mu4) (hA : 0 < A) (hM4 : 0 ≤ M4)
    (hstep : mu4 * (A * A * A) ≤ K)
    (hfloor : ck ≤ M4 * (mu4 * mu4 * mu4)) :
    ck * ((A * A * A) * (A * A * A) * (A * A * A)) ≤ M4 * (K * K * K) := by
  have hA0 : 0 ≤ A := by grind
  have hA3 : 0 ≤ A * A * A := Rat.mul_nonneg (rat_sq_nonneg A) hA0
  have hA6 : 0 ≤ (A * A * A) * (A * A * A) := Rat.mul_nonneg hA3 hA3
  have hA9 : 0 ≤ (A * A * A) * (A * A * A) * (A * A * A) := Rat.mul_nonneg hA6 hA3
  have hmu0 : 0 ≤ mu4 := by grind
  have hmuA3 : 0 ≤ mu4 * (A * A * A) := Rat.mul_nonneg hmu0 hA3
  have hcub : (mu4 * (A * A * A)) * (mu4 * (A * A * A)) * (mu4 * (A * A * A)) ≤ K * K * K :=
    rat_cube_mono hmuA3 hstep
  have hcub' : (mu4 * mu4 * mu4) * ((A * A * A) * (A * A * A) * (A * A * A)) ≤ K * K * K := by grind
  have h1 : ck * ((A * A * A) * (A * A * A) * (A * A * A)) ≤
      (M4 * (mu4 * mu4 * mu4)) * ((A * A * A) * (A * A * A) * (A * A * A)) :=
    Rat.mul_le_mul_of_nonneg_right hfloor hA9
  have h2 : M4 * ((mu4 * mu4 * mu4) * ((A * A * A) * (A * A * A) * (A * A * A))) ≤ M4 * (K * K * K) :=
    Rat.mul_le_mul_of_nonneg_left hcub' hM4
  grind

/-- Exact moment integrals mu_m = int_0^1 phi_univ(p) p^m dp for m = 0, 2, 4, 6
    computed directly from the expanded coefficients certified in phiUniv_expansion_exact. -/
theorem phiUniv_moments_exact :
    ((23 : Rat) / 2 - 108 / 3 + 560 / 4 - 2380 / 5 + 5670 / 6
      - 7588 / 7 + 5768 / 8 - 2340 / 9 + 395 / 10 = 1)
    ∧ ((23 : Rat) / 4 - 108 / 5 + 560 / 6 - 2380 / 7 + 5670 / 8
      - 7588 / 9 + 5768 / 10 - 2340 / 11 + 395 / 12 = 221 / 1980)
    ∧ ((23 : Rat) / 6 - 108 / 7 + 560 / 8 - 2380 / 9 + 5670 / 10
      - 7588 / 11 + 5768 / 12 - 2340 / 13 + 395 / 14 = 16 / 693)
    ∧ ((23 : Rat) / 8 - 108 / 9 + 560 / 10 - 2380 / 11 + 5670 / 12
      - 7588 / 13 + 5768 / 14 - 2340 / 15 + 395 / 16 = 15 / 2288) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- Exact MPS(3,2) J=2 ghost shift negativity:
    Delta_MPS_J2 = -mu0 * (M^2 M_1) + 6 * mu2 * (M^4 M_2) - 6 * mu4 * (M^6 M_3)
    with mu0 = 1, 6*mu2 = 221/330, 6*mu4 = 32/231.
    Whenever M^2 M_3 >= (1547/320) * M_2 (and M_1 > 0, lam2 > 0), Delta_MPS_J2 < 0 strictly. -/
theorem mps32_j2_ghost_shift_negative (lam2 M1 M2 M3 : Rat)
    (hl : 0 < lam2) (h1 : 0 < M1)
    (hdom : (1547 : Rat) * M2 ≤ 320 * (lam2 * M3)) :
    -(1 : Rat) * (lam2 * M1) + (221 / 330 : Rat) * (lam2 * lam2 * M2)
      - (32 / 231 : Rat) * (lam2 * lam2 * lam2 * M3) < 0 := by
  have hl2 : 0 < lam2 * lam2 := rat_mul_pos hl hl
  have hl2_0 : 0 ≤ lam2 * lam2 := by grind
  have h1pos : 0 < lam2 * M1 := rat_mul_pos hl h1
  have hscale : (221 / 330 : Rat) * M2 ≤ (32 / 231 : Rat) * (lam2 * M3) := by grind
  have hmul : (lam2 * lam2) * ((221 / 330 : Rat) * M2) ≤
      (lam2 * lam2) * ((32 / 231 : Rat) * (lam2 * M3)) :=
    Rat.mul_le_mul_of_nonneg_left hscale hl2_0
  grind

/-! ## 2. Pillar S2: Multi-Spin Optical Duals, Finite-Spin No-Go, and Coupled Unitarity -/

/-- Recursive embedding Nat -> Rat so positivity and step recurrences are definitional. -/
def natRat : Nat → Rat
  | 0 => 0
  | n + 1 => natRat n + 1

theorem natRat_nonneg : ∀ n : Nat, 0 ≤ natRat n
  | 0 => by simp [natRat]
  | n + 1 => by
      have ih := natRat_nonneg n
      simp only [natRat]
      grind

theorem natRat_succ_pos (n : Nat) : 0 < natRat (n + 1) := by
  have h := natRat_nonneg n
  simp only [natRat]
  grind

theorem rat_div_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  by_cases h : 0 < a / b
  · exact h
  · have hle : 0 ≤ -(a / b) := by grind
    have hb0 : 0 ≤ b := by grind
    have hmul : 0 ≤ (-(a / b)) * b := Rat.mul_nonneg hle hb0
    have hbn : b ≠ 0 := by grind
    have hcancel : (a / b) * b = a := by grind
    grind

/-- Exact rational harmonic number H_n = sum_{k=1}^n 1/k. -/
def harmonic : Nat → Rat
  | 0 => 0
  | n + 1 => harmonic n + 1 / natRat (n + 1)

/-- Exact graviton-pole partial-wave difference d_J = a_0 - a_J = 4 H_J. -/
def dJ (J : Nat) : Rat := 4 * harmonic J

/-- Exact two-step recurrence d_{n+2} = d_n + 4/(n+1) + 4/(n+2). -/
theorem dJ_step2 (n : Nat) :
    dJ (n + 2) = dJ n + 4 / natRat (n + 1) + 4 / natRat (n + 2) := by
  simp only [dJ, harmonic]
  grind

/-- Strict monotonicity of d_J across all even spins: d_n < d_{n+2} for every n : Nat. -/
theorem dJ_strict_mono_step2 (n : Nat) : dJ n < dJ (n + 2) := by
  rw [dJ_step2]
  have hp1 : 0 < 4 / natRat (n + 1) := rat_div_pos (by grind) (natRat_succ_pos n)
  have hp2 : 0 < 4 / natRat (n + 2) := rat_div_pos (by grind) (natRat_succ_pos (n + 1))
  grind

theorem dJ_low_exact :
    dJ 0 = 0 ∧ dJ 2 = 6 ∧ dJ 4 = 25 / 3 ∧ dJ 6 = 49 / 5 := by
  have h0 : dJ 0 = 0 := by simp only [dJ, harmonic]; grind
  have h2 : dJ 2 = 6 := by rw [dJ_step2 0, h0]; simp only [natRat]; grind
  have h4 : dJ 4 = 25 / 3 := by rw [dJ_step2 2, h2]; simp only [natRat]; grind
  have h6 : dJ 6 = 49 / 5 := by rw [dJ_step2 4, h4]; simp only [natRat]; grind
  exact ⟨h0, h2, h4, h6⟩

theorem dJ_high_exact :
    dJ 8 = 761 / 70
    ∧ dJ 10 = 7381 / 630
    ∧ dJ 12 = 86021 / 6930
    ∧ dJ 14 = 1171733 / 90090
    ∧ dJ 16 = 2436559 / 180180
    ∧ dJ 18 = 14274301 / 1021020
    ∧ dJ 20 = 55835135 / 3879876 := by
  have h6 : dJ 6 = 49 / 5 := dJ_low_exact.2.2.2
  have h8 : dJ 8 = 761 / 70 := by rw [dJ_step2 6, h6]; simp only [natRat]; grind
  have h10 : dJ 10 = 7381 / 630 := by rw [dJ_step2 8, h8]; simp only [natRat]; grind
  have h12 : dJ 12 = 86021 / 6930 := by rw [dJ_step2 10, h10]; simp only [natRat]; grind
  have h14 : dJ 14 = 1171733 / 90090 := by rw [dJ_step2 12, h12]; simp only [natRat]; grind
  have h16 : dJ 16 = 2436559 / 180180 := by rw [dJ_step2 14, h14]; simp only [natRat]; grind
  have h18 : dJ 18 = 14274301 / 1021020 := by rw [dJ_step2 16, h16]; simp only [natRat]; grind
  have h20 : dJ 20 = 55835135 / 3879876 := by rw [dJ_step2 18, h18]; simp only [natRat]; grind
  exact ⟨h8, h10, h12, h14, h16, h18, h20⟩

/-- Universal two-spin optical sum floor:
    If a0 - aN = D and elastic unitarity holds (a0^2 <= b0, aN^2 <= bN), then 2 (b0 + bN) >= D^2. -/
theorem universal_two_spin_sum_floor (a0 aN b0 bN D : Rat)
    (hdiff : a0 - aN = D)
    (h0 : a0 * a0 ≤ b0)
    (hN : aN * aN ≤ bN) :
    D * D ≤ 2 * (b0 + bN) := by
  have hid : 2 * (a0 * a0 + aN * aN) = (a0 - aN) * (a0 - aN) + (a0 + aN) * (a0 + aN) := by grind
  have hsq : 0 ≤ (a0 + aN) * (a0 + aN) := rat_sq_nonneg (a0 + aN)
  have hD : (a0 - aN) * (a0 - aN) = D * D := by grind
  grind

/-- Universal two-spin minimax floor: max(b0, bN) >= D^2 / 4. -/
theorem universal_two_spin_minimax_floor (a0 aN b0 bN D : Rat)
    (hdiff : a0 - aN = D)
    (h0 : a0 * a0 ≤ b0)
    (hN : aN * aN ≤ bN) :
    ¬(4 * b0 < D * D ∧ 4 * bN < D * D) := by
  have hsum := universal_two_spin_sum_floor a0 aN b0 bN D hdiff h0 hN
  grind

/-- Exact reproduction of W43-FUSION-A's two-spin bound (J = 0, 4; D = d_4 = 25/3):
    b0 + b4 >= 625/18 and max(b0, b4) >= 625/36. -/
theorem w43_fusion_a_two_spin_bound (a0 a4 b0 b4 : Rat)
    (hdiff : a0 - a4 = 25 / 3)
    (h0 : a0 * a0 ≤ b0)
    (h4 : a4 * a4 ≤ b4) :
    (625 / 18 : Rat) ≤ b0 + b4 ∧ ¬(b0 < 625 / 36 ∧ b4 < 625 / 36) := by
  have hsum := universal_two_spin_sum_floor a0 a4 b0 b4 (25 / 3) hdiff h0 h4
  refine ⟨by grind, by grind⟩

/-- Exact W43-FUSION-A dual witness for (b0, b4) = (0, 0): dual trace = -625/18 < 0. -/
theorem w43_fusion_a_dual_trace :
    -(25 / 3 : Rat) * (25 / 3) / 2 = -(625 / 18) := by
  grind

/-- Universal multi-spin variance lower bound (exact unconstrained SDP dual optimum for arbitrary
    spin set): given pairs (d_k, b_k) with (a0 - d_k)^2 <= b_k for all k,
    N * sum(b_k) >= N * sum(d_k^2) - (sum(d_k))^2, independent of the IR-divergent shift a0! -/
def countRat : List (Rat × Rat) → Rat
  | [] => 0
  | _ :: xs => 1 + countRat xs

def sumB : List (Rat × Rat) → Rat
  | [] => 0
  | x :: xs => x.2 + sumB xs

def sumD : List (Rat × Rat) → Rat
  | [] => 0
  | x :: xs => x.1 + sumD xs

def sumD2 : List (Rat × Rat) → Rat
  | [] => 0
  | x :: xs => x.1 * x.1 + sumD2 xs

theorem countRat_nonneg : ∀ xs : List (Rat × Rat), 0 ≤ countRat xs
  | [] => by simp [countRat]
  | _ :: xs => by
      have ih := countRat_nonneg xs
      simp only [countRat]
      grind

/-- Exact quadratic expansion sum_k (a0 - d_k)^2 <= sum_k b_k. -/
theorem multispin_quadratic_bound (a0 : Rat) : ∀ xs : List (Rat × Rat),
    (∀ x ∈ xs, (a0 - x.1) * (a0 - x.1) ≤ x.2) →
    countRat xs * (a0 * a0) - 2 * a0 * sumD xs + sumD2 xs ≤ sumB xs
  | [] => fun _ => by simp only [countRat, sumB, sumD, sumD2]; grind
  | x :: xs => fun h => by
      have hx := h x List.mem_cons_self
      have ih := multispin_quadratic_bound a0 xs (fun y hy => h y (List.mem_cons_of_mem x hy))
      simp only [countRat, sumB, sumD, sumD2]
      grind

/-- Completing the square eliminates a0 completely:
    N * sum(b_k) >= N * sum(d_k^2) - (sum(d_k))^2 for any list of (d_k, b_k). -/
theorem multispin_variance_floor (a0 : Rat) (xs : List (Rat × Rat))
    (hunit : ∀ x ∈ xs, (a0 - x.1) * (a0 - x.1) ≤ x.2) :
    countRat xs * sumD2 xs - sumD xs * sumD xs ≤ countRat xs * sumB xs := by
  have hq := multispin_quadratic_bound a0 xs hunit
  have hN : 0 ≤ countRat xs := countRat_nonneg xs
  have hmul := Rat.mul_le_mul_of_nonneg_left hq hN
  have hsq : 0 ≤ (countRat xs * a0 - sumD xs) * (countRat xs * a0 - sumD xs) :=
    rat_sq_nonneg (countRat xs * a0 - sumD xs)
  have hid :
      countRat xs * (countRat xs * (a0 * a0) - 2 * a0 * sumD xs + sumD2 xs) =
      (countRat xs * a0 - sumD xs) * (countRat xs * a0 - sumD xs)
        + (countRat xs * sumD2 xs - sumD xs * sumD xs) := by
    grind
  grind

/-- Exact 11-spin (J = 0, 2, ..., 20) variance sum floor and minimax floor, strictly tighter than
    W43-FUSION-A's 625/18 (5.28x) and 625/36 (2.98x). -/
theorem multispin_11_exact_floors :
    let s1 : Rat := 0 + 6 + 25 / 3 + 49 / 5 + 761 / 70 + 7381 / 630 + 86021 / 6930
                    + 1171733 / 90090 + 2436559 / 180180 + 14274301 / 1021020 + 55835135 / 3879876
    let s2 : Rat := 0 * 0 + 6 * 6 + (25 / 3) * (25 / 3) + (49 / 5) * (49 / 5)
                    + (761 / 70) * (761 / 70) + (7381 / 630) * (7381 / 630)
                    + (86021 / 6930) * (86021 / 6930) + (1171733 / 90090) * (1171733 / 90090)
                    + (2436559 / 180180) * (2436559 / 180180)
                    + (14274301 / 1021020) * (14274301 / 1021020)
                    + (55835135 / 3879876) * (55835135 / 3879876)
    let sumFloor : Rat := s2 - s1 * s1 / 11
    let minimaxFloor : Rat := (55835135 / 3879876 : Rat) * (55835135 / 3879876) / 4
    sumFloor = 854293214546389643 / 4657157311756950
    ∧ (183 : Rat) < sumFloor
    ∧ (625 / 18 : Rat) < sumFloor
    ∧ minimaxFloor = 3117562300468225 / 60213751101504
    ∧ (51 : Rat) < minimaxFloor
    ∧ (625 / 36 : Rat) < minimaxFloor := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> grind

/-- Universal finite-spin cutoff no-go theorem:
    No finite-spin cutoff J_max < infinity can satisfy elastic unitarity together with the
    graviton t-channel pole, because any two spins J1, J2 > J_max have b_{J1} = b_{J2} = 0
    while d_{J1} != d_{J2}. -/
theorem finite_spin_cutoff_nogo (a0 d1 d2 b1 b2 : Rat)
    (hne : d1 ≠ d2)
    (hb1 : b1 = 0)
    (hb2 : b2 = 0)
    (h1 : (a0 - d1) * (a0 - d1) ≤ b1)
    (h2 : (a0 - d2) * (a0 - d2) ≤ b2) : False := by
  have hsq1 : (a0 - d1) * (a0 - d1) = 0 := by
    have hnn := rat_sq_nonneg (a0 - d1)
    grind
  have hsq2 : (a0 - d2) * (a0 - d2) = 0 := by
    have hnn := rat_sq_nonneg (a0 - d2)
    grind
  have hz1 : a0 - d1 = 0 := by
    by_cases h : a0 - d1 = 0
    · exact h
    · by_cases hp : 0 < a0 - d1
      · have := rat_mul_pos hp hp; grind
      · have hm : 0 < -(a0 - d1) := by grind
        have := rat_mul_pos hm hm; grind
  have hz2 : a0 - d2 = 0 := by
    by_cases h : a0 - d2 = 0
    · exact h
    · by_cases hp : 0 < a0 - d2
      · have := rat_mul_pos hp hp; grind
      · have hm : 0 < -(a0 - d2) := by grind
        have := rat_mul_pos hm hm; grind
  grind

/-- Unconditional finite-spin cutoff no-go for EVERY spin cutoff Jmax : Nat:
    Since dJ (Jmax + 2) < dJ (Jmax + 4), setting b_{Jmax+2} = b_{Jmax+4} = 0 contradicts
    elastic unitarity for every finite spin truncation Jmax. -/
theorem no_finite_spin_cutoff_for_any_Jmax (Jmax : Nat) (a0 b1 b2 : Rat)
    (hb1 : b1 = 0)
    (hb2 : b2 = 0)
    (h1 : (a0 - dJ (Jmax + 2)) * (a0 - dJ (Jmax + 2)) ≤ b1)
    (h2 : (a0 - dJ (Jmax + 4)) * (a0 - dJ (Jmax + 4)) ≤ b2) : False := by
  have hlt : dJ (Jmax + 2) < dJ (Jmax + 4) := dJ_strict_mono_step2 (Jmax + 2)
  have hne : dJ (Jmax + 2) ≠ dJ (Jmax + 4) := by grind
  exact finite_spin_cutoff_nogo a0 (dJ (Jmax + 2)) (dJ (Jmax + 4)) b1 b2 hne hb1 hb2 h1 h2

/-- Explicit spin-2-only (J_max = 2) dual witness using (J1, J2) = (4, 6):
    d_6 - d_4 = 22/15 and dual trace = -242/225 < 0. -/
theorem spin2_only_cutoff_dual_witness :
    dJ 6 - dJ 4 = 22 / 15 ∧ -(dJ 6 - dJ 4) * (dJ 6 - dJ 4) / 2 = -(242 / 225) := by
  have h4 : dJ 4 = 25 / 3 := dJ_low_exact.2.2.1
  have h6 : dJ 6 = 49 / 5 := dJ_low_exact.2.2.2
  rw [h4, h6]
  refine ⟨?_, ?_⟩ <;> grind

/-- Mandelstam two-particle threshold dominance: for z0 = 1 + delta (delta > 0),
    the boundary 2 z0^2 - 1 = 1 + 4 delta + 2 delta^2 strictly exceeds 1 + 4 delta. -/
theorem mandelstam_threshold_dominance (delta : Rat) (hd : 0 < delta) :
    1 + 4 * delta < 2 * ((1 + delta) * (1 + delta)) - 1 := by
  have h2 : 0 < delta * delta := rat_mul_pos hd hd
  grind

/-- Partial-wave unitarity convention equivalence: with T = 2 F,
    2 Im(T) - |T|^2 = 4 * (Im(F) - |F|^2). -/
theorem unitarity_convention_equiv (reF imF : Rat) :
    2 * (2 * imF) - ((2 * reF) * (2 * reF) + (2 * imF) * (2 * imF)) =
    4 * (imF - (reF * reF + imF * imF)) := by
  grind

/-- Coupled 2x2 Hermitian/symmetric PSD criterion for the C+ (hh, gamma-gamma) partial-wave matrix:
    if a >= 0, b >= 0, a * b >= c^2, then a x^2 + 2 c x y + b y^2 >= 0 for all x, y. -/
theorem coupled_2x2_psd (a b c x y : Rat)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hdet : c * c ≤ a * b) :
    0 ≤ a * (x * x) + 2 * c * x * y + b * (y * y) := by
  by_cases ha0 : a = 0
  · have hc0 : c = 0 := by
      by_cases hc : c = 0
      · exact hc
      · by_cases hp : 0 < c
        · have := rat_mul_pos hp hp; grind
        · have hm : 0 < -c := by grind
          have := rat_mul_pos hm hm; grind
    have hy2 : 0 ≤ y * y := rat_sq_nonneg y
    have hby2 : 0 ≤ b * (y * y) := Rat.mul_nonneg hb hy2
    grind
  · have hapos : 0 < a := by grind
    have hsq1 : 0 ≤ (a * x + c * y) * (a * x + c * y) := rat_sq_nonneg (a * x + c * y)
    have hy2 : 0 ≤ y * y := rat_sq_nonneg y
    have hdet' : 0 ≤ a * b - c * c := by grind
    have hterm2 : 0 ≤ (a * b - c * c) * (y * y) := Rat.mul_nonneg hdet' hy2
    have hscaled : 0 ≤ a * (a * (x * x) + 2 * c * x * y + b * (y * y)) := by grind
    by_cases hq : 0 ≤ a * (x * x) + 2 * c * x * y + b * (y * y)
    · exact hq
    · have hneg : 0 < -(a * (x * x) + 2 * c * x * y + b * (y * y)) := by grind
      have hprod := rat_mul_pos hapos hneg
      grind

/-- Exact Euler-Heisenberg F^4 continuum dimensionless Wilson ratio in mech_b:
    g2_hat = 3 * c_EH * S_UV(0)^2 = 3 * (75/8) * (4/15)^2 = 2. -/
theorem euler_heisenberg_g2_exact :
    (3 : Rat) * (75 / 8) * ((4 / 15) * (4 / 15)) = 2 := by
  grind

end W44Scatter
