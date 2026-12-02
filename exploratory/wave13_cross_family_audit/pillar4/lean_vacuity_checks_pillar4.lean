/-
  Wave 13 cross-family audit, Pillar 4: Lean vacuity checks (pure core, no Mathlib).
  Each example restates a Wave 12 Pillar 4 theorem conclusion from strictly weaker or
  physics-free hypotheses, showing what the formal statement does (and does not) contain.
-/
namespace AuditP4

-- (T3) knill_laflamme_erasure_unitary_recovery_witness: the only Int solutions of
-- w0*w0 + w1*w1 = 1 are the four unit vectors, so the 'recovery' is E = +-I or 0.
-- The statement contains no code, no Kraus operators K_b and no Petz map; with E0 = I, E1 = 0
-- it is the identity channel acting on rho. Check the finite solution set by decide:
example : ∀ w0 w1 : Fin 5, ((w0.val : Int) - 2) * ((w0.val : Int) - 2) + ((w1.val : Int) - 2) * ((w1.val : Int) - 2) = 1 →
    ((w0.val = 2) ∨ (w1.val = 2)) := by decide

-- (T4) jlms_data_processing_monotonicity_gap holds without its hypothesis h_d1_nn and for any
-- integers: DPI is assumed through the gap equations, not derived from relative entropy.
theorem jlms_gap_without_h_d1_nn
    (D_bare D_II1_1 D_A_1 D_II1_2 D_A_2 d_clk_1 d_uv_1 d_clk_2 d_uv_2 D_Ap : Int)
    (h_nonneg : 0 ≤ D_A_1)
    (h_g1 : D_II1_1 + d_clk_1 = D_bare ∧ D_A_1 + d_uv_1 = D_II1_1)
    (h_g2 : D_II1_2 + d_clk_2 = D_bare ∧ D_A_2 + d_uv_2 = D_II1_2)
    (h_d2_nn : 0 ≤ d_clk_2 ∧ 0 ≤ d_uv_2)
    (h_tighten : d_clk_2 ≤ d_clk_1 ∧ d_uv_2 ≤ d_uv_1)
    (h_out_zero : D_Ap = 0) :
    (D_bare - D_A_1 = d_clk_1 + d_uv_1) ∧ (D_A_1 ≤ D_A_2 ∧ D_A_2 ≤ D_bare) ∧ (D_Ap ≤ D_A_1) := by
  omega

-- (T5) hyperbolic_vs_spherical_boundary_capacity_bound is Euler-type leg counting N_b = 4V - 2E.
-- A {3,4} triangle face (spherical octahedron), a {4,4} square (flat) and a {5,4} pentagon
-- (hyperbolic) ring all satisfy E = V, so the theorem labels all three 'flat single-loop ring':
example : (4 * (3 : Int) - 2 * 3 = 2 * 3) ∧ (4 * (4 : Int) - 2 * 4 = 2 * 4) ∧ (4 * (5 : Int) - 2 * 5 = 2 * 5) := by decide
-- A 3-vertex path graph (Wave 12 'H^2 3-diamond tree') is the tree case E = V - 1:
example : 4 * (3 : Int) - 2 * 2 = 2 * 3 + 2 := by decide

-- (T6) spin1_higher_bond_capacity_and_mmi_gain: 'RT gain' and 'Goldilocks' conjuncts are the
-- hypotheses restated (no spin-1 or entropy content):
example (r_half r_spin1 δ : Int) (h : r_spin1 + δ = r_half ∧ 0 ≤ δ) : r_spin1 ≤ r_half := by omega
example (d_clk d_uv eps : Int) (h1 : 0 ≤ d_clk ∧ 2 * d_clk ≤ eps) (h2 : 0 ≤ d_uv ∧ 2 * d_uv ≤ eps) :
    d_clk + d_uv ≤ eps := by omega

-- (T1) rt_cut_submodularity_implies_mmi_nonpos takes S_A <= cut(U_A) etc. as hypotheses: the
-- boundary conditions of the re-glued regions are assumed, and the S's are free integers, so it
-- constrains only graph min-cut entropies, not the numerically computed spin-network states.
example (S_A S_B S_C S_AB S_BC S_AC S_ABC cA cB cC cABC : Int)
    (hsum : cA + cB + cC + cABC ≤ S_AB + S_BC + S_AC)
    (hA : S_A ≤ cA) (hB : S_B ≤ cB) (hC : S_C ≤ cC) (hABC : S_ABC ≤ cABC) :
    S_A + S_B + S_C - S_AB - S_BC - S_AC + S_ABC ≤ 0 := by omega

end AuditP4

#print axioms AuditP4.jlms_gap_without_h_d1_nn
