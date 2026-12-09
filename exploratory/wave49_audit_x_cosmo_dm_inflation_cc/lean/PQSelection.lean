/-
  W49-XCOSMO probes P2a and P2d: integer certificate (pure Init, Lean 4.36.0, no imports).

  * 2N and 18 E for W48's eight PQ rows (pillar_m1.py:113-188), computed from species data
    (axial PQ charge q_L - q_R, colour dimension, three-times electric charges of the SU(2)
    components), with E/N checked by cross-multiplication.
  * N_DW = |2N| = 1 exactly for the two rows W48 lists as viable, N_DW > 1 for the other six.
  * Weyl PQ sums of the operators of W48's width model under W48's stated chirality
    (row A: D1_L = +1; row E: Q1_L = +1, D1_L = -1, right-handed neutral) and under the
    alternative row-E splitting with the same axial charges.
  * Colour-singlet fermion bilinears times colourless scalars conserve baryon number.
  * Gamma_S = lambda_HS^2 v_S^2 / (8 pi M_S) = Delta lambda_H M_S / (4 pi) as a polynomial identity,
    and the A9 arithmetic T_c^4 < T_reh^4 at lambda_S = 5e-7 from explicit rational bounds.
-/

namespace PQSelection

/-- A Dirac species entering the PQ anomaly. -/
structure Species where
  axial : Int
  colour : Int
  q3 : List Int

def sqSum : List Int → Int
  | [] => 0
  | x :: r => x * x + sqSum r

/-- Colour triplets weighted by SU(2) dimension (2 T(3) = 1). -/
def triplets (s : Species) : Int := if s.colour = 3 then (s.q3.length : Int) else 0

/-- Contribution to 2N. -/
def n2 (s : Species) : Int := s.axial * triplets s

/-- Contribution to 18 E: 18 d_c sum Q^2 = 2 d_c sum (3 Q)^2. -/
def e18 (s : Species) : Int := s.axial * (2 * s.colour * sqSum s.q3)

def twoN : List Species → Int
  | [] => 0
  | s :: r => n2 s + twoN r

def eighteenE : List Species → Int
  | [] => 0
  | s :: r => e18 s + eighteenE r

/-- Q = (3, 2, 1/6): components 3Q = 2, -1.  D = (3, 1, -1/3): 3Q = -1. -/
def vlQ (q : Int) : Species := ⟨q, 3, [2, -1]⟩
def vlD (q : Int) : Species := ⟨q, 3, [-1]⟩
def smU (q : Int) : Species := ⟨q, 3, [2]⟩
def smDn (q : Int) : Species := ⟨q, 3, [-1]⟩
def smE (q : Int) : Species := ⟨q, 1, [-3]⟩

/-- Three SM generations with axial charges (up, down, charged lepton). -/
def gen3 (xu xd xe : Int) : List Species :=
  [smU xu, smDn xd, smE xe, smU xu, smDn xd, smE xe, smU xu, smDn xd, smE xe]

def rowA : List Species := [vlD 1]
def rowE : List Species := [vlQ 1, vlD (-1)]
def rowB : List Species := [vlD 1, vlD 1]
def rowC : List Species := [vlQ 1]
def rowD : List Species := [vlQ 1, vlQ 1, vlD 1, vlD 1]
/-- DFSZ with PQ(H_u) = x_u, PQ(H_d) = x_d, x_d - x_u = 2 (rows F, G) or 1 (row H):
    axial(u) = -x_u, axial(d) = x_d, axial(e) = x_d (type I) or x_u (type II). -/
def rowF : List Species := gen3 1 1 1
def rowG : List Species := gen3 1 1 (-1)
def rowH : List Species := gen3 0 1 1

theorem rowA_ksvz_1D_left_twoN_1_E_1third_EoverN_2thirds :
    twoN rowA = 1 ∧ eighteenE rowA = 6 ∧ eighteenE rowA * 3 = 2 * (9 * twoN rowA) := by decide

theorem rowE_ksvz_Q1_minus_D1_twoN_1_E_4thirds_EoverN_8thirds :
    twoN rowE = 1 ∧ eighteenE rowE = 24 ∧ eighteenE rowE * 3 = 8 * (9 * twoN rowE) := by decide

theorem rowB_ksvz_2D_twoN_2_E_2thirds_EoverN_2thirds :
    twoN rowB = 2 ∧ eighteenE rowB = 12 ∧ eighteenE rowB * 3 = 2 * (9 * twoN rowB) := by decide

theorem rowC_ksvz_1Q_twoN_2_E_5thirds_EoverN_5thirds :
    twoN rowC = 2 ∧ eighteenE rowC = 30 ∧ eighteenE rowC * 3 = 5 * (9 * twoN rowC) := by decide

theorem rowD_ksvz_all_twoN_6_E_4_EoverN_4thirds :
    twoN rowD = 6 ∧ eighteenE rowD = 72 ∧ eighteenE rowD * 3 = 4 * (9 * twoN rowD) := by decide

theorem rowF_dfsz_I_twoN_6_E_8_EoverN_8thirds :
    twoN rowF = 6 ∧ eighteenE rowF = 144 ∧ eighteenE rowF * 3 = 8 * (9 * twoN rowF) := by decide

theorem rowG_dfsz_II_twoN_6_E_2_EoverN_2thirds :
    twoN rowG = 6 ∧ eighteenE rowG = 36 ∧ eighteenE rowG * 3 = 2 * (9 * twoN rowG) := by decide

theorem rowH_dfsz_cubic_twoN_3_E_4_EoverN_8thirds :
    twoN rowH = 3 ∧ eighteenE rowH = 72 ∧ eighteenE rowH * 3 = 8 * (9 * twoN rowH) := by decide

theorem ndw_exactly_one_for_w48_viable_rows_A_and_E :
    (twoN rowA).natAbs = 1 ∧ (twoN rowE).natAbs = 1 := by decide

theorem ndw_above_one_for_rows_B_C_D_F_G_H :
    1 < (twoN rowB).natAbs ∧ 1 < (twoN rowC).natAbs ∧ 1 < (twoN rowD).natAbs ∧
    1 < (twoN rowF).natAbs ∧ 1 < (twoN rowG).natAbs ∧ 1 < (twoN rowH).natAbs := by decide

/-- Dirac PQ charges (q_L, q_R) of Q1 and D1; every other field is PQ-neutral. -/
structure Chir where
  qQL : Int
  qQR : Int
  qDL : Int
  qDR : Int

/-- Weyl PQ sums (X = X_L, Xc = conjugate of X_R, Hc = H*). -/
def opDYuk (c : Chir) : Int := 0 + (-c.qDR) + 0        -- q D1c Hc  = (qbar_L H D1_R)^dag
def opQdYuk (c : Chir) : Int := c.qQL + 0 + 0          -- Q1 dc Hc  = (Q1bar_L H d_R)^dag
def opQuYuk (c : Chir) : Int := c.qQL + 0 + 0          -- Q1 uc H   = (Q1bar_L Htilde u_R)^dag
def opQMix (c : Chir) : Int := 0 + (-c.qQR)            -- q Q1c     = (qbar_L Q1_R)^dag
def opQMass (c : Chir) (s : Int) : Int := c.qQL + (-c.qQR) + s   -- Q1 Q1c Phi^s
def opDMass (c : Chir) (s : Int) : Int := c.qDL + (-c.qDR) + s   -- D1 D1c Phi^s

def chirA : Chir := ⟨0, 0, 1, 0⟩
def chirE : Chir := ⟨1, 0, -1, 0⟩
def chirEalt : Chir := ⟨0, -1, -1, 0⟩

theorem rowA_w48_width_ops_and_phi_mass_pq_invariant :
    opDYuk chirA = 0 ∧ opQdYuk chirA = 0 ∧ opQuYuk chirA = 0 ∧ opDMass chirA (-1) = 0 ∧
    twoN [vlD (chirA.qDL - chirA.qDR)] = twoN rowA := by decide

theorem rowE_w48_chirality_forbids_Q1_width_yukawas :
    opQdYuk chirE = 1 ∧ opQuYuk chirE = 1 := by decide

theorem rowE_w48_chirality_Q1_mixing_D1_yukawa_and_phi_masses_allowed :
    opQMix chirE = 0 ∧ opDYuk chirE = 0 ∧ opQMass chirE (-1) = 0 ∧ opDMass chirE 1 = 0 := by decide

theorem rowE_alternative_splitting_same_anomaly_allows_all_w48_ops :
    twoN [vlQ (chirEalt.qQL - chirEalt.qQR), vlD (chirEalt.qDL - chirEalt.qDR)] = twoN rowE ∧
    eighteenE [vlQ (chirEalt.qQL - chirEalt.qQR), vlD (chirEalt.qDL - chirEalt.qDR)] = eighteenE rowE ∧
    opQdYuk chirEalt = 0 ∧ opQuYuk chirEalt = 0 ∧ opDYuk chirEalt = 0 ∧
    opQMass chirEalt (-1) = 0 ∧ opDMass chirEalt 1 = 0 := by decide

/-- 3B equals SU(3) triality for every fermion here (q, Q, D: +1; uc, dc, Qc, Dc: -1; leptons 0);
    scalars are colourless with B = 0.  A colour-singlet bilinear has total triality 0 mod 3. -/
def trialities : List Int := [-1, 0, 1]

theorem colour_singlet_bilinear_conserves_baryon_number :
    ∀ a, a ∈ trialities → ∀ b, b ∈ trialities → (a + b) % 3 = 0 → a + b = 0 := by decide

/-- lambda_HS^2 v_S^2 = 2 Delta lambda_H M_S^2 given lambda_HS^2 = 4 lambda_S Delta lambda_H and
    2 lambda_S v_S^2 = M_S^2; dividing by 8 pi M_S gives Gamma_S = Delta lambda_H M_S / (4 pi). -/
theorem gammaS_independent_of_lambdaS (lS dl MS lHS2 v2 : Int)
    (h1 : lHS2 = 4 * lS * dl) (h2 : 2 * lS * v2 = MS * MS) :
    lHS2 * v2 = 2 * dl * (MS * MS) := by
  subst h1
  rw [← h2]
  grind

/-- A9 arithmetic at lambda_S = 5e-7 (Delta lambda_H = 1/20, M_S = 1e7 GeV, g_* = 427/4).
    T_c^4 < T_reh^4  iff  16 pi^4 g_* M_S^2 < 360 Delta lambda_H^2 M_P^2 P^2, P = lambda_HS/6 + lambda_S/4.
    Bounds used: pi < 22/7, M_P > 2.4e18 GeV, P > lambda_HS / 6 > 316e-6 / 6 (316^2 <= 1e5, i.e.
    (316e-6)^2 <= lambda_HS^2 = 1e-7).  Cleared denominators (7^4 * 4 on the left, 400 * 36 * 10^12 on the right). -/
theorem tc_below_treh_at_corridor_benchmark :
    316 * 316 ≤ 100000 ∧
    16 * 22 ^ 4 * 427 * 10 ^ 14 * (400 * 36 * 10 ^ 12) <
      360 * (24 * 24 * 10 ^ 34) * (316 * 316) * (7 ^ 4 * 4) := by decide

end PQSelection
