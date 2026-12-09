/-
W49-XCOSMO Probe P3a: exact Str(M^0) = n_B - n_F staircases of the W48 Pillar M3 rung tables
(variant w48_content, transcribed from W48 pillar_m3.py:166-311) and of the dof-complete recount
(PQ field Phi_a as a complex scalar: massless axion at every rung, saxion at sqrt(2 lambda_a) f_a),
the species identity W = n_s + 3 n_Weyl + 144, and the integer form of the two-loop QCD
vacuum-energy log cancellation used by W48 pillar_m3.py:84-115.
Pure Init: no imports. Scope: integer bookkeeping only; no statement about full 4D
quantum-gravity consistency.
-/

/-- Rung deltas (delta n_B, delta n_F), applied cumulatively from the starting counts. -/
def staircase : Int → Int → List (Int × Int) → List Int
  | _, _, [] => []
  | b, f, (db, df) :: rest => (b + db - (f + df)) :: staircase (b + db) (f + df) rest

def sumFst : List (Int × Int) → Int
  | [] => 0
  | (a, _) :: rest => a + sumFst rest

def sumSnd : List (Int × Int) → Int
  | [] => 0
  | (_, c) :: rest => c + sumSnd rest

def uvB (b0 : Int) (ds : List (Int × Int)) : Int := b0 + sumFst ds
def uvF (f0 : Int) (ds : List (Int × Int)) : Int := f0 + sumSnd ds
def uvStr (b0 f0 : Int) (ds : List (Int × Int)) : Int := uvB b0 ds - uvF f0 ds
/-- W = n_s + 3 n_Weyl + 144 with n_s = n_B - 24 and n_Weyl = n_F / 2. -/
def speciesW (b0 f0 : Int) (ds : List (Int × Int)) : Int := (uvB b0 ds - 24) + 3 * (uvF f0 ds / 2) + 144

/-- W48 C1a_N1 rungs: QCD, EW, S, 2(Q+D), axion + Phi_1 (1 + 4), Phi_2. Start (28, 96). -/
def n1W48 : List (Int × Int) := [(0, 0), (0, 0), (1, 0), (0, 72), (5, 0), (4, 0)]
/-- W48 C1a_N2 rungs: QCD, EW, S, 2(Q+D), N_1, sigma, N_2, axion, N_3. Start (28, 90). -/
def n2W48 : List (Int × Int) := [(0, 0), (0, 0), (1, 0), (0, 72), (0, 2), (2, 0), (0, 2), (1, 0), (0, 2)]
/-- dof-complete C1a_N1: QCD, EW, S, 2(Q+D), saxion, Phi_1, Phi_2. Start (29, 96): axion at every rung. -/
def n1Dof : List (Int × Int) := [(0, 0), (0, 0), (1, 0), (0, 72), (1, 0), (4, 0), (4, 0)]
/-- dof-complete C1a_N2 at the dark-matter f_a: saxion (6.28e10 GeV) below N_1. Start (29, 90). -/
def n2Dof : List (Int × Int) := [(0, 0), (0, 0), (1, 0), (0, 72), (1, 0), (0, 2), (2, 0), (0, 2), (0, 2)]
/-- dof-complete C1a_N2 at f_a = 1e12 GeV: saxion (2.83e11 GeV) between N_1 and sigma. -/
def n2DofRef : List (Int × Int) := [(0, 0), (0, 0), (1, 0), (0, 72), (0, 2), (1, 0), (2, 0), (0, 2), (0, 2)]

theorem stair_n1_w48 : staircase 28 96 n1W48 = [-68, -68, -67, -139, -134, -130] := by decide
theorem stair_n2_w48 : staircase 28 90 n2W48 = [-62, -62, -61, -133, -135, -133, -135, -134, -136] := by decide
theorem stair_n1_dof : staircase 29 96 n1Dof = [-67, -67, -66, -138, -137, -133, -129] := by decide
theorem stair_n2_dof : staircase 29 90 n2Dof = [-61, -61, -60, -132, -131, -133, -131, -133, -135] := by decide
theorem stair_n2_dof_ref : staircase 29 90 n2DofRef = [-61, -61, -60, -132, -134, -133, -131, -133, -135] := by decide

theorem uv_n1_w48 : uvStr 28 96 n1W48 = -130 := by decide
theorem uv_n2_w48 : uvStr 28 90 n2W48 = -136 := by decide
theorem uv_n1_dof : uvStr 29 96 n1Dof = -129 := by decide
theorem uv_n2_dof : uvStr 29 90 n2Dof = -135 := by decide
theorem uv_n2_dof_ref : uvStr 29 90 n2DofRef = -135 := by decide

theorem species_n1_w48 : uvF 96 n1W48 = 2 * 84 ∧ speciesW 28 96 n1W48 = 410 := by decide
theorem species_n2_w48 : uvF 90 n2W48 = 2 * 84 ∧ speciesW 28 90 n2W48 = 404 := by decide
theorem species_n1_dof : uvF 96 n1Dof = 2 * 84 ∧ speciesW 29 96 n1Dof = 411 := by decide
theorem species_n2_dof : uvF 90 n2Dof = 2 * 84 ∧ speciesW 29 90 n2Dof = 405 := by decide

/-- Counting the PQ field as a complex scalar raises W by exactly one in both architectures. -/
theorem species_pq_shift :
    speciesW 29 96 n1Dof - speciesW 28 96 n1W48 = 1 ∧ speciesW 29 90 n2Dof - speciesW 28 90 n2W48 = 1 := by decide

/-- No rung of any staircase reaches Str(M^0) = 0; every rung is at most -60. -/
theorem no_rung_reaches_zero :
    ([staircase 28 96 n1W48, staircase 28 90 n2W48, staircase 29 96 n1Dof, staircase 29 90 n2Dof,
      staircase 29 90 n2DofRef].all fun s => s.all fun x => decide (x ≤ -60)) = true := by decide

/-- Two-loop QCD vacuum energy (units g^2 m^4 / (16 pi^2)^2, per Dirac triplet):
(m dV1/dm)(mu dm/dmu)/m = -8 (12 - 12 L) and mu dV2/dmu = -2 (8 (-8) + 2 (8 * 3) L); the sum is the
L-independent constant 32. -/
theorem qcd_rg_log_cancel (L : Int) : -8 * (12 - 12 * L) + -2 * (8 * -8 + 2 * (8 * 3) * L) = 32 := by
  omega

/-- The L^2 coefficient a2 of V2 is forced by the log cancellation: 96 = 32 a2. -/
theorem qcd_a2_forced (a2 : Int) (h : 96 - 32 * a2 = 0) : a2 = 3 := by
  omega

/-- The beta constant depends on the L coefficient a1: B = -96 - 16 a1, so a1 = -8 gives 32. -/
theorem qcd_beta_from_a1 (a1 : Int) (h : -96 - 16 * a1 = 32) : a1 = -8 := by
  omega
