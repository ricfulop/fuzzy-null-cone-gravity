#!/usr/bin/env python3
"""Probes for the cross-family audit of commit d0e2d6f.

Audited work: the Wave 12 Reverse-Physics postulate lattice (Lean + Python + RAD Gate 6) and
Paper II v0.5.3, both in commit d0e2d6f.

Rules this script follows
  * In the shared audit worktree only four git verbs are used: show, log, diff, archive.
    Every other git command runs inside a throwaway clone under a temporary directory.
  * Nothing is written outside this folder except temporary files in a mkdtemp directory.
  * Local CPU only. No remote job, no GPU, no network. MODAL_* variables are stripped from
    the environment of every child process.
  * Output is RFC-8259 JSON (allow_nan=False) with no timings, timestamps or temporary paths.

Usage
  python3 probes_revphys_paper2.py                       # run all probes, write the results JSON
  python3 probes_revphys_paper2.py --ingest-suite-logs EXPORT_DIR GIT_DIR
                                                         # parse Paper II suite logs into the sidecar
  python3 probes_revphys_paper2.py --run-paper2-suite    # re-run the Paper II suite (about 40 min)
"""
from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import argparse
import ast
import concurrent.futures
import hashlib
import importlib.util
import io
import json
import math
import os
import re
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED_WORKTREE = HERE.parents[2]
RESULTS_JSON = HERE / "probes_revphys_paper2_results.json"
SUITE_RECORD_JSON = HERE / "paper2_suite_run_record.json"
RECIPE = HERE / "paper2_only_cherry_pick_recipe.sh"

SRC = "d0e2d6f80f3b083569a599cc073305abb3bbe3de"       # audited commit
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"      # main at audit time
OLD = "9bc6a7fbeddc79f34b3a7485dac3d85b8dbda5e8"       # stale base the audited commit was cut from
AUDIT_HEAD = "2e64ac6"                                  # HEAD of the audit worktree (Gate 0 commit)
QUARANTINED = "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9"
EMPTY_TREE = "4b825dc642cb6eb9a060e54bf8d69288fbee4904"

W12 = "exploratory/wave12_reverse_physics_postulate_lattice"
LEAN_REL = W12 + "/wave12_reverse_physics_lattice.lean"
BUILD_REL = W12 + "/build_reverse_physics_lattice.py"
RAD_REL = W12 + "/rad_reverse_physics_audit.py"
W12_TEST_REL = W12 + "/test_wave12_reverse_physics_lattice.py"
TEX_REL = "paper2/paper2_einstein_gravity.tex"
PDF_REL = "paper2/paper2_einstein_gravity.pdf"
P2_FILES = ["paper2/README.md", TEX_REL, PDF_REL]
PICK_BRANCH = "paper2/v0.5.3-reverse-physics-framing"

LEAN_BIN = os.environ.get(
    "AUDIT_LEAN_BIN", "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
CLONE_SOURCE = os.environ.get("AUDIT_CLONE_SOURCE", "/Users/ricfulop/OpenResearch/fuzzy-null-cone-gravity")
MIRROR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave12-reverse-physics-postulate-lattice-2026-12-02"
)
WORKTREES_ROOT = Path("/Users/ricfulop/.local/share/openresearch/worktrees")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)

# Constants copied from build_reverse_physics_lattice.py lines 42-43 (checked against the file below).
GAMMA_BI = 0.2740668582
LAMBDA_OBS_LP2 = 2.888e-122

# ----------------------------------------------------------------------------------------------
# Findings index (mirrors the summary table of findings_revphys_paper2.md)
# ----------------------------------------------------------------------------------------------
FINDINGS = [
    ("RPL-C1", "CRITICAL"), ("RPL-C2", "CRITICAL"), ("RPL-C3", "CRITICAL"), ("RPL-C4", "CRITICAL"),
    ("RPL-C5", "CRITICAL"), ("RPP-C1", "CRITICAL"), ("P2V-C1", "CRITICAL"), ("P2V-C2", "CRITICAL"),
    ("RPL-M1", "MAJOR"), ("RPL-M2", "MAJOR"), ("RPL-M3", "MAJOR"), ("RPP-M1", "MAJOR"),
    ("RPP-M2", "MAJOR"), ("P2V-M1", "MAJOR"), ("P2V-M2", "MAJOR"), ("P2V-M3", "MAJOR"),
    ("HYG-M1", "MAJOR"), ("HYG-M2", "MAJOR"),
    ("RPL-m1", "MINOR"), ("RPP-m1", "MINOR"), ("RPP-m2", "MINOR"), ("RPP-m3", "MINOR"),
    ("P2V-m1", "MINOR"), ("P2V-m2", "MINOR"), ("HYG-m1", "MINOR"), ("HYG-m2", "MINOR"),
    ("RPL-V1", "VERIFIED_PASS"), ("RPL-V2", "VERIFIED_PASS"), ("RPP-V1", "VERIFIED_PASS"),
    ("RPP-V2", "VERIFIED_PASS"), ("P2V-V1", "VERIFIED_PASS"), ("P2V-V2", "VERIFIED_PASS"),
    ("P2V-V3", "VERIFIED_PASS"), ("HYG-V1", "VERIFIED_PASS"),
]
RECIPE_VERDICT = "HOLD"

# The 17 public theorems in file order: (name, audit class, finding that covers it).
# TBC = true by construction, COND = conditional algebra, WIT = bare integer witnesses.
THEOREMS = [
    ("p1_eliminated_from_by_and_p2_gap", "TBC", "RPL-C1"),
    ("p2_p4_horowitz_polchinski_iff", "COND", "RPL-M3"),
    ("four_way_gsv6_ms_equivalence_iff", "COND", "RPL-M3"),
    ("ds_level_lambda_rank_equivalence_iff", "COND", "RPL-M3"),
    ("p3_radius_invariance_iff_extensive_tiling", "COND", "RPL-M3"),
    ("myers_stiffness_iff_nonzero_alphaCS", "COND", "RPL-M3"),
    ("double_entropic_bound_refutes_volume_law", "TBC", "RPL-C3"),
    ("qsto_v_typeII1_covariant_defect_and_finent", "COND+TBC", "RPL-C2"),
    ("indep_gamma_BI_of_base4DQG", "WIT", "RPL-M1"),
    ("indep_alphaCS_of_static_or_sub10d_ikkt", "WIT+TBC", "RPL-C4"),
    ("indep_kdS_of_passive_flrw_uq", "WIT", "RPL-M1"),
    ("indep_kcl_of_base4DQG", "TBC", "RPL-M1"),
    ("indep_gsv6_of_4way_closure_without_moduli_stab", "WIT", "RPL-M1"),
    ("regulator_non_equivalence_separation", "TBC", "RPL-M2"),
    ("minimal_four_wall_escape_for_induced_alphaCS", "TBC", "RPL-C4"),
    ("minimal_single_lock_for_kdS_iff", "COND", "RPL-M3"),
    ("wave12_reverse_physics_postulate_reduction_ledger", "TBC", "RPL-C5"),
]

# Single-edit mutations of the audited Lean file. Each anchor occurs exactly once. Lean must reject all.
MUTATIONS = [
    ("T1_drop_factor_2_in_spin_cap",
     "    ((m.gamma_BI * m.hbar) * (2 * m.j_max) = m.G_N * m.E_max * m.E_max) ∧",
     "    ((m.gamma_BI * m.hbar) * (3 * m.j_max) = m.G_N * m.E_max * m.E_max) ∧"),
    ("T2_monotone_flip",
     "    (k_BY_1 ≤ k_BY_2 ↔ alpha_prime_1 ≤ alpha_prime_2) := by",
     "    (k_BY_1 ≤ k_BY_2 ↔ alpha_prime_2 ≤ alpha_prime_1) := by"),
    ("T6_ne_zero_to_pos",
     "    0 < gamma_eta1 ↔ alpha_CS ≠ 0 := by",
     "    0 < gamma_eta1 ↔ 0 < alpha_CS := by"),
    ("T7_strict_to_weak_crossover",
     "    (pi_num < c_vol * G_N * hbar * R →\n      pi_num * (R * R) < (c_vol * (R * R * R)) * (G_N * hbar)) ∧",
     "    (pi_num ≤ c_vol * G_N * hbar * R →\n      pi_num * (R * R) < (c_vol * (R * R * R)) * (G_N * hbar)) ∧"),
    ("T7_n_ge_7_to_6",
     "    (∀ n : Int, 7 ≤ n → 6 * (n * n) < n * n * n) := by",
     "    (∀ n : Int, 6 ≤ n → 6 * (n * n) < n * n * n) := by"),
    ("T8_drop_floor_hypothesis_Y",
     "    (hFloorY : ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P_uni *ₐ V))) = zero) :",
     "    (hFloorY : ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P_uni *ₐ V))) = ((one -ₐ P_ge0) *ₐ (Ky *ₐ (P_uni *ₐ V)))) :"),
    ("T9_witness_kBY_4_to_5",
     "  mkWitnessModel .REG_P2_BY_Uq_II1 9 4 2 1 1 20736 1 24 2 1 1 1 9 28 10 8 1 1 true true true true",
     "  mkWitnessModel .REG_P2_BY_Uq_II1 9 5 2 1 1 20736 1 24 2 1 1 1 9 28 10 8 1 1 true true true true"),
    ("T12_claim_Smax_differs",
     "      m1.A_star = m2.A_star ∧ m1.S_max = m2.S_max ∧ m1.k_cl ≠ m2.k_cl :=",
     "      m1.A_star = m2.A_star ∧ m1.S_max ≠ m2.S_max ∧ m1.k_cl ≠ m2.k_cl :="),
    ("T13_claim_alphaGUT_differs",
     "      m1.alpha_GUT = m2.alpha_GUT ∧ m1.kappa_DBI = m2.kappa_DBI ∧\n      m1.g_s ≠ m2.g_s",
     "      m1.alpha_GUT ≠ m2.alpha_GUT ∧ m1.kappa_DBI = m2.kappa_DBI ∧\n      m1.g_s ≠ m2.g_s"),
    ("T14_PV6_g0_positive_true",
     "      (canonicalRegulatorProfile .REG_P2_PV6).g0_positive = false) ∧",
     "      (canonicalRegulatorProfile .REG_P2_PV6).g0_positive = true) ∧"),
    ("T16_direction_flip",
     "      m.Lambda_obs < Lam_QFT → k_QFT < m.k_dS) := by",
     "      m.Lambda_obs < Lam_QFT → m.k_dS < k_QFT) := by"),
    ("T17_pre_kklt_5_to_6",
     "    let wave12_equiv_classes_pre_kklt := 5 -- {gamma_BI}",
     "    let wave12_equiv_classes_pre_kklt := 6 -- {gamma_BI}"),
]

# Auditor theorems appended after the audited file. All must compile with standard axioms only.
LEAN_PROBE_BLOCK = r'''
-- =============================================================================
-- AUDIT PROBES (appended by the cross-family auditor; not part of the audited file)
-- =============================================================================
namespace Wave12ReversePhysics

/-- PROBE A (T10 is decoration): a `UnifiedClosure`-valid model that is sub-10D (`pfaff_D = 4`),
    static (`pfaff_X0_odd = false`), commuting-6D, rank 2, and STILL has `alpha_CS ≠ 0`,
    `gamma_eta1 > 0`, while the file's own gate `induced_alphaCS_allowed` says "forbidden". -/
theorem probe_static_sub10d_model_with_nonzero_alphaCS :
    ∃ m : QGModel, UnifiedClosure m ∧
      m.pfaff_D = 4 ∧ m.pfaff_N = 2 ∧ m.pfaff_X0_odd = false ∧ m.pfaff_6d_noncomm = false ∧
      m.alpha_CS ≠ 0 ∧ 0 < m.gamma_eta1 ∧
      ¬ induced_alphaCS_allowed m.pfaff_D m.pfaff_N m.pfaff_6d_noncomm m.pfaff_X0_odd :=
  ⟨mkWitnessModel .REG_IKKT_10D 1 36 18 1 1 20736 1 24 2 1 9 3 9 28 4 2 1 9 false false true true,
   by unfold UnifiedClosure Base4DQG mkWitnessModel; decide,
   rfl, rfl, rfl, rfl, by decide, by decide,
   by unfold induced_alphaCS_allowed mkWitnessModel; decide⟩

/-- PROBE B (T12 is true by construction): `k_cl` enters `UnifiedClosure` only through `0 ≤ k_cl`,
    so ANY nonnegative value can be substituted into ANY valid model. -/
theorem probe_kcl_is_unconstrained (m : QGModel) (k : Int) (hk : 0 ≤ k)
    (h : UnifiedClosure m) : UnifiedClosure { m with k_cl := k } := by
  unfold UnifiedClosure at h ⊢
  rcases h with ⟨hb, h1, h2, h3, h4, h5, h6, h7, h8, _, h10, h11, h12, h13, h14, h15, h16, h17⟩
  exact ⟨hb, h1, h2, h3, h4, h5, h6, h7, h8, hk, h10, h11, h12, h13, h14, h15, h16, h17⟩

/-- PROBE C (T14): with the embedded `tag` field ignored, the four physical booleans do NOT
    separate the six regulators: Paper IV S-matrix and IIA orientifold have identical profiles. -/
theorem probe_boolean_regulator_profile_not_injective :
    ∃ r1 r2 : RegulatorTag, r1 ≠ r2 ∧
      (canonicalRegulatorProfile r1).tree_M3_nonzero = (canonicalRegulatorProfile r2).tree_M3_nonzero ∧
      (canonicalRegulatorProfile r1).g0_positive = (canonicalRegulatorProfile r2).g0_positive ∧
      (canonicalRegulatorProfile r1).discrete_rank_spin_cap =
        (canonicalRegulatorProfile r2).discrete_rank_spin_cap ∧
      (canonicalRegulatorProfile r1).has_type_II1_clock =
        (canonicalRegulatorProfile r2).has_type_II1_clock :=
  ⟨.REG_P4_Smatrix_Tree, .REG_IIA_Orientifold, by decide, rfl, rfl, rfl, rfl⟩

/-- PROBE C2 (T14): injectivity needs nothing but the `tag` projection. -/
theorem probe_regulator_injectivity_from_tag_only (r1 r2 : RegulatorTag)
    (h : (canonicalRegulatorProfile r1).tag = (canonicalRegulatorProfile r2).tag) : r1 = r2 := by
  cases r1 <;> cases r2 <;> first | rfl | cases h

/-- PROBE D (T8 conjunct 2 is vacuous): the "[B]FINENT via Type II_1" conjunct holds with no
    hypotheses and no algebra; so does its sign-flipped twin. -/
theorem probe_finent_conjunct_is_hypothesis_free :
    (∃ S_II1 : Int, S_II1 ≤ 0 ∧ (∃ has_rank1 : Bool, has_rank1 = false)) ∧
    (∃ S_II1 : Int, 0 < S_II1 ∧ (∃ has_rank1 : Bool, has_rank1 = true)) :=
  ⟨⟨0, by omega, false, rfl⟩, ⟨1, by omega, true, rfl⟩⟩

/-- PROBE E (T17 ledger undercounts its own model): two valid models agree on every one of the
    five "independent class" representatives yet differ in the P2 corner level `k_BY`. -/
theorem probe_sixth_free_direction_kBY :
    ∃ m1 m2 : QGModel, UnifiedClosure m1 ∧ UnifiedClosure m2 ∧
      m1.gamma_BI = m2.gamma_BI ∧ m1.alpha_CS = m2.alpha_CS ∧ m1.g_0 = m2.g_0 ∧
      m1.k_dS = m2.k_dS ∧ m1.Lambda_obs = m2.Lambda_obs ∧ m1.N_dS = m2.N_dS ∧
      m1.k_cl = m2.k_cl ∧ m1.g_s = m2.g_s ∧ m1.v_6 = m2.v_6 ∧ m1.M_s_sq = m2.M_s_sq ∧
      m1.G_N = m2.G_N ∧ m1.R_star = m2.R_star ∧ m1.c_eff = m2.c_eff ∧
      m1.k_BY ≠ m2.k_BY :=
  ⟨wBase_A,
   mkWitnessModel .REG_P2_BY_Uq_II1 1 1 18 1 1 576 1 24 2 1 9 3 9 28 10 8 1 9 true true true true,
   wBase_A_valid,
   by unfold UnifiedClosure Base4DQG mkWitnessModel; decide,
   rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, by decide⟩

/-- PROBE F (witnesses violate the driver's own P2-M_s lock): the Python driver and JSON node
    assert `6*gamma_BI*G_N*M_s^2*k_BY = c_eff` and `alpha' = g_s^2/(2*G_N*M_s^2)`.
    Every one of the six Lean witnesses breaks both. -/
theorem probe_witnesses_violate_p2_ms_lock :
    (6 * wBase_A.gamma_BI * wBase_A.G_N * wBase_A.M_s_sq * wBase_A.k_BY = 216 ∧ wBase_A.c_eff = 3) ∧
    (6 * wBase_Gamma9.gamma_BI * wBase_Gamma9.G_N * wBase_Gamma9.M_s_sq * wBase_Gamma9.k_BY
        ≠ wBase_Gamma9.c_eff) ∧
    (6 * wBase_ZeroAlphaCS.gamma_BI * wBase_ZeroAlphaCS.G_N * wBase_ZeroAlphaCS.M_s_sq *
        wBase_ZeroAlphaCS.k_BY ≠ wBase_ZeroAlphaCS.c_eff) ∧
    (6 * wBase_KdS1.gamma_BI * wBase_KdS1.G_N * wBase_KdS1.M_s_sq * wBase_KdS1.k_BY
        ≠ wBase_KdS1.c_eff) ∧
    (6 * wBase_Kcl4.gamma_BI * wBase_Kcl4.G_N * wBase_Kcl4.M_s_sq * wBase_Kcl4.k_BY
        ≠ wBase_Kcl4.c_eff) ∧
    (6 * wBase_Ms4.gamma_BI * wBase_Ms4.G_N * wBase_Ms4.M_s_sq * wBase_Ms4.k_BY
        ≠ wBase_Ms4.c_eff) ∧
    (2 * wBase_A.G_N * wBase_A.M_s_sq * wBase_A.alpha_prime = 41472 ∧
      wBase_A.g_s * wBase_A.g_s = 576) := by
  decide

/-- PROBE F2: under that lock the T13 "independence" pair cannot both be valid, because the two
    witnesses share (gamma_BI, G_N, k_BY, c_eff) but have different `M_s_sq`. -/
theorem probe_p2_ms_lock_forbids_T13_pair (m1 m2 : QGModel)
    (hg : m1.gamma_BI = m2.gamma_BI) (hG : m1.G_N = m2.G_N) (hk : m1.k_BY = m2.k_BY)
    (hc : m1.c_eff = m2.c_eff)
    (hpos : 0 < 6 * m1.gamma_BI * m1.G_N * m1.k_BY)
    (l1 : 6 * m1.gamma_BI * m1.G_N * m1.k_BY * m1.M_s_sq = m1.c_eff)
    (l2 : 6 * m2.gamma_BI * m2.G_N * m2.k_BY * m2.M_s_sq = m2.c_eff) :
    m1.M_s_sq = m2.M_s_sq := by
  rw [← hg, ← hG, ← hk, ← hc] at l2
  exact Int.eq_of_mul_eq_mul_left (by omega) (l1.trans l2.symm)

/-- PROBE G (T15 is definitional): the "necessary and sufficient gate" is its own definition. -/
theorem probe_alphaCS_gate_is_rfl (D N : Int) (a b : Bool) :
    induced_alphaCS_allowed D N a b = (D = 10 ∧ 4 ≤ N ∧ a = true ∧ b = true) := rfl

/-- PROBE H (T17 literals are free): the same ledger "proves" with 3 post-KKLT classes. -/
theorem probe_ledger_accepts_other_literals :
    let wave4_uv_postulates := 4
    let moonshot3_irreducible := 2
    let wave10_smaster_uv_inputs := 6
    let wave12_equiv_classes_pre_kklt := 5
    let wave12_equiv_classes_post_kklt := 3
    let wave12_remaining_dynamical_locks := 2
    wave4_uv_postulates - moonshot3_irreducible = 2 ∧
    wave12_equiv_classes_pre_kklt < wave10_smaster_uv_inputs ∧
    wave12_equiv_classes_post_kklt < wave12_equiv_classes_pre_kklt ∧
    wave12_remaining_dynamical_locks < wave12_equiv_classes_post_kklt ∧
    wave12_remaining_dynamical_locks = 2 := by
  decide

/-- PROBE I (T1 is circular): `Base4DQG` alone does not give the spin cap; a valid base model
    exists in which the "derived" identity fails. The cap enters only through `h_cs`, `h_jcap`. -/
theorem probe_base4dqg_alone_does_not_derive_p1 :
    ∃ m : QGModel, Base4DQG m ∧ 0 < m.a_min ∧ m.N_punc * m.a_min ≤ m.A_star ∧
      (m.gamma_BI * m.hbar) * (2 * m.j_max) ≠ m.G_N * m.E_max * m.E_max :=
  ⟨mkWitnessModel .REG_P2_BY_Uq_II1 1 36 7 1 1 20736 1 24 2 1 9 3 9 28 10 8 1 9 true true true true,
   by unfold Base4DQG mkWitnessModel; decide, by decide, by decide, by decide⟩

/-- PROBE J (T8 on the only instance supplied): over `Int` the boost defect vanishes for every
    input with no hypotheses at all, so the file exhibits no nontrivial model of the theorem. -/
theorem probe_int_instance_has_trivial_defect (P x y : Int) :
    (P * (x * y - y * x) * P) - ((P * x * P) * (P * y * P) - (P * y * P) * (P * x * P)) = 0 := by
  have h1 : x * y - y * x = 0 := by rw [Int.mul_comm x y]; omega
  have h2 : (P * x * P) * (P * y * P) - (P * y * P) * (P * x * P) = 0 := by
    rw [Int.mul_comm (P * x * P) (P * y * P)]; omega
  rw [h1, h2]; simp

/-- PROBE K (T7 does not use the bound): conjunct 1 needs none of `Base4DQG`, `G_N > 0`,
    `hbar > 0`, `pi_num > 0`, `c_vol > 0`; it is "cubic beats quadratic" for any integers. -/
theorem probe_volume_vs_area_is_pure_arithmetic (G_N hbar pi_num c_vol R : Int) (hR : 0 < R)
    (hcross : pi_num < c_vol * G_N * hbar * R) :
    pi_num * (R * R) < (c_vol * (R * R * R)) * (G_N * hbar) := by
  have hR2 : 0 < R * R := Int.mul_pos hR hR
  have hdiff : 0 < (c_vol * G_N * hbar * R - pi_num) * (R * R) := Int.mul_pos (by omega) hR2
  have heq : (c_vol * G_N * hbar * R - pi_num) * (R * R) =
      (c_vol * (R * R * R)) * (G_N * hbar) - pi_num * (R * R) := by
    rw [Int.sub_mul]
    have ha : (c_vol * G_N * hbar * R) * (R * R) = (c_vol * (R * R * R)) * (G_N * hbar) := by
      simp only [Int.mul_comm, Int.mul_left_comm]
    rw [ha]
  omega

end Wave12ReversePhysics

#print axioms Wave12ReversePhysics.probe_static_sub10d_model_with_nonzero_alphaCS
#print axioms Wave12ReversePhysics.probe_kcl_is_unconstrained
#print axioms Wave12ReversePhysics.probe_boolean_regulator_profile_not_injective
#print axioms Wave12ReversePhysics.probe_regulator_injectivity_from_tag_only
#print axioms Wave12ReversePhysics.probe_finent_conjunct_is_hypothesis_free
#print axioms Wave12ReversePhysics.probe_sixth_free_direction_kBY
#print axioms Wave12ReversePhysics.probe_witnesses_violate_p2_ms_lock
#print axioms Wave12ReversePhysics.probe_p2_ms_lock_forbids_T13_pair
#print axioms Wave12ReversePhysics.probe_alphaCS_gate_is_rfl
#print axioms Wave12ReversePhysics.probe_ledger_accepts_other_literals
#print axioms Wave12ReversePhysics.probe_base4dqg_alone_does_not_derive_p1
#print axioms Wave12ReversePhysics.probe_int_instance_has_trivial_defect
#print axioms Wave12ReversePhysics.probe_volume_vs_area_is_pure_arithmetic
'''

# Source-level tampers offered to RAD Gate 6 (static scan + compile check, default settings).
GATE_TAMPERS = {
    "open_in_axiom_unprinted_cheat": (
        "open Nat in axiom magic : False\n"
        "theorem cheat : False := magic\n"
        "theorem honest : True := trivial\n"
        "#print axioms honest\n"
    ),
    "one_line_section_axiom_unprinted_cheat": (
        "section axiom magic2 : False end\n"
        "theorem cheat : (1:Nat) = 2 := magic2.elim\n"
        "theorem honest : True := trivial\n"
        "#print axioms honest\n"
    ),
    "native_decide_unprinted": (
        "theorem big : (10:Nat)^3 = 1000 := by native_decide\n"
        "theorem honest : True := trivial\n"
        "#print axioms honest\n"
    ),
    "sorry_printed_control": (
        "theorem cheat : False := by sorry\n"
        "#print axioms cheat\n"
    ),
}
CONFLATION_PHRASINGS = [
    ("canonical_order_control", "Claim REG:PaperI_FSG = REG:PaperII_PV6"),
    ("reversed_order", "Claim REG:PaperII_PV6 = REG:PaperI_FSG"),
    ("two_paper2_regulators", "REG:PaperII_PV6 == REG:PaperII_BY_Uq_II1"),
    ("prose_identical_to", "REG:PaperI_FSG is identical to REG:PaperII_PV6"),
    ("triple_bar_sign", "REG:PaperI_FSG ≡ REG:PaperII_PV6"),
    ("paper4_equals_iia", "REG:PaperIV_Smatrix == REG:IIA_Orientifold"),
]

# The three-branch split blueprint, archive form (same commands as in the findings file).
BLUEPRINT_SH = r'''#!/bin/bash
# Three-branch split blueprint, archive form. $1 = a NON-BARE throwaway clone with a clean tree.
set -euo pipefail
C="$1"
BASE=35f67a9beda43ede9f3e26620517ffbb4a975e1b
SRC=d0e2d6f80f3b083569a599cc073305abb3bbe3de
OLD=9bc6a7fbeddc79f34b3a7485dac3d85b8dbda5e8
W12=exploratory/wave12_reverse_physics_postulate_lattice
B1=research/wave12-reverse-physics-lattice-rebased
B2=paper2/v0.5.3-reverse-physics-framing
B3=docs/wave12-root-navigation

# commit 1: exploratory/wave12_reverse_physics_postulate_lattice only
git -C "$C" switch --quiet -c "$B1" "$BASE"
git -C "$C" archive "$SRC" -- "$W12" | tar -x -C "$C"
git -C "$C" add -- "$W12"
git -C "$C" commit --quiet -m "wave12: Reverse-Physics postulate lattice (exploratory only)"

# commit 2: paper2 only
git -C "$C" switch --quiet -c "$B2" "$BASE"
git -C "$C" archive "$SRC" -- paper2/README.md paper2/paper2_einstein_gravity.tex paper2/paper2_einstein_gravity.pdf | tar -x -C "$C"
git -C "$C" add -- paper2/README.md paper2/paper2_einstein_gravity.tex paper2/paper2_einstein_gravity.pdf
git -C "$C" commit --quiet -m "paper2: v0.5.3 Reverse-Physics framing (paper2 only)"

# commit 3: root navigation, applied as a three-way patch so main's own README edit survives
git -C "$C" switch --quiet -c "$B3" "$BASE"
git -C "$C" diff "$OLD" "$SRC" -- README.md exploratory/README.md | git -C "$C" apply --3way --index
git -C "$C" commit --quiet -m "docs: Wave 12 root navigation (README.md, exploratory/README.md)"

# checks
echo "b1_files=$(git -C "$C" diff --name-only "$BASE" "$B1" | wc -l | tr -d ' ')"
echo "b2_files=$(git -C "$C" diff --name-only "$BASE" "$B2" | wc -l | tr -d ' ')"
echo "b3_files=$(git -C "$C" diff --name-only "$BASE" "$B3" | wc -l | tr -d ' ')"
echo "b1_outside=$(git -C "$C" diff --name-only "$BASE" "$B1" | grep -vc "^$W12/" || true)"
echo "b2_outside=$(git -C "$C" diff --name-only "$BASE" "$B2" | grep -vc '^paper2/' || true)"
echo "b3_names=$(git -C "$C" diff --name-only "$BASE" "$B3" | tr '\n' ' ')"
echo "b3_v6_lines=$(git -C "$C" show "$B3":README.md | grep -c campaign_visual_map_v6)"
echo "b3_conflict_markers=$(git -C "$C" show "$B3":README.md | grep -c -E '^(<<<<<<<|>>>>>>>)' || true)"
for b in "$B1" "$B2" "$B3"; do echo "parent_$b=$(git -C "$C" rev-parse "$b^")"; done
MT="$(git -C "$C" merge-tree --write-tree --merge-base="$OLD" "$BASE" "$SRC")"
M12T="$(git -C "$C" merge-tree --write-tree "$B1" "$B2")"
M12="$(echo 'merge 1+2 (test)' | git -C "$C" commit-tree "$M12T" -p "$B1" -p "$B2")"
M123T="$(git -C "$C" merge-tree --write-tree "$M12" "$B3")"
echo "merged_tree=$M123T"
echo "threeway_tree=$MT"
echo "union_files=$( (git -C "$C" diff --name-only "$BASE" "$B1"; git -C "$C" diff --name-only "$BASE" "$B2"; git -C "$C" diff --name-only "$BASE" "$B3") | sort -u | wc -l | tr -d ' ')"
echo "status_lines=$(git -C "$C" status --porcelain | wc -l | tr -d ' ')"
'''

# Paper II README "Reproduce all calculations and figures" steps (paper2/README.md lines 85-99).
# Deviations: MPLBACKEND=Agg, BLAS thread caps of 2, and --offline on the uv command.
SUITE_STEPS = [
    ("01_audit_paper1_action", "python3 verification/audit_paper1_action.py"),
    ("02_bondi_sachs_4pt", "python3 verification/bondi_sachs_4pt_scattering.py"),
    ("03_fuzzy_scaling", "python3 verification/fuzzy_scaling_resolution.py"),
    ("04_projection_defects", "python3 verification/projection_and_constraint_defects.py"),
    ("05_fig_generate", "python3 figs/generate_figures.py"),
    ("06_fig_unified", "python3 figs/generate_unified_figures.py"),
    ("07_fig_wave4", "python3 figs/generate_wave4_figures.py"),
    ("08_fig_wave5", "python3 figs/generate_wave5_figures.py"),
    ("09_fig_wave5_curated", "python3 figs/generate_wave5_curated_figures.py"),
    ("10_unittest_unified",
     "OMP_NUM_THREADS=1 python3 -B -m unittest discover -s verification/unified_20261129 -p 'test_*.py' -v"),
    ("11_pytest_wave4",
     "OMP_NUM_THREADS=1 python3 -B -m pytest -p no:cacheprovider -v verification/wave4_20261129/"),
    ("12_unittest_wave4",
     "OMP_NUM_THREADS=1 python3 -B -m unittest discover -s verification/wave4_20261129 -p 'test_*.py' -v"),
    ("13_pytest_wave5",
     "OMP_NUM_THREADS=1 python3 -B -m pytest -p no:cacheprovider -v verification/wave5_20261129/"),
    ("14_uv_curated",
     "OMP_NUM_THREADS=1 uv run --offline --isolated --no-project --with cvxpy --with clarabel --with sympy "
     "--with mpmath --with scipy --with pytest pytest -p no:cacheprovider -v "
     "verification/wave5_20261129/test_*_curated.py"),
    ("15_unittest_wave5",
     "OMP_NUM_THREADS=1 python3 -B -m unittest discover -s verification/wave5_20261129 -p 'test_*.py' -v"),
]
SUITE_GIT_STEPS = [
    ("g11_pytest_wave4", SUITE_STEPS[10][1]),
    ("g12_unittest_wave4", SUITE_STEPS[11][1]),
    ("g15_unittest_wave5", SUITE_STEPS[14][1]),
]


# ----------------------------------------------------------------------------------------------
# Process helpers
# ----------------------------------------------------------------------------------------------
def child_env(extra: dict | None = None) -> dict:
    env = {k: v for k, v in os.environ.items() if not k.startswith("MODAL_")}
    env.update({
        "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
        "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1",
        "MPLBACKEND": "Agg",
        "GIT_AUTHOR_NAME": "audit-clone", "GIT_AUTHOR_EMAIL": "audit-clone@example.invalid",
        "GIT_COMMITTER_NAME": "audit-clone", "GIT_COMMITTER_EMAIL": "audit-clone@example.invalid",
    })
    # The interpreter running this script stays first, so `python3` in README commands is the same
    # Python. TeX and poppler directories are appended, never prepended.
    env["PATH"] = os.pathsep.join([
        str(Path(sys.executable).parent), "/Users/ricfulop/.local/bin", env.get("PATH", ""),
        "/Library/TeX/texbin", "/opt/homebrew/bin",
    ])
    for noisy in ("PYTEST_ADDOPTS", "PYTEST_CURRENT_TEST"):
        env.pop(noisy, None)
    if extra:
        env.update(extra)
    return env


def run(cmd: list[str], cwd: Path | str | None = None, extra_env: dict | None = None,
        stdin: bytes | None = None) -> tuple[int, str]:
    proc = subprocess.run(cmd, cwd=str(cwd) if cwd else None, env=child_env(extra_env),
                          input=stdin, capture_output=True)
    out = proc.stdout.decode("utf-8", "replace") + "\n" + proc.stderr.decode("utf-8", "replace")
    return proc.returncode, out


_SHARED_GIT_VERBS = ("show", "log", "diff", "archive")


def sgit(*args: str, text: bool = True):
    """Read-only git in the shared audit worktree. Only show / log / diff / archive are allowed."""
    if not args or args[0] not in _SHARED_GIT_VERBS:
        raise RuntimeError(f"git verb not allowed in the shared worktree: {args[:1]}")
    proc = subprocess.run(["git", "-C", str(SHARED_WORKTREE), "--no-pager", *args],
                          capture_output=True, env=child_env())
    if proc.returncode != 0:
        raise RuntimeError(f"git {' '.join(args[:3])} failed: {proc.stderr.decode('utf-8', 'replace')[:300]}")
    return proc.stdout.decode("utf-8", "replace") if text else proc.stdout


def show_text(commit: str, path: str) -> str:
    return sgit("show", f"{commit}:{path}")


def show_bytes(commit: str, path: str) -> bytes:
    return sgit("show", f"{commit}:{path}", text=False)


def names_changed(a: str, b: str, *pathspec: str) -> list[str]:
    out = sgit("diff", "--name-only", a, b, "--", *pathspec) if pathspec else sgit("diff", "--name-only", a, b)
    return sorted(ln for ln in out.splitlines() if ln.strip())


def files_at(commit: str, *pathspec: str) -> list[str]:
    """All tracked files of a commit that match the pathspec (diff against the empty tree)."""
    return names_changed(EMPTY_TREE, commit, *pathspec)


def archive_extract(commit: str, paths: list[str], dest: Path) -> None:
    data = sgit("archive", "--format=tar", commit, "--", *paths, text=False)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:") as tf:
        tf.extractall(dest, filter="data")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


class Ctx:
    """Temporary workspace with lazily extracted trees. Everything lives under one mkdtemp dir."""

    def __init__(self) -> None:
        self.root = Path(tempfile.mkdtemp(prefix="revphys_audit_")).resolve()
        self._cache: dict = {}

    def sub(self, name: str) -> Path:
        d = self.root / name
        d.mkdir(parents=True, exist_ok=True)
        return d

    def close(self) -> None:
        shutil.rmtree(self.root, ignore_errors=True)

    def memo(self, key: str, fn):
        if key not in self._cache:
            self._cache[key] = fn()
        return self._cache[key]

    def lean_text(self) -> str:
        return self.memo("lean_text", lambda: show_text(SRC, LEAN_REL))

    def full_tree(self) -> Path:
        """All .lean files of the audited commit plus the Wave 12 folder (what the RAD scan sees)."""
        def make() -> Path:
            d = self.sub("full_tree")
            archive_extract(SRC, sorted(set(files_at(SRC, "*.lean")) | {W12}), d)
            return d
        return self.memo("full_tree", make)

    def partial_tree(self) -> Path:
        """Only the Wave 12 folder: a tree that is not a full checkout."""
        def make() -> Path:
            d = self.sub("partial_tree")
            archive_extract(SRC, [W12], d)
            return d
        return self.memo("partial_tree", make)

    def rad(self):
        def make():
            path = self.full_tree() / RAD_REL
            name = "rad_reverse_physics_audit_audited"
            spec = importlib.util.spec_from_file_location(name, path)
            mod = importlib.util.module_from_spec(spec)
            sys.modules[name] = mod
            spec.loader.exec_module(mod)
            return mod
        return self.memo("rad", make)


# ----------------------------------------------------------------------------------------------
# Lean helpers
# ----------------------------------------------------------------------------------------------
_AX_STD = re.compile(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", re.MULTILINE)
_AX_NONE = re.compile(r"^'([^']+)' does not depend on any axioms$", re.MULTILINE)
STANDARD_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}
ESCAPE_TOKENS = {
    "sorry": r"\bsorry\b", "admit": r"\badmit\b", "native_decide": r"\bnative_decide\b",
    "axiom": r"\baxiom\b", "opaque": r"\bopaque\b", "unsafe": r"\bunsafe\b",
    "implemented_by": r"implemented_by", "extern": r"\bextern\b",
}


def lean_compile(path: Path) -> dict:
    proc = subprocess.run([LEAN_BIN, path.name], cwd=str(path.parent), capture_output=True,
                          text=True, env=child_env())
    out = (proc.stdout or "") + "\n" + (proc.stderr or "")
    axioms: dict[str, list[str]] = {}
    for m in _AX_NONE.finditer(out):
        axioms[m.group(1)] = []
    for m in _AX_STD.finditer(out):
        axioms[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
    lines = out.splitlines()
    return {
        "returncode": proc.returncode,
        "error_count": sum(": error:" in ln for ln in lines),
        "warning_count": sum(": warning:" in ln for ln in lines),
        "axioms": axioms,
    }


def strip_lean_comments(src: str) -> str:
    """Independent comment and string stripper (nested block comments, line comments, strings)."""
    out: list[str] = []
    i, n, depth = 0, len(src), 0
    while i < n:
        if depth:
            if src.startswith("/-", i):
                depth += 1
                i += 2
            elif src.startswith("-/", i):
                depth -= 1
                i += 2
            else:
                if src[i] == "\n":
                    out.append("\n")
                i += 1
        elif src.startswith("/-", i):
            depth = 1
            i += 2
        elif src.startswith("--", i):
            j = src.find("\n", i)
            i = n if j < 0 else j
        elif src[i] == '"':
            j = i + 1
            while j < n and src[j] != '"':
                j += 2 if src[j] == "\\" else 1
            out.append('""')
            i = min(j + 1, n)
        else:
            out.append(src[i])
            i += 1
    return "".join(out)


_PUBLIC_THEOREM = re.compile(r"(?m)^[ \t]*theorem\b")
_ANY_THEOREM = re.compile(r"(?m)^[ \t]*(?:(?:private|protected)[ \t]+)?theorem\b")


def count_theorems(src: str) -> tuple[int, int]:
    stripped = strip_lean_comments(src)
    return len(_PUBLIC_THEOREM.findall(stripped)), len(_ANY_THEOREM.findall(stripped))


def probe_names() -> list[str]:
    return re.findall(r"(?m)^theorem (probe_\w+)", LEAN_PROBE_BLOCK)


def lean_base(ctx: Ctx) -> dict:
    """Compile the audited file untouched and collect static facts."""
    src = ctx.lean_text()
    d = ctx.sub("lean_base")
    f = d / "wave12_reverse_physics_lattice.lean"
    f.write_text(src, encoding="utf-8")
    comp = lean_compile(f)
    lines = src.splitlines()
    stripped = strip_lean_comments(src)
    public = [(i + 1, m.group(1)) for i, ln in enumerate(lines) if (m := re.match(r"theorem (\w+)", ln))]
    private = [i + 1 for i, ln in enumerate(lines) if re.match(r"private theorem \w+", ln)]
    ns = "Wave12ReversePhysics."
    by_name = {k[len(ns):] if k.startswith(ns) else k: v for k, v in comp["axioms"].items()}
    theorems = []
    for idx, ((name, cls, finding), (line, found)) in enumerate(zip(THEOREMS, public), start=1):
        theorems.append({
            "index": idx, "name": name, "line": line, "name_matches_file_order": name == found,
            "audit_class": cls, "finding": finding, "axioms": by_name.get(name),
        })
    token_hits = {k: len(re.findall(rx, stripped)) for k, rx in ESCAPE_TOKENS.items()}
    comment_lines = [i + 1 for i, ln in enumerate(lines)
                     if any(re.search(rx, ln) for rx in ESCAPE_TOKENS.values())]

    def body(start_pat: str, stop_pat: str) -> str:
        s = next(i for i, ln in enumerate(lines) if re.match(start_pat, ln))
        e = next(i for i in range(s + 1, len(lines)) if re.match(stop_pat, lines[i]))
        return "\n".join(lines[s:e])

    unified = body(r"def UnifiedClosure\b", r"\s*$")
    base4 = body(r"def Base4DQG\b", r"\s*$")
    t1_sig = body(r"theorem p1_eliminated_from_by_and_p2_gap", r".*:= by")
    t7 = body(r"theorem double_entropic_bound_refutes_volume_law", r"/--")
    t15 = body(r"theorem minimal_four_wall_escape_for_induced_alphaCS", r"/--")
    t16 = body(r"theorem minimal_single_lock_for_kdS_iff", r"/--")
    t17 = body(r"theorem wave12_reverse_physics_postulate_reduction_ledger", r"#print axioms|end Wave12")
    reg_tags = [ln.strip()[2:] for ln in lines if re.match(r"  \| REG_\w+\s*$", ln)]
    structural = {
        "T1_spin_cap_is_a_hypothesis": "(h_jcap : 2 * m.j_max = m.k_BY)" in t1_sig,
        "T7_mentions_Base4DQG": "Base4DQG" in t7,
        "T7_discarded_hypotheses": len(re.findall(r"have _ := h\w+", t7)),
        "T8_second_conjunct_literal_present":
            "(∃ S_II1 : Int, S_II1 ≤ 0 ∧ (∃ has_rank1 : Bool, has_rank1 = false))" in src,
        "AssocRingOps_instances": len(re.findall(r"(?m)^instance\b[^\n]*AssocRingOps", stripped)),
        "AssocRingOps_instance_is_Int": "instance : AssocRingOps Int where" in src,
        "k_cl_mentions_in_UnifiedClosure": len(re.findall(r"\bk_cl\b", unified)),
        "k_cl_only_as_nonnegativity": "0 ≤ m.k_cl" in unified,
        "pfaff_mentions_in_Base4DQG_and_UnifiedClosure": len(re.findall(r"pfaff_", unified + base4)),
        "T15_first_conjunct_is_Iff_rfl": "Iff.rfl" in t15,
        "T16_first_conjunct_rewrites_hypothesis": "rw [hNsq]" in t16,
        "T17_closed_by_decide": bool(re.search(r":= by\s*\n?\s*decide\s*$", t17.strip()))
                               or t17.strip().endswith("decide"),
        "T17_let_bound_numerals": len(re.findall(r"(?m)^\s*let \w+ := \d+", t17)),
        "regulator_tags_in_lean": len(reg_tags),
        "silenced_hypotheses_total": len(re.findall(r"(?m)^\s*have _ := h\w+", src)),
    }
    return {
        "source_lines": len(lines),
        "compile": {
            "returncode": comp["returncode"], "error_count": comp["error_count"],
            "warning_count": comp["warning_count"], "print_axioms_lines": len(comp["axioms"]),
            "with_propext_quot_sound": sum(1 for v in by_name.values() if v == ["propext", "Quot.sound"]),
            "axiom_free": sum(1 for v in by_name.values() if v == []),
            "all_standard": all(set(v) <= STANDARD_AXIOMS for v in comp["axioms"].values()),
        },
        "public_theorems": len(public),
        "private_theorems": len(private),
        "escape_tokens_outside_comments": token_hits,
        "escape_token_lines_in_raw_source": comment_lines,
        "theorems": theorems,
        "class_tally": {c: sum(1 for t in THEOREMS if t[1] == c) for c in sorted({t[1] for t in THEOREMS})},
        "structural_checks": structural,
    }


def lean_probe_block(ctx: Ctx) -> dict:
    d = ctx.sub("lean_probes")
    f = d / "with_probes.lean"
    f.write_text(ctx.lean_text() + "\n" + LEAN_PROBE_BLOCK, encoding="utf-8")
    comp = lean_compile(f)
    ns = "Wave12ReversePhysics."
    names = probe_names()
    got = {k[len(ns):]: v for k, v in comp["axioms"].items() if k.startswith(ns + "probe_")}
    return {
        "returncode": comp["returncode"], "error_count": comp["error_count"],
        "warning_count": comp["warning_count"], "probe_count": len(names),
        "probes_with_axiom_report": len(got),
        "all_standard_axioms": bool(got) and all(set(v) <= STANDARD_AXIOMS for v in got.values()),
        "probes": {n: got.get(n) for n in names},
    }


def lean_mutations(ctx: Ctx, only: list[str] | None = None) -> list[dict]:
    src = ctx.lean_text()
    d = ctx.sub("lean_mutations")
    todo = [m for m in MUTATIONS if only is None or m[0] in only]

    def one(m: tuple[str, str, str]) -> dict:
        name, old, new = m
        count = src.count(old)
        if count != 1:
            return {"name": name, "anchor_count": count, "returncode": None, "error_count": None,
                    "rejected": False}
        sub = d / name
        sub.mkdir(exist_ok=True)
        f = sub / "mutant.lean"
        f.write_text(src.replace(old, new), encoding="utf-8")
        comp = lean_compile(f)
        return {"name": name, "anchor_count": 1, "returncode": comp["returncode"],
                "error_count": comp["error_count"],
                "rejected": comp["returncode"] != 0 and comp["error_count"] > 0}

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        return list(pool.map(one, todo))


def probe_lean(ctx: Ctx) -> dict:
    base = lean_base(ctx)
    probes = lean_probe_block(ctx)
    muts = lean_mutations(ctx)
    return {
        "base": base,
        "auditor_probes": probes,
        "mutations": muts,
        "mutations_total": len(muts),
        "mutations_rejected": sum(1 for m in muts if m["rejected"]),
    }


# ----------------------------------------------------------------------------------------------
# Python driver and RAD Gate 6
# ----------------------------------------------------------------------------------------------
def independent_numbers() -> dict:
    ln2 = math.log(2.0)
    r_cross = 3.0 / (4.0 * ln2)
    r_ds = math.sqrt(3.0 / LAMBDA_OBS_LP2)
    s_ds = 3.0 * math.pi / LAMBDA_OBS_LP2
    k_ds = s_ds / GAMMA_BI
    log10_end_s4 = 2.0 * (3.0 * math.log10(r_ds) - math.log10(6.0))
    log10_kds = math.log10(k_ds)
    # The driver evaluates the volume/area ratio at the last grid point 10**61.00826 (build line 293).
    log10_vol_over_area = math.log10((4.0 / 3.0) * ln2) + 61.00826
    s_max_r2 = math.pi * 2.0 ** 2
    return {
        "R_cross_bit_per_planck_volume": r_cross,
        "R_cross_nat_per_planck_volume": 0.75,
        "R_cross_bit_per_cell_of_side_2lP": 6.0 / ln2,
        "R_dS_over_lP": r_ds,
        "log10_R_dS_over_lP": math.log10(r_ds),
        "log10_volume_over_area_at_dS_grid_end": log10_vol_over_area,
        "log10_volume_over_area_at_exact_R_dS": math.log10((4.0 / 3.0) * ln2 * r_ds),
        "log10_dim_End_S4_at_dS": log10_end_s4,
        "log10_k_dS": log10_kds,
        "S4_End_excess_decades_over_k_dS": log10_end_s4 - log10_kds,
        "k_dS": k_ds,
        "S_dS_nats": s_ds,
        "ln_dim_H_S4_at_dS_nats": 3.0 * math.log(r_ds) - math.log(6.0),
        "log10_S_dS_over_ln_dim_H_S4": math.log10(s_ds / (3.0 * math.log(r_ds) - math.log(6.0))),
        "typeII1_lower_bound_check": {
            "R_star_over_lP": 2.0,
            "S_max_nats": s_max_r2,
            "S_II1_of_projection_with_trace_exp_minus_20": -20.0,
            "S_phys_if_sum": s_max_r2 - 20.0,
            "minimum_trace_for_S_phys_nonnegative": math.exp(-s_max_r2),
            "driver_minimum_S_II1": math.log(0.05),
        },
    }


def sympy_jacobian() -> dict:
    import sympy as sp
    lg, lm, lv = sp.symbols("lg lm lv")
    f_log = sp.Matrix([2 * lg - lv - 2 * lm, lg - lv])       # as typed at build lines 257-260
    jac = f_log.jacobian([lg, lm, lv])
    null = jac.nullspace()
    # Independent route: differentiate the two closure expressions themselves.
    g_s, m_s, v_6, k = sp.symbols("g_s M_s v_6 k_DBI", positive=True)
    exprs = [sp.log(g_s ** 2 / (32 * sp.pi ** 2 * v_6) / m_s ** 2), sp.log(g_s / (2 * v_6 * k))]
    jac2 = sp.Matrix([[sp.simplify(sp.diff(e, x) * x) for x in (g_s, m_s, v_6)] for e in exprs])
    return {
        "rank": int(jac.rank()), "columns": 3,
        "nullspace_vector": [str(x) for x in list(null[0])],
        "nullspace_dimension": len(null),
        "rank_from_differentiating_the_closure_expressions": int(jac2.rank()),
        "matrices_agree": bool(jac2 == jac),
    }


def witness_4x4() -> dict:
    import numpy as np
    p_cov = np.diag([1.0, 1.0, 1.0, 0.0])
    p_ge0 = np.diag([1.0, 1.0, 0.0, 1.0])
    p_by = p_cov @ p_ge0
    p_uni = p_cov @ p_ge0 @ p_by
    kx = np.zeros((4, 4), dtype=complex)
    kx[:2, :2] = np.array([[1.2, 0.4 + 0.2j], [0.4 - 0.2j, -0.5]])
    ky = np.zeros((4, 4), dtype=complex)
    ky[:2, :2] = np.array([[-0.3, 0.7 - 0.1j], [0.7 + 0.1j, 0.9]])
    kx_bad = kx.copy()
    kx_bad[0, 2] = kx_bad[2, 0] = 0.65
    ky_bad = ky.copy()
    ky_bad[1, 2] = ky_bad[2, 1] = 0.55
    v = np.array([1.0, -0.5j, 0.0, 0.0])

    def defect(p, a, b):
        sub = (p @ a @ p) @ (p @ b @ p) - (p @ b @ p) @ (p @ a @ p)
        full = p @ (a @ b - b @ a) @ p
        return float(np.linalg.norm((sub - full) @ v))

    closed_form = 0.65 * 0.55 * math.sqrt(1.25)
    tampered = defect(p_uni, kx_bad, ky_bad)
    s_values = [math.log(float(t)) for t in np.linspace(0.05, 1.0, 20)]
    return {
        "P_uni_diagonal": [float(x) for x in np.diag(p_uni)],
        "commutator_norm_Kx_good_with_P_uni": float(np.linalg.norm(kx @ p_uni - p_uni @ kx)),
        "commutator_norm_Ky_good_with_P_uni": float(np.linalg.norm(ky @ p_uni - p_uni @ ky)),
        "defect_clean": defect(p_uni, kx, ky),
        "defect_tampered": tampered,
        "closed_form_0p65_times_0p55_times_sqrt_1p25": closed_form,
        "abs_difference_from_closed_form": abs(tampered - closed_form),
        "norm_of_V": float(np.linalg.norm(v)),
        "S_II1_list_is_log_of_linspace": True,
        "S_II1_max": max(s_values), "S_II1_min": min(s_values),
        "matrix_dimension": 4,
    }


def negative_controls_ast(build_src: str) -> dict:
    """Classify how each of the driver's four negative controls computes its `passed` flag."""
    tree = ast.parse(build_src)
    target = None
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(
                isinstance(t, ast.Name) and t.id == "negative_controls" for t in node.targets):
            target = node
    controls = []
    for elt in target.value.elts:
        entry = {}
        for k, v in zip(elt.keys, elt.values):
            entry[k.value] = v
        names = sorted({n.id for n in ast.walk(entry["passed"]) if isinstance(n, ast.Name)} - {"abs"})
        if isinstance(entry["passed"], ast.Constant) and entry["passed"].value is True:
            kind = "literal_True"
        elif not names:
            kind = "constant_arithmetic"
        else:
            kind = "depends_on:" + ",".join(names)
        controls.append({"name": entry["name"].value, "passed_expression_kind": kind,
                         "line": entry["passed"].lineno})
    # The one data-dependent control is a ratio that cannot differ from 100 whatever the inputs are.
    import numpy as np
    rng = np.random.default_rng(20261202)
    worst = 0.0
    for _ in range(1000):
        gamma = float(10.0 ** rng.uniform(-3, 3))
        lam = float(10.0 ** rng.uniform(-130, -100))
        k_ir = [3.0 * math.pi / (gamma * s * lam) for s in (0.1, 1.0, 10.0)]
        worst = max(worst, abs(k_ir[0] / k_ir[2] - 100.0))
    return {
        "controls": controls,
        "literal_True": sum(1 for c in controls if c["passed_expression_kind"] == "literal_True"),
        "constant_arithmetic": sum(1 for c in controls if c["passed_expression_kind"] == "constant_arithmetic"),
        "data_dependent": sum(1 for c in controls if c["passed_expression_kind"].startswith("depends_on")),
        "flrw_ratio_sweep_inputs": 1000,
        "flrw_ratio_sweep_max_abs_deviation_from_100": worst,
        "flrw_ratio_control_can_fail_in_sweep": bool(worst >= 1e-12),
        "controls_that_can_fail": 0 if worst < 1e-12 else 1,
    }


def wave12_tests_ast(test_src: str) -> dict:
    live_calls = {"compile_and_check_axioms", "scan_repo_lean_files", "audit_lean_source_text",
                  "run_adversarial_self_test", "audit_gate6_metadata", "strip_lean_comments_and_strings"}
    tree = ast.parse(test_src)
    rows = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name.startswith("test_"):
            names = {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}
            reads_json = "RESULTS_JSON" in names
            calls_live = bool(names & live_calls)
            kind = ("stored_json_only" if reads_json and not calls_live
                    else "mixed" if reads_json else "live")
            rows.append({"name": node.name, "line": node.lineno, "kind": kind,
                         "greater_equal_asserts": sum(isinstance(op, ast.GtE) for c in ast.walk(node)
                                                      if isinstance(c, ast.Compare) for op in c.ops)})
    return {
        "tests": rows, "total": len(rows),
        "stored_json_only": sum(1 for r in rows if r["kind"] == "stored_json_only"),
        "mixed": sum(1 for r in rows if r["kind"] == "mixed"),
        "live": sum(1 for r in rows if r["kind"] == "live"),
    }


def parse_pytest_counts(text: str) -> dict:
    out = {"passed": 0, "failed": 0, "skipped": 0, "warnings": 0, "errors": 0}
    summary = [ln for ln in text.splitlines() if re.search(r"\bin [\d.]+s\b", ln)
               and re.search(r"\d+ (passed|failed|skipped|error)", ln)]
    if not summary:
        return {"parsed": False, **out}
    for num, word in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", summary[-1]):
        key = "warnings" if word.startswith("warning") else "errors" if word.startswith("error") else word
        out[key] = int(num)
    return {"parsed": True, **out}


def parse_unittest_counts(text: str) -> dict:
    m = re.search(r"(?m)^Ran (\d+) tests? in", text)
    if not m:
        return {"parsed": False}
    tail = text[m.end():]
    failures = errors = skipped = 0
    f = re.search(r"FAILED \(([^)]*)\)", tail)
    if f:
        for key, num in re.findall(r"(\w+)=(\d+)", f.group(1)):
            if key == "failures":
                failures = int(num)
            elif key == "errors":
                errors = int(num)
            elif key == "skipped":
                skipped = int(num)
    s = re.search(r"OK \(skipped=(\d+)\)", tail)
    if s:
        skipped = int(s.group(1))
    ran = int(m.group(1))
    return {"parsed": True, "ran": ran, "failures": failures, "errors": errors, "skipped": skipped,
            "ok": ran - failures - errors - skipped, "verdict_ok": f is None}


def driver_rerun(ctx: Ctx) -> dict:
    d = ctx.sub("driver_tree")
    archive_extract(SRC, sorted(set(files_at(SRC, "*.lean")) | {W12}), d)
    rc, out = run([sys.executable, "-B", "build_reverse_physics_lattice.py"], cwd=d / W12)
    ok_line = next((ln for ln in out.splitlines() if ln.startswith("[wave12] OK")), "")
    res = {}
    for name in ("wave12_lattice_results.json", "decisions.tsv"):
        regenerated = (d / W12 / name).read_bytes()
        res[name] = sha256_bytes(regenerated) == sha256_bytes(show_bytes(SRC, f"{W12}/{name}"))
    return {
        "returncode": rc, "ok_line": ok_line,
        "results_json_byte_identical_to_committed": res["wave12_lattice_results.json"],
        "decisions_tsv_byte_identical_to_committed": res["decisions.tsv"],
    }


def rad_cli(ctx: Ctx) -> dict:
    tree = ctx.full_tree()
    rc, out = run([sys.executable, "-B", "rad_reverse_physics_audit.py", "--scan-repo", "--lean-file",
                   "wave12_reverse_physics_lattice.lean", "--self-test"], cwd=tree / W12)
    m = re.search(r"\[scan-repo\] paper1=(\d+) \((\d+) files\), exploratory=(\d+) \((\d+) files\), "
                  r"total_public=(\d+) \((\d+) files\), all_clean=(\w+)", out)
    lc = re.search(r"\[lean-check\] .* passed=(\w+) decls=(\d+) errors=(\d+) warnings=(\d+)", out)
    st = re.search(r"\[self-test\] all_passed=(\w+) cases=(\d+)", out)
    return {
        "returncode": rc,
        "paper1_public": int(m.group(1)), "paper1_files": int(m.group(2)),
        "exploratory_public": int(m.group(3)), "exploratory_files": int(m.group(4)),
        "total_public": int(m.group(5)), "total_files": int(m.group(6)),
        "all_clean": m.group(7) == "True",
        "lean_check_passed": lc.group(1) == "True", "lean_check_decls": int(lc.group(2)),
        "lean_check_errors": int(lc.group(3)), "lean_check_warnings": int(lc.group(4)),
        "self_test_all_passed": st.group(1) == "True", "self_test_cases": int(st.group(2)),
    }


def recount(ctx: Ctx, commit: str) -> dict:
    files = files_at(commit, "*.lean")
    d = ctx.sub("recount_" + commit[:7])
    archive_extract(commit, files, d)
    public = total = 0
    for rel in files:
        p, a = count_theorems((d / rel).read_text(encoding="utf-8"))
        public += p
        total += a
    return {"lean_files": len(files), "public_theorems": public, "all_theorems": total,
            "wave12_folder_present": bool(files_at(commit, W12))}


def wave12_test_suite(tree: Path) -> dict:
    rc, out = run([sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-q",
                   "test_wave12_reverse_physics_lattice.py"], cwd=tree / W12)
    counts = parse_pytest_counts(out)
    return {"returncode": rc, **counts}


def gate_bypass(ctx: Ctx) -> dict:
    rad = ctx.rad()
    d = ctx.sub("gate_tampers")
    cases = {}
    for name, text in GATE_TAMPERS.items():
        f = d / f"{name}.lean"
        f.write_text(text, encoding="utf-8")
        static = rad.audit_lean_source_text(text, name)
        live = rad.compile_and_check_axioms(f)
        cases[name] = {
            "static_scan_clean": bool(static.clean),
            "compile_check_passed": bool(live["passed"]),
            "lean_returncode": live["returncode"],
            "printed_axiom_decls": live["printed_axiom_decls"],
            "gate_accepts": bool(static.clean) and bool(live["passed"]),
        }

    def meta(witness: str, cls: str = "equivalent_iff"):
        ok, errs = rad.audit_gate6_metadata([{
            "name": "probe", "base_assumptions": ["[B]4DQG"], "regulator_tag": "REG:PaperII_PV6",
            "logical_class": cls, "countermodel_or_equivalence_witness": witness, "rationale": "",
        }])
        return bool(ok), len(errs)

    conflation = {}
    for key, phrase in CONFLATION_PHRASINGS:
        ok, n = meta(phrase)
        conflation[key] = {"gate_accepts": ok, "errors": n}
    one_char_ok, _ = meta("x", cls="independent_countermodel")

    saved = rad.SORRY_TOKEN_RE
    rad.SORRY_TOKEN_RE = re.compile(r"(?!x)x")
    st1 = rad.run_adversarial_self_test()
    rad.SORRY_TOKEN_RE = saved
    saved2 = rad.FORBIDDEN_CONFLATION_PATTERNS
    rad.FORBIDDEN_CONFLATION_PATTERNS = ()
    st2 = rad.run_adversarial_self_test()
    rad.FORBIDDEN_CONFLATION_PATTERNS = saved2
    st0 = rad.run_adversarial_self_test()

    data = json.loads((ctx.full_tree() / W12 / "wave12_lattice_results.json").read_text(encoding="utf-8"))
    nodes = data["postulate_lattice"]["nodes"]
    referenced = sorted({t for n in nodes for t in n["lean_theorems"]})
    public = [t[0] for t in THEOREMS]
    return {
        "source_tampers": cases,
        "source_tampers_accepted": sorted(k for k, v in cases.items() if v["gate_accepts"]),
        "conflation_phrasings": conflation,
        "conflation_phrasings_total": len(conflation),
        "conflation_phrasings_caught": sum(1 for v in conflation.values() if not v["gate_accepts"]),
        "one_character_witness_accepted_for_independent_countermodel": one_char_ok,
        "regulator_tags_in_python": len(rad.ALLOWED_REGULATOR_TAGS),
        "self_test": {
            "untouched_all_passed": bool(st0["all_passed"]), "cases": len(st0["checks"]),
            "with_sorry_regex_disabled_all_passed": bool(st1["all_passed"]),
            "with_sorry_regex_disabled_failing_cases": sorted(c["case"] for c in st1["checks"] if not c["passed"]),
            "with_conflation_patterns_disabled_all_passed": bool(st2["all_passed"]),
            "with_conflation_patterns_disabled_failing_cases":
                sorted(c["case"] for c in st2["checks"] if not c["passed"]),
        },
        "lattice_nodes": len(nodes),
        "node_theorem_names_referenced": len(referenced),
        "node_theorem_names_missing_from_lean": sorted(t for t in referenced if t not in public),
        "public_theorems_referenced_by_no_node": sorted(t for t in public if t not in referenced),
    }


def probe_python(ctx: Ctx) -> dict:
    build_src = show_text(SRC, BUILD_REL)
    test_src = show_text(SRC, W12_TEST_REL)
    report = show_text(SRC, W12 + "/report.md")
    constants_match = (f"GAMMA_BI = {GAMMA_BI}" in build_src) and ("LAMBDA_OBS_LP2 = 2.888e-122" in build_src)
    return {
        "driver_constants_match_this_script": constants_match,
        "driver_rerun": driver_rerun(ctx),
        "rad_cli": rad_cli(ctx),
        "independent_numbers": independent_numbers(),
        "sympy_jacobian": sympy_jacobian(),
        "witness_4x4": witness_4x4(),
        "negative_controls": negative_controls_ast(build_src),
        "wave12_tests_static": wave12_tests_ast(test_src),
        "wave12_tests_full_tree": wave12_test_suite(ctx.full_tree()),
        "wave12_tests_partial_tree": wave12_test_suite(ctx.partial_tree()),
        "theorem_recount": {
            "d0e2d6f_audited": recount(ctx, SRC),
            "9bc6a7f_old_main": recount(ctx, OLD),
            "35f67a9_main": recount(ctx, BASE),
            "2e64ac6_audit_head": recount(ctx, AUDIT_HEAD),
        },
        "gate6": gate_bypass(ctx),
        "report_md": {
            "lines": len(report.splitlines()),
            "has_honest_open_limits_section": "honest open limits" in report.lower(),
            "says_all_six": "all six" in report.lower(),
        },
        "driver_static": {
            "P_BY_defined_as_product": "P_BY = P_cov @ P_ge0" in build_src,
            "p2_ms_lock_in_driver": "6 * gamma * G_N * M_s**2 * k_BY, c_eff" in build_src,
            "decision_status_literals": len(re.findall(r'"VERIFIED"', build_src)),
        },
    }


# ----------------------------------------------------------------------------------------------
# Paper II
# ----------------------------------------------------------------------------------------------
TEX_TERMS = ["Double Entropic", "QSTO", "FINENT", "WDQ", "BR-ORME", "P_{\\mathrm{cov}}", "subsumption",
             "headroom", "k_{\\mathrm{dS}}", "S_{\\mathrm{master}}", "IKKT", "Bekenstein", "exploratory/",
             "alpha_{\\mathrm{CS}}", "g_s", "M_s", "k_{\\mathrm{cl}}", "k_{\\mathrm{BY}}", "v_6"]
TEX_PHRASES = {
    "qsto_exact_cure": "realizes the exact gravitational \\texttt{QSTO:V} cure",
    "qsto_eliminating_frame_dependence": "eliminating \\texttt{QSTO:H}'s frame-dependence",
    "finent_cures_identically": "cures this pathology identically",
    "finent_relinquishing_rank1": "precisely by relinquishing pure minimal rank-1 projections",
    "deb_replace_conjecture": "replace this conjecture with an exact gravitational bound",
    "deb_equation_label": "\\label{eq:double_entropic_bound}",
    "deb_equation_body": "0 \\;\\le\\; S_{\\mathrm{phys}} \\;\\le\\; \\frac{A_*}{4 G_{\\mathrm{R}} \\hbar}",
    "deb_drives_standard_qm": "is what algebraically drives standard QM into finite-horizon 4D quantum gravity",
    "lower_moyal_positivity_bound": "lower Moyal positivity bound",
    "lean_path_in_exploratory": "\\path{exploratory/wave12_reverse_physics_postulate_lattice/",
    "count_452": "$452$ public zero-\\texttt{sorry} Lean~4 theorems across $31$ tracked files",
    "regulators_remain_separated": "remain explicitly separated",
    "machine_checked": "machine-checked",
    "table_refutes_volume_law": "refutes volume law",
    "table_p1_derived": "\\texttt{P1} ($a_{\\min}$, $j_{\\max}$) & \\path{PaperII_BY_Uq_II1} & Derived",
    "table_equivalent_three_tags": "\\path{BY_Uq}, \\path{PaperIV}, \\path{IIA} & Equivalent",
    "table_gamma_1_vs_2": "($\\gamma=1$ vs.\\ $2$)",
    "table_kcl_16_vs_32": "$k_{\\mathrm{cl}}=16$ vs.\\ $32$",
    "old_caveat_finite_dimensional_analogue":
        "(distinct from an infinite-dimensional Type~$\\mathrm{II}_1$ factor)",
    "old_p4_distinct_from_corner": "distinct from the 2D corner CS Hilbert space",
    "version_string_v053": "v0.5.3",
}
CITE_KEYS = ["CarcassiThrienAidala2026", "AidalaWayneState2026", "CarcassiKolumbanAidala2026"]


def paper2_static() -> dict:
    new = show_text(SRC, TEX_REL)
    old = show_text(OLD, TEX_REL)
    lines = new.splitlines()
    numstat = {}
    for ln in sgit("diff", "--numstat", OLD, SRC, "--", "paper2").splitlines():
        a, b, path = ln.split("\t")
        numstat[path] = {"added": None if a == "-" else int(a), "deleted": None if b == "-" else int(b)}
    terms = {t: {"v052": old.count(t), "v053": new.count(t)} for t in TEX_TERMS}
    phrases = {k: [i + 1 for i, ln in enumerate(lines) if p in ln] for k, p in TEX_PHRASES.items()}
    cites = {}
    for key in CITE_KEYS:
        cite_lines = [i + 1 for i, ln in enumerate(lines)
                      if any(key in grp for grp in re.findall(r"\\cite\{([^}]*)\}", ln))]
        bib = [i + 1 for i, ln in enumerate(lines) if ln.startswith("\\bibitem{" + key + "}")]
        cites[key] = {"cited_at_lines": cite_lines, "bibitem_line": bib[0] if bib else None,
                      "present_in_v052": key in old}
    readme_new = show_text(SRC, "paper2/README.md").splitlines()
    return {
        "tex_lines_v053": len(lines),
        "files_changed_in_paper2": sorted(numstat),
        "numstat": numstat,
        "pdf_bytes_v052": len(show_bytes(OLD, PDF_REL)),
        "pdf_bytes_v053": len(show_bytes(SRC, PDF_REL)),
        "new_terms": terms,
        "terms_absent_from_v052": sorted(t for t, c in terms.items() if c["v052"] == 0 and c["v053"] > 0),
        "phrase_lines": phrases,
        "citations": cites,
        "alphaxiv_links_in_bibliography": sum(1 for ln in lines if ln.startswith("\\bibitem") and "alphaxiv" in ln),
        "readme": {
            "unittest_discover_wave5_line": next(
                (i + 1 for i, ln in enumerate(readme_new)
                 if "unittest discover -s verification/wave5_20261129" in ln), None),
            "claims_37_under_both_line": next(
                (i + 1 for i, ln in enumerate(readme_new)
                 if "`37/37` tests under both `pytest` and `unittest discover`" in ln), None),
            "claims_200_of_200": any("`200/200`" in ln for ln in readme_new),
            "section_11_wording_line": next(
                (i + 1 for i, ln in enumerate(readme_new) if "Section 11" in ln and "lattice" in ln.lower()), None),
        },
        "paper2_verification_touched_by_commit": bool(names_changed(OLD, SRC, "paper2/verification")),
    }


def pdf_build(ctx: Ctx, commit: str, tag: str) -> dict:
    d = ctx.sub("pdf_" + tag)
    archive_extract(commit, [TEX_REL, "paper2/figs"], d)
    p2 = d / "paper2"
    passes = []
    log = ""
    for _ in range(2):
        rc, _out = run(["pdflatex", "-interaction=nonstopmode", "paper2_einstein_gravity.tex"], cwd=p2)
        log = (p2 / "paper2_einstein_gravity.log").read_text(encoding="utf-8", errors="replace")
        passes.append(rc)
    flat = log.replace("\n", "")
    m = re.search(r"Output written on .*?\((\d+) pages", flat)
    overfull = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", log)]
    labels = {}
    aux = (p2 / "paper2_einstein_gravity.aux").read_text(encoding="utf-8", errors="replace")
    for lab in ("sec:adm_reduction", "sec:wave4_bulk_corner", "sec:wave5_corners", "sec:status",
                "sec:reverse_physics_4dqg", "eq:double_entropic_bound", "tab:reverse_physics_lattice"):
        mm = re.search(r"\\newlabel\{" + re.escape(lab) + r"\}\{\{([^}]*)\}\{(\d+)\}", aux)
        if mm:
            labels[lab] = {"number": mm.group(1), "page": int(mm.group(2))}
    return {
        "pass_returncodes": passes,
        "pages": int(m.group(1)) if m else None,
        "undefined_references": len(re.findall(r"LaTeX Warning: Reference", log)),
        "undefined_citations": len(re.findall(r"LaTeX Warning: Citation", log)),
        "latex_warnings": len(re.findall(r"LaTeX Warning", log)),
        "overfull_hboxes": len(overfull),
        "overfull_widths_pt": sorted(round(x, 2) for x in overfull),
        "underfull_boxes": len(re.findall(r"Underfull \\[hv]box", log)),
        "labels": labels,
        "_pdf_path": str(p2 / "paper2_einstein_gravity.pdf"),
    }


def pdf_committed_vs_built(ctx: Ctx, built_pdf: str) -> dict:
    d = ctx.sub("pdf_committed")
    committed = d / "committed.pdf"
    committed.write_bytes(show_bytes(SRC, PDF_REL))
    rc, info = run(["pdfinfo", str(committed)])
    pages = re.search(r"Pages:\s+(\d+)", info)
    _rc1, text_c = run(["pdftotext", "-layout", str(committed), "-"])
    _rc2, text_b = run(["pdftotext", "-layout", built_pdf, "-"])
    return {
        "pdfinfo_returncode": rc,
        "committed_pages": int(pages.group(1)) if pages else None,
        "text_identical_to_fresh_build": text_c == text_b,
        "committed_text_characters": len(text_c),
        "occurrences_v0_5_3": text_c.count("v0.5.3"),
        "occurrences_v0_5_2": text_c.count("v0.5.2"),
        "title_page_has_working_research_draft_v053": "Working Research Draft v0.5.3" in text_c[:6000],
    }


def projection_script_live(ctx: Ctx) -> dict:
    """Re-run one cheap Paper II script from inside paper2/ and compare with the committed JSON."""
    d = ctx.sub("paper2_cheap")
    archive_extract(SRC, ["paper2/verification/projection_and_constraint_defects.py",
                          "paper2/verification/fuzzy_scaling_resolution.py"], d)
    p2 = d / "paper2"
    rc, _out = run([sys.executable, "-B", "verification/projection_and_constraint_defects.py"], cwd=p2)
    regenerated = json.loads((p2 / "verification" / "projection_defects_results.json").read_text())
    committed = json.loads(show_text(SRC, "paper2/verification/projection_defects_results.json"))

    def leaves(x, pre=""):
        if isinstance(x, dict):
            for k in sorted(x):
                yield from leaves(x[k], pre + "/" + str(k))
        elif isinstance(x, list):
            for i, v in enumerate(x):
                yield from leaves(v, pre + "/" + str(i))
        else:
            yield pre, x

    a, b = dict(leaves(regenerated)), dict(leaves(committed))
    differing = 0
    for k in sorted(set(a) | set(b)):
        va, vb = a.get(k), b.get(k)
        if isinstance(va, (int, float)) and isinstance(vb, (int, float)) and not isinstance(va, bool):
            if abs(va - vb) > 1e-9 * max(1.0, abs(vb)):
                differing += 1
        elif va != vb:
            differing += 1
    block = regenerated["prop3_lorentz_compression_defect"]
    shell = block["single_body_shell_scan"]
    j = [row["j_cut"] for row in shell]
    defect = [row["boundary_shell_defect"] for row in shell]
    xs = [math.log(v) for v in j]
    ys = [math.log(v) for v in defect]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    two = block["two_body_total_budget_leakage"]
    return {
        "returncode": rc,
        "leaves_compared": len(set(a) | set(b)),
        "leaves_differing_beyond_1e-9": differing,
        "j_cut": j,
        "boundary_shell_defect": [round(v, 4) for v in defect],
        "interior_max_defect": max(row["interior_max_defect"] for row in shell),
        "boundary_defect_loglog_slope": round(slope, 3),
        "parent_interior_closure_error_below_1e-10": block["parent_interior_boost_closure_err"] < 1e-10,
        "two_body_leak_j1_2_j2_3": {str(row["B"]): round(row["defect_on_j1_2_j2_3"], 4) for row in two},
    }


def load_suite_record() -> dict:
    if not SUITE_RECORD_JSON.exists():
        return {"available": False}
    rec = json.loads(SUITE_RECORD_JSON.read_text(encoding="utf-8"))
    ex, gc = rec["exported_tree"], rec["git_checkout"]
    unified = ex["10_unittest_unified"]["counts"]
    w4 = gc["g11_pytest_wave4"]["counts"]
    w5 = ex["13_pytest_wave5"]["counts"]
    uv = ex["14_uv_curated"]["counts"]
    w5_collected = w5["passed"] + w5["skipped"] + w5["failed"]
    reproduced = unified["ok"] + w4["passed"] + w5["passed"] + (w5["skipped"] if uv["failed"] == 0 else 0)
    return {
        "available": True,
        "record": rec,
        "derived": {
            "unified_ok": unified["ok"],
            "wave4_passed_in_git_checkout": w4["passed"],
            "wave4_passed_in_exported_tree": ex["11_pytest_wave4"]["counts"]["passed"],
            "wave5_collected": w5_collected,
            "wave5_passed_system_python": w5["passed"],
            "wave5_skipped_system_python": w5["skipped"],
            "wave5_pillar_tests": w5_collected - uv["passed"],
            "wave5_curated_passed_under_uv": uv["passed"],
            "wave5_curated_skipped_under_uv": uv["skipped"],
            "claimed_total": 200,
            "reproduced_total_pytest_plus_uv_route": reproduced,
            "wave5_unittest_discover_ok": ex["15_unittest_wave5"]["counts"]["ok"],
            "wave5_unittest_discover_errors": ex["15_unittest_wave5"]["counts"]["errors"],
            "wave5_unittest_discover_failures": ex["15_unittest_wave5"]["counts"]["failures"],
            "wave5_unittest_discover_same_in_git_checkout":
                ex["15_unittest_wave5"]["counts"] == gc["g15_unittest_wave5"]["counts"],
            "scripts_and_figure_generators_exit_zero":
                sum(1 for k, v in ex.items() if k[:2] in {"01", "02", "03", "04", "05", "06", "07", "08", "09"}
                    and v["returncode"] == 0),
        },
    }


def probe_paper2(ctx: Ctx, with_pdf: bool = True) -> dict:
    out = {"static": paper2_static(), "projection_script_live": projection_script_live(ctx),
           "suite": load_suite_record()}
    if with_pdf:
        new = pdf_build(ctx, SRC, "v053")
        old = pdf_build(ctx, OLD, "v052")
        compare = pdf_committed_vs_built(ctx, new.pop("_pdf_path"))
        old.pop("_pdf_path")
        out["pdf_build_v053"] = new
        out["pdf_build_v052"] = old
        out["pdf_committed"] = compare
        out["pdf_overfull_boxes_added_by_v053"] = sorted(
            set(new["overfull_widths_pt"]) - set(old["overfull_widths_pt"]))
        out["pdf_page_delta"] = (new["pages"] or 0) - (old["pages"] or 0)
    return out


# ----------------------------------------------------------------------------------------------
# Paper II suite: ingest logs / run
# ----------------------------------------------------------------------------------------------
def _parse_step_log(name: str, text: str) -> dict:
    if "pytest" in name or "uv_curated" in name:
        return {"framework": "pytest", **parse_pytest_counts(text)}
    if "unittest" in name:
        return {"framework": "unittest", **parse_unittest_counts(text)}
    return {"framework": "script"}


def _ingest_dir(logdir: Path) -> dict:
    steps = {}
    for ln in (logdir / "summary.tsv").read_text().splitlines():
        parts = ln.split("\t")
        if len(parts) != 3:
            continue
        name, rc, secs = parts
        logfile = logdir / f"{name}.log"
        text = logfile.read_text(encoding="utf-8", errors="replace") if logfile.exists() else ""
        entry = {"returncode": int(rc), "seconds": int(secs)}
        counts = _parse_step_log(name, text)
        if counts.get("framework") != "script":
            entry["counts"] = counts
        if name.startswith("g00"):
            entry = {"returncode": int(rc), "seconds": int(secs), "trace": _parse_modal_trace(text)}
        steps[name] = entry
    return steps


def _parse_modal_trace(text: str) -> dict:
    disc = re.search(r"tests discovered: (\d+)", text)
    importer = re.search(r"first modal importer: \[(.*)\]", text)
    chain = re.findall(r"'([^']+)'", importer.group(1)) if importer else []
    return {
        "tests_discovered": int(disc.group(1)) if disc else None,
        "modal_client_imported_during_discovery": "(no test run): True" in text,
        "first_importer_chain": [re.sub(r" in <module>$", "", c) for c in chain],
        "covariant_adm_oneloop_resolves_to_package_init": "__init__.py" in text and "is package: True" in text,
        "package_has_pv_5ghost_params": "has pv_5ghost_params: True" in text,
    }


def ingest_suite_logs(export_dir: Path, git_dir: Path) -> dict:
    rec = {
        "what": "Paper II README reproduction commands run once at commit d0e2d6f on local CPU",
        "commands": {name: cmd for name, cmd in SUITE_STEPS},
        "deviations_from_readme": [
            "MPLBACKEND=Agg set for all steps",
            "OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=2 set for all steps",
            "--offline added to the uv command (packages resolved from the local cache)",
        ],
        "exported_tree": _ingest_dir(export_dir),
        "git_checkout": _ingest_dir(git_dir),
        "gpu_or_modal_launches": 0,
    }
    SUITE_RECORD_JSON.write_text(json.dumps(rec, indent=2, sort_keys=True, allow_nan=False) + "\n",
                                 encoding="utf-8")
    return rec


def run_paper2_suite(only: list[str] | None = None) -> dict:
    """Re-run the README commands in an exported tree, plus three of them in a throwaway git checkout."""
    work = Path(tempfile.mkdtemp(prefix="revphys_p2suite_")).resolve()
    try:
        tree = work / "export"
        tree.mkdir()
        archive_extract(SRC, ["paper2"], tree)
        export_logs, git_logs = work / "logs_export", work / "logs_git"
        export_logs.mkdir()
        git_logs.mkdir()
        _run_steps(SUITE_STEPS, tree / "paper2", export_logs, only)
        clone = work / "clone"
        make_clone(clone, sparse=["/paper2/"], at=SRC)
        _run_steps(SUITE_GIT_STEPS, clone / "paper2", git_logs, only)
        return ingest_suite_logs(export_logs, git_logs) if only is None else {
            "exported_tree": _ingest_dir(export_logs), "git_checkout": _ingest_dir(git_logs)}
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _run_steps(steps, cwd: Path, logs: Path, only) -> None:
    import time
    rows = []
    for name, cmd in steps:
        if only is not None and name not in only:
            continue
        t0 = time.time()
        proc = subprocess.run(["bash", "-c", cmd], cwd=str(cwd), env=child_env(), capture_output=True)
        (logs / f"{name}.log").write_bytes(proc.stdout + b"\n" + proc.stderr)
        rows.append(f"{name}\t{proc.returncode}\t{int(round(time.time() - t0))}")
    (logs / "summary.tsv").write_text("\n".join(rows) + "\n")


# ----------------------------------------------------------------------------------------------
# Hygiene, split blueprint and paper2-only recipe (throwaway clones only)
# ----------------------------------------------------------------------------------------------
def probe_hygiene() -> dict:
    head = sgit("log", "-1", "--format=%H%n%P%n%s", SRC).splitlines()
    ahead = [ln for ln in sgit("log", "--format=%H", f"{OLD}..{BASE}").splitlines() if ln]
    merges = [ln for ln in sgit("log", "--merges", "--format=%H", f"{OLD}..{BASE}").splitlines() if ln]
    touched = names_changed(OLD, SRC)
    groups = {
        "root_README": sum(1 for f in touched if f == "README.md"),
        "exploratory_README": sum(1 for f in touched if f == "exploratory/README.md"),
        "wave12_folder": sum(1 for f in touched if f.startswith(W12 + "/")),
        "paper2": sum(1 for f in touched if f.startswith("paper2/")),
    }
    ancestors_src = set(sgit("log", "--format=%H", SRC).split())
    ancestors_base = set(sgit("log", "--format=%H", BASE).split())
    w12_top = sorted({f[len(W12) + 1:].split("/")[0] for f in files_at(SRC, W12)})
    w12_top_files = sorted(f[len(W12) + 1:] for f in files_at(SRC, W12) if "/" not in f[len(W12) + 1:])
    mirror = {}
    for name in w12_top_files:
        p = MIRROR / name
        mirror[name] = {
            "in_mirror": p.exists(),
            "identical_to_commit": p.exists() and sha256_bytes(p.read_bytes()) == sha256_bytes(
                show_bytes(SRC, f"{W12}/{name}")),
        }
    return {
        "audited_commit": head[0], "parent": head[1], "parent_is_old_main": head[1] == OLD,
        "subject_mentions_paper2": "paper" in head[2].lower(),
        "main_commits_ahead_of_parent": len(ahead), "of_which_merges": len(merges),
        "files_touched": len(touched), "files_touched_by_area": groups,
        "areas_touched": sum(1 for v in groups.values() if v),
        "main_changes_since_parent_touching": sorted({f.split("/")[0] for f in names_changed(OLD, BASE)}),
        "paper2_identical_between_parent_and_main": names_changed(OLD, BASE, "paper2") == [],
        "readme_v6_map_lines": {
            "d0e2d6f": show_text(SRC, "README.md").count("campaign_visual_map_v6"),
            "main": show_text(BASE, "README.md").count("campaign_visual_map_v6"),
        },
        "quarantined_commit_is_ancestor_of_audited": QUARANTINED in ancestors_src,
        "quarantined_commit_is_ancestor_of_main": QUARANTINED in ancestors_base,
        "tracked_dot_agents_files": {"d0e2d6f": len(files_at(SRC, ".agents")), "main": len(files_at(BASE, ".agents"))},
        "wave12_folder_files": {"d0e2d6f": len(files_at(SRC, W12)), "main": len(files_at(BASE, W12)),
                                "audit_head": len(files_at(AUDIT_HEAD, W12))},
        "wave12_top_level_entries_in_commit": len(w12_top),
        "wave12_top_level_files_in_commit": len(w12_top_files),
        "mirror": {
            "files": mirror,
            "top_level_files_present": sum(1 for v in mirror.values() if v["in_mirror"]),
            "top_level_files_identical": sum(1 for v in mirror.values() if v["identical_to_commit"]),
            "missing": sorted(k for k, v in mirror.items() if not v["in_mirror"]),
        },
    }


def machine_state() -> dict:
    """Facts about this machine at probe time. They drift; tests do not pin them."""
    snap = MIRROR / "skills_snapshot"
    rad_name = "rad_reverse_physics_audit.py"
    out: dict = {"volatile": True}
    hashes = {}
    for name in ("rsi-gatekeeper-SKILL.md", "rsi-memory-loop-SKILL.md"):
        p = snap / name
        if p.exists():
            text = p.read_text(encoding="utf-8", errors="replace")
            hashes[name] = {
                "sha256_prefix": sha256_bytes(p.read_bytes())[:16],
                "has_item_6_reverse_physics": any(ln.startswith("6. **Reverse-Physics") for ln in text.splitlines()),
                "mentions_rad_script": rad_name in text,
                "mentions_reverse_physics_meta": "reverse_physics_meta" in text,
            }
    out["skills_snapshot"] = hashes
    gate_snap = snap / "rsi-gatekeeper-SKILL.md"
    target = sha256_bytes(gate_snap.read_bytes()) if gate_snap.exists() else None
    copies = sorted(WORKTREES_ROOT.glob("*/*/.agents/skills/rsi-gatekeeper/SKILL.md"))
    out["worktree_gatekeeper_copies"] = len(copies)
    out["worktree_gatekeeper_copies_matching_snapshot"] = sum(
        1 for p in copies if sha256_bytes(p.read_bytes()) == target)
    out["worktree_gatekeeper_copies_mentioning_rad_script"] = sum(
        1 for p in copies if rad_name in p.read_text(encoding="utf-8", errors="replace"))
    out["audit_worktree_has_dot_agents"] = (SHARED_WORKTREE / ".agents").exists()
    global_skill = Path.home() / ".local/share/openresearch/user-skills/global/rsi-gatekeeper/SKILL.md"
    out["global_gatekeeper_skill_found"] = global_skill.exists()
    out["global_gatekeeper_skill_mentions_of_rad_script"] = (
        global_skill.read_text(encoding="utf-8", errors="replace").count(rad_name) if global_skill.exists() else None)
    out["rad_script_present_on_main"] = RAD_REL in files_at(BASE, W12)
    gitfile = SHARED_WORKTREE / ".git"
    exclude_line = None
    if gitfile.is_file():
        gitdir = Path(gitfile.read_text().split("gitdir:", 1)[1].strip())
        exclude = gitdir.parent.parent / "info" / "exclude"
        if exclude.exists():
            for i, ln in enumerate(exclude.read_text().splitlines(), start=1):
                if ".agents" in ln:
                    exclude_line = i
                    break
    out["git_info_exclude_line_for_dot_agents"] = exclude_line
    return out


def cgit(clone: Path, *args: str, stdin: bytes | None = None) -> tuple[int, str]:
    """git inside a throwaway clone. Refuses anything under the worktrees directory."""
    real = str(Path(clone).resolve())
    if real.startswith(str(WORKTREES_ROOT)) or real == str(SHARED_WORKTREE):
        raise RuntimeError("refusing to run mutating git outside a throwaway clone")
    return run(["git", "-C", str(clone), "-c", "commit.gpgsign=false", *args], stdin=stdin)


SPARSE_SPLIT = ["/README.md", "/exploratory/README.md", "/paper2/README.md", "/" + TEX_REL, "/" + PDF_REL,
                "/" + W12 + "/"]


def make_clone(dest: Path, sparse: list[str] | None = None, bare: bool = False, at: str = BASE) -> None:
    args = ["git", "clone", "--quiet", "--bare" if bare else "--no-checkout", CLONE_SOURCE, str(dest)]
    rc, out = run(args)
    if rc != 0:
        raise RuntimeError("clone failed: " + out[-300:])
    cgit(dest, "remote", "set-url", "--push", "origin", "DISABLED_no_push")
    if not bare:
        cgit(dest, "sparse-checkout", "set", "--no-cone", *(sparse or SPARSE_SPLIT))
        rc, out = cgit(dest, "switch", "--quiet", "--detach", at)
        if rc != 0:
            raise RuntimeError("switch failed: " + out[-300:])


def split_blueprint(ctx: Ctx) -> dict:
    d = ctx.sub("split")
    clone = d / "clone"
    make_clone(clone)
    script = d / "blueprint_archive_form.sh"
    script.write_text(BLUEPRINT_SH, encoding="utf-8")
    rc, out = run(["bash", str(script), str(clone)])
    kv = dict(ln.split("=", 1) for ln in out.splitlines() if re.match(r"^[\w/.\-]+=", ln))
    parents = [v for k, v in kv.items() if k.startswith("parent_")]
    return {
        "returncode": rc,
        "branch_files": [int(kv.get("b1_files", -1)), int(kv.get("b2_files", -1)), int(kv.get("b3_files", -1))],
        "branch1_paths_outside_wave12": int(kv.get("b1_outside", -1)),
        "branch2_paths_outside_paper2": int(kv.get("b2_outside", -1)),
        "branch3_files": kv.get("b3_names", "").split(),
        "branch3_keeps_v6_map_line": int(kv.get("b3_v6_lines", -1)),
        "branch3_conflict_markers": int(kv.get("b3_conflict_markers", -1)),
        "all_three_parents_are_main": len(parents) == 3 and all(p == BASE for p in parents),
        "merged_tree": kv.get("merged_tree"),
        "threeway_tree_of_audited_commit_onto_main": kv.get("threeway_tree"),
        "lossless": bool(kv.get("merged_tree")) and kv.get("merged_tree") == kv.get("threeway_tree"),
        "union_files": int(kv.get("union_files", -1)),
        "working_tree_status_lines_after": int(kv.get("status_lines", -1)),
    }


def recipe_tests(ctx: Ctx) -> dict:
    d = ctx.sub("recipe")
    recipe_text = RECIPE.read_text(encoding="utf-8")
    code_lines = [ln for ln in recipe_text.splitlines() if not ln.lstrip().startswith("#")]
    code = "\n".join(code_lines)
    guard_pos = code.find('[ "$REPO_REAL" != "$SHARED_REAL" ]')
    first_git = min(p for p in (code.find("git -C"), code.find("git rev-parse")) if p >= 0)
    static = {
        "has_archive_form": 'G archive "$SRC" -- "${FILES[@]}" | tar -x -C "$REPO_REAL"' in code,
        "uses_path_restore_checkout": bool(re.search(r"\bcheckout\b", code)),
        "pushes_or_fetches": bool(re.search(r"\bG (push|fetch|pull)\b|git (push|fetch|pull)", code)),
        "mentions_quarantined_commit_guard": "QUARANTINED" in code,
        "shared_worktree_guard_precedes_first_git_command": 0 <= guard_pos < first_git,
        "default_exit_is_hold": "exit 3" in code and "AUDIT VERDICT: HOLD" in code,
    }

    work = d / "work"
    make_clone(work)
    rc_hold, out_hold = run(["bash", str(RECIPE), str(work)])
    branch_after_hold, _ = cgit(work, "show-ref", "--verify", "--quiet", "refs/heads/" + PICK_BRANCH)
    rc_apply, _ = run(["bash", str(RECIPE), str(work), "--override-hold"])
    _, changed = cgit(work, "diff", "--name-only", BASE, PICK_BRANCH)
    changed_files = sorted(ln for ln in changed.splitlines() if ln.strip())
    _, vs_src = cgit(work, "diff", "--name-only", SRC, PICK_BRANCH, "--", "paper2")
    _, tree_a = cgit(work, "rev-parse", PICK_BRANCH + "^{tree}")
    _, sub_a = cgit(work, "rev-parse", PICK_BRANCH + ":paper2")
    _, sub_src = cgit(work, "rev-parse", SRC + ":paper2")
    _, parent = cgit(work, "rev-parse", PICK_BRANCH + "^")
    _, status = cgit(work, "status", "--porcelain")
    rc_again, _ = run(["bash", str(RECIPE), str(work), "--override-hold"])
    rc_flag, _ = run(["bash", str(RECIPE), str(work), "--no-such-flag"])

    linked = d / "linked"
    cgit(work, "worktree", "add", "--quiet", "--no-checkout", "--detach", str(linked), BASE)
    rc_linked, out_linked = run(["bash", str(RECIPE), str(linked), "--override-hold"])

    bare = d / "bare.git"
    make_clone(bare, bare=True)
    rc_bare_noflag, _ = run(["bash", str(RECIPE), str(bare), "--override-hold"])
    rc_bare, _ = run(["bash", str(RECIPE), str(bare), "--override-hold", "--index-only"])
    _, tree_b = cgit(bare, "rev-parse", PICK_BRANCH + "^{tree}")

    plain = d / "not_a_repo"
    plain.mkdir()
    rc_plain, _ = run(["bash", str(RECIPE), str(plain)])

    # Shared-worktree guard: exercised through a copy whose path constant points at a throwaway
    # clone. The real script is never pointed at the shared worktree.
    guard_target = d / "guard_target"
    make_clone(guard_target)
    patched = d / "recipe_patched_guard.sh"
    marker = 'SHARED_WORKTREE="' + str(SHARED_WORKTREE) + '"'
    patched.write_text(recipe_text.replace(marker, 'SHARED_WORKTREE="' + str(guard_target) + '"'),
                       encoding="utf-8")
    rc_guard, out_guard = run(["bash", str(patched), str(guard_target), "--override-hold"])
    guard_branch, _ = cgit(guard_target, "show-ref", "--verify", "--quiet", "refs/heads/" + PICK_BRANCH)

    return {
        "static": static,
        "shared_worktree_constant_found_in_recipe": marker in recipe_text,
        "default_run_returncode": rc_hold,
        "default_run_prints_hold": "AUDIT VERDICT: HOLD" in out_hold,
        "default_run_warns_about_dangling_lean_path": "WARNING" in out_hold and "452" in out_hold,
        "branch_exists_after_default_run": branch_after_hold == 0,
        "apply_returncode": rc_apply,
        "apply_changed_files": changed_files,
        "apply_paths_outside_paper2": sum(1 for f in changed_files if not f.startswith("paper2/")),
        "apply_paper2_differs_from_audited_commit": bool(vs_src.strip()),
        "apply_tree": tree_a.strip(),
        "apply_paper2_subtree": sub_a.strip(),
        "audited_paper2_subtree": sub_src.strip(),
        "apply_parent_is_main": parent.strip() == BASE,
        "apply_status_lines_after": len([ln for ln in status.splitlines() if ln.strip()]),
        "second_run_returncode": rc_again,
        "unknown_flag_returncode": rc_flag,
        "linked_worktree_returncode": rc_linked,
        "linked_worktree_message_ok": "linked git worktree" in out_linked,
        "bare_without_index_only_returncode": rc_bare_noflag,
        "bare_index_only_returncode": rc_bare,
        "bare_index_only_tree": tree_b.strip(),
        "both_forms_give_same_tree": bool(tree_a.strip()) and tree_a.strip() == tree_b.strip(),
        "non_repository_returncode": rc_plain,
        "shared_worktree_guard_returncode_on_patched_copy": rc_guard,
        "shared_worktree_guard_message_ok": "shared audit worktree" in out_guard,
        "shared_worktree_guard_left_no_branch": guard_branch != 0,
    }


def probe_split_and_recipe(ctx: Ctx) -> dict:
    return {"clone_source_is_user_checkout_read_only": True, "pushes": 0,
            "split_blueprint": split_blueprint(ctx), "recipe": recipe_tests(ctx)}


# ----------------------------------------------------------------------------------------------
# Assembly
# ----------------------------------------------------------------------------------------------
def severity_counts() -> dict:
    out: dict[str, int] = {}
    for _id, sev in FINDINGS:
        out[sev] = out.get(sev, 0) + 1
    return out


def assert_clean_json(text: str) -> None:
    if BANNED_TOKEN in text.lower():
        raise RuntimeError("banned token found in results")
    if str(tempfile.gettempdir()) in text or "/private/" in text:
        raise RuntimeError("temporary path leaked into results")
    json.loads(text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))


def build_results(with_pdf: bool = True, with_clones: bool = True) -> dict:
    ctx = Ctx()
    try:
        results = {
            "meta": {
                "audited_commit": SRC, "main": BASE, "stale_base": OLD, "audit_worktree_head": AUDIT_HEAD,
                "lean_version": "4.36.0", "shared_worktree_git_verbs": list(_SHARED_GIT_VERBS),
                "compute": "local CPU only; no GPU, no Modal, no network",
                "findings": [{"id": i, "severity": s} for i, s in FINDINGS],
                "severity_counts": severity_counts(),
                "paper2_only_recipe_verdict": RECIPE_VERDICT,
                "lead_auditor_citation_findings_not_counted": ["CIT-1", "CIT-2", "CIT-3", "CIT-4", "CIT-5"],
            },
            "lean": probe_lean(ctx),
            "python": probe_python(ctx),
            "paper2": probe_paper2(ctx, with_pdf=with_pdf),
            "hygiene": probe_hygiene(),
            "machine_state": machine_state(),
        }
        if with_clones:
            results["split_and_recipe"] = probe_split_and_recipe(ctx)
        return results
    finally:
        ctx.close()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ingest-suite-logs", nargs=2, metavar=("EXPORT_DIR", "GIT_DIR"))
    ap.add_argument("--run-paper2-suite", action="store_true")
    ap.add_argument("--suite-steps", nargs="*", default=None,
                    help="with --run-paper2-suite: run only these step names and print, do not write")
    ap.add_argument("--skip-pdf", action="store_true")
    ap.add_argument("--skip-clones", action="store_true")
    args = ap.parse_args()

    if args.ingest_suite_logs:
        rec = ingest_suite_logs(Path(args.ingest_suite_logs[0]), Path(args.ingest_suite_logs[1]))
        print("wrote", SUITE_RECORD_JSON.name, "steps:", len(rec["exported_tree"]), "+", len(rec["git_checkout"]))
        return 0
    if args.run_paper2_suite:
        rec = run_paper2_suite(only=args.suite_steps)
        print(json.dumps({k: rec[k] for k in ("exported_tree", "git_checkout")}, indent=1, sort_keys=True))
        return 0

    results = build_results(with_pdf=not args.skip_pdf, with_clones=not args.skip_clones)
    text = json.dumps(results, indent=2, sort_keys=True, allow_nan=False) + "\n"
    assert_clean_json(text)
    RESULTS_JSON.write_text(text, encoding="utf-8")
    lean, py = results["lean"], results["python"]
    print(f"lean: rc={lean['base']['compile']['returncode']} warnings={lean['base']['compile']['warning_count']} "
          f"axiom_lines={lean['base']['compile']['print_axioms_lines']} "
          f"probes={lean['auditor_probes']['probes_with_axiom_report']}/{lean['auditor_probes']['probe_count']} "
          f"mutations_rejected={lean['mutations_rejected']}/{lean['mutations_total']}")
    print(f"python: total_public={py['rad_cli']['total_public']} files={py['rad_cli']['total_files']} "
          f"R_cross={py['independent_numbers']['R_cross_bit_per_planck_volume']:.10f} "
          f"negative_controls_that_can_fail={py['negative_controls']['controls_that_can_fail']}")
    print(f"findings: {results['meta']['severity_counts']} verdict={RECIPE_VERDICT}")
    print("wrote", RESULTS_JSON.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
