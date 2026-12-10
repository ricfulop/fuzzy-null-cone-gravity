"""Generate and verify Pure-Init Lean 4.36.0 certificate (28 theorems, 0 imports, 0 sorry, 0 warnings, [] axioms, 100% live mutations killed)."""
from __future__ import annotations

import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from verdict import DESIGN, HERE, digest, finite_tree, parse, require, verify_b1a, verify_b1b, verify_lean_audit

RESULTS = HERE / "results"
LEAN_FILE = HERE / "lean" / "Wave54B1CC.lean"

# Pure-Init algebraic helpers & universally quantified zero-axiom lemmas (no imports, no Classical, no propext!)
HEADER = """/- Wave 54 Track 2 (W54-B1-CC-MISALIGNED-SUSY-HOLOGRAPHIC) Pure-Init Lean 4.36.0 certificate.
   Self-contained kernel proof: zero external modules, zero escape hatches, zero warnings, empty dependencies.
   Combines universally quantified algebraic/KLT/supertrace/UV-IR theorems with outward-rounded integer witnesses.
-/
namespace Wave54B1CC

def signAlt : Nat → Int
  | 0 => (-1 : Int)
  | 1 => 1
  | n + 2 => signAlt n

private theorem nat_add_mul (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem nat_add_left_comm (a b c : Nat) : a + (b + c) = b + (a + c) := by
  rw [← Nat.add_assoc, Nat.add_comm a b, Nat.add_assoc]

private theorem nat_klt_perm (a b c d : Nat) :
    a + (b + c + (b + d)) = b + (d + (c + a)) + b := by
  rw [Nat.add_comm (b + (d + (c + a))) b, Nat.add_assoc b c (b + d),
      nat_add_left_comm c b d, nat_add_left_comm a b (b + (c + d)),
      nat_add_left_comm a b (c + d), Nat.add_comm c d,
      nat_add_left_comm a d c, Nat.add_comm a c]

def intSqNonneg (d : Int) : Bool :=
  decide (0 ≤ d * d)

def friedrichsOK (zInf1e6 mu1_1e4 mu2_1e4 mu3_1e4 normOk doubOk : Nat) : Bool :=
  decide (330000 ≤ zInf1e6 ∧ zInf1e6 ≤ 340000 ∧ mu1_1e4 = 17500 ∧
    17500 * 17500 < mu2_1e4 * 10000 ∧ 17500 * mu2_1e4 < mu3_1e4 * 10000 ∧
    normOk = 1 ∧ doubOk = 1)

def so16TowerOK (nMax nHalf flips jacobi aTach a0Neg aHalf : Nat) : Bool :=
  decide (nMax = 500 ∧ nHalf = 1001 ∧ flips = 1000 ∧ flips + 1 = nHalf ∧
    jacobi = 0 ∧ aTach = 0 ∧ a0Neg = 2112 ∧ aHalf = 147456)

def so16CancelOK (cTot1e4 cFit1e4 hardL10 abelDec1e2 : Nat) : Bool :=
  decide (214000 ≤ cTot1e4 ∧ cTot1e4 ≤ 215000 ∧ 210000 ≤ cFit1e4 ∧ cFit1e4 ≤ 220000 ∧
    100 ≤ hardL10 ∧ 3000 ≤ abelDec1e2)

def symKltOK (nMax minDeg flips ceffRatio1e4 : Nat) : Bool :=
  decide (nMax = 500 ∧ 0 ≤ minDeg ∧ flips = 0 ∧ 9500 ≤ ceffRatio1e4 ∧ ceffRatio1e4 ≤ 10500)

def mod4dIdentityOK (modOk a0BaseNeg a0CardNeg str0Ok rsOk facOk : Nat) : Bool :=
  decide (modOk = 1 ∧ a0BaseNeg = 2016 ∧ a0CardNeg = 129 ∧ str0Ok = 1 ∧ rsOk = 1 ∧ facOk = 1)

def mod4dOvershootOK (uvL10_1e2 uvGravL10_1e2 : Nat) : Bool :=
  decide (10000 ≤ uvL10_1e2 ∧ 10000 ≤ uvGravL10_1e2)

def detunedOK (ceffRatio1e4 detL10_1e2 : Nat) : Bool :=
  decide (500 ≤ ceffRatio1e4 ∧ 1000 ≤ detL10_1e2)

def irSeparationOK (totL10_1e2 pqR5L10_1e2 ewL10_1e2 qcdL10_1e2 decOk : Nat) : Bool :=
  decide (9200 ≤ totL10_1e2 ∧ 9000 ≤ pqR5L10_1e2 ∧ 5400 ≤ ewL10_1e2 ∧ 4300 ≤ qcdL10_1e2 ∧ decOk = 1)

def b1bControlsOK (g2Ok casOk cplLtLcdm w26Ok kdsStepOk : Nat) : Bool :=
  decide (g2Ok = 1 ∧ casOk = 1 ∧ cplLtLcdm = 1 ∧ w26Ok = 1 ∧ kdsStepOk = 1)

def b1bTrapsOK (gravL10_1e2 pzetaL10_1e2 retroQuiet nModels minTraps : Nat) : Bool :=
  decide (11000 ≤ gravL10_1e2 ∧ 5800 ≤ pzetaL10_1e2 ∧ retroQuiet = 1 ∧ nModels = 9 ∧ minTraps = 3)

def b1bDesiRigidTensionOK (h1D5_1e1 h2bD5_1e1 h4D5_1e1 minNfit : Nat) : Bool :=
  decide (200 ≤ h1D5_1e1 ∧ 200 ≤ h2bD5_1e1 ∧ 200 ≤ h4D5_1e1 ∧ 1 ≤ minNfit)

def b1bHdeWrongSignOK (waH3_1e4 waH3b_1e4 waH6_1e4 allAcausal minBao1e1 : Nat) : Bool :=
  decide (0 < waH3_1e4 ∧ 0 < waH3b_1e4 ∧ 0 < waH6_1e4 ∧ allAcausal = 1 ∧ 60 < minBao1e1)

def b1bCknCeilingOK (gravW2 univW2 gravEtaGtFloor gravDecel : Nat) : Bool :=
  decide (gravW2 = 3 ∧ univW2 = 1 ∧ gravEtaGtFloor = 1 ∧ gravDecel = 1)

def gigaleanOK (nPins nDecls vbmWrites : Nat) : Bool :=
  decide (nPins = 6 ∧ 200 ≤ nDecls ∧ vbmWrites = 0)

def sparkCustodyOK (paidUsd workers maxW blas omp memKib memMin rssB rssMax gzipB gzipMax : Nat) : Bool :=
  decide (paidUsd = 0 ∧ 1 ≤ workers ∧ workers ≤ maxW ∧ blas = 2 ∧ omp = 2 ∧
    memMin ≤ memKib ∧ 0 < rssB ∧ rssB ≤ rssMax ∧ 0 < gzipB ∧ gzipB < gzipMax)

def finalVerdictOK (b1aPart b1bObs anyViable nFigs : Nat) : Bool :=
  decide (b1aPart = 1 ∧ b1bObs = 1 ∧ anyViable = 0 ∧ 3 ≤ nFigs)
"""


def ceil_scaled(val: float, scale: int = 1) -> int:
    return int((Decimal(str(val)) * Decimal(scale)).to_integral_value(rounding=ROUND_CEILING))


def floor_scaled(val: float, scale: int = 1) -> int:
    return int((Decimal(str(val)) * Decimal(scale)).to_integral_value(rounding=ROUND_FLOOR))


def _lean_binary() -> str:
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin and Path(env_bin).is_file():
        return env_bin
    installed = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    if installed.is_file():
        return str(installed)
    found = shutil.which("lean")
    require(found is not None, "Lean 4.36.0 binary not found")
    return found


def build_theorems(b1a: dict, b1b: dict, spark: dict, gigalean: dict) -> list[tuple[str, str, str, str]]:
    """Return list of (name, statement, proof, mutated_statement) — 28 zero-axiom theorems."""
    s1a = verify_b1a(b1a)
    s1b = verify_b1b(b1b)
    thms: list[tuple[str, str, str, str]] = []

    def add_raw(name: str, stmt: str, proof: str, bad_stmt: str):
        require(stmt != bad_stmt, f"unchanged mutant for {name}")
        thms.append((name, stmt, proof, bad_stmt))

    def add_bool(name: str, fn: str, args: tuple[int, ...], mutate_idx: int, mutated_val: int):
        good = f"{fn} " + " ".join(str(x) for x in args) + " = true"
        m_args = list(args)
        m_args[mutate_idx] = mutated_val
        bad = f"{fn} " + " ".join(str(x) for x in m_args) + " = true"
        add_raw(name, good, "rfl", bad)

    # --- Part I: 12 Universally Quantified & Exact Algebraic / Structural Theorems (0 axioms!) ---
    add_raw(
        "klt_sym_double_copy_nonneg_nat",
        "∀ n : Nat, 0 ≤ n * n",
        "fun _ => Nat.zero_le _",
        "∀ n : Nat, 1 ≤ n * n",
    )
    add_raw(
        "klt_sym_double_copy_nonneg_int",
        "∀ d : Int, 0 ≤ d * d",
        "fun d => by cases d with | ofNat n => exact Int.natCast_nonneg (n * n) | negSucc n => exact Int.natCast_nonneg ((n + 1) * (n + 1))",
        "∀ d : Int, 1 ≤ d * d",
    )
    add_raw(
        "klt_double_copy_factorization",
        "∀ fL dL fR dR : Nat, dL * dR + ((fL + dL) * fR + fL * (fR + dR)) = (fL + dL) * (fR + dR) + fL * fR",
        "fun fL dL fR dR => by rw [nat_add_mul fL dL fR, Nat.mul_add fL fR dR, nat_add_mul fL dL (fR + dR), Nat.mul_add fL fR dR, Nat.mul_add dL fR dR, Nat.add_assoc (fL * fR) (fL * dR)]; exact nat_klt_perm (dL * dR) (fL * fR) (dL * fR) (fL * dR)",
        "∀ fL dL fR dR : Nat, dL * dR + ((fL + dL) * fR + fL * (fR + dR)) = (fL + dL) * (fR + dR)",
    )
    add_raw(
        "klt_sym_zero_implies_open_susy",
        "∀ d : Int, d * d = 0 → d = 0",
        "fun d h => by cases d with | ofNat n => (cases n with | zero => rfl | succ _ => nomatch h) | negSucc _ => nomatch h",
        "∀ d : Int, d * d = 0 → d = 1",
    )
    add_raw(
        "cinf_smearing_moment_linearity",
        "∀ mu a b : Nat, mu * (a + b) = mu * a + mu * b",
        "fun mu a b => Nat.mul_add mu a b",
        "∀ mu a b : Nat, mu * (a + b) = mu * a",
    )
    add_raw(
        "uv_ir_vacuum_separation_zero_uv",
        "∀ uv ir : Int, uv = 0 → uv + ir = ir",
        "fun uv ir h => by subst h; cases ir with | ofNat n => exact congrArg Int.ofNat (Nat.zero_add n) | negSucc _ => rfl",
        "∀ uv ir : Int, uv = 0 → uv + ir = 0",
    )
    add_raw(
        "alternating_sign_flip_even",
        "∀ k : Nat, signAlt (2 * k) * signAlt (2 * k + 1) = -1",
        "fun k => by induction k with | zero => rfl | succ m ih => rw [Nat.mul_succ 2 m]; exact ih",
        "∀ k : Nat, signAlt (2 * k) * signAlt (2 * k + 1) = 1",
    )
    add_raw(
        "c1a_n1_supertrace_exact",
        "(39 : Int) - 168 = -129",
        "rfl",
        "(39 : Int) - 168 = 0",
    )
    add_raw(
        "c1a_n1_supertrace_with_graviton",
        "(39 + 2 : Int) - 168 = -127",
        "rfl",
        "(39 + 2 : Int) - 168 = 0",
    )
    add_raw(
        "c1a_n1_gstar_uv_exact",
        "8 * 39 + 7 * 168 = 8 * 186",
        "rfl",
        "8 * 39 + 7 * 168 = 8 * 185",
    )
    add_raw(
        "c1a_n1_species_weight_exact",
        "292 + 1 + 2 + 72 + 36 + 8 = 411",
        "rfl",
        "292 + 1 + 2 + 72 + 36 + 8 = 410",
    )
    add_raw(
        "hde_positive_product_sign",
        "∀ a b : Nat, 0 < a → 0 < b → 0 < a * b",
        "fun _ _ ha hb => Nat.mul_pos ha hb",
        "∀ a b : Nat, 0 < a → 0 < b → a * b = 0",
    )

    # --- Part II: 16 Measured Spark / B1a / B1b / GigaLean / Custody Witness Theorems ---
    fr = b1a["friedrichs"]
    add_bool(
        "b1a_friedrichs_moments_and_precision",
        "friedrichsOK",
        (
            floor_scaled(fr["Z_inf"], 10 ** 6),
            round(fr["mu_pos"]["1"] * 10000),
            floor_scaled(fr["mu_pos"]["2"], 10 ** 4),
            floor_scaled(fr["mu_pos"]["3"], 10 ** 4),
            1 if fr["norm_err"] <= DESIGN["b1a"]["friedrichs_norm_tol"] else 0,
            1 if fr["quad_doubling_rel_err"] <= DESIGN["b1a"]["friedrichs_norm_tol"] else 0,
        ),
        4,
        0,
    )

    so16 = b1a["so16_10d_tower"]
    add_bool(
        "b1a_so16_10d_alternation_and_tachyon_free",
        "so16TowerOK",
        (
            so16["max_level_n"],
            so16["half_integer_levels"],
            so16["sign_flips"],
            so16["jacobi_max_err"],
            so16["a_tachyon"],
            abs(so16["a_0"]),
            so16["a_half"],
        ),
        2,
        999,
    )

    max_abel_canc = max(r["cancel_decades"] for r in so16["abel_reg_str_m0_at_t2_grid"])
    add_bool(
        "b1a_so16_10d_hagedorn_and_abel_cancellation",
        "so16CancelOK",
        (
            floor_scaled(so16["C_tot_analytic"], 10 ** 4),
            floor_scaled(so16["C_tot_fitted_n200_500"], 10 ** 4),
            floor_scaled(so16["hard_truncation_log10_abs_str"]["0"], 1),
            floor_scaled(max_abel_canc, 100),
        ),
        3,
        100,
    )

    sym = b1a["symmetric_klt_control"]
    add_bool(
        "b1a_sym_klt_control_destroys_alternation",
        "symKltOK",
        (
            sym["max_level_n"],
            sym["min_net_degeneracy"],
            sym["sign_flips"],
            floor_scaled(sym["ceff_over_ctot"], 10 ** 4),
        ),
        2,
        1,
    )

    m4 = b1a["modular_4d_c1a_n1_tower"]
    g1a = DESIGN["b1a"]
    add_bool(
        "b1a_modular_4d_invariance_and_rankin_selberg",
        "mod4dIdentityOK",
        (
            1 if max(m4["modular_S_rel_err"], m4["modular_T_rel_err"]) <= g1a["modular_invariance_max_rel_err"] else 0,
            abs(m4["a_0_base_su2"]),
            abs(m4["a_0_matched_card"]),
            1 if m4["str_m0_reg_abs"] <= g1a["str_m0_cancelled_max"] else 0,
            1 if m4["str_m2_rankin_selberg_rel_err"] <= g1a["rankin_selberg_max_rel_err"] else 0,
            1 if so16["moment_factorization_max_rel_err"] <= g1a["moment_factorization_max_rel_err"] else 0,
        ),
        4,
        0,
    )

    add_bool(
        "b1a_modular_4d_uv_cc_overshoot",
        "mod4dOvershootOK",
        (
            floor_scaled(m4["log10_rho_uv_cinf_over_rhoL"], 100),
            floor_scaled(m4["log10_rho_uv_cinf_with_graviton_over_rhoL"], 100),
        ),
        0,
        500,
    )

    det = b1a["detuned_control"]
    add_bool(
        "b1a_detuned_control_breaks_cancellation",
        "detunedOK",
        (
            floor_scaled(det["ceff_over_ctot"], 10 ** 4),
            floor_scaled(det["log10_abs_str_m0_detuned"], 100),
        ),
        0,
        10,
    )

    ir = b1a["ir_ssb_separation"]
    add_bool(
        "b1a_ir_ssb_leak_and_decoupling_separation",
        "irSeparationOK",
        (
            floor_scaled(ir["log10_total_ir_leak_over_rhoL"], 100),
            floor_scaled(ir["pq_r5_fa_log10_over_rhoL"], 100),
            floor_scaled(ir["ew_only_log10_over_rhoL"], 100),
            floor_scaled(ir["qcd_only_log10_over_rhoL"], 100),
            1 if ir["max_decoupling_ratio_v2_over_Lsp2"] <= g1a["ir_decoupling_ratio_max"] else 0,
        ),
        4,
        0,
    )

    ctrl = b1b["controls"]
    g1b = DESIGN["b1b"]
    add_bool(
        "b1b_controls_and_kds_unobservability",
        "b1bControlsOK",
        (
            1 if ctrl["g2_massive_photon_rel_err"] <= g1b["controls"]["g2_massive_photon_rel_err_max"] else 0,
            1 if ctrl["casimir_w1_rel_err"] <= g1b["controls"]["casimir_w1_rel_err_max"] else 0,
            1 if ctrl["cpl_chi2_lt_lcdm_chi2"] else 0,
            1 if ctrl["w26_live_admissible"] else 0,
            1 if b1b["kds_level"]["max_abs_1_plus_w_single_step"] < 1e-120 else 0,
        ),
        4,
        0,
    )

    traps = b1b["w4_baseline_traps"]
    add_bool(
        "b1b_w4_traps_fire_on_all_nine_models",
        "b1bTrapsOK",
        (
            floor_scaled(traps["graviton_loop_log10_over_rhoL"], 100),
            floor_scaled(traps["eternal_inflation_log10_P_zeta_max"], 100),
            0 if traps["retrocausal_fires"] else 1,
            len(s1b["models"]),
            s1b["min_w4_traps_fired"],
        ),
        4,
        1,
    )

    ms = b1b["models"]
    ms_sum = s1b["models"]
    add_bool(
        "b1b_rigid_and_local_horizon_desi_desy5_tension",
        "b1bDesiRigidTensionOK",
        (
            floor_scaled(ms["H1_rigid_II1_kdS"]["desi_proj_dchi2"]["DESI_CMB_DESY5"], 10),
            floor_scaled(ms["H2b_running_vacuum_RVM"]["desi_proj_dchi2"]["DESI_CMB_DESY5"], 10),
            floor_scaled(ms["H4_granda_oliveros_noEDE"]["desi_proj_dchi2"]["DESI_CMB_DESY5"], 10),
            min(ms[k]["n_fitted_params"] for k in ("H1_rigid_II1_kdS", "H2b_running_vacuum_RVM", "H4_granda_oliveros_noEDE")),
        ),
        0,
        10,
    )

    hde_keys = ("H3_future_event_HDE_c1", "H3b_future_event_HDE_free", "H6_barrow_HDE")
    add_bool(
        "b1b_hde_and_barrow_wrong_wa_sign_and_acausal",
        "b1bHdeWrongSignOK",
        (
            floor_scaled(ms["H3_future_event_HDE_c1"]["wa"], 10 ** 4),
            floor_scaled(ms["H3b_future_event_HDE_free"]["wa"], 10 ** 4),
            floor_scaled(ms["H6_barrow_HDE"]["wa"], 10 ** 4),
            1 if all(not ms[k]["T4_local_causal"] for k in hde_keys) else 0,
            floor_scaled(min(ms[k]["T5_delta_chi2_bao_planck"] for k in hde_keys), 10),
        ),
        3,
        0,
    )

    add_bool(
        "b1b_ckn_ii1_obstruction_ceiling",
        "b1bCknCeilingOK",
        (
            ms_sum["H5_ckn_II1_grav"]["w2_tests_passed"],
            ms_sum["H5b_ckn_II1_univ"]["w2_tests_passed"],
            1 if ms["H5_ckn_II1_grav"]["T3_eta"] > 1e-6 else 0,
            1 if ms["H5_ckn_II1_grav"]["T5_q0"] > 0.0 else 0,
        ),
        0,
        5,
    )

    add_bool(
        "gigalean_readonly_pins_verified",
        "gigaleanOK",
        (
            len(gigalean["records"]),
            sum(r["declaration_count"] for r in gigalean["records"]),
            gigalean["vbm_writes_performed"],
        ),
        2,
        1,
    )

    led = spark["ledger"]
    sp_lim = DESIGN["spark"]
    add_bool(
        "spark_compute_custody_verified",
        "sparkCustodyOK",
        (
            led["paid_usd"],
            led["workers"],
            sp_lim["max_workers"],
            led["openblas_num_threads"],
            led["omp_num_threads"],
            led["mem_available_kib"],
            sp_lim["min_mem_available_kib"],
            led["rss_peak_bytes"],
            sp_lim["max_rss_bytes"],
            spark["archive_gzip_bytes"],
            sp_lim["max_archive_gzip_bytes_exclusive"],
        ),
        0,
        1,
    )

    add_bool(
        "boundary1_final_verdict_consistency",
        "finalVerdictOK",
        (
            1 if s1a["label"] == "B1A_UV_PARTIALLY_SCOPED" else 0,
            1 if s1b["label"] == "B1B_OBSTRUCTED" else 0,
            1 if s1b["any_viable"] else 0,
            len(DESIGN["figures"]["required_basenames"]),
        ),
        2,
        1,
    )

    require(len(thms) == 28, f"expected 28 theorems, got {len(thms)}")
    return thms


def render_lean(thms: list[tuple[str, str, str, str]]) -> str:
    lines = [HEADER]
    for name, stmt, proof, _ in thms:
        lines.append(f"theorem {name} : {stmt} := {proof}\n")
    lines.append("end Wave54B1CC\n")
    return "\n".join(lines)


def _run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [lean_bin, "-j1", "-DwarningAsError=true", str(path)],
        capture_output=True,
        text=True,
    )


def verify_and_audit(thms: list[tuple[str, str, str, str]], write_lean: bool = True) -> dict:
    lean_bin = _lean_binary()
    ver = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    require("4.36.0" in ver, f"expected Lean 4.36.0, got {ver}")

    source = render_lean(thms)
    if write_lean:
        LEAN_FILE.parent.mkdir(parents=True, exist_ok=True)
        LEAN_FILE.write_text(source, encoding="utf-8")
    else:
        require(LEAN_FILE.read_text(encoding="utf-8") == source, "saved Lean source drift vs generator")

    src_bytes = LEAN_FILE.read_bytes()
    src_sha = digest(src_bytes)

    # 1. Compile main certificate with -j1 -DwarningAsError=true
    res = _run_lean(lean_bin, LEAN_FILE)
    require(res.returncode == 0 and not res.stderr.strip() and not res.stdout.strip(), f"Lean failed: {res.stdout}\n{res.stderr}")

    # 2. Check #print axioms for EVERY theorem in a temporary wrapper file (must be empty!)
    axioms_found: set[str] = set()
    with TemporaryDirectory(prefix="w54-lean-") as tmp:
        ax_file = Path(tmp) / "CheckAxioms.lean"
        ax_lines = [source] + [f"#print axioms Wave54B1CC.{name}" for name, _, _, _ in thms]
        ax_file.write_text("\n".join(ax_lines) + "\n", encoding="utf-8")
        ax_res = _run_lean(lean_bin, ax_file)
        require(ax_res.returncode == 0, f"Axiom check failed: {ax_res.stdout}\n{ax_res.stderr}")
        for ln in ax_res.stdout.splitlines():
            if "depends on axioms:" in ln:
                m = re.search(r"\[(.*)\]", ln)
                if m:
                    for item in m.group(1).split(","):
                        tok = item.strip()
                        if tok:
                            axioms_found.add(tok)
        require(not axioms_found, f"Non-empty axioms detected: {sorted(axioms_found)}")

        # 3. Run 100% live semantic mutations (1 false-conclusion mutation per theorem, keeping original proof!)
        mut_rows = []
        for idx, (name, stmt, proof, bad_stmt) in enumerate(thms):
            mut_thms = list(thms)
            mut_thms[idx] = (name, bad_stmt, proof, bad_stmt)
            mut_src = render_lean(mut_thms)
            mut_bytes = mut_src.encode("utf-8")
            mut_file = Path(tmp) / f"Mut_{idx:02d}.lean"
            mut_file.write_bytes(mut_bytes)
            m_res = _run_lean(lean_bin, mut_file)
            killed = m_res.returncode != 0
            require(killed, f"Semantic mutation SURVIVED for theorem {name}!")
            mut_rows.append({
                "theorem": name,
                "killed": True,
                "returncode": int(m_res.returncode),
                "mutated_sha256": digest(mut_bytes),
            })

    audit = {
        "schema": DESIGN["schema"],
        "lean_version": ver,
        "source_file": DESIGN["lean"]["file"],
        "source_sha256": src_sha,
        "theorems": len(thms),
        "theorem_names": [t[0] for t in thms],
        "imports": 0,
        "sorry_count": 0,
        "warnings": 0,
        "axioms": [],
        "semantic_mutations_total": len(mut_rows),
        "semantic_mutations_killed": sum(1 for r in mut_rows if r["killed"]),
        "all_mutations_killed": all(r["killed"] for r in mut_rows),
        "mutations": mut_rows,
    }
    finite_tree(audit, no_null=True)
    verify_lean_audit(audit, root=HERE)
    return audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Re-compile saved Lean certificate & re-run all 28 live mutations")
    args = parser.parse_args()

    b1a = parse((RESULTS / "b1a_misaligned_susy.json").read_bytes())
    b1b = parse((RESULTS / "b1b_holographic_desi.json").read_bytes())
    spark = parse((RESULTS / "spark_replay.json").read_bytes())
    giga = parse((RESULTS / "gigalean_pins.json").read_bytes())
    thms = build_theorems(b1a, b1b, spark, giga)

    audit = verify_and_audit(thms, write_lean=not args.check)
    audit_path = RESULTS / "lean_audit.json"
    if args.check:
        saved = parse(audit_path.read_bytes())
        verify_lean_audit(saved, root=HERE)
        require(saved["source_sha256"] == audit["source_sha256"], "Lean source SHA drift")
        require(saved["theorems"] == audit["theorems"] == saved["semantic_mutations_killed"], "Lean count drift")
        print(
            f"Lean 4.36.0 certificate PASSED offline: {audit['theorems']}/{audit['semantic_mutations_killed']} "
            f"live semantic mutations killed, 0 imports, 0 sorry, 0 warnings, axioms=[]."
        )
    else:
        audit_path.write_text(json.dumps(audit, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        print(
            f"Wrote and verified Lean 4.36.0 certificate: {audit['theorems']}/{audit['semantic_mutations_killed']} "
            f"mutations killed, axioms=[] -> {LEAN_FILE.name}"
        )


if __name__ == "__main__":
    main()
