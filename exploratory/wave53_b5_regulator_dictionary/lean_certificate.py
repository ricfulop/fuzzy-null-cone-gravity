"""Generate and audit the pure-Init Lean 4.36.0 formal certificate (zero axioms, 100% mutation kill)."""
from __future__ import annotations

import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from verdict import GATE, HERE, canonical, digest, parse, require

RESULTS = HERE / "results"
LEAN_DIR = HERE / "lean"
LEAN_FILE = LEAN_DIR / "Wave53B5RegulatorDict.lean"
OUT = RESULTS / "lean_audit.json"


HEADER = """/-
  Wave 53 Track 3 (W53-B5-REGULATOR-DICTIONARY):
  Pure-Init Lean 4.36.0 formal certificate for the Four-Regulator Matching
  Dictionary and Non-Conflation Theorem Suite (R1, R2, R3, R4).
  Zero external imports, zero unfinished proofs, zero warnings, strictly empty axioms.
-/
namespace Wave53B5RegulatorDict

inductive RegId where
  | R1 | R2 | R3 | R4
  deriving DecidableEq

structure RegSig where
  massDim : Int
  flowSign : Int
  preservesHigherProd : Bool
  isAreaLevel : Bool
  deriving DecidableEq

def regSig : RegId → RegSig
  | .R1 => { massDim := 0, flowSign := 0, preservesHigherProd := true, isAreaLevel := false }
  | .R2 => { massDim := 0, flowSign := 0, preservesHigherProd := false, isAreaLevel := false }
  | .R3 => { massDim := 1, flowSign := 1, preservesHigherProd := false, isAreaLevel := false }
  | .R4 => { massDim := 0, flowSign := -2, preservesHigherProd := false, isAreaLevel := true }

def pythNormSq (p2 q2 cross : Int) : Int := p2 + 2 * cross + q2

/-- Pure structural Euclidean division on Nat (zero WellFounded / propext axioms). -/
def divModStep (m : Nat) : Nat → Nat × Nat
  | 0 => (0, 0)
  | n + 1 =>
    let qr := divModStep m n
    if qr.2 + 1 < m then (qr.1, qr.2 + 1) else (qr.1 + 1, 0)

def floorDiv (L m : Nat) : Nat := (divModStep m L).1

/-- Exact rational Pythagorean deficit check:
    fn/fd = pn/pd + mn/md, mn > 0, and (mn/md)/(fn/fd) = rn/rd. -/
def pythFracOK (fn fd pn pd mn md rn rd : Nat) : Bool :=
  decide (0 < fn ∧ 0 < fd ∧ 0 < pd ∧ 0 < mn ∧ 0 < md ∧ 0 < rn ∧ 0 < rd ∧
    fn * pd * md = (pn * md + mn * pd) * fd ∧
    mn * fd * rd = rn * md * fn)

/-- Exact spin-2 quartic crossing check: R1 full agrees across s=0 and s=4,
    both channels obey Pythagorean decomposition, and R2 s=4 missing fraction
    strictly exceeds s=0 missing fraction. -/
def spin2CrossingOK (fn fd p0n p0d m0n m0d r0n r0d p4n p4d m4n m4d r4n r4d : Nat) : Bool :=
  decide (0 < fn ∧ 0 < fd ∧ 0 < p0d ∧ 0 < m0n ∧ 0 < m0d ∧ 0 < r0n ∧ 0 < r0d ∧
    0 < p4d ∧ 0 < m4n ∧ 0 < m4d ∧ 0 < r4n ∧ 0 < r4d ∧
    fn * p0d * m0d = (p0n * m0d + m0n * p0d) * fd ∧
    m0n * fd * r0d = r0n * m0d * fn ∧
    fn * p4d * m4d = (p4n * m4d + m4n * p4d) * fd ∧
    m4n * fd * r4d = r4n * m4d * fn ∧
    r0n * r4d < r4n * r0d)

/-- Exact sharpness witness check: d = L / halfOrder + 1 ≤ L, halfOrder * d > L,
    and exact missing squared residual rn/rd > 0. -/
def sharpnessOK (L halfOrder d rn rd : Nat) : Bool :=
  decide (0 < halfOrder ∧ d = L / halfOrder + 1 ∧ d ≤ L ∧ L < halfOrder * d ∧ 0 < rn ∧ 0 < rd ∧ rn ≤ rd)

/-- Exact signed rational difference check: a1/b1 - a2/b2 = dn/dd. -/
def ratDiffOK (a1 b1 a2 b2 dn dd : Int) : Bool :=
  decide (0 < b1 ∧ 0 < b2 ∧ 0 < dd ∧ (a1 * b2 - a2 * b1) * dd = dn * b1 * b2)

/-- Exact rational bracket width check: 0 < lo < hi and (hi - lo) * scale < lo. -/
def tightBracketOK (lon lod hin hid scale : Nat) : Bool :=
  decide (0 < lon ∧ 0 < lod ∧ 0 < hin ∧ 0 < hid ∧ 0 < scale ∧
    lon * hid < hin * lod ∧
    (hin * lod - lon * hid) * scale < lon * hid)

/-- Strict monotone 11-threshold chain check over scaled positive integers. -/
def chain11OK (a0 a1 a2 a3 a4 a5 a6 a7 a8 a9 a10 : Nat) : Bool :=
  decide (0 < a0 ∧ a0 < a1 ∧ a1 < a2 ∧ a2 < a3 ∧ a3 < a4 ∧ a4 < a5 ∧
    a5 < a6 ∧ a6 < a7 ∧ a7 < a8 ∧ a8 < a9 ∧ a9 < a10)

/-- Area floor admission bracket: 2^20 < A_min_Cinf < A_min_W48 < 2^21 and 11 + 4 = 15 rungs. -/
def areaFloorOK (a20 aCinf aW48 a21 subCount admCount : Nat) : Bool :=
  decide (a20 = 1048576 ∧ a21 = 2097152 ∧ a20 < aCinf ∧ aCinf < aW48 ∧ aW48 < a21 ∧
    subCount = 11 ∧ admCount = 4 ∧ subCount + admCount = 15)

/-- Opposite flow sign & inverse-square witness check. -/
def oppositeFlowOK (sRG sH e1 e2 k1 k2 : Int) : Bool :=
  decide (sRG = 1 ∧ sH = -2 ∧ sRG * sH < 0 ∧ 0 < e1 ∧ e1 < e2 ∧ 0 < k2 ∧ k2 < k1)

/-- Gauge-unification naive identification failure bounds. -/
def gaugeFailureOK (kMax muFloor spreadScaled minPlanckScaled lamSpScaled : Nat) : Bool :=
  decide (kMax = 4194304 ∧ kMax * 4000000000 < muFloor ∧ 3100 < spreadScaled ∧
    15000 * lamSpScaled < 256 * minPlanckScaled)

/-- Commutator decay O(A^-2) doubling brackets & opposite-slope inversion witness. -/
def commInversionOK (d21 d22 d23 d24 slopePhys slopeNaive logDiscMZ logDiscMU : Int) : Bool :=
  decide (0 < d24 ∧ 39 * d22 < 10 * d21 ∧ 10 * d21 < 41 * d22 ∧
    39 * d23 < 10 * d22 ∧ 10 * d22 < 41 * d23 ∧
    39 * d24 < 10 * d23 ∧ 10 * d23 < 41 * d24 ∧
    slopePhys = 4 ∧ slopeNaive = -2 ∧ slopePhys * slopeNaive < 0 ∧
    65 ≤ logDiscMZ ∧ 20 ≤ logDiscMU)
"""


def lean_binary() -> str:
    candidate = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    if candidate.is_file():
        return str(candidate)
    found = shutil.which("lean")
    require(found is not None, "Lean 4.36.0 binary not found")
    return found


def ceil_scaled(value: float | str, scale: int = 1) -> int:
    return int((Decimal(str(value)) * scale).to_integral_value(rounding=ROUND_CEILING))


def floor_scaled(value: float | str, scale: int = 1) -> int:
    return int((Decimal(str(value)) * scale).to_integral_value(rounding=ROUND_FLOOR))


def fmt_int(v: int) -> str:
    return f"({v})" if v < 0 else str(v)


def build_theorems(b5a: dict, b5b: dict) -> list[dict]:
    """Return list of theorem records: {name, decl, mutant_decl, original, mutation}."""
    out: list[dict] = []

    def add_raw(name: str, sig: str, proof: str, bad_sig: str) -> None:
        require(sig != bad_sig, f"unchanged mutant signature for {name}")
        out.append(
            {
                "name": name,
                "decl": f"theorem {name} {sig} :=\n  {proof}",
                "mutant_decl": f"theorem {name} {bad_sig} :=\n  {proof}",
                "original": sig,
                "mutation": bad_sig,
            }
        )

    def add_bool(name: str, fn: str, args: tuple[int, ...], mut_idx: int, mut_val: int) -> None:
        def call(vals: tuple[int, ...]) -> str:
            return fn + " " + " ".join(fmt_int(v) for v in vals)

        good = call(args)
        mut_list = list(args)
        mut_list[mut_idx] = mut_val
        bad = call(tuple(mut_list))
        require(good != bad, f"unchanged mutant for {name}")
        out.append(
            {
                "name": name,
                "decl": f"theorem {name} : {good} = true := by decide",
                "mutant_decl": f"theorem {name} : {bad} = true := by decide",
                "original": f"{good} = true",
                "mutation": f"{bad} = true",
            }
        )

    # 1. Six universal symbolic theorems (strictly zero axioms: not even propext!)
    add_raw(
        "divModStep_spec",
        "(m : Nat) (hm : 0 < m) : ∀ n : Nat, m * (divModStep m n).1 + (divModStep m n).2 = n ∧ (divModStep m n).2 < m",
        """fun n => by
  induction n with
  | zero => exact ⟨(Nat.add_zero (m * 0)).trans (Nat.mul_zero m), hm⟩
  | succ n ih =>
    dsimp [divModStep]
    split
    next hlt =>
      exact ⟨(Nat.add_assoc (m * (divModStep m n).1) (divModStep m n).2 1).symm.trans (congrArg (· + 1) ih.1), hlt⟩
    next hge =>
      have heq : (divModStep m n).2 + 1 = m :=
        Nat.le_antisymm ih.2 (Nat.not_lt.mp hge)
      have hsum : m * ((divModStep m n).1 + 1) + 0 = n + 1 :=
        (Nat.add_zero _).trans <|
          (Nat.mul_succ m (divModStep m n).1).trans <|
          (congrArg (m * (divModStep m n).1 + ·) heq.symm).trans <|
          (Nat.add_assoc (m * (divModStep m n).1) (divModStep m n).2 1).symm.trans <|
          congrArg (· + 1) ih.1
      exact ⟨hsum, hm⟩""",
        "(m : Nat) (hm : 0 < m) : ∀ n : Nat, m * (divModStep m n).1 + (divModStep m n).2 = n + 1 ∧ (divModStep m n).2 < m",
    )
    add_raw(
        "pythagorean_orthogonal_decomposition",
        "(p2 q2 : Int) : pythNormSq p2 q2 0 = p2 + q2",
        "congrArg (· + q2) (Int.add_zero p2)",
        "(p2 q2 : Int) : pythNormSq p2 q2 0 = p2 + q2 + 1",
    )
    add_raw(
        "pythagorean_strict_deficit",
        "(p2 q2 : Nat) (hq : 0 < q2) : p2 < p2 + q2",
        "Nat.lt_add_of_pos_right hq",
        "(p2 q2 : Nat) (hq : 0 < q2) : p2 + q2 < p2",
    )
    add_raw(
        "bandlimit_window_sufficiency",
        "(L d m : Nat) (hm : 0 < m) (hd : d ≤ floorDiv L m) : m * d ≤ L",
        """by
  have hspec := (divModStep_spec m hm L).1
  have h1 : m * d ≤ m * floorDiv L m := Nat.mul_le_mul_left m hd
  have h2 : m * floorDiv L m ≤ m * floorDiv L m + (divModStep m L).2 := Nat.le_add_right _ _
  have h3 : m * d ≤ m * floorDiv L m + (divModStep m L).2 := Nat.le_trans h1 h2
  exact Eq.mp (congrArg (m * d ≤ ·) hspec) h3""",
        "(L d m : Nat) (hm : 0 < m) (hd : d ≤ floorDiv L m) : m * d < L",
    )
    add_raw(
        "bandlimit_window_sharpness",
        "(L m : Nat) (hm : 0 < m) : L < m * (floorDiv L m + 1)",
        """by
  have hspec := divModStep_spec m hm L
  have h1 : m * floorDiv L m + (divModStep m L).2 < m * floorDiv L m + m :=
    Nat.add_lt_add_left hspec.2 (m * floorDiv L m)
  have h2 : L < m * floorDiv L m + m := Eq.mp (congrArg (· < m * floorDiv L m + m) hspec.1) h1
  exact Eq.mp (congrArg (L < ·) (Nat.mul_succ m (floorDiv L m)).symm) h2""",
        "(L m : Nat) (hm : 0 < m) : m * (floorDiv L m + 1) ≤ L",
    )
    add_raw(
        "compton_antimonotone_sq",
        "(e1 e2 : Nat) (h : e1 < e2) : e1 * e1 < e2 * e2",
        "Nat.mul_lt_mul_of_lt_of_lt h h",
        "(e1 e2 : Nat) (h : e1 < e2) : e2 * e2 ≤ e1 * e1",
    )

    # 2. Six pairwise four-regulator non-conflation separation theorems
    pairs = [("R1", "R2"), ("R1", "R3"), ("R1", "R4"), ("R2", "R3"), ("R2", "R4"), ("R3", "R4")]
    for a, b in pairs:
        add_raw(
            f"regulator_nonconflation_{a}_ne_{b}",
            f": regSig .{a} ≠ regSig .{b}",
            "by decide",
            f": regSig .{a} = regSig .{b}",
        )

    # 3. Three canonical scalar counterexamples (u = P_2 at L=2 quartic, L=4 sextic, L=6 octic)
    def pyth_args(rec: dict) -> tuple[int, ...]:
        f = Fraction(rec["full"])
        p = Fraction(rec["projected"])
        m = Fraction(rec["missing"])
        r = Fraction(rec["relative_missing_sq"])
        return (f.numerator, f.denominator, p.numerator, p.denominator, m.numerator, m.denominator, r.numerator, r.denominator)

    ce = b5a["counterexamples"]
    for name, key in (
        ("gaunt_L2_quartic_P2_exact", "L2_quartic_P2"),
        ("gaunt_L4_sextic_P2_exact", "L4_sextic_P2"),
        ("gaunt_L6_octic_P2_exact", "L6_octic_P2"),
    ):
        a = pyth_args(ce[key])
        add_bool(name, "pythFracOK", a, 6, a[6] + 1)

    # 4. Six higher-L scalar boundary-mode quartic witnesses (L = 3, 4, 6, 8, 12, 16)
    for row in b5a["scalar_boundary_residuals"]:
        L = row["L"]
        if L == 2:
            continue
        a = pyth_args(row["quartic"])
        add_bool(f"gaunt_scalar_boundary_L{L:02d}_quartic", "pythFracOK", a, 6, a[6] + 1)

    # 5. Five quartic band-limit sharpness witnesses at d = floor(L/2) + 1 (L = 4, 6, 8, 12, 16)
    for row in b5a["bandlimit_window"]:
        L = row["L"]
        if L < 4:
            continue
        q = row["quartic"]
        d_fail = q["sharpness_first_failing_degree"]
        rel = Fraction(q["sharpness_relative_missing_sq"])
        add_bool(f"bandlimit_sharpness_L{L:02d}_d{d_fail}", "sharpnessOK", (L, 2, d_fail, rel.numerator, rel.denominator), 2, d_fail - 1)

    # 6. Seven spin-2 (s = 2) tensor-channel quartic crossing & asymmetry witnesses (L = 2..16)
    for row in b5a["spin2_tensor_residuals"]:
        L = row["L"]
        a0 = pyth_args(row["quartic_s0_channel"])
        a4 = pyth_args(row["quartic_s4_channel"])
        require(a0[0] == a4[0] and a0[1] == a4[1], f"spin2 full mismatch at L={L}")
        args = a0 + a4[2:]
        add_bool(f"spin2_crossing_L{L:02d}", "spin2CrossingOK", args, 12, 0)

    # 7. Three Paper I Einstein angular density exact rational theorems
    s_by = {r["order"]: r for r in b5a["einstein_angular_density"]["L2_series_orders"]}
    c2 = Fraction(s_by[2]["R1"])
    c3 = Fraction(s_by[3]["R1"])
    c4_r1 = Fraction(s_by[4]["R1"])
    c4_r2 = Fraction(s_by[4]["R2"])
    c4_diff = c4_r1 - c4_r2
    add_bool("einstein_L2_order_2_exact_agreement", "ratDiffOK", (c2.numerator, c2.denominator, c2.numerator, c2.denominator, 0, 1), 4, 1)
    add_bool("einstein_L2_order_3_exact_agreement", "ratDiffOK", (c3.numerator, c3.denominator, c3.numerator, c3.denominator, 0, 1), 4, 1)
    add_bool(
        "einstein_L2_order_4_mismatch",
        "ratDiffOK",
        (c4_r1.numerator, c4_r1.denominator, c4_r2.numerator, c4_r2.denominator, c4_diff.numerator, c4_diff.denominator),
        4,
        0,
    )
    row_05 = [r for r in b5a["einstein_angular_density"]["eps_scan"] if r["eps"] == 0.5][0]
    lo_f = Fraction(row_05["pade_lower_rational"])
    hi_f = Fraction(row_05["pade_upper_rational"])
    add_bool(
        "einstein_eps_0p5_stieltjes_pade_bracket",
        "tightBracketOK",
        (lo_f.numerator, lo_f.denominator, hi_f.numerator, hi_f.denominator, 10**9),
        4,
        10**12,
    )

    # 8. Five R3 <-> R4 scale-separation & dynamical counterexample theorems
    # Scale all 11 thresholds by 10000 so 0.25 -> 2500 and 91.1876 -> 911876 are exact integers!
    r3_scaled = tuple(floor_scaled(r["energy_GeV"], 10_000) for r in b5b["r3_thresholds"])
    add_bool("r3_c1a_n1_11_threshold_strict_ordering", "chain11OK", r3_scaled, 0, r3_scaled[1])

    floors = b5b["area_floors"]
    add_bool(
        "r4_area_floor_admission_bracket_411",
        "areaFloorOK",
        (
            2**20,
            floors["inherited_A_min_ellP2"],
            ceil_scaled(floors["recalibrated_W48_A_min_ellP2"]),
            2**21,
            floors["sub_species_rungs_count"],
            floors["admitted_rungs_count"],
        ),
        3,
        2**20,
    )

    cx = b5b["counterexamples"]
    c2_cx = cx["C2_opposite_flow_sign"]
    add_bool(
        "r3_r4_opposite_flow_sign_separation",
        "oppositeFlowOK",
        (
            1,
            -2,
            floor_scaled(b5b["r3_thresholds"][1]["energy_GeV"], 10_000),
            floor_scaled(b5b["r3_thresholds"][8]["energy_GeV"], 10_000),
            floor_scaled(b5b["r3_thresholds"][1]["horizon_level_kH"]),
            floor_scaled(b5b["r3_thresholds"][8]["horizon_level_kH"]),
        ),
        1,
        1,
    )

    c3_cx = cx["C3_gauge_unification_failure"]
    add_bool(
        "r3_r4_gauge_unification_naive_failure",
        "gaugeFailureOK",
        (
            c3_cx["naive_GeV_identification_k_Amax_GeV"],
            floor_scaled(b5b["r3_thresholds"][8]["energy_GeV"]),
            floor_scaled(c3_cx["naive_gauge_spread_at_k_Amax"], 100),
            floor_scaled(b5b["MP_GeV"], 1),
            ceil_scaled(b5b["Lambda_sp_W48_GeV"], 1),
        ),
        2,
        100,
    )

    admitted = [r for r in b5b["r4_horizon_rungs"] if r["admitted_W48"]]
    c4_cx = cx["C4_commutator_decay_inversion"]
    d_vals = tuple(floor_scaled(r["comm_digits"], 10**22) for r in admitted)
    add_bool(
        "r3_r4_commutator_decay_inversion_and_area_scaling",
        "commInversionOK",
        (
            d_vals[0],
            d_vals[1],
            d_vals[2],
            d_vals[3],
            4,
            -2,
            floor_scaled(len(str(int(float(c4_cx["discrepancy_factor_at_MZ"])))) - 1),
            floor_scaled(len(str(int(float(c4_cx["discrepancy_factor_at_MU"])))) - 1),
        ),
        5,
        2,
    )

    return out


def render_source(
    theorems: list[dict],
    *,
    mutate_names: set[str] | None = None,
    include_axioms: bool = True,
) -> str:
    mut = mutate_names or set()
    lines = [HEADER]
    for thm in theorems:
        lines.append(thm["mutant_decl"] if thm["name"] in mut else thm["decl"])
        lines.append("")
    if include_axioms and not mut:
        for thm in theorems:
            lines.append(f"#print axioms {thm['name']}")
    lines.append("end Wave53B5RegulatorDict\n")
    return "\n".join(lines)


def audit(b5a: dict, b5b: dict, checking: bool = False) -> dict:
    lean_bin = lean_binary()
    version = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    require("version 4.36.0," in version, f"unexpected Lean version: {version}")

    theorems = build_theorems(b5a, b5b)
    require(len(theorems) >= GATE["lean"]["min_theorems"], f"too few theorems: {len(theorems)}")
    source = render_source(theorems, mutate_names=None, include_axioms=True)

    # Verify zero imports, zero sorry, zero axiom declarations in code
    code_only = re.sub(r"/-.*?-/", "", source, flags=re.S)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    require(not re.search(r"(?m)^\s*import\b", code_only), "Lean source contains import")
    require(not re.search(r"\bsorry\b", code_only), "Lean source contains sorry")
    require(not re.search(r"(?m)^\s*axiom\b", code_only), "Lean source contains axiom")

    if checking:
        require(LEAN_FILE.is_file() and LEAN_FILE.read_text() == source, "Lean source drift")
    else:
        LEAN_DIR.mkdir(exist_ok=True)
        LEAN_FILE.write_text(source)

    # Compile with -j1 -DwarningAsError=true
    res = subprocess.run(
        [lean_bin, "-j1", "-DwarningAsError=true", str(LEAN_FILE)],
        text=True,
        capture_output=True,
        timeout=180,
    )
    combined = res.stdout + res.stderr
    require(res.returncode == 0, f"Lean compile failed:\n{combined}")
    require("warning:" not in combined, f"Lean warnings detected:\n{combined}")

    axiom_lines = [line.strip() for line in res.stdout.splitlines() if line.strip()]
    require(len(axiom_lines) == len(theorems), f"expected {len(theorems)} axiom lines, got {len(axiom_lines)}")
    verified_zero_axioms = []
    for line in axiom_lines:
        m = re.fullmatch(r"'Wave53B5RegulatorDict\.(\w+)' does not depend on any axioms", line)
        require(m is not None, f"unexpected axiom dependency: {line}")
        verified_zero_axioms.append(m.group(1))
    require(verified_zero_axioms == [t["name"] for t in theorems], "axiom line ordering mismatch")

    # Live mutation suite: isolate upstream lemma divModStep_spec from downstream universal theorems
    # so every theorem's mutant fails strictly on its own mutated claim without cascading.
    all_names = {t["name"] for t in theorems}
    batches = [{"divModStep_spec"}, all_names - {"divModStep_spec"}]
    killed: set[str] = set()
    with TemporaryDirectory(prefix="w53-b5-lean-mut-") as tmp:
        for idx, batch in enumerate(batches):
            mut_source = render_source(theorems, mutate_names=batch, include_axioms=False)
            line_to_thm: dict[int, str] = {}
            cur_thm = None
            for lineno, line in enumerate(mut_source.splitlines(), 1):
                m = re.match(r"^theorem\s+(\w+)\b", line)
                if m:
                    cur_thm = m.group(1)
                elif line.startswith("end "):
                    cur_thm = None
                if cur_thm is not None:
                    line_to_thm[lineno] = cur_thm
            mut_path = Path(tmp) / f"Mutations_{idx}.lean"
            mut_path.write_text(mut_source)
            mres = subprocess.run(
                [lean_bin, "-j1", "-DwarningAsError=true", str(mut_path)],
                text=True,
                capture_output=True,
                timeout=180,
            )
            m_out = mres.stdout + mres.stderr
            errors = re.findall(r":(\d+):\d+: error: (.*)", m_out)
            batch_killed = {line_to_thm[int(ln)] for ln, _ in errors if int(ln) in line_to_thm and line_to_thm[int(ln)] in batch}
            require(
                mres.returncode != 0 and batch_killed == batch,
                f"batch {idx} mutation kill incomplete: killed={len(batch_killed)}/{len(batch)}, missing={sorted(batch - batch_killed)}",
            )
            killed |= batch_killed
    require(killed == all_names, f"total mutation kill mismatch: {len(killed)}/{len(all_names)}")

    return {
        "version": "4.36.0",
        "source_path": "lean/Wave53B5RegulatorDict.lean",
        "source_sha256": sha256(source.encode()).hexdigest(),
        "external_imports": 0,
        "sorry": 0,
        "warnings": 0,
        "axioms": [],
        "theorems": len(theorems),
        "universal_symbolic_theorems": 6,
        "semantic_mutations_killed": len(killed),
        "mutation_kill_rate": 1.0,
        "mutations": {
            t["name"]: {"original": t["original"], "mutation": t["mutation"], "rejected": True}
            for t in theorems
        },
    }


def main(checking: bool = False) -> None:
    b5a = parse((RESULTS / "pillar_b5a.json").read_bytes())
    b5b = parse((RESULTS / "pillar_b5b.json").read_bytes())
    record = audit(b5a, b5b, checking=checking)
    blob = (json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if checking:
        require(OUT.is_file(), f"missing {OUT}")
        saved = parse(OUT.read_bytes())
        require(digest(canonical(saved)) == digest(canonical(record)), "lean_audit.json drift")
    else:
        RESULTS.mkdir(exist_ok=True)
        OUT.write_bytes(blob)
    print(
        f"Lean 4.36.0 pure-Init certificate verified: {record['theorems']} theorems "
        f"({record['universal_symbolic_theorems']} universal symbolic), "
        f"axioms={record['axioms']}, {record['semantic_mutations_killed']}/{record['theorems']} mutants killed"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    main(p.parse_args().check)
