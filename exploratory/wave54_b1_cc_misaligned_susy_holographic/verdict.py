"""Frozen Task-0 fail-closed verdict reducer for Wave 54 Track 2 (W54-B1-CC-MISALIGNED-SUSY-HOLOGRAPHIC).

All physical domain bounds, key-set validations, sidecar lineage checks, Spark transport verification,
Lean 4.36.0 theorem/mutation binding, GigaLean read-only pin binding, and figure-data cross-binding
are frozen here prior to any production compute. Never trust pre-computed pass/fail flags in payloads.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from zlib import decompressobj

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())
ALLOWED_VERDICTS = tuple(DESIGN["allowed_verdicts"])
HEX64_RE = re.compile(r"^[a-f0-9]{64}$")
HEX40_RE = re.compile(r"^[a-f0-9]{40}$")
UUID_RE = re.compile(r"^[a-f0-9-]{36}$")
SLUG_RE = re.compile(r"^[a-z0-9-]+$")
THEOREM_RE = re.compile(r"(?m)^\s*theorem\s+([A-Za-z_][A-Za-z0-9_']*)\b")
IMPORT_RE = re.compile(r"(?m)^\s*import\b")
FORBIDDEN_LEAN_RE = re.compile(r"\b(sorry|admit|axiom|native_decide)\b")

SPARK_REPLAY_KEYS = (
    "run",
    "experiment",
    "commit",
    "host",
    "architecture",
    "paid_usd",
    "workers",
    "openblas_num_threads",
    "omp_num_threads",
    "mem_available_kib",
    "archive_gzip_bytes",
    "bundle_sha256",
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def require_bool(value, label: str) -> bool:
    require(type(value) is bool, f"{label}: expected bool, got {type(value).__name__}")
    return value


def require_int(value, label: str, *, lo: int | None = None, hi: int | None = None) -> int:
    require(type(value) is int, f"{label}: expected int, got {type(value).__name__}")
    if lo is not None:
        require(value >= lo, f"{label}: {value} < {lo}")
    if hi is not None:
        require(value <= hi, f"{label}: {value} > {hi}")
    return value


def require_number(
    value,
    label: str,
    *,
    lo: float | None = None,
    hi: float | None = None,
    strict_lo: bool = False,
    strict_hi: bool = False,
) -> float:
    require(type(value) in (int, float), f"{label}: expected number, got {type(value).__name__}")
    fval = float(value)
    require(math.isfinite(fval), f"{label}: non-finite float")
    if lo is not None:
        require(fval > lo if strict_lo else fval >= lo, f"{label}: {fval} violates lower bound {lo}")
    if hi is not None:
        require(fval < hi if strict_hi else fval <= hi, f"{label}: {fval} violates upper bound {hi}")
    return fval


def require_str(value, label: str, *, pattern: re.Pattern | None = None) -> str:
    require(type(value) is str and bool(value.strip()), f"{label}: expected non-empty str")
    if pattern is not None:
        require(bool(pattern.fullmatch(value)), f"{label}: pattern mismatch for {value!r}")
    return value


def require_exact_keys(mapping, expected: set[str] | tuple[str, ...], label: str) -> dict:
    require(type(mapping) is dict, f"{label}: expected dict")
    exp = set(expected)
    got = set(mapping.keys())
    require(got == exp, f"{label}: key mismatch missing={sorted(exp - got)} extra={sorted(got - exp)}")
    return mapping


def finite_tree(value, *, no_null: bool = False) -> None:
    if isinstance(value, dict):
        for k, v in value.items():
            require(type(k) is str, "dict key must be str")
            finite_tree(v, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
    elif isinstance(value, float):
        require(math.isfinite(value), "non-finite float in tree")
    elif value is None:
        require(not no_null, "unexpected null in tree")


def _unique_pairs(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, f"duplicate JSON key: {key}")
        out[key] = value
    return out


def parse(blob: bytes | str):
    value = json.loads(blob, object_pairs_hook=_unique_pairs)
    finite_tree(value)
    return value


def canonical(value) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def close(actual, expected, label: str, *, rel: float = 1e-9, absolute: float = 0.0) -> None:
    a = require_number(actual, f"{label}.actual")
    e = require_number(expected, f"{label}.expected")
    require(math.isclose(a, e, rel_tol=rel, abs_tol=absolute), f"{label}: {a} != {e} (rel={rel}, abs={absolute})")


def hygiene(root: Path) -> None:
    forbidden = [bytes(codes) for codes in DESIGN["forbidden_byte_sequences"]]
    for path in sorted(Path(root).rglob("*")):
        require("__pycache__" not in path.parts and path.suffix != ".pyc", f"bytecode present: {path.name}")
        if path.is_file() and path.suffix.lower() not in {".png", ".pdf"}:
            raw = path.read_bytes()
            raw_low = raw.lower()
            for seq in forbidden:
                require(seq not in raw and seq.lower() not in raw_low, f"forbidden content in {path.name}")


def decode_spark_transport(lines: list[str]) -> tuple[dict, dict]:
    require(isinstance(lines, list) and len(lines) >= 3, "Spark transport lines missing")
    stages = tuple(DESIGN["spark"]["required_stages"])
    chunks: dict[str, dict[int, str]] = {stage: {} for stage in stages}
    admissions, ledgers = [], []
    for line in lines:
        require(type(line) is str, "Spark transport line must be str")
        if line.startswith("W54_ADMISSION "):
            admissions.append(parse(line.split(" ", 1)[1].encode()))
        elif line.startswith("W54_LEDGER "):
            ledgers.append(parse(line.split(" ", 1)[1].encode()))
        elif line.startswith("W54_DATA "):
            parts = line.split()
            require(len(parts) == 5, "malformed W54_DATA line")
            _, stage, ordinal, sha, fragment = parts
            require(stage in chunks, f"unknown Spark stage {stage}")
            idx = int(ordinal)
            require(idx >= 0, f"negative chunk index {idx}")
            require(digest(fragment.encode()) == sha, f"Spark {stage} chunk {idx} SHA-256 mismatch")
            require(idx not in chunks[stage], f"duplicate Spark chunk {stage}:{idx}")
            chunks[stage][idx] = fragment
        else:
            raise ValueError(f"unexpected Spark transport line: {line[:60]}")

    require(
        len(admissions) == 1
        and len(ledgers) == 1
        and lines[0].startswith("W54_ADMISSION ")
        and lines[-1].startswith("W54_LEDGER "),
        "Spark admission/ledger framing invalid",
    )
    start, end = admissions[0], ledgers[0]
    require(
        set(end["packets"]) == set(stages)
        and all(type(start[k]) is type(end[k]) and start[k] == end[k] for k in SPARK_REPLAY_KEYS),
        "Spark stage or identity drift between admission and ledger",
    )
    require_str(end["commit"], "spark.commit", pattern=HEX40_RE)
    require_str(end["run"], "spark.run", pattern=UUID_RE)
    require_str(end["experiment"], "spark.experiment", pattern=SLUG_RE)
    require_str(end["bundle_sha256"], "spark.bundle_sha256", pattern=HEX64_RE)
    require_number(end["wall_s"], "spark.wall_s", lo=0.0, strict_lo=True)

    sp = DESIGN["spark"]
    require(end["host"] == sp["host"] and end["architecture"] == sp["architecture"], "Spark host/arch mismatch")
    require_int(end["paid_usd"], "spark.paid_usd", lo=sp["paid_usd"], hi=sp["paid_usd"])
    require_int(end["workers"], "spark.workers", lo=1, hi=sp["max_workers"])
    require_int(end["openblas_num_threads"], "spark.openblas", lo=sp["openblas_num_threads"], hi=sp["openblas_num_threads"])
    require_int(end["omp_num_threads"], "spark.omp", lo=sp["omp_num_threads"], hi=sp["omp_num_threads"])
    require_int(end["mem_available_kib"], "spark.mem_available_kib", lo=sp["min_mem_available_kib"])
    rss_kib = require_int(end["rss_peak_kib"], "spark.rss_peak_kib", lo=1)
    rss_b = require_int(end["rss_peak_bytes"], "spark.rss_peak_bytes", lo=1, hi=sp["max_rss_bytes"])
    require(rss_b == rss_kib * 1024, "spark.rss_peak_bytes != rss_peak_kib * 1024")
    require_int(end["archive_gzip_bytes"], "spark.bundle_bytes", lo=1, hi=sp["max_archive_gzip_bytes_exclusive"] - 1)

    payloads = {}
    for stage in stages:
        info = require_exact_keys(
            end["packets"][stage],
            {"sha256", "bytes", "chunks", "stage_wall_s", "stage_rss_peak_kib"},
            f"spark.packets.{stage}",
        )
        n_chunks = require_int(info["chunks"], f"spark.{stage}.chunks", lo=1)
        n_bytes = require_int(info["bytes"], f"spark.{stage}.bytes", lo=2)
        exp_sha = require_str(info["sha256"], f"spark.{stage}.sha256", pattern=HEX64_RE)
        require_number(info["stage_wall_s"], f"spark.{stage}.stage_wall_s", lo=0.0, strict_lo=True)
        stage_rss = require_int(info["stage_rss_peak_kib"], f"spark.{stage}.stage_rss_peak_kib", lo=1)
        require(stage_rss <= rss_kib, f"spark.{stage}.stage_rss_peak_kib exceeds overall rss_peak_kib")

        parts = chunks[stage]
        require(sorted(parts) == list(range(n_chunks)), f"incomplete chunk coverage for {stage}")
        stream = decompressobj()
        raw = stream.decompress(bytes.fromhex("".join(parts[i] for i in range(n_chunks))), 16_000_000)
        require(
            stream.eof
            and not stream.unused_data
            and not stream.unconsumed_tail
            and len(raw) == n_bytes
            and digest(raw) == exp_sha,
            f"Spark payload digest mismatch for {stage}",
        )
        payloads[stage] = parse(raw)
    return end, payloads


def verify_spark_replay(spark_replay: dict, b1a_disk: dict, b1b_disk: dict) -> dict:
    finite_tree(spark_replay, no_null=True)
    require_exact_keys(
        spark_replay,
        {
            "schema",
            "track",
            "experiment_id",
            "experiment_slug",
            "run_id",
            "snapshot_commit",
            "slim_base",
            "archive_gzip_bytes",
            "transport_sha256",
            "payload_sha256",
            "ledger",
            "snapshot_verification",
            "transport",
        },
        "spark_replay",
    )
    require(spark_replay["schema"] == DESIGN["schema"], "spark_replay schema mismatch")
    require(spark_replay["track"] == DESIGN["track"], "spark_replay track mismatch")
    require(spark_replay["slim_base"] == DESIGN["forbidden_ancestors"][-1], "spark_replay slim_base mismatch")
    require_str(spark_replay["experiment_id"], "spark_replay.experiment_id", pattern=UUID_RE)
    require_str(spark_replay["experiment_slug"], "spark_replay.experiment_slug", pattern=SLUG_RE)
    require_str(spark_replay["run_id"], "spark_replay.run_id", pattern=UUID_RE)
    require_str(spark_replay["snapshot_commit"], "spark_replay.snapshot_commit", pattern=HEX40_RE)
    require_int(
        spark_replay["archive_gzip_bytes"],
        "spark_replay.archive_gzip_bytes",
        lo=1,
        hi=DESIGN["spark"]["max_archive_gzip_bytes_exclusive"] - 1,
    )

    lines = spark_replay["transport"]
    ledger, payloads = decode_spark_transport(lines)
    require(canonical(ledger) == canonical(spark_replay["ledger"]), "spark_replay ledger drift vs decoded transport")
    require(ledger["run"] == spark_replay["run_id"], "spark_replay run_id mismatch")
    require(ledger["commit"] == spark_replay["snapshot_commit"], "spark_replay commit mismatch")
    require(ledger["experiment"] == spark_replay["experiment_slug"], "spark_replay experiment_slug mismatch")

    t_sha = digest(("\n".join(lines) + "\n").encode())
    p_sha = digest(canonical(payloads))
    require(t_sha == spark_replay["transport_sha256"], "spark_replay transport_sha256 mismatch")
    require(p_sha == spark_replay["payload_sha256"], "spark_replay payload_sha256 mismatch")

    require(canonical(b1a_disk) == canonical(payloads["b1a_misaligned_susy"]), "b1a disk payload differs from Spark transport")
    require(canonical(b1b_disk) == canonical(payloads["b1b_holographic_desi"]), "b1b disk payload differs from Spark transport")
    return {
        "run_id": ledger["run"],
        "experiment_id": spark_replay["experiment_id"],
        "snapshot_commit": ledger["commit"],
        "host": ledger["host"],
        "paid_usd": ledger["paid_usd"],
        "workers": ledger["workers"],
        "rss_peak_bytes": ledger["rss_peak_bytes"],
        "archive_gzip_bytes": spark_replay["archive_gzip_bytes"],
        "wall_s": ledger["wall_s"],
        "transport_sha256": t_sha,
        "payload_sha256": p_sha,
    }


def verify_b1a(b1a: dict) -> dict:
    finite_tree(b1a, no_null=True)
    require_exact_keys(
        b1a,
        {
            "probe",
            "schema_version",
            "mpmath_dps",
            "card",
            "friedrichs",
            "so16_10d_tower",
            "symmetric_klt_control",
            "modular_4d_c1a_n1_tower",
            "detuned_control",
            "ir_ssb_separation",
        },
        "b1a",
    )
    require(b1a["probe"] == "B1a", "b1a.probe mismatch")
    require_int(b1a["schema_version"], "b1a.schema_version", lo=1, hi=1)
    g1a = DESIGN["b1a"]
    C = DESIGN["constants"]
    require_int(b1a["mpmath_dps"], "b1a.mpmath_dps", lo=g1a["mpmath_dps_min"])

    # Canonical C1a-N1 card binding
    card = require_exact_keys(
        b1a["card"],
        {
            "W",
            "g_star_UV",
            "n_B_UV",
            "n_F_UV",
            "str_M0",
            "str_M0_with_graviton",
            "Lambda_sp_W48_GeV",
            "Lambda_sp_Cinf_GeV",
            "M_U_GeV",
            "f_a_R5_GeV",
            "rho_Lambda_obs_GeV4",
        },
        "b1a.card",
    )
    require_int(card["W"], "card.W", lo=C["W_canonical"], hi=C["W_canonical"])
    close(card["g_star_UV"], C["g_star_UV_canonical"], "card.g_star_UV", rel=1e-12)
    nb = require_int(card["n_B_UV"], "card.n_B_UV", lo=C["n_B_UV_canonical"], hi=C["n_B_UV_canonical"])
    nf = require_int(card["n_F_UV"], "card.n_F_UV", lo=C["n_F_UV_canonical"], hi=C["n_F_UV_canonical"])
    str0 = require_int(card["str_M0"], "card.str_M0", lo=C["str_M0_canonical"], hi=C["str_M0_canonical"])
    require(nb - nf == str0, "card n_B - n_F != str_M0")
    require(nb + 7.0 * nf / 8.0 == C["g_star_UV_canonical"], "card g_star_UV identity")
    require_int(card["str_M0_with_graviton"], "card.str_M0_with_graviton", lo=str0 + 2, hi=str0 + 2)
    close(card["Lambda_sp_W48_GeV"], C["Lambda_sp_W48_GeV"], "card.Lambda_sp_W48_GeV", rel=1e-12)
    close(card["Lambda_sp_Cinf_GeV"], C["Lambda_sp_Cinf_GeV"], "card.Lambda_sp_Cinf_GeV", rel=1e-12)
    close(card["M_U_GeV"], C["M_U_GeV"], "card.M_U_GeV", rel=1e-12)
    close(card["f_a_R5_GeV"], C["f_a_R5_GeV"], "card.f_a_R5_GeV", rel=1e-12)
    close(card["rho_Lambda_obs_GeV4"], C["rho_Lambda_obs_GeV4"], "card.rho_Lambda_obs_GeV4", rel=1e-12)

    # Friedrichs C^infty bump moments
    fr = require_exact_keys(
        b1a["friedrichs"],
        {
            "a_lo",
            "b_hi",
            "Z_inf",
            "Z_inf_str60",
            "norm_err",
            "quad_doubling_rel_err",
            "mu_pos",
            "mu_pos_str60",
            "log_moment_L2",
            "log_moment_L2_str60",
        },
        "b1a.friedrichs",
    )
    close(fr["a_lo"], C["friedrichs_a_lo"], "friedrichs.a_lo", rel=1e-12)
    close(fr["b_hi"], C["friedrichs_b_hi"], "friedrichs.b_hi", rel=1e-12)
    require_number(fr["Z_inf"], "friedrichs.Z_inf", lo=0.33, hi=0.34)
    require_str(fr["Z_inf_str60"], "friedrichs.Z_inf_str60")
    require_number(fr["norm_err"], "friedrichs.norm_err", lo=0.0, hi=g1a["friedrichs_norm_tol"])
    require_number(fr["quad_doubling_rel_err"], "friedrichs.quad_doubling_rel_err", lo=0.0, hi=g1a["friedrichs_norm_tol"])
    mu_pos = require_exact_keys(fr["mu_pos"], {"0", "1", "2", "3"}, "friedrichs.mu_pos")
    require_exact_keys(fr["mu_pos_str60"], {"0", "1", "2", "3"}, "friedrichs.mu_pos_str60")
    mu0 = require_number(mu_pos["0"], "mu0", lo=1.0 - 1e-14, hi=1.0 + 1e-14)
    mu1 = require_number(mu_pos["1"], "mu1", lo=1.75 - 1e-14, hi=1.75 + 1e-14)
    mu2 = require_number(mu_pos["2"], "mu2", lo=1.75 ** 2, hi=2.5 ** 2, strict_lo=True)
    mu3 = require_number(mu_pos["3"], "mu3", lo=1.75 ** 3, hi=2.5 ** 3, strict_lo=True)
    require(mu2 > mu1 * mu1, "Jensen inequality mu2 > mu1^2 violated")
    require(mu3 > mu1 * mu2, "moment positivity mu3 > mu1*mu2 violated")
    require_number(fr["log_moment_L2"], "friedrichs.log_moment_L2", lo=0.0, hi=6.0, strict_lo=True)
    require_str(fr["log_moment_L2_str60"], "friedrichs.log_moment_L2_str60")

    # 10D SO(16) x SO(16) exact integer misaligned-SUSY tower (n = 0..500, 1001 half-integer levels)
    so16 = require_exact_keys(
        b1a["so16_10d_tower"],
        {
            "max_level_n",
            "half_integer_levels",
            "jacobi_max_err",
            "modular_S_rel_err",
            "modular_T_rel_err",
            "a_tachyon",
            "a_0",
            "a_half",
            "sign_flips",
            "C_tot_analytic",
            "C_tot_fitted_n200_500",
            "C_eff_sector_avg",
            "hard_truncation_log10_abs_str",
            "abel_reg_str_m0_at_t2_grid",
            "cinf_tapered_str_m0_at_N",
            "moment_factorization_max_rel_err",
            "sample_levels",
        },
        "b1a.so16_10d_tower",
    )
    require_int(so16["max_level_n"], "so16.max_level_n", lo=g1a["max_level_n"], hi=g1a["max_level_n"])
    n_hl = require_int(
        so16["half_integer_levels"],
        "so16.half_integer_levels",
        lo=g1a["expected_half_integer_levels"],
        hi=g1a["expected_half_integer_levels"],
    )
    require_int(so16["jacobi_max_err"], "so16.jacobi_max_err", lo=0, hi=g1a["jacobi_identity_max_err"])
    require_number(so16["modular_S_rel_err"], "so16.modular_S_rel_err", lo=0.0, hi=g1a["modular_invariance_max_rel_err"])
    require_number(so16["modular_T_rel_err"], "so16.modular_T_rel_err", lo=0.0, hi=g1a["modular_invariance_max_rel_err"])
    require_int(so16["a_tachyon"], "so16.a_tachyon", lo=g1a["so16_tachyon_exact"], hi=g1a["so16_tachyon_exact"])
    require_int(so16["a_0"], "so16.a_0", lo=g1a["so16_a0_exact"], hi=g1a["so16_a0_exact"])
    require_int(so16["a_half"], "so16.a_half", lo=g1a["so16_a_half_exact"], hi=g1a["so16_a_half_exact"])
    sign_flips = require_int(so16["sign_flips"], "so16.sign_flips", lo=0, hi=n_hl - 1)
    require(sign_flips == n_hl - 1, f"so16 sign alternation incomplete: {sign_flips} != {n_hl - 1}")

    c_tot_expected = 2.0 * math.pi * (2.0 + math.sqrt(2.0))
    close(so16["C_tot_analytic"], c_tot_expected, "so16.C_tot_analytic", rel=1e-12)
    c_tot_fit = require_number(so16["C_tot_fitted_n200_500"], "so16.C_tot_fitted", lo=18.0, hi=25.0)
    close(c_tot_fit, c_tot_expected, "so16.C_tot_fitted_vs_analytic", rel=0.03)
    c_eff_10d = require_number(so16["C_eff_sector_avg"], "so16.C_eff_sector_avg", lo=0.0, hi=c_tot_expected)
    hard_str = require_exact_keys(so16["hard_truncation_log10_abs_str"], {"0", "1", "2", "3"}, "so16.hard_trunc")
    for k in ("0", "1", "2", "3"):
        require_number(hard_str[k], f"so16.hard_trunc[{k}]", lo=100.0)
    require_number(
        so16["moment_factorization_max_rel_err"],
        "so16.moment_factorization_max_rel_err",
        lo=0.0,
        hi=g1a["moment_factorization_max_rel_err"],
    )
    require(isinstance(so16["abel_reg_str_m0_at_t2_grid"], list) and len(so16["abel_reg_str_m0_at_t2_grid"]) >= 5, "abel grid")
    require(isinstance(so16["cinf_tapered_str_m0_at_N"], list) and len(so16["cinf_tapered_str_m0_at_N"]) >= 4, "tapered grid")
    require(isinstance(so16["sample_levels"], list) and len(so16["sample_levels"]) >= 20, "sample_levels")
    for row in so16["sample_levels"]:
        require_exact_keys(row, {"two_n", "sign_a_n", "log10_abs_a_n", "log10_nB_plus_nF"}, "so16.sample_levels")
        two_n = require_int(row["two_n"], "sample.two_n", lo=0, hi=2 * g1a["max_level_n"])
        sgn = require_int(row["sign_a_n"], "sample.sign_a_n", lo=-1, hi=1)
        require(sgn == (-1 if two_n % 2 == 0 else 1), f"sample level 2n={two_n} sign mismatch")
        require_number(row["log10_abs_a_n"], "sample.log10_abs_a_n", lo=0.0)
        require_number(row["log10_nB_plus_nF"], "sample.log10_nB_plus_nF", lo=0.0)

    # Symmetric KLT double-copy control: (Delta d^open)^2 >= 0 -> zero alternation!
    sym = require_exact_keys(
        b1a["symmetric_klt_control"],
        {
            "max_level_n",
            "min_net_degeneracy",
            "sign_flips",
            "C_tot_sym",
            "C_eff_sym",
            "ceff_over_ctot",
            "sample_levels",
        },
        "b1a.symmetric_klt_control",
    )
    require_int(sym["max_level_n"], "sym.max_level_n", lo=g1a["max_level_n"], hi=g1a["max_level_n"])
    require_int(sym["min_net_degeneracy"], "sym.min_net_degeneracy", lo=0)
    require_int(sym["sign_flips"], "sym.sign_flips", lo=0, hi=0)
    ct_sym = require_number(sym["C_tot_sym"], "sym.C_tot_sym", lo=1.0)
    ce_sym = require_number(sym["C_eff_sym"], "sym.C_eff_sym", lo=0.0, hi=ct_sym * 1.05)
    ratio_sym = require_number(sym["ceff_over_ctot"], "sym.ceff_over_ctot", lo=0.95, hi=1.05)
    close(ratio_sym, ce_sym / ct_sym, "sym.ceff_over_ctot", rel=1e-9)
    require(isinstance(sym["sample_levels"], list) and len(sym["sample_levels"]) >= 10, "sym.sample_levels")

    # 4D modular-invariant SO(16)^2 x SU(2)^6 matched to C1a-N1 (a_0 = -129 and -127 with graviton)
    m4 = require_exact_keys(
        b1a["modular_4d_c1a_n1_tower"],
        {
            "modular_S_rel_err",
            "modular_T_rel_err",
            "a_0_base_su2",
            "a_0_matched_card",
            "a_0_with_graviton",
            "C4_integral_base",
            "C4_integral_quad_diff",
            "C4_integral_matched",
            "rho_uv_bare_W48_GeV4",
            "rho_uv_cinf_W48_GeV4",
            "rho_uv_cinf_Cinf_GeV4",
            "rho_uv_cinf_with_graviton_GeV4",
            "log10_rho_uv_cinf_over_rhoL",
            "log10_rho_uv_cinf_with_graviton_over_rhoL",
            "C_eff_4d",
            "str_m0_reg_abs",
            "str_m2_bare_over_Mstar2",
            "str_m2_cinf_over_Mstar2",
            "str_m2_rankin_selberg_predicted_over_Mstar2",
            "str_m2_rankin_selberg_rel_err",
            "str_moment_ratios_cinf_over_bare",
            "uv_cancellation_without_low_energy_susy",
        },
        "b1a.modular_4d_c1a_n1_tower",
    )
    require_number(m4["modular_S_rel_err"], "m4.modular_S_rel_err", lo=0.0, hi=g1a["modular_invariance_max_rel_err"])
    require_number(m4["modular_T_rel_err"], "m4.modular_T_rel_err", lo=0.0, hi=g1a["modular_invariance_max_rel_err"])
    a0_base = require_int(m4["a_0_base_su2"], "m4.a_0_base_su2", lo=g1a["so16_4d_su2_a0_exact"], hi=g1a["so16_4d_su2_a0_exact"])
    a0_card = require_int(m4["a_0_matched_card"], "m4.a_0_matched_card", lo=str0, hi=str0)
    a0_grav = require_int(m4["a_0_with_graviton"], "m4.a_0_with_graviton", lo=str0 + 2, hi=str0 + 2)
    c4_base = require_number(m4["C4_integral_base"], "m4.C4_integral_base", hi=0.0, strict_hi=True)
    require_number(m4["C4_integral_quad_diff"], "m4.C4_integral_quad_diff", lo=0.0, hi=1e-25)
    c4_matched = require_number(m4["C4_integral_matched"], "m4.C4_integral_matched", hi=0.0, strict_hi=True)
    close(c4_matched, c4_base * (a0_card / a0_base), "m4.C4_scaling", rel=1e-12)

    mstar_w48 = C["Lambda_sp_W48_GeV"]
    mstar_cinf = C["Lambda_sp_Cinf_GeV"]
    rho_uv_bare_exp = -c4_matched * (mstar_w48 ** 4) / (2.0 * (2.0 * math.pi) ** 4)
    rho_uv_bare = require_number(m4["rho_uv_bare_W48_GeV4"], "m4.rho_uv_bare_W48_GeV4", lo=0.0, strict_lo=True)
    close(rho_uv_bare, rho_uv_bare_exp, "m4.rho_uv_bare_formula", rel=1e-12)
    rho_uv_cinf = require_number(m4["rho_uv_cinf_W48_GeV4"], "m4.rho_uv_cinf_W48_GeV4", lo=0.0, strict_lo=True)
    close(rho_uv_cinf, mu2 * rho_uv_bare, "m4.rho_uv_cinf_factorization", rel=1e-12)
    rho_uv_cinf_alt = require_number(m4["rho_uv_cinf_Cinf_GeV4"], "m4.rho_uv_cinf_Cinf_GeV4", lo=0.0, strict_lo=True)
    close(rho_uv_cinf_alt, rho_uv_cinf * (mstar_cinf / mstar_w48) ** 4, "m4.rho_uv_cinf_Cinf_scaling", rel=1e-12)
    rho_uv_grav = require_number(m4["rho_uv_cinf_with_graviton_GeV4"], "m4.rho_uv_cinf_with_graviton_GeV4", lo=0.0, strict_lo=True)
    close(rho_uv_grav, rho_uv_cinf * (a0_grav / a0_card), "m4.rho_uv_grav_scaling", rel=1e-12)

    log10_uv = math.log10(abs(rho_uv_cinf) / C["rho_Lambda_obs_GeV4"])
    close(m4["log10_rho_uv_cinf_over_rhoL"], log10_uv, "m4.log10_rho_uv_cinf_over_rhoL", rel=1e-11)
    log10_uv_grav = math.log10(abs(rho_uv_grav) / C["rho_Lambda_obs_GeV4"])
    close(m4["log10_rho_uv_cinf_with_graviton_over_rhoL"], log10_uv_grav, "m4.log10_rho_uv_grav", rel=1e-11)

    c_eff_4d = require_number(m4["C_eff_4d"], "m4.C_eff_4d", lo=0.0, hi=1e-6)
    str_m0_reg = require_number(m4["str_m0_reg_abs"], "m4.str_m0_reg_abs", lo=0.0)
    rs_pred = -(3.0 / (4.0 * math.pi ** 2)) * c4_matched
    close(m4["str_m2_rankin_selberg_predicted_over_Mstar2"], rs_pred, "m4.rs_pred", rel=1e-12)
    str_m2_bare = require_number(m4["str_m2_bare_over_Mstar2"], "m4.str_m2_bare", lo=0.0, strict_lo=True)
    str_m2_cinf = require_number(m4["str_m2_cinf_over_Mstar2"], "m4.str_m2_cinf", lo=0.0, strict_lo=True)
    close(str_m2_cinf, mu1 * str_m2_bare, "m4.str_m2_cinf_factorization", rel=1e-12)
    rs_err = abs(str_m2_bare - rs_pred) / abs(rs_pred)
    close(m4["str_m2_rankin_selberg_rel_err"], rs_err, "m4.rs_err_binding", rel=1e-6, absolute=1e-15)
    require(rs_err <= g1a["rankin_selberg_max_rel_err"], f"Rankin-Selberg mismatch {rs_err}")

    ratios = require_exact_keys(m4["str_moment_ratios_cinf_over_bare"], {"0", "1", "2", "3"}, "m4.moment_ratios")
    close(ratios["0"], mu0, "m4.ratio_0", rel=1e-12)
    close(ratios["1"], mu1, "m4.ratio_1", rel=1e-12)
    close(ratios["2"], mu2, "m4.ratio_2", rel=1e-12)
    close(ratios["3"], mu3, "m4.ratio_3", rel=1e-12)
    require_bool(m4["uv_cancellation_without_low_energy_susy"], "m4.uv_cancellation_without_low_energy_susy")

    # Broken-modular level-detuning control
    det = require_exact_keys(
        b1a["detuned_control"],
        {"delta_detune", "C_tot", "C_eff_detuned", "ceff_over_ctot", "log10_abs_str_m0_detuned"},
        "b1a.detuned_control",
    )
    require_number(det["delta_detune"], "det.delta_detune", lo=0.0, strict_lo=True)
    ct_det = require_number(det["C_tot"], "det.C_tot", lo=1.0)
    ce_det = require_number(det["C_eff_detuned"], "det.C_eff_detuned", lo=0.0)
    ratio_det = require_number(det["ceff_over_ctot"], "det.ceff_over_ctot", lo=g1a["detuned_control_min_ceff_ratio"])
    close(ratio_det, ce_det / ct_det, "det.ceff_over_ctot", rel=1e-9)
    require_number(det["log10_abs_str_m0_detuned"], "det.log10_abs_str_m0_detuned", lo=10.0)

    # Post-inflationary IR SSB vacuum-leak separation
    ir = require_exact_keys(
        b1a["ir_ssb_separation"],
        {
            "rungs",
            "total_post_inflation_leak_GeV4",
            "log10_total_ir_leak_over_rhoL",
            "max_decoupling_ratio_v2_over_Lsp2",
            "pq_r5_fa_tree_jump_GeV4",
            "pq_r5_fa_log10_over_rhoL",
            "ew_only_log10_over_rhoL",
            "qcd_only_log10_over_rhoL",
        },
        "b1a.ir_ssb_separation",
    )
    pinned_rungs = g1a["pinned_ir_ssb_rungs"]
    require(isinstance(ir["rungs"], list) and len(ir["rungs"]) == len(pinned_rungs), "ir.rungs count mismatch")
    total_leak = 0.0
    max_decoup = 0.0
    rung_logs = {}
    for got_r, exp_r in zip(ir["rungs"], pinned_rungs):
        require_exact_keys(
            got_r,
            {"name", "vev_GeV", "delta_rho_total_GeV4", "log10_abs_over_rhoL", "decoupling_v2_over_Lsp2"},
            f"ir.rung.{exp_r['name']}",
        )
        require(got_r["name"] == exp_r["name"], f"ir.rung name order mismatch: {got_r['name']} vs {exp_r['name']}")
        close(got_r["vev_GeV"], exp_r["vev_GeV"], f"ir.{exp_r['name']}.vev", rel=1e-12)
        exp_tot = exp_r["delta_rho_tree_GeV4"] + exp_r["delta_rho_1loop_CW_GeV4"] + exp_r["delta_rho_2loop_GeV4"]
        close(got_r["delta_rho_total_GeV4"], exp_tot, f"ir.{exp_r['name']}.total", rel=1e-12)
        exp_l10 = math.log10(abs(exp_tot) / C["rho_Lambda_obs_GeV4"])
        close(got_r["log10_abs_over_rhoL"], exp_l10, f"ir.{exp_r['name']}.log10", rel=1e-11)
        exp_dec = (exp_r["vev_GeV"] / mstar_w48) ** 2
        close(got_r["decoupling_v2_over_Lsp2"], exp_dec, f"ir.{exp_r['name']}.decoupling", rel=1e-11)
        total_leak += exp_tot
        max_decoup = max(max_decoup, exp_dec)
        rung_logs[exp_r["name"]] = exp_l10

    close(ir["total_post_inflation_leak_GeV4"], total_leak, "ir.total_leak", rel=1e-12)
    log10_ir = math.log10(abs(total_leak) / C["rho_Lambda_obs_GeV4"])
    close(ir["log10_total_ir_leak_over_rhoL"], log10_ir, "ir.log10_total_leak", rel=1e-11)
    close(ir["max_decoupling_ratio_v2_over_Lsp2"], max_decoup, "ir.max_decoupling", rel=1e-11)
    pq_r5_exp = -0.25 * C["lambda_PQ_R5"] * (C["f_a_R5_GeV"] ** 4)
    close(ir["pq_r5_fa_tree_jump_GeV4"], pq_r5_exp, "ir.pq_r5_jump", rel=1e-12)
    close(ir["pq_r5_fa_log10_over_rhoL"], math.log10(abs(pq_r5_exp) / C["rho_Lambda_obs_GeV4"]), "ir.pq_r5_log10", rel=1e-11)
    close(ir["ew_only_log10_over_rhoL"], rung_logs["EW_breaking_SM"], "ir.ew_log10", rel=1e-11)
    close(ir["qcd_only_log10_over_rhoL"], rung_logs["QCD_chiral_transition"], "ir.qcd_log10", rel=1e-11)

    # Pre-registered B1a label evaluation (recomputed from verified raw numbers)
    uv_div_cancelled = (
        c_eff_10d < c_tot_expected
        and c_eff_4d <= 1e-6
        and str_m0_reg <= g1a["str_m0_cancelled_max"]
        and rs_err <= g1a["rankin_selberg_max_rel_err"]
        and so16["moment_factorization_max_rel_err"] <= g1a["moment_factorization_max_rel_err"]
    )
    uv_cc_ok = log10_uv <= g1a["uv_cc_viable_log10_max"]
    ir_leak_ok = log10_ir <= g1a["ir_leak_viable_log10_max"]
    ir_decoupled = max_decoup <= g1a["ir_decoupling_ratio_max"]

    if uv_div_cancelled and uv_cc_ok and ir_leak_ok:
        label = "B1A_VIABLE"
    elif uv_div_cancelled and ir_decoupled:
        label = "B1A_UV_PARTIALLY_SCOPED"
    else:
        label = "B1A_OBSTRUCTED"

    return {
        "label": label,
        "uv_div_cancelled": uv_div_cancelled,
        "uv_cc_ok": uv_cc_ok,
        "ir_leak_ok": ir_leak_ok,
        "ir_decoupled": ir_decoupled,
        "log10_rho_uv_cinf_over_rhoL": log10_uv,
        "log10_total_ir_leak_over_rhoL": log10_ir,
        "max_decoupling_ratio_v2_over_Lsp2": max_decoup,
        "C_tot_10d": c_tot_expected,
        "C_eff_4d": c_eff_4d,
        "mu1_pos": mu1,
        "mu2_pos": mu2,
    }


def _gauss_2d_dchi2(w0: float, wa: float, spec: dict) -> float:
    u0 = (w0 - spec["w0_mean"]) / spec["w0_sigma"]
    ua = (wa - spec["wa_mean"]) / spec["wa_sigma"]
    rho = spec["rho_w0_wa"]
    return (u0 * u0 - 2.0 * rho * u0 * ua + ua * ua) / (1.0 - rho * rho)


def verify_b1b(b1b: dict) -> dict:
    finite_tree(b1b, no_null=True)
    require_exact_keys(
        b1b,
        {
            "probe",
            "schema_version",
            "controls",
            "w4_baseline_traps",
            "kds_level",
            "desi_bao_reference",
            "published_desi_calibration",
            "models",
        },
        "b1b",
    )
    require(b1b["probe"] == "B1b", "b1b.probe mismatch")
    require_int(b1b["schema_version"], "b1b.schema_version", lo=1, hi=1)
    C = DESIGN["constants"]
    g1b = DESIGN["b1b"]

    # Controls
    ctrl = require_exact_keys(
        b1b["controls"],
        {"g2_massive_photon_rel_err", "casimir_w1_rel_err", "cpl_chi2_lt_lcdm_chi2", "w26_live_admissible"},
        "b1b.controls",
    )
    require_number(ctrl["g2_massive_photon_rel_err"], "ctrl.g2", lo=0.0, hi=g1b["controls"]["g2_massive_photon_rel_err_max"])
    require_number(ctrl["casimir_w1_rel_err"], "ctrl.casimir", lo=0.0, hi=g1b["controls"]["casimir_w1_rel_err_max"])
    require(require_bool(ctrl["cpl_chi2_lt_lcdm_chi2"], "ctrl.cpl_lt_lcdm"), "CPL control failed")
    require(require_bool(ctrl["w26_live_admissible"], "ctrl.w26_live"), "live W26-1R2 gate failed")

    # W4 traps recomputed from frozen constants
    traps = require_exact_keys(
        b1b["w4_baseline_traps"],
        {
            "graviton_loop_rho_GeV4",
            "graviton_loop_log10_over_rhoL",
            "eternal_inflation_log10_P_zeta_max",
            "eternal_inflation_chi_at_P1_over_MP",
            "lH_min_top_p2sigma",
            "retrocausal_fires",
        },
        "b1b.w4_baseline_traps",
    )
    rho_grav_exp = 2.0 * (C["Lambda_sp_W48_GeV"] ** 4) / (64.0 * math.pi ** 2)
    log10_grav_exp = math.log10(rho_grav_exp / C["rho_Lambda_obs_GeV4"])
    close(traps["graviton_loop_rho_GeV4"], rho_grav_exp, "traps.rho_grav", rel=1e-11)
    close(traps["graviton_loop_log10_over_rhoL"], log10_grav_exp, "traps.log10_grav", rel=1e-11)
    # Closed-form eternal inflation P_zeta at chi = 100 M_P on singlet plateau
    u_inf = math.exp(-2.0 * 100.0 / math.sqrt(6.0))
    ln_pmax_exp = (
        math.log(C["lambda_S_inf"])
        + 4.0 * math.log1p(-u_inf)
        - math.log(128.0 * math.pi ** 2 * C["xi_S_inf"] ** 2)
        - 2.0 * math.log(u_inf)
    )
    log10_pmax_exp = ln_pmax_exp / math.log(10.0)
    close(traps["eternal_inflation_log10_P_zeta_max"], log10_pmax_exp, "traps.log10_P_zeta_max", rel=1e-6)
    require_number(traps["eternal_inflation_chi_at_P1_over_MP"], "traps.chi_P1", lo=10.0, hi=25.0)
    close(traps["lH_min_top_p2sigma"], C["lH_min_top_p2sigma"], "traps.lH_min", rel=1e-12)
    require(require_bool(traps["retrocausal_fires"], "traps.retrocausal_fires") is False, "retrocausal trap mismatch")

    # k_dS Bridge A identity
    kds = require_exact_keys(
        b1b["kds_level"],
        {"k_dS", "S_dS_bridgeA_nats", "gamma_BI_bridgeA", "fractional_spacing", "max_abs_1_plus_w_single_step"},
        "b1b.kds_level",
    )
    close(kds["k_dS"], C["k_dS_bridgeA"], "kds.k_dS", rel=1e-12)
    close(kds["S_dS_bridgeA_nats"], C["S_dS_bridgeA_nats"], "kds.S_dS", rel=1e-12)
    close(kds["gamma_BI_bridgeA"], C["gamma_BI_bridgeA"], "kds.gamma_BI", rel=1e-12)
    close(kds["fractional_spacing"], 1.0 / C["k_dS_bridgeA"], "kds.fractional_spacing", rel=1e-12)
    close(kds["max_abs_1_plus_w_single_step"], 1.0 / (3.0 * C["k_dS_bridgeA"] * math.log(4.0)), "kds.step_w", rel=1e-12)

    # DESI DR2 13-pt BAO + Planck reference
    ref = require_exact_keys(
        b1b["desi_bao_reference"],
        {"chi2_cpl", "cpl_Om", "cpl_h", "cpl_w0", "cpl_wa", "chi2_lcdm", "lcdm_Om", "lcdm_h", "lcdm_q0", "lcdm_delta_chi2"},
        "b1b.desi_bao_reference",
    )
    chi2_cpl = require_number(ref["chi2_cpl"], "ref.chi2_cpl", lo=0.0, hi=50.0, strict_lo=True)
    chi2_lcdm = require_number(ref["chi2_lcdm"], "ref.chi2_lcdm", lo=chi2_cpl, hi=50.0, strict_lo=True)
    require_number(ref["cpl_Om"], "ref.cpl_Om", lo=0.05, hi=0.7)
    require_number(ref["cpl_h"], "ref.cpl_h", lo=0.4, hi=1.0)
    require_number(ref["cpl_w0"], "ref.cpl_w0", lo=-3.0, hi=1.0)
    require_number(ref["cpl_wa"], "ref.cpl_wa", lo=-5.0, hi=3.0)
    require_number(ref["lcdm_Om"], "ref.lcdm_Om", lo=0.05, hi=0.7)
    require_number(ref["lcdm_h"], "ref.lcdm_h", lo=0.4, hi=1.0)
    require_number(ref["lcdm_q0"], "ref.lcdm_q0", lo=-2.0, hi=0.0, strict_hi=True)
    close(ref["lcdm_delta_chi2"], chi2_lcdm - chi2_cpl, "ref.lcdm_delta_chi2", rel=1e-9, absolute=1e-9)

    # Published DESI DR2 + CMB + SN calibration check
    pub_specs = g1b["desi_dr2_published_projections"]
    pub_keys = ("DESI_CMB_PantheonPlus", "DESI_CMB_Union3", "DESI_CMB_DESY5")
    pub_cal = require_exact_keys(b1b["published_desi_calibration"], set(pub_keys), "b1b.published_desi_calibration")
    for dk in pub_keys:
        exp_dc2 = _gauss_2d_dchi2(-1.0, 0.0, pub_specs[dk])
        close(pub_cal[dk], exp_dc2, f"pub_cal.{dk}", rel=1e-9, absolute=1e-9)
        close(exp_dc2, pub_specs[dk]["published_lcdm_dchi2"], f"pub_cal.{dk}_vs_tableVI", rel=1e-5, absolute=1e-5)

    # Evaluate every required Type II_1 / k_dS horizon model
    models = require_exact_keys(b1b["models"], set(g1b["required_models"]), "b1b.models")
    per_model = {}
    any_viable = False
    any_partial = False
    max_w2_passed = 0
    min_traps_fired = 3

    for name in g1b["required_models"]:
        m = require_exact_keys(
            models[name],
            {
                "family",
                "T1_delta_a_e",
                "T2_casimir_ratio",
                "T3_eta",
                "T4_continuable",
                "T4_local_causal",
                "T4_n_neg_poles",
                "T4_min_cut_spectral_weight",
                "T4_growth_excess",
                "T4_w26_admissible",
                "T5_chi2_bao_planck",
                "T5_delta_chi2_bao_planck",
                "T5_q0",
                "Om",
                "h",
                "w0",
                "wa",
                "max_abs_1_plus_w_z0_3",
                "n_fitted_params",
                "radiative_stability_max_log10_leak",
                "model_log10_P_zeta_max",
                "graviton_trap_fires",
                "eternal_inflation_trap_fires",
                "non_circularity_trap_fires",
                "desi_proj_dchi2",
            },
            f"b1b.models.{name}",
        )
        require_str(m["family"], f"{name}.family")
        t1_val = require_number(m["T1_delta_a_e"], f"{name}.T1_delta_a_e", lo=-1.0, hi=1.0)
        t2_val = require_number(m["T2_casimir_ratio"], f"{name}.T2_casimir_ratio", lo=-1.0, hi=10.0)
        t3_val = require_number(m["T3_eta"], f"{name}.T3_eta", lo=0.0, hi=1.0)
        t4_cont = require_bool(m["T4_continuable"], f"{name}.T4_continuable")
        t4_loc = require_bool(m["T4_local_causal"], f"{name}.T4_local_causal")
        t4_poles = require_int(m["T4_n_neg_poles"], f"{name}.T4_n_neg_poles", lo=0)
        t4_msw = require_number(m["T4_min_cut_spectral_weight"], f"{name}.T4_min_cut_spectral_weight")
        t4_ge = require_number(m["T4_growth_excess"], f"{name}.T4_growth_excess")
        t4_w26 = require_bool(m["T4_w26_admissible"], f"{name}.T4_w26_admissible")
        t5_chi2 = require_number(m["T5_chi2_bao_planck"], f"{name}.T5_chi2", lo=0.0)
        t5_dchi2 = require_number(m["T5_delta_chi2_bao_planck"], f"{name}.T5_dchi2", lo=-1e-6)
        close(t5_dchi2, t5_chi2 - chi2_cpl, f"{name}.T5_dchi2_binding", rel=1e-7, absolute=1e-6)
        t5_q0 = require_number(m["T5_q0"], f"{name}.T5_q0", lo=-3.0, hi=2.0)
        require_number(m["Om"], f"{name}.Om", lo=0.05, hi=0.7)
        require_number(m["h"], f"{name}.h", lo=0.4, hi=1.0)
        w0 = require_number(m["w0"], f"{name}.w0", lo=-3.0, hi=1.0)
        wa = require_number(m["wa"], f"{name}.wa", lo=-5.0, hi=5.0)
        max_1pw = require_number(m["max_abs_1_plus_w_z0_3"], f"{name}.max_abs_1_plus_w", lo=0.0)
        n_fit = require_int(m["n_fitted_params"], f"{name}.n_fitted_params", lo=0, hi=10)
        rad_leak = require_number(m["radiative_stability_max_log10_leak"], f"{name}.rad_leak", lo=-200.0, hi=200.0)
        mod_pzeta = require_number(m["model_log10_P_zeta_max"], f"{name}.model_log10_P_zeta_max", lo=-200.0, hi=200.0)

        grav_fires = require_bool(m["graviton_trap_fires"], f"{name}.graviton_trap_fires")
        et_fires = require_bool(m["eternal_inflation_trap_fires"], f"{name}.eternal_inflation_trap_fires")
        nc_fires = require_bool(m["non_circularity_trap_fires"], f"{name}.non_circularity_trap_fires")
        require(nc_fires == (n_fit > g1b["w4_traps"]["non_circularity_n_fitted_max"]), f"{name}.nc_fires contradiction")
        require(grav_fires == (rad_leak > g1b["w4_traps"]["graviton_loop_log10_max"]), f"{name}.grav_fires contradiction")
        require(et_fires == (mod_pzeta >= g1b["w4_traps"]["eternal_inflation_log10_P_zeta_max"]), f"{name}.et_fires contradiction")

        proj = require_exact_keys(m["desi_proj_dchi2"], set(pub_keys), f"{name}.desi_proj_dchi2")
        proj_checked = {}
        for dk in pub_keys:
            exp_p = _gauss_2d_dchi2(w0, wa, pub_specs[dk])
            val_p = require_number(proj[dk], f"{name}.desi_proj.{dk}", lo=0.0)
            close(val_p, exp_p, f"{name}.desi_proj.{dk}_binding", rel=1e-7, absolute=1e-6)
            proj_checked[dk] = exp_p

        t1_ok = abs(t1_val) <= g1b["t1_g2_abs_max"]
        t2_ok = abs(t2_val - 1.0) <= g1b["t2_casimir_rel_dev_max"]
        t3_ok = 0.0 <= t3_val <= g1b["t3_microscope_eta_max"]
        t4_ok = (
            t4_cont
            and t4_loc
            and t4_poles == 0
            and t4_msw >= g1b["t4_spectral_weight_min"]
            and t4_ge <= g1b["t4_growth_excess_max"]
            and t4_w26
        )
        t5_bao_ok = (t5_dchi2 <= g1b["t5_bao_delta_chi2_max"]) and (t5_q0 < 0.0)
        t5_pub_all_2sig = all(v <= g1b["t5_published_2sigma_dchi2_max"] for v in proj_checked.values())
        observable_desi_quad = (
            (abs(1.0 + w0) >= g1b["observable_abs_1_plus_w0_min"] or abs(wa) >= g1b["observable_abs_wa_min"])
            and wa < 0.0
        )

        w2_count = sum([t1_ok, t2_ok, t3_ok, t4_ok, t5_bao_ok])
        traps_count = sum([grav_fires, et_fires, nc_fires])
        max_w2_passed = max(max_w2_passed, w2_count)
        min_traps_fired = min(min_traps_fired, traps_count)

        viable_m = (
            w2_count == 5
            and t5_pub_all_2sig
            and observable_desi_quad
            and traps_count == 0
            and rad_leak <= 0.0
        )
        partial_m = (
            (not viable_m)
            and w2_count >= 4
            and traps_count <= 1
            and t5_bao_ok
            and observable_desi_quad
        )
        any_viable = any_viable or viable_m
        any_partial = any_partial or partial_m

        per_model[name] = {
            "T1_pass": t1_ok,
            "T2_pass": t2_ok,
            "T3_pass": t3_ok,
            "T4_pass": t4_ok,
            "T5_bao_pass": t5_bao_ok,
            "T5_published_all_2sigma": t5_pub_all_2sig,
            "w2_tests_passed": w2_count,
            "w4_traps_fired": traps_count,
            "observable_desi_quadrant": observable_desi_quad,
            "w0": w0,
            "wa": wa,
            "max_abs_1_plus_w_z0_3": max_1pw,
            "T5_delta_chi2_bao_planck": t5_dchi2,
            "T5_q0": t5_q0,
            "desi_proj_dchi2": proj_checked,
            "viable": viable_m,
            "partial": partial_m,
        }

    if any_viable:
        label = "B1B_VIABLE"
    elif any_partial:
        label = "B1B_PARTIALLY_SCOPED"
    else:
        label = "B1B_OBSTRUCTED"

    return {
        "label": label,
        "max_w2_tests_passed": max_w2_passed,
        "min_w4_traps_fired": min_traps_fired,
        "any_viable": any_viable,
        "any_partial": any_partial,
        "models": per_model,
    }


def verify_lean_audit(lean_audit: dict, root: Path = HERE) -> dict:
    finite_tree(lean_audit, no_null=True)
    require_exact_keys(
        lean_audit,
        {
            "schema",
            "lean_version",
            "source_file",
            "source_sha256",
            "theorems",
            "theorem_names",
            "imports",
            "sorry_count",
            "warnings",
            "axioms",
            "semantic_mutations_total",
            "semantic_mutations_killed",
            "all_mutations_killed",
            "mutations",
        },
        "lean_audit",
    )
    lg = DESIGN["lean"]
    require(lean_audit["schema"] == DESIGN["schema"], "lean_audit.schema mismatch")
    require(lg["required_version"] in require_str(lean_audit["lean_version"], "lean.version"), "Lean version must be 4.36.0")
    require(lean_audit["source_file"] == lg["file"], "lean_audit.source_file mismatch")

    lean_path = root / lg["file"]
    require(lean_path.is_file(), f"missing Lean file: {lg['file']}")
    raw_bytes = lean_path.read_bytes()
    actual_sha = digest(raw_bytes)
    require(lean_audit["source_sha256"] == actual_sha, "lean_audit.source_sha256 mismatch vs actual Lean file")

    text = raw_bytes.decode("utf-8")
    require(not IMPORT_RE.search(text), "Lean source contains explicit import")
    require(not FORBIDDEN_LEAN_RE.search(text), "Lean source contains sorry/admit/axiom/native_decide")
    found_thms = THEOREM_RE.findall(text)
    require(len(found_thms) == len(set(found_thms)), "duplicate theorem names in Lean file")

    n_thm = require_int(lean_audit["theorems"], "lean.theorems", lo=lg["min_theorems"])
    require(lean_audit["theorem_names"] == found_thms, "lean_audit.theorem_names mismatch vs Lean source")
    require(n_thm == len(found_thms), "lean_audit.theorems count mismatch vs Lean source")
    require_int(lean_audit["imports"], "lean.imports", lo=0, hi=0)
    require_int(lean_audit["sorry_count"], "lean.sorry_count", lo=0, hi=0)
    require_int(lean_audit["warnings"], "lean.warnings", lo=0, hi=0)
    require(lean_audit["axioms"] == [], "Lean axioms list must be empty []")

    muts = lean_audit["mutations"]
    require(isinstance(muts, list) and len(muts) == n_thm, "lean.mutations list length != theorems")
    n_tot = require_int(lean_audit["semantic_mutations_total"], "lean.mut_total", lo=n_thm, hi=n_thm)
    n_kill = require_int(lean_audit["semantic_mutations_killed"], "lean.mut_killed", lo=n_thm, hi=n_thm)
    require(require_bool(lean_audit["all_mutations_killed"], "lean.all_killed"), "all_mutations_killed must be True")

    seen_mut = set()
    for row in muts:
        require_exact_keys(row, {"theorem", "killed", "returncode", "mutated_sha256"}, "lean.mutation_row")
        tname = require_str(row["theorem"], "mut.theorem")
        require(tname in found_thms and tname not in seen_mut, f"invalid or duplicate mutated theorem {tname}")
        seen_mut.add(tname)
        require(require_bool(row["killed"], f"mut.{tname}.killed"), f"mutation survived for {tname}")
        require_int(row["returncode"], f"mut.{tname}.returncode", lo=1)
        msha = require_str(row["mutated_sha256"], f"mut.{tname}.sha", pattern=HEX64_RE)
        require(msha != actual_sha, f"mutated source unchanged for {tname}")

    return {
        "theorems": n_thm,
        "semantic_mutations_killed": n_kill,
        "semantic_mutations_total": n_tot,
        "axioms": [],
        "source_sha256": actual_sha,
    }


def verify_gigalean_pins(gigalean: dict) -> dict:
    finite_tree(gigalean, no_null=True)
    require_exact_keys(
        gigalean,
        {"schema", "mode", "vbm_writes_performed", "endpoint", "corpus_stats", "records"},
        "gigalean",
    )
    require(gigalean["schema"] == DESIGN["schema"], "gigalean.schema mismatch")
    require(gigalean["mode"] == "read_only_get_only", "gigalean.mode must be read_only_get_only")
    require_int(gigalean["vbm_writes_performed"], "gigalean.vbm_writes", lo=0, hi=0)
    require(gigalean["endpoint"] == "https://api.gigalean.org/api/v1/decls", "gigalean.endpoint mismatch")
    stats = require_exact_keys(
        gigalean["corpus_stats"],
        {"checked_at_utc", "lean4_total_files", "total_repositories", "total_formalized_papers"},
        "gigalean.corpus_stats",
    )
    require_str(stats["checked_at_utc"], "gigalean.checked_at_utc")
    require_int(stats["lean4_total_files"], "gigalean.lean4_total_files", lo=1_000_000)
    require_int(stats["total_repositories"], "gigalean.total_repositories", lo=400)
    require_int(stats["total_formalized_papers"], "gigalean.total_formalized_papers", lo=10_000)

    records = gigalean["records"]
    pins = DESIGN["gigalean_pins"]
    require(isinstance(records, list) and len(records) == len(pins), "gigalean record count mismatch")
    by_key = {}
    for row in records:
        require_exact_keys(
            row,
            {
                "repo",
                "path",
                "module",
                "role",
                "sha",
                "url",
                "sorry_count",
                "axiom_count",
                "custom_axioms",
                "declaration_count",
                "theorem_count",
                "declarations_sha256",
                "declarations",
                "theorem_names",
            },
            "gigalean.record",
        )
        key = (row["repo"], row["path"])
        require(key not in by_key, f"duplicate gigalean key: {key}")
        by_key[key] = row

    total_decls = 0
    for pin in pins:
        key = (pin["repo"], pin["path"])
        require(key in by_key, f"missing gigalean pin: {key}")
        row = by_key[key]
        require(row["module"] == pin["module"], f"gigalean module mismatch for {pin['path']}")
        require(row["role"] == pin["role"], f"gigalean role mismatch for {pin['path']}")
        require(row["sha"] == pin["head_sha"], f"gigalean head_sha mismatch for {pin['path']}")
        expected_url = f"https://github.com/{pin['repo']}/blob/{pin['head_sha']}/{pin['path']}"
        require(row["url"] == expected_url, f"gigalean url mismatch for {pin['path']}")
        require_int(row["sorry_count"], f"gigalean.{pin['path']}.sorry", lo=0, hi=0)
        require_int(row["axiom_count"], f"gigalean.{pin['path']}.axiom", lo=0, hi=0)
        require(row["custom_axioms"] == [], f"gigalean custom axioms for {pin['path']}")

        decls = row["declarations"]
        require(isinstance(decls, list), f"gigalean declarations must be list for {pin['path']}")
        decl_cnt = require_int(row["declaration_count"], f"gigalean.{pin['path']}.decl_cnt", lo=pin["declaration_count"], hi=pin["declaration_count"])
        require(len(decls) == decl_cnt, f"gigalean declaration_count contradicts list length for {pin['path']}")

        normalized = []
        for d in decls:
            require_exact_keys(d, {"kind", "name", "signature_sha256"}, f"gigalean.decl.{pin['path']}")
            normalized.append({
                "kind": require_str(d["kind"], "decl.kind"),
                "name": require_str(d["name"], "decl.name"),
                "signature_sha256": require_str(d["signature_sha256"], "decl.sig_sha", pattern=HEX64_RE),
            })
        actual_sha = digest(canonical(normalized))
        require(actual_sha == pin["declarations_sha256"], f"gigalean declarations_sha256 mismatch for {pin['path']}")
        require(row["declarations_sha256"] == pin["declarations_sha256"], f"gigalean stored declarations_sha256 mismatch for {pin['path']}")

        exp_thms = [d["name"] for d in normalized if d["kind"] in ("lemma", "theorem")]
        thm_cnt = require_int(row["theorem_count"], f"gigalean.{pin['path']}.thm_cnt", lo=pin["theorem_count"], hi=pin["theorem_count"])
        require(len(exp_thms) == thm_cnt and row["theorem_names"] == exp_thms, f"gigalean theorems mismatch for {pin['path']}")
        total_decls += decl_cnt

    return {"verified_records": len(pins), "total_declarations": total_decls, "vbm_writes_performed": 0}


def verify_figure_data(fig_data: dict, b1a_summary: dict, b1b_summary: dict, root: Path = HERE) -> dict:
    finite_tree(fig_data, no_null=True)
    require_exact_keys(
        fig_data,
        {"schema", "figures", "b1a_anchors", "b1b_anchors"},
        "figure_data",
    )
    require(fig_data["schema"] == DESIGN["schema"], "figure_data.schema mismatch")

    figs = fig_data["figures"]
    req_names = tuple(DESIGN["figures"]["required_basenames"])
    require(isinstance(figs, list) and len(figs) == len(req_names) and len(figs) >= DESIGN["figures"]["min_figures"], "figure count mismatch")
    by_base = {}
    for row in figs:
        require_exact_keys(row, {"basename", "pdf", "png", "pdf_sha256", "png_sha256", "png_dpi", "embedded_fonts", "pdf_image_count"}, "figure_row")
        base = require_str(row["basename"], "fig.basename")
        require(base not in by_base, f"duplicate figure basename {base}")
        by_base[base] = row
        pdf_p = root / require_str(row["pdf"], f"fig.{base}.pdf")
        png_p = root / require_str(row["png"], f"fig.{base}.png")
        require(pdf_p.is_file() and png_p.is_file(), f"missing figure files for {base}")
        require(digest(pdf_p.read_bytes()) == require_str(row["pdf_sha256"], f"fig.{base}.pdf_sha", pattern=HEX64_RE), f"pdf sha drift {base}")
        require(digest(png_p.read_bytes()) == require_str(row["png_sha256"], f"fig.{base}.png_sha", pattern=HEX64_RE), f"png sha drift {base}")
        require_int(row["png_dpi"], f"fig.{base}.dpi", lo=DESIGN["figures"]["required_png_dpi"])
        require_int(row["pdf_image_count"], f"fig.{base}.pdf_image_count", lo=0, hi=0)
        fonts = row["embedded_fonts"]
        require(isinstance(fonts, list) and len(fonts) >= 1, f"no embedded fonts for {base}")
        req_font = DESIGN["figures"]["required_font_substring"].lower()
        for f in fonts:
            require(req_font in require_str(f, f"fig.{base}.font").lower(), f"non-Arial font {f!r} in {base}")
    require(set(by_base) == set(req_names), "figure basenames mismatch")

    # Cross-bind plotted figure anchors against verified B1a and B1b summaries (closes Level-5 L09)
    a1 = require_exact_keys(
        fig_data["b1a_anchors"],
        {"log10_rho_uv_cinf_over_rhoL", "log10_total_ir_leak_over_rhoL", "max_decoupling_ratio_v2_over_Lsp2", "C_tot_10d", "C_eff_4d"},
        "figure_data.b1a_anchors",
    )
    close(a1["log10_rho_uv_cinf_over_rhoL"], b1a_summary["log10_rho_uv_cinf_over_rhoL"], "fig.b1a.uv", rel=1e-10)
    close(a1["log10_total_ir_leak_over_rhoL"], b1a_summary["log10_total_ir_leak_over_rhoL"], "fig.b1a.ir", rel=1e-10)
    close(a1["max_decoupling_ratio_v2_over_Lsp2"], b1a_summary["max_decoupling_ratio_v2_over_Lsp2"], "fig.b1a.decoup", rel=1e-10)
    close(a1["C_tot_10d"], b1a_summary["C_tot_10d"], "fig.b1a.C_tot", rel=1e-10)
    close(a1["C_eff_4d"], b1a_summary["C_eff_4d"], "fig.b1a.C_eff", rel=1e-10, absolute=1e-12)

    a2 = require_exact_keys(
        fig_data["b1b_anchors"],
        {"max_w2_tests_passed", "min_w4_traps_fired", "model_w0_wa_dchi2"},
        "figure_data.b1b_anchors",
    )
    require_int(a2["max_w2_tests_passed"], "fig.b1b.max_w2", lo=b1b_summary["max_w2_tests_passed"], hi=b1b_summary["max_w2_tests_passed"])
    require_int(a2["min_w4_traps_fired"], "fig.b1b.min_traps", lo=b1b_summary["min_w4_traps_fired"], hi=b1b_summary["min_w4_traps_fired"])
    mw = require_exact_keys(a2["model_w0_wa_dchi2"], set(DESIGN["b1b"]["required_models"]), "fig.b1b.model_w0_wa_dchi2")
    for mname, mres in b1b_summary["models"].items():
        row = require_exact_keys(mw[mname], {"w0", "wa", "T5_delta_chi2_bao_planck", "w2_tests_passed", "w4_traps_fired"}, f"fig.b1b.{mname}")
        close(row["w0"], mres["w0"], f"fig.{mname}.w0", rel=1e-10, absolute=1e-12)
        close(row["wa"], mres["wa"], f"fig.{mname}.wa", rel=1e-10, absolute=1e-12)
        close(row["T5_delta_chi2_bao_planck"], mres["T5_delta_chi2_bao_planck"], f"fig.{mname}.dchi2", rel=1e-10, absolute=1e-9)
        require_int(row["w2_tests_passed"], f"fig.{mname}.w2", lo=mres["w2_tests_passed"], hi=mres["w2_tests_passed"])
        require_int(row["w4_traps_fired"], f"fig.{mname}.traps", lo=mres["w4_traps_fired"], hi=mres["w4_traps_fired"])

    return {"figures_verified": len(figs), "basenames": list(req_names)}


def evaluate(
    *,
    spark_replay: dict,
    b1a: dict,
    b1b: dict,
    lean_audit: dict,
    gigalean: dict,
    figure_data: dict,
    root: Path = HERE,
) -> dict:
    """Fail-closed top-level verdict evaluator. Never throws on invalid evidence: returns INVALID_RESULTS_FAIL_CLOSED."""
    try:
        sp_sum = verify_spark_replay(spark_replay, b1a, b1b)
        b1a_sum = verify_b1a(b1a)
        b1b_sum = verify_b1b(b1b)
        lean_sum = verify_lean_audit(lean_audit, root=root)
        giga_sum = verify_gigalean_pins(gigalean)
        fig_sum = verify_figure_data(figure_data, b1a_sum, b1b_sum, root=root)
    except Exception as exc:
        return {
            "schema": DESIGN["schema"],
            "track": DESIGN["track"],
            "verdict": "INVALID_RESULTS_FAIL_CLOSED",
            "integrity": {"ok": False, "error": str(exc)},
        }

    la, lb = b1a_sum["label"], b1b_sum["label"]
    if la == "B1A_VIABLE" or lb == "B1B_VIABLE":
        overall = "BOUNDARY1_MECHANISM_VIABLE"
    elif la == "B1A_UV_PARTIALLY_SCOPED" or lb == "B1B_PARTIALLY_SCOPED":
        overall = "BOUNDARY1_PARTIALLY_SCOPED"
    else:
        overall = "BOUNDARY1_OBSTRUCTED"
    require(overall in ALLOWED_VERDICTS, f"unexpected verdict {overall}")

    return {
        "schema": DESIGN["schema"],
        "track": DESIGN["track"],
        "verdict": overall,
        "integrity": {"ok": True, "error": None},
        "b1a": b1a_sum,
        "b1b": b1b_sum,
        "spark": sp_sum,
        "lean": lean_sum,
        "gigalean": giga_sum,
        "figures": fig_sum,
    }


def load_and_evaluate(root: Path = HERE) -> dict:
    res = root / "results"
    return evaluate(
        spark_replay=parse((res / "spark_replay.json").read_bytes()),
        b1a=parse((res / "b1a_misaligned_susy.json").read_bytes()),
        b1b=parse((res / "b1b_holographic_desi.json").read_bytes()),
        lean_audit=parse((res / "lean_audit.json").read_bytes()),
        gigalean=parse((res / "gigalean_pins.json").read_bytes()),
        figure_data=parse((res / "figure_data.json").read_bytes()),
        root=root,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="Re-evaluate results and check against results/verdict.json")
    parser.add_argument("--write", action="store_true", help="Write recomputed results/verdict.json")
    parser.add_argument("--root", type=Path, default=HERE)
    args = parser.parse_args()
    root = args.root.resolve()

    out = load_and_evaluate(root)
    if args.write:
        require(out["integrity"]["ok"], f"refusing to write failed verdict: {out['integrity']['error']}")
        target = root / "results" / "verdict.json"
        target.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Wrote verified verdict: {out['verdict']} (B1a={out['b1a']['label']}, B1b={out['b1b']['label']})")
        return

    if args.check:
        require(out["integrity"]["ok"], f"verdict integrity FAILED: {out['integrity']['error']}")
        saved = parse((root / "results" / "verdict.json").read_bytes())
        require(canonical(saved) == canonical(out), "saved results/verdict.json drift vs live reducer")
        print(
            f"verdict.py --check PASS: verdict={out['verdict']} "
            f"(B1a={out['b1a']['label']}, B1b={out['b1b']['label']}, "
            f"Lean={out['lean']['theorems']}/{out['lean']['semantic_mutations_killed']})"
        )
        return

    print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
