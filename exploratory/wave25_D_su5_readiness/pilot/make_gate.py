#!/usr/bin/env python3
"""Write pilot/design_gate.json. Run once, before any N = 5 evaluation or sweep.

The two vendored source files are pinned by SHA-256 read from the Track 24I mirror,
so the frozen gate names the exact kernel code the pilot will import.
"""
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = ("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
       "wave24-track24i-ikkt-unpolarized-reweighting-preflight-2026-12-04")


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def main():
    vendored = []
    for rel in ("kernel/model.py", "kernel/reference.py"):
        vendored.append({"file": rel, "source": "Track 24I mirror, read-only",
                         "sha256": sha256(os.path.join(SRC, rel))})
    gate = {
        "lane": "wave25_D_su5_readiness/pilot",
        "owner": "@swift-quartz",
        "question": ("Phase-quenched SU(5) HMC on the DGX Spark CPU, 40 CPU-minutes per start, "
                     "one leapfrog setting: does the phase resolve (blocked SNR >= 5), do two "
                     "independent starts agree, and does each chain qualify on blocks at its "
                     "measured mixing?"),
        "scope": ("Massless Omega = 0 model, phase-quenched sampling with reweighting. No Complex "
                  "Langevin, no linear-contour deformation, no polarized Omega -> 0, no GPU. "
                  "Finite-N numerical pilot only. Erratum 62: no Link 2 physics credit from this pilot. "
                  "Nothing here establishes large-N order, a Lorentzian time direction, or (3+1)D expansion."),
        "freeze_note": ("Committed before any N = 5 kernel evaluation, any N = 5 sweep or any remote "
                        "launch. The priors are the projection in ../results.json (commit d959b63): "
                        "central 0.481 s per sweep on the Mac, phi(5) in [0.392, 0.421], per-sample sd 0.751, "
                        "tau_max 5.81 at SU(4). The priors are used only in the checkpoint and in reporting, "
                        "never as verdict thresholds."),
        "backend": {
            "machine": "NVIDIA DGX Spark, Linux aarch64, multi-core Arm CPU, 128 GB unified memory",
            "access": "tracked experiment runner only, backend ssh, host 100.76.107.42 (director steer 83); no raw ssh or scp",
            "heavy_jobs_for_track": 1,
            "threads": {"OMP_NUM_THREADS": 4, "OPENBLAS_NUM_THREADS": 4, "MKL_NUM_THREADS": 4,
                        "PYTHONDONTWRITEBYTECODE": 1},
            "portability": "run script uses python3 with numpy and scipy only; no macOS or Homebrew paths",
            "remote_spend_usd": 0,
            "gpu": "none",
        },
        "vendored_code": vendored,
        "not_vendored": ("sampler.py and shape_diagnostics.py depend on storage.py, whose checkpoint and "
                         "design-file loader is specific to the 24I run. The pilot driver is written fresh "
                         "and saves checkpoints with numpy plus JSON metadata."),
        "conventions": {
            "N": 5,
            "d": 24,
            "fermion_matrix_size": 384,
            "boson_action": "S_B from kernel/model.py boson(): sum of squared brackets divided by 4",
            "ward_target_4SB": 432,
            "phase": "kernel/model.py phase(): pivoted skew Schur elimination, divided by the anchor phase phase0",
            "h_initial": 0.048,
            "warmup_sweeps": 600,
            "adapt": ("during the first 500 sweeps, every 50 sweeps h <- clip(h exp(0.5 (accept - 0.78)), "
                      "0.012, 0.13); frozen thereafter"),
            "leapfrog": "uniform integer 7 to 15 steps, step jitter U(0.9, 1.1)",
            "refresh": ("every 8th sweep after the HMC move, exact radial refresh S_B' ~ Gamma(18 d / 4, 1) "
                        "with x -> x (S_B'/S_B)^(1/4) and the force rescaling used by the 24I sampler"),
            "radius": "R = sqrt(sum over I and a of x[I,a]^2), the pilot's own definition",
        },
        "starts": {
            "spread": {"init": "x[I,a] ~ N(0, 0.45^2)", "seed": 51001},
            "near_commuting": {"init": ("x[I,a] ~ N(0, 0.18^2), plus N(0, 0.85^2) added to the 4 Cartan "
                                        "columns"), "seed": 51002},
        },
        "budget": {
            "per_start_cpu_s": 2400,
            "unit": "process CPU seconds (time.process_time), burn included",
            "chunk_cpu_s": 300,
            "order": "pre-flight, then N = 4 regression, then spread start, then near-commuting start; serial, one job",
            "ledger_cap_cpu_s": 7200,
            "ledger_note": "the ledger counts pre-flight, regression and both starts",
        },
        "checkpoint": {
            "at_cpu_s": 960,
            "per_sweep_cost": "c_meas = CPU seconds so far / sweeps so far",
            "n_post_projection": "floor(2400 / c_meas) - 600",
            "tau_star": "floor(n_post_projection / 8) / 20, the largest tau_max that still qualifies on blocks",
            "tau_max": ("Geyer initial-positive monotone FFT estimate over phase_real, phase_imag, S_B and R "
                        "(24I stats.py definition); needs at least 1000 post-burn rows, otherwise defer, "
                        "but never beyond 1200 CPU s"),
            "stop": "BLOCKED-MIXING if tau_max > tau_star: stop this start and write the record",
        },
        "analysis": {
            "burn": 600,
            "tau": "24I definition: Geyer over phase_real, phase_imag, S_B and R; tau_max is the maximum",
            "block": "B = max(50, ceil(20 tau_max)); blocked standard errors (24I definition)",
            "qualification": "post-burn rows n_post >= 8 B per start",
            "SNR": "|complex phase mean| / SE, SE = sqrt(var_real + var_imag) over blocks (24I definition)",
            "start_agreement": "|mean_spread - mean_near_commuting| <= 3 sqrt(SE_spread^2 + SE_nc^2), complex, both components",
            "ward": "phase-quenched 4 <S_B> against 432: |difference| <= 3 SE (blocked)",
            "mobility": ("pooled 25th and 75th percentiles of R over post-burn rows of both starts; each start's "
                         "first and second halves each show at least two low-to-high or high-to-low traversals"),
            "numerical": "numerical-failure attempts <= 1 percent; post-warmup acceptance >= 0.5",
        },
        "pre_flight": {
            "n5_kernel": {
                "configs": 3,
                "seed": 52001,
                "reference": "kernel/reference.py DenseReference (dense LU for the force, Householder Pfaffian for the phase)",
                "tolerances": {"relative_force": 2e-6, "action_abs": 2e-9, "logabs_abs": 2e-9,
                               "phase_abs": 2e-9, "reverse_relative": 2e-9},
                "reverse": "a leapfrog trajectory followed by reversed momentum returns to the start within reverse_relative",
                "continuity": ("over 32 substeps per drift segment at fixed paths, the maximum adjacent phase "
                               "increment is below pi/2 (diagnostic only, not a zero-crossing certificate)"),
            },
            "negative_control": ("Model(5, drop_last=True), which deletes the gamma-bar-10 term, must FAIL the "
                                 "n5_kernel checks; a prefix of at most 100 post-burn rows must FAIL qualification"),
            "smoke_regression_N4": {
                "chain": "N = 4 spread start, 600 burn sweeps plus 2400 measured sweeps",
                "reference": "24I su4_spread phase 0.5422294785 with SE 0.0167332 (su4.json)",
                "rule": ("|difference| <= 3 sqrt(SE_new^2 + SE_24I^2); a FAIL is a driver bug and blocks the "
                         "SU(5) starts"),
            },
        },
        "verdict_rules": {
            "PILOT-QUALIFIES": ("both starts qualify on blocks, SNR >= 5 for both, starts agree, Ward within 3 SE, "
                                "mobility PASS and numerical PASS"),
            "PILOT-MARGINAL": "both qualify on blocks, 2 <= SNR < 5 for at least one start, everything else passes",
            "PILOT-NO-GO": "a qualified start has SNR < 2, or the starts disagree after mobility PASS",
            "PILOT-BLOCKED-MIXING": "a start fails the block rule at the checkpoint or at the end",
            "INCOMPLETE": "a pre-flight failure is a blocker, not a verdict: fix the driver and re-freeze before any sweep",
        },
        "precedence": ("pre-flight FAIL stops before any sweep; BLOCKED-MIXING precedes NO-GO, as in the lane "
                       "report (decisions D02)"),
        "outputs": {
            "chains": "pilot/runs/<start>_<chunk>.npz with rows, final state and JSON metadata carrying SHA-256",
            "results": "pilot/results.json, RFC 8259, written with allow_nan=False",
            "report": "pilot/report.md with a verdict per task and Honest Open Limits",
            "handoff": "pilot/handoff.json, with one tamper test per headline field",
        },
        "nickel_export": {
            "status": "not part of this freeze and not part of the verdict",
            "note": ("fixed-plane sums D, U_plus, U_minus and M from nickel's report can be added to the rows only "
                     "after nickel freezes Q(p) and the momentum grid. The 24I stored chains cannot supply them."),
        },
        "figures": "none",
        "hygiene": {
            "tests": "pytest -p no:cacheprovider -W error -v, 0 failed, 0 skipped, 0 warnings, teardown removes pycache",
            "banned_token": "zero case-insensitive occurrences in files, identifiers and commit messages",
            "git": "commit on wave25/d-su5-readiness, never push, never open a PR, never edit paper folders",
        },
        "limits": [
            "One N = 5 chain per start. The pilot gives no volume or N scaling beyond that single N.",
            "Two starts test agreement, which is necessary for ergodicity but not sufficient.",
            "The phase at N = 5 is compared with the projection, not with a physics expectation.",
            "A GO allows a scale-up design, not a GPU launch. GPU work needs a costed spec and a measured Spark CPU versus GPU throughput.",
        ],
    }
    with open(os.path.join(HERE, "design_gate.json"), "w", encoding="utf-8") as handle:
        json.dump(gate, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
