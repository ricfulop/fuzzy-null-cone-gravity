# Gate amendment 03 — local preflight execution

Date: 2026-12-04

This amendment supersedes only revision 3 execution routing and admission checks. It does not change the F1 Table V source rows, frozen integer expectations, scientific scope, or partial-G0 verdict.

- Use the tracked runner with explicit `--backend local`; Spark SSH remains paused.
- Keep the audit at one CPU thread, with a hard limit of two threads per job.
- Before the audit reads the source rows, require Darwin arm64, CPU idle at least 15% parsed from `top -l 1 -n 0`, and system-wide free memory at least 25% parsed from `memory_pressure`. Record both readings and peak RSS. Raw macOS load average is not an admission metric.
- Immediately before submission, check `swarm_who`: fewer than two active runs and no waiting Director-priority B1 v2/B5 slot. This external queue check is not represented as an in-process measurement.
- The local job has zero remote/cloud spend and uses no GPU. No run is authorized by this amendment until the updated runner, tests, and mirror are complete.

The new `g0_run_plan.json` is pinned by SHA-256 in `design_gate.json`; revision 3 remains in git history.
