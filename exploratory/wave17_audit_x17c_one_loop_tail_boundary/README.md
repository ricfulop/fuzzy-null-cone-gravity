# Reproducing X17C

The checked-in results are from the Track 17C archive at 3b8bac93a5666a33164644b461675fd84a2941f1 and the base's pinned Attack 1 builder. The archive is extracted into the ignored .work directory beside these files. The input mirrors and paper directories are read-only for this audit.

Run ./reproduce.sh from this folder in the project repository for the archive replay and independent numerical checks. Outputs and caches go to .work. The environment used Python 3.12.11 and Lean 4.36.0. The script fixes BLAS thread counts and package versions. Run uv run --isolated --no-project --with pytest==9.2.0 pytest -p no:cacheprovider -W error -v test_x17c.py to validate the committed audit and all serialized handoff fields. The upstream attack test has a known exact-equality failure on rebuild, described in the report. The live Lean replay and the uncached bulk certificate verification can take tens of minutes under shared machine load.

The individual entry points are reproduce.py for the independent primal, dual and row checks, checks.py for archived hygiene, mutations, independent norms and linkage, cancelled_rows.py for the two high-precision row adjudications, large_x.py for interval mass-tail control, modular.py for the independent compactified integral, and reach.py plus exit_scale.py for the T6 controls and first-exit bounds. verification.py extracts the full replay summary after both the bulk checker and Lean complete. handoff_data.py builds and checks the durable handoff.

[Audit report](report.md) · [21G and 18C handoff](handoff.md) · [Machine-readable handoff](handoff.json)
